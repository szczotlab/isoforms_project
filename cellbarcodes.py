#!/usr/bin/env python3
#
# Either install dependencies manually (see list below) or run the script
# with 'uv run cellbarcodes.py'
#
# /// script
# dependencies = [
#   "pysam",
#   "tinyalign",
# ]
# ///
"""
Error-correct cell barcodes

For each read in a BAM file, this script reads the cell barcode tag (CR) and
writes the error-corrected barcode to the CB tag.

If the --allowed option is provided, a list of allowed barcodes is read from the
given file, which is assumed to be a TSV file with two fields per row, where the
first field contains the barcode. An optional header with only one field is
skipped.
"""

from itertools import product
import random
import re
import sys
from pathlib import Path
from contextlib import ExitStack
from collections import Counter
from itertools import product
from typing import Dict, Tuple, Iterator
from argparse import ArgumentParser

from pysam import AlignmentFile, AlignedSegment
from tinyalign import hamming_distance

RAW_CELL_BARCODE_TAG = "CR"
CORRECTED_CELL_BARCODE_TAG = "CB"
BC1_LENGTH = 10
BC2_LENGTH = 10


def main():
    #    logging.basicConfig(format="%(message)s", level="INFO")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output",
        "-o",
        type=Path,
        required=True,
        help="Output BAM file. For demultiplexing, add {barcode} to the output file name to turn it into a filename template",
    )
    # parser.add_argument("--length", "-l", default=8, type=int, help="Barcode length")
    parser.add_argument(
        "--mismatches",
        "-k",
        default=1,
        type=int,
        help="No. of allowed mismatches per cell barcode",
    )
    parser.add_argument(
        "--allowed", type=Path, help="File with list of allowed barcodes"
    )
    parser.add_argument("bam")
    args = parser.parse_args()
    run(**vars(args))


def run(
    output: Path,
    mismatches: int,
    bam: Path,
    allowed: Path | None,
):
    print("Reading raw cell barcodes from this tag:", RAW_CELL_BARCODE_TAG)
    print("Writing corrected barcodes to this tag:", CORRECTED_CELL_BARCODE_TAG)

    if allowed:
        print("Reading allowed barcodes from", allowed)
        barcodes = parse_allowlist(allowed)
        print("Read", len(barcodes), "barcodes")
    else:
        print("Inferring barcodes from input BAM")
        barcodes1, barcodes2 = infer_barcodes(bam)
        print("Detected cell barcodes:")
        print("Barcode 1:", *barcodes1)
        print("Barcode 2", *barcodes2)
        barcodes = list(product(barcodes1, barcodes2))

    corrector = CellbarcodeCorrector(barcodes, mismatches)

    with AlignmentFile(bam) as inbam:
        if "{barcode}" in str(output):
            # Demultiplex
            paths = {
                seq1 + seq2: Path(str(output).replace("{barcode}", seq1 + seq2))
                for seq1, seq2 in barcodes
            }
            with ExitStack() as stack:
                files = {
                    seq: stack.enter_context(
                        AlignmentFile(paths[seq], mode="wb", template=inbam)
                    )
                    for seq in paths
                }
                for record in inbam:
                    corrected = corrector.correct_one_read(record)
                    if corrected is not None:
                        files[corrected].write(record)
        else:
            # No demultiplexing
            with AlignmentFile(output, mode="wb", template=inbam) as outbam:
                for record in inbam:
                    corrector.correct_one_read(record)
                    outbam.write(record)

    print()
    print("# Error statistics")
    print()
    print("Errors     count")
    error_counts = corrector.error_counts
    for errors, count in error_counts.most_common():
        print(f"{errors:6} {count:9}")

    print()
    print("# Barcode statistics")
    print()
    print(f"Corrected barcodes:     {corrector.n_corrected:9}")
    print(f"Could not be corrected: {corrector.n_unknown:9}")
    print(f"Not in allowlist:       {corrector.n_not_allowed:9}")


def infer_barcodes(bam: Path):
    # Count how often cell barcodes occur
    counts1 = Counter()
    counts2 = Counter()
    with AlignmentFile(bam) as inbam:
        for record in inbam:
            # What is in the CB tag was concatenated from two index sequences
            cb1, cb2 = extract_cell_barcodes(record.get_tag(RAW_CELL_BARCODE_TAG))
            counts1[cb1] += 1
            counts2[cb2] += 1

    # TODO hardcoded numbers
    barcodes1 = [seq for (seq, count) in counts1.most_common()][:24]
    barcodes2 = [seq for (seq, count) in counts2.most_common()][:16]

    return barcodes1, barcodes2


def parse_allowlist(path: Path):
    acgt = re.compile("[ACGT]+")
    barcodes = []
    with open(path) as f:
        for index, line in enumerate(f):
            fields = line.split()
            # Skip header if it exists
            if index < 2 and len(fields) < 2:
                continue
            barcode, name = fields
            if len(barcode) != BC1_LENGTH + BC2_LENGTH:
                raise ValueError(
                    f"At line {index+1} in {path}, expected a barcode of length {BC1_LENGTH}+{BC2_LENGTH}={BC1_LENGTH+BC2_LENGTH}, but found '{barcode}' of length {len(barcode)}"
                )
            if not acgt.fullmatch(barcode):
                raise ValueError(
                    f"At line {index+1} in {path}, expected a barcode consisting of only A, C, G and T, but found '{barcode}'"
                )
            barcodes.append((barcode[:BC1_LENGTH], barcode[-BC2_LENGTH:]))
    return barcodes


class CellbarcodeCorrector:
    def __init__(self, barcodes: list[tuple[str, str]], mismatches: int):
        self.allowed_barcodes = set(barcodes)
        barcodes1, barcodes2 = list(zip(*barcodes))
        barcodes1 = list(set(barcodes1))
        barcodes2 = list(set(barcodes2))
        self.barcodes1 = {f"{i+1}": seq for i, seq in enumerate(sorted(barcodes1))}
        self.barcodes2 = {f"{i+1}": seq for i, seq in enumerate(sorted(barcodes2))}

        self.index1 = make_index(self.barcodes1, mismatches)
        self.index2 = make_index(self.barcodes2, mismatches)

        self.mismatches = mismatches
        self.error_counts = Counter()
        self.n_corrected = 0
        self.n_unknown = 0
        self.n_not_allowed = 0

    def correct_one_read(self, record: AlignedSegment):
        """
        Write an error-corrected cell barcode tag to the record

        The record is modified in place.
        """
        original_cb1, original_cb2 = extract_cell_barcodes(
            record.get_tag(RAW_CELL_BARCODE_TAG)
        )

        result1 = self._corrected_barcode(original_cb1, self.index1, self.barcodes1)
        result2 = self._corrected_barcode(original_cb2, self.index2, self.barcodes2)

        if result1 is None or result2 is None:
            self.n_unknown += 1
            return

        corrected1, errors1 = result1
        corrected2, errors2 = result2
        if (corrected1, corrected2) not in self.allowed_barcodes:
            self.n_not_allowed += 1
            return

        self.error_counts[errors1 + errors2] += 1
        self.n_corrected += 1
        corrected = corrected1 + corrected2
        record.set_tag(CORRECTED_CELL_BARCODE_TAG, corrected)

    def _corrected_barcode(self, bc: str, index, barcodes) -> str:
        # Since the index does not contain sequences with N wildcards, we replace
        # them with "A" nucleotides. We want to count each N as an error, so if
        # the A results in a mismatch, we get the expected result. If the A
        # results in a match, the number of errors needs to be increased, which
        # is done below.
        original_bc = bc
        bc = bc.replace("N", "A")

        if bc not in index:
            return None

        name, errors = index[bc]
        corrected = barcodes[name]

        # Each 'N' replaced with an 'A' that happens to match the correct
        # sequence is incorrectly not counted as an error. Fix this here.
        if original_bc.count("N") > 0:
            errors = hamming_distance(corrected, original_bc)
            if errors > self.mismatches:
                return None
        return corrected, errors


def extract_cell_barcodes(cb: str) -> tuple[str, str]:
    """Extract the two cell barcodes from the CB tag"""
    assert (
        len(cb) == BC1_LENGTH + BC2_LENGTH + 1
    ), f"CB expected to consist of two barcodes of length {BC1_LENGTH}+{BC2_LENGTH}, separated by '-'"

    return cb[:BC1_LENGTH], cb[-BC2_LENGTH:]


def hamming_sphere(s: str, k: int) -> Iterator[str]:
    """
    Yield all strings t for which the hamming distance between s and t is exactly k,
    assuming the alphabet is A, C, G, T.
    """
    assert k >= 0
    if k == 0:
        yield s
        return
    n = len(s)

    # i is the first position that is varied
    for i in range(n - k + 1):
        prefix = s[:i]
        c = s[i]
        suffix = s[i + 1 :]
        for ch in "ACGT":
            if ch == c:
                continue
            for t in hamming_sphere(suffix, k - 1):
                y = prefix + ch + t
                assert len(y) == n
                yield y


def hamming_environment(s: str, k: int):
    """
    Find all strings t for which the hamming distance between s and t is at most k,
    assuming the alphabet is A, C, G, T.

    Yield tuples (t, e), where e is the hamming distance between s and t.
    """
    n = len(s)
    for e in range(k + 1):
        for t in hamming_sphere(s, e):
            yield t, e


def make_index(
    sequences: Dict[str, str], max_errors: int
) -> Dict[str, Tuple[str, int]]:
    """
    Pre-compute all possible strings that are at most max_errors (Hamming
    distance) away from the input sequences.
    """
    index: Dict[str, Tuple[str, int]] = dict()
    has_warned = False
    ambiguous = []
    for name, sequence in sequences.items():
        for t, errors in hamming_environment(sequence, max_errors):
            if t in index:
                other_name, other_errors = index[t]
                if errors > other_errors:
                    continue
                if other_errors == errors and not has_warned:
                    print(
                        f"Sequences '{name}' ({sequence}) and '{other_name}' "
                        f"({sequences[other_name]}) are very similar. At {max_errors} allowed "
                        f"error(s), it is not possible to assign the sequence '{t}' uniquely to one "
                        f"of them because the number of errors is {errors} compared to both.",
                        file=sys.stderr,
                    )
                    ambiguous.append(t)
                    # has_warned = True
            else:
                index[t] = (name, errors)
    for t in ambiguous:
        del index[t]
    print(f"Built an index containing {len(index)} strings", file=sys.stderr)
    if ambiguous:
        print(f"  excluded {len(ambiguous)} ambiguous sequences.")
    return index


if __name__ == "__main__":
    main()
