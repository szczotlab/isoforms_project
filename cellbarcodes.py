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
"""

from itertools import product
import random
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
    parser.add_argument("bam")
    args = parser.parse_args()
    run(**vars(args))


def run(
    output: Path,
    mismatches: int,
    bam: Path,
):
    print("Reading raw cell barcodes from this tag:", RAW_CELL_BARCODE_TAG)
    print("Writing corrected barcodes to this tag:", CORRECTED_CELL_BARCODE_TAG)

    barcodes1, barcodes2 = infer_barcodes(bam)
    print("Detected cell barcodes:")
    print(*barcodes1)
    print(*barcodes2)

    corrector = CellbarcodeCorrector(barcodes1, barcodes2, mismatches)

    with AlignmentFile(bam) as inbam:
        if "{barcode}" in str(output):
            # Demultiplex
            paths = {
                seq1 + seq2: Path(str(output).replace("{barcode}", seq1 + seq2))
                for seq1, seq2 in product(barcodes1, barcodes2)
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

    print("Error statistics")
    print("Errors     count")
    error_counts = corrector.error_counts
    for errors, count in error_counts.most_common():
        print(f"{errors:6} {count:9}")

    print("Barcode statistics")
    print("Corrected barcodes:", corrector.n_corrected)
    print("Not corrected:", corrector.n_unknown)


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


class CellbarcodeCorrector:
    def __init__(self, barcodes1, barcodes2, mismatches: int):
        self.barcodes1 = {f"{i+1}": seq for i, seq in enumerate(sorted(barcodes1))}
        self.barcodes2 = {f"{i+1}": seq for i, seq in enumerate(sorted(barcodes2))}

        self.index1 = make_index(self.barcodes1, mismatches)
        self.index2 = make_index(self.barcodes2, mismatches)

        self.mismatches = mismatches
        self.error_counts = Counter()
        self.n_corrected = 0
        self.n_unknown = 0

    def correct_one_read(self, record: AlignedSegment):
        """
        Write an error-corrected cell barcode tag to the record

        The record is modified in place.
        """
        original_cb1, original_cb2 = extract_cell_barcodes(
            record.get_tag(RAW_CELL_BARCODE_TAG)
        )

        # Since the index does not contain sequences with N wildcards, we replace
        # them with "A" nucleotides. We want to count each N as an error, so if
        # the A results in a mismatch, we get the expected result. If the A
        # results in a match, the number of errors needs to be increased, which
        # is done below.
        cb1 = original_cb1.replace("N", "A")
        cb2 = original_cb2.replace("N", "A")

        if cb1 in self.index1 and cb2 in self.index2:
            name1, errors1 = self.index1[cb1]
            name2, errors2 = self.index2[cb2]
            corrected1 = self.barcodes1[name1]
            corrected2 = self.barcodes2[name2]
            corrected = corrected1 + corrected2

            # Each 'N' replaced with an 'A' that happens to match the correct
            # sequence is incorrectly not counted as an error. Fix this here.
            if original_cb1.count("N") > 0:
                errors1 = hamming_distance(corrected1, original_cb1)
                if errors1 > self.mismatches:
                    self.n_unknown += 1
                    return
            if original_cb2.count("N") > 0:
                errors2 = hamming_distance(corrected2, original_cb2)
                if errors2 > self.mismatches:
                    self.n_unknown += 1
                    return
            self.error_counts[errors1 + errors2] += 1
            record.set_tag(CORRECTED_CELL_BARCODE_TAG, corrected)
            self.n_corrected += 1
            return corrected
        else:
            self.n_unknown += 1
            return None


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
