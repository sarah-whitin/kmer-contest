import argparse
from collections import Counter
import gzip
import json
from pathlib import Path
import sys

from .counter import count_kmers


def main():
    parser = argparse.ArgumentParser(description="Count overlapping DNA k-mers")
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--k", required=True, type=int)
    args = parser.parse_args()
    if args.k < 1:
        parser.error("k must be positive")

    counts = Counter()
    valid_bases = set("ACGTN")

    with gzip.open(args.input, "rt") as handle:
        header = handle.readline().strip()

        while header:
            seq = handle.readline().strip()
            handle.readline()  # skip '+'
            handle.readline()  # skip quality scores

            if set(seq) - valid_bases:
                sys.exit("input must contain uppercase A/C/G/T, N, and whitespace only")

            for segment in seq.split("N"):
                if len(segment) >= args.k:
                    counts.update(count_kmers(segment, args.k))

            header = handle.readline().strip()

    print(json.dumps(dict(sorted(counts.items())), indent=2))


if __name__ == "__main__":
    main()