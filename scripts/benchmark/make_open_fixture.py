#!/usr/bin/env python3
"""Generate the deterministic catalog and GMT used by the sealed-open benchmark."""

import argparse
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--genes", type=int, default=20000)
    parser.add_argument("--terms", type=int, default=4000)
    args = parser.parse_args()
    if args.genes < 448 or args.terms < 1:
        parser.error("use at least 448 catalog genes and one term")
    args.directory.mkdir(exist_ok=True)
    with (args.directory / "catalog.txt").open("x", encoding="ascii") as stream:
        for key in range(args.genes):
            stream.write(f"g{key:05d}\n")
    with (args.directory / "sets.gmt").open("x", encoding="ascii") as stream:
        for term in range(args.terms):
            selected = ((term * 71 + offset * 197) % args.genes for offset in range(64 + term % 384))
            fields = (f"T{term:04d}", "Synthetic incidence", *(f"g{key:05d}" for key in selected))
            stream.write("\t".join(fields) + "\n")


if __name__ == "__main__":
    main()
