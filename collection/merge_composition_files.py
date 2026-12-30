#!/usr/bin/env python3
"""Merge completed per-element composition TXT files into one 2--10 element set inventory.

Usage: python collection/merge_composition_files.py Sc_compositions.txt Ti_compositions.txt -o combined.txt
Input lines have comma-separated element symbols, as produced by collect_chemspider_by_element.py.
This tool does not fetch chemistry data and cannot assert global completeness.
"""
import argparse
from pathlib import Path
import sys
from collect_chemspider_by_element import UNIVERSE_SET


def read_compositions(paths, max_order=10):
    unique = set()
    for path in paths:
        for number, line in enumerate(Path(path).read_text(encoding="utf-8-sig").splitlines(), 1):
            line = line.strip()
            if not line:
                continue
            parts = [s.strip() for s in line.split(",")]
            if (not 2 <= len(parts) <= max_order or len(set(parts)) != len(parts)
                    or not all(p in UNIVERSE_SET for p in parts)):
                raise ValueError(f"Invalid composition in {path}:{number}: {line!r}")
            unique.add(tuple(sorted(parts)))
    return sorted(unique, key=lambda x: (len(x), x))


def main(argv=None):
    parser = argparse.ArgumentParser(description="Merge per-element composition files")
    parser.add_argument("inputs", nargs="+", help="per-element TXT files")
    parser.add_argument("-o", "--output", required=True)
    args = parser.parse_args(argv)
    compositions = read_compositions(args.inputs)
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text("".join(",".join(x) + "\n" for x in compositions), encoding="utf-8")
    print(f"{len(compositions)} unique compositions written to {output}")
    return 0

if __name__ == "__main__":
    sys.exit(main())
