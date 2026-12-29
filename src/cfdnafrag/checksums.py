"""Compare downloads with the checksums committed in config/checksums.tsv.

Several sources publish no checksums. The first download is then recorded as
"new"; once its checksum has been committed, every later download must match.

    python -m cfdnafrag.checksums NAME FILE --table config/checksums.tsv --out OUT
    some-command | python -m cfdnafrag.checksums NAME - --table ... --out OUT
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import sys
from pathlib import Path
from typing import BinaryIO

FIELDS = ("name", "sha256", "bytes", "status")


class ChecksumError(RuntimeError):
    """A download differs from the committed checksum."""


def digest(stream: BinaryIO, block: int = 1 << 20) -> tuple[str, int]:
    """SHA-256 and size in bytes of a binary stream."""
    sha, size = hashlib.sha256(), 0
    while chunk := stream.read(block):
        sha.update(chunk)
        size += len(chunk)
    return sha.hexdigest(), size


def read_table(path: str | Path) -> dict[str, str]:
    """name -> sha256, from a TSV with at least those two columns."""
    with open(path, newline="") as fh:
        return {row["name"]: row["sha256"] for row in csv.DictReader(fh, delimiter="\t")}


def compare(name: str, sha256: str, known: dict[str, str]) -> str:
    """Return "match" or "new"; raise ChecksumError on a mismatch."""
    if name not in known:
        return "new"
    if known[name] != sha256:
        raise ChecksumError(
            f"{name}: checksum {sha256} differs from the committed {known[name]}. "
            "The download is damaged, or the source has changed the file."
        )
    return "match"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("name")
    parser.add_argument("file", help="path, or - for standard input")
    parser.add_argument("--table", required=True)
    parser.add_argument("--out", required=True)
    args = parser.parse_args(argv)

    if args.file == "-":
        sha256, size = digest(sys.stdin.buffer)
    else:
        with open(args.file, "rb") as fh:
            sha256, size = digest(fh)
    try:
        status = compare(args.name, sha256, read_table(args.table))
    except ChecksumError as err:
        print(f"ERROR: {err}", file=sys.stderr)
        return 1
    with open(args.out, "w", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerows([FIELDS, (args.name, sha256, size, status)])
    print(f"{args.name}: {status} ({size} bytes)", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
