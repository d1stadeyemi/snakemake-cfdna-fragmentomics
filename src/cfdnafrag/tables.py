"""Reading fragments and region files into arrays."""

from __future__ import annotations

import subprocess
from collections import defaultdict
from collections.abc import Iterator, Sequence
from pathlib import Path

import numpy as np
import pandas as pd


def read_regions(path: str | Path, contigs: Sequence[str]) -> dict[str, np.ndarray]:
    """(start, end) rows per contig from a BED file."""
    wanted, rows = set(contigs), defaultdict(list)
    with open(path) as fh:
        for line in fh:
            chrom, start, end = line.rstrip("\n").split("\t")[:3]
            if chrom in wanted:
                rows[chrom].append((int(start), int(end)))
    return {c: np.array(rows[c], dtype=np.int64).reshape(-1, 2) for c in contigs}


def fragments(
    path: str | Path, contig: str, min_mapq: int, chunk: int = 5_000_000
) -> Iterator[tuple[np.ndarray, np.ndarray]]:
    """Start and end of the well-mapped fragments of one contig, in chunks."""
    with subprocess.Popen(["tabix", str(path), contig], stdout=subprocess.PIPE) as process:
        reader = pd.read_csv(
            process.stdout, sep="\t", header=None, usecols=["start", "end", "mapq"], names=["chrom", "start", "end", "mapq", "strand"],
            dtype={"start": np.int32, "end": np.int32, "mapq": np.int16}, chunksize=chunk,
        )
        for table in reader:
            good = table["mapq"].to_numpy() >= min_mapq
            yield table["start"].to_numpy()[good], table["end"].to_numpy()[good]
    if process.returncode != 0:
        raise RuntimeError(f"tabix failed on {path} {contig}")
