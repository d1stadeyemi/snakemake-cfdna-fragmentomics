"""Transcription start sites and transcription factor binding sites as BED."""

from __future__ import annotations

import gzip
import re
from bisect import bisect_right
from collections import Counter, defaultdict
from collections.abc import Iterable, Iterator
from pathlib import Path
from typing import NamedTuple

AUTOSOMES = frozenset(f"chr{i}" for i in range(1, 23))
_ATTRIBUTE = re.compile(r'(\w+) "([^"]*)"')


class Site(NamedTuple):
    chrom: str
    pos: int  # 0-based
    strand: str
    name: str
    support: int  # number of datasets that contain the site


class Regions:
    """Point lookup in a BED file of regions."""

    def __init__(self, intervals: Iterable[tuple[str, int, int]]) -> None:
        merged: dict[str, list[list[int]]] = defaultdict(list)
        for chrom, start, end in sorted(intervals):
            rows = merged[chrom]
            if rows and start <= rows[-1][1]:
                rows[-1][1] = max(rows[-1][1], end)
            else:
                rows.append([start, end])
        self._rows = dict(merged)
        self._starts = {c: [r[0] for r in rows] for c, rows in merged.items()}

    @classmethod
    def from_bed(cls, path: str | Path) -> Regions:
        with open(path) as fh:
            rows = [line.split("\t") for line in fh if line.strip()]
        return cls((r[0], int(r[1]), int(r[2])) for r in rows)

    def __contains__(self, point: tuple[str, int]) -> bool:
        chrom, pos = point
        i = bisect_right(self._starts.get(chrom, []), pos) - 1
        return i >= 0 and pos < self._rows[chrom][i][1]


def read_tss(gtf: str | Path) -> Iterator[Site]:
    """One TSS per autosomal protein-coding gene: its Ensembl canonical transcript."""
    seen = set()
    with gzip.open(gtf, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            chrom, _, kind, start, end, _, strand, _, text = line.rstrip("\n").split("\t")
            if kind != "transcript" or chrom not in AUTOSOMES:
                continue
            if 'gene_type "protein_coding"' not in text or 'tag "Ensembl_canonical"' not in text:
                continue
            attr = dict(_ATTRIBUTE.findall(text))
            if attr["gene_id"] in seen:
                raise ValueError(f"two canonical transcripts for {attr['gene_id']}")
            seen.add(attr["gene_id"])
            # GTF is 1-based and closed; the TSS is the 5' end of the transcript.
            pos = int(start) - 1 if strand == "+" else int(end) - 1
            yield Site(chrom, pos, strand, f"{attr['gene_id']}|{attr['gene_name']}", 1)


def read_motif_bed(path: str | Path) -> list[tuple[str, int, str]]:
    """(chrom, centre, strand) for each line of a UniBind BED file."""
    out = []
    with open(path) as fh:
        for number, line in enumerate(fh, 1):
            if not line.strip():
                continue
            row = line.rstrip("\n").split("\t")
            if len(row) < 6 or not row[0].startswith("chr") or row[5] not in "+-":
                raise ValueError(f"{path}, line {number}: not a UniBind BED6 line: {line[:80]!r}")
            out.append((row[0], (int(row[1]) + int(row[2])) // 2, row[5]))
    return out


def merge_datasets(
    datasets: Iterable[list[tuple[str, int, str]]], name: str, tolerance: int = 10
) -> list[Site]:
    """Merge the sites of several datasets of one factor.

    Centres within `tolerance` bp of the first one in a group are one site. It
    is placed at the most common centre, and its support is the number of
    distinct datasets in the group. Autosomes only.
    """
    points = sorted(
        (chrom, centre, strand, i)
        for i, rows in enumerate(datasets)
        for chrom, centre, strand in rows
        if chrom in AUTOSOMES
    )
    sites, group = [], []

    def close() -> None:
        # Ties go to the smallest coordinate, so results never depend on order.
        chrom = group[0][0]
        centre = min(Counter(p[1] for p in group).items(), key=lambda kv: (-kv[1], kv[0]))[0]
        strand = min(
            Counter(p[2] for p in group if p[1] == centre).items(), key=lambda kv: (-kv[1], kv[0])
        )[0]
        sites.append(Site(chrom, centre, strand, name, len({p[3] for p in group})))

    for point in points:
        if group and (point[0] != group[0][0] or point[1] - group[0][1] > tolerance):
            close()
            group = []
        group.append(point)
    if group:
        close()
    return sites


def write_bed(sites: Iterable[Site], path: str | Path) -> int:
    """Write sorted BED6 (score column = support); return the number of sites."""
    ordered = sorted(sites)
    with open(path, "w") as fh:
        for s in ordered:
            fh.write(f"{s.chrom}\t{s.pos}\t{s.pos + 1}\t{s.name}\t{s.support}\t{s.strand}\n")
    return len(ordered)
