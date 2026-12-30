"""Collect checks, counts and sample flags into tables and a text summary."""
import csv
import sys
from collections import Counter

snakemake = snakemake  # noqa: F821  (injected by Snakemake)


def read(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write(path, rows):
    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, rows[0], delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def table(rows, columns):
    cells = [columns] + [[str(r[c]) for c in columns] for r in rows]
    width = [max(len(row[i]) for row in cells) for i in range(len(columns))]
    return ["  ".join(c.ljust(w) for c, w in zip(row, width)).rstrip() for row in cells]


with open(snakemake.log[0], "w") as log:
    sys.stderr = log
    sys.path.insert(0, snakemake.params.src)
    from cfdnafrag.checksums import read_table
    from cfdnafrag.inventory import sample_flags

    inp, out, par = snakemake.input, snakemake.output, snakemake.params

    # ---- files and checksums
    paths = [inp.genome, inp.genes, inp.expression, *inp.regions, *inp.tf_checks, *inp.fragment_checks]
    files = [row for p in paths for row in read(p)]
    write(out.files, files)
    known = read_table(par.table)
    known.update({f["name"]: f["sha256"] for f in files})
    write(out.checksums, [{"name": n, "sha256": s} for n, s in sorted(known.items())])

    # ---- samples
    rows = []
    for sample, path in zip(par.samples, inp.stats, strict=True):
        stats = {r["contig"]: int(r["fragments"]) for r in read(path)}
        total = stats.pop("all_lines_read") if par.whole else None
        flags = sample_flags(sample, total, **par.limits)
        rows.append({
            "sample_id": sample["sample_id"], "study": sample["study"],
            "condition": sample["condition"], "library_prep": sample["library_prep"],
            "fragments_in_scope": sum(stats[c] for c in par.contigs),
            "fragments_in_file": total if total is not None else "NA",
            "fragments_reported": sample["expected_fragments"],
            "flags": ",".join(flags) or "none",
        })
    write(out.samples, rows)

    # ---- sites
    contigs = set(par.contigs)

    def in_scope(path):
        with open(path) as fh:
            return sum(line.split("\t", 1)[0] in contigs for line in fh)

    sites = [r | {"in_scope": in_scope(b)} for p, b in zip(inp.tf_counts, inp.tf_beds) for r in read(p)]
    write(out.sites, sites)

    # ---- summary
    status = Counter(f["status"] for f in files)
    with open(inp.tss) as fh:
        tss = sum(1 for _ in fh)
    lines = [
        f"FILES: {len(files)} checked; {status['match']} match the committed checksum, "
        f"{status['new']} are new", "",
        f"SAMPLES: {len(rows)}; {sum(r['flags'] == 'none' for r in rows)} without flags",
        *table(rows, ["sample_id", "condition", "library_prep", "fragments_in_scope", "flags"]), "",
        f"GENE STARTS: {tss} genome-wide, {in_scope(inp.tss)} in scope", "",
        "TRANSCRIPTION FACTOR SITES",
        *table(sites, ["tf", "cell_group", "datasets", "sites_any_dataset", "sites_kept",
                       "in_scope", "datasets_with_other_count"]),
    ]
    with open(out.summary, "w") as fh:
        fh.write("\n".join(lines) + "\n")
