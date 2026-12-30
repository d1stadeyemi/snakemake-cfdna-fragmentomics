"""GC bias, correction weights and corrected coverage per bin for one sample."""
import json
import sys

snakemake = snakemake  # noqa: F821  (injected by Snakemake)

with open(snakemake.log[0], "w") as log:
    sys.stdout = sys.stderr = log
    sys.path.insert(0, snakemake.params.src)
    import numpy as np
    import pandas as pd

    from cfdnafrag import gc_bias as gb
    from cfdnafrag.tables import fragments, read_regions

    par, cfg = snakemake.params, snakemake.params.settings
    cells = gb.Cells(*cfg["lengths"])
    possible = pd.read_csv(snakemake.input.expected, sep="\t")["possible"].to_numpy()
    if len(possible) != cells.n:
        raise ValueError("the expected table was made for other fragment lengths")
    fai = gb.read_fai(snakemake.input.fai)
    regions = read_regions(snakemake.input.mappable, par.contigs)

    # One pass: count cells, and remember the cell and bin of every fragment
    # (4 bytes each) so that the weights can be applied afterwards.
    observed = np.zeros(cells.n, dtype=np.int64)
    bins, kept, seen = [], {}, 0
    for name in par.contigs:
        contig = gb.Contig.build(gb.read_contig(snakemake.input.fasta, fai[name]), regions[name])
        kept[name] = []
        for start, end in fragments(snakemake.input.frag, name, par.min_mapq):
            keep, cell = contig.locate(start, end, cells)
            observed += np.bincount(cell, minlength=cells.n)
            middle = (start[keep].astype(np.int64) + end[keep]) // 2 // par.bin
            kept[name].append((cell.astype(np.uint16), middle.astype(np.uint16)))
            seen += len(start)
        mappable, gc = contig.bins(par.bin)
        first = np.arange(len(mappable)) * par.bin
        bins.append(pd.DataFrame({
            "chrom": name, "start": first, "end": np.minimum(first + par.bin, fai[name][0]),
            "mappable": mappable, "gc": gc / np.maximum(mappable, 1)}))
        del contig
        print(f"{name} done", flush=True)

    expected = gb.scale_expected(observed, possible, cells)
    bias = gb.estimate_bias(
        observed, expected, cells, cfg["smooth_length"], cfg["smooth_gc"], cfg["prior_count"])
    weight = gb.weights(bias, cfg["max_weight"])

    for table in bins:
        parts = kept.pop(table["chrom"].iloc[0])
        table["fragments"] = sum(np.bincount(b, minlength=len(table)) for _, b in parts)
        table["corrected"] = sum(np.bincount(b, weight[c], minlength=len(table)) for c, b in parts)
    bins = pd.concat(bins, ignore_index=True)
    used = bins[bins["mappable"] >= cfg["min_bin_mappable"] * par.bin]
    raw = (used["fragments"] / used["mappable"]).to_numpy()
    corrected = (used["corrected"] / used["mappable"]).to_numpy()
    ratio = gb.curve(observed, expected, cells)

    metrics = {
        "sample_id": snakemake.wildcards.sample,
        "fragments_used": int(observed.sum()),
        "share_used": observed.sum() / seen,
        "bias_strength": gb.bias_strength(bias, expected),
        "gc60_vs_gc40": ratio[60] / ratio[40],
        "capped": float(observed[1 / bias > cfg["max_weight"]].sum() / observed.sum()),
        "bins": len(used),
        "gc_explains_raw": gb.explained_by_gc(raw, used["gc"].to_numpy()),
        "gc_explains_corrected": gb.explained_by_gc(corrected, used["gc"].to_numpy()),
        "bin_cv_raw": raw.std() / raw.mean(),
        "bin_cv_corrected": corrected.std() / corrected.mean(),
    }
    with open(snakemake.output.metrics, "w") as fh:
        json.dump({k: v if isinstance(v, (str, int)) else float(v) for k, v in metrics.items()}
                  | {"curve": [None if np.isnan(r) else round(float(r), 4) for r in ratio]}, fh, indent=1)
    pd.DataFrame({
        "length": cells.length, "gc_count": cells.gc_count, "observed": observed,
        "expected": expected.round(2), "bias": bias.round(5), "weight": weight.round(5),
    }).to_csv(snakemake.output.bias, sep="\t", index=False)
    bins.round({"gc": 4, "corrected": 2}).to_csv(snakemake.output.bins, sep="\t", index=False)
