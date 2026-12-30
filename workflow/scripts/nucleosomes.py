"""Nucleosome calls, spacing and CTCF profiles for one sample or pool, with the
same analysis on randomly shifted fragments as a control."""
import gzip
import json
import sys
from zlib import crc32

snakemake = snakemake  # noqa: F821  (injected by Snakemake)

with open(snakemake.log[0], "w") as log:
    sys.stdout = sys.stderr = log
    sys.path.insert(0, snakemake.params.src)
    import numpy as np
    import pandas as pd

    from cfdnafrag import nucleosomes as nuc
    from cfdnafrag.tables import fragments, read_regions

    par, inp, out = snakemake.params, snakemake.input, snakemake.output
    unit = snakemake.wildcards.unit
    (low, high), window = par.wps["fragment"], par.wps["window"]
    flank, shift = par.flank, par.shift

    # ---- how much of each member to use, so that all pools reach the same depth
    def usable(paths):
        total = 0
        for path in paths:
            table = pd.read_csv(path, sep="\t")
            total += int(table.loc[table["length"].between(low, high), "used"].sum())
        return total

    fraction = 1.0
    if par.pools:
        totals = {name: usable([par.lengths[s] for s in members]) for name, members in par.pools.items()}
        fraction = min(totals.values()) / totals[unit]
        print("fragments per pool:", totals, "| fraction used:", round(fraction, 4))

    sites = pd.read_csv(inp.sites, sep="\t", header=None,
                        names=["chrom", "pos", "end", "name", "support", "strand"])
    sizes = {c: int(n) for c, n in (line.split()[:2] for line in open(inp.sizes))}
    mappable = read_regions(inp.mappable, par.contigs)
    excluded = read_regions(inp.excluded, par.contigs)

    kinds = ("real", "shifted")
    spacing = {k: np.zeros(501, dtype=np.int64) for k in kinds}
    scores = {k: [] for k in kinds}
    profiles = {k: np.full((len(sites), 2 * flank + 1), np.nan, np.float32) for k in kinds}
    used = bases = 0
    with gzip.open(out.calls, "wt", compresslevel=4) as calls:
        for name in par.contigs:
            n = sizes[name]
            steps = {k: np.zeros(n + 1, dtype=np.int32) for k in kinds}
            for member, path in zip(par.members, inp.frag, strict=True):
                rng = np.random.default_rng([par.seeds["fragment_shift"], crc32(f"{member}:{name}".encode())])
                thin = np.random.default_rng([par.seeds["subsample"], crc32(f"{member}:{name}".encode())])
                for start, end in fragments(path, name, par.min_mapq):
                    length = end - start
                    keep = (length >= low) & (length <= high)
                    if fraction < 1:
                        keep &= thin.random(len(length)) < fraction
                    start, end, length = start[keep], end[keep], length[keep]
                    used += len(start)
                    bases += int(length.sum())
                    nuc.add_fragments(steps["real"], start, end, window)
                    moved = np.clip(start + rng.integers(-shift, shift + 1, len(start), dtype=np.int32), 0, n - length)
                    nuc.add_fragments(steps["shifted"], moved, moved + length, window)

            rows = np.flatnonzero(sites["chrom"].to_numpy() == name)
            position = sites["pos"].to_numpy()[rows]
            for k in kinds:
                score = np.cumsum(steps.pop(k), dtype=np.int32)[:n]
                s, e, v, profile = nuc.scan(score, position, flank)
                del score
                profiles[k][rows] = profile
                centre = (s + e) // 2
                bad = np.zeros(len(centre), dtype=bool)
                for a, b in excluded[name]:
                    i, j = np.searchsorted(centre, [a, b])
                    bad[i:j] = True
                s, e, v, centre = s[~bad], e[~bad], v[~bad], centre[~bad]
                spacing[k] += nuc.spacing_histogram(centre)
                scores[k].append(v)
                if k == "real":
                    pd.DataFrame({"c": name, "s": s, "e": e, "m": centre, "v": v.round(1)}).to_csv(
                        calls, sep="\t", header=False, index=False)
            print(f"{name}: {len(scores['real'][-1])} calls, {len(scores['shifted'][-1])} in the control", flush=True)

    depth = bases / sum(int((r[:, 1] - r[:, 0]).sum()) for r in mappable.values())
    minus = (sites["strand"] == "-").to_numpy()
    for k in kinds:
        profiles[k][minus] = profiles[k][minus][:, ::-1]
        profiles[k] /= depth  # comparable between samples
    ctcf = (sites["name"] == "CTCF").to_numpy()
    mean = {
        "ctcf": nuc.mean_profile(profiles["real"][ctcf]),
        "random": nuc.mean_profile(profiles["real"][~ctcf]),
        "ctcf_shifted": nuc.mean_profile(profiles["shifted"][ctcf]),
    }
    scores = {k: np.concatenate(v) for k, v in scores.items()}
    waves = {k: nuc.wave(m) for k, m in mean.items()}
    metrics = {
        "unit": unit, "samples": len(par.members), "fragments": used, "depth": depth,
        "calls": len(scores["real"]), "calls_shifted": len(scores["shifted"]),
        "spacing": nuc.modal_spacing(spacing["real"]),
        "spacing_shifted": nuc.modal_spacing(spacing["shifted"]),
        # About 5% would exceed this limit if calls were no better than chance.
        "calls_beyond_control": float((scores["real"] > np.quantile(scores["shifted"], 0.95)).mean()),
        "ctcf_sites": int(ctcf.sum()), "ctcf_wave": waves["ctcf"][0], "ctcf_period": waves["ctcf"][1],
        "random_wave": waves["random"][0], "shifted_wave": waves["ctcf_shifted"][0],
    }
    with open(out.metrics, "w") as fh:
        json.dump(metrics, fh, indent=1)

    # Sites for the example figure: those found in the most datasets.
    order = np.lexsort((np.arange(len(sites)), -sites["support"].to_numpy()))
    top = np.array([i for i in order if ctcf[i]][:200], dtype=int)
    np.savez_compressed(
        out.profiles, spacing_real=spacing["real"], spacing_shifted=spacing["shifted"],
        example_name=(sites["chrom"] + ":" + sites["pos"].astype(str)).to_numpy()[top].astype(str),
        example_real=profiles["real"][top], example_shifted=profiles["shifted"][top], **mean)
    print(metrics)
