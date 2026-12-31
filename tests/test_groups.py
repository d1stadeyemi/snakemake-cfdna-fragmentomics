"""Statistics of the group comparison, and the whole script on invented tables."""
import json
import types
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import yaml

from cfdnafrag import groups as gr

RNG = np.random.default_rng(5)
REPO = Path(__file__).resolve().parents[1]


def test_effect_recovers_a_shift():
    case = np.repeat([True, False], [400, 1200])
    out = gr.effect(RNG.normal(3, 2, 1600) + 1.0 * case, case)
    assert out["ci_low"] < 0.5 < out["ci_high"] and out["p"] < 1e-6
    assert out["auc"] == pytest.approx(0.64, abs=0.04)


def test_covariate_removes_a_confounded_difference():
    case = np.repeat([True, False], [300, 900])
    depth = RNG.normal(0, 1, 1200) - 1.0 * case
    y = 2 * depth + RNG.normal(0, 1, 1200)
    assert abs(gr.effect(y, case)["effect"]) > 0.6
    assert abs(gr.effect(y, case, depth[:, None])["effect"]) < 0.25


def test_false_positive_rate_with_unequal_groups_and_spread():
    p = []
    for _ in range(1000):
        case = np.repeat([True, False], [54, 164])
        y = RNG.normal(0, np.where(case, 2.0, 1.0))
        p.append(gr.effect(y, case, RNG.normal(size=(218, 3)))["p"])
    assert 0.03 < (np.array(p) < 0.05).mean() < 0.075


def test_auc_counts_ties_half():
    assert gr.auc(np.array([1, 2, 2, 3.0]), np.array([False, True, False, True])) == pytest.approx(0.875)


def test_deepest_per_donor():
    assert gr.deepest_per_donor(["a", "b", "a"], np.array([5, 1, 9])).tolist() == [False, True, True]


def test_reliability():
    truth = RNG.normal(0, 2, 5000)
    a, b = truth + RNG.normal(0, 1, 5000), truth + RNG.normal(0, 1, 5000)
    assert gr.reliability(a, b, a) == pytest.approx(0.8, abs=0.02)


def test_bin_scores_find_a_gain():
    x = RNG.normal(100, 2, (30, 400))
    x[0, 50:90] *= 1.3
    reference = np.arange(30) > 0
    z = gr.bin_scores(x, reference)
    assert z[0, 50:90].mean() > 10 and abs(z[0, 100:].mean()) < 1
    assert np.sqrt((z[1:] ** 2).mean()) == pytest.approx(1.05, abs=0.06)


def test_survival_needs_all_three_conditions():
    steps = lambda a, b, c: {"x": {"effect": a}, "y": {"effect": b}, "z": {"effect": c}}  # noqa: E731
    judge = lambda s, q: gr.survives(s, q, 0.3, "x", "y", "z", 0.5)["survives"]  # noqa: E731
    assert judge(steps(1, 0.9, 0.6), 0.01)
    assert not judge(steps(1, 0.9, 0.4), 0.01)   # shrinks to less than half
    assert not judge(steps(1, 0.9, -0.9), 0.01)  # changes direction
    assert not judge(steps(1, 0.2, 0.6), 0.01)   # like random healthy groups
    assert not judge(steps(1, 0.9, 0.6), 0.2)


FACTORS = ["SPI1", "CTCF", "FOXA1"]


@pytest.fixture
def cohort(tmp_path):
    """Invented tables: CTCF differs for real, SPI1 only through GC bias, and
    five cancer samples have lost their gene start signal."""
    rng = np.random.default_rng(8)
    n = {"healthy": 160, "cancer": 60}
    ids = [f"CGPLH{i + 1}" for i in range(n["healthy"])] + [f"CGPLBR{i + 1}" for i in range(n["cancer"])]
    case = np.repeat([False, True], [n["healthy"], n["cancer"]])
    info = pd.DataFrame({"sample_id": ids, "donor_id": ids, "condition": np.where(case, "cancer", "healthy")})
    again = info.iloc[:12].assign(sample_id=lambda t: t["sample_id"] + "_EE1")  # donors prepared twice
    info = pd.concat([info, again], ignore_index=True)
    k, source = len(info), np.r_[np.arange(len(ids)), np.arange(12)]
    slope = (rng.normal(1, 0.1, len(ids)) - 0.15 * case)[source]
    person = rng.normal(0, 0.03, (len(ids), 4))[source]
    level = np.array([0.5, 0.2, 0.3, 0.0]) + person + rng.normal(0, 0.01, (k, 4))
    level[:, 1] += 0.3 * (slope - 1)
    level[case[source], 2] += 0.05
    lost = np.flatnonzero(case[source])[:5]
    level[lost, 0] -= 0.45

    def write(name, table):
        table.to_csv(tmp_path / name, sep="\t", index=False)
        return str(tmp_path / name)

    ids = info["sample_id"]
    clinical = pd.DataFrame({"donor": info["donor_id"][:220], "sample_type": "cfDNA",
                             "sex": np.where(np.arange(220) < 30, "M", "F"), "age": 55.0, "stage": "NA",
                             "dna_per_ml": rng.lognormal(2, 0.5, 220), "pilot": False, "rows": 1})
    metrics = {"fragments_used": rng.integers(20_000_000, 60_000_000, k), "gc60_vs_gc40": slope}
    qc = {"mean_coverage": 2.0, "low_mapq": rng.normal(0.08, 0.005, k), "median_length": rng.integers(165, 170, k),
          "mononucleosome": rng.normal(0.8, 0.02, k), "period_amplitude": rng.normal(0.2, 0.02, k)}
    factors = pd.concat([pd.DataFrame({"sample_id": ids, "factor": f, "raw_sites": level[:, i + 1] + 0.05,
                                       "corrected_sites": level[:, i + 1], "difference": level[:, i + 1]})
                         for i, f in enumerate(FACTORS)])
    paths = {"curves": [], "bins": [], "lengths": [], "thinned": []}
    for i, s in enumerate(ids):
        curve = [None] * 20 + [1.0] * 81
        curve[25] = 0.1 if 40 <= source[i] < 60 else 0.8  # a batch of healthy samples
        (tmp_path / f"{s}.metrics.json").write_text(json.dumps({"sample_id": s, "curve": curve}))
        (tmp_path / f"{s}.thin.json").write_text(json.dumps(
            {"sample_id": s, "fragments": 20_000_000, "gene_starts": level[i, 0]} | dict(zip(FACTORS, level[i, 1:]))))
        write(f"{s}.bins.tsv", pd.DataFrame({
            "chrom": np.repeat(["chr1", "chr2"], 200), "start": np.tile(np.arange(200) * 100_000, 2), "mappable": 90_000,
            "gc": np.tile(np.linspace(0.35, 0.5, 200), 2), "corrected": rng.normal(2000, 40, 400)}))
        write(f"{s}.lengths.tsv", pd.DataFrame({"length": np.arange(1, 501), "all": 1000, "used": 1000}))
        for key, name in (("curves", "metrics.json"), ("bins", "bins.tsv"), ("lengths", "lengths.tsv"), ("thinned", "thin.json")):
            paths[key].append(str(tmp_path / f"{s}.{name}"))
    names = types.SimpleNamespace
    settings = yaml.safe_load((REPO / "config/features.yaml").read_text())["group_comparison"]
    return names(
        log=[str(tmp_path / "log")],
        input=names(clinical=write("clinical.tsv", clinical.fillna("NA")), factors=write("factors.tsv", factors),
                    gc=write("gc.tsv", pd.DataFrame({"sample_id": ids, **metrics})),
                    qc=write("qc.tsv", pd.DataFrame({"sample_id": ids, **qc})),
                    genes=write("genes.tsv", pd.DataFrame({"sample_id": ids, **{c: level[:, 0] for c in (
                        "diff_raw_all", "diff_corrected_all", "diff_corrected_matched")}})), **paths),
        output=names(**{o: str(tmp_path / f"out.{o}") for o in ("survival", "samples", "components", "summary")},
                     survival_figure=str(tmp_path / "a.png"), samples_figure=str(tmp_path / "b.png")),
        params=names(src=str(REPO / "src"), samples=info.to_dict("records"), settings=settings | {"random_rounds": 200},
                     factors=FACTORS, min_mappable=0.5, seed=4))


def test_whole_comparison(cohort):
    import sys
    streams = sys.stdout, sys.stderr
    try:
        exec((REPO / "workflow/scripts/compare_groups.py").read_text(), {"snakemake": cohort})
    finally:
        sys.stdout, sys.stderr = streams
    table = pd.read_csv(cohort.output.survival, sep="\t")
    verdict = table.drop_duplicates("measure").set_index("measure")["survives"]
    assert verdict["CTCF"] and not verdict["SPI1"] and not verdict["FOXA1"]
    assert not verdict["gene_starts"]  # carried by five unusual samples only
    spi1 = table[(table["measure"] == "SPI1") & (table["comparison"] == "cancer")].set_index("step")["effect"]
    assert spi1["raw"] < -0.8 and abs(spi1["adjusted"]) < 0.4
    samples = pd.read_csv(cohort.output.samples, sep="\t").set_index("sample_id")
    assert samples["compared"].sum() == 190  # 160 + 60 donors without 30 men, none twice
    assert set(samples.index[samples["unusual"]]) == {f"CGPLBR{i}" for i in range(1, 6)}
    text = Path(cohort.output.summary).read_text()
    assert "12 healthy donors prepared twice" in text and "12 second samples of a donor" in text
    assert Path(cohort.output.survival_figure).stat().st_size > 20_000
