import numpy as np
import pytest

from cfdnafrag import gc_bias as gb
from cfdnafrag.plots import gc_bias

RNG = np.random.default_rng(1)


def sequence(n, gc=0.45):
    return RNG.choice(np.frombuffer(b"ACGT", np.uint8), n, p=[(1 - gc) / 2, gc / 2, gc / 2, (1 - gc) / 2])


def test_cells_are_numbered_without_gaps():
    cells = gb.Cells(3, 5)
    assert cells.n == 4 + 5 + 6
    assert (cells.index(cells.length, cells.gc_count) == np.arange(cells.n)).all()


def test_read_contig(tmp_path):
    fasta = tmp_path / "g.fa"
    fasta.write_text(">a\nACgt\nNN\n>b\nGGGG\n")
    assert bytes(gb.read_contig(fasta, (6, 3, 4, 5))) == b"ACGTNN"
    assert bytes(gb.read_contig(fasta, (4, 14, 4, 5))) == b"GGGG"


def test_expected_matches_brute_force():
    seq = sequence(400)
    seq[150:153] = ord("N")
    regions = np.array([[10, 200], [250, 390]])
    cells = gb.Cells(20, 30)
    allowed = [(10, 150), (153, 200), (250, 390)]
    slow = np.zeros(cells.n, int)
    for length in range(20, 31):
        for a, b in allowed:
            for s in range(a, b - length + 1):
                gc = sum(chr(c) in "GC" for c in seq[s : s + length])
                slow[cells.index(np.array(length), np.array(gc))] += 1
    contig = gb.Contig.build(seq, regions)
    assert (contig.expected(cells, 1) == slow).all()
    # Fragments at every allowed position must be located in the same cells.
    pairs = [(s, s + n) for n in range(18, 33) for s in range(0, 400 - n)]
    start, end = np.array(pairs).T
    keep, cell = contig.locate(start, end, cells)
    assert (np.bincount(cell, minlength=cells.n) == slow).all() and keep.sum() == slow.sum()


def test_bins():
    seq = np.frombuffer(b"GGAA" + b"CCCC" + b"AN", np.uint8)
    mappable, gc = gb.Contig.build(seq, np.array([[1, 10]])).bins(4)
    assert mappable.tolist() == [3, 4, 1] and gc.tolist() == [1, 4, 0]


def simulate(bias_of_gc, n=3_000_000):
    """Fragments drawn from a genome with varying GC, thinned by a known bias."""
    cells = gb.Cells(140, 180)
    size, block = 2_000_000, 1000
    local = np.repeat(RNG.uniform(0.3, 0.6, size // block), block)
    seq = np.where(RNG.random(size) < local, ord("G"), ord("A")).astype(np.uint8)
    contig = gb.Contig.build(seq, np.array([[0, size]]))
    start = RNG.integers(0, size - 200, n)
    end = start + RNG.integers(140, 181, n)
    _, cell = contig.locate(start, end, cells)
    chance = bias_of_gc(cells.gc[cell])
    kept = RNG.random(n) < chance / chance.max()
    observed = np.bincount(cell[kept], minlength=cells.n)
    expected = gb.scale_expected(observed, contig.expected(cells, 1), cells)
    middle = ((start + end) // 2)[kept] // 20_000
    return cells, contig, observed, expected, cell[kept], middle


def test_known_bias_is_recovered_and_removed():
    def truth(gc):
        return np.exp(4 * (gc - 0.45))

    cells, contig, observed, expected, cell, middle = simulate(truth)
    bias = gb.estimate_bias(observed, expected, cells, 5, 0.01, 10)
    common = expected > 500
    ratio = bias[common] / truth(cells.gc[common])
    assert np.std(np.log(ratio)) < 0.03

    weight = gb.weights(bias, 5)
    assert weight[cell].sum() == pytest.approx(len(cell), rel=0.01)
    mappable, gc = contig.bins(20_000)
    raw = np.bincount(middle, minlength=100)
    corrected = np.bincount(middle, weight[cell], minlength=100)
    assert gb.explained_by_gc(raw / mappable, gc / mappable) > 0.9
    assert gb.explained_by_gc(corrected / mappable, gc / mappable) < 0.15


def test_no_bias_stays_near_one():
    cells, _, observed, expected, *_ = simulate(lambda gc: np.ones_like(gc))
    bias = gb.estimate_bias(observed, expected, cells, 5, 0.01, 10)
    assert gb.bias_strength(bias, expected) < 1.02


def test_rare_cells_and_cap():
    cells = gb.Cells(101, 110)
    zero = np.zeros(cells.n)
    assert (gb.estimate_bias(zero, zero, cells, 5, 0.01, 10) == 1).all()
    assert gb.weights(np.array([0.01, 0.5, 2]), 5).tolist() == [5, 2, 0.5]


def test_figure_is_written(tmp_path):
    samples = [{"sample_id": s, "library_prep": lib, "condition": c, "gc_explains_raw": 0.6,
                "gc_explains_corrected": 0.05}
               for s, lib, c in [("a", "double_stranded", "healthy"), ("b", "single_stranded", "cancer")]]
    curve = np.where(np.abs(np.arange(101) - 45) < 25, np.exp(np.arange(101) / 100), np.nan)
    gc_bias(samples, {"a": curve, "b": curve**2}, tmp_path / "f.png")
    assert (tmp_path / "f.png").stat().st_size > 10_000
