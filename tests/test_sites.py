import gzip

import pytest

from cfdnafrag.sites import Regions, Site, merge_datasets, read_motif_bed, read_tss, write_bed


def test_regions_are_half_open():
    r = Regions([("chr1", 10, 20), ("chr1", 15, 30), ("chr2", 5, 6)])
    assert [("chr1", p) in r for p in (9, 10, 29, 30)] == [False, True, True, False]
    assert ("chr3", 1) not in r


def test_tss_strand_and_filters(tmp_path):
    def line(chrom, start, end, strand, gene, biotype="protein_coding", tag="Ensembl_canonical"):
        return (f'{chrom}\tX\ttranscript\t{start}\t{end}\t.\t{strand}\t.\tgene_id "{gene}"; '
                f'gene_type "{biotype}"; gene_name "N{gene}"; tag "basic"; tag "{tag}";\n')

    gtf = tmp_path / "g.gtf.gz"
    with gzip.open(gtf, "wt") as fh:
        fh.write("##header\n" + line("chr1", 101, 200, "+", "A") + line("chr1", 101, 200, "-", "B")
                 + line("chrX", 1, 9, "+", "C") + line("chr1", 1, 9, "+", "D", biotype="lncRNA")
                 + line("chr1", 1, 9, "+", "A", tag="other"))
    assert [(s.pos, s.strand, s.name) for s in read_tss(gtf)] == [(100, "+", "A|NA"), (199, "-", "B|NB")]


def test_merge_counts_datasets_not_lines():
    a = [("chr1", 100, "+"), ("chr1", 101, "+"), ("chr1", 500, "-")]
    b = [("chr1", 101, "+"), ("chrX", 5, "+")]
    assert merge_datasets([a, b], "T") == [
        Site("chr1", 101, "+", "T", 2), Site("chr1", 500, "-", "T", 1)]


def test_merge_does_not_chain():
    # 0, 8 and 16 are each within 10 bp of the next, but 16 is not within 10 of 0.
    sites = merge_datasets([[("chr1", p, "+") for p in (0, 8, 16)]], "T")
    assert [s.pos for s in sites] == [0, 16]


def test_merge_ignores_dataset_order():
    a, b = [("chr1", 100, "+")], [("chr1", 104, "-")]
    assert merge_datasets([a, b], "T") == merge_datasets([b, a], "T")


def test_motif_bed(tmp_path):
    bed = tmp_path / "x.bed"
    bed.write_text("chr1\t10\t21\tn\t0\t+\n")
    assert read_motif_bed(bed) == [("chr1", 15, "+")]
    bed.write_text("<html>not found</html>\n")
    with pytest.raises(ValueError, match="line 1"):
        read_motif_bed(bed)


def test_write_bed_is_sorted(tmp_path):
    out = tmp_path / "o.bed"
    assert write_bed([Site("chr1", 9, "+", "T", 2), Site("chr1", 3, "-", "T", 1)], out) == 2
    assert out.read_text() == "chr1\t3\t4\tT\t1\t-\nchr1\t9\t10\tT\t2\t+\n"
