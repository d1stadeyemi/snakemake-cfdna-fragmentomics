from cfdnafrag.inventory import sample_flags

BASE = {"expected_fragments": "100", "expected_fragments_hg19": "102", "library_prep": "double_stranded"}


def flags(total=None, **change):
    return sample_flags(BASE | change, total, 0.05, 0.01)


def test_clean_sample():
    assert flags() == flags(100) == []


def test_flags():
    assert flags(expected_fragments_hg19="200") == ["builds_disagree"]
    assert flags(expected_fragments_hg19="NA") == ["build_not_checked"]
    assert flags(90) == ["count_differs_from_source"]
    assert flags(library_prep="unknown") == ["library_unknown"]
