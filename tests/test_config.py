"""The shipped configs are valid, and common mistakes are caught."""
import csv
from pathlib import Path

import jsonschema
import pytest
import yaml

from cfdnafrag.settings import SettingsError, check_features, check_qc_limits, select_samples

REPO = Path(__file__).resolve().parents[1]


def load(path):
    return yaml.safe_load((REPO / path).read_text())


def check(data, name):
    jsonschema.validate(data, load(f"workflow/schemas/{name}.schema.yaml"))


@pytest.fixture
def features():
    return load("config/features.yaml")


@pytest.fixture
def rows():
    with open(REPO / "config/samples.tsv") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


@pytest.mark.parametrize("name", ["config", "test"])
def test_shipped_configs(name, rows):
    cfg = load(f"config/{name}.yaml")
    check(cfg, "config")
    assert select_samples([r["sample_id"] for r in rows], cfg["sample_subset"])


def test_shipped_features_and_samples(features, rows):
    check(features, "features")
    check_features(features)
    for row in rows:
        check(row, "samples")


def test_shipped_tf_datasets(features):
    with open(REPO / "config/tf_datasets.tsv") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    for row in rows:
        check(row, "tf_datasets")
    assert {r["tf"] for r in rows} == set(features["transcription_factors"])
    # One motif per factor: different motifs have different centres.
    assert len({(r["tf"], r["jaspar_id"]) for r in rows}) == len({r["tf"] for r in rows})


def test_shipped_qc_limits():
    limits = load("config/qc.yaml")
    check(limits, "qc")
    check_qc_limits(limits)
    limits["any_library"]["low_mapq"]["warn"] = [0, 0.9]
    with pytest.raises(SettingsError, match="low_mapq"):
        check_qc_limits(limits)


def test_unknown_config_key():
    cfg = load("config/test.yaml") | {"sede": 1}
    with pytest.raises(jsonschema.ValidationError, match="sede"):
        check(cfg, "config")


def test_unknown_nested_feature_key(features):
    features["wps"]["long"]["windw"] = features["wps"]["long"].pop("window")
    with pytest.raises(jsonschema.ValidationError, match="windw"):
        check(features, "features")


@pytest.mark.parametrize("column, value", [
    ("condition", "helthy"), ("assembly", "GRCh37"), ("file_bytes", "abc"),
    ("expected_fragments", "many"), ("source_url", "ftp://x"),
])
def test_bad_sample_values(rows, column, value):
    with pytest.raises(jsonschema.ValidationError):
        check(rows[0] | {column: value}, "samples")


def test_reversed_range(features):
    features["short_long_ratio"]["short"] = [150, 100]
    with pytest.raises(SettingsError, match="low to high"):
        check_features(features)


def test_range_outside_analysed(features):
    features["wps"]["short"]["fragment"] = [10, 80]
    with pytest.raises(SettingsError, match="outside"):
        check_features(features)


def test_overlapping_length_classes(features):
    features["short_long_ratio"]["long"] = [150, 220]
    with pytest.raises(SettingsError, match="overlap"):
        check_features(features)


def test_select_samples():
    assert select_samples(["a", "b", "c"], []) == ["a", "b", "c"]
    assert select_samples(["a", "b", "c"], ["c", "a"]) == ["a", "c"]
    with pytest.raises(SettingsError, match="not in the sheet"):
        select_samples(["a"], ["z"])
    with pytest.raises(SettingsError, match="duplicate"):
        select_samples(["a", "a"], [])


def test_factor_in_two_groups(features):
    features["factor_sites"]["breast"].append("SPI1")
    with pytest.raises(SettingsError, match="exactly one group"):
        check_features(features)


def test_centre_must_be_clear_of_unmappable_bases(features):
    features["factor_sites"]["clear_centre"] = 100
    with pytest.raises(SettingsError, match="clear_centre"):
        check_features(features)
