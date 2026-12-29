import hashlib

import pytest

from cfdnafrag.checksums import ChecksumError, compare, main


def test_compare():
    assert compare("a", "x", {}) == "new"
    assert compare("a", "x", {"a": "x"}) == "match"
    with pytest.raises(ChecksumError, match="differs"):
        compare("a", "x", {"a": "y"})


def test_command(tmp_path):
    data, table, out = tmp_path / "f", tmp_path / "t.tsv", tmp_path / "o.tsv"
    data.write_bytes(b"abc")
    table.write_text(f"name\tsha256\nf\t{hashlib.sha256(b'abc').hexdigest()}\n")
    args = ["f", str(data), "--table", str(table), "--out", str(out)]
    assert main(args) == 0
    assert out.read_text().splitlines()[1].endswith("\t3\tmatch")
    data.write_bytes(b"abd")
    out.unlink()
    assert main(args) == 1
    assert not out.exists()
