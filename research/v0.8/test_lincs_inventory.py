"""Software checks only; no experimental measurements in fixtures."""
import math
import pytest
from lincs_inventory import finite, check, run

def test_finite():
    assert finite(1) and finite(1.25)
    assert not finite(float("nan")) and not finite(float("inf"))
    assert not finite(None) and not finite("1")

def test_error_code():
    check(0)
    with pytest.raises(ValueError):
        check(-1)

def test_wrong_manifest(tmp_path):
    (tmp_path/"Screen1.xls").write_bytes(b"fixture")
    with pytest.raises(ValueError,match="Fingerprint mismatch"):
        run(tmp_path,{"files":[{"filename":"Screen1.xls","sha256":"0"*64}]})
    with pytest.raises(ValueError,match="Unexpected"):
        run(tmp_path,{"files":[]})
