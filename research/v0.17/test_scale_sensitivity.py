import numpy as np
import pytest
from scale_sensitivity import score_trace, verify

def test_scale_identity_and_invariance():
    t = np.arange(0, 97, 3)
    y = np.linspace(10, 30, len(t))
    a = score_trace(t, y, 0)
    b = score_trace(t, 100*y, 0)
    assert np.allclose(a["early_median_mae"], a["anchor_mae"]/a["scale_ratio"])
    assert np.allclose(a["anchor_mae"], b["anchor_mae"])
    assert np.allclose(a["early_median_mae"], b["early_median_mae"])

def test_insufficient_coverage():
    assert score_trace([0, 3, 6], [1, 2, 3], 0) is None

def test_invalid_measurement_grid():
    with pytest.raises(ValueError):
        score_trace([0, 0], [1, 2], 0)

def test_fingerprint_rejection(tmp_path):
    p = tmp_path/"fixture"
    p.write_bytes(b"fixture")
    with pytest.raises(ValueError, match="Fingerprint mismatch"):
        verify(p, "0"*64)
