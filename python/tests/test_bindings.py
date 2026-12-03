import math

import numpy as np
import pytest

import meshkit


def test_cube_info():
    V, F = meshkit.cube()
    assert V.shape == (8, 3) and F.shape == (12, 3)
    info = meshkit.info(V, F)
    assert info["watertight"]
    assert info["genus"] == 0
    assert math.isclose(info["area"], 6.0)
    assert math.isclose(info["volume"], 1.0)


def test_simplify_and_smooth_round_trip(tmp_path):
    V, F = meshkit.icosphere(level=3)
    V2, F2 = meshkit.simplify(V, F, ratio=0.25)
    assert len(F2) <= 320
    assert meshkit.info(V2, F2)["watertight"]

    V3, F3 = meshkit.smooth(V2 + 0.01, F2, method="taubin", iterations=5)
    np.testing.assert_array_equal(F3, F2)

    path = tmp_path / "sphere.obj"
    meshkit.save(str(path), V3, F3)
    V4, F4 = meshkit.load(str(path))
    np.testing.assert_allclose(V4, V3, atol=1e-6)
    np.testing.assert_array_equal(F4, F3)


def test_errors():
    V, F = meshkit.cube()
    with pytest.raises(ValueError):
        meshkit.simplify(V, F)  # neither ratio nor faces
    with pytest.raises(ValueError):
        meshkit.info(V, np.array([[0, 1, 99]]))  # index out of range
