"""Check relative vorticity against the signed wind profile in metres."""

import sys
from unittest.mock import patch

import numpy as np
import pytest

from wind import windmodels as wm


@pytest.mark.parametrize("latitude", [-20., 20.])
@pytest.mark.parametrize("model", [
    wm.HollandWindProfile, wm.PowellWindProfile,
    wm.WilloughbyWindProfile, wm.SchloemerWindProfile,
])
def test_relative_vorticity(model, latitude):
    args = (latitude, 130., 100800., 96000., 30000.)
    profile = model(*args, 1.3) if model is wm.HollandWindProfile else model(*args)
    # Stay clear of the join at rMax. Include the far field, where
    # relative vorticity can have the opposite sign to f.
    r = profile.rMax * np.array([0.1, 0.5, 0.95, 1.05, 2., 5., 10., 20.])
    h = r * 1.e-5
    with patch.dict(sys.modules, {"wind._windmodels": None}):
        dv = (profile.velocity(r + h) - profile.velocity(r - h)) / (2 * h)
        expected = profile.velocity(r) / r + dv
        actual = profile.vorticity(r)
    np.testing.assert_allclose(actual, expected, rtol=1.e-7, atol=1.e-12)
    # Also exercise the extension when installed.
    np.testing.assert_allclose(profile.vorticity(r), expected,
                               rtol=1.e-7, atol=1.e-12)


@pytest.mark.parametrize("latitude", [-20., 20.])
def test_compiled_kepert_matches_python(latitude):
    pytest.importorskip("wind._windmodels")
    profile = wm.HollandWindProfile(latitude, 130., 100800., 96000., 30000., 1.3)
    model = wm.KepertWindField(profile)
    r = profile.rMax * np.array([0.5, 1., 1.2, 2., 5., 10., 20.])
    lam = np.linspace(-np.pi, np.pi, r.size)
    with patch.dict(sys.modules, {"wind._windmodels": None}):
        expected = model.field(r, lam, 5., 0.45)
    actual = model.field(r, lam, 5., 0.45)
    np.testing.assert_allclose(actual, expected, rtol=1.e-11, atol=1.e-11)
