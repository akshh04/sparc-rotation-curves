"""Parameter recovery on synthetic curves, and the SPARC loader on real data."""

from pathlib import Path

import numpy as np
import pytest

from sparcfit import data
from sparcfit.data import Galaxy
from sparcfit.fit import fit_galaxy
from sparcfit.models import MODELS


def synthetic(model_key, params, ups_disk=0.5, noise=2.0, seed=1):
    rng = np.random.default_rng(seed)
    r = np.linspace(0.5, 25.0, 40)
    v_disk = 120.0 * np.sqrt(r / 3.0) * np.exp(-r / 6.0)  # toy exponential-ish disk at Y=1
    v_gas = 25.0 * (1 - np.exp(-r / 4.0))
    v_bul = np.zeros_like(r)
    v2 = MODELS[model_key].v2(r, *params) + v_gas**2 + ups_disk * v_disk**2
    v_true = np.sqrt(v2)
    err = np.full_like(r, noise)
    return Galaxy("synthetic", 10.0, r, v_true + rng.normal(0, noise, r.size), err, v_gas, v_disk, v_bul)


@pytest.mark.parametrize(
    "key, truth",
    [
        ("iso", (5e7, 2.5)),
        ("nfw", (140.0, 8.0)),
        ("burkert", (3e7, 4.0)),
    ],
)
def test_recovers_parameters(key, truth):
    gal = synthetic(key, truth)
    res = fit_galaxy(gal, key, ml="fixed")
    got = np.array(list(res.params.values()))
    assert np.allclose(got, truth, rtol=0.15), (got, truth)
    assert 0.5 < res.chi2_red < 1.8


def test_true_model_wins_cusp_vs_core():
    """A cored (Burkert) galaxy should be fit better by Burkert than NFW."""
    gal = synthetic("burkert", (5e7, 3.0), noise=1.5)
    bur = fit_galaxy(gal, "burkert", ml="fixed")
    nfw = fit_galaxy(gal, "nfw", ml="fixed")
    assert bur.bic < nfw.bic


def test_signed_baryon_square():
    r = np.array([1.0, 2.0])
    gal = Galaxy("t", 1.0, r, r, r, np.array([-3.0, 4.0]), np.array([2.0, 2.0]), np.zeros(2))
    np.testing.assert_allclose(gal.v_baryon_sq(0.5, 0.7), [-9 + 2, 16 + 2])


DATA_DIR = data.DEFAULT_DATA_DIR
needs_data = pytest.mark.skipif(
    not (DATA_DIR / "rotmod" / "NGC3198_rotmod.dat").exists(),
    reason="SPARC data not downloaded (python -m sparcfit fetch)",
)


@needs_data
def test_loader_ngc3198():
    gal = data.load_galaxy("NGC3198")
    assert gal.distance == 13.8
    assert len(gal.r) == 43
    assert gal.meta["Q"] == 1 and gal.meta["Inc"] == 73.0 and gal.meta["Vflat"] == 150.1
    assert not gal.has_bulge


@needs_data
def test_table_has_all_galaxies():
    table = data.read_table()
    assert len(table) == 175
    assert set(table) == set(data.galaxy_names())


@needs_data
def test_ngc3198_nfw_matches_literature():
    """THINGS (de Blok et al. 2008) finds c ~ 10 and V200 ~ 110 km/s for NGC 3198."""
    res = fit_galaxy(data.load_galaxy("NGC3198"), "nfw")
    assert 90 < res.params["V200"] < 135
    assert 6 < res.params["c"] < 15
