"""Check the analytic halo formulas against direct numerical integration."""

import numpy as np
import pytest
from scipy.integrate import quad

from sparcfit import models as m

RADII = [0.1, 0.7, 3.0, 12.0, 60.0]


def numeric_mass(rho, r, *p):
    val, _ = quad(lambda x: 4 * np.pi * x**2 * rho(x, *p), 0, r, limit=200, epsrel=1e-10)
    return val


@pytest.mark.parametrize("r", RADII)
def test_iso_mass(r):
    rho0, rc = 3e7, 2.0
    expected = numeric_mass(m.rho_iso, r, rho0, rc)
    assert m.v2_iso(r, rho0, rc) == pytest.approx(m.G * expected / r, rel=1e-8)


@pytest.mark.parametrize("r", RADII)
def test_nfw_mass(r):
    rhos, rs = 5e6, 8.0
    assert m.mass_nfw(r, rhos, rs) == pytest.approx(numeric_mass(m.rho_nfw, r, rhos, rs), rel=1e-7)


@pytest.mark.parametrize("r", RADII)
def test_burkert_mass(r):
    rho0, r0 = 2e7, 3.0
    assert m.mass_burkert(r, rho0, r0) == pytest.approx(numeric_mass(m.rho_burkert, r, rho0, r0), rel=1e-8)


@pytest.mark.parametrize("alpha", [0.12, 0.17, 0.5, 1.5])
@pytest.mark.parametrize("r", RADII)
def test_einasto_mass(r, alpha):
    rho2, r2 = 1e6, 10.0
    expected = numeric_mass(m.rho_einasto, r, rho2, r2, alpha)
    assert m.mass_einasto(r, rho2, r2, alpha) == pytest.approx(expected, rel=1e-7)


def test_nfw_v200_definition():
    """The mean density inside R200 is 200 rho_crit and V(R200) = V200."""
    v200, c = 150.0, 9.0
    r200 = v200 / (10 * m.H0)
    assert np.sqrt(m.v2_nfw(r200, v200, c)) == pytest.approx(v200, rel=1e-12)
    d = m.nfw_derived(v200, c)
    mean_density = d["M200_Msun"] / (4 / 3 * np.pi * r200**3)
    assert mean_density == pytest.approx(200 * m.RHO_CRIT, rel=1e-10)


def test_rho_crit_value():
    # 277.5 h^2 Msun/kpc^3 with h = 0.73
    assert m.RHO_CRIT == pytest.approx(277.5 * 0.73**2, rel=2e-3)
