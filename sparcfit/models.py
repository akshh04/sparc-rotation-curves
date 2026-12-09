"""Dark-matter halo models: circular velocity V_halo(r).

Units: r in kpc, velocities in km/s, densities in Msun/kpc^3, masses in Msun.
Each model is fit in a transformed parameter space (mostly log10) with bounds,
which keeps the optimiser well behaved over many decades.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable

import numpy as np
from scipy.special import gammainc, gammaln

G = 4.30091e-6  # gravitational constant, kpc (km/s)^2 / Msun
H0 = 73.0 / 1000.0  # Hubble constant in km/s/kpc (SPARC uses H0 = 73 km/s/Mpc)
RHO_CRIT = 3.0 * H0**2 / (8.0 * np.pi * G)  # Msun/kpc^3


# --------------------------------------------------------------------------
# Enclosed masses / circular velocities
# --------------------------------------------------------------------------

def v2_iso(r, rho0, rc):
    """Pseudo-isothermal sphere, rho = rho0 / (1 + (r/rc)^2). Cored."""
    x = r / rc
    return 4.0 * np.pi * G * rho0 * rc**2 * (1.0 - np.arctan(x) / x)


def mass_nfw(r, rhos, rs):
    x = r / rs
    return 4.0 * np.pi * rhos * rs**3 * (np.log1p(x) - x / (1.0 + x))


def v2_nfw(r, v200, c):
    """NFW halo (Navarro, Frenk & White 1997) in terms of V200 and concentration.

    R200 is the radius enclosing a mean density of 200 rho_crit:
    V200 = 10 H0 R200.
    """
    r200 = v200 / (10.0 * H0)
    rs = r200 / c
    x = r / rs
    mu = lambda y: np.log1p(y) - y / (1.0 + y)  # noqa: E731
    return v200**2 * (r200 / r) * mu(x) / mu(c)


def mass_burkert(r, rho0, r0):
    x = r / r0
    return np.pi * rho0 * r0**3 * (2.0 * np.log1p(x) + np.log1p(x**2) - 2.0 * np.arctan(x))


def v2_burkert(r, rho0, r0):
    """Burkert (1995) cored halo, rho = rho0 r0^3 / ((r + r0)(r^2 + r0^2))."""
    return G * mass_burkert(r, rho0, r0) / r


def mass_einasto(r, rho2, r2, alpha):
    """Mass inside r for rho = rho2 exp(-(2/alpha)((r/r2)^alpha - 1))."""
    a = 3.0 / alpha
    s = (2.0 / alpha) * (r / r2) ** alpha
    log_pref = (
        np.log(4.0 * np.pi * rho2 * r2**3)
        + 2.0 / alpha
        - np.log(alpha)
        + a * np.log(alpha / 2.0)
        + gammaln(a)
    )
    return np.exp(log_pref) * gammainc(a, s)


def v2_einasto(r, rho2, r2, alpha):
    """Einasto (1965) profile; alpha ~ 0.17 for simulated LCDM halos."""
    return G * mass_einasto(r, rho2, r2, alpha) / r


# Densities, used in tests to check the enclosed-mass formulas numerically.
def rho_iso(r, rho0, rc):
    return rho0 / (1.0 + (r / rc) ** 2)


def rho_nfw(r, rhos, rs):
    x = r / rs
    return rhos / (x * (1.0 + x) ** 2)


def rho_burkert(r, rho0, r0):
    return rho0 * r0**3 / ((r + r0) * (r**2 + r0**2))


def rho_einasto(r, rho2, r2, alpha):
    return rho2 * np.exp(-(2.0 / alpha) * ((r / r2) ** alpha - 1.0))


# --------------------------------------------------------------------------
# Model registry
# --------------------------------------------------------------------------

@dataclass(frozen=True)
class HaloModel:
    key: str
    label: str
    params: tuple[str, ...]  # physical parameter names
    units: tuple[str, ...]
    log: tuple[bool, ...]  # fit this parameter in log10?
    lower: tuple[float, ...]  # bounds in physical units
    upper: tuple[float, ...]
    v2: Callable
    color: str
    description: str

    def to_physical(self, q):
        return np.array([10.0**v if lg else v for v, lg in zip(q, self.log)])

    def to_fit(self, p):
        return np.array([np.log10(v) if lg else v for v, lg in zip(p, self.log)])

    def fit_bounds(self):
        lo = self.to_fit(self.lower)
        hi = self.to_fit(self.upper)
        return lo, hi


MODELS: dict[str, HaloModel] = {
    "iso": HaloModel(
        key="iso",
        label="Pseudo-isothermal",
        params=("rho0", "rc"),
        units=("Msun/kpc^3", "kpc"),
        log=(True, True),
        lower=(1e4, 0.01),
        upper=(1e11, 200.0),
        v2=v2_iso,
        color="#257de0",
        description="Cored sphere, rho = rho0 / (1 + (r/rc)^2)",
    ),
    "nfw": HaloModel(
        key="nfw",
        label="NFW",
        params=("V200", "c"),
        units=("km/s", ""),
        log=(True, True),
        lower=(10.0, 1.0),
        upper=(500.0, 100.0),
        v2=v2_nfw,
        color="#f47230",
        description="Cuspy LCDM halo, rho ~ r^-1 inside, r^-3 outside",
    ),
    "burkert": HaloModel(
        key="burkert",
        label="Burkert",
        params=("rho0", "r0"),
        units=("Msun/kpc^3", "kpc"),
        log=(True, True),
        lower=(1e4, 0.01),
        upper=(1e11, 200.0),
        v2=v2_burkert,
        color="#00b894",
        description="Cored halo with NFW-like r^-3 outskirts",
    ),
    "einasto": HaloModel(
        key="einasto",
        label="Einasto",
        params=("rho_-2", "r_-2", "alpha"),
        units=("Msun/kpc^3", "kpc", ""),
        log=(True, True, False),
        lower=(1e3, 0.1, 0.05),
        upper=(1e11, 500.0, 2.0),
        v2=v2_einasto,
        color="#f2a600",
        description="Log-slope varies as r^alpha; cusp or core set by alpha",
    ),
}


def nfw_derived(v200: float, c: float) -> dict:
    r200 = v200 / (10.0 * H0)
    m200 = v200**2 * r200 / G
    return {"R200_kpc": r200, "M200_Msun": m200, "rs_kpc": r200 / c}
