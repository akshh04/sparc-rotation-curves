"""Fit halo models to a SPARC rotation curve and compare them.

Model:  V_model^2(r) = V_halo^2(r) + V_gas|V_gas| + Yd V_disk|V_disk| + Yb V_bul|V_bul|

Stellar mass-to-light ratios (Upsilon, 3.6 micron) are handled two ways:
  * ``ml="fixed"``: Yd = 0.5, Yb = 0.7 (Lelli et al. 2016 / McGaugh & Schombert 2014).
  * ``ml="prior"``: Yd, Yb are free with a log-normal prior of 0.1 dex around those
    values (as in Li et al. 2020), added to chi^2 as extra residuals.

Models are compared with AIC and BIC computed from the total chi^2 (data + prior
penalty), so every halo model is judged on the same footing.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy.optimize import least_squares

from .data import Galaxy
from .models import MODELS, HaloModel, nfw_derived

UPS_DISK0 = 0.5
UPS_BUL0 = 0.7
UPS_SIGMA_DEX = 0.1
UPS_BOUNDS = (0.05, 2.0)


@dataclass
class FitResult:
    galaxy: str
    model: str
    ml: str
    params: dict  # physical halo parameters
    param_err: dict  # 1-sigma, from the covariance in fit space (NaN if unconstrained)
    ups_disk: float
    ups_bul: float
    chi2: float  # data-only chi^2
    chi2_total: float  # chi^2 + prior penalty
    n_data: int
    n_free: int
    success: bool
    derived: dict = field(default_factory=dict)

    @property
    def dof(self) -> int:
        return max(self.n_data - self.n_free, 1)

    @property
    def chi2_red(self) -> float:
        return self.chi2 / self.dof

    @property
    def aic(self) -> float:
        return self.chi2_total + 2 * self.n_free

    @property
    def bic(self) -> float:
        return self.chi2_total + self.n_free * np.log(self.n_data)

    def as_dict(self) -> dict:
        return {
            "galaxy": self.galaxy,
            "model": self.model,
            "ml": self.ml,
            "params": self.params,
            "param_err": self.param_err,
            "ups_disk": self.ups_disk,
            "ups_bul": self.ups_bul,
            "chi2": self.chi2,
            "chi2_red": self.chi2_red,
            "aic": self.aic,
            "bic": self.bic,
            "n_data": self.n_data,
            "n_free": self.n_free,
            "success": self.success,
            "derived": self.derived,
        }


def model_velocity(gal: Galaxy, model: HaloModel, params, ups_disk, ups_bul, r=None):
    """Total model rotation velocity (km/s) at radii ``r`` (defaults to data radii)."""
    if r is None:
        vbar2 = gal.v_baryon_sq(ups_disk, ups_bul)
        r = gal.r
    else:
        vbar2 = np.interp(r, gal.r, gal.v_baryon_sq(ups_disk, ups_bul))
    v2 = model.v2(r, *params) + vbar2
    return np.sqrt(np.clip(v2, 0.0, None))


def fit_galaxy(
    gal: Galaxy,
    model_key: str,
    ml: str = "prior",
    n_starts: int = 12,
    seed: int = 0,
) -> FitResult:
    """Least-squares fit of one halo model, with random restarts."""
    if ml not in ("prior", "fixed"):
        raise ValueError("ml must be 'prior' or 'fixed'")
    model = MODELS[model_key]
    lo_h, hi_h = model.fit_bounds()
    n_h = len(lo_h)
    fit_bul = ml == "prior" and gal.has_bulge
    fit_disk = ml == "prior"

    lo = list(lo_h)
    hi = list(hi_h)
    if fit_disk:
        lo.append(np.log10(UPS_BOUNDS[0]))
        hi.append(np.log10(UPS_BOUNDS[1]))
    if fit_bul:
        lo.append(np.log10(UPS_BOUNDS[0]))
        hi.append(np.log10(UPS_BOUNDS[1]))
    lo, hi = np.array(lo), np.array(hi)

    r, v, e = gal.r, gal.v_obs, gal.v_err
    e = np.where(e > 0, e, np.nanmedian(e[e > 0]) if np.any(e > 0) else 1.0)

    def unpack(q):
        halo = model.to_physical(q[:n_h])
        i = n_h
        yd = UPS_DISK0
        yb = UPS_BUL0
        if fit_disk:
            yd = 10.0 ** q[i]
            i += 1
        if fit_bul:
            yb = 10.0 ** q[i]
        return halo, yd, yb

    def residuals(q):
        halo, yd, yb = unpack(q)
        vm = model_velocity(gal, model, halo, yd, yb)
        res = [(v - vm) / e]
        if fit_disk:
            res.append([(np.log10(yd) - np.log10(UPS_DISK0)) / UPS_SIGMA_DEX])
        if fit_bul:
            res.append([(np.log10(yb) - np.log10(UPS_BUL0)) / UPS_SIGMA_DEX])
        return np.concatenate(res)

    rng = np.random.default_rng(seed)
    starts = [0.5 * (lo + hi)]
    if fit_disk:
        starts[0][n_h] = np.log10(UPS_DISK0)
    if fit_bul:
        starts[0][-1] = np.log10(UPS_BUL0)
    for _ in range(n_starts - 1):
        s = rng.uniform(lo, hi)
        if fit_disk:
            s[n_h] = np.log10(UPS_DISK0) + rng.normal(0, UPS_SIGMA_DEX)
        if fit_bul:
            s[-1] = np.log10(UPS_BUL0) + rng.normal(0, UPS_SIGMA_DEX)
        starts.append(np.clip(s, lo + 1e-9, hi - 1e-9))

    best = None
    for s in starts:
        try:
            sol = least_squares(residuals, s, bounds=(lo, hi), method="trf", x_scale="jac", max_nfev=4000)
        except (ValueError, FloatingPointError):
            continue
        if not np.isfinite(sol.cost):
            continue
        if best is None or sol.cost < best.cost:
            best = sol
    if best is None:
        raise RuntimeError(f"All fits failed for {gal.name} / {model_key}")

    halo, yd, yb = unpack(best.x)
    vm = model_velocity(gal, model, halo, yd, yb)
    chi2 = float(np.sum(((v - vm) / e) ** 2))
    chi2_total = float(2.0 * best.cost)

    errs = _param_errors(best, model, n_h)
    derived = {}
    if model_key == "nfw":
        derived = nfw_derived(*halo)

    return FitResult(
        galaxy=gal.name,
        model=model_key,
        ml=ml,
        params=dict(zip(model.params, map(float, halo))),
        param_err=dict(zip(model.params, errs)),
        ups_disk=float(yd),
        ups_bul=float(yb) if gal.has_bulge else float("nan"),
        chi2=chi2,
        chi2_total=chi2_total,
        n_data=len(r),
        n_free=len(best.x),
        success=bool(best.success),
        derived=derived,
    )


def _param_errors(sol, model: HaloModel, n_h: int) -> list[float]:
    """1-sigma halo-parameter errors from (J^T J)^-1, mapped to physical units.

    Parameters pinned to a bound, or in a degenerate direction, get NaN.
    """
    J = sol.jac
    try:
        cov = np.linalg.inv(J.T @ J)
    except np.linalg.LinAlgError:
        return [float("nan")] * n_h
    out = []
    span = np.array(model.fit_bounds()[1]) - np.array(model.fit_bounds()[0])
    lo, hi = model.fit_bounds()
    for i in range(n_h):
        var = cov[i, i]
        q = sol.x[i]
        at_bound = min(q - lo[i], hi[i] - q) < 1e-3 * span[i]
        if not np.isfinite(var) or var <= 0 or at_bound:
            out.append(float("nan"))
            continue
        sig = float(np.sqrt(var))
        if model.log[i]:
            out.append(float(np.log(10) * 10.0**q * sig))  # linearised
        else:
            out.append(sig)
    return out


def fit_all_models(gal: Galaxy, ml: str = "prior", models=None) -> dict[str, FitResult]:
    keys = models or list(MODELS)
    return {k: fit_galaxy(gal, k, ml=ml) for k in keys}


def compare(results: dict[str, FitResult], criterion: str = "bic") -> list[tuple[str, float]]:
    """Models sorted best-first, with Delta(criterion) relative to the best."""
    vals = {k: getattr(r, criterion) for k, r in results.items()}
    best = min(vals.values())
    return sorted(((k, float(v - best)) for k, v in vals.items()), key=lambda kv: kv[1])
