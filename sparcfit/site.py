"""Write the static results site (GitHub Pages friendly).

Layout of the output folder:
  index.html, assets/style.css, assets/app.js   copied from sparcfit/web/
  assets/data.js                                 every galaxy's data and fits
  results.json, results.csv                      downloadable fit summaries
  plots/<galaxy>.png                             static figures (from plot.py)
"""

from __future__ import annotations

import csv
import json
import math
import shutil
from pathlib import Path

import numpy as np

from .data import Galaxy
from .fit import FitResult, model_velocity
from .models import MODELS

WEB_DIR = Path(__file__).parent / "web"


def _clean(obj):
    """Replace NaN/inf with None so the output is valid JSON."""
    if isinstance(obj, float):
        return obj if math.isfinite(obj) else None
    if isinstance(obj, dict):
        return {k: _clean(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_clean(v) for v in obj]
    return obj


def _r(a, nd=1):
    return [round(float(x), nd) for x in a]


def galaxy_curves(gal: Galaxy, results: dict[str, FitResult], best: str, n_grid: int = 70) -> dict:
    """Observed curve, baryonic components and every model curve, for the interactive charts."""
    best_fit = results[best]
    yd = best_fit.ups_disk
    yb = best_fit.ups_bul if gal.has_bulge else 0.0
    grid = np.linspace(gal.r.min(), gal.r.max(), n_grid)
    curves, at_obs = {}, {}
    for key, res in results.items():
        params = list(res.params.values())
        ub = res.ups_bul if gal.has_bulge else 0.0
        curves[key] = _r(model_velocity(gal, MODELS[key], params, res.ups_disk, ub, r=grid))
        at_obs[key] = _r(model_velocity(gal, MODELS[key], params, res.ups_disk, ub))
    vbar = np.sqrt(np.clip(gal.v_baryon_sq(yd, yb), 0, None))
    return {
        "obs": {"r": _r(gal.r, 2), "v": _r(gal.v_obs), "e": _r(gal.v_err)},
        "bar": {
            "gas": _r(gal.v_gas),
            "disk": _r(np.sqrt(yd) * gal.v_disk),
            "bul": _r(np.sqrt(yb) * gal.v_bul) if gal.has_bulge else None,
            "total": _r(vbar),
            "ups_disk": round(yd, 3),
            "ups_bul": round(yb, 3) if gal.has_bulge else None,
        },
        "grid": _r(grid, 3),
        "curves": curves,
        "at_obs": at_obs,
    }


def write_outputs(rows: list[dict], out_dir: Path, settings: dict):
    out_dir = Path(out_dir)
    (out_dir / "assets").mkdir(parents=True, exist_ok=True)
    rows = _clean(rows)
    models = _model_info()

    lean = [{k: v for k, v in row.items() if k != "curves"} for row in rows]
    (out_dir / "results.json").write_text(
        json.dumps({"settings": settings, "models": models, "galaxies": lean}, indent=1), encoding="utf-8"
    )
    _write_csv(lean, out_dir / "results.csv")

    site_rows = []
    for row in rows:
        r = dict(row)
        r["fits"] = {
            k: {f: m[f] for f in ("chi2_red", "aic", "bic", "ups_disk", "ups_bul", "params", "param_err", "derived")}
            for k, m in row["models"].items()
        }
        del r["models"]
        r.update(r.pop("curves"))
        site_rows.append(r)
    payload = {"settings": settings, "models": models, "galaxies": site_rows}
    js = "window.SPARC = " + json.dumps(payload, separators=(",", ":")) + ";\n"
    (out_dir / "assets" / "data.js").write_text(js, encoding="utf-8")

    shutil.copyfile(WEB_DIR / "index.html", out_dir / "index.html")
    shutil.copyfile(WEB_DIR / "style.css", out_dir / "assets" / "style.css")
    shutil.copyfile(WEB_DIR / "app.js", out_dir / "assets" / "app.js")
    (out_dir / ".nojekyll").write_text("", encoding="utf-8")


def _model_info():
    return {
        k: {"label": m.label, "color": m.color, "params": list(m.params), "units": list(m.units),
            "log": list(m.log), "lower": list(m.lower), "upper": list(m.upper),
            "description": m.description}
        for k, m in MODELS.items()
    }


def _write_csv(rows, path: Path):
    keys = list(MODELS)
    header = ["galaxy", "type", "quality", "inclination", "distance_mpc", "vflat", "n_points", "best_bic", "dbic_runner_up"]
    for k in keys:
        header += [f"{k}_chi2red", f"{k}_bic", f"{k}_ups_disk"]
        header += [f"{k}_{p}" for p in MODELS[k].params]
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(header)
        for row in rows:
            line = [row["name"], row["type"], row["quality"], row["inclination"], row["distance"],
                    row["vflat"], row["n"], row["best"], row["dbic_next"]]
            for k in keys:
                m = row["models"][k]
                line += [m["chi2_red"], m["bic"], m["ups_disk"]]
                line += [m["params"][p] for p in MODELS[k].params]
            w.writerow(line)
