"""Command-line interface: ``python -m sparcfit <command>``."""

from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import numpy as np

from . import data
from .fit import compare, fit_all_models
from .models import MODELS


def main(argv=None):
    p = argparse.ArgumentParser(prog="sparcfit", description="Fit dark-matter halo models to SPARC rotation curves.")
    p.add_argument("--data", type=Path, default=data.DEFAULT_DATA_DIR, help="SPARC data folder (default: ./data)")
    sub = p.add_subparsers(dest="cmd", required=True)

    f = sub.add_parser("fetch", help="download the SPARC rotation curves and galaxy table")
    f.add_argument("--force", action="store_true", help="download again even if present")

    ls = sub.add_parser("list", help="list galaxies with their SPARC metadata")
    ls.add_argument("--max-quality", type=int, default=3)

    fg = sub.add_parser("fit", help="fit one galaxy and print the model comparison")
    fg.add_argument("galaxy")
    fg.add_argument("--ml", choices=["prior", "fixed"], default="prior", help="mass-to-light treatment")
    fg.add_argument("--models", nargs="+", choices=list(MODELS), default=list(MODELS))
    fg.add_argument("--plot", type=Path, help="save the rotation-curve figure here (PNG/SVG/PDF)")

    b = sub.add_parser("batch", help="fit the whole sample and build the static results site")
    b.add_argument("--ml", choices=["prior", "fixed"], default="prior")
    b.add_argument("--max-quality", type=int, default=2, help="keep SPARC quality flag <= this (1 best, 3 worst)")
    b.add_argument("--min-inclination", type=float, default=30.0, help="degrees")
    b.add_argument("--out", type=Path, default=data.PROJECT_ROOT / "docs")
    b.add_argument("--no-plots", action="store_true", help="skip per-galaxy figures")
    b.add_argument("--limit", type=int, help="only the first N galaxies (for quick tests)")

    args = p.parse_args(argv)
    if args.cmd == "fetch":
        data.fetch(args.data, force=args.force)
    elif args.cmd == "list":
        cmd_list(args)
    elif args.cmd == "fit":
        cmd_fit(args)
    elif args.cmd == "batch":
        cmd_batch(args)


def _require_data(data_dir: Path):
    if not (Path(data_dir) / data.TABLE_FILE).exists():
        sys.exit("SPARC data not found. Run `python -m sparcfit fetch` first.")


def cmd_list(args):
    _require_data(args.data)
    table = data.read_table(args.data)
    print(f"{'Galaxy':12s} {'Type':5s} {'D/Mpc':>6s} {'Inc':>5s} {'Vflat':>6s} {'Q':>2s}")
    for name, row in table.items():
        if row["Q"] <= args.max_quality:
            print(f"{name:12s} {row['Type']:5s} {row['D']:6.2f} {row['Inc']:5.1f} {row['Vflat']:6.1f} {row['Q']:2d}")


def cmd_fit(args):
    _require_data(args.data)
    gal = data.load_galaxy(args.galaxy, args.data)
    res = fit_all_models(gal, ml=args.ml, models=args.models)
    ranking = compare(res, "bic")
    print(f"{gal.name}: {len(gal.r)} points, D = {gal.distance} Mpc, ml = {args.ml}\n")
    print(f"{'model':18s} {'chi2_red':>9s} {'AIC':>8s} {'BIC':>8s} {'dBIC':>7s} {'Y_disk':>7s}  parameters")
    for key, dbic in ranking:
        r = res[key]
        ps = ", ".join(
            f"{k}={v:.3g}" + (f" +/- {r.param_err[k]:.2g}" if np.isfinite(r.param_err[k]) else "")
            for k, v in r.params.items()
        )
        print(f"{MODELS[key].label:18s} {r.chi2_red:9.2f} {r.aic:8.1f} {r.bic:8.1f} {dbic:7.1f} {r.ups_disk:7.2f}  {ps}")
    if "nfw" in res:
        d = res["nfw"].derived
        print(f"\nNFW derived: M200 = {d['M200_Msun']:.3g} Msun, R200 = {d['R200_kpc']:.1f} kpc, rs = {d['rs_kpc']:.2f} kpc")
    if args.plot:
        from .plot import plot_galaxy

        plot_galaxy(gal, res, args.plot, best=ranking[0][0])
        print(f"Figure written to {args.plot}")


def cmd_batch(args):
    _require_data(args.data)
    from .plot import plot_cusp_core, plot_galaxy
    from .site import write_outputs

    sample = data.select_sample(args.data, max_quality=args.max_quality, min_inclination=args.min_inclination)
    if args.limit:
        sample = sample[: args.limit]
    print(f"Fitting {len(sample)} galaxies x {len(MODELS)} models (ml = {args.ml})")
    rows = []
    t0 = time.time()
    for i, gal in enumerate(sample, 1):
        res = fit_all_models(gal, ml=args.ml)
        ranking = compare(res, "bic")
        best = ranking[0][0]
        meta = gal.meta
        rows.append(
            {
                "name": gal.name,
                "type": meta.get("Type", "?"),
                "quality": meta.get("Q"),
                "inclination": meta.get("Inc"),
                "distance": gal.distance,
                "vflat": meta.get("Vflat") or None,
                "n": len(gal.r),
                "has_bulge": gal.has_bulge,
                "best": best,
                "dbic_next": ranking[1][1] if len(ranking) > 1 else None,
                "models": {k: r.as_dict() for k, r in res.items()},
            }
        )
        if not args.no_plots:
            plot_galaxy(gal, res, args.out / "plots" / f"{gal.name}.png", best=best)
        print(f"  [{i:3d}/{len(sample)}] {gal.name:12s} best = {MODELS[best].label}", flush=True)

    dbic = np.array([r["models"]["nfw"]["bic"] - r["models"]["burkert"]["bic"] for r in rows])
    plot_cusp_core(dbic, args.out / "cusp_core.png")
    settings = {"ml": args.ml, "max_quality": args.max_quality, "min_inclination": args.min_inclination}
    write_outputs(rows, args.out, settings)

    wins = {k: sum(r["best"] == k for r in rows) for k in MODELS}
    print(f"\nDone in {time.time() - t0:.0f} s. Best model by BIC: "
          + ", ".join(f"{MODELS[k].label} {n}" for k, n in wins.items()))
    print(f"Site written to {args.out / 'index.html'}")


if __name__ == "__main__":
    main()
