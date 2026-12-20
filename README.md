# sparcfit: dark-matter halos vs. real galaxy rotation curves

**Live site: [akshh04.github.io/sparc-rotation-curves](https://akshh04.github.io/sparc-rotation-curves/)**

Browse all 149 galaxy fits there: velocity maps, interactive rotation curves, the cusp-vs-core
comparison, and downloadable results.

Fit four dark-matter halo models to the rotation curves of the **SPARC** galaxy sample
(Lelli, McGaugh & Schombert 2016) and compare them galaxy by galaxy with AIC/BIC.

[![Rotation curve of the dwarf galaxy DDO 154 with four halo-model fits: the cuspy NFW halo overshoots the inner points while the cored models follow them](docs/plots/DDO154.png)](https://akshh04.github.io/sparc-rotation-curves/#DDO154)

*DDO 154: the cuspy NFW halo (orange) overshoots the inner rotation curve, and cored halos fit it well.
Click the image to open it on the site.*

| Model | Density profile | Inner slope | Free halo params |
|---|---|---|---|
| Pseudo-isothermal | ρ₀ / (1 + (r/r_c)²) | core | ρ₀, r_c |
| NFW | ρ_s / [(r/r_s)(1 + r/r_s)²] | cusp, r⁻¹ | V₂₀₀, c |
| Burkert | ρ₀ r₀³ / [(r + r₀)(r² + r₀²)] | core | ρ₀, r₀ |
| Einasto | ρ₋₂ exp{−(2/α)[(r/r₋₂)^α − 1]} | set by α | ρ₋₂, r₋₂, α |

The model rotation curve is

```
V_model² = V_halo² + V_gas|V_gas| + Υ_disk · V_disk|V_disk| + Υ_bulge · V_bul|V_bul|
```

using SPARC's gas, disk and bulge contributions. The signed squares matter: SPARC gas
velocities can be negative where a central hole pulls outward. Stellar mass-to-light
ratios at 3.6 µm are either fixed (Υ_disk = 0.5, Υ_bulge = 0.7) or free with a 0.1 dex
log-normal prior around those values (the default; cf. Li et al. 2020).

## Results (default settings)

149 galaxies pass the cuts (quality flag ≤ 2, inclination ≥ 30°). Each model's
win count is the number of galaxies where it has the lowest BIC:

| | Pseudo-isothermal | NFW | Burkert | Einasto |
|---|---|---|---|---|
| Best by BIC | 44 | 20 | 58 | 27 |
| Median χ²_ν | 0.79 | 1.32 | 0.80 | 0.64 |

- **Cored halos are preferred.** Comparing NFW with Burkert directly, 57 galaxies
  strongly prefer the core (ΔBIC > 6) and 27 the cusp. This is the
  [cusp-core problem](https://en.wikipedia.org/wiki/Cuspy_halo_problem); DDO 154 is a clean example.
- **NFW concentrations go unphysically low.** NFW often fits only by pushing c down to
  its lower bound of 1, while ΛCDM expects c ≈ 5–15 for these halos (28 galaxies).
- **Einasto mostly turns itself into a core.** With α free, many galaxies want large α,
  i.e. a flattened inner profile; α ≈ 0.17 is the value seen in ΛCDM simulations.

These are maximum-likelihood fits with flat priors on the halo parameters. No
cosmological concentration–mass relation is imposed.

## Quick start

```bash
pip install -r requirements.txt
python -m sparcfit fit NGC3198 --plot ngc3198.png
python -m sparcfit batch                  # fit the sample, rebuild docs/ (~1-2 min)
```

Example output:

```
NGC3198: 43 points, D = 13.8 Mpc, ml = prior

model               chi2_red      AIC      BIC    dBIC  Y_disk  parameters
Einasto                 1.03     48.0     55.0     0.0    0.50  rho_-2=2.07e+06 +/- 3.4e+05, r_-2=13.8 +/- 1, alpha=0.352 +/- 0.036
Pseudo-isothermal       1.24     55.7     61.0     6.0    0.52  rho0=4.9e+07 +/- 1.1e+07, rc=2.76 +/- 0.31
NFW                     1.39     61.6     66.9    11.9    0.46  V200=111 +/- 1.7, c=10.3 +/- 0.9
Burkert                 1.41     64.4     69.7    14.7    0.70  rho0=1.61e+07 +/- 2.1e+06, r0=9.35 +/- 0.58

NFW derived: M200 = 4.3e+11 Msun, R200 = 151.4 kpc, rs = 14.73 kpc
```

Options:

- `--ml fixed`: fixed mass-to-light ratios instead of the prior.
- `--models nfw burkert`: fit only the models you name.
- `batch --max-quality 1`: keep only quality-1 galaxies.
- `batch --min-inclination 45`: tighten the inclination cut (degrees).
- `batch --out somewhere/`: write the site to another folder.
- `list`: list every galaxy with its SPARC metadata.

### Python API

```python
from sparcfit import load_galaxy, fit_all_models, compare

gal = load_galaxy("DDO154")
results = fit_all_models(gal, ml="prior")
print(compare(results, "bic"))          # [('einasto', 0.0), ('burkert', 4.4), ...]
print(results["nfw"].params, results["nfw"].chi2_red)
```

## How the fit works

- **Optimizer:** `scipy.optimize.least_squares` (trust-region reflective) with bounds,
  fitting in log10 space and starting from 12 random points; the best fit is kept.
- **Uncertainties:** 1σ errors come from the Jacobian covariance at the best fit. They
  are reported as NaN for parameters pinned at a bound.
- **Model comparison:** AIC = χ² + 2k and BIC = χ² + k ln N, where χ² includes the
  Υ prior penalty and k counts every free parameter, Υ included.
- **NFW conventions:** R₂₀₀ encloses 200 ρ_crit with H₀ = 73 km s⁻¹ Mpc⁻¹, the value
  SPARC distances assume, so V₂₀₀ = 10 H₀ R₂₀₀.

## Tests

```bash
pip install pytest
python -m pytest
```

The tests cover four things:

- Each analytic enclosed-mass formula against numerical integration of its density.
- The NFW normalization at R₂₀₀.
- Parameter recovery from synthetic rotation curves.
- The SPARC loader, plus a literature check on NGC 3198 (THINGS: c ≈ 10, V₂₀₀ ≈ 110 km/s).

## Hosting the results site

The site is published with GitHub Pages from the `docs/` folder on `main`:
**<https://akshh04.github.io/sparc-rotation-curves/>**. It updates on every push.

`docs/` is a self-contained static site with no build step. After `python -m sparcfit batch`,
commit and push `docs/` to update it. To preview locally, run
`python -m http.server --directory docs`. Any other static host (Netlify, Cloudflare Pages) works too.
In a fork, enable Pages under **Settings → Pages → Deploy from a branch → `main`, `/docs`**.

## Layout

```
sparcfit/
  data.py     download + read SPARC files (rotation curves, galaxy table)
  models.py   halo profiles: V²(r), enclosed masses, densities
  fit.py      least-squares fitting, Υ prior, AIC/BIC comparison
  plot.py     per-galaxy figures and the cusp-vs-core histogram
  site.py     builds the results site data + CSV/JSON downloads
  web/        the site's page, styles and interactive charts (copied into docs/)
  cli.py      `python -m sparcfit ...`
tests/        pytest suite
docs/         generated results site (GitHub Pages)
data/         the SPARC data files, unmodified
```

## Data and citation

`data/` holds an unmodified copy of the SPARC galaxy table and rotation curves by F. Lelli,
S. S. McGaugh and J. M. Schombert, from [doi:10.5281/zenodo.16284118](https://doi.org/10.5281/zenodo.16284118),
shared under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). `python -m sparcfit fetch --force`
downloads them again from <https://astroweb.case.edu/SPARC/>. If you use them, cite:

> Lelli, F., McGaugh, S. S., & Schombert, J. M. 2016, *AJ*, 152, 157,
> "SPARC. I. Mass Models for 175 Disk Galaxies with Spitzer Photometry and Accurate Rotation Curves"
> [doi:10.3847/0004-6256/152/6/157](https://doi.org/10.3847/0004-6256/152/6/157)

Halo profiles: Navarro, Frenk & White 1997 (ApJ 490, 493); Burkert 1995 (ApJ 447, L25);
Einasto 1965; Begeman, Broeils & Sanders 1991 (pseudo-isothermal).
Mass-to-light prior: Li, Lelli, McGaugh & Schombert 2020 (ApJS 247, 31).

## License

Code: MIT (see `LICENSE`). The SPARC data in `data/` are the work of their authors, under CC BY 4.0.
