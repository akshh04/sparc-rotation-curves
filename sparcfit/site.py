"""Write a static, self-contained results site (GitHub Pages friendly)."""

from __future__ import annotations

import csv
import html
import json
import math
from pathlib import Path

from .models import MODELS


def _clean(obj):
    """Replace NaN/inf with None so the output is valid JSON."""
    if isinstance(obj, float):
        return obj if math.isfinite(obj) else None
    if isinstance(obj, dict):
        return {k: _clean(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_clean(v) for v in obj]
    return obj


def write_outputs(rows: list[dict], out_dir: Path, settings: dict, has_cusp_core_plot: bool = True):
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    rows = _clean(rows)
    payload = {"settings": settings, "models": _model_info(), "galaxies": rows}
    (out_dir / "results.json").write_text(json.dumps(payload, indent=1), encoding="utf-8")
    _write_csv(rows, out_dir / "results.csv")
    (out_dir / ".nojekyll").write_text("", encoding="utf-8")
    (out_dir / "index.html").write_text(_render_html(payload, has_cusp_core_plot), encoding="utf-8")


def _model_info():
    return {
        k: {"label": m.label, "color": m.color, "params": list(m.params), "units": list(m.units),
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


def _render_html(payload: dict, has_cusp_core_plot: bool) -> str:
    data_js = json.dumps(payload, separators=(",", ":")).replace("</", "<\\/")
    s = payload["settings"]
    ml_text = (
        "Υ<sub>disk</sub>, Υ<sub>bulge</sub> free with a 0.1 dex log-normal prior around 0.5 / 0.7"
        if s["ml"] == "prior"
        else "Υ<sub>disk</sub> = 0.5, Υ<sub>bulge</sub> = 0.7 (fixed)"
    )
    model_rows = "".join(
        f'<li><span class="sw" style="background:{m.color}"></span><b>{html.escape(m.label)}</b> '
        f"&mdash; {html.escape(m.description)}</li>"
        for m in MODELS.values()
    )
    cusp = (
        '<figure class="card"><img src="cusp_core.png" alt="Histogram of BIC(NFW) minus BIC(Burkert) '
        'for every galaxy in the sample" width="768"></figure>'
        if has_cusp_core_plot else ""
    )
    return (
        _TEMPLATE.replace("__DATA__", data_js)
        .replace("__ML__", ml_text)
        .replace("__MODELS__", model_rows)
        .replace("__CUSP__", cusp)
        .replace("__CUTS__", html.escape(f"quality ≤ {s['max_quality']}, inclination ≥ {s['min_inclination']}°"))
    )


_TEMPLATE = r"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>SPARC rotation curves: dark-matter halo model comparison</title>
<style>
  :root {
    color-scheme: light;
    --plane: #f9f9f9; --surface: #ffffff; --ink: #191919; --ink2: #666666;
    --grid: #e7e7e7; --axis: #c2c2c2; --ring: rgba(11,11,11,0.10); --accent: #1b64be;
  }
  * { box-sizing: border-box; }
  body { margin: 0; background: var(--plane); color: var(--ink);
         font: 15px/1.5 system-ui, -apple-system, "Segoe UI", Roboto, sans-serif; }
  main { max-width: 1180px; margin: 0 auto; padding: 32px 20px 48px; }
  h1 { font-size: 28px; line-height: 1.2; margin: 0 0 6px; letter-spacing: -0.01em; }
  h2 { font-size: 18px; margin: 36px 0 12px; }
  p.lede { color: var(--ink2); max-width: 760px; margin: 0 0 20px; }
  a { color: var(--accent); }
  .card { background: var(--surface); border: 1px solid var(--ring); border-radius: 10px; padding: 16px 18px; margin: 0; }
  .grid2 { display: grid; grid-template-columns: 1fr 1fr; gap: 16px; }
  @media (max-width: 860px) { .grid2 { grid-template-columns: 1fr; } }
  ul.models { list-style: none; padding: 0; margin: 0; }
  ul.models li { margin: 6px 0; color: var(--ink2); }
  ul.models b { color: var(--ink); }
  .sw { display: inline-block; width: 12px; height: 12px; border-radius: 3px; margin-right: 8px; vertical-align: -1px; }
  .muted { color: var(--ink2); font-size: 13px; }
  .stats { display: flex; gap: 28px; flex-wrap: wrap; margin: 4px 0 14px; }
  .stat .v { font-size: 26px; font-weight: 650; }
  .stat .l { font-size: 12px; color: var(--ink2); }
  .bars { display: grid; grid-template-columns: 130px 1fr 44px; gap: 8px 10px; align-items: center; }
  .bar { height: 18px; border-radius: 0 4px 4px 0; min-width: 2px; }
  .bars .n { font-variant-numeric: tabular-nums; text-align: right; }
  figure.card img { width: 100%; height: auto; display: block; }
  .explorer { display: grid; grid-template-columns: minmax(0, 1.25fr) minmax(0, 1fr); gap: 16px; align-items: start; }
  @media (max-width: 980px) { .explorer { grid-template-columns: 1fr; } }
  .viewer { position: sticky; top: 12px; }
  .viewer img { width: 100%; height: auto; display: block; border-radius: 6px; }
  .viewer h3 { margin: 4px 0 8px; font-size: 17px; }
  .controls { display: flex; gap: 10px; margin-bottom: 10px; flex-wrap: wrap; }
  input[type=search], select { font: inherit; padding: 6px 10px; border: 1px solid var(--axis); border-radius: 6px; background: var(--surface); }
  input[type=search] { flex: 1; min-width: 160px; }
  .tablewrap { max-height: 720px; overflow: auto; border: 1px solid var(--ring); border-radius: 10px; background: var(--surface); }
  table { border-collapse: collapse; width: 100%; font-size: 13px; font-variant-numeric: tabular-nums; }
  th, td { padding: 6px 10px; text-align: right; border-bottom: 1px solid var(--grid); white-space: nowrap; }
  th:first-child, td:first-child, th.l, td.l { text-align: left; }
  thead th { position: sticky; top: 0; background: var(--surface); cursor: pointer; user-select: none; color: var(--ink2); font-weight: 600; z-index: 1; }
  thead th:hover { color: var(--ink); }
  thead th.sorted::after { content: " ▾"; } thead th.sorted.asc::after { content: " ▴"; }
  tbody tr { cursor: pointer; }
  tbody tr:hover { background: #f3f6fb; }
  tbody tr.sel { background: #e8f0fc; }
  td.best { font-weight: 700; }
  .pill { display: inline-flex; align-items: center; gap: 6px; }
  .ptable { width: 100%; margin-top: 10px; }
  .ptable td, .ptable th { padding: 4px 8px; font-size: 12.5px; }
  .ptable td { white-space: normal; }
  .ptable td:nth-child(2) { word-break: break-word; }
  footer { margin-top: 40px; color: var(--ink2); font-size: 13px; border-top: 1px solid var(--grid); padding-top: 16px; }
  code { font-size: 0.92em; }
</style>
</head>
<body>
<main>
  <h1>Galaxy rotation curves vs. dark-matter halos</h1>
  <p class="lede">Every rotation curve in the <a href="https://astroweb.case.edu/SPARC/">SPARC</a> sample
  (Spitzer 3.6&nbsp;μm photometry + HI/Hα kinematics) fit with four dark-matter halo profiles on top of the
  observed gas, stellar disk and bulge. Models are ranked per galaxy by the Bayesian Information Criterion (BIC).</p>

  <div class="grid2">
    <section class="card">
      <div class="muted" style="margin-bottom:8px">Halo models</div>
      <ul class="models">__MODELS__</ul>
      <p class="muted" style="margin:12px 0 0">V<sub>model</sub>² = V<sub>halo</sub>² + V<sub>gas</sub>|V<sub>gas</sub>| + Υ<sub>d</sub>V<sub>disk</sub>|V<sub>disk</sub>| + Υ<sub>b</sub>V<sub>bul</sub>|V<sub>bul</sub>|.
      Mass-to-light: __ML__. Sample cuts: __CUTS__.</p>
    </section>
    <section class="card">
      <div class="muted">Best model by BIC (number of galaxies)</div>
      <div class="stats" id="stats"></div>
      <div class="bars" id="wins" role="img" aria-label="Number of galaxies for which each halo model has the lowest BIC"></div>
      <p class="muted" style="margin:12px 0 0">Einasto has a third free parameter; BIC charges for it
      (k&nbsp;ln&nbsp;N), so a win means the extra freedom is earned.</p>
    </section>
  </div>

  <h2>Cusp or core?</h2>
  __CUSP__

  <h2>Galaxy explorer</h2>
  <p class="muted" style="margin-top:-6px">Click a row to see its fit. Click a column header to sort. Links like
  <code>#NGC3198</code> open a galaxy directly.</p>
  <div class="explorer">
    <div>
      <div class="controls">
        <input type="search" id="q" placeholder="Filter by name or type (e.g. NGC, Im)" aria-label="Filter galaxies">
        <select id="bestf" aria-label="Filter by best model"><option value="">Any best model</option></select>
      </div>
      <div class="tablewrap"><table id="tbl"><thead></thead><tbody></tbody></table></div>
      <p class="muted" id="count"></p>
    </div>
    <aside class="card viewer" id="viewer"></aside>
  </div>

  <footer>
    Data: F. Lelli, S. S. McGaugh &amp; J. M. Schombert (2016), <i>SPARC. I. Mass Models for 175 Disk Galaxies with
    Spitzer Photometry and Accurate Rotation Curves</i>, AJ 152, 157
    (<a href="https://doi.org/10.3847/0004-6256/152/6/157">doi:10.3847/0004-6256/152/6/157</a>).
    Downloadable results: <a href="results.csv">results.csv</a> · <a href="results.json">results.json</a>.
  </footer>
</main>
<script>
const DATA = __DATA__;
const M = DATA.models, KEYS = Object.keys(M);
const G = DATA.galaxies;
const fmt = (v, d = 2) => v == null ? "–" : (Math.abs(v) >= 1e4 || (Math.abs(v) < 1e-2 && v !== 0) ? v.toExponential(2) : v.toFixed(d));
const esc = s => String(s).replace(/[&<>"]/g, c => ({"&":"&amp;","<":"&lt;",">":"&gt;",'"':"&quot;"}[c]));

// Summary
const wins = Object.fromEntries(KEYS.map(k => [k, 0]));
G.forEach(g => wins[g.best]++);
const maxW = Math.max(...Object.values(wins));
document.getElementById("wins").innerHTML = KEYS.map(k =>
  `<div class="pill"><span class="sw" style="background:${M[k].color}"></span>${esc(M[k].label)}</div>
   <div><div class="bar" style="width:${(100 * wins[k] / maxW).toFixed(1)}%;background:${M[k].color}" title="${esc(M[k].label)}: ${wins[k]} of ${G.length} galaxies"></div></div>
   <div class="n">${wins[k]}</div>`).join("");
const med = a => { const s = a.filter(x => x != null).sort((x, y) => x - y); return s.length ? s[Math.floor(s.length / 2)] : null; };
document.getElementById("stats").innerHTML =
  `<div class="stat"><div class="v">${G.length}</div><div class="l">galaxies fit</div></div>` +
  KEYS.map(k => `<div class="stat"><div class="v">${fmt(med(G.map(g => g.models[k].chi2_red)))}</div><div class="l">median χ²ν, ${esc(M[k].label)}</div></div>`).join("");

// Table
const cols = [
  {key: "name", label: "Galaxy", l: true, get: g => g.name},
  {key: "type", label: "Type", l: true, get: g => g.type},
  {key: "quality", label: "Q", get: g => g.quality},
  {key: "vflat", label: "V_flat", get: g => g.vflat, f: v => v ? v.toFixed(0) : "–"},
  {key: "n", label: "N", get: g => g.n},
  {key: "best", label: "Best (BIC)", l: true, get: g => M[g.best].label,
   html: g => `<span class="pill"><span class="sw" style="background:${M[g.best].color}"></span>${esc(M[g.best].label)}</span>`},
  {key: "dbic", label: "ΔBIC next", get: g => g.dbic_next, f: v => fmt(v, 1)},
  ...KEYS.map(k => ({key: "chi_" + k, label: "χ²ν " + M[k].label, get: g => g.models[k].chi2_red, f: v => fmt(v), k})),
];
let sortKey = "name", asc = true, selected = null;
const thead = document.querySelector("#tbl thead"), tbody = document.querySelector("#tbl tbody");
thead.innerHTML = "<tr>" + cols.map(c => `<th data-k="${c.key}" class="${c.l ? "l" : ""}">${esc(c.label)}</th>`).join("") + "</tr>";
thead.addEventListener("click", e => {
  const th = e.target.closest("th"); if (!th) return;
  const k = th.dataset.k; asc = sortKey === k ? !asc : true; sortKey = k; render();
});
const sel = document.getElementById("bestf");
KEYS.forEach(k => sel.insertAdjacentHTML("beforeend", `<option value="${k}">${esc(M[k].label)}</option>`));
document.getElementById("q").addEventListener("input", render);
sel.addEventListener("change", render);

function render() {
  const q = document.getElementById("q").value.trim().toLowerCase(), b = sel.value;
  const col = cols.find(c => c.key === sortKey);
  const rows = G.filter(g => (!q || g.name.toLowerCase().includes(q) || g.type.toLowerCase() === q) && (!b || g.best === b))
    .sort((x, y) => { const a = col.get(x), c = col.get(y);
      if (a == null) return 1; if (c == null) return -1;
      return (a < c ? -1 : a > c ? 1 : 0) * (asc ? 1 : -1); });
  tbody.innerHTML = rows.map(g => "<tr data-n=\"" + esc(g.name) + "\"" + (g.name === selected ? ' class="sel"' : "") + ">" +
    cols.map(c => { const v = c.get(g); const cls = (c.l ? "l" : "") + (c.k && c.k === g.best ? " best" : "");
      return `<td class="${cls}">${c.html ? c.html(g) : c.f ? c.f(v) : esc(v ?? "–")}</td>`; }).join("") + "</tr>").join("");
  thead.querySelectorAll("th").forEach(th => th.className = (cols.find(c => c.key === th.dataset.k).l ? "l " : "") + (th.dataset.k === sortKey ? "sorted" + (asc ? " asc" : "") : ""));
  document.getElementById("count").textContent = `${rows.length} of ${G.length} galaxies`;
}
tbody.addEventListener("click", e => { const tr = e.target.closest("tr"); if (tr) location.hash = tr.dataset.n; });

function show(name) {
  const g = G.find(x => x.name === name) || G.find(x => x.name === "NGC3198") || G[0];
  selected = g.name;
  const prows = KEYS.map(k => { const m = g.models[k];
    const ps = M[k].params.map((p, i) => `${esc(p)} = ${fmt(m.params[p])}${m.param_err[p] != null ? " ± " + fmt(m.param_err[p]) : ""} ${esc(M[k].units[i])}`).join("<br>");
    return `<tr><td class="l"><span class="pill"><span class="sw" style="background:${M[k].color}"></span>${esc(M[k].label)}</span></td>
      <td class="l">${ps}</td><td>${fmt(m.ups_disk)}</td><td>${fmt(m.chi2_red)}</td><td${k === g.best ? ' class="best"' : ""}>${fmt(m.bic - g.models[g.best].bic, 1)}</td></tr>`; }).join("");
  document.getElementById("viewer").innerHTML =
    `<h3>${esc(g.name)}</h3><div class="muted">${esc(g.type)} · D = ${fmt(g.distance, 1)} Mpc · i = ${fmt(g.inclination, 0)}° · ${g.n} points${g.has_bulge ? " · has bulge" : ""}</div>
     <img src="plots/${encodeURIComponent(g.name)}.png" alt="Rotation curve of ${esc(g.name)} with four halo-model fits and residuals" loading="lazy">
     <table class="ptable"><thead><tr><th class="l">Model</th><th class="l">Halo parameters</th><th>Υ<sub>d</sub></th><th>χ²ν</th><th>ΔBIC</th></tr></thead><tbody>${prows}</tbody></table>`;
  render();
}
window.addEventListener("hashchange", () => show(decodeURIComponent(location.hash.slice(1))));
show(decodeURIComponent(location.hash.slice(1)));
</script>
</body>
</html>
"""
