/* sparcfit results site: velocity maps, halo-shape plots, cusp/core histogram and galaxy explorer. */
(() => {
  "use strict";

  const D = window.SPARC;
  const M = D.models;
  const KEYS = Object.keys(M);
  const G = D.galaxies;
  const byName = new Map(G.map((g) => [g.name, g]));
  const $ = (s, el = document) => el.querySelector(s);
  const reduced = matchMedia("(prefers-reduced-motion: reduce)").matches;
  const tip = $("#tip");

  const esc = (s) => String(s ?? "").replace(/[&<>"']/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" })[c]);
  const isNum = (v) => typeof v === "number" && Number.isFinite(v);

  // Number as HTML: plain decimals, or a×10^n for very large/small values.
  function num(v, d = 2) {
    if (!isNum(v)) return "–";
    const a = Math.abs(v);
    if (a !== 0 && (a >= 1e4 || a < 1e-2)) {
      const e = Math.floor(Math.log10(a));
      return `${(v / 10 ** e).toFixed(1)}×10<sup>${e}</sup>`;
    }
    return v.toFixed(d);
  }
  const median = (a) => { const s = a.filter(isNum).sort((x, y) => x - y); return s.length ? s[Math.floor(s.length / 2)] : null; };

  const PARAM_NAMES = { rho0: "ρ<sub>0</sub>", rc: "r<sub>c</sub>", V200: "V<sub>200</sub>", c: "c", r0: "r<sub>0</sub>",
    "rho_-2": "ρ<sub>−2</sub>", "r_-2": "r<sub>−2</sub>", alpha: "α" };
  const UNIT_NAMES = { "Msun/kpc^3": "M<sub>☉</sub>&thinsp;kpc<sup>−3</sup>", kpc: "kpc", "km/s": "km/s", "": "" };

  // ------------------------------------------------------------------
  // Tooltip
  // ------------------------------------------------------------------
  function showTip(html, x, y) {
    tip.innerHTML = html;
    tip.hidden = false;
    const r = tip.getBoundingClientRect();
    let left = x + 16, top = y + 16;
    if (left + r.width > innerWidth - 8) left = x - r.width - 16;
    if (top + r.height > innerHeight - 8) top = y - r.height - 16;
    tip.style.left = `${Math.max(8, left)}px`;
    tip.style.top = `${Math.max(8, top)}px`;
  }
  const hideTip = () => { tip.hidden = true; };

  function svgPoint(svg, evt) {
    const pt = svg.createSVGPoint();
    pt.x = evt.clientX; pt.y = evt.clientY;
    return pt.matrixTransform(svg.getScreenCTM().inverse());
  }

  // ------------------------------------------------------------------
  // Velocity fields (what a radio telescope sees of a rotating disk)
  // ------------------------------------------------------------------
  const NEU = [236, 238, 242], BMID = [143, 176, 230], BPOLE = [29, 63, 153], RMID = [237, 163, 155], RPOLE = [158, 31, 42];
  const mix = (a, b, t) => [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t, a[2] + (b[2] - a[2]) * t];
  const BANDS = 8;
  function velRGB(t) {
    t = Math.max(-1, Math.min(1, t));
    const a = Math.min(1, (Math.floor(Math.abs(t) * BANDS) + 0.5) / BANDS);
    const [mid, pole] = t < 0 ? [BMID, BPOLE] : [RMID, RPOLE];
    return a < 0.5 ? mix(NEU, mid, a / 0.5) : mix(mid, pole, (a - 0.5) / 0.5);
  }

  function vrotFn(g) {
    const rr = g.grid, vv = g.curves[g.best], n = rr.length;
    return (R) => {
      if (R <= rr[0]) return (vv[0] * R) / rr[0];
      if (R >= rr[n - 1]) return vv[n - 1];
      let lo = 0, hi = n - 1;
      while (hi - lo > 1) { const m = (lo + hi) >> 1; if (rr[m] <= R) lo = m; else hi = m; }
      return vv[lo] + ((R - rr[lo]) / (rr[hi] - rr[lo])) * (vv[hi] - vv[lo]);
    };
  }

  function renderField(canvas, g) {
    const dpr = Math.min(window.devicePixelRatio || 1, 2);
    const W = Math.round(canvas.clientWidth * dpr), H = Math.round(canvas.clientHeight * dpr);
    if (!W || !H) return null;
    canvas.width = W; canvas.height = H;
    const inc = ((isNum(g.inclination) ? g.inclination : 60) * Math.PI) / 180;
    const cosi = Math.max(Math.cos(inc), 0.16), sini = Math.sin(inc);
    const a = Math.min(0.44 * W, (0.46 * H) / cosi), b = a * cosi, cx = W / 2, cy = H / 2;
    const vr = vrotFn(g), rmax = g.grid[g.grid.length - 1];
    const vmax = Math.max(...g.curves[g.best]) * sini || 1;
    const off = document.createElement("canvas");
    off.width = W; off.height = H;
    const octx = off.getContext("2d");
    const img = octx.createImageData(W, H), d = img.data;
    const band = new Int8Array(W * H).fill(-128); // velocity band per pixel, for contour lines
    const y0 = Math.max(0, Math.floor(cy - b - 1)), y1 = Math.min(H, Math.ceil(cy + b + 1));
    const x0 = Math.max(0, Math.floor(cx - a - 1)), x1 = Math.min(W, Math.ceil(cx + a + 1));
    for (let y = y0; y < y1; y++) {
      const dy = (y + 0.5 - cy) / b;
      for (let x = x0; x < x1; x++) {
        const dx = (x + 0.5 - cx) / a, q = dx * dx + dy * dy;
        if (q > 1) continue;
        const rn = Math.sqrt(q), c = rn > 1e-9 ? dx / rn : 0;
        const t = Math.max(-1, Math.min(1, (vr(rn * rmax) * sini * c) / vmax));
        const [r, gg, bb] = velRGB(t);
        const p = y * W + x, i = p * 4;
        band[p] = Math.sign(t) * Math.min(BANDS - 1, Math.floor(Math.abs(t) * BANDS));
        d[i] = r; d[i + 1] = gg; d[i + 2] = bb;
        d[i + 3] = rn > 0.93 ? Math.round(255 * (1 - (rn - 0.93) / 0.07)) : 255;
      }
    }
    // Iso-velocity contours: darken pixels where the band changes (the classic "spider diagram").
    const lw = Math.max(1, Math.round(dpr * 0.75));
    for (let y = y0 + lw; y < y1; y++) {
      for (let x = x0 + lw; x < x1; x++) {
        const p = y * W + x, bp = band[p];
        if (bp === -128) continue;
        const l = band[p - lw], u = band[p - lw * W];
        if ((l !== -128 && l !== bp) || (u !== -128 && u !== bp)) {
          const i = p * 4;
          d[i] *= 0.78; d[i + 1] *= 0.78; d[i + 2] *= 0.8;
        }
      }
    }
    octx.putImageData(img, 0, 0);
    return { canvas, off, a, b, cx, cy, vmax, dpr, W, H };
  }

  function paintField(f, frac = 1) {
    const ctx = f.canvas.getContext("2d");
    ctx.clearRect(0, 0, f.W, f.H);
    ctx.save();
    if (frac < 1) {
      ctx.beginPath();
      ctx.ellipse(f.cx, f.cy, Math.max(f.a * frac, 0.1), Math.max(f.b * frac, 0.1), 0, 0, 2 * Math.PI);
      ctx.clip();
    }
    ctx.drawImage(f.off, 0, 0);
    ctx.restore();
    // Kinematic major axis.
    ctx.save();
    ctx.strokeStyle = "rgba(16,27,51,0.4)";
    ctx.lineWidth = f.dpr;
    ctx.setLineDash([4 * f.dpr, 5 * f.dpr]);
    ctx.beginPath();
    ctx.moveTo(f.cx - f.a * frac * 1.04, f.cy);
    ctx.lineTo(f.cx + f.a * frac * 1.04, f.cy);
    ctx.stroke();
    ctx.restore();
  }

  function drawColorbar(canvas) {
    const dpr = Math.min(window.devicePixelRatio || 1, 2);
    const W = Math.round(canvas.clientWidth * dpr), H = Math.round(canvas.clientHeight * dpr);
    canvas.width = W; canvas.height = H;
    const ctx = canvas.getContext("2d");
    for (let x = 0; x < W; x++) {
      const [r, g, b] = velRGB((2 * (x + 0.5)) / W - 1);
      ctx.fillStyle = `rgb(${r | 0},${g | 0},${b | 0})`;
      ctx.fillRect(x, 0, 1, H);
    }
  }

  function hero() {
    const g = byName.get("NGC6946") || byName.get("NGC3198") || G[0];
    const canvas = $("#hero-field");
    canvas.setAttribute("aria-label", `Velocity map of ${g.name}: the left half of its tilted disk is blue (approaching), the right half red (receding).`);
    $("#hero-caption").innerHTML =
      `<b>${esc(g.name)}</b> as a radio telescope would map it: speed toward or away from us across its disk, ` +
      `tilted ${num(g.inclination, 0)}° to our line of sight. Drawn from the galaxy's fitted rotation curve ` +
      `(best fit: ${esc(M[g.best].label)}). The contour lines bend near the centre, where the rotation speed is still rising, ` +
      `and run straight out to the edge, where it stays flat. <a href="#${esc(g.name)}">Open this galaxy</a>`;
    let f = renderField(canvas, g);
    if (!f) return;
    drawColorbar($("#hero-bar"));
    const v = Math.round(f.vmax);
    $("#hb-min").textContent = `−${v} km/s`;
    $("#hb-max").textContent = `+${v} km/s`;
    if (reduced) { paintField(f); }
    else {
      const t0 = performance.now(), dur = 1500;
      const step = (now) => {
        const t = Math.min(1, (now - t0) / dur), e = 1 - (1 - t) ** 3;
        paintField(f, e);
        if (t < 1) requestAnimationFrame(step);
      };
      requestAnimationFrame(step);
    }
    let pending;
    addEventListener("resize", () => {
      clearTimeout(pending);
      pending = setTimeout(() => { f = renderField(canvas, g); if (f) paintField(f); drawColorbar($("#hero-bar")); }, 150);
    });
  }

  // ------------------------------------------------------------------
  // Summary numbers
  // ------------------------------------------------------------------
  const wins = Object.fromEntries(KEYS.map((k) => [k, 0]));
  G.forEach((g) => wins[g.best]++);
  const N = G.length;

  function fillSummary() {
    document.querySelectorAll('[data-fill="n-gal"]').forEach((el) => { el.textContent = N; });
    const cored = (wins.iso || 0) + (wins.burkert || 0);
    $("#finding").innerHTML =
      `Halos with a flat, cored centre give the best fit in <b>${cored} of ${N}</b> galaxies. ` +
      `The cuspy NFW halo that dark-matter-only simulations predict wins in <b>${wins.nfw}</b>.`;
  }

  // ------------------------------------------------------------------
  // Halo shapes: density profiles on log-log axes
  // ------------------------------------------------------------------
  const PROFILES = {
    iso: (x) => 1 / (1 + x * x),
    nfw: (x) => 1 / (x * (1 + x) ** 2),
    burkert: (x) => 1 / ((1 + x) * (1 + x * x)),
    einasto: (x) => Math.exp(-(2 / 0.17) * (x ** 0.17 - 1)),
  };
  const SLOPES = {
    iso: "Flat core; density falls as r⁻² further out.",
    nfw: "Cusp: density keeps rising as r⁻¹ toward the centre.",
    burkert: "Flat core, but falls as r⁻³ outside, like NFW.",
    einasto: "Slope steepens smoothly. Drawn at α = 0.17, the simulation value; α is free in the fits.",
  };

  function shapeSVG(key) {
    const W = 260, H = 172, m = { l: 34, r: 6, t: 8, b: 30 };
    const lx = (x) => m.l + ((Math.log10(x) + 2) / 3) * (W - m.l - m.r);
    const ly = (y) => m.t + ((3 - Math.log10(Math.max(y, 1e-3))) / 6) * (H - m.t - m.b);
    const path = (k) => {
      const f = PROFILES[k], n1 = f(1); let s = "";
      for (let i = 0; i <= 90; i++) {
        const x = 10 ** (-2 + (3 * i) / 90), y = f(x) / n1;
        s += `${i ? "L" : "M"}${lx(x).toFixed(1)},${ly(y).toFixed(1)}`;
      }
      return s;
    };
    let g = "";
    [-2, 0, 2].forEach((e) => { g += `<line x1="${m.l}" x2="${W - m.r}" y1="${ly(10 ** e)}" y2="${ly(10 ** e)}" stroke="#e8ecf1"/>`;
      g += `<text x="${m.l - 6}" y="${ly(10 ** e) + 4}" text-anchor="end" font-size="11" fill="#7a8498">10${e ? `<tspan dy="-5" font-size="8">${e}</tspan>` : `<tspan dy="-5" font-size="8">0</tspan>`}</text>`; });
    [0.01, 0.1, 1, 10].forEach((x) => { g += `<text x="${lx(x)}" y="${H - m.b + 15}" text-anchor="middle" font-size="11" fill="#7a8498">${x}</text>`; });
    g += `<text x="${(m.l + W - m.r) / 2}" y="${H - 2}" text-anchor="middle" font-size="11" fill="#4f5b70">radius ÷ scale radius</text>`;
    KEYS.filter((k) => k !== key).forEach((k) => { g += `<path d="${path(k)}" fill="none" stroke="#c9d0db" stroke-width="1.3"/>`; });
    g += `<path d="${path(key)}" fill="none" stroke="${M[key].color}" stroke-width="3" stroke-linecap="round"/>`;
    return `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="${esc(M[key].label)} density profile compared with the other three models">${g}</svg>`;
  }

  function shapes() {
    const maxW = Math.max(...Object.values(wins));
    $("#shapes").innerHTML = KEYS.map((k) => {
      const chi = median(G.map((g) => g.fits[k].chi2_red));
      return `<div class="shape">
        ${shapeSVG(k)}
        <h3><i style="background:${M[k].color}"></i>${esc(M[k].label)}</h3>
        <p class="slope">${SLOPES[k]}</p>
        <div class="wins"><strong>${wins[k]}</strong><span>galaxies fit best</span></div>
        <div class="winbar" aria-hidden="true"><div style="width:${((100 * wins[k]) / maxW).toFixed(1)}%;background:${M[k].color}"></div></div>
        <p class="chi">Median reduced χ² across all ${N}: ${num(chi)}</p>
      </div>`;
    }).join("");
  }

  // ------------------------------------------------------------------
  // Cusp vs core histogram
  // ------------------------------------------------------------------
  function cuspCore() {
    const items = G.map((g) => ({ name: g.name, d: g.fits.nfw.bic - g.fits.burkert.bic }));
    const lo = -60, hi = 120, w = 6, nb = (hi - lo) / w;
    const bins = Array.from({ length: nb }, (_, i) => ({ a: lo + i * w, b: lo + (i + 1) * w, items: [] }));
    items.forEach((it) => {
      const v = Math.min(hi - 1e-9, Math.max(lo, it.d));
      bins[Math.floor((v - lo) / w)].items.push(it);
    });
    const core = items.filter((i) => i.d > 6).length, cusp = items.filter((i) => i.d < -6).length;
    const W = 760, H = 290, m = { l: 38, r: 10, t: 34, b: 44 };
    const maxC = Math.max(...bins.map((b) => b.items.length));
    const step = maxC > 30 ? 10 : 5, top = Math.ceil(maxC / step) * step;
    const xs = (v) => m.l + ((v - lo) / (hi - lo)) * (W - m.l - m.r);
    const ys = (c) => H - m.b - (c / top) * (H - m.t - m.b);
    const colorOf = (b) => (b.a >= 6 ? M.burkert.color : b.b <= -6 ? M.nfw.color : "#b8c0cc");
    let s = "";
    for (let c = 0; c <= top; c += step) {
      s += `<line x1="${m.l}" x2="${W - m.r}" y1="${ys(c)}" y2="${ys(c)}" stroke="${c ? "#e8ecf1" : "#c2c9d4"}"/>`;
      s += `<text x="${m.l - 8}" y="${ys(c) + 4}" text-anchor="end" font-size="12" fill="#7a8498">${c}</text>`;
    }
    bins.forEach((b, i) => {
      const n = b.items.length, x = xs(b.a) + 1, bw = xs(b.b) - xs(b.a) - 2;
      if (n) s += `<path d="M${x},${ys(0)} V${ys(n) + 3} q0,-3 3,-3 h${bw - 6} q3,0 3,3 V${ys(0)} Z" fill="${colorOf(b)}"/>`;
      s += `<rect class="hit" data-i="${i}" x="${xs(b.a)}" y="${m.t}" width="${xs(b.b) - xs(b.a)}" height="${H - m.t - m.b}" fill="transparent"/>`;
    });
    [-60, -30, 0, 30, 60, 90, 120].forEach((v) => {
      const lab = v === -60 ? "≤ −60" : v === 120 ? "≥ 120" : v < 0 ? `−${-v}` : `${v}`;
      s += `<text x="${xs(v)}" y="${H - m.b + 18}" text-anchor="middle" font-size="12" fill="#7a8498">${lab}</text>`;
    });
    s += `<line x1="${xs(0)}" x2="${xs(0)}" y1="${m.t - 10}" y2="${H - m.b}" stroke="#101b33" stroke-width="1.2"/>`;
    s += `<text x="${xs(0) - 10}" y="${m.t - 16}" text-anchor="end" font-size="13" fill="#4f5b70">favours the NFW cusp</text>`;
    s += `<text x="${xs(0) + 10}" y="${m.t - 16}" font-size="13" fill="#4f5b70">favours the Burkert core</text>`;
    s += `<text x="${(m.l + W - m.r) / 2}" y="${H - 6}" text-anchor="middle" font-size="12.5" fill="#4f5b70">BIC(NFW) − BIC(Burkert), number of galaxies per bin</text>`;
    const el = $("#cc-chart");
    el.innerHTML = `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="Histogram of the BIC difference between NFW and Burkert fits: ${core} galaxies strongly favour the core, ${cusp} the cusp">${s}</svg>`;
    const svg = el.firstElementChild;
    svg.addEventListener("pointermove", (e) => {
      const t = e.target.closest(".hit");
      if (!t) return hideTip();
      const b = bins[+t.dataset.i];
      const names = b.items.map((it) => it.name);
      const shown = names.slice(0, 8).join(", ") + (names.length > 8 ? `, and ${names.length - 8} more` : "");
      const range = `${b.a < 0 ? "−" + -b.a : b.a} to ${b.b < 0 ? "−" + -b.b : b.b}`;
      showTip(`<b>ΔBIC ${range}</b><br>${names.length} galax${names.length === 1 ? "y" : "ies"}${names.length ? `<br>${esc(shown)}` : ""}`, e.clientX, e.clientY);
    });
    svg.addEventListener("pointerleave", hideTip);
    $("#cc-tally").innerHTML = `
      <div style="--c:${M.burkert.color}"><dt>Strongly favour a core</dt><dd>${core}</dd></div>
      <div style="--c:${M.nfw.color}"><dt>Strongly favour a cusp</dt><dd>${cusp}</dd></div>
      <div style="--c:#b8c0cc"><dt>No clear preference</dt><dd>${N - core - cusp}</dd></div>`;
  }

  // ------------------------------------------------------------------
  // Explorer: table
  // ------------------------------------------------------------------
  const QUALITY = { 1: "High", 2: "Medium", 3: "Low" };
  const short = (k) => (k === "iso" ? "Isothermal" : M[k].label);
  const cols = [
    { key: "name", label: "Galaxy", l: true, get: (g) => g.name, cell: (g) => esc(g.name), cls: "name" },
    { key: "type", label: "Type", l: true, get: (g) => g.type, cell: (g) => esc(g.type) },
    { key: "vflat", label: "V flat", get: (g) => g.vflat || null, cell: (g) => (g.vflat ? `${g.vflat.toFixed(0)}` : "–") },
    { key: "best", label: "Best fit", l: true, get: (g) => M[g.best].label,
      cell: (g) => `<span class="dot" style="background:${M[g.best].color}"></span>${esc(short(g.best))}` },
    { key: "margin", label: "Margin", get: (g) => g.dbic_next, cell: (g) => (isNum(g.dbic_next) ? g.dbic_next.toFixed(1) : "–") },
    { key: "chi", label: "χ²ν", get: (g) => g.fits[g.best].chi2_red, cell: (g) => num(g.fits[g.best].chi2_red) },
  ];
  const state = { sort: "name", dir: 1, selected: null, on: new Set(KEYS) };

  function tableHead() {
    $("#tbl thead").innerHTML = "<tr>" + cols.map((c) => {
      const sorted = state.sort === c.key ? ` aria-sort="${state.dir > 0 ? "ascending" : "descending"}"` : "";
      const title = c.key === "margin" ? ' title="BIC lead over the second-best model"' : c.key === "chi" ? ' title="Reduced chi-squared of the best model"' : c.key === "vflat" ? ' title="Flat rotation speed, km/s"' : "";
      return `<th class="${c.l ? "l" : ""}"${sorted} scope="col"><button type="button" data-k="${c.key}"${title}>${c.label}</button></th>`;
    }).join("") + "</tr>";
  }

  function renderTable() {
    const q = $("#q").value.trim().toLowerCase(), b = $("#bestf").value;
    const col = cols.find((c) => c.key === state.sort);
    const rows = G.filter((g) => (!q || g.name.toLowerCase().includes(q) || g.type.toLowerCase() === q) && (!b || g.best === b))
      .sort((x, y) => {
        const a = col.get(x), c = col.get(y);
        if (a == null) return 1;
        if (c == null) return -1;
        return (a < c ? -1 : a > c ? 1 : 0) * state.dir;
      });
    $("#tbl tbody").innerHTML = rows.map((g) =>
      `<tr tabindex="0" data-n="${esc(g.name)}" aria-selected="${g.name === state.selected}">` +
      cols.map((c) => `<td class="${c.l ? "l" : ""} ${c.cls || ""}">${c.cell(g)}</td>`).join("") + "</tr>").join("");
    $("#count").textContent = rows.length === N ? `${N} galaxies` : `${rows.length} of ${N} galaxies`;
    tableHead();
  }

  function setupTable() {
    KEYS.forEach((k) => $("#bestf").insertAdjacentHTML("beforeend", `<option value="${k}">Best fit: ${esc(M[k].label)}</option>`));
    $("#q").addEventListener("input", renderTable);
    $("#bestf").addEventListener("change", renderTable);
    $("#tbl thead").addEventListener("click", (e) => {
      const btn = e.target.closest("button"); if (!btn) return;
      const k = btn.dataset.k;
      state.dir = state.sort === k ? -state.dir : 1;
      state.sort = k;
      renderTable();
      $(`#tbl thead button[data-k="${k}"]`).focus();
    });
    const pick = (tr) => { if (!tr) return; history.replaceState(null, "", `#${tr.dataset.n}`); select(tr.dataset.n, false); };
    $("#tbl tbody").addEventListener("click", (e) => pick(e.target.closest("tr")));
    $("#tbl tbody").addEventListener("keydown", (e) => {
      const tr = e.target.closest("tr"); if (!tr) return;
      if (e.key === "Enter" || e.key === " ") { e.preventDefault(); pick(tr); }
      else if (e.key === "ArrowDown" || e.key === "ArrowUp") {
        e.preventDefault();
        const next = e.key === "ArrowDown" ? tr.nextElementSibling : tr.previousElementSibling;
        if (next) { next.focus(); pick(next); }
      }
    });
  }

  // ------------------------------------------------------------------
  // Explorer: detail charts
  // ------------------------------------------------------------------
  function niceStep(range, n) {
    const raw = range / n, p = 10 ** Math.floor(Math.log10(raw)), f = raw / p;
    return (f < 1.5 ? 1 : f < 3 ? 2 : f < 7 ? 5 : 10) * p;
  }
  const pathOf = (xs, ys) => xs.map((x, i) => `${i ? "L" : "M"}${x.toFixed(1)},${ys[i].toFixed(1)}`).join("");
  const GRAY = "#98a1b1";
  const DASH = { gas: "2 3", disk: "6 4", bul: "8 3 2 3", total: "" };

  function rcChart(g) {
    const W = 680, H = 330, m = { l: 48, r: 96, t: 12, b: 40 };
    const on = KEYS.filter((k) => state.on.has(k));
    const o = g.obs, rmax = Math.max(...o.r);
    const xstep = niceStep(rmax, 6), xmax = Math.ceil((rmax * 1.0001) / xstep) * xstep;
    let vtop = Math.max(...o.v.map((v, i) => v + o.e[i]), ...g.bar.total);
    on.forEach((k) => { vtop = Math.max(vtop, ...g.curves[k]); });
    const ystep = niceStep(vtop, 5), ymax = Math.ceil((vtop * 1.04) / ystep) * ystep;
    const xs = (r) => m.l + (r / xmax) * (W - m.l - m.r);
    const ys = (v) => H - m.b - (Math.max(v, 0) / ymax) * (H - m.t - m.b);
    let s = "";
    for (let v = 0; v <= ymax + 1e-9; v += ystep) {
      s += `<line x1="${m.l}" x2="${W - m.r}" y1="${ys(v)}" y2="${ys(v)}" stroke="${v ? "#e8ecf1" : "#c2c9d4"}"/>`;
      s += `<text x="${m.l - 8}" y="${ys(v) + 4}" text-anchor="end" font-size="12" fill="#7a8498">${+v.toFixed(6)}</text>`;
    }
    for (let r = 0; r <= xmax + 1e-9; r += xstep) {
      s += `<text x="${xs(r)}" y="${H - m.b + 18}" text-anchor="middle" font-size="12" fill="#7a8498">${+r.toFixed(6)}</text>`;
    }
    s += `<text x="${(m.l + W - m.r) / 2}" y="${H - 4}" text-anchor="middle" font-size="12.5" fill="#4f5b70">Radius (kpc)</text>`;
    s += `<text transform="translate(13 ${(m.t + H - m.b) / 2}) rotate(-90)" text-anchor="middle" font-size="12.5" fill="#4f5b70">Rotation speed (km/s)</text>`;

    const ox = o.r.map(xs);
    const comps = [["gas", g.bar.gas], ["disk", g.bar.disk], ["bul", g.bar.bul], ["total", g.bar.total]];
    comps.forEach(([k, arr]) => {
      if (!arr) return;
      s += `<path d="${pathOf(ox, arr.map(ys))}" fill="none" stroke="${GRAY}" stroke-width="${k === "total" ? 1.8 : 1.4}" stroke-dasharray="${DASH[k]}" opacity="${k === "total" ? 0.9 : 0.85}"/>`;
    });

    const gx = g.grid.map(xs);
    const order = on.filter((k) => k !== g.best).concat(on.includes(g.best) ? [g.best] : []);
    order.forEach((k) => {
      s += `<path d="${pathOf(gx, g.curves[k].map(ys))}" fill="none" stroke="${M[k].color}" stroke-width="${k === g.best ? 3.2 : 2}" stroke-linejoin="round" stroke-linecap="round"/>`;
    });

    o.r.forEach((r, i) => {
      s += `<line x1="${ox[i]}" x2="${ox[i]}" y1="${ys(o.v[i] - o.e[i])}" y2="${ys(o.v[i] + o.e[i])}" stroke="#101b33" stroke-opacity="0.55" stroke-width="1.2"/>`;
    });
    o.r.forEach((r, i) => { s += `<circle cx="${ox[i]}" cy="${ys(o.v[i])}" r="3.6" fill="#101b33" stroke="#fff" stroke-width="1.2"/>`; });

    // Direct labels at the right end of each model curve, pushed apart to avoid overlap.
    const labs = on.map((k) => ({ k, y: ys(g.curves[k][g.curves[k].length - 1]) })).sort((a, b) => a.y - b.y);
    for (let i = 1; i < labs.length; i++) if (labs[i].y - labs[i - 1].y < 15) labs[i].y = labs[i - 1].y + 15;
    const xr = xs(g.grid[g.grid.length - 1]);
    labs.forEach(({ k, y }) => {
      const yEnd = ys(g.curves[k][g.curves[k].length - 1]);
      s += `<path d="M${xr + 3},${yEnd} L${xr + 10},${y}" stroke="${M[k].color}" stroke-width="1.5" fill="none"/>`;
      s += `<text x="${xr + 13}" y="${y + 4}" font-size="12" fill="#101b33" font-weight="${k === g.best ? 600 : 400}">${esc(short(k))}</text>`;
    });

    s += `<g class="cross" visibility="hidden"><line y1="${m.t}" y2="${H - m.b}" stroke="#101b33" stroke-opacity="0.35" stroke-dasharray="3 3"/></g>`;
    s += `<rect class="hitarea" x="${m.l}" y="${m.t}" width="${W - m.l - m.r}" height="${H - m.t - m.b}" fill="transparent"/>`;
    return { svg: `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="Rotation curve of ${esc(g.name)}: measured speeds with error bars, baryonic components, and halo-model fits">${s}</svg>`, xs, ys, xmax, m, W, H };
  }

  function resChart(g, xs) {
    const W = 680, H = 132, m = { l: 48, r: 96, t: 10, b: 30 };
    const on = KEYS.filter((k) => state.on.has(k));
    const o = g.obs;
    let lim = Math.max(5, ...o.e.map((e) => e * 1.2));
    on.forEach((k) => g.at_obs[k].forEach((v, i) => { lim = Math.max(lim, Math.abs(o.v[i] - v)); }));
    const st = niceStep(lim, 2); lim = Math.ceil((lim * 1.05) / st) * st;
    const ys = (v) => m.t + ((lim - v) / (2 * lim)) * (H - m.t - m.b);
    const ox = o.r.map(xs);
    let s = "";
    [-lim, 0, lim].forEach((v) => {
      s += `<line x1="${m.l}" x2="${W - m.r}" y1="${ys(v)}" y2="${ys(v)}" stroke="${v ? "#e8ecf1" : "#c2c9d4"}"/>`;
      s += `<text x="${m.l - 8}" y="${ys(v) + 4}" text-anchor="end" font-size="12" fill="#7a8498">${v > 0 ? "+" : v < 0 ? "−" : ""}${Math.abs(+v.toFixed(6))}</text>`;
    });
    const band = ox.map((x, i) => `${x.toFixed(1)},${ys(o.e[i]).toFixed(1)}`).join(" ") + " " +
      ox.map((x, i) => `${x.toFixed(1)},${ys(-o.e[i]).toFixed(1)}`).reverse().join(" ");
    s += `<polygon points="${band}" fill="#101b33" fill-opacity="0.07"/>`;
    const order = on.filter((k) => k !== g.best).concat(on.includes(g.best) ? [g.best] : []);
    order.forEach((k) => {
      const ry = g.at_obs[k].map((v, i) => ys(o.v[i] - v));
      s += `<path d="${pathOf(ox, ry)}" fill="none" stroke="${M[k].color}" stroke-width="${k === g.best ? 2.4 : 1.6}"/>`;
      ox.forEach((x, i) => { s += `<circle cx="${x}" cy="${ry[i]}" r="2.6" fill="${M[k].color}" stroke="#fff" stroke-width="0.8"/>`; });
    });
    s += `<text transform="translate(13 ${(m.t + H - m.b) / 2}) rotate(-90)" text-anchor="middle" font-size="12" fill="#4f5b70">Data − model</text>`;
    s += `<text x="${W - m.r + 8}" y="${ys(0) + 4}" font-size="11.5" fill="#7a8498">shaded: ±1σ</text>`;
    return `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="Residuals of each model fit for ${esc(g.name)}">${s}</svg>`;
  }

  function bindHover(container, g, chart) {
    const svg = container.firstElementChild, cross = $(".cross", svg), line = $("line", cross);
    const o = g.obs;
    const move = (e) => {
      const p = svgPoint(svg, e);
      if (p.x < chart.m.l - 4 || p.x > chart.W - chart.m.r + 4) { cross.setAttribute("visibility", "hidden"); return hideTip(); }
      const r = ((p.x - chart.m.l) / (chart.W - chart.m.l - chart.m.r)) * chart.xmax;
      let i = 0; o.r.forEach((rr, j) => { if (Math.abs(rr - r) < Math.abs(o.r[i] - r)) i = j; });
      const x = chart.xs(o.r[i]);
      line.setAttribute("x1", x); line.setAttribute("x2", x);
      cross.setAttribute("visibility", "visible");
      const rows = KEYS.filter((k) => state.on.has(k)).map((k) =>
        `<div class="row"><span><i style="background:${M[k].color}"></i>${esc(M[k].label)}</span><span>${g.at_obs[k][i].toFixed(1)}</span></div>`).join("");
      showTip(`<b>r = ${o.r[i].toFixed(2)} kpc</b>
        <div class="row"><span>Measured</span><span>${o.v[i].toFixed(1)} ± ${o.e[i].toFixed(1)}</span></div>${rows}
        <div class="row"><span>Baryons only</span><span>${g.bar.total[i].toFixed(1)}</span></div>
        <div style="opacity:.7;margin-top:2px">km/s</div>`, e.clientX, e.clientY);
    };
    svg.addEventListener("pointermove", move);
    svg.addEventListener("pointerdown", move);
    svg.addEventListener("pointerleave", () => { cross.setAttribute("visibility", "hidden"); hideTip(); });
  }

  function drawCharts(g) {
    const rc = $("#rc"), chart = rcChart(g);
    rc.innerHTML = chart.svg;
    bindHover(rc, g, chart);
    $("#res").innerHTML = resChart(g, chart.xs);
  }

  function verdict(g) {
    const ranked = KEYS.map((k) => [k, g.fits[k].bic]).sort((a, b) => a[1] - b[1]);
    const [best, second] = ranked;
    const d = second[1] - best[1];
    const how = d < 2 ? "only just ahead of" : d < 6 ? "ahead of" : d < 10 ? "clearly ahead of" : "far ahead of";
    return `Best fit: <b>${esc(M[best[0]].label)}</b>, ${how} ${esc(M[second[0]].label)} (ΔBIC ${d.toFixed(1)}).`;
  }

  function paramsTable(g) {
    const bestBic = g.fits[g.best].bic;
    const rows = KEYS.map((k) => [k, g.fits[k]]).sort((a, b) => a[1].bic - b[1].bic).map(([k, f]) => {
      const ps = M[k].params.map((p, i) => {
        const err = f.param_err[p];
        return `<span class="pv">${PARAM_NAMES[p] || esc(p)} = ${num(f.params[p])}${isNum(err) ? ` ± ${num(err)}` : ""} ${UNIT_NAMES[M[k].units[i]] ?? esc(M[k].units[i])}</span>`;
      }).join("");
      const extra = k === "nfw" && f.derived && isNum(f.derived.M200_Msun)
        ? `<span class="pv">M<sub>200</sub> = ${num(f.derived.M200_Msun)} M<sub>☉</sub></span>` : "";
      return `<tr class="${k === g.best ? "best" : ""}"><td><span class="dot" style="background:${M[k].color}"></span>${esc(M[k].label)}</td>
        <td>${ps}${extra}</td><td>${num(f.ups_disk)}</td><td>${num(f.chi2_red)}</td><td>${(f.bic - bestBic).toFixed(1)}</td></tr>`;
    }).join("");
    return `<div class="params-wrap"><table class="params"><thead><tr><th>Model</th><th>Halo parameters</th><th>Υ<sub>disk</sub></th><th>χ²ν</th><th>ΔBIC</th></tr></thead><tbody>${rows}</tbody></table></div>`;
  }

  function select(name, scroll) {
    const g = byName.get(name) || byName.get("NGC3198") || G[0];
    state.selected = g.name;
    const fact = (dt, dd) => `<div><dt>${dt}</dt><dd>${dd}</dd></div>`;
    $("#detail").innerHTML = `
      <div class="detail-head">
        <div>
          <h3>${esc(g.name)}</h3>
          <dl class="facts">
            ${fact("Hubble type", esc(g.type))}
            ${fact("Distance", `${num(g.distance, 1)} Mpc`)}
            ${fact("Inclination", `${num(g.inclination, 0)}°`)}
            ${fact("Flat speed", g.vflat ? `${g.vflat.toFixed(0)} km/s` : "not reached")}
            ${fact("Data points", g.n)}
            ${fact("SPARC quality", QUALITY[g.quality] || "–")}
          </dl>
          <p class="verdict">${verdict(g)}</p>
        </div>
        <figure class="mini"><canvas id="mini-field" role="img" aria-label="Velocity map of ${esc(g.name)} built from its best-fit rotation curve"></canvas>
          <figcaption>Velocity map at ${num(g.inclination, 0)}° tilt</figcaption></figure>
      </div>
      <div class="toggles" role="group" aria-label="Show or hide halo models">
        ${KEYS.map((k) => `<button type="button" class="toggle" data-k="${k}" aria-pressed="${state.on.has(k)}"><i style="background:${M[k].color}"></i>${esc(M[k].label)}</button>`).join("")}
      </div>
      <div class="legend-baryons" aria-label="Line styles for the visible matter">
        ${[["Gas", "gas"], [`Stellar disk (Υ = ${num(g.bar.ups_disk)})`, "disk"]].concat(g.has_bulge ? [[`Bulge (Υ = ${num(g.bar.ups_bul)})`, "bul"]] : []).concat([["All visible matter", "total"]])
          .map(([t, k]) => `<span><svg viewBox="0 0 26 8" aria-hidden="true"><line x1="0" x2="26" y1="4" y2="4" stroke="${GRAY}" stroke-width="2" stroke-dasharray="${DASH[k]}"/></svg>${t}</span>`).join("")}
        <span><svg viewBox="0 0 26 8" aria-hidden="true"><circle cx="13" cy="4" r="3.4" fill="#101b33"/></svg>Measured</span>
      </div>
      <div class="chart" id="rc"></div>
      <div class="chart" id="res"></div>
      ${paramsTable(g)}
      <p class="dl"><a href="plots/${encodeURIComponent(g.name)}.png" download>Download this figure as a PNG</a></p>`;
    drawCharts(g);
    $("#detail .toggles").addEventListener("click", (e) => {
      const b = e.target.closest(".toggle"); if (!b) return;
      const k = b.dataset.k;
      if (state.on.has(k)) { if (state.on.size > 1) state.on.delete(k); } else state.on.add(k);
      $("#detail .toggles").querySelectorAll(".toggle").forEach((t) => t.setAttribute("aria-pressed", state.on.has(t.dataset.k)));
      drawCharts(g);
    });
    const f = renderField($("#mini-field"), g);
    if (f) paintField(f);
    renderTable();
    const row = $(`#tbl tbody tr[data-n="${CSS.escape(g.name)}"]`);
    if (row) {
      // Scroll only the table box, never the page.
      const wrap = $(".tablewrap"), head = $("#tbl thead").offsetHeight;
      const top = row.offsetTop - head, bottom = row.offsetTop + row.offsetHeight;
      if (top < wrap.scrollTop) wrap.scrollTop = top;
      else if (bottom > wrap.scrollTop + wrap.clientHeight) wrap.scrollTop = bottom - wrap.clientHeight;
    }
    if (scroll) $("#explore").scrollIntoView({ behavior: reduced ? "auto" : "smooth" });
  }

  // ------------------------------------------------------------------
  // Boot
  // ------------------------------------------------------------------
  const hashName = () => decodeURIComponent(location.hash.slice(1));
  fillSummary();
  hero();
  shapes();
  cuspCore();
  setupTable();
  const initial = byName.has(hashName()) ? hashName() : "NGC3198";
  select(initial, byName.has(hashName()));
  addEventListener("hashchange", () => { if (byName.has(hashName())) select(hashName(), true); });
  let rz;
  addEventListener("resize", () => {
    clearTimeout(rz);
    rz = setTimeout(() => { const g = byName.get(state.selected); const f = renderField($("#mini-field"), g); if (f) paintField(f); }, 150);
  });
})();
