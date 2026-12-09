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
    const f = { canvas, off, a, b, cx, cy, vmax, dpr, W, H, vr, rmax, sini, g };
    canvas._field = f;
    return f;
  }

  // Hovering a velocity map reads out the line-of-sight speed and the radius in the disk plane.
  function bindFieldHover(canvas) {
    const move = (e) => {
      const f = canvas._field; if (!f) return;
      const rect = canvas.getBoundingClientRect();
      const x = ((e.clientX - rect.left) / rect.width) * f.W, y = ((e.clientY - rect.top) / rect.height) * f.H;
      const dx = (x - f.cx) / f.a, dy = (y - f.cy) / f.b, q = dx * dx + dy * dy;
      if (q > 1) { canvas.style.cursor = ""; return hideTip(); }
      const rn = Math.sqrt(q), c = rn > 1e-9 ? dx / rn : 0, R = rn * f.rmax;
      const vlos = f.vr(R) * f.sini * c;
      const dir = Math.abs(vlos) < 1 ? "" : vlos < 0 ? " (toward us)" : " (away from us)";
      canvas.style.cursor = "crosshair";
      showTip(`<b>${vlos < 0 ? "−" : "+"}${Math.abs(vlos).toFixed(0)} km/s</b>${dir}
        <div class="row"><span>Radius in the disk</span><span>${R.toFixed(1)} kpc</span></div>
        <div class="row"><span>Rotation speed there</span><span>${f.vr(R).toFixed(0)} km/s</span></div>`, e.clientX, e.clientY);
    };
    canvas.addEventListener("pointermove", move);
    canvas.addEventListener("pointerleave", hideTip);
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
    bindFieldHover(canvas);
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

  const NPTS = G.reduce((t, g) => t + g.obs.r.length, 0);
  const fmtInt = (n) => n.toLocaleString("en-US");

  function fillSummary() {
    document.querySelectorAll('[data-fill="n-gal"]').forEach((el) => { el.textContent = N; });
    $("#stats").innerHTML = [[fmtInt(N), "galaxies"], [fmtInt(NPTS), "measured speeds"], [KEYS.length, "halo models"],
      [fmtInt(N * KEYS.length), "fits compared"]].map(([v, t]) => `<div><dt>${t}</dt><dd>${v}</dd></div>`).join("");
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
        <button type="button" class="linkbtn" data-k="${k}">List these ${wins[k]} galaxies →</button>
      </div>`;
    }).join("");
    $("#shapes").addEventListener("click", (e) => {
      const b = e.target.closest(".linkbtn"); if (!b) return;
      setExtra(null);
      clearFilters();
      $("#bestf").value = b.dataset.k;
      goExplore();
    });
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
      showTip(`<b>ΔBIC ${range}</b><br>${names.length} galax${names.length === 1 ? "y" : "ies"}${names.length ? `<br>${esc(shown)}<br><span class="hint">Click to list them</span>` : ""}`, e.clientX, e.clientY);
      svg.style.cursor = names.length ? "pointer" : "";
    });
    svg.addEventListener("pointerleave", hideTip);
    svg.addEventListener("click", (e) => {
      const t = e.target.closest(".hit"); if (!t) return;
      const b = bins[+t.dataset.i]; if (!b.items.length) return;
      const range = `${b.a < 0 ? "−" + -b.a : b.a} to ${b.b < 0 ? "−" + -b.b : b.b}`;
      hideTip();
      setExtra({ label: `ΔBIC(NFW − Burkert) ${range}`, names: b.items.map((it) => it.name) });
      goExplore();
    });
    const groups = {
      core: ["Strongly favour a core", M.burkert.color, items.filter((i) => i.d > 6)],
      cusp: ["Strongly favour a cusp", M.nfw.color, items.filter((i) => i.d < -6)],
      none: ["No clear preference", "#b8c0cc", items.filter((i) => Math.abs(i.d) <= 6)],
    };
    $("#cc-tally").innerHTML = Object.entries(groups).map(([k, [t, c, list]]) =>
      `<div style="--c:${c}"><dt>${t}</dt><dd><button type="button" class="tally-btn" data-g="${k}" aria-label="${t}: ${list.length} galaxies. List them in the explorer">${list.length}<span aria-hidden="true">→</span></button></dd></div>`).join("");
    $("#cc-tally").addEventListener("click", (e) => {
      const b = e.target.closest(".tally-btn"); if (!b) return;
      const [t, , list] = groups[b.dataset.g];
      setExtra({ label: t, names: list.map((i) => i.name) });
      goExplore();
    });
  }

  // ------------------------------------------------------------------
  // Shared helpers for the population charts
  // ------------------------------------------------------------------
  const pow10 = (e) => `10<tspan dy="-6" font-size="9">${e < 0 ? "−" + -e : e}</tspan>`;

  // Find the nearest point (in viewBox units) to a pointer, within a radius.
  function nearest(pts, p, maxD) {
    let best = null, bd = maxD * maxD;
    for (const q of pts) {
      const d = (q.px - p.x) ** 2 + (q.py - p.y) ** 2;
      if (d < bd) { bd = d; best = q; }
    }
    return best;
  }

  // ------------------------------------------------------------------
  // Radial acceleration relation
  // ------------------------------------------------------------------
  const ACC = 1e6 / 3.0857e19; // (km/s)^2 / kpc  ->  m/s^2
  const GDAG = 1.2e-10;
  const rarCurve = (gb) => gb / (1 - Math.exp(-Math.sqrt(gb / GDAG)));
  let rar = null;

  function rarChart() {
    const pts = [];
    G.forEach((g, gi) => {
      const o = g.obs;
      o.r.forEach((r, i) => {
        const v = o.v[i], vb = g.bar.total[i];
        if (!(isNum(r) && isNum(v) && isNum(vb)) || r <= 0 || v <= 0 || vb <= 0) return;
        pts.push({ gi, i, x: Math.log10((vb * vb * ACC) / r), y: Math.log10((v * v * ACC) / r) });
      });
    });
    // Axis range from the 0.5th to 99.5th percentiles, so a few stray points don't shrink the cloud.
    const all = pts.flatMap((p) => [p.x, p.y]).sort((a, b) => a - b);
    const pct = (q) => all[Math.min(all.length - 1, Math.floor(q * all.length))];
    const lo = Math.floor(pct(0.005) * 2) / 2, hi = Math.ceil(pct(0.995) * 2) / 2;
    const full = pts.slice(), nAll = pts.length;
    for (let i = pts.length - 1; i >= 0; i--) {
      const p = pts[i];
      if (p.x < lo || p.x > hi || p.y < lo || p.y > hi) pts.splice(i, 1);
    }
    const W = 620, H = 500, m = { l: 58, r: 14, t: 14, b: 50 };
    const sx = (v) => m.l + ((v - lo) / (hi - lo)) * (W - m.l - m.r);
    const sy = (v) => H - m.b - ((v - lo) / (hi - lo)) * (H - m.t - m.b);
    pts.forEach((p) => { p.px = sx(p.x); p.py = sy(p.y); });

    let s = "";
    for (let e = Math.ceil(lo); e <= hi; e++) {
      s += `<line x1="${m.l}" x2="${W - m.r}" y1="${sy(e)}" y2="${sy(e)}" stroke="#e8ecf1"/>`;
      s += `<line y1="${m.t}" y2="${H - m.b}" x1="${sx(e)}" x2="${sx(e)}" stroke="#e8ecf1"/>`;
      s += `<text x="${m.l - 8}" y="${sy(e) + 4}" text-anchor="end" font-size="12" fill="#7a8498">${pow10(e)}</text>`;
      s += `<text x="${sx(e)}" y="${H - m.b + 20}" text-anchor="middle" font-size="12" fill="#7a8498">${pow10(e)}</text>`;
    }
    s += `<text x="${(m.l + W - m.r) / 2}" y="${H - 6}" text-anchor="middle" font-size="12.5" fill="#4f5b70">Acceleration from visible matter, g<tspan dy="3" font-size="9">bar</tspan><tspan dy="-3"> (m/s²)</tspan></text>`;
    s += `<text transform="translate(14 ${(m.t + H - m.b) / 2}) rotate(-90)" text-anchor="middle" font-size="12.5" fill="#4f5b70">Measured acceleration, g<tspan dy="3" font-size="9">obs</tspan><tspan dy="-3"> (m/s²)</tspan></text>`;
    // 1:1 line: what visible matter alone would give.
    s += `<line x1="${sx(lo)}" y1="${sy(lo)}" x2="${sx(hi)}" y2="${sy(hi)}" stroke="#4f5b70" stroke-width="1.2" stroke-dasharray="5 4"/>`;

    // Points: one path per galaxy would be lighter, but circles keep hover simple.
    s += `<g fill="#101b33" fill-opacity="0.2">${pts.map((p) => `<circle cx="${p.px.toFixed(1)}" cy="${p.py.toFixed(1)}" r="2.2"/>`).join("")}</g>`;
    // McGaugh et al. (2016) fitting function.
    let c = "";
    for (let i = 0; i <= 120; i++) {
      const x = lo + ((hi - lo) * i) / 120, y = Math.log10(rarCurve(10 ** x));
      if (y > hi) break;
      c += `${i ? "L" : "M"}${sx(x).toFixed(1)},${sy(y).toFixed(1)}`;
    }
    s += `<path d="${c}" fill="none" stroke="#1d4fb3" stroke-width="2.4"/>`;
    // Legend in the empty upper-left corner.
    const lx = m.l + 14, ly = m.t + 18;
    s += `<g font-size="12" fill="#4f5b70">
      <rect x="${lx - 8}" y="${ly - 14}" width="236" height="74" rx="8" fill="#fff" fill-opacity="0.9" stroke="#e8ecf1"/>
      <line x1="${lx}" x2="${lx + 24}" y1="${ly - 4}" y2="${ly - 4}" stroke="#1d4fb3" stroke-width="2.4"/>
      <text x="${lx + 32}" y="${ly}">Reference curve (McGaugh et al.)</text>
      <line x1="${lx}" x2="${lx + 24}" y1="${ly + 18}" y2="${ly + 18}" stroke="#4f5b70" stroke-width="1.2" stroke-dasharray="5 4"/>
      <text x="${lx + 32}" y="${ly + 22}">Visible matter only</text>
      <circle cx="${lx + 12}" cy="${ly + 40}" r="3.6" fill="#9e1f2a" stroke="#fff"/>
      <text x="${lx + 32}" y="${ly + 44}" class="rar-sel-name">Selected galaxy</text>
    </g>`;
    s += `<g class="rar-sel"></g><g class="rar-hov"></g>`;
    s += `<rect class="hitarea" x="${m.l}" y="${m.t}" width="${W - m.l - m.r}" height="${H - m.t - m.b}" fill="transparent"/>`;

    const el = $("#rar-chart");
    el.innerHTML = `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="Radial acceleration relation: ${pts.length} measurements from ${N} galaxies fall along one curve that matches visible matter at high acceleration and rises above it at low acceleration">${s}</svg>`;
    const svg = el.firstElementChild;
    const byGal = new Map();
    pts.forEach((p) => { if (!byGal.has(p.gi)) byGal.set(p.gi, []); byGal.get(p.gi).push(p); });
    const trace = (gi, color) => {
      const list = byGal.get(gi) || [];
      return `<path d="${list.map((p, j) => `${j ? "L" : "M"}${p.px.toFixed(1)},${p.py.toFixed(1)}`).join("")}" fill="none" stroke="${color}" stroke-width="1.6" stroke-opacity="0.7"/>` +
        list.map((p) => `<circle cx="${p.px.toFixed(1)}" cy="${p.py.toFixed(1)}" r="3.6" fill="${color}" stroke="#fff" stroke-width="1"/>`).join("");
    };
    rar = {
      highlight(name) {
        const gi = G.findIndex((g) => g.name === name);
        $(".rar-sel", svg).innerHTML = gi >= 0 ? trace(gi, "#9e1f2a") : "";
        $(".rar-sel-name", svg).textContent = gi >= 0 ? `Selected: ${name}` : "Selected galaxy";
      },
    };
    const hov = $(".rar-hov", svg);
    const rarMove = (e) => {
      const p = nearest(pts, svgPoint(svg, e), 14);
      if (!p) { hov.innerHTML = ""; svg.style.cursor = ""; return hideTip(); }
      const g = G[p.gi];
      hov.innerHTML = trace(p.gi, "#1d4fb3");
      svg.style.cursor = "pointer";
      showTip(`<b>${esc(g.name)}</b> at r = ${g.obs.r[p.i].toFixed(2)} kpc
        <div class="row"><span>Measured</span><span>${(10 ** p.y / 1e-10).toFixed(2)}×10<sup>−10</sup></span></div>
        <div class="row"><span>Visible matter</span><span>${(10 ** p.x / 1e-10).toFixed(2)}×10<sup>−10</sup></span></div>
        <div style="opacity:.7;margin-top:2px">m/s² · click to open this galaxy</div>`, e.clientX, e.clientY);
      svg._hover = g.name;
    };
    svg.addEventListener("pointermove", rarMove);
    svg.addEventListener("pointerdown", rarMove);
    svg.addEventListener("pointerleave", () => { hov.innerHTML = ""; svg._hover = null; hideTip(); });
    svg.addEventListener("click", () => { if (svg._hover) { hideTip(); openGalaxy(svg._hover); } });

    // Scatter about the reference curve, in dex, over every point (including any left off the axes).
    const res = full.map((p) => p.y - Math.log10(rarCurve(10 ** p.x)));
    const mean = res.reduce((a, b) => a + b, 0) / res.length;
    const rms = Math.sqrt(res.reduce((a, b) => a + (b - mean) ** 2, 0) / res.length);
    const dmDom = full.filter((p) => p.y - p.x > Math.log10(2)).length;
    $("#rar-tally").innerHTML = `
      <div style="--c:#101b33"><dt>Measurements plotted</dt><dd>${fmtInt(pts.length)}</dd>${nAll > pts.length ? `<p class="tally-note">${nAll - pts.length} outside the axes are left out</p>` : ""}</div>
      <div style="--c:#1d4fb3"><dt>Scatter about the curve</dt><dd>${rms.toFixed(2)} <small>dex</small></dd></div>
      <div style="--c:#9e1f2a"><dt>Points where dark matter outweighs visible matter (g<sub>obs</sub> &gt; 2 g<sub>bar</sub>)</dt><dd>${Math.round((100 * dmDom) / full.length)}<small>%</small></dd></div>`;
  }

  // ------------------------------------------------------------------
  // Fitted halo parameters: NFW concentration and Einasto alpha
  // ------------------------------------------------------------------
  function atBound(key, p, v) {
    const mi = M[key], i = mi.params.indexOf(p);
    if (!mi.lower || i < 0 || !isNum(v)) return null;
    const t = (x) => (mi.log[i] ? Math.log10(x) : x);
    const lo = t(mi.lower[i]), hi = t(mi.upper[i]), q = t(v), tol = 1e-3 * (hi - lo);
    return q - lo < tol ? "lower" : hi - q < tol ? "upper" : null;
  }

  function nfwChart() {
    const W = 520, H = 360, m = { l: 50, r: 14, t: 14, b: 46 };
    const xlo = 1, xhi = Math.log10(500), ylo = 0, yhi = 2; // log10 V200, log10 c
    const sx = (v) => m.l + ((Math.log10(v) - xlo) / (xhi - xlo)) * (W - m.l - m.r);
    const sy = (v) => H - m.b - ((Math.log10(v) - ylo) / (yhi - ylo)) * (H - m.t - m.b);
    const pts = G.map((g) => {
      const f = g.fits.nfw, v = f.params.V200, c = f.params.c;
      return { g, v, c, pin: atBound("nfw", "c", c) || atBound("nfw", "V200", v), px: sx(v), py: sy(c) };
    }).filter((p) => isNum(p.v) && isNum(p.c));
    let s = "";
    s += `<rect x="${m.l}" width="${W - m.l - m.r}" y="${sy(15)}" height="${sy(5) - sy(15)}" fill="#1d4fb3" fill-opacity="0.08"/>`;

    [1, 2, 5, 10, 20, 50, 100].forEach((c) => {
      s += `<line x1="${m.l}" x2="${W - m.r}" y1="${sy(c)}" y2="${sy(c)}" stroke="${c === 1 ? "#c2c9d4" : "#e8ecf1"}"/>`;
      s += `<text x="${m.l - 8}" y="${sy(c) + 4}" text-anchor="end" font-size="12" fill="#7a8498">${c}</text>`;
    });
    [10, 20, 50, 100, 200, 500].forEach((v) => {
      s += `<text x="${sx(v)}" y="${H - m.b + 18}" text-anchor="middle" font-size="12" fill="#7a8498">${v}</text>`;
    });
    s += `<text x="${(m.l + W - m.r) / 2}" y="${H - 6}" text-anchor="middle" font-size="12.5" fill="#4f5b70">Halo circular speed V<tspan dy="3" font-size="9">200</tspan><tspan dy="-3"> (km/s)</tspan></text>`;
    s += `<text transform="translate(14 ${(m.t + H - m.b) / 2}) rotate(-90)" text-anchor="middle" font-size="12.5" fill="#4f5b70">Concentration c</text>`;
    s += `<text x="${m.l + 8}" y="${sy(1) - 7}" font-size="12" fill="#7a8498">lowest c the fit allows</text>`;
    const col = M.nfw.color;
    pts.forEach((p) => {
      s += p.pin
        ? `<circle cx="${p.px.toFixed(1)}" cy="${p.py.toFixed(1)}" r="4" fill="#fff" stroke="${col}" stroke-width="1.6"/>`
        : `<circle cx="${p.px.toFixed(1)}" cy="${p.py.toFixed(1)}" r="4" fill="${col}" fill-opacity="0.75" stroke="#fff" stroke-width="0.8"/>`;
    });
    const pinned = pts.filter((p) => atBound("nfw", "c", p.c) === "lower");
    const inBand = pts.filter((p) => p.c >= 5 && p.c <= 15).length;
    const el = $("#nfw-chart");
    const legend = `<div class="legend-baryons">
      <span><svg viewBox="0 0 26 10" aria-hidden="true"><rect width="26" height="10" fill="#1d4fb3" fill-opacity="0.14"/></svg>Cold dark matter expectation</span>
      <span><svg viewBox="0 0 26 10" aria-hidden="true"><circle cx="13" cy="5" r="4" fill="${col}" fill-opacity="0.75"/></svg>NFW fit</span>
      <span><svg viewBox="0 0 26 10" aria-hidden="true"><circle cx="13" cy="5" r="3.6" fill="#fff" stroke="${col}" stroke-width="1.6"/></svg>Stopped at a parameter bound</span></div>`;
    el.innerHTML = legend + `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="NFW concentration against V200 for ${pts.length} galaxies; ${pinned.length} sit at the lowest allowed concentration of 1">${s}</svg>`;
    $("#nfw-cap").innerHTML = `Only ${inBand} of ${pts.length} fits fall in the expected band. ` +
      `<button type="button" class="linkbtn inline" id="pin-btn">${pinned.length} sit at c = 1</button>, the lowest value allowed, ` +
      `spreading the halo as thinly as the model permits. It is still a cusp, only with the lowest central density NFW allows.`;
    $("#pin-btn").addEventListener("click", () => { setExtra({ label: "NFW concentration at its lower bound", names: pinned.map((p) => p.g.name) }); goExplore(); });
    bindScatter($("svg[role=img]", el), pts, (p) => `<b>${esc(p.g.name)}</b>
      <div class="row"><span>V<sub>200</sub></span><span>${p.v.toFixed(0)} km/s</span></div>
      <div class="row"><span>c</span><span>${p.c.toFixed(1)}${p.pin ? " (at bound)" : ""}</span></div>
      <div class="row"><span>Best fit</span><span>${esc(M[p.g.best].label)}</span></div>`);
  }

  function bindScatter(svg, pts, html) {
    const move = (e) => {
      const p = nearest(pts, svgPoint(svg, e), 12);
      svg._hover = p ? p.g.name : null;
      svg.style.cursor = p ? "pointer" : "";
      if (!p) return hideTip();
      showTip(html(p) + `<div style="opacity:.7;margin-top:2px">click to open</div>`, e.clientX, e.clientY);
    };
    svg.addEventListener("pointermove", move);
    svg.addEventListener("pointerdown", move);
    svg.addEventListener("pointerleave", () => { svg._hover = null; hideTip(); });
    svg.addEventListener("click", () => { if (svg._hover) { hideTip(); openGalaxy(svg._hover); } });
  }

  function einastoChart() {
    const W = 520, H = 360, m = { l: 44, r: 14, t: 28, b: 46 };
    const w = 0.1, nb = 20;
    const bins = Array.from({ length: nb }, (_, i) => ({ a: i * w, b: (i + 1) * w, items: [] }));
    G.forEach((g) => {
      const a = g.fits.einasto.params.alpha; if (!isNum(a)) return;
      bins[Math.min(nb - 1, Math.floor(a / w))].items.push(g.name);
    });
    const maxC = Math.max(...bins.map((b) => b.items.length));
    const step = maxC > 30 ? 10 : 5, top = Math.ceil(maxC / step) * step;
    const sx = (v) => m.l + (v / (nb * w)) * (W - m.l - m.r);
    const sy = (c) => H - m.b - (c / top) * (H - m.t - m.b);
    let s = "";
    for (let c = 0; c <= top; c += step) {
      s += `<line x1="${m.l}" x2="${W - m.r}" y1="${sy(c)}" y2="${sy(c)}" stroke="${c ? "#e8ecf1" : "#c2c9d4"}"/>`;
      s += `<text x="${m.l - 8}" y="${sy(c) + 4}" text-anchor="end" font-size="12" fill="#7a8498">${c}</text>`;
    }
    bins.forEach((b, i) => {
      const n = b.items.length, x = sx(b.a) + 1, bw = sx(b.b) - sx(b.a) - 2;
      if (n) s += `<path d="M${x},${sy(0)} V${sy(n) + 3} q0,-3 3,-3 h${bw - 6} q3,0 3,3 V${sy(0)} Z" fill="${M.einasto.color}"/>`;
      s += `<rect class="hit" data-i="${i}" x="${sx(b.a)}" y="${m.t}" width="${sx(b.b) - sx(b.a)}" height="${H - m.t - m.b}" fill="transparent"/>`;
    });
    [0, 0.5, 1, 1.5, 2].forEach((v) => { s += `<text x="${sx(v)}" y="${H - m.b + 18}" text-anchor="middle" font-size="12" fill="#7a8498">${v}</text>`; });
    s += `<line x1="${sx(0.17)}" x2="${sx(0.17)}" y1="${m.t - 12}" y2="${sy(0)}" stroke="#1d4fb3" stroke-width="1.6" stroke-dasharray="4 3"/>`;
    s += `<text x="${(m.l + W - m.r) / 2}" y="${H - 6}" text-anchor="middle" font-size="12.5" fill="#4f5b70">Fitted α (larger means a flatter centre), galaxies per bin</text>`;
    const el = $("#ein-chart");
    const near = G.filter((g) => Math.abs(g.fits.einasto.params.alpha - 0.17) <= 0.1).length;
    const big = G.filter((g) => g.fits.einasto.params.alpha > 1).length;
    el.innerHTML = `<div class="legend-baryons">
      <span><svg viewBox="0 0 26 10" aria-hidden="true"><rect x="7" width="12" height="10" rx="2" fill="${M.einasto.color}"/></svg>Einasto fits per bin of α</span>
      <span><svg viewBox="0 0 26 10" aria-hidden="true"><line x1="13" x2="13" y1="0" y2="10" stroke="#1d4fb3" stroke-width="1.6" stroke-dasharray="3 2"/></svg>α = 0.17, seen in simulations</span></div>` +
      `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="Histogram of fitted Einasto alpha: ${big} galaxies above 1, ${near} within 0.1 of the simulation value 0.17">${s}</svg>`;
    const top2 = G.filter((g) => atBound("einasto", "alpha", g.fits.einasto.params.alpha) === "upper").length;
    $("#ein-cap").innerHTML = `${near} galaxies land within 0.1 of the simulation value; ${big} push α above 1, ` +
      `turning the profile into a core, and ${top2} stop at α = 2, the highest value allowed. Click a bar to list its galaxies.`;
    const svg = $("svg[role=img]", el);
    svg.addEventListener("pointermove", (e) => {
      const t = e.target.closest(".hit"); if (!t) return hideTip();
      const b = bins[+t.dataset.i], names = b.items;
      const shown = names.slice(0, 8).join(", ") + (names.length > 8 ? `, and ${names.length - 8} more` : "");
      svg.style.cursor = names.length ? "pointer" : "";
      showTip(`<b>α ${b.a.toFixed(1)} to ${b.b.toFixed(1)}</b><br>${names.length} galax${names.length === 1 ? "y" : "ies"}${names.length ? `<br>${esc(shown)}<br><span class="hint">Click to list them</span>` : ""}`, e.clientX, e.clientY);
    });
    svg.addEventListener("pointerleave", hideTip);
    svg.addEventListener("click", (e) => {
      const t = e.target.closest(".hit"); if (!t) return;
      const b = bins[+t.dataset.i]; if (!b.items.length) return;
      hideTip();
      setExtra({ label: `Einasto α ${b.a.toFixed(1)} to ${b.b.toFixed(1)}`, names: b.items });
      goExplore();
    });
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
  const state = { sort: "name", dir: 1, selected: null, on: new Set(KEYS), extra: null, rows: G };
  const TYPE_GROUPS = {
    early: ["Early spirals (S0–Sb)", ["S0", "Sa", "Sab", "Sb"]],
    late: ["Late spirals (Sbc–Sd)", ["Sbc", "Sc", "Scd", "Sd"]],
    irr: ["Magellanic and irregular", ["Sdm", "Sm", "Im", "BCD"]],
  };
  const squash = (t) => t.toLowerCase().replace(/[\s_-]+/g, "");

  // An extra filter set from the charts above (a histogram bar, a tally, a bound), shown as a chip.
  function clearFilters() { $("#q").value = ""; $("#bestf").value = ""; $("#typef").value = ""; }

  function setExtra(extra) {
    if (extra) clearFilters();
    state.extra = extra ? { label: extra.label, names: new Set(extra.names) } : null;
    const el = $("#chips");
    el.innerHTML = state.extra
      ? `<span class="chip">${esc(state.extra.label)} <span class="n">${state.extra.names.size}</span>` +
        `<button type="button" aria-label="Clear the filter: ${esc(state.extra.label)}">×</button></span>`
      : "";
    renderTable();
  }

  function goExplore() {
    renderTable();
    $("#explore").scrollIntoView({ behavior: reduced ? "auto" : "smooth" });
    const first = state.rows[0];
    if (first && !state.rows.some((g) => g.name === state.selected)) openGalaxy(first.name, false);
  }

  function openGalaxy(name, scroll = true) {
    history.replaceState(null, "", `#${name}`);
    select(name, scroll);
  }

  let toastT;
  function toast(msg) {
    const t = $("#toast");
    t.textContent = msg; t.hidden = false;
    clearTimeout(toastT);
    toastT = setTimeout(() => { t.hidden = true; }, 1800);
  }

  function tableHead() {
    $("#tbl thead").innerHTML = "<tr>" + cols.map((c) => {
      const sorted = state.sort === c.key ? ` aria-sort="${state.dir > 0 ? "ascending" : "descending"}"` : "";
      const title = c.key === "margin" ? ' title="BIC lead over the second-best model"' : c.key === "chi" ? ' title="Reduced chi-squared of the best model"' : c.key === "vflat" ? ' title="Flat rotation speed, km/s"' : "";
      return `<th class="${c.l ? "l" : ""}"${sorted} scope="col"><button type="button" data-k="${c.key}"${title}>${c.label}</button></th>`;
    }).join("") + "</tr>";
  }

  function renderTable() {
    const q = squash($("#q").value.trim()), b = $("#bestf").value, t = $("#typef").value;
    const types = t ? TYPE_GROUPS[t][1] : null;
    const col = cols.find((c) => c.key === state.sort);
    const rows = G.filter((g) => (!q || squash(g.name).includes(q) || g.type.toLowerCase() === q) && (!b || g.best === b) &&
      (!types || types.includes(g.type)) && (!state.extra || state.extra.names.has(g.name)))
      .sort((x, y) => {
        const a = col.get(x), c = col.get(y);
        if (a == null) return 1;
        if (c == null) return -1;
        return (a < c ? -1 : a > c ? 1 : 0) * state.dir;
      });
    $("#tbl tbody").innerHTML = rows.map((g) =>
      `<tr tabindex="0" data-n="${esc(g.name)}" aria-selected="${g.name === state.selected}">` +
      cols.map((c) => `<td class="${c.l ? "l" : ""} ${c.cls || ""}">${c.cell(g)}</td>`).join("") + "</tr>").join("");
    state.rows = rows;
    $("#count").innerHTML = (rows.length === N ? `${N} galaxies` : `${rows.length} of ${N} galaxies`) +
      (rows.length < N ? ` · <button type="button" class="linkbtn inline" id="reset">Show all</button>` : "");
    if (!rows.length) $("#tbl tbody").innerHTML = `<tr class="empty"><td colspan="${cols.length}">No galaxies match these filters.</td></tr>`;
    tableHead();
  }

  function setupTable() {
    KEYS.forEach((k) => $("#bestf").insertAdjacentHTML("beforeend", `<option value="${k}">Best fit: ${esc(M[k].label)}</option>`));
    Object.entries(TYPE_GROUPS).forEach(([k, [label, list]]) => {
      const n = G.filter((g) => list.includes(g.type)).length;
      $("#typef").insertAdjacentHTML("beforeend", `<option value="${k}">${label} (${n})</option>`);
    });
    $("#q").addEventListener("input", renderTable);
    $("#bestf").addEventListener("change", renderTable);
    $("#typef").addEventListener("change", renderTable);
    $("#chips").addEventListener("click", (e) => { if (e.target.closest("button")) setExtra(null); });
    $("#count").addEventListener("click", (e) => {
      if (!e.target.closest("#reset")) return;
      clearFilters();
      setExtra(null);
    });
    $("#tbl thead").addEventListener("click", (e) => {
      const btn = e.target.closest("button"); if (!btn) return;
      const k = btn.dataset.k;
      state.dir = state.sort === k ? -state.dir : 1;
      state.sort = k;
      renderTable();
      $(`#tbl thead button[data-k="${k}"]`).focus();
    });
    const pick = (tr) => { if (!tr || !tr.dataset.n) return; openGalaxy(tr.dataset.n, false); };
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
        const err = f.param_err[p], b = atBound(k, p, f.params[p]);
        const flag = b ? ` <span class="bound" title="The fit pushed this parameter to the ${b} edge of its allowed range, so it has no error bar">at ${b} bound</span>` : "";
        return `<span class="pv">${PARAM_NAMES[p] || esc(p)} = ${num(f.params[p])}${isNum(err) ? ` ± ${num(err)}` : ""} ${UNIT_NAMES[M[k].units[i]] ?? esc(M[k].units[i])}${flag}</span>`;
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
      <div class="detail-nav">
        <button type="button" class="navbtn" data-step="-1" aria-label="Previous galaxy in the list" title="Previous (←)">←</button>
        <span class="pos" id="pos"></span>
        <button type="button" class="navbtn" data-step="1" aria-label="Next galaxy in the list" title="Next (→)">→</button>
        <button type="button" class="navbtn wide" data-step="random">Random galaxy</button>
      </div>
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
      <div class="dl">
        <button type="button" class="act" data-act="link">Copy link</button>
        <button type="button" class="act" data-act="csv">Download data (CSV)</button>
        <a class="act" href="plots/${encodeURIComponent(g.name)}.png" download>Download figure (PNG)</a>
      </div>`;
    drawCharts(g);
    $("#detail .detail-nav").addEventListener("click", (e) => {
      const b = e.target.closest(".navbtn"); if (b) step(b.dataset.step);
    });
    $("#detail .dl").addEventListener("click", (e) => {
      const b = e.target.closest("button.act"); if (!b) return;
      if (b.dataset.act === "csv") downloadCSV(g);
      else copyLink(g);
    });
    $("#detail .toggles").addEventListener("click", (e) => {
      const b = e.target.closest(".toggle"); if (!b) return;
      const k = b.dataset.k;
      if (state.on.has(k)) { if (state.on.size > 1) state.on.delete(k); } else state.on.add(k);
      $("#detail .toggles").querySelectorAll(".toggle").forEach((t) => t.setAttribute("aria-pressed", state.on.has(t.dataset.k)));
      drawCharts(g);
    });
    const f = renderField($("#mini-field"), g);
    if (f) paintField(f);
    bindFieldHover($("#mini-field"));
    renderTable();
    updatePos();
    if (rar) rar.highlight(g.name);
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

  function updatePos() {
    const el = $("#pos"); if (!el) return;
    const i = state.rows.findIndex((g) => g.name === state.selected);
    el.textContent = i >= 0 ? `${i + 1} of ${state.rows.length}` : "not in the filtered list";
  }

  function step(dir) {
    const rows = state.rows.length ? state.rows : G;
    let next;
    if (dir === "random") {
      const pool = rows.length > 1 ? rows.filter((g) => g.name !== state.selected) : rows;
      next = pool[Math.floor(Math.random() * pool.length)];
    } else {
      const i = rows.findIndex((g) => g.name === state.selected), d = +dir;
      next = i < 0 ? rows[0] : rows[(i + d + rows.length) % rows.length];
    }
    if (next) openGalaxy(next.name, false);
  }

  function copyLink(g) {
    const url = `${location.origin}${location.pathname}#${g.name}`;
    const done = () => toast("Link copied");
    if (navigator.clipboard && window.isSecureContext) navigator.clipboard.writeText(url).then(done, () => prompt("Copy this link", url));
    else prompt("Copy this link", url);
  }

  function downloadCSV(g) {
    const o = g.obs, b = g.bar;
    const head = ["r_kpc", "v_obs", "v_err", "v_gas", "v_disk", ...(g.has_bulge ? ["v_bulge"] : []), "v_baryons", ...KEYS.map((k) => `v_${k}`)];
    const lines = [
      `# ${g.name} (SPARC), type ${g.type}, distance ${g.distance} Mpc, inclination ${g.inclination} deg`,
      `# Speeds in km/s. v_disk and v_bulge are scaled by the best-fit mass-to-light ratios (disk ${b.ups_disk}${g.has_bulge ? `, bulge ${b.ups_bul}` : ""}).`,
      `# v_<model> is each halo model's total rotation curve at the measured radii. Best fit by BIC: ${g.best}.`,
      head.join(","),
    ];
    o.r.forEach((r, i) => {
      lines.push([r, o.v[i], o.e[i], b.gas[i], b.disk[i], ...(g.has_bulge ? [b.bul[i]] : []), b.total[i], ...KEYS.map((k) => g.at_obs[k][i])].join(","));
    });
    const url = URL.createObjectURL(new Blob([lines.join("\n") + "\n"], { type: "text/csv" }));
    const a = Object.assign(document.createElement("a"), { href: url, download: `${g.name}_rotation_curve.csv` });
    document.body.append(a); a.click(); a.remove();
    setTimeout(() => URL.revokeObjectURL(url), 1000);
  }

  // Left/right arrow keys step through the galaxy list, unless the user is typing or using a control.
  addEventListener("keydown", (e) => {
    if (e.key !== "ArrowLeft" && e.key !== "ArrowRight") return;
    if (e.altKey || e.ctrlKey || e.metaKey || e.shiftKey) return;
    const t = e.target instanceof Element ? e.target : null;
    if (t && t.closest("input, select, textarea, [contenteditable], [role=slider], .tablewrap, .params-wrap")) return;
    const ex = $("#explore").getBoundingClientRect();
    if (ex.bottom <= 0 || ex.top >= innerHeight) return;
    e.preventDefault();
    step(e.key === "ArrowLeft" ? -1 : 1);
  });

  // Highlight the nav link for the section in view.
  function scrollSpy() {
    const links = [...document.querySelectorAll('.top nav a[href^="#"]')];
    const map = new Map(links.map((a) => [a.getAttribute("href").slice(1), a]));
    const seen = new Map();
    const io = new IntersectionObserver((entries) => {
      entries.forEach((en) => seen.set(en.target.id, en.isIntersecting));
      let cur = null;
      for (const id of map.keys()) if (seen.get(id)) { cur = id; break; }
      links.forEach((a) => a.classList.toggle("on", a === map.get(cur)));
      const nav = $(".top nav"), on = map.get(cur);
      if (on && nav.scrollWidth > nav.clientWidth) nav.scrollTo({ left: on.offsetLeft - nav.clientWidth / 2 + on.offsetWidth / 2, behavior: reduced ? "auto" : "smooth" });
    }, { rootMargin: "-40% 0px -55% 0px" });
    map.forEach((_, id) => { const el = document.getElementById(id); if (el) io.observe(el); });
  }

  // ------------------------------------------------------------------
  // Boot
  // ------------------------------------------------------------------
  const hashName = () => decodeURIComponent(location.hash.slice(1));
  fillSummary();
  hero();
  shapes();
  cuspCore();
  rarChart();
  nfwChart();
  einastoChart();
  setupTable();
  scrollSpy();
  const top = $(".top");
  const stuck = () => top.classList.toggle("stuck", scrollY > 4);
  addEventListener("scroll", stuck, { passive: true });
  stuck();
  const initial = byName.has(hashName()) ? hashName() : "NGC3198";
  select(initial, byName.has(hashName()));
  addEventListener("hashchange", () => { if (byName.has(hashName())) select(hashName(), true); });
  let rz;
  addEventListener("resize", () => {
    clearTimeout(rz);
    rz = setTimeout(() => { const g = byName.get(state.selected); const f = renderField($("#mini-field"), g); if (f) paintField(f); }, 150);
  });
})();
