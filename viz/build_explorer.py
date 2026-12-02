#!/usr/bin/env python3
"""
Build the standalone interactive GitHub Pages explorer at ./docs/index.html
from verified solver outputs in ./results/.

Zero backend required: opens directly in any browser or via GitHub Pages.
"""

from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np
from scipy.io import loadmat

ROOT = Path(__file__).resolve().parent.parent
RESULTS = ROOT / "results"
DOCS = ROOT / "docs"
DOCS.mkdir(exist_ok=True)


def rlist(arr: np.ndarray, digits: int = 6):
    return np.round(arr, digits).tolist()


def main():
    exp1_mat = loadmat(RESULTS / "exp1_fields.mat")
    exp2_mat = loadmat(RESULTS / "exp2_fields.mat")
    exp1_sum = json.loads((RESULTS / "exp1_summary.json").read_text(encoding="utf-8"))
    exp3_sum = json.loads((RESULTS / "exp3_summary.json").read_text(encoding="utf-8"))

    with (RESULTS / "exp1_convergence.csv").open("r", encoding="utf-8") as f:
        conv_rows = list(csv.DictReader(f))
    with (RESULTS / "exp2_physics.csv").open("r", encoding="utf-8") as f:
        phys_rows = list(csv.DictReader(f))

    # Downsample 102x102 -> 52x52? Even better: we already saved exact M = 50 (52x52) grids!
    # For paper MMS refinement scrubber: M = 10, 20, 40, 50, 100 (stride 2 on M=100 -> 52x52 display)
    refinement = {}
    for m in [10, 20, 40, 50, 100]:
        x = exp1_mat[f"xS_M{m}"].ravel()
        y = exp1_mat[f"yS_M{m}"].ravel()
        U = exp1_mat[f"U_num_M{m}"]
        Ue = exp1_mat[f"U_exact_M{m}"]
        E = U - Ue
        linf = float(np.max(np.abs(E)))
        l2 = float(np.sqrt(np.sum(E ** 2) * (1.0 / m) ** 2))
        # Stride 2 on M=100 for snappy browser rendering while keeping exact L_inf/L_2 stats
        if m == 100:
            sl = np.r_[0, np.arange(1, len(x) - 1, 2), len(x) - 1]
            x_d, y_d = x[sl], y[sl]
            U_d = U[np.ix_(sl, sl)].T
            E_d = E[np.ix_(sl, sl)].T
        else:
            x_d, y_d = x, y
            U_d = U.T
            E_d = E.T
        refinement[str(m)] = {
            "x": rlist(x_d, 4),
            "y": rlist(y_d, 4),
            "u": rlist(U_d, 8),
            "err": rlist(E_d, 9),
            "linf": linf,
            "l2": l2,
        }

    # Three physical plates at M = 50 (exact 52x52 nodes, crisp & fast in WebGL)
    x50 = exp2_mat["xS_50"].ravel()
    plates = {
        "paper": {
            "name": "Paper Manufactured Plate",
            "formula": "u = x⁴(x−1)² y⁴(y−1)²",
            "subtitle": "CSRCR2026-13 verification benchmark — asymmetric peak at (2/3, 2/3).",
            "x": rlist(exp1_mat["xS_M50"].ravel(), 4),
            "u": rlist(exp1_mat["U_num_M50"].T, 8),
            "aux_label": "Signed Error (u_num − u_exact)",
            "aux": rlist((exp1_mat["U_num_M50"] - exp1_mat["U_exact_M50"]).T, 9),
        },
        "timoshenko": {
            "name": "Timoshenko Uniform Pressure (f = 1)",
            "formula": "Δ²u = 1  (Timoshenko 1959 ref: u_max = 0.0012653)",
            "subtitle": "Classic clamped square plate under uniform load — matches Timoshenko to 0.015% at M=160.",
            "x": rlist(x50, 4),
            "u": rlist(exp2_mat["U_timo_50"].T, 8),
            "aux_label": "Bending Moment Proxy (−Δu, M=100 stride-2)",
            "aux": rlist(exp2_mat["Lap_timo_100"][1:-1:2, 1:-1:2].T, 6),
            "aux_x": rlist(exp2_mat["xS_100"].ravel()[1:-1:2], 4),
        },
        "thumb": {
            "name": "Off-Center 'Thumb Press' Load",
            "formula": "f(x,y) = 100 exp(−[(x−0.34)²+(y−0.66)²] / 2σ²)",
            "subtitle": "Localized load pressing off-center — watch the clamped walls resist bending.",
            "x": rlist(x50, 4),
            "u": rlist(exp2_mat["U_gauss_50"].T, 8),
            "aux_label": "Bending Moment Proxy (−Δu, M=100 stride-2)",
            "aux": rlist(exp2_mat["Lap_gauss_100"][1:-1:2, 1:-1:2].T, 6),
            "aux_x": rlist(exp2_mat["xS_100"].ravel()[1:-1:2], 4),
        },
    }

    # M = 5 Method Anatomy data for interactive node-to-matrix inspector
    m5 = {
        "xS": rlist(exp1_mat["xS5"].ravel(), 4),
        "idx_dir": exp1_mat["idx_dir5"].ravel().astype(int).tolist(),
        "idx_neu": exp1_mat["idx_neu5"].ravel().astype(int).tolist(),
        "idx_keep": exp1_mat["idx_keep5"].ravel().astype(int).tolist(),
        "neu_map": exp1_mat["neu_bdy_map5"].astype(int).tolist(),
        "A_r": exp1_mat["A5_r"].ravel().astype(int).tolist(),
        "A_c": exp1_mat["A5_c"].ravel().astype(int).tolist(),
        "Amod_r": exp1_mat["Amod5_r"].ravel().astype(int).tolist(),
        "Amod_c": exp1_mat["Amod5_c"].ravel().astype(int).tolist(),
        "AFF_r": exp1_mat["AFF5_r"].ravel().astype(int).tolist(),
        "AFF_c": exp1_mat["AFF5_c"].ravel().astype(int).tolist(),
    }

    conv_summary = [
        {
            "M": int(r["M"]),
            "h": float(r["h"]),
            "L_inf": float(r["L_inf"]),
            "L_2": float(r["L_2"]),
            "solve_s": float(r["solve_s"]),
        }
        for r in conv_rows
    ]

    payload = {
        "plates": plates,
        "refinement": refinement,
        "m5": m5,
        "conv": conv_summary,
        "summary": exp1_sum,
        "stress": exp3_sum,
    }

    html = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Mimetic Biharmonic Clamped Plate — Interactive Explorer (CSRCR2026-13)</title>
<script src="https://cdn.plot.ly/plotly-2.35.2.min.js"></script>
<style>
  :root {{
    --bg: #0f172a;
    --panel: #1e293b;
    --card: #ffffff;
    --ink: #0f172a;
    --muted: #475569;
    --border: #e2e8f0;
    --cobalt: #0072B2;
    --vermilion: #D55E00;
    --emerald: #009E73;
    --coral: #E11D48;
  }}
  * {{ box-sizing: border-box; }}
  body {{
    margin: 0;
    font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, "Helvetica Neue", Arial, sans-serif;
    background: #f8fafc;
    color: var(--ink);
    line-height: 1.5;
  }}
  header {{
    background: linear-gradient(135deg, #0f172a 0%, #1e3a5f 100%);
    color: #f8fafc;
    padding: 28px 24px 22px;
    border-bottom: 3px solid var(--cobalt);
  }}
  .wrap {{ max-width: 1180px; margin: 0 auto; padding: 0 20px; }}
  header h1 {{ margin: 0 0 6px; font-size: 1.65rem; font-weight: 700; letter-spacing: -0.02em; }}
  header p {{ margin: 0; color: #cbd5e1; font-size: 0.96rem; max-width: 820px; }}
  .pills {{ display: flex; flex-wrap: wrap; gap: 10px; margin-top: 14px; }}
  .pill {{
    background: rgba(255,255,255,0.1);
    border: 1px solid rgba(255,255,255,0.2);
    border-radius: 999px;
    padding: 4px 12px;
    font-size: 0.82rem;
    color: #e2e8f0;
  }}
  .pill strong {{ color: #38bdf8; }}
  .tabs {{
    display: flex;
    gap: 8px;
    margin: 22px auto 16px;
    border-bottom: 1px solid var(--border);
    padding-bottom: 8px;
    flex-wrap: wrap;
  }}
  .tab-btn {{
    appearance: none;
    border: 1px solid var(--border);
    background: #fff;
    color: var(--muted);
    padding: 9px 16px;
    border-radius: 8px;
    font-size: 0.92rem;
    font-weight: 600;
    cursor: pointer;
    transition: all 0.15s ease;
  }}
  .tab-btn:hover {{ border-color: var(--cobalt); color: var(--cobalt); }}
  .tab-btn.active {{
    background: var(--cobalt);
    border-color: var(--cobalt);
    color: #fff;
    box-shadow: 0 2px 8px rgba(0, 114, 178, 0.25);
  }}
  .section {{ display: none; }}
  .section.active {{ display: block; }}
  .card {{
    background: var(--card);
    border: 1px solid var(--border);
    border-radius: 12px;
    padding: 18px 20px;
    margin-bottom: 18px;
    box-shadow: 0 1px 3px rgba(15, 23, 42, 0.04);
  }}
  .controls {{
    display: flex;
    flex-wrap: wrap;
    align-items: center;
    gap: 16px;
    margin-bottom: 14px;
    padding-bottom: 12px;
    border-bottom: 1px solid #f1f5f9;
  }}
  .ctrl-group {{ display: flex; align-items: center; gap: 8px; font-size: 0.9rem; }}
  select, input[type="range"] {{ accent-color: var(--cobalt); }}
  select {{
    padding: 6px 10px;
    border-radius: 6px;
    border: 1px solid #cbd5e1;
    background: #fff;
    font-size: 0.9rem;
    color: var(--ink);
  }}
  .grid-2 {{ display: grid; grid-template-columns: 1.15fr 1fr; gap: 16px; }}
  .grid-3 {{ display: grid; grid-template-columns: 1fr 1fr 1fr; gap: 14px; }}
  @media (max-width: 900px) {{
    .grid-2, .grid-3 {{ grid-template-columns: 1fr; }}
  }}
  .plot-box {{ width: 100%; height: 420px; }}
  .plot-sm {{ width: 100%; height: 340px; }}
  .kpi-row {{ display: flex; flex-wrap: wrap; gap: 12px; margin-bottom: 12px; }}
  .kpi {{
    flex: 1 1 160px;
    background: #f8fafc;
    border: 1px solid var(--border);
    border-radius: 8px;
    padding: 10px 14px;
  }}
  .kpi .lbl {{ font-size: 0.76rem; text-transform: uppercase; letter-spacing: 0.04em; color: var(--muted); }}
  .kpi .val {{ font-size: 1.12rem; font-weight: 700; color: var(--ink); margin-top: 2px; }}
  .note {{ font-size: 0.88rem; color: var(--muted); margin: 4px 0 0; }}
  footer {{
    text-align: center;
    padding: 24px 16px 36px;
    font-size: 0.84rem;
    color: var(--muted);
  }}
  footer a {{ color: var(--cobalt); text-decoration: none; font-weight: 600; }}
</style>
</head>
<body>
<header>
  <div class="wrap">
    <h1>Numerical Solution of the Biharmonic Equation using Mimetic Differences</h1>
    <p>Interactive companion to CSRC Report <strong>CSRCR2026-13</strong> (Vinayaka Hegde &amp; Miguel A. Dumett, SDSU). Explore real computed clamped plates, scrub O(h²) error decay, and inspect how boundary conditions reshape the mimetic bilaplacian.</p>
    <div class="pills">
      <span class="pill">Observed slope: <strong>L∞ = {exp1_sum['slope_Linf_asym']:.2f} · L₂ = {exp1_sum['slope_L2_asym']:.2f}</strong></span>
      <span class="pill">Finest grid (M=400): <strong>160,000 DOFs · 12.9 nnz/row</strong></span>
      <span class="pill">Timoshenko (f=1): <strong>0.015% error at M=160</strong></span>
      <span class="pill">Powered by <strong>MOLE (k=2)</strong></span>
    </div>
  </div>
</header>

<main class="wrap">
  <div class="tabs">
    <button class="tab-btn active" onclick="showTab('tab-plates', this)">1. 3D Clamped Plate Playground</button>
    <button class="tab-btn" onclick="showTab('tab-refine', this)">2. Grid Refinement Scrubber (M = 10 → 100)</button>
    <button class="tab-btn" onclick="showTab('tab-anatomy', this)">3. Interactive Matrix Surgery (M = 5)</button>
  </div>

  <!-- TAB 1: PLATES -->
  <section id="tab-plates" class="section active">
    <div class="card">
      <div class="controls">
        <div class="ctrl-group">
          <label for="plateSelect"><strong>Load Regime:</strong></label>
          <select id="plateSelect" onchange="renderPlate()">
            <option value="paper">Paper Manufactured Plate — x⁴(x−1)² y⁴(y−1)²</option>
            <option value="timoshenko">Timoshenko Uniform Pressure (f = 1)</option>
            <option value="thumb">Off-Center "Thumb Press" Gaussian Load</option>
          </select>
        </div>
        <div class="ctrl-group">
          <label for="sliceSlider"><strong>1D Cross-Section y₀:</strong> <span id="sliceVal">0.66</span></label>
          <input id="sliceSlider" type="range" min="1" max="50" value="34" oninput="renderPlateSlice()">
        </div>
      </div>
      <p id="plateDesc" class="note"></p>
      <div class="grid-2" style="margin-top:12px;">
        <div id="plate3d" class="plot-box"></div>
        <div id="plateAux" class="plot-box"></div>
      </div>
    </div>
    <div class="card">
      <strong>Beam Cross-Section u(x, y₀) — Notice the Flat Zero-Slope Clamped Edges (∂ₙu = 0)</strong>
      <div id="plateSlice" style="width:100%; height:240px; margin-top:6px;"></div>
    </div>
  </section>

  <!-- TAB 2: REFINEMENT SCRUBBER -->
  <section id="tab-refine" class="section">
    <div class="card">
      <div class="controls">
        <div class="ctrl-group">
          <label for="mSlider"><strong>Grid Resolution M:</strong> <span id="mLabel" style="color:var(--cobalt); font-weight:700;">M = 100</span></label>
          <input id="mSlider" type="range" min="0" max="4" step="1" value="4" oninput="renderRefinement()">
        </div>
        <span class="note">Scrub left ↔ right to watch the signed pointwise error collapse at O(h²).</span>
      </div>
      <div class="kpi-row">
        <div class="kpi"><div class="lbl">Grid Spacing h</div><div class="val" id="kpiH">—</div></div>
        <div class="kpi"><div class="lbl">Reduced DOFs (M²)</div><div class="val" id="kpiDof">—</div></div>
        <div class="kpi"><div class="lbl">Max Error ‖e‖∞</div><div class="val" id="kpiLinf">—</div></div>
        <div class="kpi"><div class="lbl">Error Drop vs M=10</div><div class="val" id="kpiDrop">—</div></div>
      </div>
      <div class="grid-2">
        <div id="refineErr" class="plot-box"></div>
        <div id="refineConv" class="plot-box"></div>
      </div>
    </div>
  </section>

  <!-- TAB 3: M = 5 INTERACTIVE MATRIX ANATOMY -->
  <section id="tab-anatomy" class="section">
    <div class="card">
      <p class="note" style="margin-bottom:12px;">
        <strong>Click any node</strong> on the M = 5 staggered grid (left) to trace its exact row through
        <code>A = L²₂D</code> → Neumann row replacement (<code>robinBC2D</code>) → Dirichlet elimination (<code>A_FF</code>).
      </p>
      <div id="nodeInfo" class="kpi" style="margin-bottom:14px;">
        <div class="lbl">Selected Node</div>
        <div class="val" id="nodeDetail">Click a node on the 7×7 grid below (default: inner-ring Neumann node #10)</div>
      </div>
      <div class="grid-3">
        <div id="m5Grid" class="plot-sm"></div>
        <div id="m5Amod" class="plot-sm"></div>
        <div id="m5AFF" class="plot-sm"></div>
      </div>
    </div>
  </section>
</main>

<footer>
  Built directly from verified MATLAB/Octave outputs in <code>results/</code> ·
  <a href="https://github.com/v1nayh3g/Numerical-Solution-of-the-Biharmonic-Equation-using-Mimetic-Differences" target="_blank">GitHub Repository</a> ·
  Licensed under GNU GPL v3
</footer>

<script>
const DATA = {json.dumps(payload, separators=(",", ":"))};
const M_STEPS = [10, 20, 40, 50, 100];
let selectedNode = 10;

function showTab(id, btn) {{
  document.querySelectorAll('.section').forEach(s => s.classList.remove('active'));
  document.querySelectorAll('.tab-btn').forEach(b => b.classList.remove('active'));
  document.getElementById(id).classList.add('active');
  btn.classList.add('active');
  if (id === 'tab-plates') {{ renderPlate(); }}
  if (id === 'tab-refine') {{ renderRefinement(); }}
  if (id === 'tab-anatomy') {{ renderAnatomy(selectedNode); }}
}}

function renderPlate() {{
  const key = document.getElementById('plateSelect').value;
  const p = DATA.plates[key];
  document.getElementById('plateDesc').innerHTML = `<strong>${{p.formula}}</strong> — ${{p.subtitle}}`;

  // 3D Surface
  Plotly.newPlot('plate3d', [{{
    type: 'surface',
    x: p.x, y: p.x, z: p.u,
    colorscale: 'Viridis',
    contours: {{ z: {{ show: true, usecolormap: true, project: {{ z: true }} }} }},
    showscale: false,
  }}], {{
    margin: {{ l: 0, r: 0, t: 34, b: 0 }},
    title: {{ text: '3D Deflection u(x, y)', font: {{ size: 14 }} }},
    scene: {{
      xaxis: {{ title: 'x' }}, yaxis: {{ title: 'y' }}, zaxis: {{ title: 'u' }},
      camera: {{ eye: {{ x: 1.55, y: -1.55, z: 1.05 }} }},
    }},
  }}, {{ responsive: true }});

  // 2D Aux contour (signed error or bending moment)
  const axX = p.aux_x || p.x;
  let maxAbs = 0;
  for (const row of p.aux) for (const v of row) maxAbs = Math.max(maxAbs, Math.abs(v));
  Plotly.newPlot('plateAux', [{{
    type: 'contour',
    x: axX, y: axX, z: p.aux,
    colorscale: 'RdBu',
    reversescale: true,
    zmin: -maxAbs, zmax: maxAbs,
    contours: {{ coloring: 'heatmap' }},
    colorbar: {{ thickness: 14 }},
  }}], {{
    margin: {{ l: 48, r: 16, t: 34, b: 42 }},
    title: {{ text: p.aux_label, font: {{ size: 14 }} }},
    xaxis: {{ title: 'x', scaleanchor: 'y' }},
    yaxis: {{ title: 'y' }},
  }}, {{ responsive: true }});

  renderPlateSlice();
}}

function renderPlateSlice() {{
  const key = document.getElementById('plateSelect').value;
  const p = DATA.plates[key];
  const idx = parseInt(document.getElementById('sliceSlider').value, 10);
  const clampedIdx = Math.min(idx, p.x.length - 1);
  const y0 = p.x[clampedIdx];
  document.getElementById('sliceVal').textContent = y0.toFixed(2);
  const profile = p.u[clampedIdx];

  Plotly.newPlot('plateSlice', [{{
    x: p.x, y: profile,
    type: 'scatter', mode: 'lines',
    line: {{ color: '#0072B2', width: 3 }},
    fill: 'tozeroy', fillcolor: 'rgba(0,114,178,0.12)',
  }}], {{
    margin: {{ l: 56, r: 18, t: 10, b: 36 }},
    xaxis: {{ title: 'x', range: [0, 1] }},
    yaxis: {{ title: `u(x, ${{y0.toFixed(2)}})`, rangemode: 'tozero' }},
  }}, {{ responsive: true }});
}}

function renderRefinement() {{
  const idx = parseInt(document.getElementById('mSlider').value, 10);
  const M = M_STEPS[idx];
  const r = DATA.refinement[String(M)];
  const baseLinf = DATA.refinement['10'].linf;

  document.getElementById('mLabel').textContent = `M = ${{M}}`;
  document.getElementById('kpiH').textContent = (1 / M).toFixed(4);
  document.getElementById('kpiDof').textContent = (M * M).toLocaleString();
  document.getElementById('kpiLinf').textContent = r.linf.toExponential(3);
  document.getElementById('kpiDrop').textContent = `${{(baseLinf / r.linf).toFixed(1)}}× smaller`;

  let maxAbs = r.linf;
  Plotly.newPlot('refineErr', [{{
    type: 'contour',
    x: r.x, y: r.y, z: r.err,
    colorscale: 'RdBu', reversescale: true,
    zmin: -maxAbs, zmax: maxAbs,
    contours: {{ coloring: 'heatmap' }},
    colorbar: {{ thickness: 14 }},
  }}], {{
    margin: {{ l: 48, r: 16, t: 36, b: 42 }},
    title: {{ text: `Signed Error u_num − u_exact (M = ${{M}})`, font: {{ size: 14 }} }},
    xaxis: {{ title: 'x', scaleanchor: 'y' }},
    yaxis: {{ title: 'y' }},
  }}, {{ responsive: true }});

  const c = DATA.conv;
  const activeRow = c.find(d => d.M === M);
  Plotly.newPlot('refineConv', [
    {{
      x: c.map(d => d.h), y: c.map(d => d.L_inf),
      name: 'L∞ error', mode: 'lines+markers',
      line: {{ color: '#0072B2', width: 2.5 }}, marker: {{ size: 7 }},
    }},
    {{
      x: c.map(d => d.h), y: c.map(d => d.L_2),
      name: 'L₂ error', mode: 'lines+markers',
      line: {{ color: '#D55E00', width: 2.5 }}, marker: {{ size: 7, symbol: 'square' }},
    }},
    {{
      x: [activeRow.h], y: [activeRow.L_inf],
      name: `Selected M=${{M}}`, mode: 'markers',
      marker: {{ size: 14, color: '#E11D48', line: {{ color: '#fff', width: 2 }} }},
    }},
  ], {{
    margin: {{ l: 58, r: 16, t: 36, b: 44 }},
    title: {{ text: 'O(h²) Convergence (all 9 grids up to M = 400)', font: {{ size: 14 }} }},
    xaxis: {{ title: 'Grid spacing h (finer →)', type: 'log', autorange: 'reversed' }},
    yaxis: {{ title: 'Error norm', type: 'log' }},
    legend: {{ x: 0.03, y: 0.05, bgcolor: 'rgba(255,255,255,0.85)' }},
  }}, {{ responsive: true }});
}}

function renderAnatomy(nodeId) {{
  selectedNode = nodeId;
  const m = DATA.m5;
  const nx = 7;
  const dirSet = new Set(m.idx_dir);
  const neuSet = new Set(m.idx_neu);
  const keepIndex = new Map();
  m.idx_keep.forEach((orig, k) => keepIndex.set(orig, k + 1));

  // Build node coordinates
  const dirX=[], dirY=[], dirT=[], neuX=[], neuY=[], neuT=[], intX=[], intY=[], intT=[];
  let selX=0, selY=0, role='';
  for (let j = 1; j <= nx; j++) {{
    for (let i = 1; i <= nx; i++) {{
      const id = (j - 1) * nx + i;
      const x = m.xS[i - 1], y = m.xS[j - 1];
      if (id === nodeId) {{ selX = x; selY = y; }}
      if (dirSet.has(id)) {{
        dirX.push(x); dirY.push(y); dirT.push(id);
        if (id === nodeId) role = 'Outer Dirichlet (u = 0) — row & column ELIMINATED from A_FF';
      }} else if (neuSet.has(id)) {{
        neuX.push(x); neuY.push(y); neuT.push(id);
        if (id === nodeId) role = `Inner Neumann (∂ₙu = 0) — row #${{id}} overwritten by robinBC2D → row #${{keepIndex.get(id)}} in A_FF`;
      }} else {{
        intX.push(x); intY.push(y); intT.push(id);
        if (id === nodeId) role = `Free Interior (Δ²u = f) — unchanged bilaplacian row #${{id}} → row #${{keepIndex.get(id)}} in A_FF`;
      }}
    }}
  }}
  document.getElementById('nodeDetail').textContent = `Node #${{nodeId}} (${{selX.toFixed(2)}}, ${{selY.toFixed(2)}}): ${{role}}`;

  Plotly.newPlot('m5Grid', [
    {{ x: dirX, y: dirY, customdata: dirT, name: 'Dirichlet (24)', mode: 'markers', marker: {{ size: 10, color: '#E11D48' }} }},
    {{ x: neuX, y: neuY, customdata: neuT, name: 'Neumann (16)', mode: 'markers', marker: {{ size: 10, color: '#0072B2', symbol: 'square' }} }},
    {{ x: intX, y: intY, customdata: intT, name: 'Interior (9)', mode: 'markers', marker: {{ size: 10, color: '#1E293B', symbol: 'diamond' }} }},
    {{ x: [selX], y: [selY], name: 'Selected', mode: 'markers', marker: {{ size: 16, color: 'rgba(0,0,0,0)', line: {{ color: '#E69F00', width: 3 }} }} }},
  ], {{
    margin: {{ l: 38, r: 10, t: 32, b: 36 }},
    title: {{ text: 'M=5 Grid (click any node)', font: {{ size: 13 }} }},
    xaxis: {{ range: [-0.08, 1.08], scaleanchor: 'y' }},
    yaxis: {{ range: [-0.08, 1.08] }},
    showlegend: false,
  }}, {{ responsive: true }}).then(gd => {{
    gd.on('plotly_click', ev => {{
      const cd = ev.points[0].customdata;
      if (cd) renderAnatomy(cd);
    }});
  }});

  // A_mod spy with selected row highlighted
  const amodTraces = [
    {{ x: m.Amod_c, y: m.Amod_r, mode: 'markers', marker: {{ size: 4, color: '#64748b' }}, name: 'A_mod' }},
    {{
      x: m.Amod_c.filter((_, k) => m.Amod_r[k] === nodeId),
      y: m.Amod_r.filter(r => r === nodeId),
      mode: 'markers', marker: {{ size: 8, color: '#D55E00' }}, name: `Row #${{nodeId}}`,
    }},
  ];
  Plotly.newPlot('m5Amod', amodTraces, {{
    margin: {{ l: 38, r: 10, t: 32, b: 36 }},
    title: {{ text: `A_mod (49×49) — Row #${{nodeId}}`, font: {{ size: 13 }} }},
    xaxis: {{ range: [0, 50] }}, yaxis: {{ range: [50, 0] }},
    shapes: [{{ type: 'line', x0: 0, x1: 50, y0: nodeId, y1: nodeId, line: {{ color: '#E69F00', width: 2, dash: 'dot' }} }}],
    showlegend: false,
  }}, {{ responsive: true }});

  // A_FF spy with mapped row highlighted
  const mappedRow = keepIndex.get(nodeId) || null;
  const affTraces = [
    {{ x: m.AFF_c, y: m.AFF_r, mode: 'markers', marker: {{ size: 5, color: '#009E73' }}, name: 'A_FF' }},
  ];
  const affShapes = [];
  if (mappedRow) {{
    affTraces.push({{
      x: m.AFF_c.filter((_, k) => m.AFF_r[k] === mappedRow),
      y: m.AFF_r.filter(r => r === mappedRow),
      mode: 'markers', marker: {{ size: 9, color: '#D55E00' }}, name: `Row #${{mappedRow}}`,
    }});
    affShapes.push({{ type: 'line', x0: 0, x1: 26, y0: mappedRow, y1: mappedRow, line: {{ color: '#E69F00', width: 2, dash: 'dot' }} }});
  }}
  Plotly.newPlot('m5AFF', affTraces, {{
    margin: {{ l: 38, r: 10, t: 32, b: 36 }},
    title: {{ text: mappedRow ? `A_FF (25×25) — Row #${{mappedRow}}` : 'A_FF (25×25) — Eliminated!', font: {{ size: 13 }} }},
    xaxis: {{ range: [0, 26] }}, yaxis: {{ range: [26, 0] }},
    shapes: affShapes,
    showlegend: false,
  }}, {{ responsive: true }});
}}

// Initial render
renderPlate();
</script>
</body>
</html>
"""

    out = DOCS / "index.html"
    out.write_text(html, encoding="utf-8")
    print(f"Wrote interactive explorer to {out} ({out.stat().st_size / 1024:.1f} KB)")


if __name__ == "__main__":
    main()
