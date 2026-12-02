# Numerical Solution of the Biharmonic Equation using Mimetic Differences

[![tests](https://github.com/v1nayh3g/Numerical-Solution-of-the-Biharmonic-Equation-using-Mimetic-Differences/actions/workflows/tests.yml/badge.svg)](https://github.com/v1nayh3g/Numerical-Solution-of-the-Biharmonic-Equation-using-Mimetic-Differences/actions/workflows/tests.yml)
![MATLAB](https://img.shields.io/badge/MATLAB-R2024a%2B-orange)
![Octave](https://img.shields.io/badge/GNU%20Octave-supported-blue)
![License: GPL v3](https://img.shields.io/badge/License-GPLv3-green)

Open-source code, experiments, and interactive visuals for CSRC report **CSRCR2026-13**, *Numerical Solution of the Biharmonic Equation using Mimetic Differences*, by **Vinayaka Hegde** and **Miguel A. Dumett** (Computational Science Research Center, San Diego State University, 2026).

📄 [Read the report](paper/Hegde_Dumett_2026_Biharmonic_Mimetic_CSRCR2026-13.pdf) · 🎞️ [Slides](paper/slides.pdf) · 🧭 [Interactive Plate Explorer](https://v1nayh3g.github.io/Numerical-Solution-of-the-Biharmonic-Equation-using-Mimetic-Differences/)

---

Push down on a thin metal plate bolted tightly around its edges — its steady-state deflection obeys the fourth-order **biharmonic equation** $\Delta^2 u = f$. Instead of hand-crafting messy fourth-order boundary stencils, this repository builds the discrete bilaplacian in one line from second-order **mimetic operators** in [MOLE](https://github.com/csrc-sdsu/mole) ($A = L_{2D} L_{2D}$), enforces clamped boundaries cleanly, and achieves exact **$O(h^2)$** convergence on grids up to $400 \times 400$ in ~1.5 seconds.

<p align="center">
  <img src="figures/plate_hero.gif" alt="Clamped plate deflection and O(h^2) signed error decay from M = 10 to M = 100" width="96%">
</p>

## The Problem

$$
\Delta^2 u(x,y) = f(x,y), \qquad (x,y) \in \Omega = (0,L_x)\times(0,L_y)
$$

with **clamped-plate** boundary conditions on $\partial\Omega$:

| Condition | Equation | Physical meaning |
|---|---|---|
| Dirichlet | $u = 0$ | the plate edge is bolted down and cannot move |
| Neumann | $\partial_n u = 0$ | the plate leaves the clamp completely flat (zero slope) |

The report verifies the method against the manufactured solution $u_{\text{exact}}(x,y) = x^4 (x-1)^2\, y^4 (y-1)^2$, whose peak sits asymmetrically at $(2/3, 2/3)$:

<p align="center">
  <img src="figures/solution_and_error.png" alt="Sculpted clamped plate deflection and signed pointwise error at M = 100" width="98%">
</p>

## How the Method Works (in 4 Steps)

1. **Square the mimetic Laplacian.** Build MOLE's 2D staggered-grid Laplacian $L_{2D}$ (`lap2D`) and form $A = L_{2D}\,L_{2D} \approx \Delta^2$. $A$ stays sparse and inherits MOLE's mimetic conservation structure.
2. **Overwrite the inner ring with Neumann rows.** Every scalar node one layer inside the boundary has its row of $A$ replaced by the mimetic Neumann row of its adjacent boundary node from `robinBC2D(..., 0, 1)`, with RHS set to $0$.
3. **Eliminate the outer Dirichlet ring.** Since $u = 0$ on the outer boundary, remove those rows and columns outright (algebraic substructuring) to form the reduced system $A_{FF}\,u_F = f_F$.
4. **Direct sparse solve.** Solve $u_F = A_{FF} \backslash f_F$, then pad zeros back onto the eliminated boundary nodes.

Here is the exact node-to-matrix surgery on a $5 \times 5$ grid ($49 \to 25$ unknowns):

<p align="center">
  <img src="figures/method_anatomy.png" alt="3-ring staggered grid node classification and matrix evolution for M = 5" width="100%">
</p>

## Verification, Conditioning & Scaling

Every number below is generated directly by [`experiments/exp1_paper_mms.m`](experiments/exp1_paper_mms.m) and archived in [`results/exp1_convergence.csv`](results/exp1_convergence.csv).

| $M$ | $h$ | $\|e\|_\infty$ | $\|e\|_2$ | rate $L_\infty$ | rate $L_2$ | Rel. residual | Solve (s) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 10 | 0.1000 | 2.983e-05 | 1.369e-05 | — | — | 6.25e-15 | 0.005 |
| 20 | 0.0500 | 6.672e-06 | 2.700e-06 | 2.16 | 2.34 | 5.85e-14 | 0.009 |
| 30 | 0.0333 | 2.798e-06 | 1.116e-06 | 2.14 | 2.18 | 3.16e-13 | 0.006 |
| 40 | 0.0250 | 1.532e-06 | 6.107e-07 | 2.09 | 2.10 | 1.10e-12 | 0.013 |
| 50 | 0.0200 | 9.617e-07 | 3.861e-07 | 2.09 | 2.05 | 2.55e-12 | 0.020 |
| 100 | 0.0100 | 2.316e-07 | 9.538e-08 | 2.05 | 2.02 | 3.71e-11 | 0.067 |
| 200 | 0.0050 | 5.674e-08 | 2.388e-08 | 2.03 | 2.00 | 5.91e-10 | 0.340 |
| 300 | 0.0033 | 2.505e-08 | 1.063e-08 | 2.02 | 2.00 | 3.04e-09 | 0.648 |
| 400 | 0.0025 | 1.404e-08 | 5.985e-09 | 2.01 | 2.00 | 9.36e-09 | 1.483 |

- **Asymptotic convergence ($M \ge 50$):** fitted slopes $p_\infty = 2.03$, $p_2 = 2.00$; ASME V&V 20 Grid Convergence Index on total displaced plate volume at $M=400$ is **0.0027%** (asymptotic ratio `1.000`).
- **Conditioning insight:** $\kappa_1(A_{FF})$ scales as **$O(h^{-5})$** rather than the bare bilaplacian's $O(h^{-4})$ because the overwritten Neumann rows scale as $O(h^{-1})$ next to $O(h^{-4})$ interior rows — important to know if replacing the sparse direct solve with an iterative Krylov solver (row equilibration recovers $O(h^{-4})$).

<p align="center">
  <img src="figures/convergence_and_scaling.png" alt="Second-order convergence, conditioning scaling, and solve cost" width="98%">
</p>

At $M = 400$, $A_{FF}$ is $160{,}000 \times 160{,}000$ with $2{,}060{,}852$ nonzeros (**12.88 per row**, 0.008% dense):

<p align="center">
  <img src="figures/sparsity_zoom.png" alt="Global banded sparsity and magnified 45x45 micro-block of A_FF at M = 400" width="92%">
</p>

## Beyond One Formula: Physical Plates & Honest Stress Tests

Because `solve_biharmonic` accepts any forcing function `f(X, Y)` and rectangular dimensions `(Lx, Ly)`, the experiment suite goes beyond the paper's polynomial:

- **Timoshenko Uniformly Loaded Plate (`f = 1`, [`exp2_physics_plates.m`](experiments/exp2_physics_plates.m)):** Matches Timoshenko & Woinowsky-Krieger's (1959) classical exact center deflection ($u_{\max} = 0.001265319$) to **0.26%** at $M=40$ and **0.015%** at $M=160$.
- **Transcendental MMS ($u = \sin^2(\pi x)\sin^2(\pi y)$):** Clean `2.00` / `2.00` convergence in $L_\infty$ and $L_2$.
- **Rectangular $[0,2]\times[0,1]$ plate ($m \neq n$, [`exp3_stress_tests.m`](experiments/exp3_stress_tests.m)):** Clean `2.00` / `2.00` convergence once scalar nodes follow MOLE's `ndgrid` $(m+2)\times(n+2)$ indexing.
- **Inner-corner symmetry:** Both the paper's `'x_first'` corner precedence and the symmetrized `'average'` option preserve $x \leftrightarrow y$ symmetry to $\sim 10^{-14}$.
- **Open frontier — what happens at $k = 4$?** Plugging MOLE's 4th-order operator (`k = 4`) into this single-ring boundary strategy drops accuracy to **$O(h^1)$** (rate `0.96` at $M=80$) because the wider 4th-order stencil of $L_{2D}^2$ reaches deeper than one inner ring. Designing a clean multi-ring mimetic boundary closure for $k \ge 4$ is a great follow-up problem!

<p align="center">
  <img src="figures/physics_gallery.png" alt="3D plate deflections and bending moment contours across three load regimes" width="98%">
</p>

## Quick Start

**Requirements:** MATLAB or GNU Octave, plus [MOLE](https://github.com/csrc-sdsu/mole) (included as a git submodule). Python (`numpy`, `scipy`, `matplotlib`, `pillow`) is only needed if you want to regenerate the publication figures or interactive explorer.

```bash
git clone --recursive https://github.com/v1nayh3g/Numerical-Solution-of-the-Biharmonic-Equation-using-Mimetic-Differences.git
cd Numerical-Solution-of-the-Biharmonic-Equation-using-Mimetic-Differences
```

If you cloned without `--recursive`, run `git submodule update --init` (or set `MOLE_PATH` to an existing MOLE checkout).

### Run in MATLAB or GNU Octave

```matlab
>> biharmonic                         % paper Tables 1-2, residuals, timing
>> run('tests/test_biharmonic.m')     % regression + Timoshenko + rectangular checks
>> run('experiments/run_all.m')       % full 3-experiment suite -> results/
```

### Solve your own clamped plate in 3 lines

```matlab
setup_mole();
f = @(x, y) ones(size(x));            % uniform pressure load (Timoshenko plate)
[U, ~, ~, ~, ~, ~, ~, XS, YS] = solve_biharmonic(2, 80, 80, f);
surf(XS, YS, reshape(U, size(XS)), 'EdgeColor', 'none');
```

### Regenerate publication figures & interactive explorer

```bash
python viz/make_figures.py            # 300-DPI PNG + vector SVG + hero GIF -> figures/
python viz/build_explorer.py          # standalone zero-server explorer -> docs/index.html
```

Open [`docs/index.html`](docs/index.html) in any browser (or enable **GitHub Pages → Deploy from `/docs`**) to orbit the 3D plates, scrub $M = 10 \to 100$ error decay, and click nodes on the $M=5$ grid to watch rows move through $A \to A_{\text{mod}} \to A_{FF}$.

## Repository Layout

```text
├── solve_biharmonic.m            # core solver: bilaplacian + clamped BCs + sparse solve
├── biharmonic.m                  # one-command paper reproduction (Tables 1–2)
├── setup_mole.m                  # finds MOLE and adds it to the path
├── experiments/
│   ├── run_all.m                 # runs all 3 experiments and writes ./results/
│   ├── exp1_paper_mms.m          # exact CSRCR2026-13 table + GCI + conditioning
│   ├── exp2_physics_plates.m     # Timoshenko benchmark, sin²πx·sin²πy, thumb-press load
│   └── exp3_stress_tests.m       # 2:1 rectangular plate, corner symmetry, k=4 exploration
├── viz/
│   ├── make_figures.py           # publication-grade figures (PNG + SVG) & hero GIF
│   └── build_explorer.py         # builds standalone interactive docs/index.html
├── docs/index.html               # zero-server interactive plate & matrix explorer
├── tests/test_biharmonic.m       # Octave CI regression, physics, and symmetry checks
├── tools/make_figures.m          # pure MATLAB/Octave fallback figure script
├── results/                      # exported CSV, JSON, and MAT verification artifacts
├── figures/                      # generated PNG, SVG, and hero GIF visuals
├── paper/                        # CSRC report (CSRCR2026-13) and slides
├── AGENTS.md                     # concise rules for contributors & AI coding agents
└── external/mole/                # MOLE library (git submodule)
```

## Citation

If you use this code, please cite the report (GitHub's "Cite this repository" button reads [`CITATION.cff`](CITATION.cff)):

```bibtex
@techreport{hegde2026biharmonic,
  author      = {Hegde, Vinayaka and Dumett, Miguel A.},
  title       = {Numerical Solution of the Biharmonic Equation using Mimetic Differences},
  institution = {Computational Science Research Center, San Diego State University},
  number      = {CSRCR2026-13},
  year        = {2026}
}
```

## Acknowledgements & License

This work began as the final project for COMP 670 (*Seminar: Problems in Computational Science*) at San Diego State University. Thanks to Prof. Miguel A. Dumett, editor Jose E. Castillo, and the MOLE team at CSRC.

Released under the [GNU GPL v3](LICENSE), matching the MOLE library. Questions? Reach Vinayaka Hegde at `vhegde7143@sdsu.edu`.
