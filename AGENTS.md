# AGENTS.md — Contributor & AI Agent Guide

This repository accompanies CSRC Report **CSRCR2026-13** (*Numerical Solution of the Biharmonic Equation using Mimetic Differences*, Hegde & Dumett, 2026). Keep it **minimal, mathematically verifiable, and easy for humans to read**.

## Non-Negotiable Rules

1. **MATLAB + GNU Octave portability:**
   `solve_biharmonic.m`, `biharmonic.m`, `setup_mole.m`, `tests/`, and `experiments/` must run cleanly on both MATLAB and GNU Octave (verified in `.github/workflows/tests.yml`). Avoid MATLAB-only syntax (`arguments` blocks, toolboxes).
2. **Respect MOLE's indexing:**
   MOLE's `lap2D(k, m, dx, n, dy)` and `robinBC2D(...)` order scalar nodes as `(m+2) × (n+2)` with `x` varying fastest (`ndgrid(xS, yS)`, not `meshgrid`). Keep this invariant so rectangular (`m ~= n`) and asymmetric loads remain exact.
3. **Traceable claim-to-evidence chain:**
   Never hardcode unverified error tables, rates, or benchmarks into `README.md` or `docs/index.html`. Every published number must come from `experiments/` → `results/`, and `tests/test_biharmonic.m` must pass (preserving CSRCR2026-13 Table 1 within `5e-4` relative tolerance).
4. **Scientific visualization standards (`viz/make_figures.py`):**
   - Preserve raw numerical data verbatim; never distort scales or hide signs.
   - Use perceptually uniform colormaps (`viridis`, centered diverging `RdBu_r` for signed fields) and colorblind-safe Okabe-Ito accents. Never use `jet` or `rainbow`.
   - Despine 2D axes, label curves directly where possible, export 300 DPI PNG + vector SVG, and visually inspect outputs for overlaps.
5. **Anti-bloat:**
   The elegance of this method is that the core solver fits in ~130 lines. Do not introduce heavy workflow frameworks, Docker stacks, or unnecessary dependencies.
