# Growth on a Finite Surface - Reproducibility Repository

**Companion code for:** *Growth on a Finite Surface: Land Competition, Subsistence Requirements, and Regenerative Natural Capital*.

This repository documents the deterministic numerical illustrations, computational diagnostics, and parameter sensitivity exercises supporting the theoretical manuscript and its Online Appendix. The research develops a model where a fixed land endowment is allocated to food production, housing, market production, and conservation, and where regenerative natural capital affects agricultural land requirements and market output.

**Research scope:** This is a theoretical study with **normalized illustrative parameters**, not an empirical analysis, estimate of a country-specific ecological threshold, computation of the maximal viability kernel, or solution to a full social-planner optimum. The reduced transitions use an exogenous constant saving rate. Results refer to the stated marketed-output sector, not an unconditional ceiling on aggregate GDP or perpetual growth.

## Repository organization

```text
growth-finite-surface-reproducibility/
├── code/
│   ├── Reproducible_model_code.R       # CURRENT, complete final-analysis script
│   └── ...                             # Earlier files, if retained, are historical
├── documentation/                     # Earlier documentation: verify before relying on it
├── figures/                           # Earlier figure exports: verify version before reusing
├── LICENSE
├── README.md                           # This file
└── finite_surface_outputs/            # Created locally by the script; do NOT commit
```

**Source of truth:** `code/Reproducible_model_code.R` is the updated program corresponding to the final-analysis model. Previously uploaded scripts or figures should not be treated as synchronized with this version unless their numerical outputs are checked against a fresh run. The existing `documentation/` and `figures/` directories are retained for historical context; they are **not required to execute** the final code.

## Requirements

- R with standard **Base R** functions; no packages need to be installed.
- A local copy of this repository (download the ZIP from GitHub or clone it).
- Permission to write a generated-output folder inside the repository.

The script uses deterministic computations and `set.seed(20260928)` as a reproducibility safeguard. No external CSV datasets or private filesystem locations are required.

## Run the full analysis

Open RStudio and set your working directory to the **repository's top-level folder**. Then run:

```r
source("code/Reproducible_model_code.R")
```

Alternatively, from a terminal opened in that folder:

```bash
Rscript code/Reproducible_model_code.R
```

The code locates the repository from the script path and writes generated files to:

```text
finite_surface_outputs/
```

The script does **not** call `setwd()` or use a machine-specific directory. Run the script **from the top**, rather than executing individual later phases in isolation, because they use variables and functions defined earlier. Calculations and plot exports may require some processing time depending on the computer.

## What is reproduced

| Component | Content | Main output(s) |
|---|---|---|
| Core model | Land accounting, analytical derivatives, admissible steady states and local stability | `derivative_checks.csv`, `review_equilibrium_audit.csv`, `review_jacobian_fd.csv` |
| Figure 1 | Capital–natural-capital phase diagram | `Figure_1_phase_diagram.png` and `.pdf` |
| Figure 2 | Joint transitions for output, ecology, and productive land | `Figure_2_joint_transitions.png` and `.pdf` |
| Theorem 1 / Figure 3 | Instantaneous joint nondepletion, compatible conservation interval, capital-maintenance ceiling | `phase2_anchor_compatibility.csv`, `phase2_selected_capital_limits.csv`, `Figure_3_joint_nondepletion.png` |
| Theorem 2 / Figure 4 | Sufficient infinite-horizon controlled-invariance certificate and numerical path checks | `phase3_boundary_certificate.csv`, `phase3_boundary_grid.csv`, `Figure_4_controlled_invariance.png` |
| Stationary regimes / Figure 5 | Stationary output maximum and distinct ecological conservation cutoff | `phase4_landmarks.csv`, `phase4_implicit_derivative_checks.csv`, `Figure_5_stationary_land_regimes.png` |
| Irreversible housing | Three-state sufficient viability checks and trajectories | `phase5_housing_invariance_certificate.csv`, `phase5_housing_path_summary.csv` |
| Cross-calibration robustness | 20 one-at-a-time variations, 243 factorial cases, plus benchmark (264 cases total) | `robustness_full_264_scenarios.csv`, `robustness_summary.csv` |
| Proposition 5 | Sufficient single-peak condition and diagnostic checks across 264 parameter configurations | `Proposition5_full_reference_branch.csv`, `Proposition5_uniqueness_audit_264.csv` |
| Bounded-rate conservation | Finite-horizon comparison of instantaneous and speed-limited conservation adjustment | `institutional_adjustment_rate_summary.csv`, `institutional_adjustment_rate_paths.csv` |
| Online Appendix figures | Additional land, demographic, housing and sensitivity illustrations | `Supplementary_Figure_S1_*.png` through `Supplementary_Figure_S5_*.png` |

All exported figures are generated as **600-dpi PNG** and **vector PDF** by the same plotting functions. Numerical audit files are exported as CSV.

## Baseline normalized parameters

The benchmark uses `Tbar = 1`, `P = 0.75`, food requirement `fbar = 0.18`, food productivity `AF = 0.65`, housing requirement `hbar = 0.12`, housing productivity `AH = 0.80`, ecological food elasticity `xi = 0.50`, production parameters `A = 0.90`, `alpha = 0.35`, `beta = 0.25`, `gamma = 0.20`, saving rate `s = 0.22`, depreciation `delta = 0.05`, regeneration `rhoN = 0.08`, output-related ecological damage `chi = 0.015`, food-related ecological damage `zeta = 0.005`, carrying capacity `Nbar = 1`, ecological stock floor `Ncrit = 0.20`, and institutional conserved-land floor `LN_min = 0.12`.

Selected reference computations (rounded):

- Ecological conservation cutoff for stationary admissibility: **0.169639**.
- Conservation allocation maximizing stationary **marketed output**, not welfare: **0.347559**.
- Peak stationary marketed output: **0.887155**.
- Certified capital–nature box in the feedback example: `K in [1, 4]`, `N in [0.20, 1]` with a `0.01` market-land buffer.

These are model-calibration outputs, **not** measured environmental limits or policy prescriptions.

## Mathematical and numerical qualifications

1. **Instantaneous joint nondepletion is not infinite-horizon viability.** Theorem 1 tests the existence of a conservation control with nonnegative instantaneous capital and ecological drifts at a specified state.
2. **Controlled invariance is a sufficient inner certificate.** Theorem 2 protects a specified rectangle under a constructed state-dependent feedback; it neither identifies the maximal viability kernel nor proves welfare optimality.
3. **Stationary comparisons are not transition paths.** Figure 5 contrasts distinct fixed-conservation stationary economies and separates the ecological cutoff from the stationary-output peak. The ecological-inadmissible branch is an algebraic extrapolation.
4. **Stationary peak uniqueness is conditional.** Proposition 5 proves a sufficient single-peak result on a connected differentiable branch when `gamma/beta <= 1 + xi` and the requisite slope-sign change holds. The computational scans verify its hypotheses for the specified cases, not for arbitrary technologies.
5. **Simulated paths do not prove theorems.** Numerical boundary tests, RK4 paths, and finite-difference checks corroborate implementation; the mathematical claims rely on separately stated analytical assumptions and proofs.
6. **Speed-limited controls are only checked over a finite horizon.** They do not establish an infinite-horizon controlled-invariance certificate with adjustment delays.
7. **No empirical dataset is used.** The CSV outputs are generated model results; no original observational data are required.

## Reproducibility and version control

The final model code includes eight sequential analysis phases and explicitly checks stationary-root residuals, derivative identities, state constraints, the invariance conditions, parameter perturbations, and the stationary single-peak criterion using `stopifnot()` assertions. If an assertion fails, **do not use the later outputs** without investigating that discrepancy.

The code is provided for reproducibility; its presence is not an independent mathematical verification. A fresh end-to-end execution should be checked before attaching a permanent release or linking it in a journal submission. The `finite_surface_outputs/` directory is intentionally omitted from version control because it is regenerated locally.

For a citable archived version, create a tagged GitHub release after confirming successful execution. An optional Zenodo DOI can then be linked to that release. Until that step, the public repository URL is:

https://github.com/luisguaman87/growth-finite-surface-reproducibility

## License and attribution

The repository includes an MIT `LICENSE` for source code. Previously supplied manuscript figure files may have distinct reuse conditions; do not assume code licensing automatically licenses the figures. See any applicable licensing notices in `figures/`.
