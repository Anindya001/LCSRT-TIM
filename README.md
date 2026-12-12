# LCSRT-TIM — R14 paper reproduction

**In Situ Thermocouple Response-Time Estimation for Reactor Monitoring: Modal Identifiability and Uncertainty**

This is the numerical companion to the IEEE TIM manuscript and supplement. It distinguishes an effective electrical decay constant, a model-dependent external response crossing, and a conditional structural bound. It is not a plant-specific qualification.

## Reproduce the paper

Python 3.12 is recommended. From the repository root:

```sh
python -m pip install -r analysis_r8/requirements-lock.txt
python paper/reproduce.py
```

The default is a complete fresh calculation from the curated observations: 151,327 samples, 201 nonempty records, 131 LCSR records and 70 plunge/reverse-plunge records. Fixed seed 2026, R8 1,000 bootstrap draws / 1,000 Monte Carlo trials / 200 inner draws, R9 200 / 200 / 200. The R9 three-mode study follows reconstruction. The runner runs both test suites, produces the manuscript-named PDF and 450 dpi PNG figures, and writes a numerical reconciliation report. A mismatch in published headline results fails the run rather than silently updating the manuscript.

For a fast redraw of the existing committed result tables, without re-estimating:

```sh
python paper/reproduce.py --plots-only
```

The two routes are explicitly distinguished in the execution report. The original R8 and R9 analyses and their committed numerical evidence are retained; the public input data are unchanged. The original private DAQ files, experimental photographs, and COMSOL project are not redistributed here.

## Repository layout

| Path | Purpose |
|---|---|
| [data/](data/) | Released compressed numerical observations, run register, source digests, published air table |
| [analysis_r8/](analysis_r8/) | Recorded crossings, one-mode fits, repeat dispersion, channel diagnostics, detection and thermal sensitivity |
| [analysis_r9/](analysis_r9/) | External reconstruction, two/three-mode diagnostics, historical FEM reconciliation, bootstrap and Monte Carlo |
| [paper/](paper/) | Single reproduction entrypoint, R14 figure mapping, full-width plots and verification |
| paper/output/ | Generated publication figures, source mapping, checksums and numerical reconciliation report (Actions artifact) |

[Figure and table crosswalk](paper/FIGURE_MAP.md) · [Uncertainty analysis](paper/UNCERTAINTY.md) · [Sodium internal-limit hypothesis](paper/SODIUM_LIMIT.md) · [R8 methods](analysis_r8/README.md) · [R9 methods](analysis_r9/README.md) · [R9 results](analysis_r9/RESULTS.md)

The obsolete root R7 runner, duplicate tests and three redundant result tables have been removed from this branch; they remain in the historical commits. The tested core functions remain in analysis_r8/legacy.py. The original source release is commit 8c81fc4 (R8) and 91e6dd6 (R9). The data SHA-256 is de2faf0ef9511542b23cd5d3891c4ddcb4cb9d6925762842c8d63f8e2eac4b9e (decompressed).

## Interpretation

- Air comparison is between unpaired group medians, not a traceable calibration.
- Water impeller speed is not a calibrated local film coefficient.
- Sodium has no independent repeat at a specified condition; the 7 m/s records are retained and marked exploratory.
- The historical FEM points are raster digitisation, not COMSOL solver arrays. A fitted ROM is not a new FEM simulation.
- Conditional bootstrap precision, alternative model sensitivity and unresolved dynamics are reported separately. Numerical screens do not prove the physical topology.
- Figure 8(b) uses a fixed-candidate-ratio local approximation; the separate 53-ratio search has a different multiplicity correction.

Only the numerical figures are reproducible from this public repository. Figure 1, Figure 2 and Supplement Figures S1–S4 and S6 use documentary or schematic assets in the separate R14 LaTeX package; they are not fabricated or published here.
