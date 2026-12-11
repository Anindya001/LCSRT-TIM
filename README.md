# LCSRT-TIM | R7 reproducibility package

This package reconstructs the numerical data underlying the thermocouple LCSR study and distinguishes conditional estimation uncertainty, between-run variation, fit-model sensitivity and structural non-identifiability. It does not establish an installed sensor's response-time compliance.

## Reproduce

Python 3.10+; install `requirements.txt` in a virtual environment. The curated data are supplied as ordinary CSVs in the review package and as XZ-compressed samples (`data/samples.csv.xz`) in the public repository. The runner accepts either representation without manual decompression. Run:

```sh
python -m pip install -r requirements.txt
python -m unittest -v test_analysis.py
python analyse.py --bootstrap 1000
```

To reconstruct the CSVs directly from the original private Drive archive and R6 master register:

```sh
python prepare_data.py All_Insitu_data.zip TIM_LCSR_Master_R6.xlsx --out data
```

The extractor checks the original archive MD5, individual XLSX SHA-256 values, row counts, monotonic relative time grids and every master sample. It retains full numerical traces within the archived register's source row bounds, not every pre-cut-off DAQ sample. One empty air repeat is retained in `runs.csv`. `samples.csv` contains 151327 records and 201 nonempty runs; no DAQ timestamps or source filenames are included. `provenance.csv` is a workbook digest per run. `published_air.csv` records historical reference values, not reconstructed measurements.

`results/` includes per-run fits, conditional interval sensitivity to block length, eight fit scenarios, air crossing sensitivity, residuals, detection thresholds, and summaries. `figures/` contains vector PDF and 450 dpi PNG versions. `manuscript/` contains IEEEtran source. The setup figure uses the original laboratory photograph from the M.Tech review (slide 9) and a labelled schematic of the water apparatus, not a purported photograph. The public repository contains the curated numerical traces and results, not the original acquisition archive, photographs or manuscript. The original archive and photographs remain subject to institutional release approval. Do not treat sensitivity scenarios as calibrated probabilities or safety qualification. No independent sodium repeatability estimate is available.

## Numerical conventions

Time is the archived workbook grid. The fit is a positive-amplitude exponential with free baseline, estimated via variable projection in log time constant; time origin is shifted for numerical conditioning, not to infer switch timing. Residual bootstrap uses circular blocks of lengths 1, 5 and 10, fixed seed 20261211, 1000 draws each. The 1024-point log-grid projection is refined by a local quadratic; unit test compares it against continuous optimisation. The model-scenario range is an envelope of fitted values, not a confidence interval. Detection uses a local projected sensitivity approximation (IID and stationary AR(1)), not a physical proof of detectability. One-hidden-mode bounds are conditional on the serial all-pole model and stipulated pole ratio.

Curated sample CSV SHA-256: `de2faf0ef9511542b23cd5d3891c4ddcb4cb9d6925762842c8d63f8e2eac4b9e`.
Compressed sample XZ SHA-256: `8bf7367604713675d9cf697af5ea9dbe0ab7f613c53b131ce80cee19626eea17`.
