# R9: external response-time reconstruction and historical reconciliation

This extension uses the immutable R8 curated dataset (151327 observations, 201 nonempty records) and preserves R8. Run from the repository root:

```bash
python -m pip install -r requirements.txt
cd analysis_r9
python -m unittest -v test_r9.py
python run_all.py --seed 2026 --bootstrap 200 --mc 200 --mc-boot 200
python model_order.py
python publication_figures.py
```

All time constants and crossings in the CSV tables are in seconds unless explicitly suffixed `_ms`. The primary two-mode fit uses the full available air record and the water/sodium windows of 4/3.5 s relative to the first retained sample. This convention includes one extra sample in some records compared with the R8 absolute-time mask. Air plunge and reverse-plunge crossings are evaluated with full and 240 s windows using the R8 endpoint-quality rule. No individual LCSR/plunge pairing is asserted. Group medians are not calibration errors.

`estimator.py`: bounded variable projection; positive residues in primary fits, with a signed-fast-residue sensitivity model constrained to nonnegative monotone cooling. The search domain is [minimum sample interval/4, 10 recorded durations], with a 100-duration sensitivity. It is a numerical domain, not a physically justified hidden-pole bound. Candidate poles undergo grid search and constrained local refinement. Joint LR support (nominal chi-square threshold, coarse global grid, local covariance-directed rays and reoptimised edge probes) is diagnostic, not a calibrated confidence region or exhaustive continuous contour. The `identified` flag is an operational screen against boundary, one-mode null, degenerate amplitude and coincident-pole support, not proof of physical identifiability. Local covariance assumes a regular interior model and specified noise model. Residual bootstrap includes fresh full-grid and local coordinate refits; bootstrap edge frequency is a diagnostic, not a probability of identification. `reportable` is shorthand for passing the primary and bootstrap screens; the conditional intervals still require scrutiny of all scenario sensitivity, topology and independent measurement evidence. Model ranges include unqualified candidates and are not intervals or safety bounds. The bootstrap and continuous point refinements are different numerical algorithms; the synthetic coverage study assesses the bootstrap algorithm itself. 200 outer replications permit a preliminary coverage assessment only.

`historical.py`: original thesis Table 2 / INDICON Table II (45 feasibility values, temperature rise relative to 25 C), thesis Table 7 sodium values, both archived sodium workbook Summary sheets, thesis Table 9 / INDICON Table IV FEM comparisons, and marker centres digitised from thesis Figs 51 and 53. Original numerical solver arrays and model file are unavailable. The overlapping 10000 W/m2K point is retained in the source transcription and averaged for fit. The 2-pixel digitisation sensitivity is a reading tolerance, not experimental uncertainty. `data/published_air.csv` is the existing archived pole table; only the 150 C pole pair is explicitly printed in the original prose. The other pole pairs are retained as archived values, not claimed to be individually printed in the conference paper.

`model_order.py`: exploratory positive three-mode fits on the same primary windows, multiple coarse-grid starts and constrained refinement. AICc is a diagnostic, particularly near zero amplitudes or coincident poles. No three-mode estimate is qualified as an external response measurement. `publication_figures.py` creates vector PDFs and 450-dpi PNGs. Original photographs and private source archive are not distributed. All calculations concern sensor dynamic measurement, not qualification of a reactor protection system.
