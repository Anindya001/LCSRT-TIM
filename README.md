# In Situ Response-Time Estimation of Thermocouples

Numerical companion to the standalone eight-page IEEE Transactions on Instrumentation and Measurement manuscript, **In Situ Response-Time Estimation of Thermocouples: Thermal Dynamics, Modal Identifiability, and Measurement Uncertainty**.

The default branch contains the submission-facing numerical workflow. The archived observations and previously reported experimental fits are unchanged. The authors' corrected specimen identification is 2 mm outer diameter in air and water and 1.5 mm in sodium; the campaigns do not constitute a controlled comparison of fluid alone. The 2-mm FEM model is a reference, not a calibrated model of the sodium specimen. The acquisition analysis uses measured relay contact settling of **5 ms nominal and 10 ms worst case**, separately from the recorded sampling intervals. A zero-delay case is an ideal reference. Additional ADC or software latency has not been independently characterised.

## Reproduction

Python 3.12 is recommended. From a clean checkout:

```sh
python -m pip install -r requirements.txt
python reproduce.py
```

The workflow checks the archived sample digest, repeats the primary experimental fits, recalculates the Section IV local thresholds on all 12 sodium records (1336 timestamps), repeats the supporting conditionally calibrated detection simulations and checks the reported numerical values. The complete workflow is run by GitHub Actions on push; see the Actions tab for its actual execution status. Numerical figure panels are saved under `figures/`; new Section IV intermediate results are under `generated/acquisition/`. For a shorter deterministic check, run `python reproduce.py --thresholds-only`.

The released bootstrap, model-sensitivity and historical Monte Carlo tables remain archived inputs; the default workflow verifies their reported summaries, but does not claim to rerun all original ensembles. The original estimator and full earlier workflow are retained in [the immutable source snapshot](https://github.com/Anindya001/LCSRT-TIM/tree/ae384dd0ff268b081aa636e5c7a91e22e79966de). The previous numerical release and one-sample-delay analysis remain on `submission-r26` and `modal-resolution-validation` respectively. They do not define the present acquisition assumptions.

## Manuscript alignment

| Manuscript | Numerical source |
|---|---|
| Fig. 1(e), timing | `validation/acquisition.py`, measured settling cases; schematic in `plots.py` |
| Fig. 2(c), model | `data/rom.csv` |
| Fig. 3(a), record-based thresholds | `data/submission/record_threshold_summary.csv`, record-level `record_thresholds.csv` |
| Fig. 3(b), experimental water profiles | `data/water_profiles.csv.xz`, `data/water_models.csv` |
| Fig. 4, air | `refit.py`, `data/air_recalculated.csv`, `data/air_crossings.csv` |
| Fig. 5, water and FEM | `data/fem_model_comparison.csv`, `data/model_summary.json`, `data/water_summary.csv`, `data/rom.csv` |
| Fig. 6, sodium | `data/fits.csv`, `data/flow_tests.csv`, `data/effective_decay_uncertainty.csv` |
| Fig. 7, uncertainty | `data/effective_decay_uncertainty.csv`, `data/external_candidate_uncertainty.csv`, `data/scenarios.csv` |
| Table I, modal resolution | `data/reconstruction.csv` |
| Section IV-B, conditional null calibration | `validation/acquisition.py`, `generated/acquisition/conditional_null_validation.csv` (generated) |
| Section VI-A, archived simulations | `data/mc_coverage.csv`, `data/mc_external.csv` |

Plots reproduce the numerical content, not the exact Overleaf typography or photographic panels. The manuscript source, original laboratory photographs, original acquisition workbooks and COMSOL files are not included.

## Interpretation and scope

The Section IV thresholds are local, conditional calculations using measured sampling grids, fitted one-mode reference time scales and plug-in IID residual SD. Large thresholds indicate weak local information, not validated finite-amplitude power. The 2 K injected-mode and generic sampling-rate analyses are retained in the repository as supporting calculations rather than main-paper results; neither the amplitude nor the fast pole is a measured physical property. The dotted maximum pole ratio (0.219) in Fig. 3(a) applies only to the FEM-fitted two-node reference model, not to the actual sodium probe. Figure 3(b) uses archived water-record one-dimensional slow-pole profiles; the 3.84 line is a diagnostic threshold, not a regular confidence limit. The response increment and shaded 5% bound assume a serial two-pole network and an independently justified physical slow pole. Block-score calibration is conditional on fitted null means, not uniform over the composite null. A constant delay changes freely fitted amplitudes, not the ideal time constants. No sodium record resolved two modes; air comparisons are unpaired and sodium has no independent replicates at fixed conditions. Statistical intervals, alternative-fit ranges and structural bounds are distinct.

See [data dictionary and provenance](DATA.md) and [submission checks](verify_submission.py). This numerical release is not an independent calibration or safety qualification.

The current Fig. 5(c) compares the 2-mm reference ROM with its conditional 1.5-mm similarity transformation. The sodium probe diameter is application-representative; the two campaigns do not isolate fluid effects independently of geometry. The new script `validation/diameter_rom.py` reproduces the figure data and checks the similarity identity, the internal-limit criterion, and a conditional slow-time-constant example. Numerical plots are generated externally as vector PDF figures; TikZ is reserved for schematics in the manuscript.
