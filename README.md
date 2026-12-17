# In Situ Response-Time Estimation of Thermocouples

Numerical companion to the manuscript "In Situ Response-Time Estimation of Thermocouples: Thermal Dynamics, Modal Identifiability, and Measurement Uncertainty". The current analysis uses an analytical serial thermal model and the archived experimental observations in air, water and liquid sodium. No finite-element calibration or diameter-transferred numerical parameters are used.

## Reproduction

Python 3.12 is recommended.

```sh
python -m pip install -r requirements.txt
python reproduce.py
```

The workflow verifies the compressed sample archive's uncompressed SHA-256 digest, reruns primary experimental fits, recomputes acquisition thresholds and conditional detection simulations, recalculates the water-model consistency and distributed-heating feasibility analysis, runs the known-network numerical verification, checks the propositions and corollaries numerically, estimates the repeatability and detectable change of repeated tests, evaluates the uncertainty budget, checks manuscript values and regenerates numerical vector plots. The default workflow also checks summaries of the archived bootstrap, model-sensitivity and Monte Carlo tables; it does not regenerate every historical ensemble. `python reproduce.py --thresholds-only` skips the detection Monte Carlo but runs the other steps. See the Actions tab for actual run status.

## Numerical sources

| Manuscript | Inputs and calculations |
|---|---|
| Fig. 1(e) | `plots.py`, timing schematic; 5- and 10-ms scenarios |
| Fig. 2(c) | `data/rom.csv`, dimensionless analytical model |
| Fig. 3 | `validation/acquisition.py`, `data/submission/record_threshold_summary.csv`, water profile tables, `validation/structural_bounds.py` (conditional design curves) |
| Fig. 4 | `refit.py`, `data/air_recalculated.csv`, `data/air_crossings.csv` |
| Fig. 5 | `validation/water_rom.py`, `data/water_summary.csv`, `data/reconstruction.csv` |
| Fig. 6 | `data/fits.csv`, `data/flow_tests.csv`, `data/effective_decay_uncertainty.csv` |
| Fig. 7 | `data/effective_decay_uncertainty.csv`, `data/external_candidate_uncertainty.csv`, `data/scenarios.csv` |
| Modal checks | `data/reconstruction.csv`, `verify_submission.py` |
| Table I | `uncertainty_budget.py`, `data/reconstruction.csv`, `data/scenarios.csv`, `data/effective_decay_uncertainty.csv` |
| Record counts passing the checks | `data/reconstruction.csv`, `data/scenarios.csv`, `verify_submission.py` |

`plots.py` draws the manuscript figures. The unpublished manuscript, original laboratory photographs and acquisition workbooks are not included. The archive contains legacy calculations; these do not define the current results. The previous default branch is retained in Git history.

## Interpretation

The same 2-mm reference specimen was used for air and water; a similar 1.5-mm probe was used in sodium. Neither probe is independently calibrated through the fitted ROM. Air comparisons use unpaired temperature-wise medians. The water trend is descriptive; the four resolved pole pairs approximately satisfy the two-node invariant but their nominal fitted poles and amplitudes are incompatible with a common internal time scale for any non-negative heating distribution in the two-node model. This is a nominal necessary-condition test, not a statistical rejection. Sodium measurements yield effective cooling constants, not independently validated external response times. Conditional statistical intervals, model-sensitivity ranges and structural bounds answer different questions. Acquisition thresholds are local and conditional; the 5% bound presumes a known physical slow pole and a serial two-pole network. See [DATA.md](DATA.md).

## Verification of the revised inference framework

`python validation/known_network_verification.py` constructs a synthetic passive two-node network, verifies recovery with observable modes and exact cancellation at a heating fraction of 0.8, and checks the conditional structural response bound. `python validation/water_rom.py` evaluates the finite-duration, delay-free conservative amplitude bound for all four selected water records. The necessary common internal-time constraints are incompatible at the nominal fitted values (strict lower bound 185.9 ms; upper bound 166.3 ms). The experimental archive is unchanged. Numerical verification is not independent experimental validation.

## Uncertainty budget

`python uncertainty_budget.py` evaluates the relative standard uncertainty of the effective cooling time constant and, in air, of the candidate response time, following the GUM (JCGM 100). Pooled repeated tests and between-campaign changes give the Type A components. The range of the alternative fits for each record, treated as a rectangular distribution, gives the Type B component. In sodium, the SD between conditions replaces repeatability because there is one record per condition. Time-base error and channel nonlinearity are not included.

## Comparison with a baseline

`python surveillance.py` uses only the archived fits. It compares the scatter of the effective cooling constant with that of the candidate response time over 15 combinations of air campaign and setpoint, separates within-campaign from between-campaign variation, and converts both into one-sided alarm limits and the increase detected with 90% power. The water comparison uses reduced stirring as a controlled increase in surface resistance; it does not represent an aged sensor. The between-campaign limit is estimated from the same records that are then compared with it, so the resulting alarm count is not an independent test.
