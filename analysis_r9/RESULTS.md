# R9 results and interpretation (seed 2026)

Reanalysis: 151327 observations, 201 nonempty records, 131 LCSR fits and 70 plunge/reverse-plunge records; 753 alternative two-mode fits; 131 exploratory three-mode fits. Eight new numerical tests passed. Primary and alternative estimates operate on original observation arrays, not workbook summary values.

## Air: reconstruction works conditionally, model order matters

All 88 nonempty air LCSR records passed the stated numerical primary and bootstrap screens; 87 passed the analogous primary screen for every tested alternative. This is not a claim that their physical topology is identified. The nine base-workbook group medians have RMSE 17.70 s for the one-mode fit and 13.06 s for the two-mode reconstructed candidate versus the full-record plunge median. The historical comparison is a different selected-record estimator/protocol comparison; its published-pole exact reconstruction gives RMSE 5.60 s. There is no demonstrated pairing. At 150 C the published 58 s/11.1 s example gives exact 70.2542 s versus the historical approximation 70.3207 s; the first archived air record has a new two-mode candidate 73.49 s. Its nominal block-bootstrap interval is narrow, but the alternative-fit range is materially wider. Across air records the median relative scenario width is about 13.5%, versus 3.3% for the conditional bootstrap width.

The exploratory three-mode positive-amplitude fit is favoured by diagnostic delta AICc >10 in 87/88 air records, but external candidates are not reliable: the 300 C group median is about 1327 s and the nine-group RMSE is 427.4 s. A very slow additional pole can absorb baseline evolution or other curvature. These results support a two-mode *reduction* as a pragmatic approximation, not as a proven physical model order. A lower residual does not establish a better external reconstruction. Do not report candidate three-mode crossings as measured response times.

## Water and sodium

Water: 17/31 primary two-mode fits passed the diagnostic identification screen; 16 passed the bootstrap edge screen and only four passed the primary screen for all alternative scenarios. R8 effective-constant heat-transfer trends remain valid as conditional decay results, not independent evidence for complete external reconstruction.

Sodium: none of 12 two-mode fits passed the primary screen. The unqualified second-pole candidates can reach tens of seconds and move further with the widened search domain; these are not measured sensor responses. Three-mode AICc does not favour a third component in any sodium record and all 12 three-mode fits are boundary/degenerate. The R9 one-mode fits are close to R8 (a slightly different time-origin/window convention is documented). At 350 C the thesis and workbook summary sheets themselves disagree (e.g. 237.6 vs 300 ms at 5 m/s), and the R9 one-mode estimate is about 256.7 ms. The archived summary estimators and their exact windows are not established, so the differences are documented rather than reconciled by forcing agreement. 7 m/s is exploratory, not in the thesis Table 7. No independent sodium repeats or traceable switching/clock calibration are available.

## Historical heating and FEM evidence

45 feasibility observations give empirical exponent 1.836 with exploratory current-level bootstrap interval 1.738–2.046; quadratic model RMSE 1.77 K, free exponent RMSE 1.51 K. This supports the original heating rationale; the intervals are descriptive and not repeatability or calibration claims. No electrical resistance assumption was used.

Original FEM Table 9 / INDICON Table IV is retained. Two of five historical deviations exceed 15% relative to experiment. The thesis heat-transfer plots (Figs 51 and 53) yield 15 unique digitised h points; original solver arrays are not recovered. Additive model a+b/h gives a=0.3348 s, b=1747.5 s W/(m² K), RMSE 21.56 ms, leave-one-out RMSE 27.88 ms. A two-node external-crossing model gives RMSE 20.96 ms but leave-one-out RMSE 46.80 ms; it is not demonstrably a better predictor of these historical points. The estimated asymptote 0.328 s is descriptive, not a measured physical limit or transferable calibration. The mean response in the two-node network has exact additive internal/surface contributions; its 63.2% crossing is different. Dimensionless sampling and delay sensitivity tables are illustrative for a specified local model, not equipment qualification.

## Uncertainty in reconstructed external response

200 outer replicates and 200 bootstrap draws per case: empirical percentile coverage is 94.5%, 90.5%, 96.5% for the three stated synthetic positive two-mode IID cases. Monte Carlo sampling SE near 95% is about 1.5 percentage points. The weak-fast-mode case has mean edge fraction 19.9% and substantial positive mean candidate bias despite a near-truth median; wide or boundary-dependent intervals must not be interpreted as evidence of reliable estimation. Report local covariance, conditional bootstrap and refit range separately. The model-order, topology and source limitations remain epistemic.

## Paper implication

Retain original engineering direction: response-time estimation, heat-transfer dependence and measurement feasibility. The new reconstruction and uncertainty evidence establishes the limits of model reduction, not proof of a new plant-specific response or a safety acceptance threshold. The dataset, tables and numerical graphics are attributable; original private photographs and acquisition archive are not included. Historical FEM digitisation and source-table transcriptions must be cited in the manuscript.
