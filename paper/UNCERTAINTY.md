# Measurement uncertainty: R18

The two estimands are separate: the effective electrical decay constant (R8) and the serial-model external crossing candidate (R9). The latter requires physical support for the topology and adequate modal resolution. Screen passage alone does not validate a response time.

| Layer | Evaluation | Output |
|---|---|---|
| Within-record conditional aleatoric noise | Circular residual blocks, fixed model | effective_decay_uncertainty.csv; external_candidate_uncertainty.csv |
| Within-condition repeat dispersion | Sample SD with counts, same speed and duration | water_repeat_dispersion.csv |
| Between-campaign variation | Descriptive median spread, not within-condition repeatability | analysis_r8/results/air_campaigns.csv |
| Sodium repeatability | No independent repeat at specified condition | sodium_repeatability_not_established.csv (missing SD, not zero) |
| Model/window/order uncertainty | Scenario widths and three-mode diagnostics | external_candidate_uncertainty.csv, original scenario and model-order tables |
| Unresolved modes | Deterministic conditional envelope; assumptions explicit | analysis_r8/results/external_envelopes.csv |
| Calibration, switching and time base | Unmeasured; alias consistency is not calibration | analysis_r8/results/channel.csv |
| Statistical method validity | Conditional Monte Carlo coverage, bias and edge rate | analysis_r8/results/mc_coverage.csv; analysis_r9/results/mc_external.csv |

Parameter uncertainty conditional on the model is propagated jointly, not by treating marginal modal uncertainties independently. It is not necessarily wholly aleatoric: assumptions and estimator bias remain epistemic. GUM Type A/B are evaluation methods, not synonyms for aleatoric/epistemic. No total expanded uncertainty or confidence interval for unresolved external sodium response is supported. Do not combine scenario widths or hidden-pole bounds with a bootstrap SD by root-sum-square.

No new measurements or probabilities are invented. The original committed result tables remain auditable. Reproduction checks headline numerical statements against R18, and any mismatch blocks the publication output.
