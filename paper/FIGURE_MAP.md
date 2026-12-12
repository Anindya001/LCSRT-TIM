# R14 numerical crosswalk

The following outputs have the manuscript's figure numbering and panel order. The vector PDFs are intended for full available text width (approximately 7.15 in for IEEE double-column); PNGs are for visual inspection. Source-table names retain their numerical provenance. Supplementary numbering follows R14, not the earlier R13 numbering.

| R14 | Output stem | Source |
|---|---|---|
| Fig. 1–2 | Not generated | Experimental photograph/schematic and thermal network in manuscript package |
| Fig. 3 | r13-03_measured_transients | data/samples.csv.xz; R8 air_crossings, fits, traces |
| Fig. 4 | r13-02_air_indicon | R9 air_comparison; published INDICON values only in panel a |
| Fig. 5 | heat_transfer | R9 fem_model_comparison and analytical two-node reduction |
| Fig. 6 | 05_sodium | R8 fits (absolute-window convention) |
| Fig. 7 | r9-10_response_uncertainty | R9 reconstruction, base-workbook air subset and screen-passing records |
| Fig. 8 | bounds_acquisition | Analytical serial step and R9 measurement_requirements, fixed beta=0.1 |
| S1–S4 | Not generated | Documentary or schematic assets |
| S5 | r9-01_excitation | R9 historical_excitation and summary |
| S6 | Not generated | Original COMSOL images |
| S7 | r13-08_fem_indicon | R9 historical_fem_air; analytical exact crossing and tail approximation |
| S8 | 09_sampling_diameter | R8 sampling_sensitivity, diameter_sensitivity |
| S9 | 10_thermal_rom | R8 rom |
| S10 | 11_identifiability | R8 analytical hidden-mode envelopes |
| S11 | 07_detect_bias | R8 detection, hidden_bias |
| S12 | 02_air_campaigns | R8 air_crossings, air_campaigns |
| S13 | 01_air | R8 air_summary, air_ratios |
| S14 | r9-09_model_order | R9 model_order_3, air_three_mode_comparison |
| S15 | 03_water | R8 fits, fit_sensitivity, water_summary |
| S16 | 04_water_models | R8 water_models, water_profiles |
| S17 | 06_channel | R8 traces, channel |
| S18 | r9-05_model_adequacy | R9 reconstruction |
| S19 | 08_monte_carlo | R8 mc_coverage, hidden_power |
| S20 | 13_fitted_search | R8 mc_fitted_search |
| S21 | r9-06_uncertainty_implications | R9 mc_external, response_implications |
| S22 | r9-07_measurement_requirements | R9 measurement_requirements |
| S23 | 12_external_envelopes | R8 external_envelopes, fits |

## Table crosswalk

Main Table I: data/runs.csv and samples. Main Table II: R8 uncertainty_layers, fits, channel; R9 reconstruction and measurement_requirements. Main Table III: R9 reconstruction (identified, reportable, all_scenarios_identified). Supplement S1: dataset composition; S2: historical_fem_air; S3: R8 air_summary and air_ratios; S4: R9 air_comparison; S5: R8 water_summary; S6: R8 fits and fit_sensitivity; S7: R9 sodium_comparison joined to R8 fits; subsequent simulation tables: R8 mc_coverage, mc_fitted_search and R9 mc_external. All are generated from the same data or stipulated models.

R14's setup and archival image assets remain in the separate manuscript package pending publication permission. The figure export is a numerical reproduction, not a claim that all older LaTeX artwork is pixel-identical.

All stems are the literal R14 LaTeX asset names in `paper/output/figures/`, so generated PDFs can replace their corresponding assets without editing LaTeX. Documentary and schematic assets are excluded. R8/R9 diagnostic plots retain the same source values and conventions; editorial labels may differ.
