# R18 publication crosswalk

The public workflow regenerates the **17 numerical figures** used in the 8-page article and 16-page supplement. Output PDFs and PNG previews are in `paper/output/figures/`; the PDF names match the Overleaf package. Historical internal stems are not retained in the publication output. The fresh run writes its own checksum manifest. Plots reproduce the numerical content of R18; PDF metadata and rendering details can differ from the locally prepared manuscript artwork.

| Figure | PDF | Content |
|---|---|---|
| 3 | `fig03.pdf` | Representative transients and water dependence |
| 4 | `fig04.pdf` | Historical and present air group comparison |
| 5 | `fig05.pdf` | Historical COMSOL sweep and coupled thermal modes |
| 6 | `fig06.pdf` | High-conductance criterion and sodium observations |
| 7 | `fig07.pdf` | Conditional precision and model sensitivity |
| 8 | `fig08.pdf` | Hidden-pole bound and acquisition design |
| S4 | `figS04.pdf` | Heating feasibility and empirical law |
| S6 | `figS06.pdf` | Historical FEM air comparison and exact crossing |
| S7 | `figS07.pdf` | Sampling and diameter sensitivity |
| S8 | `figS08.pdf` | Detection threshold and omitted-mode bias |
| S9 | `figS09.pdf` | Air campaign variation |
| S10 | `figS10.pdf` | Three-mode diagnostic |
| S11 | `figS11.pdf` | Water likelihood and model comparison |
| S12 | `figS12.pdf` | Sodium channel and residual diagnostics |
| S13 | `figS13.pdf` | Conditional Monte Carlo coverage and power |
| S14 | `figS14.pdf` | Fitted-null candidate search |
| S15 | `figS15.pdf` | Conditional structural envelopes |

Main Figures 1 and 2, Supplement Figures S1–S3 and S5 are documentary assets or inline schematics in the separate manuscript package. They are not numerical outputs. No private photographs or original COMSOL solver files are released here.

## Tables

The one-mode and external-crossing tables are distinct, not duplicate estimators. Main Table I uses the released data and run register; Tables II–III use the fit, reconstruction, uncertainty and acquisition-design tables. Supplementary tables draw on `analysis_r8/results/`, `analysis_r9/results/`, and the sodium internal-limit and uncertainty outputs in `paper/output/`. The ROM and historical FEM comparison are reproduced from the digitised points; no new COMSOL simulation is implied.
