# Thermocouple LCSR — IEEE TIM numerical companion

**In Situ Thermocouple Response-Time Estimation: Thermal Transport, Modal Resolution and Measurement Uncertainty**

This submission branch accompanies the R18 manuscript (8 pages) and supplement (16 pages). It contains the curated numerical observations, two complementary estimators, statistical and structural uncertainty calculations, historical finite-element comparison, and the publication figure workflow. No user interface or private acquisition archive is required.

## Reproduce

Use Python 3.12. From a clean checkout:

```sh
python -m pip install -r requirements.txt
python paper/reproduce.py
```

The default run performs the numerical tests, fresh analysis, model-order diagnostics, 33 reconciliation checks, uncertainty calculations and generation of 17 publication PDFs and PNG previews. A mismatch in a headline claim fails the run. Seed 2026; effective-decay analysis: 1000 bootstrap draws and 1000 MC replicates, 200 inner draws; external reconstruction: 200 bootstrap and 200 MC replicates, 200 inner draws.

`python paper/reproduce.py --plots-only` verifies and redraws the committed results without claiming fresh estimation. Both modes replace the generated `paper/output/` directory. The full run also refreshes the intermediate numerical result tables. GitHub Actions archives the output and the two sets of result tables. The artifact is not the archival source of record; the commit and released inputs are.

## Repository structure

| Path | Role |
|---|---|
| `data/` | Released observations, run register, source provenance and published air data |
| `analysis_r8/` | Effective electrical decay, crossings, channel diagnostics, detection and thermal sensitivity |
| `analysis_r9/` | Serial-model external reconstruction, two/three-mode diagnostics, historical FEM comparison and coverage |
| `paper/reproduce.py` | Single submission reproduction entry point |
| `paper/output/` | Generated uncertainty and internal-limit tables, 33 checks, exact manuscript figure filenames, checksums and execution record |
| `prepare_data.py` | Provenance-only extraction utility; requires authorised original archive, master workbook and openpyxl; not needed for reproduction |

[Publication figure crosswalk](paper/FIGURE_MAP.md) · [Uncertainty conventions](paper/UNCERTAINTY.md) · [Sodium internal-limit analysis](paper/SODIUM_LIMIT.md) · [Effective-decay methods](analysis_r8/README.md) · [External reconstruction methods](analysis_r9/README.md)

The dataset contains 151,327 observations in 201 nonempty records. The 131 LCSR records and 70 plunge/reverse-plunge records are distinct. The decompressed observations have SHA-256 `de2faf0ef9511542b23cd5d3891c4ddcb4cb9d6925762842c8d63f8e2eac4b9e`. The original analysis snapshots are commits `8c81fc4` and `91e6dd6`; the complete prior fresh numerical run [48904863005](https://github.com/Anindya001/LCSRT-TIM/actions/runs/48904863005) passed all 33 headline checks at commit `04da2f72d5f3f9a67a27ea7c0422b6a573580a9b`. R18 changes the publication export and organisation, not the numerical estimators or observations. Historical plots, logs and superseded manifests remain in Git history, not in the submission working tree.

## Scope and interpretation

Air group comparisons are unpaired; water impeller speed is not a measured local film coefficient. Sodium has no independent repeat at a specified condition and no resolved second mode; the 7 m/s observations are retained. The internal-dominance criterion is analytical, not proof of installation independence. The historical COMSOL comparison uses digitised points, not solver arrays. Conditional bootstrap precision, scenario sensitivity, repeat dispersion and structural bounds are separate quantities. This is a sensor measurement study, not plant safety qualification.

The manuscript, supplement, archival photographs and original COMSOL models are maintained separately. Documentary assets are not part of this public numerical release. No claim is made that the archived source files are publicly available.
