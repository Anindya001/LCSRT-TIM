# In Situ Response-Time Estimation of Thermocouples

Numerical companion for the IEEE Transactions on Instrumentation and Measurement manuscript, **Thermal Dynamics, Modal Identifiability, and Measurement Uncertainty** (R26). This branch contains the current numerical workflow and curated data. Manuscript sources, photographs and original acquisition/COMSOL files are maintained separately.

## Reproduction

Use Python 3.12. From a clean checkout:

```sh
python -m pip install -r requirements.txt
python unpack_tables.py
python refit.py
python flow.py
python rom_transient.py
python verify.py
python plots.py
```

The sample table contains 151,327 observations in 201 nonempty records (131 electrical decays and 70 plunge/reverse-plunge records). Refitting verifies the sample digest. The workflow rebuilds the air medians and representative traces, the sodium flow contrasts and time-varying thermal model, checks 80 numerical relationships and regenerates the numerical figures. The archived conditional bootstrap and Monte Carlo tables are retained; this workflow does not regenerate those ensembles.

For the original estimator development and full earlier bootstrap/Monte Carlo workflow, see the immutable [source snapshot](https://github.com/Anindya001/LCSRT-TIM/tree/ae384dd0ff268b081aa636e5c7a91e22e79966de) and its documented `python paper/reproduce.py` command. Historical files remain accessible through that commit and the existing branches. This is not an independent calibration or safety qualification.

## Files

- `data/`: curated observations, run index, provenance, archived results and numerical comparison tables. The three large archived tables are losslessly expanded by unpack_tables.py, which checks their hashes.
- `estimator.py`, `refit.py`: constrained fitting and reconstruction.
- `flow.py`, `rom_transient.py`: sodium flow contrasts and illustrative two-node transient calculations.
- `verify.py`, `verification.txt`: consistency checks and reference check output.
- `plots.py`: numerical figure generation.

Air comparisons are unpaired. Sodium has no independent repeat at a specified condition and no reliably resolved second mode. Local film coefficients were not measured and channel timing was not calibrated. Statistical precision, model sensitivity and conditional structural bounds are distinct. The numerical release does not include archival photographs or original acquisition files.
