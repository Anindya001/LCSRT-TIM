"""Run the submission-facing numerical workflow from a clean checkout."""
import argparse,subprocess,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parent
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--thresholds-only',action='store_true')
args=p.parse_args()
steps=[['unpack_tables.py'],['refit.py'],['validation/acquisition.py']+(['--thresholds-only'] if args.thresholds_only else []),['validation/water_rom.py'],['validation/known_network_verification.py'],['validation/mathematics.py'],['surveillance.py'],['uncertainty_budget.py'],['verify_submission.py'],['plots.py']]
for step in steps:
    print('RUN',*step,flush=True)
    subprocess.run([sys.executable,*step],cwd=ROOT,check=True)
print('Submission workflow completed.')
