"""Paper-facing reproducibility driver; full calculation is the default."""
from pathlib import Path
import argparse, hashlib, json, os, shutil, subprocess, sys, time

ROOT = Path(__file__).resolve().parents[1]
P = ROOT / "paper"
R8, R9 = ROOT / "analysis_r8", ROOT / "analysis_r9"

def run(script, *args, cwd=ROOT):
    cmd = [sys.executable, script, *map(str, args)]
    print("+", " ".join(cmd), flush=True)
    subprocess.run(cmd, cwd=cwd, check=True)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--plots-only", action="store_true",
                   help="Read existing tables; do not claim a fresh fit.")
    a=p.parse_args()
    start=time.time()
    env=os.environ
    env["MPLBACKEND"]="Agg"
    env["OPENBLAS_NUM_THREADS"]="1"
    env["OMP_NUM_THREADS"]="1"
    env["MKL_NUM_THREADS"]="1"
    out=P/"output"
    # This directory contains generated artifacts only; prevent stale files.
    if out.exists(): shutil.rmtree(out)
    out.mkdir()
    if not a.plots_only:
        run("-m","unittest","-v","test_legacy.py","test_r8.py",cwd=R8)
        run("-m","unittest","-v","test_r9.py",cwd=R9)
        run("run_all.py","--seed",2026,"--bootstrap",1000,"--mc",1000,"--mc-boot",200,cwd=R8)
        run("run_all.py","--seed",2026,"--bootstrap",200,"--mc",200,"--mc-boot",200,cwd=R9)
        run("model_order.py",cwd=R9)
    run(str(P/"verify.py"))
    run(str(P/"uncertainty.py"))
    run(str(P/"sodium_limit.py"))
    run(str(P/"plot_figures.py"))
    files=sorted(f for f in out.rglob("*") if f.is_file() and f.name not in {"execution.json","SHA256SUMS"})
    digest="".join(hashlib.sha256(f.read_bytes()).hexdigest()+"  "+f.relative_to(out).as_posix()+"\n" for f in files)
    (out/"SHA256SUMS").write_text(digest)
    (out/"execution.json").write_text(json.dumps({"mode":"committed-table redraw" if a.plots_only else "full fresh numerical calculation", "seed":2026, "elapsed_s":time.time()-start,"files":len(files),"verification":"passed"},indent=2)+"\n")
    print("Paper reproduction complete:",out,flush=True)

if __name__=="__main__":
    main()
