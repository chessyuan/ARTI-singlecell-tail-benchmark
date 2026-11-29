"""Supported private audit entrypoint. Never changes GitHub visibility."""
from pathlib import Path
import argparse
import json
import os
import subprocess
import sys

ROOT=Path(__file__).resolve().parent

def run(name):
    subprocess.run([sys.executable,str(ROOT/"code/audit"/name)],cwd=ROOT,check=True)

def release_check():
    gate=json.loads((ROOT/"audit/RELEASE_GATE.json").read_text(encoding="utf-8"))
    print(json.dumps(gate,indent=2))
    # Only explicit independent scientific sign-off could remove this hold.
    return 1 if gate.get("status")!="APPROVED" else 0

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fetch",action="store_true",help="Download and verify public source files")
    p.add_argument("--prepare",action="store_true",help="Rebuild Tahoe and SciPlex2 matrices")
    p.add_argument("--legacy",action="store_true",help="Run isolated legacy forensic stages and compare all archived tables")
    p.add_argument("--check-release",action="store_true",help="Check release gate only")
    args=p.parse_args()
    if args.check_release:
        return release_check()
    for k,v in {"OMP_NUM_THREADS":"2","OPENBLAS_NUM_THREADS":"2","MKL_NUM_THREADS":"2","MPLBACKEND":"Agg","PYTHONUTF8":"1"}.items():
        os.environ.setdefault(k,v)
    if args.fetch: run("fetch_inputs.py")
    if args.prepare:
        run("rebuild_tahoe.py")
        run("rebuild_sciplex2.py")
    run("audit_dtp_inputs.py")
    run("independent_benchmark.py")
    if args.legacy:
        run("run_raw_recalculation.py")
        run("compare_legacy_results.py")
    return release_check()

if __name__=="__main__":
    sys.exit(main())
