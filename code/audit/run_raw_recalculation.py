"""Run legacy computational stages on rebuilt data, in an isolated workspace.

No archived tables are copied into the execution workspace. The results are
forensic comparisons, not automatically accepted scientific claims.
"""
from pathlib import Path
import os
import sys
import json
import subprocess
import shutil
import time
import numpy as np
import anndata as ad

ROOT=Path(__file__).resolve().parents[2]
WORK=ROOT/"audit"/"raw_recalculation"
if WORK.exists():
    raise SystemExit(f"Existing forensic workspace: {WORK}. Move it aside before a clean rerun.")
WORK.mkdir(parents=True,exist_ok=False)
LOG=WORK/"logs"
LOG.mkdir(exist_ok=True)
(WORK/"audit").mkdir(exist_ok=True)

def link_inputs():
    for directory in ("data_raw",):
        for p in (ROOT/directory).rglob("*"):
            if p.is_file() and not p.name.endswith(".part"):
                dst=WORK/p.relative_to(ROOT)
                dst.parent.mkdir(parents=True,exist_ok=True)
                if not dst.exists():
                    os.link(p,dst)
    for filename in ("sciplex2_adata.h5ad",):
        src=ROOT/"data_processed"/filename
        dst=WORK/"data_processed"/filename
        dst.parent.mkdir(exist_ok=True)
        if not dst.exists():
            os.link(src,dst)
    # The archived cell-cycle labels were not supplied. Derive a documented
    # reconstruction from the marker rule in G5C, rather than invent labels.
    dst=WORK/"data_processed/tahoe_mvp_adata.h5ad"
    if not dst.exists():
        a=ad.read_h5ad(ROOT/"data_processed/tahoe_mvp_adata.h5ad")
        lib=np.maximum(np.asarray(a.X.sum(axis=1)).ravel(),1)
        sets={
          "s_score":["MCM2","MCM4","MCM6","PCNA","TYMS","FEN1","RRM1","RRM2","GINS2"],
          "g2m_score":["MKI67","TOP2A","CDK1","CCNB1","CCNB2","CENPF","NUSAP1","AURKA","BUB1"]
        }
        for name,genes in sets.items():
            idx=[a.var_names.get_loc(g) for g in genes if g in a.var_names]
            score=np.log1p(a.X[:,idx].toarray()/lib[:,None]*10000).mean(axis=1)
            a.obs[name]=score-np.median(score)
        s=a.obs.s_score.to_numpy(); g=a.obs.g2m_score.to_numpy()
        a.obs["phase"]=np.where((s<=0)&(g<=0),"G1",np.where(s>g,"S","G2M"))
        a.uns["phase_provenance"]="Reconstructed by the marker-score rule in run_g5c_cell_cycle_conditioned.py, not recovered historical labels."
        a.write_h5ad(dst)
    if not (WORK/"code").exists():
        shutil.copytree(ROOT/"code",WORK/"code",ignore=shutil.ignore_patterns("__pycache__"))

STAGES=[
 ("reliability","code/reliability/run_perturbation_reliability.py"),
 ("dmso_calibration","code/rare_state/run_dmso_null_calibration.py"),
 ("legacy_tail_discovery","code/rare_state/discover_ast_states.py"),
 ("legacy_arti","code/astr/run_g5_astr_finalization.py"),
 ("dmso_permutation","code/astr/run_g5a_dmso_permutation.py"),
 ("cell_cycle","code/astr/run_g5c_cell_cycle_conditioned.py"),
 ("stress_matching","code/astr/run_g5d_stress_dissection.py"),
 ("tail_gene_reaudit","code/astr/run_g5e_ast_de_reaudit.py"),
 ("mean_response","code/astr/run_g6_average_response_independence.py"),
 ("comparators","code/benchmark/run_p1_comparator_benchmark.py"),
 ("replicates","code/benchmark/run_p2_replicate_reproducibility.py"),
 ("program_concordance","code/benchmark/run_p2_program_concordance.py"),
 ("dose_legacy","code/benchmark/run_p3_dose_response_architecture.py"),
 ("variance_partition","code/benchmark/run_p5_variance_partitioning.py"),
 ("definition_stability","code/benchmark/run_p11_definition_stability.py"),
 ("negative_controls","code/benchmark/run_p12_negative_controls.py"),
 ("sciplex2","code/external_validation/run_sciplex2_p7_benchmark.py"),
 ("aissa","code/external_validation/run_aissa_p7_benchmark.py"),
 ("repeated_downsampling","code/astr/run_g5b_repeated_downsampling.py"),
]
def main():
    link_inputs()
    env=os.environ.copy()
    env.update({"OPENBLAS_NUM_THREADS":"2","OMP_NUM_THREADS":"2","MKL_NUM_THREADS":"2","MPLBACKEND":"Agg","PYTHONHASHSEED":"42","PYTHONUTF8":"1"})
    results=[]
    report=ROOT/"audit"/"legacy_raw_recalculation.json"
    for name,script in STAGES:
        t=time.time()
        log=LOG/f"{name}.txt"
        entry={"stage":name,"script":script}
        print("START",name,flush=True)
        # Seed legacy scripts which otherwise depend on ambient global RNG.
        wrapper="import random, numpy as np, runpy, sys; random.seed(42); np.random.seed(42); runpy.run_path(sys.argv[1], run_name='__main__')"
        try:
            with log.open("w",encoding="utf-8") as f:
                res=subprocess.run([sys.executable,"-c",wrapper,script],cwd=WORK,env=env,
                                   stdout=f,stderr=subprocess.STDOUT,timeout=300)
            entry["exit_code"]=res.returncode
            entry["status"]="executed" if res.returncode==0 else "failed"
        except subprocess.TimeoutExpired:
            entry["status"]="timeout"
        entry["seconds"]=round(time.time()-t,2)
        entry["log"]=str(log.relative_to(ROOT).as_posix())
        results.append(entry)
        report.write_text(json.dumps(results,indent=2)+"\n",encoding="utf-8")
        print("DONE",name,entry["status"],entry["seconds"],flush=True)
    print("LEGACY_RAW_RECALC_COMPLETE",flush=True)
    if any(r.get("exit_code") != 0 for r in results):
        raise SystemExit(1)
if __name__=="__main__":
    main()
