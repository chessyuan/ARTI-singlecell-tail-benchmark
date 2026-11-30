"""Run the complete retrospective benchmark from pinned public count files."""
import os
for key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[key]="2"
os.environ["MPLBACKEND"]="Agg"
from pathlib import Path
import argparse
import gc
import json
import shutil
import tempfile
import numpy as np
import pandas as pd
from scipy import sparse
from src.inputs import verify_inputs, TahoeReader, read_sciplex
from src.metrics import (fit_reference,transform,control_roles,evaluate,pair_sets,pair_stats,null_diagnostics,incremental)

ROOT=Path(__file__).resolve().parent

def clean_json(x):
    if isinstance(x,dict):return {str(k):clean_json(v) for k,v in x.items()}
    if isinstance(x,(list,tuple)):return [clean_json(v) for v in x]
    if isinstance(x,np.generic):return clean_json(x.item())
    if isinstance(x,float) and not np.isfinite(x):raise ValueError("Nonfinite statistic")
    return x

def save_json(path,obj):
    path.write_text(json.dumps(clean_json(obj),indent=2,allow_nan=False)+"\n",encoding="utf-8")

def save_csv(df,path):
    df.to_csv(path,index=False,float_format="%.10g",lineterminator="\n")

def role_table(roles,dataset):
    rows=[]
    for (st,ss),r in sorted(roles.items()):
        for role in ("fit","baseline"):
            if r[role] is not None:
                w,i=r[role];rows.append({"dataset":dataset,"stratum":st,"set":ss,"role":role,"well":w,"n_cells":len(i)})
        for w,i in r["null"]:rows.append({"dataset":dataset,"stratum":st,"set":ss,"role":"null","well":w,"n_cells":len(i)})
    return pd.DataFrame(rows)

def run_tahoe(out,pilot=False):
    rd=TahoeReader(ROOT,pilot=pilot)
    train=[]; ids=[]
    for path in rd.files:
        result=rd.read(path,filters=[("plate","=","plate4"),("drug","=","DMSO_TF")])
        if result is None:continue
        X,o,_=result
        q=o.qc & o.single
        train.append(X[q.to_numpy()]);ids.extend(o.loc[q,"id"].tolist())
    if len(ids)!=len(set(ids)):raise ValueError("Repeated reference cell")
    training=sparse.vstack(train,format="csr");del train
    idx,pca,ref=fit_reference(training,rd.genes)
    del training;gc.collect()
    print("Tahoe reference cells:",ref["training_cells"],flush=True)
    obs=[];all_ids=set();flow=[]
    capacity=sum(__import__('pyarrow.parquet',fromlist=['ParquetFile']).ParquetFile(p).metadata.num_rows for p in rd.files if rd.expected_plate[int(p.stem.split('_')[-1])]!='plate4')
    backing=tempfile.TemporaryDirectory(prefix='arti-features-',dir=ROOT/'data_processed')
    E=np.memmap(Path(backing.name)/'features.f32',dtype=np.float32,mode='w+',shape=(capacity,len(idx)))
    Z=np.empty((capacity,5),dtype=np.float32)
    n_used=0
    try:
        for path in rd.files:
            X,o,special=rd.read(path)
            current=set(o.id)
            if all_ids&current:raise ValueError("Repeated source cell across shards")
            all_ids.update(current)
            q=o.qc & o.single & o["set"].isin(["plate6","plate14"])
            for ss,g in o.groupby("set",sort=True):
                flow.append({"dataset":"Tahoe","source":path.name,"set":ss,"source_cells":len(g),"qc_pass":int(g.qc.sum()),"single_compound_qc":int((g.qc&g.single).sum()),"test_qc":int(q[g.index].sum()),"special_tokens_removed_in_shard":special})
            if q.any():
                e,z=transform(X[q.to_numpy()],idx,pca)
                E[n_used:n_used+len(e)]=e;Z[n_used:n_used+len(e)]=z;n_used+=len(e)
                del e,z
                obs.append(o.loc[q,["id","set","line","drug","dose","unit","well","control","stratum"]].copy())
            print(path.name,len(o),"QC",int(o.qc.sum()),"test",int(q.sum()),flush=True)
            del X,o;gc.collect()
        o=pd.concat(obs,ignore_index=True);del obs;gc.collect()
        if len(o)!=n_used:raise ValueError("Expression/metadata row count mismatch")
        sets=["plate6","plate14"];roles,_=control_roles(o,sets,False)
        result=run_scores("Tahoe",o,E[:n_used],Z[:n_used],roles,sets,ref,out)
    finally:
        E.flush()
        E._mmap.close()
        del E,Z
        backing.cleanup()
    result["source_cells"]=len(all_ids)
    result["qc_pass_all_shards"]=sum(x["qc_pass"] for x in flow)
    result["test_qc_cells"]=len(o)
    result["reference_plate"]="plate4"
    result["source_shards"]=len(rd.files)
    result["source_treatment_drugs_in_test_qc"]=int(o.loc[~o.control,"drug"].nunique())
    result["incremental_prediction"],pred=incremental(pd.read_csv(out/"tahoe_pairs.csv"))
    save_csv(pred,out/"tahoe_oof_predictions.csv")
    save_csv(pd.DataFrame(flow),out/"tahoe_source_flow.csv")
    return result

def run_scores(name,o,E,Z,roles,sets,ref,out):
    prefix=name.lower()
    a,b,flow=evaluate(o,E,Z,roles,sets,name)
    if a.empty or b.empty:raise ValueError(f"{name} has no eligible treatment or null groups")
    pairs=pair_sets(a,sets)
    if pairs.empty:raise ValueError(f"{name} has no matched groups")
    pair_report=pair_stats(pairs,name)
    null_report,detail=null_diagnostics(b,sets,name)
    for label,data in [("wells",a),("null_wells",b),("group_flow",flow),("pairs",pairs),
                       ("null_calibration",detail),("control_roles",role_table(roles,name))]:
        save_csv(data,out/f"{prefix}_{label}.csv")
    save_json(out/f"{prefix}_reference.json",ref)
    summary={"sets":sets,"feature_fit_cells":ref["training_cells"],"pca_variance_fraction":ref["pca_variance_fraction"],
             "eligible_treatment_wells":{str(k):int(v) for k,v in a.groupby("size").size().items()},
             "null_wells":{str(k):int(v) for k,v in b.groupby("size").size().items()},
             "pair_stats":pair_report,"null_diagnostics":null_report}
    print(name,"primary treatment wells",summary["eligible_treatment_wells"],"null wells",summary["null_wells"],flush=True)
    return summary

def run_sciplex(out):
    X,o,genes,entries=read_sciplex(ROOT)
    total=len(o);q=o.qc.to_numpy()
    invalid=int((~o.label_valid).sum())
    ambiguous=int((o.top_oligo.notna()&~o["set"].isin(["A","B"])).sum())
    o=o.loc[q,["id","set","line","drug","dose","unit","well","control","stratum"]].reset_index(drop=True)
    X=X[q];sets=["A","B"]
    roles,training=control_roles(o,sets,True)
    idx,pca,ref=fit_reference(X[training],genes)
    E,Z=transform(X,idx,pca);del X;gc.collect()
    result=run_scores("SciPlex2",o,E,Z,roles,sets,ref,out)
    result.update(source_cells=total,qc_pass_cells=len(o),invalid_or_unknown_label_cells=invalid,ambiguous_well_cells=ambiguous,source_umi_triplets=entries)
    return result

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fetch",action="store_true")
    p.add_argument("--pilot",action="store_true",help="Use original nine-shard protocol before coverage expansion")
    p.add_argument("--out",type=Path,default=None)
    args=p.parse_args()
    out=(args.out or (ROOT/'results'/('pilot' if args.pilot else 'expanded'))).resolve()
    if out.exists() and any(out.iterdir()):
        raise SystemExit(f"Refusing to overwrite nonempty output directory: {out}")
    verify_inputs(ROOT,fetch=args.fetch,pilot=args.pilot)
    (ROOT/'data_processed').mkdir(exist_ok=True)
    out.mkdir(parents=True,exist_ok=True)
    # Failure leaves a clearly marked incomplete output rather than a published summary.
    marker=out/"INCOMPLETE"
    marker.write_text("Analysis in progress; do not use these outputs.\n",encoding="utf-8")
    t=run_tahoe(out,pilot=args.pilot);gc.collect()
    s=run_sciplex(out)
    save_json(out/"summary.json",{"analysis":"retrospective response-dispersion benchmark","seed":42,"slice":"pilot" if args.pilot else "expanded","tahoe":t,"sciplex2":s})
    marker.unlink()
    print("BENCHMARK_COMPLETE",flush=True)

if __name__=="__main__": main()
