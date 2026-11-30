"""Independent table-level integrity checks and cross-run equivalence.

No numerical-performance threshold is used to determine scientific release.
This verifies the data/analysis artifact, not clinical or biological validity.
"""
from pathlib import Path
import argparse
import json
import math
import numpy as np
import pandas as pd
from scipy.stats import rankdata

METRICS=["tail95","tail90","mean_radius","median_radius","pseudobulk_l2","energy"]
KEYS=["dataset","size","stratum","line","drug","dose","unit"]
def close(a,b):
    if a is None or b is None:
        assert a is None and b is None
    else:
        np.testing.assert_allclose(a,b,rtol=1e-7,atol=2e-8)

def corr(x,y):
    a=x-x.mean();b=y-y.mean()
    if len(a)<3 or np.linalg.norm(a)*np.linalg.norm(b)==0:return None
    return float(np.dot(a,b)/(np.linalg.norm(a)*np.linalg.norm(b)))

def icc(x,y):
    if len(x)<3:return None
    z=np.array([x,y]).T;n=len(z)
    gm=z.mean();row=z.mean(1);col=z.mean(0)
    msr=2*((row-gm)**2).sum()/(n-1)
    msc=n*((col-gm)**2).sum()
    err=((z-gm)**2).sum()-(n-1)*msr-msc
    mse=err/(n-1)
    den=msr+mse+2*(msc-mse)/n
    return float((msr-mse)/den) if den>0 else None

def check(path):
    assert not (path/"INCOMPLETE").exists()
    summary=json.loads((path/"summary.json").read_text(encoding="utf-8"))
    count=0
    for name in ("tahoe","sciplex2"):
        s=summary[name];first,second=s["sets"]
        wells=pd.read_csv(path/f"{name}_wells.csv")
        roles=pd.read_csv(path/f"{name}_control_roles.csv",keep_default_na=False)
        null=pd.read_csv(path/f"{name}_null_wells.csv")
        flow=pd.read_csv(path/f"{name}_group_flow.csv")
        pairs=pd.read_csv(path/f"{name}_pairs.csv")
        assert set(wells["set"])=={first,second}
        assert not wells.duplicated(KEYS+["set","well"]).any()
        assert not roles.duplicated(["stratum","set","well"]).any()
        assert roles.role.isin(["fit","baseline","null"]).all()
        for _, rg in roles.groupby(["stratum","set"],sort=True):
            assert rg.well.is_unique
            assert (rg.role=="baseline").sum()==1
            assert (rg.role=="fit").sum()==(1 if name=="sciplex2" else 0)
        assert not pairs.duplicated(KEYS).any()
        assert wells.dose.gt(0).all() and (wells.n_test>=wells["size"]).all() and (wells.n_control>=wells["size"]).all()
        assert wells.well.ne(wells.baseline).all()
        assert null.well.ne(null.baseline).all()
        assert np.isfinite(wells[METRICS].to_numpy()).all() and np.isfinite(null[METRICS].to_numpy()).all()
        assert (wells[["pseudobulk_l2","energy"]]>=0).all().all()
        mapping={(x.stratum,x.set,x.well):x.role for x in roles.itertuples(index=False)}
        for x in wells.itertuples(index=False):
            assert mapping.get((x.stratum,x.set,x.baseline))=="baseline"
            assert (x.stratum,x.set,x.well) not in mapping
        for x in null.itertuples(index=False):
            assert mapping.get((x.stratum,x.set,x.baseline))=="baseline"
            assert mapping.get((x.stratum,x.set,x.well))=="null"
        assert len(flow[flow.status=="included"])==len(wells)
        # Rebuild the exact intersection of group keys, from the well-level results.
        maps=[]
        for ss in (first,second):
            maps.append(wells[wells["set"]==ss].groupby(KEYS)[METRICS].mean())
        expected=maps[0].join(maps[1],how="inner",lsuffix="_first",rsuffix="_second").sort_index()
        actual=pairs.set_index(KEYS).sort_index()
        pd.testing.assert_frame_equal(actual[expected.columns],expected,check_exact=False,atol=2e-8,rtol=1e-7)
        for r in s["pair_stats"]:
            g=pairs[pairs["size"]==r["size"]]
            x=g[r["metric"]+"_first"].to_numpy();y=g[r["metric"]+"_second"].to_numpy()
            assert len(g)==r["pairs"] and g.stratum.nunique()==r["strata"]
            close(corr(x,y),r["pearson"])
            close(corr(rankdata(x),rankdata(y)),r["spearman"])
            close(icc(x,y),r["icc21"])
            close(float(np.abs(x-y).mean()),r["mean_absolute_discrepancy"])
            count+=1
        details=pd.read_csv(path/f"{name}_null_calibration.csv")
        for r in s["null_diagnostics"]:
            z=null[null["size"]==r["size"]].copy()
            z["mag"]=z[r["metric"]].abs()
            train=z[z["set"]==first].groupby("stratum").mag.max()
            test=z[z["set"]==second].groupby("stratum").mag.max()
            d=details[(details["size"]==r["size"])&(details.metric==r["metric"])]
            assert len(train)==r["calibration_strata"] and len(test)==r["test_strata"] and len(d)==len(test)
            flags=[]
            for e in d.itertuples(index=False):
                v=np.sort(train.drop(e.stratum,errors="ignore").to_numpy())
                rank=math.ceil(.95*(len(v)+1))
                assert len(v)==e.calibration_strata
                close(float(test[e.stratum]),float(e.test_magnitude))
                if rank>len(v):assert pd.isna(e.cutoff95) and pd.isna(e.exceeds)
                else:
                    close(float(v[rank-1]),float(e.cutoff95))
                    flag=bool(test[e.stratum]>v[rank-1])
                    assert str(e.exceeds).lower()==str(flag).lower()
                    flags.append(flag)
            assert len(flags)==r["estimable_test_strata"]
            close(float(np.mean(flags)) if flags else None,r["observed_exceedance"])
        if name=="tahoe":
            f=pd.read_csv(path/"tahoe_source_flow.csv")
            assert f.source_cells.sum()==s["source_cells"]
            assert f.qc_pass.sum()==s["qc_pass_all_shards"]
            assert f.test_qc.sum()==s["test_qc_cells"]
            if s["incremental_prediction"]:
                p=pd.read_csv(path/"tahoe_oof_predictions.csv")
                for rec in s["incremental_prediction"]:
                    a=p[p["size"]==rec["size"]]
                    assert len(a)==rec["pairs"]
                    assert (a.groupby("line").fold.nunique()==1).all()
                    for fold,g in a.groupby("fold"):
                        close(float(g.fold_train_mean.iloc[0]),float(a.loc[a.fold!=fold,"observed"].mean()))
                        assert g.fold_train_mean.nunique()==1
                    for m in ("baseline","plus_tail"):
                        err=a.observed-a[m]
                        close(float(np.sqrt((err**2).mean())),rec[m]["rmse"])
                        close(float(err.abs().mean()),rec[m]["mae"])
                        close(float(1-(err**2).sum()/((a.observed-a.fold_train_mean)**2).sum()),rec[m]["oof_r2"])
        print(name,": source-linked well roles, exact dose pairing, flow, null calibration and summary statistics verified")
    print("Independently checked metric summaries:",count)

def compare(a,b):
    # A second raw-data execution must regenerate every CSV and JSON artifact.
    names={p.name for p in a.iterdir() if p.suffix in (".csv",".json")}
    assert names=={p.name for p in b.iterdir() if p.suffix in (".csv",".json")}
    exact=0
    for n in sorted(names):
        x,y=a/n,b/n
        if x.read_bytes()==y.read_bytes():exact+=1;continue
        if n.endswith(".csv"):
            pd.testing.assert_frame_equal(pd.read_csv(x),pd.read_csv(y),check_exact=False,rtol=1e-7,atol=2e-8)
        else:
            def deep(i,j):
                if isinstance(i,dict):
                    assert i.keys()==j.keys()
                    for k in i:deep(i[k],j[k])
                elif isinstance(i,list):
                    assert len(i)==len(j)
                    for q,w in zip(i,j):deep(q,w)
                elif type(i) is float:close(i,j)
                else:assert i==j,(i,j)
            deep(json.loads(x.read_text()),json.loads(y.read_text()))
    print(f"Independent raw-data rerun: {len(names)} / {len(names)} output artifacts matched ({exact} byte-identical).")
    return len(names),exact

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("results",type=Path)
    p.add_argument("--rerun",type=Path)
    args=p.parse_args()
    check(args.results)
    if args.rerun:
        check(args.rerun);compare(args.results,args.rerun)
    print("INTEGRITY_VALIDATION_PASS")
