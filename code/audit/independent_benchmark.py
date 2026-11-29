"""Independent, sample-aware ARTI rebuild from verified input matrices.

The historical ARTI score was mean dispersion difference divided by two.
This exploratory revision measures the upper tail in a shared PCA space
trained only on QC-passing vehicle controls. It is not a claim of biological
independence or clinical utility. Sample-level provenance is retained.
"""
from pathlib import Path
from itertools import combinations
import json
import numpy as np
import pandas as pd
import anndata as ad
from scipy import sparse, stats
from scipy.spatial.distance import cdist
from sklearn.decomposition import PCA
from sklearn.linear_model import LinearRegression
from sklearn.model_selection import GroupKFold, cross_val_predict

ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/"audit"/"independent_rebuild"
OUT.mkdir(parents=True,exist_ok=True)
SEED=42
MIN_N=25

def pearson(x,y):
    if len(x)<3 or np.std(x)==0 or np.std(y)==0:
        return float("nan")
    return float(stats.pearsonr(x,y).statistic)

def spearman(x,y):
    if len(x)<3 or np.std(x)==0 or np.std(y)==0:
        return float("nan")
    return float(stats.spearmanr(x,y).statistic)

def icc21(x,y):
    a=np.column_stack([x,y]); n,k=a.shape
    if n<3: return float("nan")
    mean=a.mean(); row=a.mean(1); col=a.mean(0)
    msr=k*np.sum((row-mean)**2)/(n-1)
    msc=n*np.sum((col-mean)**2)/(k-1)
    mse=(np.sum((a-mean)**2)-(n-1)*msr-(k-1)*msc)/((n-1)*(k-1))
    denom=msr+(k-1)*mse+k*(msc-mse)/n
    return float((msr-mse)/denom) if denom else float("nan")

def radial(z):
    return np.linalg.norm(z-np.median(z,axis=0),axis=1)

def fit_reference(a,qc,control):
    """Normalize to full-library counts; fit feature selection/PCA on controls."""
    obs=a.obs.loc[qc].copy().reset_index(names="cell_id")
    X=a.X[np.flatnonzero(qc)]
    if not sparse.issparse(X):
        X=sparse.csr_matrix(X)
    X=X.astype(np.float32).tocsr()
    if X.data.size and (not np.isfinite(X.data).all() or (X.data<0).any()):
        raise ValueError("Input expression must be finite and nonnegative")
    lib=np.asarray(X.sum(axis=1)).ravel()
    if (lib<=0).any():
        raise ValueError("QC retained zero-library cells")
    X=X.multiply((10000/lib)[:,None]).tocsr()
    X.data=np.log1p(X.data)
    c=np.flatnonzero(control(obs))
    if len(c)<MIN_N: raise ValueError("Insufficient vehicle reference cells")
    cx=X[c]
    v=np.asarray(cx.power(2).mean(0)-np.square(cx.mean(0))).ravel()
    hv=np.argsort(v,kind="stable")[-min(1000,int((v>0).sum())):]
    if len(hv)<5: raise ValueError("Insufficient variable genes")
    expr=X[:,np.sort(hv)].toarray()
    pca=PCA(n_components=5,svd_solver="randomized",random_state=SEED)
    pca.fit(expr[c])
    z=pca.transform(expr)
    return obs,expr,z,float(pca.explained_variance_ratio_.sum())

def metrics(expr,z,t,c,rng):
    dt,dc=radial(z[t]),radial(z[c])
    qt,qc=np.quantile(dt,.95),np.quantile(dc,.95)
    if qc<=0:
        raise ValueError("Zero vehicle tail radius")
    def sub(a):
        return a if len(a)<=200 else rng.choice(a,200,replace=False)
    ts,cs=sub(t),sub(c)
    e=2*cdist(z[ts],z[cs]).mean()-cdist(z[ts],z[ts]).mean()-cdist(z[cs],z[cs]).mean()
    diff=z[t].mean(0)-z[c].mean(0)
    delta=float(np.linalg.norm(diff))
    if delta:
        unit=diff/delta
        tp=(z[t]-z[c].mean(0))@unit
        cp=(z[c]-z[c].mean(0))@unit
        pen=float(np.mean(tp>np.quantile(cp,.95)))
    else: pen=0.
    return {
      "n_treated":len(t),"n_control":len(c),
      "tail_q95_treated":float(qt),"tail_q95_control":float(qc),
      "arti_q95_relative":float((qt-qc)/qc),
      "tail_q90_relative":float((np.quantile(dt,.9)-np.quantile(dc,.9))/max(np.quantile(dc,.9),1e-9)),
      "tail_q975_relative":float((np.quantile(dt,.975)-np.quantile(dc,.975))/max(np.quantile(dc,.975),1e-9)),
      "mean_radial_difference":float(dt.mean()-dc.mean()),
      "treated_mean_radial":float(dt.mean()),
      "pseudobulk_l2":float(np.linalg.norm(expr[t].mean(0)-expr[c].mean(0))),
      "energy_distance":float(e),"projection_magnitude":delta,
      "projection_penetrance":pen,
      "treated_tail_fraction_above_vehicle_q95":float(np.mean(dt>qc))
    }

def summarize_metrics(df,group=None):
    a=df.arti_q95_relative.to_numpy()
    comparators=["pseudobulk_l2","energy_distance","projection_magnitude","projection_penetrance","mean_radial_difference","treated_mean_radial"]
    s={"condition_count":len(df),"median_arti":float(np.median(a)),
       "arti_vs_pseudobulk_pearson":pearson(a,df.pseudobulk_l2),
       "arti_vs_energy_pearson":pearson(a,df.energy_distance),
       "arti_vs_mean_dispersion_pearson":pearson(a,df.mean_radial_difference),
       "q90_rank_agreement":spearman(a,df.tail_q90_relative),
       "q975_rank_agreement":spearman(a,df.tail_q975_relative)}
    if len(df)>len(comparators)+1:
        X=df[comparators].to_numpy()
        lm=LinearRegression().fit(X,a)
        s["comparator_in_sample_r2"]=float(lm.score(X,a))
        if group and df[group].nunique()>=5:
            pred=cross_val_predict(LinearRegression(),X,a,cv=GroupKFold(5),groups=df[group])
            s["group_heldout_r2"]=float(1-np.sum((a-pred)**2)/np.sum((a-a.mean())**2))
    return s

def paired_plates(df,keys,cluster):
    reduced=df.groupby(keys+["plate"],as_index=False).arti_q95_relative.mean()
    rows=[]; summaries=[]
    for p,q in combinations(sorted(reduced.plate.unique()),2):
        l=reduced[reduced.plate==p].drop(columns="plate")
        r=reduced[reduced.plate==q].drop(columns="plate")
        m=l.merge(r,on=keys,suffixes=("_a","_b"),validate="one_to_one")
        if m.empty: continue
        m["plate_a"]=p;m["plate_b"]=q
        rows.append(m)
        x,y=m.arti_q95_relative_a.to_numpy(),m.arti_q95_relative_b.to_numpy()
        result={"plate_a":p,"plate_b":q,"matched_same_dose_pairs":len(m),
                "pearson_r":pearson(x,y),"spearman_rho":spearman(x,y),"icc_2_1":icc21(x,y)}
        if cluster and m[cluster].nunique()>=5:
            groups=[g.index.to_numpy() for _,g in m.reset_index(drop=True).groupby(cluster)]
            rng=np.random.default_rng(SEED); bs=[]
            for _ in range(1000):
                idx=np.concatenate([groups[j] for j in rng.integers(0,len(groups),len(groups))])
                r0=pearson(x[idx],y[idx])
                if np.isfinite(r0):bs.append(r0)
            if bs: result["cluster_bootstrap_pearson_ci95"]=list(map(float,np.quantile(bs,[.025,.975])))
        summaries.append(result)
    return pd.concat(rows,ignore_index=True) if rows else pd.DataFrame(),summaries

def tahoe():
    a=ad.read_h5ad(ROOT/"data_processed/tahoe_mvp_adata.h5ad")
    qc=a.obs.is_qc_pass.to_numpy(bool)
    o,e,z,ev=fit_reference(a,qc,lambda o:o.drug.eq("DMSO_TF"))
    rng=np.random.default_rng(SEED)
    control={}
    null=[]
    v=o[o.drug=="DMSO_TF"]
    for (plate,line),g in v.groupby(["plate","cell_name"],observed=True):
        ids=g.index.to_numpy()
        if len(ids)>=MIN_N:control[(plate,line)]=ids
        wells=[(name,gg.index.to_numpy()) for name,gg in g.groupby("sample",observed=True) if len(gg)>=MIN_N]
        for (s1,i),(s2,j) in combinations(wells,2):
            m=metrics(e,z,i,j,rng)
            null.append({"plate":plate,"cell_name":line,"sample_a":s1,"sample_b":s2,**m})
    rows=[]
    for (plate,line,drug,dose,unit,sample),g in o[o.drug!="DMSO_TF"].groupby(["plate","cell_name","drug","dose_numeric","dose_unit","sample"],observed=True):
        c=control.get((plate,line))
        if len(g)<MIN_N or c is None:continue
        rows.append({"plate":plate,"cell_name":line,"drug":drug,"dose":float(dose),
                     "dose_unit":unit,"sample":sample,**metrics(e,z,g.index.to_numpy(),c,rng)})
    df=pd.DataFrame(rows);df.to_csv(OUT/"tahoe_conditions.csv",index=False)
    ndf=pd.DataFrame(null);ndf.to_csv(OUT/"tahoe_vehicle_well_null.csv",index=False)
    pair,ps=paired_plates(df,["cell_name","drug","dose","dose_unit"],"cell_name")
    pair.to_csv(OUT/"tahoe_same_dose_plate_pairs.csv",index=False)
    # Within-plate dose contrasts, avoiding dose/plate confounding.
    contrast=[]
    for (plate,line,drug,unit),g in df.groupby(["plate","cell_name","drug","dose_unit"]):
        d=g.groupby("dose").arti_q95_relative.mean().sort_index()
        if len(d)>=2:
            for lo,hi in combinations(d.index,2):
                contrast.append(dict(plate=plate,cell_name=line,drug=drug,dose_unit=unit,low=lo,high=hi,delta=float(d[hi]-d[lo])))
    pd.DataFrame(contrast,columns=["plate","cell_name","drug","dose_unit","low","high","delta"]).to_csv(OUT/"tahoe_within_plate_dose_pairs.csv",index=False)
    s=summarize_metrics(df,"cell_name");s.update({"source_cells":int(a.n_obs),"qc_cells":int(qc.sum()),
      "control_fit_pca_variance":ev,"eligible_treated_cells":int(df.n_treated.sum()),
      "eligible_drugs":int(df.drug.nunique()),"eligible_cell_lines":int(df.cell_name.nunique()),
      "vehicle_well_null_pairs":len(ndf),"same_dose_plate_results":ps,
      "within_plate_dose_pairs":len(contrast)})
    print("TAHOE",json.dumps(s,allow_nan=True),flush=True)
    return s

def sciplex():
    a=ad.read_h5ad(ROOT/"data_processed/sciplex2_adata.h5ad")
    o0=a.obs
    qc=(o0["n.umi"].ge(500)&o0.source_label_in_hash_sheet.astype(bool)&o0.plate_valid.astype(bool)&o0.dose_numeric.notna()).to_numpy()
    o,e,z,ev=fit_reference(a,qc,lambda o:o.dose_numeric.eq(0))
    rng=np.random.default_rng(SEED)
    control={}
    for (drug,plate),g in o[o.dose_numeric==0].groupby(["drug","plate"],observed=True):
        if len(g)>=MIN_N:control[(drug,plate)]=g.index.to_numpy()
    rows=[]
    for (drug,plate,dose,well),g in o[o.dose_numeric>0].groupby(["drug","plate","dose_numeric","well"],observed=True):
        c=control.get((drug,plate))
        if len(g)<MIN_N or c is None:continue
        rows.append({"drug":drug,"plate":plate,"dose":float(dose),"well":well,
                      **metrics(e,z,g.index.to_numpy(),c,rng)})
    df=pd.DataFrame(rows);df.to_csv(OUT/"sciplex2_treated_wells.csv",index=False)
    pair,ps=paired_plates(df,["drug","dose"],"drug")
    pair.to_csv(OUT/"sciplex2_same_dose_plate_pairs.csv",index=False)
    trends=[]
    for (drug,plate),g in df.groupby(["drug","plate"]):
        d=g.groupby("dose").arti_q95_relative.mean()
        if len(d)>=3:trends.append({"drug":drug,"plate":plate,"dose_levels":len(d),"spearman_rho":spearman(d.index,d)})
    pd.DataFrame(trends).to_csv(OUT/"sciplex2_dose_trends.csv",index=False)
    s=summarize_metrics(df);s.update({"source_cells":int(a.n_obs),"qc_cells_with_known_plate":int(qc.sum()),
       "control_fit_pca_variance":ev,"eligible_treated_wells":len(df),"same_dose_plate_results":ps,
       "dose_trends":trends})
    print("SCIPLEX2",json.dumps(s,allow_nan=True),flush=True)
    return s

def aissa():
    a=ad.read_h5ad(ROOT/"data_raw/external_acute/AissaBenevolenskaya2021.h5ad")
    qc=(a.obs.percent_mito.lt(15)&a.obs.ncounts.ge(800)&a.obs.ngenes.ge(300)).to_numpy()
    o,e,z,ev=fit_reference(a,qc,lambda o:o.perturbation.eq("control"))
    c=o.index[o.perturbation.eq("control")].to_numpy()
    rows=[];rng=np.random.default_rng(SEED)
    for (sample,pert),g in o[~o.perturbation.eq("control")].groupby(["GEO","perturbation"],observed=True):
        if len(g)<MIN_N or len(c)<MIN_N:continue
        rows.append({"source_sample":sample,"perturbation":pert,**metrics(e,z,g.index.to_numpy(),c,rng)})
    df=pd.DataFrame(rows);df.to_csv(OUT/"aissa_descriptive_only.csv",index=False)
    s={"source_cells":int(a.n_obs),"qc_cells":int(qc.sum()),"control_fit_pca_variance":ev,
       "treatment_samples":len(df),"true_biological_replicates_per_condition":False,
       "time_hours":sorted(map(int,o.time.unique())),"model":sorted(map(str,o.cell_line.unique())),
       "status":"descriptive_only_no_independent_replication","results":df.to_dict(orient="records")}
    print("AISSA",json.dumps(s,allow_nan=True),flush=True)
    return s

def main():
    results={}
    for name,f in [("tahoe",tahoe),("sciplex2",sciplex),("aissa",aissa)]:
        results[name]=f()
        (OUT/"summary.json").write_text(json.dumps(results,indent=2,allow_nan=True)+"\n",encoding="utf-8")
    print("INDEPENDENT_REBUILD_COMPLETE",flush=True)
if __name__=="__main__":
    main()
