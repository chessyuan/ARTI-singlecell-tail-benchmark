"""Deterministic, equal-cell-count response dispersion metrics and paired evaluation."""
from itertools import combinations
import hashlib
import math
import numpy as np
import pandas as pd
from scipy import sparse, stats
from scipy.spatial.distance import cdist
from sklearn.decomposition import PCA
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import Ridge

SEED=42
SIZES=(40,60)
REPEATS=16
SIGNED=["tail95","tail90","mean_radius","median_radius"]
METRICS=SIGNED+["pseudobulk_l2","energy"]

def rng_for(*parts):
    key="|".join(map(str,(SEED,)+parts))
    return np.random.default_rng(int.from_bytes(hashlib.sha256(key.encode()).digest()[:8],"little"))

def normalize(X):
    X=sparse.csr_matrix(X,dtype=np.float32)
    n=np.asarray(X.sum(1)).ravel()
    if (n<=0).any() or (X.data<0).any():
        raise ValueError("Invalid count matrix after QC")
    Y=X.multiply((10000/n)[:,None]).tocsr()
    Y.data=np.log1p(Y.data)
    return Y

def fit_reference(X,genes):
    Y=normalize(X)
    var=np.asarray(Y.power(2).mean(0)-np.square(Y.mean(0))).ravel()
    valid=np.flatnonzero(var>0)
    idx=np.sort(valid[np.argsort(var[valid],kind="stable")[-1000:]])
    if len(idx)<1000: raise ValueError("Insufficient reference genes")
    pca=PCA(n_components=5,svd_solver="randomized",random_state=SEED)
    pca.fit(Y[:,idx].toarray())
    return idx,pca,{"training_cells":X.shape[0],"genes":list(map(str,genes[idx])),
                    "pca_variance_fraction":float(pca.explained_variance_ratio_.sum())}

def transform(X,idx,pca):
    E=normalize(X)[:,idx].toarray()
    Z=pca.transform(E)
    if not np.isfinite(Z).all():raise ValueError("Nonfinite PCA coordinates")
    return E,Z

def radial(Z):
    return np.linalg.norm(Z-np.median(Z,axis=0),axis=1)

def logratio(a,b):
    if a<=0 or b<=0: raise ValueError("Undefined log radius ratio")
    return float(np.log(a)-np.log(b))

def once(E,Z,t,c):
    x,y=radial(Z[t]),radial(Z[c])
    a,b=Z[t],Z[c]
    energy=2*cdist(a,b).mean()-cdist(a,a).mean()-cdist(b,b).mean()
    if energy < -1e-9: raise ValueError("Negative biased energy distance")
    return np.array([logratio(np.quantile(x,.95),np.quantile(y,.95)),
      logratio(np.quantile(x,.90),np.quantile(y,.90)),
      logratio(x.mean(),y.mean()),logratio(np.median(x),np.median(y)),
      np.linalg.norm(E[t].mean(0)-E[c].mean(0)),max(energy,0.)],dtype=float)

def score(E,Z,t,c,n,key):
    if len(t)<n or len(c)<n or np.intersect1d(t,c).size:
        raise ValueError("Scores require sufficient cells in distinct real wells")
    rng=rng_for("score",key,n)
    v=np.stack([once(E,Z,rng.choice(t,n,replace=False),rng.choice(c,n,replace=False)) for _ in range(REPEATS)])
    return dict(zip(METRICS,v.mean(0))) | {"tail95_subsample_sd":float(v[:,0].std(ddof=1))}

def control_roles(o,sets,fit_in_sets):
    # Freeze roles at the primary size. Never choose new controls for the 60-cell run.
    roles={}; training=[]
    for (st,ss),g in o[o.control & o["set"].isin(sets)].groupby(["stratum","set"],sort=True,observed=True):
        wells=[(str(w),h.index.to_numpy()) for w,h in g.groupby("well",sort=True,observed=True) if len(h)>=SIZES[0]]
        roles[(st,ss)]={"fit":None,"baseline":None,"null":[]}
        if fit_in_sets:
            if len(wells)<3: continue
            roles[(st,ss)]["fit"]=wells[0]
            training.extend(wells[0][1])
            wells=wells[1:]
        if not wells:continue
        roles[(st,ss)]["baseline"]=wells[0]
        roles[(st,ss)]["null"]=wells[1:]
    return roles,np.array(training,dtype=int)

def evaluate(o,E,Z,roles,sets,dataset):
    rows=[]; nulls=[]; flow=[]
    for n in SIZES:
        for (st,ss),r in sorted(roles.items()):
            b=r["baseline"]
            if b is None or len(b[1])<n:continue
            for w,i in r["null"]:
                if len(i)<n:continue
                key=(dataset,st,ss,w,b[0],"null")
                nulls.append({"dataset":dataset,"size":n,"stratum":st,"set":ss,
                              "well":w,"baseline":b[0],"n_test":len(i),"n_control":len(b[1]),
                              **score(E,Z,i,b[1],n,key)})
        for (ss,line,drug,dose,unit,well,st),g in o[(~o.control)&o["set"].isin(sets)].groupby(
          ["set","line","drug","dose","unit","well","stratum"],sort=True,observed=True):
            r=roles.get((st,ss),{})
            b=r.get("baseline")
            status="included"
            if len(g)<n: status="too_few_treated_cells"
            elif b is None:status="no_eligible_baseline_well"
            elif len(b[1])<n:status="too_few_baseline_cells"
            row={"dataset":dataset,"size":n,"stratum":st,"set":ss,"line":line,"drug":drug,
                  "dose":dose,"unit":unit,"well":well,"n_test":len(g),"status":status}
            flow.append(row)
            if status!="included":continue
            key=(dataset,ss,line,drug,dose,unit,well,b[0])
            rows.append(row | {"baseline":b[0],"n_control":len(b[1]),**score(E,Z,g.index.to_numpy(),b[1],n,key)})
    return pd.DataFrame(rows),pd.DataFrame(nulls),pd.DataFrame(flow)

def correl(x,y,kind):
    if len(x)<3 or np.ptp(x)==0 or np.ptp(y)==0:return None
    return float(stats.pearsonr(x,y).statistic if kind=="pearson" else stats.spearmanr(x,y).statistic)

def icc21(x,y):
    a=np.column_stack([x,y]);n,k=a.shape
    if n<3:return None
    r=a.mean(1);c=a.mean(0);mu=a.mean()
    msr=k*np.sum((r-mu)**2)/(n-1)
    msc=n*np.sum((c-mu)**2)/(k-1)
    mse=np.sum((a-r[:,None]-c[None,:]+mu)**2)/((n-1)*(k-1))
    denom=msr+(k-1)*mse+k*(msc-mse)/n
    return float((msr-mse)/denom) if denom>0 else None

def pair_sets(rows,sets):
    keys=["dataset","size","stratum","line","drug","dose","unit"]
    a=rows.groupby(keys+["set"],as_index=False,sort=True,observed=True)[METRICS].mean()
    x=a[a["set"]==sets[0]].drop(columns="set")
    y=a[a["set"]==sets[1]].drop(columns="set")
    return x.merge(y,on=keys,suffixes=("_first","_second"),validate="one_to_one")

def pair_stats(pairs,dataset):
    report=[]
    for n,g in pairs.groupby("size",sort=True):
        g=g.reset_index(drop=True)
        cluster=[v.index.to_numpy() for _,v in g.groupby("stratum",sort=True)]
        for m in METRICS:
            x,y=g[m+"_first"].to_numpy(),g[m+"_second"].to_numpy()
            r=correl(x,y,"pearson")
            rec={"dataset":dataset,"size":int(n),"metric":m,"pairs":len(g),"strata":len(cluster),
                "pearson":r,"spearman":correl(x,y,"spearman"),"icc21":icc21(x,y),
                "mean_absolute_discrepancy":float(np.abs(x-y).mean())}
            if dataset=="Tahoe" and len(cluster)>=5:
                rng=rng_for("bootstrap",dataset,n,m);vals=[]
                # Same paired cluster sampled together; no resampled cells counted as independent.
                for _ in range(1000):
                    ix=np.concatenate([cluster[j] for j in rng.integers(len(cluster),size=len(cluster))])
                    q=correl(x[ix],y[ix],"pearson")
                    if q is not None and np.isfinite(q):vals.append(q)
                rec["pearson_cluster_bootstrap_ci95"]=list(map(float,np.quantile(vals,[.025,.975]))) if vals else None
            if dataset=="SciPlex2" and len(cluster)>=3:
                vals=[]
                for omit in cluster:
                    ix=np.setdiff1d(np.arange(len(g)),omit)
                    q=correl(x[ix],y[ix],"pearson")
                    if q is not None: vals.append(q)
                rec["pearson_leave_one_drug_range"]=[min(vals),max(vals)] if vals else None
            report.append(rec)
    return report

def finite_cutoff(v,q=.95):
    v=np.sort(np.asarray(v,dtype=float))
    if not np.isfinite(v).all():raise ValueError("Invalid null calibration")
    rank=math.ceil(q*(len(v)+1))
    return float(v[rank-1]) if 0<rank<=len(v) else None

def null_diagnostics(nulls,sets,dataset):
    # Max over real null wells within each stratum: one calibration score per stratum.
    details=[];report=[]
    if nulls.empty:return report,pd.DataFrame()
    for n,g in nulls.groupby("size",sort=True):
        for m in METRICS:
            z=g.assign(magnitude=g[m].abs())
            a=z[z["set"]==sets[0]].groupby("stratum").magnitude.max()
            b=z[z["set"]==sets[1]].groupby("stratum").magnitude.max()
            for st,v in b.items():
                train=a.drop(st,errors="ignore")
                threshold=finite_cutoff(train)
                details.append({"dataset":dataset,"size":int(n),"metric":m,"stratum":st,
                                "calibration_strata":len(train),"cutoff95":threshold,
                                "test_magnitude":float(v),
                                "exceeds":None if threshold is None else bool(v>threshold)})
            rr=[x for x in details if x["size"]==n and x["metric"]==m]
            estimable=[x for x in rr if x["exceeds"] is not None]
            report.append({"dataset":dataset,"size":int(n),"metric":m,
                           "calibration_strata":len(a),"test_strata":len(b),
                           "estimable_test_strata":len(estimable),
                           "observed_exceedance":None if not estimable else float(np.mean([x["exceeds"] for x in estimable])),
                           "fixed_abs_0_1_test_exceedance":float((b>.1).mean()) if len(b) and m in SIGNED else None,
                           "test_median_magnitude":float(b.median()) if len(b) else None})
    return report,pd.DataFrame(details)

def incremental(pairs):
    results=[];preds=[]
    for n,g in pairs.groupby("size",sort=True):
        g=g.reset_index(drop=True)
        if g.stratum.nunique()<5:continue
        base=["mean_radius_first","median_radius_first","pseudobulk_l2_first","energy_first"]
        y=g.tail95_second.to_numpy();group=g.stratum.to_numpy()
        yhat0=np.empty(len(y));yhat1=np.empty(len(y));ref=np.empty(len(y));folds=np.zeros(len(y),dtype=int)
        for f,(tr,te) in enumerate(GroupKFold(5).split(g,y,group),1):
            if set(group[tr])&set(group[te]):raise AssertionError("Group leakage")
            folds[te]=f;ref[te]=y[tr].mean()
            for cols,out in [(base,yhat0),(base+["tail95_first"],yhat1)]:
                model=make_pipeline(StandardScaler(),Ridge(alpha=1.))
                model.fit(g.loc[tr,cols],y[tr]);out[te]=model.predict(g.loc[te,cols])
        den=np.sum((y-ref)**2)
        rr={"size":int(n),"pairs":len(g),"cell_lines":g.stratum.nunique()}
        for lab,p in [("baseline",yhat0),("plus_tail",yhat1)]:
            rr[lab]={"rmse":float(np.sqrt(np.mean((y-p)**2))),"mae":float(np.abs(y-p).mean()),"oof_r2":float(1-np.sum((y-p)**2)/den) if den>0 else None}
        results.append(rr)
        for i,row in g.iterrows():
            preds.append({"size":int(n),"line":row.line,"drug":row.drug,"dose":row.dose,"unit":row.unit,"fold":int(folds[i]),"observed":y[i],"baseline":yhat0[i],"plus_tail":yhat1[i],"fold_train_mean":ref[i]})
    return results,pd.DataFrame(preds)
