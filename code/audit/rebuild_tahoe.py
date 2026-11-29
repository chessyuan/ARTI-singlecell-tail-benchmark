"""Rebuild the historical Tahoe research subset from checksum-verified source files.

The selected panel consists of six treatments recorded in the historical
reliability table and their DMSO controls. Every represented cell is retained
before QC. Original per-cell labels are derived only from source metadata.
"""
from pathlib import Path
import ast
import json
import hashlib
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from scipy import sparse
import anndata as ad

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "data_raw" / "tahoe"
OUT = ROOT / "data_processed"
AUDIT = ROOT / "audit"
TREATMENTS = (
    "Adagrasib", "Almonertinib (hydrochloride)", "Clonidine (hydrochloride)",
    "Docetaxel", "Raltitrexed", "Vinblastine (sulfate)",
)
DRUGS = list(TREATMENTS) + ["DMSO_TF"]

def sha256(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda:f.read(8*1024*1024),b""):
            h.update(chunk)
    return h.hexdigest()

def main():
    OUT.mkdir(exist_ok=True)
    AUDIT.mkdir(exist_ok=True)
    manifest=pd.read_csv(ROOT/"DATA_MANIFEST.csv")
    src=manifest[manifest["path"].str.replace("\\","/",regex=False).str.startswith("data_raw/tahoe/")]
    assert len(src)==14
    for r in src.itertuples():
        p=ROOT/r.path.replace("\\","/")
        if not p.is_file() or p.stat().st_size!=int(r.size_bytes) or sha256(p)!=r.sha256:
            raise RuntimeError(f"Input integrity check failed: {p.name}")
    gene=pd.read_parquet(RAW/"gene_metadata.parquet").sort_values("token_id").reset_index(drop=True)
    assert gene.token_id.is_unique
    tok=gene.token_id.to_numpy(dtype=np.int64)
    token_map=np.full(int(tok.max())+1,-1,dtype=np.int32)
    token_map[tok]=np.arange(len(tok),dtype=np.int32)
    var=gene.set_index("gene_symbol")
    sample=pd.read_parquet(RAW/"sample_metadata.parquet")
    sample=sample[["sample","plate","drug","drugname_drugconc"]].rename(columns={"drug":"sample_drug"})
    assert not sample.duplicated(["sample","plate"]).any()
    cell=pd.read_parquet(RAW/"cell_line_metadata.parquet")[["Cell_ID_Cellosaur","cell_name"]].drop_duplicates()
    assert cell.Cell_ID_Cellosaur.is_unique
    indptr=[0]
    indices=[]
    values=[]
    observations=[]
    raw_rows=0
    removed_special=0
    for p in sorted(RAW.glob("shard_*.parquet")):
        raw_rows+=pq.ParquetFile(p).metadata.num_rows
        frame=pq.read_table(p,columns=["genes","expressions","drug","sample","BARCODE_SUB_LIB_ID","cell_line_id","plate"],
            filters=[("drug","in",DRUGS)]).to_pandas()
        frame=frame.merge(sample,on=["sample","plate"],how="left",validate="many_to_one")
        frame=frame.merge(cell,left_on="cell_line_id",right_on="Cell_ID_Cellosaur",how="left",validate="many_to_one")
        assert frame["cell_name"].notna().all() and frame["drugname_drugconc"].notna().all()
        assert frame["drug"].eq(frame["sample_drug"]).all()
        for row in frame.itertuples(index=False):
            g=np.asarray(row.genes,dtype=np.int64)
            x=np.asarray(row.expressions,dtype=np.float32)
            assert len(g)==len(x)
            # The source uses special non-gene tokens (e.g. token 1 with
            # expression -2). Never interpret these as UMI counts.
            ok=(g>=0)&(g<len(token_map))
            mapped=np.full(len(g),-1,dtype=np.int32)
            mapped[ok]=token_map[g[ok]]
            invalid_gene=mapped<0
            if np.any((~invalid_gene)&((~np.isfinite(x))|(x<0))):
                raise ValueError("Negative or non-finite expression attached to a biological gene")
            removed_special+=int(invalid_gene.sum())
            keep=(~invalid_gene)&(x>0)
            indices.append(mapped[keep])
            values.append(x[keep])
            indptr.append(indptr[-1]+int(keep.sum()))
            meta=ast.literal_eval(row.drugname_drugconc)
            if len(meta)!=1:
                raise ValueError(f"Unexpected combination treatment {row.sample}")
            drug_name,concentration,unit=meta[0]
            if drug_name.strip()!=row.drug.strip():
                raise ValueError(f"Drug mismatch in {row.sample}")
            observations.append(dict(
                cell_id=f"{row.plate}|{row.sample}|{row.BARCODE_SUB_LIB_ID}",
                source_shard=p.name, barcode=row.BARCODE_SUB_LIB_ID,
                plate=row.plate,sample=row.sample,drug=row.drug,
                cell_line_id=row.cell_line_id,cell_name=row.cell_name,
                dose=f"{float(concentration)} {unit}",dose_numeric=float(concentration),dose_unit=unit))
        print(f"{p.name}: retained {len(frame):,} cells",flush=True)
    obs=pd.DataFrame(observations).set_index("cell_id")
    assert obs.index.is_unique
    X=sparse.csr_matrix((np.concatenate(values),np.concatenate(indices),np.asarray(indptr,dtype=np.int64)),
                        shape=(len(obs),len(var)),dtype=np.float32)
    X.sum_duplicates()
    X.eliminate_zeros()
    X.sort_indices()
    assert np.isfinite(X.data).all() and (X.data>=0).all()
    assert (X.data==np.floor(X.data)).all(), "Non-integer expression; check raw-count provenance"
    # Exclude gene tokens with no observed expression to reduce unused storage.
    present=np.asarray(X.getnnz(axis=0)).ravel()>0
    X=X[:,present].tocsr()
    var=var.iloc[np.flatnonzero(present)].copy()
    mt=var.index.astype(str).str.upper().str.startswith("MT-")
    total=np.asarray(X.sum(axis=1)).ravel()
    n_genes=X.getnnz(axis=1)
    mito=np.asarray(X[:,mt].sum(axis=1)).ravel()
    obs["total_counts"]=total
    obs["n_genes"]=n_genes
    obs["pct_mito"]=np.divide(100*mito,total,out=np.zeros(len(total),dtype=float),where=total>0)
    obs["is_qc_excluded"]=(obs.pct_mito>=15)|(obs.total_counts<800)|(obs.n_genes<300)
    obs["is_qc_pass"]=~obs.is_qc_excluded
    # Historical compatibility only. This flag is NOT a measured cell-death label.
    obs["is_dying"]=obs["is_qc_excluded"]
    a=ad.AnnData(X=X,obs=obs,var=var)
    a.var_names_make_unique()
    a.uns["provenance_note"]="Historical six-drug panel plus DMSO, all cells in nine hash-verified source shards. QC flags do not establish cell viability."
    counts=obs.groupby(["plate","cell_name","drug","dose","sample"],observed=True).agg(n_total=("sample","size"),n_qc_pass=("is_qc_pass","sum")).reset_index()
    counts.to_csv(AUDIT/"tahoe_reconstructed_sample_counts.csv",index=False)
    historical=pd.read_csv(ROOT/"tables/reliability/perturbation_reliability_summary.csv")
    historical["plate"]=historical.condition_id.str.split("_",n=1).str[0]
    actual=counts[counts.drug!="DMSO_TF"].groupby(["plate","cell_name","drug","dose"],as_index=False).n_total.sum()
    merged=historical.merge(actual,left_on=["plate","cell_line","drug","dose"],right_on=["plate","cell_name","drug","dose"],how="outer",indicator=True)
    count_match=int(((merged["_merge"]=="both")&(merged.cell_n==merged.n_total)).sum())
    report=dict(raw_shards=9,raw_rows=raw_rows,selected_cells=int(a.n_obs),observed_genes=int(a.n_vars),
                selected_drugs=len(TREATMENTS),control_cells=int((obs.drug=="DMSO_TF").sum()),
                treated_cells=int((obs.drug!="DMSO_TF").sum()),qc_pass_cells=int(obs.is_qc_pass.sum()),
                special_token_entries_removed=removed_special,historical_treatment_groups=len(historical),
                exactly_matched_treatment_groups=count_match,reconstructed_treatment_groups=len(actual))
    if count_match!=len(historical) or len(actual)!=len(historical):
        raise RuntimeError(f"Historical cohort counts do not match: {report}")
    out=OUT/"tahoe_mvp_adata.h5ad"
    a.write_h5ad(out,compression="gzip")
    report["rebuilt_h5ad_sha256"]=sha256(out)
    (AUDIT/"tahoe_reconstruction.json").write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(report,indent=2),flush=True)
if __name__=="__main__":
    main()
