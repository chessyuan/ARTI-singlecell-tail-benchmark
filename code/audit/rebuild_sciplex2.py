"""Build SciPlex2 from the original GEO UMI triplets and released metadata."""
from pathlib import Path
import gzip
import hashlib
import json
import tempfile
import numpy as np
import pandas as pd
from scipy import sparse
import anndata as ad

ROOT=Path(__file__).resolve().parents[2]
RAW=ROOT/"data_raw/external_acute/sciplex2"
OUT=ROOT/"data_processed/sciplex2_adata.h5ad"
AUDIT=ROOT/"audit"
PREFIX="GSM4150377_sciPlex2_A549_Transcription_Modulators_"

def main():
    var=pd.read_csv(RAW/(PREFIX+"gene.annotations.txt.gz"),sep="\t",header=None,names=["gene_id","gene_symbol"],dtype=str)
    cells=pd.read_csv(RAW/(PREFIX+"cell.annotations.txt.gz"),sep="\t",header=None,names=["barcode","source_batch"],dtype=str)
    assert cells.barcode.is_unique and var.gene_id.is_unique
    p=pd.read_csv(RAW/"GSM4150377_sciPlex2_pData.txt.gz",sep=" ")
    if "Cell" not in p.columns:
        raise ValueError("GEO pData lacks the released cell identifier")
    p=p.set_index("Cell",drop=False)
    assert p.index.is_unique
    obs=p.reindex(cells.barcode.to_list()).copy()
    obs.index.name="cell_barcode"
    if obs["Cell"].isna().any():
        raise ValueError("Matrix cell IDs do not match GEO metadata")
    obs["source_batch"]=cells.source_batch.to_numpy()
    labels=obs.top_oligo.astype("string").str.extract(r"^(?P<drug>[^_]+)_(?P<dose>[^_]+)_(?P<well>[A-Z0-9]+)$")
    for c in labels:
        obs[c]=labels[c].astype(object)
    obs["dose_numeric"]=pd.to_numeric(obs.dose,errors="coerce")
    obs["plate"]=obs.well.astype("string").str[0].astype(object)
    # Do not silently turn an ambiguous well into a known plate.
    obs["plate_valid"]=obs.plate.isin(["A","B"])
    sample_sheet=pd.read_csv(RAW/"GSM4150377_sciPlex2_hashSampleSheet.txt.gz",sep="\t",header=None,dtype=str)
    valid_labels=set(sample_sheet.iloc[:,0].dropna())
    obs["source_label_in_hash_sheet"]=obs.top_oligo.isin(valid_labels)
    n_cells,n_genes=len(obs),len(var)
    OUT.parent.mkdir(parents=True,exist_ok=True)
    AUDIT.mkdir(exist_ok=True)
    # UMI triplets are ordered by cell in this source. Stream to temporary
    # arrays to avoid the original implementation's massive Python lists.
    with tempfile.TemporaryDirectory(prefix="sciplex2-",dir=OUT.parent) as tmp:
        tmp=Path(tmp)
        counts=np.zeros(n_cells,dtype=np.int64)
        last=-1
        entries=0
        with (tmp/"indices.bin").open("wb") as fi,(tmp/"data.bin").open("wb") as fv:
            for chunk in pd.read_csv(RAW/(PREFIX+"UMI.count.matrix.gz"),sep="\t",header=None,
                    names=["gene","cell","count"],dtype={"gene":np.int32,"cell":np.int32,"count":np.int32},
                    chunksize=2_000_000):
                g=chunk.gene.to_numpy()-1
                c=chunk.cell.to_numpy()-1
                x=chunk["count"].to_numpy()
                if c.min()<0 or c.max()>=n_cells or g.min()<0 or g.max()>=n_genes or (x<=0).any():
                    raise ValueError("Invalid UMI triplet")
                if c[0]<last or (np.diff(c)<0).any():
                    raise ValueError("UMI triplets are not ordered by cell")
                last=int(c[-1])
                counts+=np.bincount(c,minlength=n_cells)
                g.astype(np.int32).tofile(fi)
                x.astype(np.float32).tofile(fv)
                entries+=len(chunk)
                if entries%10_000_000==0:
                    print(f"Parsed {entries:,} triplets",flush=True)
        indices=np.memmap(tmp/"indices.bin",dtype=np.int32,mode="r+")
        vals=np.memmap(tmp/"data.bin",dtype=np.float32,mode="r+")
        indptr=np.r_[0,np.cumsum(counts)].astype(np.int32)
        X=sparse.csr_matrix((vals,indices,indptr),shape=(n_cells,n_genes))
        X.sum_duplicates()
        X.sort_indices()
        var=var.set_index("gene_symbol")
        a=ad.AnnData(X=X,obs=obs,var=var)
        a.var_names_make_unique(join="_")
        a.obs["total_counts"]=np.asarray(X.sum(axis=1)).ravel()
        a.obs["n_genes"]=X.getnnz(axis=1)
        mt=a.var_names.str.upper().str.startswith("MT-")
        a.obs["pct_mito"]=100*np.asarray(X[:,mt].sum(axis=1)).ravel()/np.maximum(a.obs.total_counts,1)
        a.uns["provenance_note"]="GEO GSM4150377 original UMI matrix, gene/cell annotations, and released pData. Ambiguous well labels retained, not relabeled."
        # Hash assignments are source metadata, not expression-derived labels.
        a.write_h5ad(OUT)
        report={"cells":n_cells,"genes":n_genes,"triplets":entries,"nonzero_entries":int(X.nnz),
                "historical_qc_cells":int((obs.top_oligo.notna()&(obs["n.umi"]>=500)).sum()),
                "mapped_valid_plate_and_hash":int((obs.plate_valid&obs.source_label_in_hash_sheet).sum()),
                "ambiguous_well_labels":obs.loc[obs.top_oligo.notna()&~obs.plate_valid,"well"].value_counts().to_dict()}
        del a,X,vals,indices
    (AUDIT/"sciplex2_reconstruction.json").write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(report,indent=2),flush=True)

if __name__=="__main__":
    main()
