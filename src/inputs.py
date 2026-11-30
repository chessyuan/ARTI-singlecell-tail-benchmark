"""Pinned-source retrieval and read-only reconstruction of released count matrices."""
from pathlib import Path
import ast
import hashlib
import json
import os
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import requests
from scipy import sparse

ROOT = Path(__file__).resolve().parents[1]

def file_sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda: f.read(8 * 1024 * 1024), b""):
            h.update(b)
    return h.hexdigest()

def verify_inputs(root=ROOT, fetch=False, pilot=False):
    manifest = json.loads((root / ("sources_pilot.json" if pilot else "sources.json")).read_text(encoding="utf-8"))
    assert len(manifest) == (18 if pilot else 36)
    for item in manifest:
        p = root / item["path"]
        if not p.exists():
            if not fetch:
                raise FileNotFoundError(f"Missing pinned input {p}; run python reproduce.py --fetch")
            p.parent.mkdir(parents=True, exist_ok=True)
            tmp = p.with_suffix(p.suffix + ".part")
            try:
                with requests.get(item["url"], stream=True, timeout=(20,120)) as r:
                    r.raise_for_status()
                    with tmp.open("wb") as f:
                        for chunk in r.iter_content(1024*1024):
                            if chunk:
                                f.write(chunk)
                if tmp.stat().st_size != item["size_bytes"] or file_sha(tmp) != item["sha256"]:
                    raise ValueError(f"Downloaded file does not match pin: {p}")
                os.replace(tmp,p)
            finally:
                if tmp.exists():
                    tmp.unlink()
        if p.stat().st_size != item["size_bytes"] or file_sha(p) != item["sha256"]:
            raise ValueError(f"Input checksum mismatch (file preserved): {p}")
        print("VERIFIED", item["path"], flush=True)
    return manifest

class TahoeReader:
    def __init__(self,root=ROOT,pilot=False):
        self.raw=root/"data_raw/tahoe"
        manifest=json.loads((root/("sources_pilot.json" if pilot else "sources.json")).read_text(encoding="utf-8"))
        self.files=sorted(root/x["path"] for x in manifest if Path(x["path"]).name.startswith("shard_"))
        assert len(self.files)==(9 if pilot else 27)
        self.expected_plate={0:"plate4",35:"plate4",39:"plate4"}
        self.expected_plate.update({i:"plate6" for i in range(620,632)})
        self.expected_plate.update({i:"plate14" for lo in (2593,2700,2740,2747) for i in range(lo,lo+3)})
        gene=pd.read_parquet(self.raw/"gene_metadata.parquet").sort_values("token_id").reset_index(drop=True)
        assert gene.token_id.is_unique
        token=gene.token_id.to_numpy(dtype=np.int64)
        self.map=np.full(int(token.max())+1,-1,dtype=np.int32)
        self.map[token]=np.arange(len(gene),dtype=np.int32)
        self.genes=gene.ensembl_id.astype(str).to_numpy()
        self.mt=gene.gene_symbol.astype(str).str.upper().str.startswith("MT-").to_numpy()
        self.sample=pd.read_parquet(self.raw/"sample_metadata.parquet")[["sample","plate","drug","drugname_drugconc"]].rename(columns={"drug":"metadata_drug"})
        assert not self.sample.duplicated(["sample","plate"]).any()
        self.line=pd.read_parquet(self.raw/"cell_line_metadata.parquet")[["Cell_ID_Cellosaur","cell_name"]].drop_duplicates()
        assert self.line.Cell_ID_Cellosaur.is_unique

    def read(self,path,filters=None):
        table=pq.read_table(path,columns=["genes","expressions","drug","sample","BARCODE_SUB_LIB_ID","cell_line_id","plate"],filters=filters)
        if len(table)==0:
            return None
        g=table.column("genes").combine_chunks()
        ex=table.column("expressions").combine_chunks()
        off=g.offsets.to_numpy()
        if not np.array_equal(off,ex.offsets.to_numpy()):
            raise ValueError("Gene/count list shape mismatch")
        token=g.values.to_numpy()
        val=ex.values.to_numpy().astype(np.float32,copy=False)
        mapped=np.full(token.shape,-1,dtype=np.int32)
        valid=(token>=0)&(token<len(self.map))
        mapped[valid]=self.map[token[valid]]
        if np.any((mapped>=0)&((val<0)|~np.isfinite(val)|(val!=np.floor(val)))):
            raise ValueError("Invalid biological gene counts")
        keep=(mapped>=0)&(val>0)
        cumulative=np.empty(len(keep)+1,dtype=np.int64)
        cumulative[0]=0
        np.cumsum(keep,dtype=np.int64,out=cumulative[1:])
        indptr=cumulative[off]
        X=sparse.csr_matrix((val[keep],mapped[keep],indptr),shape=(len(table),len(self.genes)),dtype=np.float32)
        X.sum_duplicates(); X.eliminate_zeros(); X.sort_indices()
        obs=table.select(["drug","sample","BARCODE_SUB_LIB_ID","cell_line_id","plate"]).to_pandas()
        expected=self.expected_plate[int(path.stem.split('_')[-1])]
        if not obs.plate.eq(expected).all():raise ValueError(f'Unexpected plate for {path.name}; expected {expected}')
        obs=obs.merge(self.sample,on=["sample","plate"],how="left",validate="many_to_one",sort=False)
        obs=obs.merge(self.line,left_on="cell_line_id",right_on="Cell_ID_Cellosaur",how="left",validate="many_to_one",sort=False)
        if obs.cell_name.isna().any() or obs.drugname_drugconc.isna().any() or not obs.drug.str.strip().eq(obs.metadata_drug.str.strip()).all():
            raise ValueError("Source metadata mismatch")
        obs["drug"]=obs.drug.str.strip()
        def parse(text):
            a=ast.literal_eval(text)
            if len(a)!=1:
                return (False,None,None,None)
            name,dose,unit=a[0]
            return True,str(name).strip(),float(dose),str(unit)
        parsed={s:parse(s) for s in obs.drugname_drugconc.unique()}
        obs[["single","parsed_drug","dose","unit"]]=pd.DataFrame([parsed[s] for s in obs.drugname_drugconc],index=obs.index)
        if not obs.loc[obs.single,"parsed_drug"].eq(obs.loc[obs.single,"drug"].str.strip()).all():
            raise ValueError("Drug label and dose metadata mismatch")
        obs["id"]=obs.plate+"|"+obs["sample"]+"|"+obs.BARCODE_SUB_LIB_ID
        if not obs.id.is_unique:
            raise ValueError("Duplicate source cell IDs within shard")
        obs["set"]=obs.plate; obs["line"]=obs.cell_name
        obs["well"]=obs["sample"]; obs["control"]=obs.drug.eq("DMSO_TF")
        total=np.asarray(X.sum(1)).ravel()
        mito=np.asarray(X[:,self.mt].sum(1)).ravel()
        obs["qc"]=(total>=800)&(X.getnnz(1)>=300)&(100*mito/np.maximum(total,1)<15)
        obs["stratum"]=obs.line
        return X,obs,int((mapped<0).sum())

def read_sciplex(root=ROOT):
    raw=root/"data_raw/external_acute/sciplex2"
    prefix="GSM4150377_sciPlex2_A549_Transcription_Modulators_"
    genes=pd.read_csv(raw/(prefix+"gene.annotations.txt.gz"),sep="\t",header=None,names=["id","symbol"],dtype=str)
    cells=pd.read_csv(raw/(prefix+"cell.annotations.txt.gz"),sep="\t",header=None,names=["barcode","batch"],dtype=str)
    p=pd.read_csv(raw/"GSM4150377_sciPlex2_pData.txt.gz",sep=" ").set_index("Cell",drop=False)
    assert cells.barcode.is_unique and genes.id.is_unique and p.index.is_unique
    o=p.reindex(cells.barcode.tolist()).copy().reset_index(drop=True)
    if o.Cell.isna().any():
        raise ValueError("Source cell annotations and pData differ")
    o["id"]=cells.barcode; o["batch"]=cells.batch
    label=o.top_oligo.astype("string").str.extract(r"^(?P<drug>[^_]+)_(?P<dose>[^_]+)_(?P<well>[A-Z0-9]+)$")
    o["drug"]=label.drug; o["dose"]=pd.to_numeric(label.dose,errors="coerce");o["well"]=label.well
    o["set"]=o.well.str[0];o["line"]="A549";o["unit"]="source_label";o["single"]=True
    o["control"]=o.dose.eq(0);o["stratum"]=o.drug
    # Retain the exact label; do not infer plate from an ambiguous well.
    valid=pd.read_csv(raw/"GSM4150377_sciPlex2_hashSampleSheet.txt.gz",sep="\t",header=None,dtype=str)
    valid_labels=set(valid.iloc[:,0].dropna())
    o["label_valid"]=o.top_oligo.isin(valid_labels)&o["set"].isin(["A","B"])&o.dose.notna()
    n=len(o); counts=np.zeros(n,dtype=np.int64); ix=[]; vv=[]; last=-1; entries=0
    for c in pd.read_csv(raw/(prefix+"UMI.count.matrix.gz"),sep="\t",header=None,names=["gene","cell","count"],
                         dtype=np.int32,chunksize=2_000_000):
        g=c.gene.to_numpy()-1; i=c.cell.to_numpy()-1; x=c["count"].to_numpy()
        if i.min()<0 or i.max()>=n or g.min()<0 or g.max()>=len(genes) or (x<=0).any() or i[0]<last or (np.diff(i)<0).any():
            raise ValueError("Invalid or unsorted UMI triplet")
        last=int(i[-1]); counts+=np.bincount(i,minlength=n);ix.append(g.copy());vv.append(x.astype(np.float32));entries+=len(i)
    X=sparse.csr_matrix((np.concatenate(vv),np.concatenate(ix),np.r_[0,np.cumsum(counts)]),shape=(n,len(genes)),dtype=np.float32)
    X.sum_duplicates();X.sort_indices()
    o["qc"]=o.label_valid & o["n.umi"].ge(500) & (np.asarray(X.sum(1)).ravel()>=500)
    return X,o,genes.id.to_numpy(),entries
