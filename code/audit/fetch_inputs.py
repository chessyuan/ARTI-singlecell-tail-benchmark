"""Retrieve the recorded public inputs, validate hashes, and record provenance.

This script does not infer the missing historical Tahoe sample selection.
It deliberately refuses to accept a downloaded file that fails its recorded
checksum. Data downloads stay local and must not be committed.
"""
import argparse
import concurrent.futures as cf
import csv
import hashlib
import json
import os
from pathlib import Path
import time
import requests

ROOT = Path(__file__).resolve().parents[2]
HF_REV = "349e2a55f5538a3e73b32a06c6bdd8e9e87011e8"
HF = f"https://huggingface.co/datasets/tahoebio/Tahoe-100M/resolve/{HF_REV}/"
GEO = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE275nnn/GSE275199/suppl/"
SCIPLEX = "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM4150nnn/GSM4150377/suppl/"
ZENODO = "https://zenodo.org/api/records/7041849/files/"
MANIFEST = ROOT / "DATA_MANIFEST.csv"

def sha256(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda: f.read(8*1024*1024), b""):
            h.update(b)
    return h.hexdigest()

def md5(path):
    h = hashlib.md5()
    with path.open("rb") as f:
        for b in iter(lambda: f.read(8*1024*1024), b""):
            h.update(b)
    return h.hexdigest()

def build_jobs():
    jobs = []
    with MANIFEST.open(encoding="utf-8-sig", newline="") as f:
        for row in csv.DictReader(f):
            fid = row["file_id"]
            path = row["path"].replace("\\", "/")
            if fid.startswith("shard_"):
                source = HF + f"data/train-{fid.split('_')[1]}-of-03388.parquet"
            elif fid == "de_sample":
                source = HF + "metadata/pseudobulk_differential_expression/train-00000-of-01026.parquet"
            elif fid.endswith("_metadata"):
                source = HF + f"metadata/{fid}.parquet"
            elif fid.startswith("gse275199_raw_"):
                source = GEO + Path(path).name
            else:
                continue
            jobs.append(dict(id=fid,path=path,url=source,
                expected_size=int(row["size_bytes"]),expected_sha256=row["sha256"]))
    # Source-defined original GEO inputs for SciPlex2. Their historical hashes
    # are not present in the old manifest: compute new hashes and do not imply
    # that these exact files were used in the original analysis.
    for name in [
        "GSM4150377_sciPlex2_A549_Transcription_Modulators_UMI.count.matrix.gz",
        "GSM4150377_sciPlex2_A549_Transcription_Modulators_cell.annotations.txt.gz",
        "GSM4150377_sciPlex2_A549_Transcription_Modulators_gene.annotations.txt.gz",
        "GSM4150377_sciPlex2_pData.txt.gz",
        "GSM4150377_sciPlex2_hashSampleSheet.txt.gz",
    ]:
        jobs.append(dict(id=name,path=f"data_raw/external_acute/sciplex2/{name}",
            url=SCIPLEX+name))
    jobs.append(dict(id="aissa_scperturb",path="data_raw/external_acute/AissaBenevolenskaya2021.h5ad",
        url=ZENODO+"AissaBenevolenskaya2021.h5ad/content",
        expected_size=45919115,expected_md5="c1ee47cc82052c1eed78f3a2e3eea30c"))
    return jobs

def check(path, job):
    size = path.stat().st_size
    sha = sha256(path)
    if job.get("expected_size") is not None and size != job["expected_size"]:
        raise ValueError(f"size {size} != expected {job['expected_size']}")
    if job.get("expected_sha256") and sha != job["expected_sha256"]:
        raise ValueError(f"SHA256 {sha} != expected {job['expected_sha256']}")
    if job.get("expected_md5") and md5(path) != job["expected_md5"]:
        raise ValueError("MD5 mismatch")
    return dict(size_bytes=size,sha256=sha)

def fetch(job):
    dest = ROOT / job["path"]
    dest.parent.mkdir(parents=True,exist_ok=True)
    part = dest.with_name(dest.name+".part")
    if dest.exists():
        try:
            v=check(dest,job)
            return dict(**job,**v,status="verified" if job.get("expected_sha256") or job.get("expected_md5") else "downloaded_new_hash")
        except Exception as e:
            print(f"EXISTING INPUT REJECTED (preserved): {dest}: {e}",flush=True)
            return dict(**job,status="failed",reason=str(e))
    for attempt in range(1,4):
        try:
            if dest.is_file():
                v=check(dest,job)
            else:
                with requests.get(job["url"],stream=True,timeout=(20,90)) as r:
                    r.raise_for_status()
                    with part.open("wb") as f:
                        for chunk in r.iter_content(chunk_size=1024*1024):
                            if chunk:
                                f.write(chunk)
                v=check(part,job)
                os.replace(part,dest)
            print(f"PASS {job['id']} ({v['size_bytes']:,} bytes)",flush=True)
            return dict(**job,**v,status="verified" if job.get("expected_sha256") or job.get("expected_md5") else "downloaded_new_hash")
        except Exception as e:
            print(f"RETRY {job['id']} {attempt}/3: {e}",flush=True)
            if part.exists():
                part.unlink()
            if attempt<3:
                time.sleep(2*attempt)
    return dict(**job,status="failed")

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--workers",type=int,default=5)
    args=ap.parse_args()
    jobs=build_jobs()
    print(f"Fetching {len(jobs)} public files; pinned Tahoe revision {HF_REV}",flush=True)
    out=[]
    with cf.ThreadPoolExecutor(max_workers=args.workers) as ex:
        fs=[ex.submit(fetch,j) for j in jobs]
        for f in cf.as_completed(fs):
            out.append(f.result())
    out.sort(key=lambda j:j["id"])
    report=ROOT/"audit"/"input_download_report.json"
    report.parent.mkdir(exist_ok=True)
    report.write_text(json.dumps(out,indent=2,ensure_ascii=False)+"\n",encoding="utf-8")
    failures=[x["id"] for x in out if x["status"]=="failed"]
    print(f"SUMMARY: {len(out)-len(failures)}/{len(out)} inputs retrieved; failures={failures}",flush=True)
    raise SystemExit(1 if failures else 0)

if __name__=="__main__":
    main()
