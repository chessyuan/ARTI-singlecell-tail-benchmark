"""Compare independently regenerated legacy results against archived results.
Numerical agreement does not establish scientific validity.
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.stats import pearsonr, ttest_rel
from statsmodels.stats.multitest import multipletests

ROOT=Path(__file__).resolve().parents[2]
AUDIT=ROOT/"audit"
WORK=AUDIT/"raw_recalculation"
def csv(name): return pd.read_csv(WORK/"tables"/name)
def js(name): return json.loads((WORK/"results"/name).read_text(encoding="utf-8"))
def dump(name,obj):
    (AUDIT/name).write_text(json.dumps(obj,indent=2,allow_nan=False)+"\n",encoding="utf-8")

# Verify actual dose matching on legacy pairs without changing the legacy metric.
counts=pd.read_csv(AUDIT/"tahoe_reconstructed_sample_counts.csv")
dose=counts[["plate","cell_name","drug","dose"]].drop_duplicates()
assert not dose.duplicated(["plate","cell_name","drug"]).any()
pairs=csv("benchmark/replicate_reproducibility_pairs.csv")
out=[]
for name,g in pairs.groupby("plate_pair",sort=True):
    a,b=name.split("_vs_")
    l=dose[dose.plate==a].drop(columns="plate").rename(columns={"dose":"dose_a"})
    r=dose[dose.plate==b].drop(columns="plate").rename(columns={"dose":"dose_b"})
    j=g.merge(l,on=["cell_name","drug"],how="left",validate="many_to_one").merge(r,on=["cell_name","drug"],how="left",validate="many_to_one")
    assert j[["dose_a","dose_b"]].notna().all().all()
    j["same_dose"]=j.dose_a==j.dose_b
    out.append(j)
pairs=pd.concat(out,ignore_index=True)
pairs.to_csv(AUDIT/"legacy_plate_pair_dose_audit.csv",index=False)
pair_report=[]
for name,g in pairs.groupby("plate_pair",sort=True):
    sub=g[g.same_dose]
    pair_report.append({"plate_pair":name,"old_pairs":len(g),"same_dose_pairs":len(sub),"different_dose_pairs":len(g)-len(sub),
      "old_pearson":float(pearsonr(g.rep1,g.rep2).statistic),
      "same_dose_legacy_metric_pearson":float(pearsonr(sub.rep1,sub.rep2).statistic) if len(sub)>=3 else None})
dump("legacy_plate_pair_dose_audit.json",pair_report)

# Independently repair BH on finite p values; do not silently change old results.
de=csv("astr/ast_de_reaudit_table.csv")
valid=np.isfinite(de.raw_p_value)&de.raw_p_value.between(0,1)
de["recomputed_bh_fdr"]=np.nan
de.loc[valid,"recomputed_bh_fdr"]=multipletests(de.loc[valid,"raw_p_value"],method="fdr_bh")[1]
de.to_csv(AUDIT/"mt2a_de_fdr_reaudit.csv",index=False)
mt=de[de.gene=="MT2A"].iloc[0]
de_report={"tests_total":len(de),"finite_valid_p_values":int(valid.sum()),"mt2a_raw_p":float(mt.raw_p_value),
 "mt2a_bh_fdr":float(mt.recomputed_bh_fdr),"genes_fdr_lt_0_05":int((de.recomputed_bh_fdr<.05).sum()),
 "genes_fdr_lt_0_10":int((de.recomputed_bh_fdr<.1).sum())}
dump("de_fdr_reaudit.json",de_report)

ledger=pd.read_csv(ROOT/"RESULTS_LEDGER.csv")
rows=[]
def add(n,val,status,reason):
    row=ledger[ledger.result_id==f"RES-{n:03}"].iloc[0]
    old=float(row.estimate)
    rows.append({"result_id":row.result_id,"metric":row.metric,"historical_value":old,"recalculated_value":val,
     "numeric_assessment":"BLOCKED_OR_NOT_IDENTIFIABLE" if val is None else ("MATCH_WITH_TOLERANCE" if np.isclose(old,val,atol=0.0001,rtol=.001) else "DIFFERS"),
     "scientific_assessment":status,"reason":reason})
rel=csv("reliability/perturbation_reliability_summary.csv")
hop=rel[(rel.cell_line=="HOP62")&(rel.drug=="Adagrasib")]
add(1,js("reliability/reliability_metrics.json")["global_dmso_noise"],"DESCRIPTIVE_ONLY","Noise floor reproduced; not evidence of efficacy.")
add(2,float(hop.replicate_corr.iloc[0]),"METADATA_CORRECTED","Source dose is 0.05 uM, not 0.5 uM; 121 source cells, not 240.")
add(3,js("rare_state/dmso_null_calibration.json")["mean_well_to_well_drift"]["5.0%"],"DESCRIPTIVE_ONLY","Null calibration does not certify the legacy detection threshold.")
add(4,None,"UNSUPPORTED","Archived 5 uM HOP62 condition is absent. Reconstructed per-plate delta dispersions at 0.05 uM: plate6=2.785, plate14=2.229. No identified calculation supports the archived 3.088.")
down=csv("rare_state/ast_downsampling_sensitivity.csv")
add(5,float(pearsonr(down.delta_disp_full,down.delta_disp_downsampled_30).statistic),"EXPLORATORY","Correlation is not independent biological replication.")
cy=csv("rare_state/ast_cell_cycle_sensitivity.csv")
add(6,float(cy.is_pure_g1_arrest.mean()),"NOT_VALIDATED","Historical phase labels absent; reconstructed marker scores yield 7/183, not 0/183. Does not establish cell-cycle independence.")
add(7,float(mt.log2_fold_change),"NOT_SIGNIFICANT_AFTER_BH",f"Difference in mean log-normalized expression, not validated log2 fold change; corrected finite-p BH FDR={mt.recomputed_bh_fdr:.6g}; only six tail cells.")
null=js("astr/dmso_null_summary.json")
add(8,null['p99_null_delta_dispersion'],"NEGATIVE_CONTROL_FAILED","Null p99 reproduced by rerun; old delta > 0.5 threshold yields 25% false positives.")
add(9,js("astr/downsampling_stability_summary.json")["N30"]["pearson_median"],"EXPLORATORY","Top-decile overlap only 0.2222 (30 cells).")
cc=js("astr/cell_cycle_conditioning_summary.json")
add(10,cc["matched_ast_mean_distance"]-cc["matched_dominant_mean_distance"],"CIRCULAR_SELECTION","Tail defined by distance and tested on distance; not evidence of orthogonal biological state.")
st=js("astr/stress_dissection_summary.json")
add(11,st["excess_dispersion_stress_matched"],"CIRCULAR_SELECTION","Same distance-based selection issue; no independent measured survival.")
add(12,js("astr/average_response_independence.json")["cor_ar1_l2_pearson"],"DESCRIPTIVE_ONLY","Low correlation does not establish biological independence.")
dtp=json.loads((AUDIT/"dtp_input_audit.json").read_text(encoding="utf-8"))
add(13,dtp["qc_pass_cells"],"QC_ONLY","QC count reproduced; true treatment assignment not verified.")
add(14,None,"BLOCKED","No authenticated per-cell sample labels; expression-cluster-to-treatment mapping invalid.")
add(15,None,"BLOCKED","No valid longitudinal DTP reference; prior DTP inference and falsification unsupported.")
comp=js("benchmark/comparator_benchmark_summary.json")
add(16,100*comp["multivariate_model"]["residual_orthogonal_variance_fraction"],"DESCRIPTIVE_ONLY","In-sample unexplained variance is not independent biological variance.")
add(17,js("benchmark/replicate_reproducibility_summary.json")["primary_plate4_vs_plate14"]["pearson_r"],"DOSE_CONFOUNDED","Many legacy plate4 vs plate14 comparisons match drug and line but not dose; see dose audit.")
d=csv("benchmark/dose_response_architecture.csv")
add(18,float(ttest_rel(d.arti_high,d.arti_low).statistic),"DOSE_PLATE_CONFOUNDED","No eligible within-plate paired dose contrast in revised Tahoe analysis.")
sc=csv("benchmark/sciplex2_replicate_pairs.csv")
add(19,float(pearsonr(sc.arti_plate_A,sc.arti_plate_B).statistic),"PARTIAL_EXTERNAL_SUPPORT","Legacy vehicle false-positive fraction 50%; 93 cells have ambiguous well/plate labels. Revised metric uses verified labels only.")
ai=csv("benchmark/aissa_external_benchmark.csv")
add(20,float(pearsonr(ai.arti,ai.c0_pseudobulk_l2).statistic),"PSEUDOREPLICATION","72 h PC9 xenograft; 15 partitions of three treatment samples are not 15 independent replicates.")
v=csv("benchmark/variance_partitioning_report.csv")
add(21,float(v.loc[v.source=="C(drug)","pct_variance"].iloc[0]),"DESCRIPTIVE_ONLY","Legacy ANOVA does not identify independent causal effects.")
pd.DataFrame(rows).to_csv(AUDIT/"ledger_recalculation.csv",index=False)
assert len(rows)==len(ledger)==21

# Inventory every historical data table; never claim an ungenerated table was reproduced.
inventory=[]
for p in sorted((ROOT/"tables").rglob("*.csv")):
    relpath=p.relative_to(ROOT)
    original=pd.read_csv(p)
    q=WORK/relpath
    entry={"path":relpath.as_posix(),"archived_rows":len(original),"recalculated_rows":None,"status":"NOT_REGENERATED"}
    if q.exists():
        rec=pd.read_csv(q)
        entry["recalculated_rows"]=len(rec)
        if original.equals(rec):
            entry["status"]="EXACT_PARSED_MATCH"
        elif list(original.columns)==list(rec.columns) and original.shape==rec.shape:
            try:
                pd.testing.assert_frame_equal(original,rec,check_dtype=False,rtol=.001,atol=.0001)
                entry["status"]="MATCH_WITH_TOLERANCE"
            except AssertionError:
                entry["status"]="DIFFERENT_VALUES_OR_ORDER"
        else:
            entry["status"]="DIFFERENT_SCHEMA_OR_ROWS"
    inventory.append(entry)
inv=pd.DataFrame(inventory)
inv.to_csv(AUDIT/"legacy_table_inventory.csv",index=False)
print("LEDGER",pd.DataFrame(rows)[["result_id","historical_value","recalculated_value","numeric_assessment","scientific_assessment"]].to_string(index=False))
print("TABLES",inv.status.value_counts().to_dict())
print("DOSE",json.dumps(pair_report))
print("DE",json.dumps(de_report))
