# -*- coding: utf-8 -*-
"""GSE307297 single-cell layer: sample-level robustness.
Independent unit = SAMPLE (Control n=4, CTD_ILD n=3, RA_ILD n=5).
Primary contrast RA_ILD vs Control; CTD_ILD kept as disease-direction control.
Inference is exact sample-label permutation; cell-level p values are descriptive only.
"""
import os, json
from itertools import combinations
import numpy as np, pandas as pd
import h5py

BASE=r"G:\Gutai 3\.review_work\rr_scrna_spatial\scRNA"
H5=os.path.join(BASE,"adata_qc.h5ad")
ANN=os.path.join(BASE,"results","celltype_annotation.tsv")
OUT=os.path.join(BASE,"results")
GENES=["CXCL9","CXCL10","CXCL11"]
FOCUS=["CXCL9","CXCL10","CXCL11","CXCL8","IFNG","CD5","IL12B"]
CELLTYPES=["Myeloid","Epithelial","NK","T_cell","Fibroblast","Endothelial","B_cell","Mast"]

def read_str(g):
    vals=np.asarray(g["values"]); out=[]
    for v in vals:
        out.append(v.decode("utf-8") if isinstance(v,(bytes,np.bytes_)) else str(v))
    return np.asarray(out,dtype=object)
def read_cat(g):
    cats=np.asarray(g["categories"])
    cats=[v.decode("utf-8") if isinstance(v,(bytes,np.bytes_)) else str(v) for v in cats]
    codes=np.asarray(g["codes"])
    return np.asarray([cats[c] if 0<=c<len(cats) else "NA" for c in codes],dtype=object)

ann=pd.read_csv(ANN,sep="\t",index_col=0)
with h5py.File(H5,"r") as f:
    obs_index=read_str(f["obs"]["_index"])
    var_index=read_str(f["var"]["_index"])
    groups=read_cat(f["obs"]["group"])
    samples=read_cat(f["obs"]["sample"])
    indptr=np.asarray(f["X"]["indptr"]).astype(np.int64)
    indices=np.asarray(f["X"]["indices"])
    data=np.asarray(f["X"]["data"]).astype(np.float64)
assert len(obs_index)==len(ann)==192235
assert bool(np.all(obs_index==ann.index.astype(str).values))
assert bool(np.all(samples==ann["sample"].astype(str).values))

pos={g:i for i,g in enumerate(var_index)}
for g in FOCUS:
    if g not in pos: raise RuntimeError("missing gene "+g)

# CSR is row(cell)-major: indptr indexes cells, indices holds gene columns.
# Extract each target gene column by masking indices and mapping positions to rows.
expr={}
for g in FOCUS:
    col=pos[g]
    hit=np.flatnonzero(indices==col)
    rows=np.searchsorted(indptr,hit,side="right")-1
    vals=data[hit]
    s=pd.Series(vals,index=obs_index[rows])
    expr[g]=s.groupby(level=0).sum().reindex(obs_index).fillna(0.0)
    print("gene",g,"nonzero",len(hit))

meta=pd.DataFrame({"sample":samples,"group":groups,
                   "celltype":ann["celltype"].astype(str).values},index=obs_index)
for g in FOCUS: meta[g]=expr[g].values
meta[["sample","group","celltype"]+FOCUS].to_csv(
    os.path.join(OUT,"sample_boost_meta_check.tsv"),sep="\t",float_format="%.6g")

sbg=meta.groupby("group")["sample"].unique().to_dict()
for k,v in sbg.items(): print("group",k,len(v),list(v))
RA=sorted(sbg["RA_ILD"]); CT=sorted(sbg["Control"])

def exact_perm(a,b):
    a=np.asarray(a,float); b=np.asarray(b,float)
    obs=float(a.mean()-b.mean()); pool=np.concatenate([a,b]); n=len(a); N=len(pool)
    diffs=[]
    for idx in combinations(range(N),n):
        ia=np.fromiter(idx,int); ib=np.array([i for i in range(N) if i not in set(idx)])
        diffs.append(pool[ia].mean()-pool[ib].mean())
    diffs=np.asarray(diffs)
    return obs,float(np.mean(np.abs(diffs)>=abs(obs)-1e-12)),len(diffs)
def bh(p):
    p=np.asarray(p,float); n=len(p); o=np.argsort(p); r=p[o]
    adj=r*n/np.arange(1,n+1); adj=np.minimum.accumulate(adj[::-1])[::-1]
    out=np.empty(n); out[o]=np.minimum(adj,1); return out

# 1. sample-level focus DE on log-normalized expression (pseudo-bulk of sample means)
rec=[]
for ct in CELLTYPES:
    sub=meta[meta["celltype"]==ct]
    sm=sub.groupby("sample")[GENES].mean()
    for g in GENES:
        a=sm.loc[sm.index.intersection(RA),g].values
        b=sm.loc[sm.index.intersection(CT),g].values
        if len(a)<3 or len(b)<3: continue
        d,p,np_=exact_perm(a,b)
        rec.append(dict(celltype=ct,gene=g,n_ra=len(a),n_control=len(b),
                        mean_ra=float(a.mean()),mean_control=float(b.mean()),
                        lognorm_diff=d,p_exact=p,n_permutations=np_))
de=pd.DataFrame(rec); de["q_bh_21"]=bh(de.p_exact.values)
de=de.sort_values(["gene","celltype"]).reset_index(drop=True)
de.to_csv(os.path.join(OUT,"scRNA_sample_level_focus_DE.tsv"),sep="\t",index=False,float_format="%.8g")

# 2. sample-level composition
comp=meta.groupby(["sample","celltype"]).size().unstack(fill_value=0).reindex(columns=CELLTYPES,fill_value=0)
comp=comp.div(comp.sum(axis=1),axis=0)
comp["group"]=meta.drop_duplicates("sample").set_index("sample").loc[comp.index,"group"]
comp.to_csv(os.path.join(OUT,"scRNA_sample_level_composition.tsv"),sep="\t",float_format="%.8g")
crec=[]
for ct in CELLTYPES:
    a=comp.loc[comp.group=="RA_ILD",ct].values; b=comp.loc[comp.group=="Control",ct].values
    d,p,np_=exact_perm(a,b)
    from scipy.stats import mannwhitneyu
    try: _,pu=mannwhitneyu(a,b,alternative="two-sided")
    except Exception: pu=float("nan")
    crec.append(dict(celltype=ct,n_ra=len(a),n_control=len(b),mean_ra=float(a.mean()),
                     mean_control=float(b.mean()),diff=d,p_exact_perm=p,
                     p_mannwhitney=float(pu),n_permutations=np_))
cd=pd.DataFrame(crec); cd["q_bh_8"]=bh(cd.p_exact_perm.values)
cd.to_csv(os.path.join(OUT,"scRNA_sample_level_composition_test.tsv"),sep="\t",index=False,float_format="%.8g")

# 3. sample-level ligand detection fraction (CXCL9/10/11) and CXCR3 receptor fraction
recs=[]
for ct in CELLTYPES:
    sub=meta[meta.celltype==ct]
    frac=sub.groupby("sample")[GENES].apply(lambda x:(x>0).mean())
    for g in GENES:
        a=frac.loc[frac.index.intersection(RA),g].values
        b=frac.loc[frac.index.intersection(CT),g].values
        d,p,np_=exact_perm(a,b)
        recs.append(dict(feature=g+"_positive_fraction",celltype=ct,n_ra=len(a),n_control=len(b),
                         mean_ra=float(a.mean()),mean_control=float(b.mean()),diff=d,p_exact=p,n_permutations=np_))
lg=pd.DataFrame(recs); lg["q_bh_24"]=bh(lg.p_exact.values)
lg.to_csv(os.path.join(OUT,"scRNA_sample_level_ligand_robustness.tsv"),sep="\t",index=False,float_format="%.8g")

summary={"generated":"2026-11-22","independent_unit":"sample",
 "groups":{"Control":len(CT),"CTD-ILD":len(sbg["CTD_ILD"]),"RA-ILD":len(RA)},
 "primary_contrast":"RA-ILD vs Control",
 "focus_de":{"tests":len(de),"q05":int((de.q_bh_21<0.05).sum()),"min_p":float(de.p_exact.min()),"min_q":float(de.q_bh_21.min())},
 "composition":{"tests":len(cd),"q05":int((cd.q_bh_8<0.05).sum()),"min_p":float(cd.p_exact_perm.min()),"min_q":float(cd.q_bh_8.min())},
 "ligand":{"tests":len(lg),"q05":int((lg.q_bh_24<0.05).sum()),"min_p":float(lg.p_exact.min()),"min_q":float(lg.q_bh_24.min())},
 "permutation":"exhaustive sample-label enumeration C(9,5)=126",
 "note":"Cell-level tests are descriptive only; inference uses n=5 RA-ILD vs n=4 Control."}
with open(os.path.join(OUT,"scRNA_sample_level_robustness_summary.json"),"w",encoding="utf-8") as f:
    json.dump(summary,f,ensure_ascii=False,indent=2)
print(json.dumps(summary,ensure_ascii=False,indent=2))
print("\nFOCUS:\n",de.to_string(index=False))
print("\nCOMP:\n",cd.to_string(index=False))
print("\nLIG:\n",lg.sort_values("p_exact").head(8).to_string(index=False))
