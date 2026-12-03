import os, sys, gzip, json
sys.stdout.reconfigure(encoding="utf-8")
import numpy as np, pandas as pd
W=r"G:\Gutai 3\coloc_work"
base=r"H:\bioinformatics\SMR\SMR\30.SMR\GTEx_Analysis_v11_eQTL\GTEx_Analysis_v11_eQTL"
TIS=["Lung","Whole_Blood","Skin_Sun_Exposed_Lower_leg","Skin_Not_Sun_Exposed_Suprapubic",
     "Cells_Cultured_fibroblasts","Artery_Aorta","Adipose_Subcutaneous","Nerve_Tibial",
     "Minor_Salivary_Gland","Spleen","Kidney_Cortex","Liver"]
GEN={"MUC5B":"ENSG00000117983","MUC5AC":"ENSG00000215182","DOCK2":"ENSG00000134516",
     "GMEB2":"ENSG00000101216","DSP":"ENSG00000096696","TERT":"ENSG00000164362"}
rows=[]
for t in TIS:
    p=os.path.join(base,f"{t}.v11.eGenes.txt.gz")
    if not os.path.exists(p): continue
    df=pd.read_csv(p,sep="\t",
        usecols=["gene_id","gene_name","variant_id","rs_id_dbSNP157_GRCh38p14","chr","variant_pos","ref","alt","pval_nominal","slope","slope_se","af","ma_samples"])
    df["c"]=df["chr"].astype(str).str.replace("chr","",regex=False)
    for g in GEN:
        m=df[df.gene_name==g]
        if not len(m): continue
        m=m.copy(); m["gene"]=g; m["tissue"]=t
        rows.append(m[["gene","tissue","c","variant_pos","ref","alt","variant_id","rs_id_dbSNP157_GRCh38p14","pval_nominal","slope","slope_se","af","ma_samples"]])
out=pd.concat(rows)
out=out.rename(columns={"c":"chrom","variant_pos":"pos","rs_id_dbSNP157_GRCh38p14":"rsid"})
out["rsid"]=out["rsid"].fillna(out["variant_id"])
out.to_csv(os.path.join(W,"gtex_egtl_clean.tsv"),sep="\t",index=False)
print("rows",len(out))
gws=out[out.pval_nominal<5e-8]
print("GWS rows",len(gws))
print(gws.groupby(["gene","tissue"]).agg(n=("rsid","size"),vars=("rsid","nunique")).to_string())
def load_fg(path):
    d={}
    with gzip.open(path,"rt") as fh:
        fh.readline()
        for line in fh:
            v=line.rstrip("\n").split("\t")
            try: d[v[4]]=dict(ref=v[2],alt=v[3],beta=float(v[8]),se=float(v[9]),af=float(v[10]),p=float(v[6]))
            except: pass
    return d
FG_ILD=load_fg(r"E:\DATA\FinnGen_R13\GWAS\finngen_R13_ILD_ENDPOINTS.gz")
FG_RA=load_fg(r"E:\DATA\FinnGen_R13\GWAS\finngen_R13_M13_RHEUMA.gz")
UKB=json.load(open(os.path.join(W,"ukb_ild_gws.json")))
g=out[(out.tissue=="Lung")&(out.pval_nominal<5e-8)]
print(f"\nLung GWS eQTL variants: {g.rsid.nunique()} unique")
print(f"  present in FinnGen ILD: {sum(1 for s in set(g.rsid) if s in FG_ILD)}")
print(f"  present in FinnGen RA : {sum(1 for s in set(g.rsid) if s in FG_RA)}")
print(f"  present in UKB-ILD GWS: {sum(1 for s in set(g.rsid) if s in UKB)}")
for s in sorted(set(g.rsid)):
    inl = s in FG_ILD; inu = s in UKB
    print(f"    {s:<16} FG_ILD={'Y' if inl else 'n'} UKB={'Y' if inu else 'n'}")