import gzip,json,csv,os,math
from itertools import combinations
import numpy as np
from scipy import stats
BASE=r"G:\Gutai 3\RR_Submission_20261117\08_Public_Data_Expansion_20261118\public_data"
OUT=r"G:\Gutai 3\RR_Submission_20261117\RR_Submission_Package_ Revised_20261118\03_Supplementary"
cnt=os.path.join(BASE,"GSE199152_GeneCount.tsv.gz"); mat=os.path.join(BASE,"GSE199152_series_matrix.txt.gz")
titles=[]; samples=[]; diags=[]
with gzip.open(mat,"rt",encoding="utf-8",errors="replace") as f:
 for line in f:
  if line.startswith("!Sample_title\t"): titles=[x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
  elif line.startswith("!Sample_geo_accession\t"): samples=[x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
  elif line.startswith("!Sample_characteristics_ch1\t"):
   vals=[x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
   if vals and vals[0].lower().startswith("diagnosis:"): diags=[v.split(":",1)[1].strip() for v in vals]
assert len(titles)==len(samples)==len(diags)==27
t2d=dict(zip(titles,diags)); t2g=dict(zip(titles,samples))
with gzip.open(cnt,"rt",encoding="utf-8",errors="replace") as f:
 header=f.readline().rstrip("\n").split("\t")
 gcols=[(i,h[:-10]) for i,h in enumerate(header) if h.endswith("_GeneCount")]
 assert len(gcols)==27
 ci=[i for i,_ in gcols]; ct=[t for _,t in gcols]
 genes=[]; rows=[]
 for line in f:
  p=line.rstrip("\n").split("\t")
  if len(p)<len(header): continue
  genes.append(p[1].strip())
  rows.append([float(p[i]) if p[i] else 0.0 for i in ci])
G=np.array(genes); D=np.array(rows,dtype=float)
assert ct==titles
panel={"CXCL":["CXCL9","CXCL10","CXCL11","CXCL8","CXCL12"],"inflammatory":["CCL2","CCL4","CCL5","IL6","TNF","IL1B","IL18","IL12B"],"fibrotic_epithelial":["COL1A1","COL3A1","ACTA2","FN1","MMP7","MMP9","MUC5B","DSP","SFTPC"],"housekeeping":["ACTB","GAPDH","B2M","HPRT1","TBP","RPLP0","PPIA"]}
PANEL=[g for v in panel.values() for g in v]
gidx={g:np.where(G==g)[0] for g in PANEL}; present=[g for g in PANEL if len(gidx[g])>0]
lib=D.sum(axis=0); L=np.log2(D/lib*1e6+1.0)
group=np.array([t2d[t] for t in ct])
def exact_perm(a,b):
 obs=float(a.mean()-b.mean()); pool=np.concatenate([a,b]); n=len(a); diffs=[]
 for c in combinations(range(len(pool)),n):
  cs=set(c); g1=[pool[i] for i in c]; g2=[pool[i] for i in range(len(pool)) if i not in cs]
  diffs.append(np.mean(g1)-np.mean(g2))
 diffs=np.array(diffs); return obs,float((np.abs(diffs)>=abs(obs)-1e-12).mean()),len(diffs)
def bh(ps):
 ps=np.array(ps); order=np.argsort(ps); q=np.empty(len(ps)); prev=1.0
 for rank,i in enumerate(order[::-1],start=1):
  k=len(ps)-rank+1; val=min(prev,ps[i]*len(ps)/k); q[i]=val; prev=val
 return q
contrasts=[("RA_UIP_vs_IPF_UIP","RA-UIP","IPF_UIP"),("RA_UIP_vs_CTL","RA-UIP","CTL"),("IPF_UIP_vs_CTL","IPF_UIP","CTL")]
res={"version":"T2-GSE199152-20261118","dataset":"GSE199152","experiment":"lung biopsy RNA-seq","data_source":"GEO GSE199152; accession https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE199152","design":"prespecified panel; independent biopsy as unit; three contrasts","n_samples":27,"groups":{g:int(sum(group==g)) for g in sorted(set(group))},"preprocessing":{"raw_matrix":"GeneCount.tsv.gz; 23398 gene rows x 27 samples; Chr/GeneID/Start/Stop/CodingLength plus paired GeneCount and RPKM columns","count_source":"GeneCount column only; RPKM not reused","normalization":"CPM = count / sample library sum * 1e6; log2(CPM + 1)","library_sizes_million":[round(float(x)/1e6,3) for x in lib],"library_size_ratio_max_min":round(float(lib.max()/lib.min()),3),"gene_id":"GeneID symbol; duplicate symbols collapsed by summation before panel lookup","missing_panel_genes":[g for g in PANEL if g not in G]},"testing":{"unit":"independent biopsy","panel_definition":panel,"panel_size":len(present),"test":"exact two-sided permutation over all label combinations of absolute mean difference","fdr":"Benjamini-Hochberg within contrast across the prespecified panel","sensitivity":"Welch two-sided t-test reported as sensitivity only, not a separate inferential family","alpha":0.05},"contrasts":{}}
dup={g:np.where(G==g)[0] for g in set(G)}
def get_expr(g):
 idx=dup[g]; return L[idx].sum(axis=0) if len(idx)>1 else L[idx[0]]
for cname,ga,gb in contrasts:
 ia=np.where(group==ga)[0]; ib=np.where(group==gb)[0]; out={}
 for g in present:
  x=get_expr(g); a,b=x[ia],x[ib]; obs,p,nperm=exact_perm(a,b); t,pw=stats.ttest_ind(a,b,equal_var=False)
  out[g]={"mean_groupA":round(float(a.mean()),4),"mean_groupB":round(float(b.mean()),4),"log2diff":round(obs,4),"direction":("up_in_"+ga if obs>0 else "up_in_"+gb),"n_a":len(a),"n_b":len(b),"exact_perm_p":p,"welch_p":float(pw),"n_permutations":nperm}
 q=bh([out[g]["exact_perm_p"] for g in present])
 for g,qq in zip(present,q):
  out[g]["fdr_bh"]=float(qq); out[g]["significant_fdr05"]=bool(qq<0.05)
 res["contrasts"][cname]={"group_a":ga,"group_b":gb,"n_a":len(ia),"n_b":len(ib),"min_attainable_two_sided_p":round(1/math.comb(len(ia)+len(ib),len(ia)),6),"n_genes_tested":len(present),"n_significant_fdr05":sum(out[g]["significant_fdr05"] for g in present),"results":out}
hks={}
for cname,c in res["contrasts"].items():
 ps=[c["results"][g]["exact_perm_p"] for g in panel["housekeeping"] if g in c["results"]]
 hks[cname]={"n_housekeeping":len(ps),"n_p_lt_05":sum(p<0.05 for p in ps),"expected_by_chance":round(0.05*len(ps),2)}
res["housekeeping_negative_control"]=hks
res["claim_boundary"]="Exploratory tissue-level consistency only. The RA-UIP group has n=3; the analysis is not an independent MR replication, not a causal or mediation test, and not evidence of absence. Directional effects are not upgraded to significance unless BH-FDR<0.05. The IPF_UIP_vs_CTL contrast shows housekeeping drift and is hypothesis-generating."
res["reproducibility"]={"script":"04_Reproduction_Code/GSE199152_lung_tissue_validation.py","inputs":["08_Public_Data_Expansion_20261118/public_data/GSE199152_GeneCount.tsv.gz","08_Public_Data_Expansion_20261118/public_data/GSE199152_series_matrix.txt.gz"]}
# write normalized deprecated name for continuity, canonical new name for submission
for fn in ["GSE199152_tissue_validation.json","SupplementaryTableS12_GSE199152_lung_tissue_validation.json"]:
 with open(os.path.join(OUT,fn),"w",encoding="utf-8") as f: json.dump(res,f,indent=1,ensure_ascii=False)
with open(os.path.join(OUT,"SupplementaryTableS12_GSE199152_lung_tissue_validation.tsv"),"w",encoding="utf-8",newline="") as f:
 w=csv.writer(f,delimiter="\t"); w.writerow(["contrast","gene","panel","mean_groupA","mean_groupB","log2diff","direction","n_a","n_b","n_permutations","exact_perm_p","welch_p","fdr_bh","significant_fdr05"])
 pof={g:k for k,v in panel.items() for g in v}
 for cn,c in res["contrasts"].items():
  for g in present:
   v=c["results"][g]; w.writerow([cn,g,pof.get(g,"other"),v["mean_groupA"],v["mean_groupB"],v["log2diff"],v["direction"],v["n_a"],v["n_b"],v["n_permutations"],"%.6g"%v["exact_perm_p"],"%.6g"%v["welch_p"],"%.6g"%v["fdr_bh"],v["significant_fdr05"]])
# methods parameters file
params={"version":res["version"],"generated":"2026-11-18","dataset":"GSE199152","accession_url":res["data_source"],"inputs":{"counts":"GSE199152_GeneCount.tsv.gz","metadata":"GSE199152_series_matrix.txt.gz"},"preprocessing":res["preprocessing"],"testing":res["testing"],"contrasts":[{"name":c[0],"group_a":c[1],"group_b":c[2]} for c in contrasts],"multiple_testing_family":"28 prespecified genes per contrast; separate BH within each contrast; not pooled with MR mediation family","qc":{"library_size_ratio":res["preprocessing"]["library_size_ratio_max_min"],"housekeeping":hks},"outputs":["SupplementaryTableS12_GSE199152_lung_tissue_validation.tsv","SupplementaryTableS12_GSE199152_lung_tissue_validation.json","01_Figures/rr_figures/FigS3_GSE199152_lung_tissue.pdf","01_Figures/rr_figures/FigS3_GSE199152_lung_tissue.png"]}
with open(os.path.join(OUT,"SupplementaryTableS12_analysis_parameters.json"),"w",encoding="utf-8") as f: json.dump(params,f,indent=1,ensure_ascii=False)
print("GROUPS",res["groups"],"RATIO",res["preprocessing"]["library_size_ratio_max_min"],"PANEL",len(present))
for cn,c in res["contrasts"].items(): print(cn,"sig",c["n_significant_fdr05"],"minp",c["min_attainable_two_sided_p"])
print("HK",hks)
