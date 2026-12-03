import gzip, os, json, csv, math
from itertools import combinations
import numpy as np
from scipy import stats
W=r"G:\Gutai 3\.review_work\rr_integrated_analysis"
RAW=os.path.join(W,"raw"); PROC=os.path.join(W,"processed"); RES=os.path.join(W,"results")
path=os.path.join(PROC,"GCST90935581.tsv")
meta=os.path.join(RAW,"GCST90935581.tsv.gz-meta.yaml")
sv=[]; nbad=0
with open(path,encoding='utf8',errors='replace') as f:
    h=f.readline().rstrip('\n').split('\t')
    idx={x:i for i,x in enumerate(h)}
    for line in f:
        p=line.rstrip('\n').split('\t')
        if len(p)<len(h): continue
        try:
            chrom=p[idx['chromosome']]; start=int(p[idx['base_pair_start']]); end=int(p[idx['base_pair_end']]); pv=float(p[idx['p_value']]); orv=float(p[idx['odds_ratio']]); svtype=p[idx['sv_type']]
        except Exception: nbad+=1; continue
        if chrom!='4': continue
        sv.append((start,end,pv,orv,svtype))
sv.sort()
print('total chr4 SV rows',len(sv),'bad',nbad,'minmax',sv[0][:2],sv[-1][:2])
# prespecified cis windows around lead cis-pQTL variants from existing manuscript, ±100 kb and ±500 kb
leads={'CXCL10_rs143799975':75885862,'CXCL11_rs35170645':76043803}
def summarize(window):
    out={}
    for name,pos in leads.items():
        lo,hi=pos-window,pos+window
        rows=[x for x in sv if x[1]>=lo and x[0]<=hi]
        valid=[x for x in rows if math.isfinite(x[2]) and 0<=x[2]<=1]
        sig=[x for x in valid if x[2]<5e-8]
        sugg=[x for x in valid if x[2]<1e-5]
        out[name]={'window':[lo,hi],'n_sv_overlapping':len(rows),'n_valid_p':len(valid),'n_p_lt_5e8':len(sig),'n_p_lt_1e5':len(sugg),'min_p':min([x[2] for x in valid],default=None),'min_p_sv':min(valid,key=lambda x:x[2])[:5] if valid else None,'median_p':float(np.median([x[2] for x in valid])) if valid else None}
    return out
res={'dataset':'GCST90935581','trait':'Rheumatoid lung disease Site unspecified (structural variant analysis)','accession':'https://www.ebi.ac.uk/gwas/studies/GCST90935581','sample_size':442634,'ancestry':'European','genome_assembly':'GRCh38','coordinate_system':'1-based','data_file':'GCST90935581.tsv.gz','md5':'118737af04dfe4c5e68e02832f5fe5df','analysis_software':'PEACOK','units':'structural-variant intervals; not rsIDs','limitation':'No rsID, alleles, EAF, beta or SE; no standard harmonization or Wald ratio MR. Signal overlap only; endpoint-expansion sensitivity.','lead_pqtl':leads,'windows':{'100kb':summarize(100000),'500kb':summarize(500000)}}
with open(os.path.join(RES,'RA_ILD_GWAS_SV_cis_signal.json'),'w',encoding='utf8') as f: json.dump(res,f,indent=1,ensure_ascii=False)
with open(os.path.join(RES,'RA_ILD_GWAS_SV_cis_signal.tsv'),'w',encoding='utf8',newline='') as f:
    w=csv.writer(f,delimiter='\t'); w.writerow(['window','lead','n_sv_overlapping','n_valid_p','n_p_lt_5e8','n_p_lt_1e5','min_p','median_p'])
    for wn,vals in res['windows'].items():
        for lead,v in vals.items(): w.writerow([wn,lead,v['n_sv_overlapping'],v['n_valid_p'],v['n_p_lt_5e8'],v['n_p_lt_1e5'],v['min_p'],v['median_p']])
print(json.dumps(res['windows'],indent=1)[:4000])
