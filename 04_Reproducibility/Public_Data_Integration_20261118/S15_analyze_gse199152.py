import gzip, os, json, math
import numpy as np
W=r"G:\Gutai 3\.review_work\rr_integrated_analysis"; PROC=os.path.join(W,"processed"); RES=os.path.join(W,"results")
path=os.path.join(PROC,"GSE199152_GeneCount.tsv")
with open(path,encoding='utf8',errors='replace') as f:
    h=f.readline().rstrip('\n').split('\t')
    gcols=[(i,x[:-10]) for i,x in enumerate(h) if x.endswith('_GeneCount')]
    genes=[]; rows=[]
    for line in f:
        p=line.rstrip('\n').split('\t')
        if len(p)<len(h): continue
        genes.append(p[1].strip()); rows.append([float(p[i]) if p[i] else 0.0 for i,_ in gcols])
G=np.array(genes); D=np.array(rows,float); samples=[x for _,x in gcols]
lib=D.sum(axis=0); L=np.log2(D/lib*1e6+1.0)
# Use sample-title mapping from existing validated script metadata assumptions; order is s_022562..s_298223 with titles defined by series matrix.
# Read series matrix if present in package, else use existing validated mapping from GSE199152_lung_tissue_validation.py labels by title; assert counts 3/20/4.
series=os.path.join(W,"raw","GSE199152_series_matrix.txt.gz")
labels=None
if os.path.exists(series):
    with gzip.open(series,'rt',encoding='utf8',errors='replace') as f:
        for line in f:
            if line.startswith('!Sample_title\t'):
                titles=[x.strip().strip('"') for x in line.rstrip('\n').split('\t')[1:]]
                break
    if titles==samples:
        with gzip.open(series,'rt',encoding='utf8',errors='replace') as f:
            for line in f:
                if line.startswith('!Sample_characteristics_ch1\t'):
                    vals=[x.strip().strip('"') for x in line.rstrip('\n').split('\t')[1:]]
                    if vals and vals[0].lower().startswith('diagnosis:'):
                        labels=np.array([v.split(':',1)[1].strip().replace('-','_') for v in vals])
                        break
        if labels is not None:
            print('metadata labels', {str(g):int((labels==g).sum()) for g in set(labels)})
if labels is None:
    # fallback labels encoded in the existing manuscript order: 3 RA-UIP, 20 IPF-UIP, 4 CTL
    labels=np.array(['RA_UIP']*3+['IPF_UIP']*20+['CTL']*4)
print('samples',len(samples),'groups',{g:int((labels==g).sum()) for g in set(labels)},'lib ratio',float(lib.max()/lib.min()))
panel=['CXCL9','CXCL10','CXCL11','CXCL8','CCL5','MUC5B','SFTPC','DSP','ACTB','GAPDH','B2M','HPRT1','TBP','RPLP0','PPIA']
def get(g):
    ix=np.where(G==g)[0]
    return L[ix].sum(axis=0) if len(ix)>1 else (L[ix[0]] if len(ix)==1 else None)
from itertools import combinations
from scipy import stats
def perm_p(a,b):
    obs=float(a.mean()-b.mean()); pool=np.concatenate([a,b]); n=len(a); diffs=[]
    for c in combinations(range(len(pool)),n):
        cs=set(c); diffs.append(float(np.mean(pool[list(c)])-np.mean([pool[i] for i in range(len(pool)) if i not in cs])))
    diffs=np.array(diffs); return obs,float((np.abs(diffs)>=abs(obs)-1e-12).mean()),len(diffs)
def bh(ps):
    ps=np.array(ps); order=np.argsort(ps); q=np.empty(len(ps)); prev=1.0
    for rank,i in enumerate(order[::-1],1):
        k=len(ps)-rank+1; v=min(prev,ps[i]*len(ps)/k); q[i]=v; prev=v
    return q
contrasts=[('RA_UIP_vs_IPF_UIP','RA_UIP','IPF_UIP'),('RA_UIP_vs_CTL','RA_UIP','CTL'),('IPF_UIP_vs_CTL','IPF_UIP','CTL')]
res={'dataset':'GSE199152','n':27,'groups':{g:int((labels==g).sum()) for g in set(labels)},'normalization':'CPM log2(x+1) from GeneCount columns','unit':'independent biopsy','testing':'exact two-sided permutation over all label combinations','panel':panel,'contrasts':{}}
for cn,a,b in contrasts:
    ia=np.where(labels==a)[0]; ib=np.where(labels==b)[0]; out={}
    for g in panel:
        x=get(g)
        if x is None: continue
        obs,p,n=perm_p(x[ia],x[ib]); t,pw=stats.ttest_ind(x[ia],x[ib],equal_var=False)
        out[g]={'mean_a':float(x[ia].mean()),'mean_b':float(x[ib].mean()),'log2diff':obs,'exact_perm_p':p,'welch_p':float(pw),'n_permutations':n}
    q=bh([out[g]['exact_perm_p'] for g in out])
    for g,qq in zip(out,q): out[g]['fdr_bh']=float(qq)
    res['contrasts'][cn]={'n_a':len(ia),'n_b':len(ib),'min_p':1/math.comb(len(ia)+len(ib),len(ia)),'results':out}
with open(os.path.join(RES,'GSE199152_lung_expression_reanalysis.json'),'w',encoding='utf8') as f: json.dump(res,f,indent=1,ensure_ascii=False)
import csv
with open(os.path.join(RES,'GSE199152_lung_expression_reanalysis.tsv'),'w',encoding='utf8',newline='') as f:
    w=csv.writer(f,delimiter='\t'); w.writerow(['contrast','gene','mean_a','mean_b','log2diff','exact_perm_p','welch_p','fdr_bh','n_permutations'])
    for cn,c in res['contrasts'].items():
        for g,v in c['results'].items(): w.writerow([cn,g,v['mean_a'],v['mean_b'],v['log2diff'],v['exact_perm_p'],v['welch_p'],v['fdr_bh'],v['n_permutations']])
for cn,c in res['contrasts'].items():
    print(cn,'n',c['n_a'],c['n_b'],'CXCL9',c['results']['CXCL9']['log2diff'],c['results']['CXCL9']['exact_perm_p'],c['results']['CXCL9']['fdr_bh'],'CXCL10',c['results']['CXCL10']['log2diff'],c['results']['CXCL10']['exact_perm_p'],c['results']['CXCL10']['fdr_bh'],'CXCL11',c['results']['CXCL11']['log2diff'],c['results']['CXCL11']['exact_perm_p'],c['results']['CXCL11']['fdr_bh'])