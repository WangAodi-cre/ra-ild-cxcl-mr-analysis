import gzip, os, json, csv, math
import numpy as np
from scipy import stats
W=r"G:\Gutai 3\.review_work\rr_integrated_analysis"; PROC=os.path.join(W,"processed"); RES=os.path.join(W,"results")
path=os.path.join(PROC,"GSE244596_gene-name.txt")
with open(path,encoding='utf8',errors='replace') as f:
    header=f.readline().rstrip('\n').split('\t')
    samples=header[1:]
    genes=[]; rows=[]
    for line in f:
        p=line.rstrip('\n').split('\t')
        if len(p)<len(header): continue
        try: vals=[float(x) if x!='' else 0.0 for x in p[1:]]
        except: continue
        genes.append(p[0].strip()); rows.append(vals)
G=np.array(genes); D=np.array(rows,float)
print('GSE244596 matrix',D.shape,'samples',samples,'lib sizes',D.sum(axis=0).astype(int))
lib=D.sum(axis=0); L=np.log2(D/lib*1e6+1.0)
ra=np.array([i for i,s in enumerate(samples) if s.startswith('RA-ILD')]); ctrl=np.array([i for i,s in enumerate(samples) if s.startswith('RA-nonILD')])
print('groups',len(ra),len(ctrl))
panel=['CXCL9','CXCL10','CXCL11','CXCL8','CCL5','ACTB','GAPDH','RPLP0','TBP','HPRT1','B2M','PPIA']
def get(g):
    ix=np.where(G==g)[0]
    return L[ix].sum(axis=0) if len(ix)>1 else (L[ix[0]] if len(ix)==1 else None)
from itertools import combinations
def perm_p(a,b):
    obs=float(a.mean()-b.mean()); pool=np.concatenate([a,b]); n=len(a); diffs=[]
    for c in combinations(range(len(pool)),n):
        cs=set(c); diffs.append(np.mean(pool[list(c)])-np.mean([pool[i] for i in range(len(pool)) if i not in cs]))
    diffs=np.array(diffs); return obs,float((np.abs(diffs)>=abs(obs)-1e-12).mean()),len(diffs)
def bh(ps):
    ps=np.array(ps); order=np.argsort(ps); q=np.empty(len(ps)); prev=1.0
    for rank,i in enumerate(order[::-1],1):
        k=len(ps)-rank+1; v=min(prev,ps[i]*len(ps)/k); q[i]=v; prev=v
    return q
out={}
for g in panel:
    x=get(g)
    if x is None: continue
    obs,p,n=perm_p(x[ra],x[ctrl]); t,pw=stats.ttest_ind(x[ra],x[ctrl],equal_var=False)
    out[g]={'mean_ra_ild':float(x[ra].mean()),'mean_ra_nonild':float(x[ctrl].mean()),'log2diff':obs,'exact_perm_p':p,'welch_p':float(pw),'n_permutations':n}
q=bh([out[g]['exact_perm_p'] for g in out])
for g,qq in zip(out,q): out[g]['fdr_bh']=float(qq)
res={'dataset':'GSE244596','trait':'RA-ILD vs RA-nonILD peripheral blood','n_ra_ild':len(ra),'n_ra_nonild':len(ctrl),'normalization':'CPM log2(x+1) from supplied gene-name count matrix','unit':'independent subject','testing':'exact two-sided permutation over all 252 5-vs-5 splits','fdr':'BH across 12 genes listed here','results':out,'min_attainable_two_sided_p':1/252}
with open(os.path.join(RES,'GSE244596_blood_expression_reanalysis.json'),'w',encoding='utf8') as f: json.dump(res,f,indent=1,ensure_ascii=False)
with open(os.path.join(RES,'GSE244596_blood_expression_reanalysis.tsv'),'w',encoding='utf8',newline='') as f:
    w=csv.writer(f,delimiter='\t'); w.writerow(['gene','mean_ra_ild','mean_ra_nonild','log2diff','exact_perm_p','welch_p','fdr_bh','n_permutations'])
    for g,v in out.items(): w.writerow([g,v['mean_ra_ild'],v['mean_ra_nonild'],v['log2diff'],v['exact_perm_p'],v['welch_p'],v['fdr_bh'],v['n_permutations']])
print(json.dumps({'samples':samples,'groups':[len(ra),len(ctrl)],'results':out},indent=1)[:8000])
