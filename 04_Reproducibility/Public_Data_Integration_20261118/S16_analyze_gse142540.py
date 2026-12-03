import tarfile, gzip, io, os, json, csv, math
from itertools import combinations
import numpy as np
from scipy import stats
W=r"G:\Gutai 3\.review_work\rr_integrated_analysis"; RAW=os.path.join(W,'raw'); RES=os.path.join(W,'results')
tar=os.path.join(RAW,'GSE142540_RAW.tar')
groups={'GSM4231647':'RA_ILD','GSM4231648':'RA_ILD','GSM4231649':'RA_ILD','GSM4231650':'DI_ILD','GSM4231651':'IIM_ILD','GSM4231652':'IIM_ILD','GSM4231653':'DI_ILD','GSM4231654':'IIM_ILD','GSM4231655':'IIM_ILD','GSM4231656':'DI_ILD','GSM4231657':'DI_ILD','GSM4231658':'IIM_ILD','GSM4231659':'RA_ILD','GSM4231660':'DI_ILD','GSM4231661':'RA_ILD','GSM4231662':'IIM_ILD'}
mat={}; genes=None; meta_row_count=0
with tarfile.open(tar) as t:
    for m in t.getmembers():
        gsm=m.name.split('_')[0]
        f=t.extractfile(m)
        with gzip.open(f,'rt',encoding='utf8',errors='replace') as fh:
            d={}; count_col=None
            for line in fh:
                if line.startswith('#'): continue
                p=line.rstrip('\n').split('\t')
                if len(p)<7: continue
                if p[0]=='Geneid':
                    count_col=next(i for i,x in enumerate(p) if x.endswith('_combined') and i>=6)
                    continue
                if count_col is None or count_col>=len(p): continue
                try: d[p[0]]=float(p[count_col])
                except: pass
            if genes is None: genes=sorted(d); meta_row_count=len(genes)
            elif set(genes)!=set(d): raise RuntimeError('gene sets differ in '+gsm)
            mat[gsm]=d
G=np.array(genes); samples=sorted(groups)
D=np.array([[mat[s][g] for g in genes] for s in samples],float).T
lib=D.sum(axis=0); L=np.log2(D/lib*1e6+1.0)
lab=np.array([groups[s] for s in samples])
print('matrix',D.shape,'genes per sample',meta_row_count,'groups',{g:int((lab==g).sum()) for g in set(lab)},'lib ratio',round(float(lib.max()/lib.min()),2))
gi={g:i for i,g in enumerate(G)}
def get(g): return L[gi[g]] if g in gi else None
def module(gl):
    xs=[]
    for g in gl:
        x=get(g)
        if x is not None:
            sd=x.std(ddof=1)
            if sd==0: continue
            xs.append((x-x.mean())/sd)
    return np.mean(xs,axis=0) if xs else None
modules={'chemokine_CXCL9_10_11':['CXCL9','CXCL10','CXCL11'],'ifng_core':['GBP1','GBP2','GBP4','GBP5','IDO1','IRF1','STAT1','TAP1','ICAM1','SOCS1','FCGR1A'],'typeI_ifn':['IRF7','ISG15','MX1','OAS1','IFI44L'],'tcell_exhaustion':['LAG3','HAVCR2','TOX','GZMB','CD274'],'inflam':['CXCL8','IL6','TNF','CCL5','CXCL13']}
def perm_p(a,b):
    obs=float(a.mean()-b.mean()); pool=np.concatenate([a,b]); n=len(a); diffs=[]
    for c in combinations(range(len(pool)),n):
        cs=set(c); diffs.append(float(np.mean(pool[list(c)])-np.mean([pool[i] for i in range(len(pool)) if i not in cs])))
    diffs=np.array(diffs); return obs,float((np.abs(diffs)>=abs(obs)-1e-12).mean()),len(diffs)
ra=np.where(lab=='RA_ILD')[0]; other=np.where(lab!='RA_ILD')[0]
out={}
for name,gl in modules.items():
    x=module(gl)
    if x is None: continue
    obs,p,n=perm_p(x[ra],x[other]); out[name]={'log2diff_z':round(obs,4),'exact_perm_p':round(p,6),'n_perm':n,'genes_found':[g for g in gl if g in gi]}
chem=module(modules['chemokine_CXCL9_10_11']); ifn=module(modules['ifng_core'])
co={'chemokine_vs_IFNG_core':{'rho':round(float(stats.spearmanr(chem,ifn).statistic),4),'p':round(float(stats.spearmanr(chem,ifn).pvalue),6)}}
for g in ['CXCL9','CXCL10','CXCL11','CXCR3']:
    x=get(g)
    if x is not None:
        r=stats.spearmanr(x,ifn); co['IFNG_core_vs_'+g]={'rho':round(float(r.statistic),4),'p':round(float(r.pvalue),6)}
res={'dataset':'GSE142540','tissue':'BALF alveolar macrophages','n':16,'groups':{g:int((lab==g).sum()) for g in set(lab)},'contrast':'RA-ILD (n=5) vs other-ILD (n=11: DI-ILD 5 + IIM-ILD 6)','unit':'independent subject','normalization':'CPM log2(x+1) from featureCounts HISAT2 gene counts','module_test':'exact two-sided permutation over C(16,5)=4368 splits','coexpression':'Spearman rho across 16 subjects','modules':out,'coexpression':co,'claim_boundary':'Exploratory module identity/coexpression only; n=5 RA-ILD; not a causal or mediation test.'}
with open(os.path.join(RES,'GSE142540_BALF_reanalysis.json'),'w',encoding='utf8') as f: json.dump(res,f,indent=1,ensure_ascii=False)
print('MODULES',json.dumps(out,indent=1)); print('COEXPR',json.dumps(co,indent=1))
