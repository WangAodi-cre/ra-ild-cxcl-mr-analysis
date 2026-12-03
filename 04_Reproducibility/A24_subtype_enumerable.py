# -*- coding: utf-8 -*-
"""A24 - subtype decomposition (Table 4) recomputed on the deposited enumerable 53-variant set (r2<0.1).
Endpoints: composite ILD, pure IPF, ILD_INSUFFICIENCY, HYPERSPNEUMONI, PNEUMONIA (FinnGen R13).
Emits 04_supplementary/A24_subtype_enumerable.json and Table 4b numbers for the manuscript.
"""
import sys, os, gzip, csv, json, math, pickle
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
from scipy.stats import chi2, norm

SUB = r'G:\Gutai 3\submission'
FGDIR = r'E:\DATA\FinnGen_R13\GWAS'
FILES = {
 'FG_ILD': 'finngen_R13_ILD_ENDPOINTS.gz',
 'FG_IPF': 'finngen_R13_IPF.gz',
 'FG_ILDI': 'finngen_R13_ILD_INSUFFICIENCY.gz',
 'FG_HP': 'finngen_R13_J10_HYPERSPNEUMONI.gz',
 'FG_PNEU': 'finngen_R13_J10_PNEUMONIA.gz',
}
RA_CACHE = os.path.join(SUB,'05_methods_repro','A23_ldaware','scan_cache.pkl')

groups = {}; allrs = set()
with open(os.path.join(SUB,'03_tables','T0b_instrument_sets.tsv')) as f:
    for row in csv.DictReader(f, delimiter='\t'):
        groups.setdefault(row['threshold'], set()).add(row['rsid'])
        allrs.add(row['rsid'])
ids = sorted(groups['r2<0.1'])
print('r2<0.1 variants:', len(ids), flush=True)

with open(RA_CACHE,'rb') as f:
    ra, fg, ipf, uki, ukp = pickle.load(f)
print('RA scan cache loaded:', len(ra), flush=True)

def scan_fg_file(path):
    out = {}
    with gzip.open(path,'rt',encoding='utf-8',errors='replace') as fh:
        for line in fh:
            if line.startswith('#'): continue
            p = line.rstrip('\n').split('\t', 11)
            if len(p) > 9 and p[4] in allrs:
                try: out[p[4]] = {'ref':p[2].upper(),'alt':p[3].upper(),'beta':float(p[8]),'se':float(p[9])}
                except ValueError: pass
    return out

def harm(rs, o):
    x = ra[rs]
    if o['ref'] == x['ref'] and o['alt'] == x['alt']: return o['beta']
    if o['ref'] == x['alt'] and o['alt'] == x['ref']: return -o['beta']
    return None

results = {}
for name, fn in FILES.items():
    if name == 'FG_ILD':
        out = fg
    elif name == 'FG_IPF':
        out = ipf
    else:
        out = scan_fg_file(os.path.join(FGDIR, fn))
        print('scanned', fn, len(out), flush=True)
    bx, by, sey, used = [], [], [], []
    for rs in ids:
        if rs not in ra or rs not in out: continue
        byv = harm(rs, out[rs])
        if byv is None: continue
        bx.append(ra[rs]['beta']); by.append(byv); sey.append(out[rs]['se']); used.append(rs)
    w = 1.0/np.array(sey)**2
    b = float((w*np.array(bx)*np.array(by)).sum()/(w*np.array(bx)**2).sum())
    se = 1.0/math.sqrt(float((w*np.array(bx)**2).sum()))
    q = float((w*(np.array(by)-b*np.array(bx))**2).sum()); df = len(used)-1
    results[name] = {'n_used': len(used), 'beta': b, 'se': se, 'or': math.exp(b),
                     'CI': [math.exp(b-1.96*se), math.exp(b+1.96*se)],
                     'p': float(2*norm.sf(abs(b/se))), 'cochran_q': q, 'q_df': df,
                     'q_p': float(chi2.sf(q, df)), 'variants': used}
    print(name, 'n=%d OR=%.4f (%.3f-%.3f) p=%.2e Qp=%.4f' % (len(used), math.exp(b), math.exp(b-1.96*se), math.exp(b+1.96*se), 2*norm.sf(abs(b/se)), chi2.sf(q,df)), flush=True)

# composite vs pure contrast on THIS set
b1, se1 = results['FG_ILD']['beta'], results['FG_ILD']['se']
b2, se2 = results['FG_IPF']['beta'], results['FG_IPF']['se']
z = (b1-b2)/math.sqrt(se1**2+se2**2)
results['composite_vs_pure'] = {'z': z, 'p': float(2*norm.sf(abs(z)))}
print('composite-vs-pure z=%.3f p=%.4f' % (z, 2*norm.sf(abs(z))), flush=True)

results['meta'] = {'date':'2026-11-13','spec':'enumerable 53-variant r2<0.1','source':'FinnGen R13 endpoints'}
out = os.path.join(SUB,'04_supplementary','A24_subtype_enumerable.json')
with open(out,'w') as f: json.dump(results, f, indent=2)
print('WROTE', out, flush=True)
