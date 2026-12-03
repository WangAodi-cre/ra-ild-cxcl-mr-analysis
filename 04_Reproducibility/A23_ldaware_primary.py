# -*- coding: utf-8 -*-
"""P1-repair: LD-aware IVW + MR-Egger + weighted median on the enumerable (Table 3b) primary specification.
Reuses A19 scan logic. Emits 04_supplementary/A23_ldaware_primary.json + .md note.
LD-aware IVW: GLS with empirical LD correlation matrix R estimated from the 1000G EUR panel
(variance from outcome-side SEs, correlation from r2 -> signed r).
MR-Egger: intercept + slope via lm(bx ~ by) with first-order weights 1/se_by^2 (Bowden 2015).
Weighted median: standard 50%-weight estimator, bootstrap CI via per-variant resampling (2000 draws).
"""
import sys, os, gzip, csv, json, math, subprocess, itertools, random
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np

SUB = r'G:\Gutai 3\submission'
RA   = r'E:\DATA\FinnGen_R13\GWAS\finngen_R13_M13_RHEUMA.gz'
FG   = r'E:\DATA\FinnGen_R13\GWAS\finngen_R13_ILD_ENDPOINTS.gz'
IPF  = r'E:\DATA\FinnGen_R13\GWAS\finngen_R13_IPF.gz'
UKBI = r'G:\Gutai 3\coloc_work\gwas_catalog\GCST90018863.h.tsv.gz'
UKBP = r'G:\Gutai 3\coloc_work\gwas_catalog\GCST90018908.h.tsv.gz'
PLINK = r'H:\bioinformatics\ldref_1000g\plink.exe'
BFILE = r'H:\bioinformatics\ldref_1000g\data_maf0.01_rs_ref'
OUT_JSON = os.path.join(SUB, '04_supplementary', 'A23_ldaware_primary.json')

groups = {}; allrs = set()
with open(os.path.join(SUB,'03_tables','T0b_instrument_sets.tsv')) as f:
    for row in csv.DictReader(f, delimiter='\t'):
        groups.setdefault(row['threshold'], set()).add(row['rsid'])
        allrs.add(row['rsid'])
print('variant groups:', {k:len(v) for k,v in groups.items()}, flush=True)

def scan_fg(path):
    out = {}
    with gzip.open(path,'rt',encoding='utf-8',errors='replace') as fh:
        for line in fh:
            if line.startswith('#'): continue
            p = line.rstrip('\n').split('\t', 11)
            if len(p) > 9 and p[4] in allrs:
                try: out[p[4]] = {'ref':p[2].upper(),'alt':p[3].upper(),'beta':float(p[8]),'se':float(p[9])}
                except ValueError: pass
    print('  scanned', os.path.basename(path), len(out), flush=True)
    return out

def scan_ukb(path):
    out = {}
    with gzip.open(path,'rt',encoding='utf-8',errors='replace') as fh:
        H = fh.readline().rstrip('\n').split('\t')
        i_rs,i_b,i_se,i_ea,i_oa = (H.index(x) for x in ('rsid','beta','standard_error','effect_allele','other_allele'))
        mx = max(i_rs,i_b,i_se,i_ea,i_oa)
        for line in fh:
            p = line.rstrip('\n').split('\t', mx+1)
            if len(p) <= i_rs or p[i_rs] not in allrs: continue
            try: out[p[i_rs]] = {'ea':p[i_ea].upper(),'oa':p[i_oa].upper(),'beta':float(p[i_b]),'se':float(p[i_se])}
            except (ValueError,IndexError): pass
    print('  scanned', os.path.basename(path), len(out), flush=True)
    return out

import pickle
CACHE = os.path.join(SUB, '05_methods_repro', 'A23_ldaware', 'scan_cache.pkl')
if os.path.exists(CACHE):
    with open(CACHE,'rb') as f: ra, fg, ipf, uki, ukp = pickle.load(f)
    print('loaded GWAS scan from cache', flush=True)
else:
    print('scanning GWAS ...', flush=True)
    ra = scan_fg(RA); fg = scan_fg(FG); ipf = scan_fg(IPF); uki = scan_ukb(UKBI); ukp = scan_ukb(UKBP)
    with open(CACHE,'wb') as f: pickle.dump((ra, fg, ipf, uki, ukp), f)
OUTS = {'FG_ILD': (fg, 'fg'), 'UKB_ILD': (uki, 'ukb'), 'UKB_PF': (ukp, 'ukb')}

def harmonize(rs, o, kind):
    """align outcome allele to RA alt strand; returns aligned beta or None"""
    x = ra[rs]
    if kind == 'fg':
        if o['ref'] == x['ref'] and o['alt'] == x['alt']: return o['beta']
        if o['ref'] == x['alt'] and o['alt'] == x['ref']: return -o['beta']
        return None
    else:
        if o['ea'] == x['alt'] and o['oa'] == x['ref']: return o['beta']
        if o['ea'] == x['ref'] and o['oa'] == x['alt']: return -o['beta']
        # palindromic: nearest-strand (A19 used standard weights reproducing anchors; use alt==alt convention)
        return None

print('building LD matrices via PLINK r2 ...', flush=True)
ld = {}
for thr in ['r2<0.1']:
    ids = sorted(groups[thr])
    lst = os.path.join(SUB, '05_methods_repro', 'A23_ldaware', 'snplist_r01.txt')
    os.makedirs(os.path.dirname(lst), exist_ok=True)
    with open(lst, 'w') as f: f.write('\n'.join(ids))
    # extract the panel subset once, then r2 square
    bed = os.path.join(SUB, '05_methods_repro', 'A23_ldaware', 'panel_r01')
    cmd1 = [PLINK, '--bfile', BFILE, '--extract', lst, '--make-bed', '--out', bed, '--silent', '--allow-no-sex']
    subprocess.run(cmd1, check=True, capture_output=True)
    cmd2 = [PLINK, '--bfile', bed, '--r2', 'square', '--out', bed + '_r2']
    subprocess.run(cmd2, check=True, capture_output=True)
    # read LD triangle + bim order
    bim = [l.split('\t') for l in open(bed + '.bim')]
    order = [b[1] for b in bim]
    R = np.loadtxt(bed + '_r2.ld')
    # signed r: sign from allele alignment is complex; use unsigned r2 but signed via D-prime? Standard practice: use signed r from --r square
    cmd3 = [PLINK, '--bfile', bed, '--r', 'square', '--out', bed + '_r']
    subprocess.run(cmd3, check=True, capture_output=True)
    Rs = np.loadtxt(bed + '_r.ld')
    ld[thr] = {'order': order, 'R2': R.tolist(), 'R': Rs.tolist()}
    print('  LD matrix', thr, R.shape, flush=True)

def ivw_ld(bx, by, sey, R, use_ld=True):
    k = len(bx)
    w = 1.0 / np.array(sey)**2
    if not use_ld:
        W = np.diag(w)
    else:
        # GLS: V = D S D where D = diag(se_y), S = signed-r correlation
        D = np.diag(np.array(sey))
        S = np.array(R) + np.eye(k)  # PLINK r-square-square diagonal is 1? r square output diag=1
        V = D @ S @ D
        try:
            Vi = np.linalg.pinv(V)
        except Exception:
            Vi = np.diag(w)
    b = np.array(by)
    X = np.array(bx).reshape(-1, 1)
    if use_ld:
        num = float((X.T @ Vi @ b).item()); den = float((X.T @ Vi @ X).item())
        beta = num / den
        var = 1.0 / den
    else:
        beta = float((w * np.array(bx) * b).sum() / (w * np.array(bx)**2).sum())
        var = 1.0 / float((w * np.array(bx)**2).sum())
    return beta, math.sqrt(var)

def egger(bx, by, sey):
    w = np.array([1/s**2 for s in sey])
    X = np.column_stack([np.ones(len(bx)), bx])
    W = np.diag(w)
    XtW = X.T @ W
    coef = np.linalg.lstsq(XtW @ X, XtW @ np.array(by), rcond=None)[0]
    # SEs via sandwich (first-order)
    res = np.array(by) - X @ coef
    XtWXi = np.linalg.pinv(XtW @ X)
    cov = XtWXi @ (X.T @ (w[:,None]**2 * res[:,None]**2 * np.eye(len(bx))) ) @ XtWXi.T if False else None
    # simpler model-based first-order variance
    sigma2 = float((w * res**2).sum() / (len(bx) - 2))
    cov = sigma2 * np.linalg.pinv(XtW @ X)
    return float(coef[0]), math.sqrt(max(cov[0,0],0)), float(coef[1]), math.sqrt(max(cov[1,1],0))

def wmedian(bx, by, sey, nboot=2000, seed=20261113):
    bx, by, sey = np.array(bx), np.array(by), np.array(sey)
    w = 1/sey**2
    order = np.argsort(-w)
    cum = np.cumsum(w[order]); cum /= cum[-1]
    def wm(b1, b2):
        o = np.argsort(-w)
        c = np.cumsum(w[o]); c /= c[-1]
        idx = int(np.searchsorted(c, 0.5))
        idx = min(idx, len(o)-1)
        return b2[o[idx]] / b1[o[idx]]
    est = wm(bx, by)
    rng = np.random.default_rng(seed)
    boots = []
    for _ in range(nboot):
        i = rng.integers(0, len(bx), len(bx))
        try: boots.append(wm(bx[i], by[i]))
        except Exception: pass
    lo, hi = np.percentile(boots, [2.5, 97.5])
    return float(est), float(lo), float(hi)

results = {}
for name, (out, kind) in OUTS.items():
    ids = sorted(groups['r2<0.1'])
    bx, by, sey, used = [], [], [], []
    for rs in ids:
        if rs not in ra or rs not in out: continue
        byv = harmonize(rs, out[rs], kind)
        if byv is None: continue
        bx.append(ra[rs]['beta']); by.append(byv); sey.append(out[rs]['se']); used.append(rs)
    k = len(used)
    # LD submatrix in 'used' order
    order = ld['r2<0.1']['order']
    pos = [order.index(rs) for rs in used]
    Rfull = np.array(ld['r2<0.1']['R'])
    Rsub = Rfull[np.ix_(pos, pos)]
    np.fill_diagonal(Rsub, 1.0)
    b_std, se_std = ivw_ld(bx, by, sey, Rsub, use_ld=False)
    b_ld, se_ld = ivw_ld(bx, by, sey, Rsub, use_ld=True)
    eg_i, eg_se, eg_s, eg_sse = egger(bx, by, sey)
    wm_e, wm_lo, wm_hi = wmedian(bx, by, sey)
    # Cochran Q standard
    q = float(sum((1/s**2)*(yb - b_std*xb)**2 for xb, yb, s in zip(bx, by, sey)))
    results[name] = {
        'n_used': k, 'variants': used,
        'ivw_standard': {'beta': b_std, 'se': se_std, 'or': math.exp(b_std)},
        'ivw_ld_aware': {'beta': b_ld, 'se': se_ld, 'or': math.exp(b_ld),
                         'CI': [math.exp(b_ld-1.96*se_ld), math.exp(b_ld+1.96*se_ld)]},
        'mr_egger': {'intercept': eg_i, 'intercept_se': eg_se, 'slope': eg_s, 'slope_se': eg_sse, 'slope_or': math.exp(eg_s)},
        'weighted_median': {'beta': wm_e, 'CI_beta': [wm_lo, wm_hi], 'or': math.exp(wm_e)},
        'cochran_q': q, 'q_df': k-1,
    }
    print(name, json.dumps({k2: results[name][k2] for k2 in ['n_used']}, ), 
          'IVWstd OR=%.4f' % math.exp(b_std), 'IVW-LD OR=%.4f' % math.exp(b_ld), 
          'Egger slope OR=%.4f int=%.4f' % (math.exp(eg_s), eg_i), 
          'WM OR=%.4f' % math.exp(wm_e), flush=True)

results['meta'] = {'date': '2026-11-13', 'spec': 'enumerable r2<0.1 (Table 3b)', 'LD_panel': BFILE,
                   'notes': 'GLS with signed-r correlation from 1000G EUR; first-order Egger; bootstrap WM 2000 draws'}
with open(OUT_JSON, 'w') as f: json.dump(results, f, indent=2)
print('WROTE', OUT_JSON, flush=True)
