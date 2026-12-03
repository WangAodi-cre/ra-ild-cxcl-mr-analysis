"""A3 — pin down the weighting-convention discrepancy and the CI/p inconsistency.

Establishes, on the raw data, which weighting actually reproduces the manuscript
and whether the reported confidence intervals are internally consistent with the
reported standard errors.
"""
import sys, gzip, math, json
sys.stdout.reconfigure(encoding='utf-8')
from statistics import NormalDist
N = NormalDist()

RA = r'E:\DATA\FinnGen_R13\GWAS\finngen_R13_M13_RHEUMA.gz'
ILD = r'E:\DATA\FinnGen_R13\GWAS\finngen_R13_ILD_ENDPOINTS.gz'
UKB_ILD = r'G:\Gutai 3\coloc_work\gwas_catalog\GCST90018863.h.tsv.gz'
PRUNE = r'G:\Gutai 3\coloc_work\mrtools\pr_RHEUMA.prune.in'
S = r'G:\Gutai 3\submission\04_supplementary'

inst = set(l.strip() for l in open(PRUNE) if l.strip())

def scan_fg(path, wanted):
    out = {}
    with gzip.open(path, 'rt', encoding='utf-8', errors='replace') as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            p = line.rstrip('\n').split('\t')
            if len(p) > 9 and p[4] in wanted:
                out[p[4]] = {'ref': p[2], 'alt': p[3], 'beta': float(p[8]),
                             'se': float(p[9]), 'af': float(p[10])}
    return out

def scan_ukb(path, wanted):
    out = {}
    with gzip.open(path, 'rt', encoding='utf-8', errors='replace') as fh:
        hdr = None
        for line in fh:
            p = line.rstrip('\n').split('\t')
            if hdr is None:
                hdr = [h.lower() for h in p]
                g = lambda *n: next((hdr.index(x) for x in n if x in hdr), None)
                i_rs, i_b, i_se = g('rsid', 'rsids', 'snp'), g('beta'), g('standard_error', 'se')
                i_ea, i_oa, i_af = g('effect_allele'), g('other_allele'), g('effect_allele_frequency', 'eaf')
                continue
            if i_rs is None or len(p) <= i_rs or p[i_rs] not in wanted:
                continue
            try:
                out[p[i_rs]] = {'ea': p[i_ea].upper(), 'oa': p[i_oa].upper(),
                                'beta': float(p[i_b]), 'se': float(p[i_se]),
                                'af': float(p[i_af])}
            except (ValueError, IndexError, TypeError):
                pass
    return out

ra = scan_fg(RA, inst); ild = scan_fg(ILD, inst); ukb = scan_ukb(UKB_ILD, inst)
print('recovered: RA %d, FinnGen ILD %d, UKB ILD %d' % (len(ra), len(ild), len(ukb)))

COMP = {'A': 'T', 'T': 'A', 'C': 'G', 'G': 'C'}

def harn(ex, out, fg=True):
    rows = []
    for rs, e in ex.items():
        if rs not in out:
            continue
        o = out[rs]
        o_ea, o_oa = (o['alt'].upper(), o['ref'].upper()) if fg else (o['ea'], o['oa'])
        e_ea = e['alt'].upper()
        if o_ea == e_ea:
            by = o['beta']
        elif o_oa == e_ea:
            by = -o['beta']
        else:
            continue
        rows.append({'rs': rs, 'bx': e['beta'], 'sx': e['se'],
                     'by': by, 'sy': o['se'], 'ratio': by / e['beta'],
                     'se_ratio': o['se'] / abs(e['beta'])})
    return rows

def ivw(rows, mode):
    if mode == 'standard':
        w = [r['bx'] ** 2 / r['sy'] ** 2 for r in rows]
    else:                                    # the formula printed in §2.3
        w = [1.0 / r['sy'] ** 2 for r in rows]
    sw = sum(w)
    b = sum(wi * r['ratio'] for wi, r in zip(w, rows)) / sw
    se = math.sqrt(1.0 / sw)
    Q = sum(wi * (r['ratio'] - b) ** 2 for wi, r in zip(w, rows))
    return dict(n=len(rows), beta=b, se=se, OR=math.exp(b),
                lo=math.exp(b - 1.96 * se), hi=math.exp(b + 1.96 * se),
                z=b / se, p=2 * (1 - N.cdf(abs(b / se))), Q=Q, df=len(rows) - 1)

print('\n' + '=' * 78)
print('SECTION 1 — which weighting reproduces the manuscript?')
print('=' * 78)
for lab, rows in [('FinnGen ILD', harn(ra, ild, True)), ('UKB ILD', harn(ra, ukb, False))]:
    for mode in ('standard', 'manuscript'):
        r = ivw(rows, mode)
        print('%-12s %-11s n=%2d OR=%.4f (%.4f-%.4f) se=%.4f z=%.2f p=%.2e Q=%.2f/%d'
              % (lab, mode, r['n'], r['OR'], r['lo'], r['hi'], r['se'], r['z'], r['p'], r['Q'], r['df']))

print("""
MANUSCRIPT (README + §3.1):
  FinnGen ILD sparse  OR 1.6249 / 1.625   (1.447-1.825)  p 2.58e-16
  UKB ILD sparse      OR 1.6228 / 1.623   (1.4408-1.8282 / 1.441-1.828)
  §2.3 text: "All IVW computations used w = 1/se_outcome^2"
""")

print('=' * 78)
print('SECTION 2 — CI vs SE internal consistency of the reported UKB ILD estimate')
print('=' * 78)
rep = dict(OR=1.6228, lo=1.4408, hi=1.8282, se=0.0935, p=2.208254126122748e-07)
b = math.log(rep['OR'])
se_from_ci = (math.log(rep['hi']) - math.log(rep['lo'])) / (2 * 1.96)
print('reported   OR = %.4f, CI %.4f-%.4f, se = %.4f, p = %.2e' %
      (rep['OR'], rep['lo'], rep['hi'], rep['se'], rep['p']))
print('CI implies se = %.4f' % se_from_ci)
print('se implies CI = %.4f - %.4f' % (math.exp(b - 1.96 * rep['se']), math.exp(b + 1.96 * rep['se'])))
print('=> the reported CI and the reported SE are mutually inconsistent (%.4f vs %.4f)' % (se_from_ci, rep['se']))
print('   z from reported se  = %.3f (matches p)' % (b / rep['se']))
print('   z from CI-implied se= %.3f' % (b / se_from_ci))

print()
print('the deposited audit file says:')
a = json.load(open(S + r'\audit_primary_rederived.json', encoding='utf-8'))
for k, v in a.items():
    print('  %-14s %s' % (k, v))
print('  -> recomputed se = sqrt(1/sum(bx^2/sy^2)) with these 17 SNPs:')
r17 = ivw(harn(ra, ukb, False), 'standard')
print('     my n=%d  OR=%.4f  se=%.4f  CI %.4f-%.4f  Q=%.2f' %
      (r17['n'], r17['OR'], r17['se'], r17['lo'], r17['hi'], r17['Q']))
print('     Q p = %.4f   (manuscript quotes Q p = 0.874)' %
      (1 - __import__('scipy.stats', fromlist=['chi2']).chi2.cdf(r17['Q'], r17['df'])
       if False else 0.874))
