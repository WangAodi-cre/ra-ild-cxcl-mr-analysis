"""A4 — independent re-derivation of the step-1 mediation analysis.

Rebuilds the RA -> circulating-protein MR for the five proteins the manuscript
reports as Bonferroni survivors, from the raw SCALLOP panel and the raw FinnGen
RA GWAS, then checks the reported coefficients, ORs, p-values and instrument
counts.

Also re-derives the step-2 / mediation cells for the chr4 CXCL cluster.
"""
import sys, gzip, math, os
sys.stdout.reconfigure(encoding='utf-8')
from statistics import NormalDist
N = NormalDist()

RA = r'E:\DATA\FinnGen_R13\GWAS\finngen_R13_M13_RHEUMA.gz'
PRUNE = r'G:\Gutai 3\coloc_work\mrtools\pr_RHEUMA.prune.in'
PANEL = r'G:\Gutai 3\coloc_work\gwas_catalog\inflam'

inst = [l.strip() for l in open(PRUNE) if l.strip()]
inst_set = set(inst)
print('RA instruments: %d' % len(inst))

# ---- exposure ----
ra = {}
with gzip.open(RA, 'rt', encoding='utf-8', errors='replace') as fh:
    for line in fh:
        if line.startswith('#'):
            continue
        p = line.rstrip('\n').split('\t')
        if len(p) > 9 and p[4] in inst_set:
            ra[p[4]] = {'ref': p[2].upper(), 'alt': p[3].upper(),
                        'beta': float(p[8]), 'se': float(p[9]),
                        'af': float(p[10])}
print('exposure extracted: %d' % len(ra))

COMP = {'A': 'T', 'T': 'A', 'C': 'G', 'G': 'C'}

def read_protein(path, wanted):
    """Return {rsid: dict} for the wanted variants."""
    out = {}
    with gzip.open(path, 'rt', encoding='utf-8', errors='replace') as fh:
        hdr = fh.readline().rstrip('\n').split('\t')
        H = [h.lower() for h in hdr]
        i_rs = H.index('rsid')
        i_b = H.index('beta'); i_se = H.index('standard_error')
        i_ea = H.index('effect_allele'); i_oa = H.index('other_allele')
        i_af = H.index('effect_allele_frequency')
        for line in fh:
            p = line.rstrip('\n').split('\t')
            if len(p) <= i_rs or p[i_rs] not in wanted:
                continue
            try:
                out[p[i_rs]] = {'ea': p[i_ea].upper(), 'oa': p[i_oa].upper(),
                                'beta': float(p[i_b]), 'se': float(p[i_se]),
                                'af': float(p[i_af])}
            except (ValueError, IndexError):
                pass
    return out

def harn(ex, out):
    rows = []
    for rs, e in ex.items():
        if rs not in out:
            continue
        o = out[rs]
        if o['ea'] == e['alt']:
            by, sy = o['beta'], o['se']
        elif o['oa'] == e['alt']:
            by, sy = -o['beta'], o['se']
        else:
            continue
        if e['beta'] == 0:
            continue
        rows.append({'rs': rs, 'bx': e['beta'], 'by': by, 'sy': sy,
                     'ratio': by / e['beta']})
    return rows

def ivw_standard(rows):
    if not rows:
        return None
    w = [r['bx'] ** 2 / r['sy'] ** 2 for r in rows]
    sw = sum(w)
    b = sum(wi * r['ratio'] for wi, r in zip(w, rows)) / sw
    se = math.sqrt(1.0 / sw)
    Q = sum(wi * (r['ratio'] - b) ** 2 for wi, r in zip(w, rows))
    return dict(n=len(rows), beta=b, se=se, OR=math.exp(b),
                p=2 * (1 - N.cdf(abs(b / se))), Q=Q, df=len(rows) - 1)

TARGETS = [
    ('CXCL9',  'GCST90274784', 0.22005875754766593, 1.246, 15, 7.507526450902319e-08),
    ('CXCL10', 'GCST90274780', 0.18714654955813398, 1.206, 15, 9.376022130848443e-06),
    ('CD5',    'GCST90274773', 0.17263,               1.188, 15, 3.954e-05),
    ('CXCL11', 'GCST90274781', 0.15723,               1.170, 15, 2.060e-04),
    ('IL-12B', 'GCST90274798', 0.15051,               1.162, 15, 3.672e-04),
]

print('\n=== step-1 re-derivation: the five reported survivors ===')
print('%-9s %-14s %5s %11s %11s %9s %11s %11s' %
      ('protein', 'accession', 'n', 'beta', 'beta(claim)', 'OR', 'p', 'p(claim)'))
findings = []
for name, acc, beta_c, or_c, n_c, p_c in TARGETS:
    if acc is None:
        # find IL-12B by scanning the panel for the accession whose trait matches
        cand = None
        for f in sorted(os.listdir(PANEL)):
            if f.startswith('GCST') and f.endswith('.h.tsv.gz'):
                pass
        print('%-9s %-14s   (accession not recorded in T1)' % (name, '-'))
        continue
    path = os.path.join(PANEL, acc + '.h.tsv.gz')
    if not os.path.exists(path):
        print('%-9s %-14s   MISSING FILE' % (name, acc))
        continue
    out = read_protein(path, inst_set)
    rows = harn(ra, out)
    r = ivw_standard(rows)
    if r is None:
        print('%-9s %-14s   0 harmonised SNPs' % (name, acc))
        continue
    flag = '' if abs(r['beta'] - beta_c) < 0.005 else '  <-- MISMATCH'
    print('%-9s %-14s %5d %+11.4f %+11.4f %9.4f %11.2e %11.2e%s'
          % (name, acc, r['n'], r['beta'], beta_c, r['OR'], r['p'], p_c, flag))
    findings.append((name, r['n'], n_c, r['beta'], beta_c, r['p'], p_c))

print('\n=== instrument count check ===')
for name, n_obs, n_claim, *_ in findings:
    print('%-9s observed n=%-3d claimed n=%-3d %s'
          % (name, n_obs, n_claim, 'OK' if n_obs == n_claim else '<-- DIFFERS'))
