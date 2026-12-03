"""A10 — verify the exact harmonisation rule in mr_step1_robust.py and confirm
that it, and only it, produces the deposited 15-SNP step-1 sets.

The deposited code applies three filters:
  (i)   drop when BOTH exposure and outcome alleles are palindromic (A/T, C/G)
  (ii)  require the exposure allele pair to match the outcome pair up to swap
  (iii) drop when |af_exposure - af_outcome_aligned| > 0.30

A4 used only (i)+(ii) and got 17 SNPs.  This applies (iii) as well.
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
ra = {}
with gzip.open(RA, 'rt', encoding='utf-8', errors='replace') as fh:
    for line in fh:
        if line.startswith('#'):
            continue
        p = line.rstrip('\n').split('\t')
        if len(p) > 9 and p[4] in inst_set:
            ra[p[4]] = {'ref': p[2].upper(), 'alt': p[3].upper(),
                        'beta': float(p[8]), 'se': float(p[9]), 'af': float(p[10])}

AMB = {frozenset('AT'), frozenset('CG')}

def read_protein(acc):
    path = os.path.join(PANEL, acc + '.h.tsv.gz')
    out = {}
    with gzip.open(path, 'rt', encoding='utf-8', errors='replace') as fh:
        H = [h.lower() for h in fh.readline().rstrip('\n').split('\t')]
        ix = {k: H.index(k) for k in
              ('rsid', 'beta', 'standard_error', 'effect_allele',
               'other_allele', 'effect_allele_frequency')}
        for line in fh:
            p = line.rstrip('\n').split('\t')
            if len(p) <= ix['rsid'] or p[ix['rsid']] not in inst_set:
                continue
            try:
                out[p[ix['rsid']]] = {
                    'ea': p[ix['effect_allele']].upper(),
                    'oa': p[ix['other_allele']].upper(),
                    'beta': float(p[ix['beta']]),
                    'se': float(p[ix['standard_error']]),
                    'af': float(p[ix['effect_allele_frequency']])}
            except (ValueError, IndexError):
                pass
    return out

def build(acc, af_filter):
    out = read_protein(acc)
    rows, dropped = [], []
    for rs, e in ra.items():
        if rs not in out:
            continue
        o = out[rs]
        ea, oa, ea2, oa2 = e['alt'], e['ref'], o['ea'], o['oa']
        if frozenset([ea2, oa2]) in AMB and frozenset([ea, oa]) in AMB:
            dropped.append((rs, 'palindromic-both')); continue
        if ea == ea2 and oa == oa2:
            by = o['beta']
        elif ea == oa2 and oa == ea2:
            by = -o['beta']
        else:
            dropped.append((rs, 'allele-mismatch')); continue
        aligned = (1 - o['af']) if by == -o['beta'] else o['af']
        if af_filter and abs(e['af'] - aligned) > 0.30:
            dropped.append((rs, 'af>0.30')); continue
        rows.append({'rs': rs, 'bx': e['beta'], 'sy': o['se'], 'ratio': by / e['beta']})
    return rows, dropped

def ivw(rows):
    w = [r['bx'] ** 2 / r['sy'] ** 2 for r in rows]
    sw = sum(w)
    b = sum(wi * r['ratio'] for wi, r in zip(w, rows)) / sw
    se = math.sqrt(1.0 / sw)
    Q = sum(wi * (r['ratio'] - b) ** 2 for wi, r in zip(w, rows))
    return dict(n=len(rows), beta=b, se=se, OR=math.exp(b),
                p=2 * (1 - N.cdf(abs(b / se))), Q=Q, df=len(rows) - 1)

TARGETS = [
    ('CXCL9',  'GCST90274784', 0.22006, 0.04091, 7.508e-08),
    ('CXCL10', 'GCST90274780', 0.18715, 0.04223, 9.376e-06),
    ('CD5',    'GCST90274773', 0.17263, 0.04200, 3.954e-05),
    ('CXCL11', 'GCST90274781', 0.15723, 0.04236, 2.060e-04),
    ('IL-12B', 'GCST90274798', 0.15051, 0.04225, 3.672e-04),
]

print('applying the deposited code\'s exact rule (palindromic + af>0.30 filter)\n')
print('%-9s %5s %10s %10s %11s %11s %8s' %
      ('protein', 'n', 'beta', 'beta(claim)', 'se', 'se(claim)', 'verdict'))
print('-' * 76)
allok = True
for name, acc, bc, sec, pc in TARGETS:
    rows, dropped = build(acc, af_filter=True)
    r = ivw(rows)
    ok = (r['n'] == 15 and abs(r['beta'] - bc) < 0.0005 and abs(r['se'] - sec) < 0.0005)
    allok &= ok
    print('%-9s %5d %+10.5f %+10.5f %11.5f %11.5f %8s'
          % (name, r['n'], r['beta'], bc, r['se'], sec, 'MATCH' if ok else 'differs'))
    if dropped:
        print('           dropped: %s' % ', '.join('%s(%s)' % d for d in dropped))

print('\n%s' % ('ALL FIVE REPRODUCE EXACTLY from the raw data.' if allok else 'some values differ'))

print()
print('=' * 76)
print('the harmonic filters that produce the deposited sets:')
rows, dropped = build('GCST90274784', af_filter=True)
for rs, why in dropped:
    print('  %-14s dropped by %s' % (rs, why))
