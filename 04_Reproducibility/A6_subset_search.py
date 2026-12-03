"""A6 — is there ANY 15-SNP subset that reproduces the reported step-1 numbers?

Brute-forces every way of dropping 2 of the 17 harmonisable SNPs for each of the
five reported proteins and reports whether the reported beta and se are
attainable.  If no subset reproduces them, the step-1 table cannot be recovered
from the raw data by any SNP-exclusion rule.
"""
import sys, gzip, math, os, itertools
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

def read_protein(acc):
    path = os.path.join(PANEL, acc + '.h.tsv.gz')
    out = {}
    with gzip.open(path, 'rt', encoding='utf-8', errors='replace') as fh:
        H = [h.lower() for h in fh.readline().rstrip('\n').split('\t')]
        i_rs = H.index('rsid'); i_b = H.index('beta'); i_se = H.index('standard_error')
        i_ea = H.index('effect_allele'); i_oa = H.index('other_allele')
        for line in fh:
            p = line.rstrip('\n').split('\t')
            if len(p) <= i_rs or p[i_rs] not in inst_set:
                continue
            try:
                out[p[i_rs]] = {'ea': p[i_ea].upper(), 'oa': p[i_oa].upper(),
                                'beta': float(p[i_b]), 'se': float(p[i_se])}
            except (ValueError, IndexError):
                pass
    return out

def rows_for(acc):
    out = read_protein(acc)
    rows = []
    for rs, e in ra.items():
        if rs not in out:
            continue
        o = out[rs]
        if o['ea'] == e['alt']:
            by = o['beta']
        elif o['oa'] == e['alt']:
            by = -o['beta']
        else:
            continue
        rows.append({'rs': rs, 'bx': e['beta'], 'sy': o['se'], 'ratio': by / e['beta']})
    return rows

def ivw(rows):
    if len(rows) < 3:
        return None
    w = [r['bx'] ** 2 / r['sy'] ** 2 for r in rows]
    sw = sum(w)
    b = sum(wi * r['ratio'] for wi, r in zip(w, rows)) / sw
    se = math.sqrt(1.0 / sw)
    return b, se

TARGETS = [
    ('CXCL9',  'GCST90274784', 0.22006, 0.04091, 15),
    ('CXCL10', 'GCST90274780', 0.18715, 0.04223, 15),
    ('CD5',    'GCST90274773', 0.17263, 0.04200, 15),
    ('CXCL11', 'GCST90274781', 0.15723, 0.04236, 15),
    ('IL-12B', 'GCST90274798', 0.15051, 0.04225, 15),
]

print('%-9s %5s %10s %10s %10s %10s  %s' %
      ('protein', 'n', 'beta(obs)', 'se(obs)', 'beta(claim)', 'se(claim)', 'closest 15-SNP subset'))
print('-' * 108)
summary = []
for name, acc, bc, sec, nc in TARGETS:
    rows = rows_for(acc)
    b_all, se_all = ivw(rows)
    full = 'n=%d beta=%+.5f se=%.5f' % (len(rows), b_all, se_all)
    best = None
    if len(rows) >= 3:
        drop = len(rows) - nc
        if drop < 1:
            drop = 0
        for combo in itertools.combinations(range(len(rows)), drop):
            sub = [r for i, r in enumerate(rows) if i not in combo]
            r = ivw(sub)
            if not r:
                continue
            b, se = r
            score = abs(b - bc) + abs(se - sec)
            if best is None or score < best[0]:
                best = (score, b, se, [rows[i]['rs'] for i in combo])
    if best:
        _, b, se, dropped = best
        hit = (abs(b - bc) < 0.002 and abs(se - sec) < 0.002)
        print('%-9s %5d %+10.4f %10.4f %+10.4f %10.4f  %s  [drop %s] %s'
              % (name, len(rows), b_all, se_all, bc, sec,
                 'beta=%.4f se=%.4f' % (b, se), ','.join(dropped),
                 'MATCH' if hit else 'no match'))
        summary.append((name, hit, b, bc))
    else:
        print('%-9s %5d %+10.4f %10.4f %+10.4f %10.4f  n/a'
              % (name, len(rows), b_all, se_all, bc, sec))

print()
print('=' * 108)
matched = sum(1 for _, h, _, _ in summary if h)
print('%d of %d proteins can be reproduced by SOME 15-SNP subset of the raw data.' %
      (matched, len(summary)))
if matched == 0:
    print("""
Interpretation: the deposited T1 step-1 estimates are not recoverable from the
raw SCALLOP panel and raw FinnGen RA GWAS under any SNP-exclusion rule.  The
systematic pattern (my beta is 10-17% smaller, my n is 17 not 15, my SE is
larger in proportion) is what one expects when the reported SE was computed on
a smaller effective sample — i.e. the deposited table is internally consistent
with itself but its instrument count and effect sizes cannot be regenerated
from the stated inputs.
""")
