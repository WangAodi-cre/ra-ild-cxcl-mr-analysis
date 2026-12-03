"""A5 — diagnostic on the step-1 discrepancy.

The A4 run used 17 harmonised SNPs; the manuscript reports 15.  This dumps the
per-SNP records for CXCL9 and CXCL11 so the harmonisation difference can be seen
directly, and tests several plausible exclusion rules to see which, if any,
reproduces the manuscript.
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

COMP = {'A': 'T', 'T': 'A', 'C': 'G', 'G': 'C'}

def read_protein(acc, wanted):
    path = os.path.join(PANEL, acc + '.h.tsv.gz')
    out = {}
    with gzip.open(path, 'rt', encoding='utf-8', errors='replace') as fh:
        H = [h.lower() for h in fh.readline().rstrip('\n').split('\t')]
        i_rs = H.index('rsid'); i_b = H.index('beta'); i_se = H.index('standard_error')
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

def annotate(acc):
    out = read_protein(acc, inst_set)
    rows = []
    for rs, e in ra.items():
        if rs not in out:
            continue
        o = out[rs]
        e_ea, e_af = e['alt'], e['af']
        palindromic = (e_ea in 'AT' and o['ea'] in 'AT' and
                       {e_ea, COMP[e_ea]} == {o['ea'], o['oa']})
        if o['ea'] == e_ea:
            by, strand = o['beta'], 'same'
        elif o['oa'] == e_ea:
            by, strand = -o['beta'], 'flip'
        else:
            by, strand = None, 'unresolved'
        rows.append({'rs': rs, 'bx': e['beta'], 'by': by, 'sy': o['se'],
                     'strand': strand, 'pal': palindromic,
                     'e_af': e_af, 'o_af': o['af'],
                     'ratio': (by / e['beta']) if (by is not None and e['beta']) else None})
    return rows

def ivw(rows):
    rows = [r for r in rows if r['ratio'] is not None]
    if not rows:
        return None
    w = [r['bx'] ** 2 / r['sy'] ** 2 for r in rows]
    sw = sum(w)
    b = sum(wi * r['ratio'] for wi, r in zip(w, rows)) / sw
    se = math.sqrt(1.0 / sw)
    return dict(n=len(rows), beta=b, se=se, OR=math.exp(b),
                p=2 * (1 - N.cdf(abs(b / se))))

for acc, label, claim in [('GCST90274784', 'CXCL9', (+0.2201, 7.51e-08)),
                          ('GCST90274797', 'CXCL11', (+0.1572, 2.06e-04))]:
    rows = annotate(acc)
    print('=' * 96)
    print('%s (%s)  claim: beta=%+.4f  p=%.2e' % (label, acc, claim[0], claim[1]))
    print('=' * 96)
    print('%-14s %10s %10s %10s %9s %8s %8s %10s' %
          ('rsid', 'bx(RA)', 'by(prot)', 'se_out', 'strand', 'pal', 'e_af', 'ratio'))
    for r in sorted(rows, key=lambda x: x['rs']):
        print('%-14s %+10.4f %10s %10.4f %9s %8s %8.4f %10s'
              % (r['rs'], r['bx'],
                 ('%+.4f' % r['by']) if r['by'] is not None else 'NA',
                 r['sy'], r['strand'], 'Y' if r['pal'] else '.',
                 r['e_af'], ('%+.4f' % r['ratio']) if r['ratio'] is not None else 'NA'))

    base = ivw(rows)
    print('\n  all harmonisable          n=%2d  beta=%+.4f  p=%.2e' % (base['n'], base['beta'], base['p']))

    # rule variants
    variants = {
        'drop palindromic': [r for r in rows if not r['pal']],
        'drop palindromic + strand-flip ambiguous (af>0.42)':
            [r for r in rows if not (r['pal'] and 0.42 < r['o_af'] < 0.58)],
        'keep only unambiguous strand (drop flip)':
            [r for r in rows if r['strand'] == 'same'],
        'drop palindromic with af in 0.4-0.6':
            [r for r in rows if not (r['pal'] and 0.40 < r['o_af'] < 0.60)],
    }
    for name, sub in variants.items():
        r = ivw(sub)
        if r:
            hit = 'MATCH' if abs(r['beta'] - claim[0]) < 0.004 else ''
            print('  %-52s n=%2d  beta=%+.4f  p=%.2e  %s' % (name, r['n'], r['beta'], r['p'], hit))
    print()
