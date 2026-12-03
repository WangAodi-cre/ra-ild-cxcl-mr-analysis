"""A2 — independent re-derivation of the primary RA -> ILD estimates.

Rebuilds every number in Table 3 / Table 2 from the raw FinnGen and UKB GWAS
plus the deposited instrument list, and compares against what the manuscript
reports.  Two IVW weightings are computed side by side:

  standard  w = 1/se_outcome^2 / bx^2     (equivalently bx^2/se_outcome^2)
  manuscript w = 1/se_outcome^2

so that the effect of the manuscript's convention is visible.
"""
import sys, gzip, csv, math, os
sys.stdout.reconfigure(encoding='utf-8')

RA = r'E:\DATA\FinnGen_R13\GWAS\finngen_R13_M13_RHEUMA.gz'
ILD = r'E:\DATA\FinnGen_R13\GWAS\finngen_R13_ILD_ENDPOINTS.gz'
IPF = r'E:\DATA\FinnGen_R13\GWAS\finngen_R13_IPF.gz'
UKB_ILD = r'G:\Gutai 3\coloc_work\gwas_catalog\GCST90018863.h.tsv.gz'
UKB_PF = r'G:\Gutai 3\coloc_work\gwas_catalog\GCST90018908.h.tsv.gz'
PRUNE = r'G:\Gutai 3\coloc_work\mrtools\pr_RHEUMA.prune.in'

with open(PRUNE) as f:
    instruments = set(l.strip() for l in f if l.strip())
print('instruments to extract: %d' % len(instruments))

def scan(finn_gen_path, wanted, label):
    """Pull the wanted rsIDs out of a FinnGen summary-stat file."""
    out = {}
    with gzip.open(finn_gen_path, 'rt', encoding='utf-8', errors='replace') as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            p = line.rstrip('\n').split('\t')
            if len(p) < 10:
                continue
            rs = p[4]
            if rs in wanted:
                out[rs] = {'chr': p[0], 'pos': int(p[1]), 'ref': p[2], 'alt': p[3],
                           'beta': float(p[8]), 'se': float(p[9]),
                           'af': float(p[10]) if len(p) > 10 else None}
    print('  %-16s recovered %d / %d' % (label, len(out), len(wanted)))
    return out

def scan_ukb(path, wanted, label):
    """Pull the wanted rsIDs out of a GWAS-Catalog harmonised file."""
    out = {}
    with gzip.open(path, 'rt', encoding='utf-8', errors='replace') as fh:
        hdr = None
        for line in fh:
            p = line.rstrip('\n').split('\t')
            if hdr is None:
                hdr = [h.lower() for h in p]
                def idx(*names):
                    for n in names:
                        if n in hdr:
                            return hdr.index(n)
                    return None
                i_rs = idx('rsid', 'rsids', 'snp', 'variant_id')
                i_b = idx('beta')
                i_se = idx('standard_error', 'se')
                i_ea = idx('effect_allele')
                i_oa = idx('other_allele')
                i_af = idx('effect_allele_frequency', 'af_alt', 'eaf')
                continue
            if i_rs is None or len(p) <= i_rs:
                continue
            rs = p[i_rs]
            if rs in wanted:
                try:
                    out[rs] = {'beta': float(p[i_b]), 'se': float(p[i_se]),
                               'ea': p[i_ea], 'oa': p[i_oa],
                               'af': float(p[i_af]) if i_af is not None else None}
                except (ValueError, TypeError):
                    pass
    print('  %-16s recovered %d / %d' % (label, len(out), len(wanted)))
    return out

print('\n=== extracting exposures and outcomes ===')
ra = scan(RA, instruments, 'FinnGen RA')
ild = scan(ILD, instruments, 'FinnGen ILD')
ipf = scan(IPF, instruments, 'FinnGen IPF')
ukb_ild = scan_ukb(UKB_ILD, instruments, 'UKB ILD')
ukb_pf = scan_ukb(UKB_PF, instruments, 'UKB PF')

COMP = {'A': 'T', 'T': 'A', 'C': 'G', 'G': 'C'}

def harmonise(ex, out):
    """Align to the exposure effect allele; return per-SNP Wald ratios."""
    rows = []
    for rs, e in ex.items():
        if rs not in out:
            continue
        o = out[rs]
        if 'ref' in o:                       # FinnGen format
            o_ea, o_oa = o['alt'], o['ref']
        else:                                # UKB GWAS-Catalog format
            o_ea, o_oa = str(o['ea']).upper(), str(o['oa']).upper()
        e_ea = e['alt'].upper()
        bx, sx = e['beta'], e['se']
        if o_ea == e_ea:
            by, sy = o['beta'], o['se']
        elif o_oa == e_ea:
            by, sy = -o['beta'], o['se']
        elif o_oa == COMP.get(e_ea) and o_ea == COMP.get(o_oa, ''):
            # palindromic: keep only if allele frequency makes orientation decidable
            if o.get('af') is None or e.get('af') is None:
                continue
            by, sy = (o['beta'], o['se']) if abs(o['af'] - e['af']) < 0.5 else (-o['beta'], o['se'])
        else:
            continue
        if bx == 0:
            continue
        rows.append({'rs': rs, 'bx': bx, 'sx': sx, 'by': by, 'sy': sy,
                     'ratio': by / bx, 'se_ratio': sy / abs(bx)})
    return rows

def ivw(rows, weight):
    if not rows:
        return None
    if weight == 'manuscript':
        w = [1.0 / r['sy'] ** 2 for r in rows]
    else:
        w = [r['bx'] ** 2 / r['sy'] ** 2 for r in rows]
    sw = sum(w)
    b = sum(wi * r['ratio'] for wi, r in zip(w, rows)) / sw
    se = math.sqrt(1.0 / sw)
    z = b / se
    from math import erfc
    p = erfc(abs(z) / math.sqrt(2))
    # Cochran Q
    Q = sum(wi * (r['ratio'] - b) ** 2 for wi, r in zip(w, rows))
    return {'n': len(rows), 'beta': b, 'se': se, 'z': z, 'p': p, 'OR': math.exp(b),
            'lo': math.exp(b - 1.96 * se), 'hi': math.exp(b + 1.96 * se),
            'Q': Q, 'df': len(rows) - 1}

print('\n=== primary estimates: independent re-derivation ===')
CLAIM = {
    'FinnGen ILD (sparse)': 1.6249,
    'UKB ILD (sparse)': 1.6230,
}
for label, out in [('FinnGen ILD', ild), ('UKB ILD', ukb_ild),
                   ('FinnGen IPF', ipf), ('UKB PF', ukb_pf)]:
    rows = harmonise(ra, out)
    for wname in ('manuscript', 'standard'):
        r = ivw(rows, wname)
        if r:
            print('%-16s w=%-10s n=%2d  beta=%+.4f  OR=%.4f (%.3f-%.3f)  p=%.2e  Q=%.2f df=%d'
                  % (label, wname, r['n'], r['beta'], r['OR'], r['lo'], r['hi'], r['p'], r['Q'], r['df']))

print('\n=== comparison with the manuscript ===')
print('manuscript Table 3 / §3.1 reports:')
print('  FinnGen ILD sparse (r2<0.001) OR 1.625 (1.447-1.825), n=18')
print('  UKB ILD sparse               OR 1.623 (1.441-1.828), n=17')
print('  FinnGen ILD dense  (r2<0.1)  OR 1.379 (1.296-1.468), n=60')
print('  UKB ILD dense                OR 1.342 (1.208-1.491), n=54')
print('  UKB PF dense                 OR 1.272 (1.110-1.459), n=56')
