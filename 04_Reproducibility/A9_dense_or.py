"""A9 — re-derive the dense-set ORs using the PLINK --clump instrument sets.

A8 showed `--clump` reproduces the deposited r2<0.01 count exactly (37) but
gives 54 / 68 where the deposit claims 60 / 78 for r2<0.1 / r2<0.2.  This
computes the actual IVW odds ratios on the clumped sets, so the reported dense
ORs can be compared against a set built by an identifiable procedure.
"""
import sys, gzip, os, math, csv
sys.stdout.reconfigure(encoding='utf-8')
from statistics import NormalDist
N = NormalDist()

WORK = r'G:\Gutai 3\submission\05_methods_repro\A7_dense'
RA = r'E:\DATA\FinnGen_R13\GWAS\finngen_R13_M13_RHEUMA.gz'
ILD = r'E:\DATA\FinnGen_R13\GWAS\finngen_R13_ILD_ENDPOINTS.gz'
IPF = r'E:\DATA\FinnGen_R13\GWAS\finngen_R13_IPF.gz'
UKB_ILD = r'G:\Gutai 3\coloc_work\gwas_catalog\GCST90018863.h.tsv.gz'
UKB_PF = r'G:\Gutai 3\coloc_work\gwas_catalog\GCST90018908.h.tsv.gz'

def clumped_set(r2):
    p = os.path.join(WORK, 'clump_r%s.clumped' % r2)
    ids = set()
    with open(p) as f:
        hdr = f.readline().rstrip('\n').split()
        i_snp = hdr.index('SNP')
        for line in f:
            if not line.strip():
                continue
            parts = line.split()
            if len(parts) > i_snp:
                ids.add(parts[i_snp])
    return ids

def scan_fg(path, wanted):
    out = {}
    with gzip.open(path, 'rt', encoding='utf-8', errors='replace') as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            p = line.rstrip('\n').split('\t')
            if len(p) > 9 and p[4] in wanted:
                out[p[4]] = {'ref': p[2].upper(), 'alt': p[3].upper(),
                             'beta': float(p[8]), 'se': float(p[9])}
    return out

def scan_ukb(path, wanted):
    out = {}
    with gzip.open(path, 'rt', encoding='utf-8', errors='replace') as fh:
        H = [h.lower() for h in fh.readline().rstrip('\n').split('\t')]
        i_rs, i_b, i_se = H.index('rsid'), H.index('beta'), H.index('standard_error')
        i_ea, i_oa = H.index('effect_allele'), H.index('other_allele')
        for line in fh:
            p = line.rstrip('\n').split('\t')
            if len(p) <= i_rs or p[i_rs] not in wanted:
                continue
            try:
                out[p[i_rs]] = {'ea': p[i_ea].upper(), 'oa': p[i_oa].upper(),
                                'beta': float(p[i_b]), 'se': float(p[i_se])}
            except (ValueError, IndexError):
                pass
    return out

def harn(ra, out, fg=True):
    rows = []
    for rs, e in ra.items():
        if rs not in out:
            continue
        o = out[rs]
        o_ea, o_oa = (o['alt'], o['ref']) if fg else (o['ea'], o['oa'])
        if o_ea == e['alt']:
            by = o['beta']
        elif o_oa == e['alt']:
            by = -o['beta']
        else:
            continue
        if e['beta'] == 0:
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
    Q = sum(wi * (r['ratio'] - b) ** 2 for wi, r in zip(w, rows))
    return dict(n=len(rows), OR=math.exp(b), lo=math.exp(b - 1.96 * se),
                hi=math.exp(b + 1.96 * se), p=2 * (1 - N.cdf(abs(b / se))), Q=Q)

CLAIM = {
    ('0.1', 'FG_ILD'): (60, 1.3792, 1.2958, 1.4679),
    ('0.1', 'UKB_ILD'): (54, 1.3416, 1.2076, 1.4905),
    ('0.1', 'UKB_PF'): (56, 1.2721, 1.1095, 1.4585),
    ('0.01', 'FG_ILD'): (37, 1.3679, 1.2584, 1.4871),
    ('0.2', 'FG_ILD'): (78, 1.3771, 1.3054, 1.4528),
}

print('%-8s %-8s %5s %5s %10s %10s %18s' %
      ('r2', 'outcome', 'n_mine', 'n_claim', 'OR_mine', 'OR_claim', 'CI_mine vs CI_claim'))
print('-' * 96)
for r2 in ('0.01', '0.1', '0.2'):
    ids = clumped_set(r2)
    ra = scan_fg(RA, ids)
    for label, path, fg in [('FG_ILD', ILD, True), ('UKB_ILD', UKB_ILD, False),
                            ('UKB_PF', UKB_PF, False)]:
        out = scan_fg(path, ids) if fg else scan_ukb(path, ids)
        r = ivw(harn(ra, out, fg))
        if not r:
            continue
        key = (r2, label)
        if key in CLAIM:
            nc, oc, lc, hc = CLAIM[key]
            print('%-8s %-8s %5d %5d %10.4f %10.4f  %.3f-%.3f vs %.3f-%.3f' %
                  (r2, label, r['n'], nc, r['OR'], oc, r['lo'], r['hi'], lc, hc))
        else:
            print('%-8s %-8s %5d %5s %10.4f %10s' % (r2, label, r['n'], '-', r['OR'], '-'))
    print()
