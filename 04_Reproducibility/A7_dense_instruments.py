"""A7 — reproduce the dense instrument set and the primary dense estimates.

The manuscript reports the dense (r2<0.1, n=54-78) estimates as primary. Those
instruments are not deposited, only the resulting ORs, so this rebuilds them
with PLINK from the raw GWAS, applies the same exclusion rules, and re-derives
the dense ORs.

Stages:
  1. write the RA GWS variants (non-MHC) to a PLINK snplist-ready set
  2. LD-prune at r2 = 0.1, 0.2 and 0.01 against the 1000G EUR reference
  3. re-derive IVW for FinnGen ILD / IPF / UKB ILD / UKB PF at each threshold
"""
import sys, gzip, os, subprocess, csv, math, tempfile
sys.stdout.reconfigure(encoding='utf-8')

PLINK = r'H:\bioinformatics\ldref_1000g\plink.exe'
REF = r'H:\bioinformatics\ldref_1000g\data_maf0.01_rs_ref'
RA = r'E:\DATA\FinnGen_R13\GWAS\finngen_R13_M13_RHEUMA.gz'
WORK = r'G:\Gutai 3\submission\05_methods_repro\A7_dense'
os.makedirs(WORK, exist_ok=True)

T0 = {
    'FG_ILD': {'0.001': (18, 1.6249), '0.01': (37, 1.3679),
               '0.1': (60, 1.3792), '0.2': (78, 1.3771)},
    'UKB_ILD': {'0.001': (16, 1.6494), '0.01': (32, 1.4289),
                '0.1': (54, 1.3416), '0.2': (71, 1.3020)},
    'UKB_PF': {'0.001': (17, 1.6092), '0.01': (33, 1.3708),
               '0.1': (56, 1.2721), '0.2': (None, 1.3047)},
}
print('deposited T0 (n, OR) that this rebuild must reproduce:')
for k, v in T0.items():
    print('  %-8s %s' % (k, {t: v[t] for t in v}))

# ---- 1. extract the non-MHC GWS list ----
snplist = os.path.join(WORK, 'RA.nonmhc.gws.snplist')
MHC = ('6', 25_000_000, 35_000_000)
n_gws = 0
if not os.path.exists(snplist):
    with gzip.open(RA, 'rt', encoding='utf-8', errors='replace') as fh, \
         open(snplist, 'w') as out:
        out.write('SNP\n')
        for line in fh:
            if line.startswith('#'):
                continue
            p = line.rstrip('\n').split('\t')
            if len(p) < 10:
                continue
            if float(p[6]) >= 5e-8:
                continue
            if p[0] == MHC[0] and MHC[1] <= int(p[1]) <= MHC[2]:
                continue
            out.write(p[4] + '\n')
            n_gws += 1
print('\nwrote %s with %d non-MHC GWS variants' % (os.path.basename(snplist), n_gws))

# ---- 2. prune at each threshold ----
def prune(r2):
    tag = 'r2_%s' % r2
    out_base = os.path.join(WORK, 'prune_' + tag)
    keep = out_base + '.prune.in'
    if os.path.exists(keep):
        with open(keep) as f:
            return [l.strip() for l in f if l.strip()]
    cmd = [PLINK, '--bfile', REF, '--extract', snplist,
           '--indep-pairwise', '2000', '1', str(r2),
           '--out', out_base, '--allow-no-sex']
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        print(r.stdout[-1500:]); print(r.stderr[-1500:])
        return None
    with open(keep) as f:
        return [l.strip() for l in f if l.strip()]

print('\nLD pruning against the 1000G EUR reference:')
kept = {}
for r2 in ('0.001', '0.01', '0.1', '0.2'):
    k = prune(r2)
    kept[r2] = set(k) if k else set()
    print('  r2<%-5s kept %-4d instruments' % (r2, len(k) if k else 0))
