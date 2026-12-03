"""A8 — find the PLINK parameters that reproduce the deposited dense-set counts.

The r2<0.001 set reproduces exactly (18).  The dense sets (37/60/78 claimed vs
30/54/65 obtained with `--indep-pairwise 2000 1 r2`) do not, so this sweeps
window/step settings and also tries `--clump`, and reports which setting - if
any - regenerates the deposited instrument counts.
"""
import sys, os, subprocess
sys.stdout.reconfigure(encoding='utf-8')

PLINK = r'H:\bioinformatics\ldref_1000g\plink.exe'
REF = r'H:\bioinformatics\ldref_1000g\data_maf0.01_rs_ref'
WORK = r'G:\Gutai 3\submission\05_methods_repro\A7_dense'
SNPLIST = os.path.join(WORK, 'RA.nonmhc.gws.snplist')

CLAIM = {'0.01': 37, '0.1': 60, '0.2': 78}
BASE = {'0.001': 18}

print('deposited counts: r2<0.001=18, r2<0.01=37, r2<0.1=60, r2<0.2=78')
print('my --indep-pairwise 2000 1: 18 / 30 / 54 / 65\n')

WINDOWS = [('50', '5'), ('100', '10'), ('250', '1'), ('500', '1'),
           ('1000', '1'), ('1000', '10'), ('2000', '1'), ('5000', '1'),
           ('10000', '1'), ('50000', '1')]

print('%-14s %-14s %8s %8s %8s' % ('window(kb)', 'step', 'r2<0.01', 'r2<0.1', 'r2<0.2'))
print('-' * 60)
hits = []
for win, step in WINDOWS:
    got = {}
    ok = True
    for r2 in ('0.01', '0.1', '0.2'):
        out = os.path.join(WORK, 'w%s_s%s_r%s' % (win, step, r2))
        keep = out + '.prune.in'
        if not os.path.exists(keep):
            cmd = [PLINK, '--bfile', REF, '--extract', SNPLIST,
                   '--indep-pairwise', win, step, r2, '--out', out, '--allow-no-sex']
            r = subprocess.run(cmd, capture_output=True, text=True)
            if r.returncode != 0:
                ok = False
                break
        with open(keep) as f:
            got[r2] = len([l for l in f if l.strip()])
    if not ok:
        print('%-14s %-14s   failed' % (win, step))
        continue
    mark = ''
    if got['0.01'] == CLAIM['0.01'] and got['0.1'] == CLAIM['0.1'] and got['0.2'] == CLAIM['0.2']:
        mark = '  <== EXACT MATCH'
        hits.append((win, step))
    elif abs(got['0.1'] - CLAIM['0.1']) <= 2:
        mark = '  <~ close on r2<0.1'
    print('%-14s %-14s %8d %8d %8d%s' % (win, step, got['0.01'], got['0.1'], got['0.2'], mark))

if not hits:
    print('\nNo --indep-pairwise setting reproduces the deposited counts.')

# ---- try --clump, which uses the reference as the LD panel ----
print('\n--- --clump with the same reference ---')
assoc = os.path.join(WORK, 'RA.assoc')
if not os.path.exists(assoc):
    import gzip
    RA = r'E:\DATA\FinnGen_R13\GWAS\finngen_R13_M13_RHEUMA.gz'
    MHC = ('6', 25_000_000, 35_000_000)
    with gzip.open(RA, 'rt', encoding='utf-8', errors='replace') as fh, open(assoc, 'w') as out:
        out.write('SNP\tP\n')
        for line in fh:
            if line.startswith('#'):
                continue
            p = line.rstrip('\n').split('\t')
            if len(p) < 10:
                continue
            pv = float(p[6])
            if pv >= 5e-8:
                continue
            if p[0] == MHC[0] and MHC[1] <= int(p[1]) <= MHC[2]:
                continue
            out.write('%s\t%.6e\n' % (p[4], pv))
    print('  wrote assoc for clumping')

for r2 in ('0.01', '0.1', '0.2'):
    out = os.path.join(WORK, 'clump_r%s' % r2)
    cmd = [PLINK, '--bfile', REF, '--clump', assoc,
           '--clump-p1', '5e-8', '--clump-p2', '1',
           '--clump-r2', r2, '--clump-kb', '10000',
           '--out', out, '--allow-no-sex']
    r = subprocess.run(cmd, capture_output=True, text=True)
    clumped = out + '.clumped'
    if r.returncode == 0 and os.path.exists(clumped):
        n = 0
        with open(clumped) as f:
            for line in f:
                if line.startswith('CHR'):
                    continue
                if line.strip():
                    n += 1
        print('  --clump r2<%-6s -> %-4d clusters   (claimed %s)' % (r2, n, CLAIM.get(r2, 18)))
    else:
        print('  --clump r2<%-6s -> failed' % r2)
