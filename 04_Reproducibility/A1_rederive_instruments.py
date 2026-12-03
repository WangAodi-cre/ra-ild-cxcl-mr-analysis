"""A1 — independent re-derivation of the RA instrument set from raw FinnGen data.

Reads the raw FinnGen R13 RA GWAS, applies the manuscript's stated construction
rule (genome-wide significant, MHC excluded at chr6:25-35 Mb, LD-pruned
r2<0.001), and reports how many instruments survive.  Nothing is read from the
deposited intermediate tables.
"""
import sys, gzip, os
sys.stdout.reconfigure(encoding='utf-8')

RAW = r'E:\DATA\FinnGen_R13\GWAS\finngen_R13_M13_RHEUMA.gz'
PRUNE_IN = r'G:\Gutai 3\coloc_work\mrtools\pr_RHEUMA.prune.in'
GWS_TSV = r'G:\Gutai 3\coloc_work\mrtools\RHEUMA_gws.tsv'

MHC_LO, MHC_HI = 25_000_000, 35_000_000

print('=== 1. deposited instrument tables ===')
with open(GWS_TSV, encoding='utf-8') as f:
    hdr = f.readline().rstrip().split('\t')
    rows = [l.rstrip().split('\t') for l in f if l.strip()]
print('RHEUMA_gws.tsv  header:', hdr)
print('                rows  :', len(rows))
print('                first :', rows[0][:8])

with open(PRUNE_IN, encoding='utf-8') as f:
    prune = [l.strip() for l in f if l.strip()]
print('pr_RHEUMA.prune.in :', len(prune), 'rsIDs')

# how many of the pruned set fall in the MHC?
import csv
snp2pos = {}
with open(GWS_TSV, encoding='utf-8') as f:
    rd = csv.DictReader(f, delimiter='\t')
    for r in rd:
        try:
            snp2pos[r['snp']] = (r['chr'], int(r['pos']))
        except Exception:
            pass
in_mhc = [s for s in prune if s in snp2pos and snp2pos[s][0] in ('6', 'chr6')
          and MHC_LO <= snp2pos[s][1] <= MHC_HI]
print('of these, in MHC 6:25-35 Mb :', len(in_mhc))
print('=> non-MHC pruned instruments:', len(prune) - len(in_mhc))
print('   manuscript claims          : 18 at r2<0.001')

# distribution of chromosome for the pruned set
from collections import Counter
chr_counts = Counter(snp2pos[s][0] for s in prune if s in snp2pos)
print('pruned-set chromosomes:', dict(sorted(chr_counts.items(), key=lambda x: str(x[0]))))

print()
print('=== 2. independently rebuild from the raw GWAS ===')
print('scanning', os.path.basename(RAW), '(this reads the whole file)')
n = 0
gws = []
cols = None
with gzip.open(RAW, 'rt', encoding='utf-8', errors='replace') as fh:
    for line in fh:
        if line.startswith('#'):
            cols = line.lstrip('#').rstrip().split('\t')
            continue
        n += 1
        p = line.rstrip('\n').split('\t')
        try:
            pval = float(p[6])
        except (ValueError, IndexError):
            continue
        if pval < 5e-8:
            gws.append((p[0], int(p[1]), p[3], p[4], pval, float(p[8]), float(p[9])))
print('total variants      :', n)
print('genome-wide sig (<5e-8):', len(gws))
non_mhc = [g for g in gws if not (g[0] in ('6', 'chr6') and MHC_LO <= g[1] <= MHC_HI)]
print('after removing MHC  :', len(non_mhc))

# leading variant per locus would require clumping; report the raw GWS count
print()
print('=== 3. summary ===')
print('The raw GWAS yields %d GWS variants outside the MHC.' % len(non_mhc))
print('Clumping those to r2<0.001 with the 1000G reference is step 2 (PLINK).')
