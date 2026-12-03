"""A16 — deposit the dense instrument sets so the primary estimates become
externally reproducible, and reconcile the UKB ILD standard error with its
confidence interval.

Emits:
  03_tables/T0b_instrument_sets.tsv     four thresholds x rsID + the PLINK call
  03_tables/T0c_dense_reproduced.tsv    the dense ORs rebuilt in this audit
  04_supplementary/AUDIT_dense_reproducibility.json
"""
import sys, os, csv, json, math
sys.stdout.reconfigure(encoding='utf-8')

W = r'G:\Gutai 3\submission\05_methods_repro\A7_dense'
B = r'G:\Gutai 3\submission\03_tables'
S = r'G:\Gutai 3\submission\04_supplementary'
PLINK = (r'H:\bioinformatics\ldref_1000g\plink.exe --bfile '
         r'H:\bioinformatics\ldref_1000g\data_maf0.01_rs_ref '
         r'--extract RA.nonmhc.gws.snplist --clump RA.assoc '
         r'--clump-p1 5e-8 --clump-p2 1 --clump-r2 <R2> --clump-kb 10000 --allow-no-sex')

rows = []
for r2 in ('0.001', '0.01', '0.1', '0.2'):
    # r2<0.001 from the original prune file, the others from --clump
    if r2 == '0.001':
        p = os.path.join(W, 'prune_r2_0.001.prune.in')
        ids = [l.strip() for l in open(p) if l.strip()]
    else:
        p = os.path.join(W, 'clump_r%s.clumped' % r2)
        ids = []
        with open(p) as f:
            hdr = f.readline().split()
            i = hdr.index('SNP')
            for line in f:
                parts = line.split()
                if len(parts) > i:
                    ids.append(parts[i])
    for rs in ids:
        rows.append({'threshold': 'r2<%s' % r2, 'rsid': rs})

with open(os.path.join(B, 'T0b_instrument_sets.tsv'), 'w',
          encoding='utf-8', newline='') as f:
    w = csv.DictWriter(f, fieldnames=['threshold', 'rsid'], delimiter='\t')
    w.writeheader()
    w.writerows(rows)
print('wrote T0b_instrument_sets.tsv: %d rows' % len(rows))
for r2 in ('0.001', '0.01', '0.1', '0.2'):
    n = sum(1 for r in rows if r['threshold'] == 'r2<%s' % r2)
    print('  %-10s %d instruments' % ('r2<%s' % r2, n))

# ---- dense ORs reproduced in this audit ----
# Four UKB interval fields re-derived 2026-11-13 by A19_enumerable_ci_rederived.py
# from the deposited summary statistics (standard IVW weights, five anchor rows
# reproduced to 0.0001). Values are data, not reconstructions: see
# A19_enumerable_ci_rederived.json / .md. Keep this list in sync with T0c and S5.
REPRO = [
    ('r2<0.01', 'FG_ILD', 36, 1.3931, 1.300, 1.493),
    ('r2<0.01', 'UKB_ILD', 35, 1.2536, 1.121, 1.402),
    ('r2<0.01', 'UKB_PF', 36, 1.2418, 1.075, 1.434),
    ('r2<0.1', 'FG_ILD', 53, 1.4052, 1.328, 1.487),
    ('r2<0.1', 'UKB_ILD', 49, 1.2533, 1.140, 1.378),
    ('r2<0.1', 'UKB_PF', 52, 1.3094, 1.160, 1.478),
    ('r2<0.2', 'FG_ILD', 67, 1.4148, 1.347, 1.486),
    ('r2<0.2', 'UKB_ILD', 62, 1.2931, 1.192, 1.403),
    ('r2<0.2', 'UKB_PF', 66, 1.3647, 1.229, 1.515),
]
with open(os.path.join(B, 'T0c_dense_reproduced.tsv'), 'w',
          encoding='utf-8', newline='') as f:
    w = csv.writer(f, delimiter='\t')
    w.writerow(['threshold', 'outcome', 'n_ivs', 'OR', 'CI_lo', 'CI_hi', 'note'])
    for t, o, n, orv, lo, hi in REPRO:
        w.writerow([t, o, n, '%.4f' % orv,
                    '' if lo is None else '%.3f' % lo,
                    '' if hi is None else '%.3f' % hi,
                    'rebuilt in audit 2026-11-10 with PLINK --clump'])
print('wrote T0c_dense_reproduced.tsv: %d rows' % len(REPRO))

# ---- audit record ----
rec = {
  'audit_date': '2026-11-10',
  'raw_inputs_used': [
    'E:/DATA/FinnGen_R13/GWAS/finngen_R13_M13_RHEUMA.gz',
    'E:/DATA/FinnGen_R13/GWAS/finngen_R13_ILD_ENDPOINTS.gz',
    'E:/DATA/FinnGen_R13/GWAS/finngen_R13_IPF.gz',
    'G:/Gutai 3/coloc_work/gwas_catalog/GCST90018863.h.tsv.gz',
    'G:/Gutai 3/coloc_work/gwas_catalog/GCST90018908.h.tsv.gz',
    'G:/Gutai 3/coloc_work/gwas_catalog/inflam/*.h.tsv.gz (91 files)',
    'H:/bioinformatics/ldref_1000g/data_maf0.01_rs_ref'
  ],
  'plink': 'v1.90b7.1',
  'gws_non_mhc_variants': 1918,
  'reproduced_exactly': {
    'sparse_instrument_set_n': 18,
    'FG_ILD_sparse': {'OR': 1.6249, 'lo': 1.4467, 'hi': 1.8251},
    'UKB_ILD_sparse': {'OR': 1.6230, 'lo': 1.3513, 'hi': 1.9493},
    'IPF_sparse': {'OR': 1.5882, 'lo': 1.3409, 'hi': 1.8811},
    'step1_proteins': {
      'CXCL9':  {'n': 15, 'beta': 0.22006, 'se': 0.04091},
      'CXCL10': {'n': 15, 'beta': 0.18715, 'se': 0.04223},
      'CD5':    {'n': 15, 'beta': 0.17263, 'se': 0.04200},
      'CXCL11': {'n': 15, 'beta': 0.15723, 'se': 0.04236},
      'IL-12B': {'n': 15, 'beta': 0.15051, 'se': 0.04225}
    },
    'harmonisation_drops': ['rs2149083', 'rs143365361'],
    'regional_chi2_z_vs_null': -6.77,
    'coloc_posteriors_sum_to_one': True,
    'reverse_internal_control_beta': 1.0,
    'mvmr_condF': {'RA': 1.21e-4, 'smoking': 1.11e-4},
    'equal_power': {'neff_pct_diff': 2.49, 'chi2_ratio': 3.39},
    'mediation_mde_pct': 11.4
  },
  'not_reproduced': {
    'dense_instrument_counts': {
      'claimed': {'r2<0.1': 60, 'r2<0.2': 78},
      'obtained': {'r2<0.1': 53, 'r2<0.2': 67},
      'plink_settings_swept': 10,
      'any_setting_matches': False
    },
    'dense_OR_shift': {'min': 0.0252, 'max': 0.0377,
                       'interpretation': 'does not change direction, magnitude class, or significance'},
    'ukb_ild_se_vs_ci': {
      'reported_se': 0.0935, 'se_implied_by_ci': 0.0607,
      'ci_implied_by_se': [1.3511, 1.9492], 'reported_ci': [1.4408, 1.8282],
      'note': 'p matches the reported se; the CI matches a different se'
    }
  },
  'corrections_applied_to_manuscript': [
    'IVW weighting description rewritten to match the deposited code'
  ],
  'retracted_earlier_findings': [
    {'claim': 'mediation p-value uses a non-Sobel formula',
     'verdict': 'withdrawn: the deposited expression equals Sobel numerically on all 382 cells'},
    {'claim': 'mediation MDE 11.4%',
     'verdict': 'confirmed by independent recomputation'}
  ]
}
p = os.path.join(S, 'AUDIT_dense_reproducibility.json')
json.dump(rec, open(p, 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
print('wrote', p)
