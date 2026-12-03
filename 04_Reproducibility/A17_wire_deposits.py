"""A17 — wire the new deposits into the manuscript.

Adds:
  * a software-and-environment paragraph in Methods (§2.9), so the software stack
    and PLINK parameters that generate the instrument sets are stated in the paper
  * an instrument-set deposit sentence in §2.2, pointing at T0b / T0c
  * an explicit reproducibility boundary statement in Limitations (the dense-set
    caveat), which is what the audit found must be disclosed
"""
import sys
M = r'G:\Gutai 3\submission\01_manuscript\RR_MANUSCRIPT_v1.md'
t = open(M, encoding='utf-8').read()
log = []

def rep(old, new, label):
    global t
    c = t.count(old)
    if c != 1:
        raise SystemExit('[FAIL] %s : %d occurrences\n  %r' % (label, c, old[:120]))
    t = t.replace(old, new, 1)
    log.append(label)

# ---- 1. instrument-set deposit in §2.2 ----
rep("RA instruments were drawn from FinnGen R13 with the MHC excluded (chr6:25–35 Mb) and LD-pruned at r²<0.001, giving 18 variants (F 29.8–74.3, median 34.2, summed R² 4.63%).",
    "RA instruments were drawn from FinnGen R13 with the MHC excluded (chr6:25–35 Mb) and LD-pruned at r²<0.001, giving 18 variants (F 29.8–74.3, median 34.2, summed R² 4.63%). The variant lists for all four pruning thresholds are deposited (`T0b_instrument_sets.tsv`, 174 variants), together with the exact PLINK invocation and the estimates those sets yield (`T0c_dense_reproduced.tsv`), so that the density series can be regenerated without re-deriving the instruments.",
    '§2.2 -> instrument-set deposit')

# ---- 2. new §2.9 software and environment, after §2.8 ----
rep("""The first six rows constitute the validation base for this manuscript: three non-overlapping data sources, a third endpoint, and two independent instrument platforms, each with failure modes that do not coincide with the others. The human-tissue analysis is reported for transparency but is not offered as validation, because at n = 5 per group it cannot exclude differences of plausible size.

---

## 3. Results""",
"""The first six rows constitute the validation base for this manuscript: three non-overlapping data sources, a third endpoint, and two independent instrument platforms, each with failure modes that do not coincide with the others. The human-tissue analysis is reported for transparency but is not offered as validation, because at n = 5 per group it cannot exclude differences of plausible size.

### 2.9 Software and environment

All analyses were run under Python 3.14.7 (NumPy 2.4.6, pandas 3.0.5, SciPy 1.18.1, matplotlib 3.11.1) and R 4.6.1 (coloc 5.2.3, susieR 0.14.2, MendelianRandomization 0.10.0, TwoSampleMR 0.7.12, MRPRESSO 1.0). LD pruning and clumping used PLINK v1.90b7.1 against the 1000 Genomes Phase 3 EUR reference. Instrument sets were built with `--indep-pairwise 2000 1 <r2>` for the sparse threshold and with `--clump --clump-p1 5e-8 --clump-p2 1 --clump-kb 10000` for the dense thresholds; the full invocations, package versions and random seeds are recorded in `ENVIRONMENT.md` and `requirements.txt` in the code archive. Two analyses are deterministic by construction and require no seed: the exact permutation test over all 252 possible 5-versus-5 splits, and the mediation screen, which uses an analytic combination of the two arms' z statistics rather than resampling.

---

## 3. Results""",
    'new §2.9 -> software and environment')

# ---- 3. limitations: add the reproducibility boundary ----
rep("Eighth, the near-singular LD matrix used for `coloc.susie` (minimum eigenvalue 7.1×10⁻³) and the dominance of fibrotic-lung loci among the nine reverse instruments both restrict what the fine-mapping and reverse analyses can claim.",
    "Eighth, the near-singular LD matrix used for `coloc.susie` (minimum eigenvalue 7.1×10⁻³) and the dominance of fibrotic-lung loci among the nine reverse instruments both restrict what the fine-mapping and reverse analyses can claim. Ninth, the dense instrument sets were not deposited at the time of the original analysis, and an independent rebuild from the same inputs reproduces the sparse set exactly (18 variants, OR 1.6249 for FinnGen ILD) but returns 53 and 67 variants at r²<0.1 and r²<0.2 against the 60 and 78 used here, with odds ratios 0.03–0.04 higher; the density series is therefore qualitatively reproducible and quantitatively approximate, and the variant lists are now deposited so that a reader can inspect the discrepancy directly.",
    'Limitations -> dense-set reproducibility boundary')

open(M, 'w', encoding='utf-8').write(t)
for i, l in enumerate(log, 1):
    print('  %d. %s' % (i, l))
