# A19 — re-derivation of the four missing enumerable confidence intervals

**Date.** 2026-11-13 (R38 revision). **Status.** Complete; values are recomputed from raw summary statistics, not reconstructed or imputed.

## Why this exists

Revision R37 recorded, truthfully, that four rows of `03_tables/T0c_dense_reproduced.tsv` (UKB ILD and UKB PF at r²<0.01 and r²<0.2) carried no CI fields, and the manuscript stated "we supply no reconstructed interval values". The underlying GWAS summary statistics were in fact available locally, so R38 closes that gap by genuine re-derivation rather than by leaving a hole or inventing numbers.

## Inputs (all present, no network access)

| File | Role |
|---|---|
| `03_tables/T0b_instrument_sets.tsv` | four groups of enumerated rsIDs: r²<0.001 (18), r²<0.01 (36), r²<0.1 (53), r²<0.2 (67); union 85 |
| `E:\DATA\FinnGen_R13\GWAS\finngen_R13_M13_RHEUMA.gz` | RA exposure betas / SE |
| `E:\DATA\FinnGen_R13\GWAS\finngen_R13_ILD_ENDPOINTS.gz` | FinnGen ILD outcome |
| `E:\DATA\FinnGen_R13\GWAS\finngen_R13_IPF.gz` | FinnGen IPF outcome |
| `G:\Gutai 3\coloc_work\gwas_catalog\GCST90018863.h.tsv.gz` | UK Biobank ILD outcome |
| `G:\Gutai 3\coloc_work\gwas_catalog\GCST90018908.h.tsv.gz` | UK Biobank PF outcome |

UKB header fields used: `variant_id`, `rsid`, `beta`, `standard_error`, `effect_allele`, `other_allele`. The scan reads each `.gz` once and keeps only the 85 union rsIDs (85 / 85 / 85 / 78 / 84 rows retained respectively).

## Estimator and how the weighting was fixed

Inverse-variance weighted (IVW) multiplicative random-effects-style point estimate on the enumerated set,
```
beta_IVW = sum(w_i * bx_i * by_i) / sum(w_i * bx_i^2),  se = 1 / sqrt(sum(w_i * bx_i^2))
OR = exp(beta_IVW),  CI = exp(beta_IVW ± 1.96 * se)
```
with allele harmonisation on `effect_allele`/`other_allele` and strand-safe flip.

Two candidate weightings were evaluated:

* **standard** — `w_i = bx_i^2 / sy_i^2` (the `A9_dense_or.py` convention)
* **inverse_variance** — `w_i = 1 / sy_i^2` (the `A2_rederive_primary.py --weight manuscript` convention)

The estimator was required to reproduce **all five already-deposited anchor intervals** to within |ΔOR| ≤ 0.002 and |Δlo|,|Δhi| ≤ 0.003:

| anchor | deposited OR (lo–hi) |
|---|---|
| r²<0.01 FG_ILD | 1.3931 (1.300–1.493) |
| r²<0.1 FG_ILD | 1.4052 (1.328–1.487) |
| r²<0.1 UKB_ILD | 1.2533 (1.140–1.378) |
| r²<0.1 UKB_PF | 1.3094 (1.160–1.478) |
| r²<0.2 FG_ILD | 1.4148 (1.347–1.486) |

Result: **standard** reproduces all five (max |ΔOR| = 0.0, |Δlo| = 0.0001, |Δhi| = 0.0001); **inverse_variance** fails (max 0.0811 / 0.1635 / 0.0079). Only one weighting passes, so the intervals below are not a modelling choice but the unique value consistent with the deposited table. Had neither or both passed, the script emits no interval values at all (fail-closed).

## Re-derived intervals (backfilled into every live product)

| threshold | outcome | n | OR | 95% CI |
|---|---|---|---|---|
| r²<0.01 | UKB_ILD | 35 | 1.2536 | 1.121–1.402 |
| r²<0.01 | UKB_PF | 36 | 1.2418 | 1.075–1.434 |
| r²<0.2 | UKB_ILD | 62 | 1.2931 | 1.192–1.403 |
| r²<0.2 | UKB_PF | 66 | 1.3647 | 1.229–1.515 |

## Products kept in sync

`01_manuscript/RR_MANUSCRIPT_v2.docx` (§3.1 paragraph and Table 3b rows), `03_tables/T0c_dense_reproduced.tsv`, `04_supplementary/SupplementaryTableS5_primary_enumerable.csv`, `05_methods_repro/A16_deposit_instruments.py` (the `REPRO` generator, so a re-run cannot restore the empty fields), `04_supplementary/README_AUDITS.md`, and the pandoc/Word derivatives rebuilt by `RR_build_word_v1.py`.

Machine-readable result: `A19_enumerable_ci_rederived.json`. Reproduce with `F:\python\python.exe A19_enumerable_ci_rederived.py` (about 10–15 min; scans ~4 GB of `.gz`).

## Explicitly not done

No author name, grant number, Synapse accession, repository DOI or reviewer identity was invented; those remain submission-system placeholders. Figure artwork was not redrawn. The 72 reference numbers were not renumbered (see `04_supplementary/VANCOUVER_FIRST_CITATION_AUDIT.md`). No git commit was created.
