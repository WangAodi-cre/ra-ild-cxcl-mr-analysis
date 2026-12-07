# Runtime and random-seed lock

**Project:** Genetic causal structure of RA liability for ILD and testing of circulating CXCL chemokine mediation.
**Generated:** 2026-11-10.
**Purpose:** Reproduce every script under `05_methods_repro/` on a software stack consistent with the submitted analysis.
This file was generated from the actual output of `_env_versions.py` and `_r_versions.R`; local absolute paths are intentionally omitted from this public record.

---

## 1. Interpreters and core scientific stack

| Component | Version | Installation path |
|---|---|---|
| Python | **3.14.7** | `<python-executable>` |
| NumPy | **2.4.6** | package environment |
| pandas | **3.0.5** | package environment |
| SciPy | **1.18.1** | package environment |
| matplotlib | **3.11.1** | package environment |
| Pillow | **12.3.0** | package environment |

## 2. External command-line tools

| Tool | Version | Installation path |
|---|---|---|
| PLINK | **v1.90b7.1 64-bit (18 Oct 2023)** | `<plink-executable>` |
| Rscript | **R 4.6.1** | `<rscript-executable>` |

## 3. R packages

| Package | Version | Purpose |
|---|---|---|
| coloc | **5.2.3** | `coloc.abf`, `coloc.susie` colocalisation and fine-mapping |
| susieR | **0.14.2** | multi-causal-variant fine-mapping |
| data.table | **1.18.6.1** | large-file reading |
| MendelianRandomization | **0.10.0** | MVMR, weighted median and related estimators |
| TwoSampleMR | **0.7.12** | reference implementation for harmonisation |
| MRPRESSO | **1.0** | mediation-layer heterogeneity and outlier screening |

## 4. LD reference

| Item | Value |
|---|---|
| Panel | 1000 Genomes Phase 3, EUR |
| Files | `<ld-reference-basename>.{bed,bim,fam}` |
| Variant count | counted directly from the `.bim` file |
| MAF filter | 0.01 (encoded in the reference filename) |

---

## 5. Random seeds

| Location | Value | Purpose |
|---|---|---|
| `mr_mediation_reweight.py` nonparametric bootstrap | replaced by a deterministic analytic formula | mediation p values use no random draws |
| Indirect-effect 95% CI | **analytic delta method, no random sampling** | deterministic |
| `MRPRESSO::mr_presso()` | **seed = 20261109** | mediation-layer heterogeneity and outlier screening |
| `AUDIT_code_selftest.py` | `np.random.default_rng(7)` / `set.seed(11)` | self-test simulation |
| `AUDIT_selftest2.py` | `set.seed(21)` | self-test simulation |
| Exact permutation test (GSE244596) | **exhaustive enumeration of all 252 5-vs-5 splits** | no seed required |

Indirect-effect intervals are analytic: `mr_mediation_reweight.py` derives z from the two arm p values and combines them analytically; the standard error and 95% CI are delta-method quantities. The full chain is deterministic and uses no Monte-Carlo sampling, consistent with Methods sections 2.3 and 2.9.

---

## 6. PLINK calls (complete instrument-construction parameters)

### 6.1 Sparse set (r²<0.001, n=18), exactly matching the deposited analysis

```powershell
# 1) Take genome-wide-significant FinnGen R13 RA variants, excluding MHC (chr6:25-35 Mb)
#    1,918 non-MHC variants retained
# 2) LD pruning
plink --bfile <REF> --extract RA.nonmhc.gws.snplist `
      --indep-pairwise 2000 1 0.001 --allow-no-sex --out prune_r2_0.001
```

### 6.2 Dense sets (r²<0.01 / 0.1 / 0.2)

```powershell
plink --bfile <REF> --clump RA.assoc `
      --clump-p1 5e-8 --clump-p2 1 `
      --clump-r2 <0.01|0.1|0.2> --clump-kb 10000 --allow-no-sex --out clump_r<R2>
```

The four-threshold instrument rsID table is deposited as `03_tables/T0b_instrument_sets.tsv` (174 rows); the reproducible dense-arm reconstruction is `03_tables/T0c_dense_reproduced.tsv`.

---

## 7. Known reproduction boundaries (recorded as-is)

| Item | Status |
|---|---|
| Sparse instruments, sparse OR, step-1 five proteins, colocalisation, regional χ², reverse MR, MVMR, equal-power controls and mediation MDE | **exactly reproducible from original inputs** |
| Dense instrument counts (60 at r²<0.1, 78 at r²<0.2) | **not reproducible from the deposited code alone**: `--clump` gives 53 / 67; ten `--indep-pairwise` parameter settings did not reproduce the original counts |
| Dense-arm ORs (1.3792 / 1.3771) | reconstructed values are 0.025–0.038 higher; direction and magnitude agree |
| IVW weighting description | corrected to match the code (standard IVW on the Wald-ratio scale, bx²/se²) |

See `09_rigor_audit_20261110/FULL_RIGOR_AND_CODE_AUDIT.md`.

---

## 8. Rerun order

```
A1  → A2  → A3  → A4  → A5  → A6      # original-data recomputation and validation
A7  → A8  → A9  → A10                 # instrument reconstruction and dense arm
A11 → A12 → A13 → A14 → A16           # remaining assertions and depositing
L6_acceptance.py                       # 47 manuscript acceptance checks
```

Estimated runtime is approximately 90 minutes, mainly from repeated scans of 767 MB FinnGen GWAS files and 350 MB protein files; `A7_dense/` caches PLINK intermediates.

---

## 9. R36 revision record (2026-11-12)

- Figures were re-rendered at 180 mm double-column width, 300 dpi, with editable SVG/PDF panel labels.
- Figure 3/4 export mapping was corrected (`make_fig3.py` exports Fig4, `make_fig4.py` exports Fig3).
- MVMR conditional F was recomputed using the Sanderson–Windmeijer definition (exposure-z scale, uncentered): conditional F(RA)=11.10 and F(smoking)=25.54.
- `INPUT_FINGERPRINTS.tsv` was rebuilt with 20 real SHA-256 digests; no PENDING_LOCAL_FETCH placeholder remains.
- SI entity `SupplementaryTableS5_primary_enumerable.csv` was added.
- The reference list was reorganised in citation order.

---

## Synchronisation note (2026-12-06)

This document has been synchronised with the final submission package. Legacy directory names are retained only for provenance; the deposited analysis files are under `04_Reproducibility/` and `08_Analysis_Results/`. The code release is `https://github.com/WangAodi-cre/ra-ild-cxcl-mr-analysis` tag v1.2.4, dated 6 December 2026. No local absolute paths are included.
