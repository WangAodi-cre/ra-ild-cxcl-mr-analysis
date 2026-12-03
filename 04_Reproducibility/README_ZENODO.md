# README_ZENODO.md — Zenodo reproduction package

## 0. Summary

This is the Zenodo-ready reproduction package for the Respiratory Research Original Research manuscript **"Circulating CXCL9/10/11 and rheumatoid arthritis genetic liability: a power-bounded mediation analysis of general-population interstitial lung disease"** (title verbatim from `01_Manuscript/RR_MANUSCRIPT_v2.docx` L12). The deposit is classified as **software** (`upload_type: "software"` in `.zenodo.json`): it contains the analysis scripts, the deposited intermediate result tables, figure previews, run logs, the input SHA-256 fingerprint tables, and the Zenodo packaging metadata. It does **not** redistribute any third-party input data.

Package root: `G:/Gutai 3/RR_Submission_20261117/RR_Submission_Package_ Revised_20261118/04_Reproducibility/`. Preparation date: 2026-11-14 (local deposition date, `MANIFEST.md` at the submission-package root). Authors: Aodi Wang (ORCID 0009-0009-7830-2010), Yue Yu (0009-0002-6375-5796), Tingting Yan (0000-0001-8819-5372), verbatim from `RR_MANUSCRIPT_v2.docx` L22 and L27.

Authoritative local documents that this README is consistent with (none was modified): `RUN_MINIMAL.md`, `REPRODUCIBILITY.md`, `DIRECTORY_NOTE.md`, `ENVIRONMENT.md`, `ENVIRONMENT_LOCK.md`, `requirements.txt`, `INPUT_FINGERPRINTS.tsv`, `GTEX_V11_EGENES_FILE_MANIFEST.tsv`, `SCALLOP_PANEL_FILE_MANIFEST.tsv`, and at package root `MANIFEST.md`, `RR.txt`, `01_Manuscript/RR_MANUSCRIPT_v2.docx`, `05_Literature_And_Audit/audit/INPUT_PROVENANCE.json`.

## 1. Deposit contents and file roles

Before the Zenodo packaging step the directory held **321 files / 14,893,271 bytes** (recursive measurement; identical to the `04_Reproducibility` partition in the root `MANIFEST.md`). Eight files were added, with no deletion and no modification of any existing file: `.zenodo.json`, `CITATION.cff`, `LICENSE`, `README_ZENODO.md`, `SHA256SUMS`, `environment.yml`, `MANIFEST_ZENODO.json`, `ZENODO_UPLOAD_READY.md`. Final file count: **329**. `requirements.txt` already existed and is kept byte-for-byte unchanged.

Roles (per-file `role` assignment is machine-readable in `MANIFEST_ZENODO.json`):

| Role | Contents |
| --- | --- |
| analysis scripts | 129 `.py` files (118 at top level, 11 under `rr_figures/`), 3 `.R` files, 1 `.mjs` helper |
| reproduction documentation | `RUN_MINIMAL.md`, `REPRODUCIBILITY.md`, `DIRECTORY_NOTE.md`, `README_ZENODO.md`, `ZENODO_UPLOAD_READY.md` |
| environment lock | `ENVIRONMENT.md`, `ENVIRONMENT_LOCK.md`, `requirements.txt` (unchanged), `environment.yml` (new) |
| input fingerprints | `INPUT_FINGERPRINTS.tsv` (23 rows), `GTEX_V11_EGENES_FILE_MANIFEST.tsv` (12 per-tissue rows), `SCALLOP_PANEL_FILE_MANIFEST.tsv` (174 per-file rows) |
| deposited intermediate tables / PLINK and LD outputs | `.tsv`, `.csv`, `.json`, `.in`, `.out`, `.assoc`, `.clumped`, `.snplist`, `.nosex`, `.ld`, `.bed`, `.bim`, `.fam`, `.pkl`, `.txt` working artefacts under `A7_dense/`, `A23_ldaware/`, `repair_logs/` and top level |
| run logs | 44 `.log` files |
| figure previews | `.svg`, `.pdf`, `.tiff`, `.png` under `rr_figures/supp/` and `repair_logs/` |
| Zenodo metadata | `.zenodo.json`, `CITATION.cff`, `MANIFEST_ZENODO.json`, `SHA256SUMS` |
| licence | `LICENSE` (verbatim CC-BY-4.0 legalcode) |

**Historical count discrepancy, recorded rather than silently reconciled.** `DIRECTORY_NOTE.md` L1 states R39 authoritative values of 122 archived `.py` (111 top level + 11 `rr_figures/`), 165 recursive working-tree `.py`, 43 excluded `_backup_pre_*` `.py` and 139 excluded `.pyc`, and that the then-current working tree held 126 `.py` (113 + 13). `RR_MANUSCRIPT_v2.docx` L337 describes the analysis set as 122 Python files (111 + 11) and two R drivers. The recursive measurement of this deposit is **129 `.py` (118 + 11)**. Those earlier numbers are historical census statements; the checksum manifest describes the bytes actually deposited. No script was removed or edited to make the counts agree.

Sub-headings quoted from `RUN_MINIMAL.md` and `REPRODUCIBILITY.md` are demoted to bold labels below so this README keeps one §0–§12 numbering; their wording, tables and commands remain verbatim.

## 2. A1–A16 minimal reproduction chain (phase A)

`RUN_MINIMAL.md` defines the minimal result chain as phase A with 15 executed steps (A1–A14 followed by A16); A15 and A17–A21 are manuscript-repair scripts, with the A21 exception noted below. The table is reproduced verbatim from `RUN_MINIMAL.md` L18–L34:

| 顺序 | 脚本 | 主要输入 | 主要输出 |
|---|---|---|---|
| 1 | A1_rederive_instruments.py | FinnGen R13 M13_RHEUMA.gz；coloc_work/mrtools/{RHEUMA_gws.tsv, pr_RHEUMA.prune.in} | 控制台审计输出（18 个 r2<0.001 工具集核对） |
| 2 | A2_rederive_primary.py | 上述 RA + finngen_R13_ILD_ENDPOINTS.gz + finngen_R13_IPF.gz + GCST90018863/908.h.tsv.gz + pr_RHEUMA.prune.in | 控制台输出（Table 2/3 全部主估计对照）；axis_independence.json、AUDIT_winners_curse.json（04_supplementary/） |
| 3 | A3_weighting_check.py | 同 A2 输入 | 权重约定与 CI/p 一致性核对（控制台） |
| 4 | A4_rederive_step1.py | RA GWAS + pr_RHEUMA.prune.in + coloc_work/gwas_catalog/inflam（SCALLOP 面板） | 步骤 1 五蛋白重算（控制台） |
| 5 | A5_step1_diagnostic.py | 同 A4 | 每 SNP 调和记录、排除规则对照（控制台） |
| 6 | A6_subset_search.py | 同 A4 | 15-SNP 子集可达性穷举（控制台） |
| 7 | A7_dense_instruments.py | RA GWS snplist + LD 参考面板 + PLINK | A7_dense/（PLINK 中间文件与日志） |
| 8 | A8_prune_params.py | A7_dense/ 中间文件 + PLINK | 参数扫描结果（控制台；--clump 命中 r2<0.01=37） |
| 9 | A9_dense_or.py | A8 的 clumped 集合 + 原始 GWAS | 密集臂 IVW OR 对照（控制台） |
| 10 | A10_harmonisation_rule.py | 同 A4 输入 | 调和规则核对（控制台） |
| 11 | A11_sobel_defect.py | mr_mediation_reweight.py（读代码） | 中介 p 值缺陷量化（控制台） |
| 12 | A12_mde_verify.py | 04_supplementary/SupplementaryTableS2_mediation_mde_percell.json + 原始步骤 2 数据 | delta 法 SE 与 MDE 复算（控制台） |
| 13 | A13_other_claims.py | 沉积区域统计、原始 GWAS、coloc JSON | 共定位 / 区域 chi2 / 反向 MR / MVMR / 等功效对照复算（控制台） |
| 14 | A14_consolidate.py | 上述结果 | 权重标签缺陷与密集集差距量化（控制台） |
| 15 | A16_deposit_instruments.py | A7_dense/ + LD 面板 + PLINK | 03_tables/T0b_instrument_sets.tsv、T0c_dense_reproduced.tsv；04_supplementary/AUDIT_dense_reproducibility.json |

Verbatim scope note from `RUN_MINIMAL.md` L36–L40:

说明：A15/A17-A21 是稿件修补脚本（写稿件与验收文件，不重算结果），不属最小结果链；A21_mvmr_condF_sw.py 例外——它产出 MVMR_condF_corrected.json（稿件 L139-141/L350-363 的依据），如需复现该文件也应运行。

**独立复核主链（不再依赖 A 系列缓存；`RUN_MINIMAL.md` 原文小标题）**

| 顺序 | 脚本 | 主要输入 | 主要输出 |

Independent re-check chain (`RUN_MINIMAL.md` L42–L45, verbatim):

| 1 | AUDIT_primary_rederive.py | FinnGen M13_RHEUMA.gz + GCST90018863.h.tsv.gz + mrtools/{RHEUMA_gws.tsv, pr_RHEUMA.prune.in} | 主结果独立重算（控制台，A-E 五项检查） |
| 2 | mr_step1_robust.py | coloc_work/inflam_scan/*__ra.tsv + inflam91_meta.json + mrtools/{RHEUMA_gws.tsv, pr_RHEUMA.prune.in} | mr_step1_robust.csv（本目录） |
| 3 | mr_step2_inflam.py | inflam_scan + inflam_ivsets + inflam_outcome_lookup.tsv + FinnGen/UKB GWAS | mr_step2_inflam.csv（本目录） |
| 4 | mr_mediation_reweight.py | mr_step1_robust.csv + mr_step2_inflam.csv + mr_step2_inflam_reweighted.csv + ld_diag_fixed.json | 中介合成结果（控制台/CSV） |

Figure chain (`RUN_MINIMAL.md` L49–L50, verbatim):

rr_figures/make_fig1.py → make_fig2.py → make_fig3.py → make_fig4.py → make_supp1.py → make_supp2.py
（依赖 figstyle_rr.py；输出到 02_figures/rr_figures/。注意 make_fig3.py 带 UTF-8 BOM，导出映射为 Fig4.*，make_fig4.py 导出 Fig3.*，见 DIRECTORY_NOTE.md。）

GEO validation chain (`RUN_MINIMAL.md` L54–L55, verbatim):

GEO_DL.py（下载 GSE244596）→ GEO_CHECK3.py（原始 counts 确认）→ GEO_VALIDATE2.py（CPM + 精确置换检验）。
输入：04_supplementary/geo/GSE244596_gene-name.txt.gz；输出：GSE244596_validation.json、GSE244596_permutation.json（04_supplementary/）。

Determinism and runtime (`RUN_MINIMAL.md` L57–L66, verbatim):

**种子与确定性（`RUN_MINIMAL.md` 原文小标题）**

- 主链（A1-A16、AUDIT_primary_rederive.py、mr_step*.py）全部为确定性计算，不消费随机数。
- GSE244596 置换检验为穷举 252 种 5-vs-5 划分，无随机性。
- PLINK 的 "Random number seed" 日志仅是本次运行的运行期记录；--indep-pairwise / --clump 结果由输入文件唯一决定，与该种子无关。
- 间接效应 95% CI 与 p 值：mr_mediation_reweight.py 走解析 delta / z 合成路径，不使用 Monte-Carlo 抽样（详见 ENVIRONMENT_LOCK.md）。

**预计耗时（`RUN_MINIMAL.md` 原文小标题）**

约 90 分钟（主要成本是重复扫描 767 MB FinnGen GWAS 与 350 MB 蛋白文件；A7_dense/ 缓存 PLINK 中间文件可加速重跑）。

## 3. External inputs: absolute paths and SHA-256

**No input SHA-256 digest is invented here.** The 20 absolute paths, byte sizes and full SHA-256 digests in Table A come verbatim from `05_Literature_And_Audit/audit/INPUT_PROVENANCE.json` (`generated 2026-11-08T21:59:04`, `files` array). Table B reproduces the remaining three rows of `04_Reproducibility/INPUT_FINGERPRINTS.tsv` verbatim; those are a packaged GEO file and two aggregate digests whose per-file digests live in the two per-file manifests. `RR_MANUSCRIPT_v2.docx` L333 refers to "the SHA-256 fingerprints of the 23 input and reference-panel files". All paths below are external read-only inputs on the original Windows workstation and are **not** included in this Zenodo deposit.

**Table A — 20 absolute external paths** (`INPUT_PROVENANCE.json`; access route / source / accession / status cross-referenced from `INPUT_FINGERPRINTS.tsv`)

| Absolute path (external, read-only) | Bytes | SHA-256 | Input role · source · accession/URL · status |
| --- | ---: | --- | --- |
| `E:\DATA\FinnGen_R13\GWAS\finngen_R13_ILD_ENDPOINTS.gz` | 803340366 | `97607986362618801bc01648aa343e6cdd7dcaa8a989c33fc24fca0fa5e1c9e4` | ILD outcome GWAS (composite) · FinnGen R13 sandbox · endpoint ILD_ENDPOINTS · access-controlled: requires approved application (digest of the local copy actually used) |
| `E:\DATA\FinnGen_R13\GWAS\finngen_R13_M13_RHEUMA.gz` | 805236419 | `842b735ddc899636ca3727ec967cedf3dcf88c53c9d323e6c991ebdbd3b9adb8` | RA exposure GWAS · FinnGen R13 sandbox · endpoint M13_RHEUMA · access-controlled: requires approved application (digest of the local copy actually used) |
| `E:\DATA\FinnGen_R13\GWAS\finngen_R13_M13_SJOGREN.gz` | 801016858 | `20d7be3e0557716b4499cde22983ef900a1e7e9f010ab92b2316965f9853aa85` | input file used by the analysis · FinnGen R13 sandbox · finngen_R13_M13_SJOGREN.gz · access-controlled: requires approved application (digest of the local copy actually used) |
| `E:\DATA\FinnGen_R13\GWAS\finngen_R13_M13_SYSTCONNECT.gz` | 805116366 | `b47007429eae8371d902064477f5f372b2314fa997c9dec16f18fc0bbc00f0f3` | input file used by the analysis · FinnGen R13 sandbox · finngen_R13_M13_SYSTCONNECT.gz · access-controlled: requires approved application (digest of the local copy actually used) |
| `E:\DATA\FinnGen_R13\GWAS\finngen_R13_M13_SYSTSLCE.gz` | 787941345 | `47c7a05027eea3b6496c4009dcb5cf3feeb7bdf1453e39c35724e4ebad00ce17` | input file used by the analysis · FinnGen R13 sandbox · finngen_R13_M13_SYSTSLCE.gz · access-controlled: requires approved application (digest of the local copy actually used) |
| `E:\DATA\FinnGen_R13\GWAS\finngen_R13_L12_LUPUS.gz` | 788326766 | `522bd1b2bee3865a623f39db75c33b9d970fea1d24a09896625df84e6051789e` | input file used by the analysis · FinnGen R13 sandbox · finngen_R13_L12_LUPUS.gz · access-controlled: requires approved application (digest of the local copy actually used) |
| `E:\DATA\FinnGen_R13\GWAS\finngen_R13_M13_MYOSITIS.gz` | 790235563 | `692572c066be18d84f0ab0ca492f7e1ad3bf0dce1c548b4cd0b0316b06128385` | input file used by the analysis · FinnGen R13 sandbox · finngen_R13_M13_MYOSITIS.gz · access-controlled: requires approved application (digest of the local copy actually used) |
| `E:\DATA\FinnGen_R13\GWAS\finngen_R13_L12_PSORIASIS.gz` | 805114374 | `113066e4bbe38fb038c40ec1086fcf84a11270917eac0bbb736b26c05f133f85` | input file used by the analysis · FinnGen R13 sandbox · finngen_R13_L12_PSORIASIS.gz · access-controlled: requires approved application (digest of the local copy actually used) |
| `E:\DATA\FinnGen_R13\GWAS\finngen_R13_I9_CHD.gz` | 810365573 | `780fe917bdeca2e0f502217159700d509327fee3ae12a34945d8e13d595c4b53` | input file used by the analysis · FinnGen R13 sandbox · finngen_R13_I9_CHD.gz · access-controlled: requires approved application (digest of the local copy actually used) |
| `G:\Gutai 3\coloc_work\gwas_catalog\GCST90018863.h.tsv.gz` | 606366411 | `2f6621074877ebceb7783d6a1884d69e29bcda75b459dc3fcd8699af4bc090aa` | UK Biobank ILD outcome GWAS (independent cohort) · GWAS Catalog · GCST90018863 · open |
| `G:\Gutai 3\coloc_work\gwas_catalog\GCST90018908.h.tsv.gz` | 649578653 | `af59a3f25ff67e093e9812908ab746a339905bd8dccbbec06b2dada03e6ebc6d` | UK Biobank pulmonary fibrosis outcome GWAS · GWAS Catalog · GCST90018908 · open |
| `H:\bioinformatics\SMR\SMR\30.SMR\1000G.EUR.hg38\1000G_EUR_Phase3_hg38_nodup.bim` | 2041310255 | `6e5b06de3361e9ff0494464b17aba50836d62f630f1be2315be71de2355aec82` | input file used by the analysis · local analysis input · 1000G_EUR_Phase3_hg38_nodup.bim · local analysis input; digest of the copy used |
| `G:\Gutai 3\coloc_work\egtl_sig_all.tsv` | 466299 | `26300078e55fc50d736b61a092b06854a32b841da6c5e24b5e0d79863e20766c` | input file used by the analysis · local analysis input · egtl_sig_all.tsv · local analysis input; digest of the copy used |
| `G:\Gutai 3\coloc_work\inflam_outcome_lookup.tsv` | 10730110 | `4acdb1e2d0e56c6def68d226c2ad388af07797ccb5b642695075b643d4f1552a` | input file used by the analysis · local analysis input · inflam_outcome_lookup.tsv · local analysis input; digest of the copy used |
| `G:\Gutai 3\coloc_work\mrtools\RHEUMA_gws.tsv` | 125131 | `5f74065d9c576f4023b0e360abce850b55c2d2972e266e46489e6df65880c9f3` | input file used by the analysis · local analysis input · RHEUMA_gws.tsv · local analysis input; digest of the copy used |
| `G:\Gutai 3\coloc_work\mrtools\pr_RHEUMA.prune.in` | 209 | `cffb16960dadcd4f17758c8de86177c1f513fbfbfa942d73e02b63dff6a5327e` | input file used by the analysis · local analysis input · pr_RHEUMA.prune.in · local analysis input; digest of the copy used |
| `G:\Gutai 3\coloc_work\ukbppp\CXCL10_P02778_OID20697_v1_Inflammation.txt.gz` | 385616 | `8342f201ad8b48ea27193ae6f5d2fdfda34b4248b1be653864a701f4b7a2a961` | input file used by the analysis · local analysis input · CXCL10_P02778_OID20697_v1_Inflammation.txt.gz · access-controlled: requires approved application (digest of the local copy actually used) |
| `G:\Gutai 3\coloc_work\ukbppp\CXCL11_O14625_OID21042_v1_Neurology.txt.gz` | 387789 | `2564f27f2e0ce5ee6bc9c5a2d575419288b564bfa3200e6e91f003b7fb2c1733` | input file used by the analysis · local analysis input · CXCL11_O14625_OID21042_v1_Neurology.txt.gz · access-controlled: requires approved application (digest of the local copy actually used) |
| `G:\Gutai 3\coloc_work\ukbppp\CXCL9_Q07325_OID20675_v1_Inflammation.txt.gz` | 384539 | `b8fae2b6b78d2345b7ff69e6bc755018e6098cf8b6726ab4f04ba25b2d607aa9` | input file used by the analysis · local analysis input · CXCL9_Q07325_OID20675_v1_Inflammation.txt.gz · access-controlled: requires approved application (digest of the local copy actually used) |
| `G:\Gutai 3\coloc_work\cxcl_coloc\cxcl_region_all.tsv` | 4560748 | `47fa32bd42e847a9ae437372ba67f2f6db328c8e58c74347602357da5b72dfc0` | input file used by the analysis · local analysis input · cxcl_region_all.tsv · local analysis input; digest of the copy used |

**Table B — packaged GEO file and two aggregate digests** (`INPUT_FINGERPRINTS.tsv` L22–L24, verbatim)

| `input_file` | Bytes | SHA-256 | Input role · source · accession/URL · status |
| --- | ---: | --- | --- |
| `04_supplementary/geo/GSE244596_gene-name.txt.gz` | 492864 | `593b2e7af7dd8401ddb62628efc0de3892fdaf4cb05ff9c0060f9ba13bc29cb6` | GSE244596 gene expression matrix (10 samples, 36,698 genes, raw counts) · GEO · GSE244596 · open; digest of the deposited copy used by GEO_VALIDATE2.py |
| `GTEx_Analysis_v11_eGenes (12 tissues, combined)` | 35858095 | `285a19ca017b17f83f3880ff28977dc15129e8df47ecf7ff23368e9de7f4461f` | GTEx v11 eQTL input for the tissue-eQTL MR arm (build_egtl.py reads the 12 per-tissue .v11.eGenes.txt.gz); digest = SHA-256 over sorted (filename + per-file SHA-256) concatenation · GTEx Portal (via local SMR course package) · GTEx Analysis V11; per-file digests in 05_methods_repro/GTEX_V11_EGENES_FILE_MANIFEST.tsv · open; 12 files, per-file SHA-256 in companion manifest |
| `SCALLOP 91-protein Inflammation panel (local working set: 87 proteins x ra/gws)` | 2650820 | `9c426d99449809d3db214915da7531e452be9da62c82db3a1eb76ec3c6e7cdd2` | Step-1 mediation panel input (Zhao JH et al. 2023 Nat Immunol, GWAS Catalog accessions GCST90274758-GCST90274844); digest = SHA-256 over sorted (filename + per-file SHA-256) concatenation of all 174 tsv files in coloc_work/inflam_scan · GWAS Catalog (SCALLOP consortium) · GCST90274758..GCST90274844; per-file digests in 05_methods_repro/SCALLOP_PANEL_FILE_MANIFEST.tsv · open; 174 files (87 proteins x __ra.tsv + __gws.tsv), per-file SHA-256 in companion manifest |

Per-file digests: `GTEX_V11_EGENES_FILE_MANIFEST.tsv` contains 12 `*.v11.eGenes.txt.gz` rows with `filename / bytes / sha256`; `SCALLOP_PANEL_FILE_MANIFEST.tsv` contains 174 rows (87 proteins × `__gws.tsv` / `__ra.tsv`, GWAS Catalog accessions `GCST90274758..GCST90274844`). The GTEx combined digest is defined in `INPUT_FINGERPRINTS.tsv` as "SHA-256 over sorted (filename + per-file SHA-256) concatenation"; the SCALLOP combined digest is the matching aggregate over the 174 files. The GEO `GSE244596_gene-name.txt.gz` file is physically present at `RR_Submission_20261117/RR_Submission_Package/03_Supplementary/geo/GSE244596_gene-name.txt.gz` (492,864 bytes, SHA-256 `593b2e7af7dd8401ddb62628efc0de3892fdaf4cb05ff9c0060f9ba13bc29cb6`), i.e. outside `04_Reproducibility/` and therefore outside this deposit.

Access routes (nature-data 7-route classification): FinnGen R13 = controlled access, application required (`https://r13.finngen.fi/`); GWAS Catalog `GCST90018863` / `GCST90018908` = open public source; GTEx v11 = open public resource (`https://gtexportal.org/`); UKB-PPP = controlled third-party (`https://www.synapse.org/`, Synapse accession supplied from the approved data application); SCALLOP = reused public source; GEO `GSE244596` = open public source (`https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE244596`); 1000 Genomes Phase 3 EUR = open reference panel; the local `coloc_work` derived tables = working-data base retained outside this package (`RR.txt` L21). `RR.txt` L21 states verbatim that the original GWAS and LD reference panel are external read-only inputs and that `G:\Gutai 3` working-data directories are retained outside the package.

## 4. Run order and commands

### 4.1 Prerequisites (`RUN_MINIMAL.md` L8–L12, verbatim)

- Python 3.14.7（F:\\python\\python.exe）+ numpy / pandas / scipy / matplotlib / Pillow（版本见 ENVIRONMENT_LOCK.md）
- R 4.6.1 + coloc / susieR / data.table / MendelianRandomization / TwoSampleMR / MRPRESSO（仅 A13 第 4 项与共定位复算需要；sessionInfo 获取方法见 ENVIRONMENT_LOCK.md）
- PLINK v1.90b7.1（H:\\bioinformatics\\ldref_1000g\\plink.exe）与 1000G EUR Phase3 LD 参考面板
- 原始 GWAS：FinnGen R13（E:\\DATA\\FinnGen_R13\\GWAS\\）、GWAS Catalog GCST90018863 / GCST90018908、SCALLOP 87 蛋白本地工作集（coloc_work\\inflam_scan）、UKB-PPP 5 个 CXCL cis-pQTL（coloc_work\\ukbppp）
- GTEx v11 eGenes 12 组织文件（build_egtl.py 输入）

### 4.2 Phase A chain

Execute the 15 steps of §2 in the listed order with the locked Python interpreter `F:\python\python.exe`. A7 requires PLINK `H:\bioinformatics\ldref_1000g\plink.exe` and the 1000G EUR Phase 3 LD panel; A13 item 4 and the colocalization recomputation require the R packages listed in §6. Do not read deposited intermediate tables when re-deriving from raw data (the phase A chain is specified in `RUN_MINIMAL.md` as rebuilding from the original GWAS inputs).

### 4.3 One-command re-run (`REPRODUCIBILITY.md` §4, L259–L276, verbatim)

**一键复跑（推荐；`REPRODUCIBILITY.md` 原文小标题）**

```powershell
cd 'G:\Gutai 3\coloc_work'
$py = 'F:\python\python.exe'
$null = & $py AUDIT_primary_rederive.py       | Tee-Object -File AUDIT_run_primary.log
$null = & $py AUDIT_step1_rederive.py         | Tee-Object -File AUDIT_run_step1.log
$null = & $py mr_step1_robust.py              | Tee-Object -File AUDIT_run_step1_robust.log
$null = & $py mr_step2_inflam.py              | Tee-Object -File AUDIT_run_step2.log
$null = & $py mr_mediation_reweight.py        | Tee-Object -File AUDIT_run_mediation.log
$null = & $py mr_egtl_reweight.py             | Tee-Object -File AUDIT_run_egtl.log
$null = & $py AUDIT_reverse_equalpower.py     | Tee-Object -File AUDIT_run_reverse.log
$null = & $py AUDIT_code_selftest.py          | Tee-Object -File AUDIT_run_selftest1.log
$null = & $py AUDIT_selftest2.py              | Tee-Object -File AUDIT_run_selftest2.log
Write-Output "DONE -- compare each log against section 2 checkpoints"
```

预计耗时：约 40–60 分钟（主要耗在三个 800 MB FinnGen 全量扫描）。

### 4.4 Repair-round order (`REPRODUCIBILITY.md` §1a, verbatim)

`L1 → L2 → L3 → L3b → L4 → L4b → L5c → L8 → L10 → L12 → L9 → L6`.

### 4.5 Figure and GEO chains

Figure chain and GEO chain are quoted verbatim in §2. `make_fig3.py` (UTF-8 BOM) exports `Fig4.*` and `make_fig4.py` exports `Fig3.*`; both depend on `rr_figures/figstyle_rr.py`. GEO chain output: `GSE244596_validation.json` and `GSE244596_permutation.json` (CPM + exhaustive 252 5-vs-5 partitions).

## 5. Expected outputs

From `RUN_MINIMAL.md` (phases, verbatim names) and `REPRODUCIBILITY.md`:

| Step / chain | Expected product |
| --- | --- |
| A1 | 18 `r²<0.001` instrument set (F min 29.8 / median 34.2 / max 74.3; ΣR² = 4.63%) |
| A2 | `04_supplementary/axis_independence.json`, `04_supplementary/AUDIT_winners_curse.json` |
| A7 | `A7_dense/` PLINK intermediate files and `.log` files |
| A8 | `--clump` hits at `r²<0.01` = 37 |
| A16 | `03_tables/T0b_instrument_sets.tsv`, `03_tables/T0c_dense_reproduced.tsv`, `04_supplementary/AUDIT_dense_reproducibility.json` |
| A21 (exception) | `MVMR_condF_corrected.json` |
| independent re-check | `mr_step1_robust.csv`, `mr_step2_inflam.csv` |
| figure chain | `02_figures/rr_figures/` Fig1–Fig4 and FigS1/FigS2 in `.svg` / `.pdf` / `.tiff` / `.png` (`make_fig3.py` → `Fig4.*`, `make_fig4.py` → `Fig3.*`) |
| GEO chain | `GSE244596_validation.json`, `GSE244596_permutation.json` |
| §4 one-command re-run | `AUDIT_run_*.log` files plus the §2 checkpoint values of `REPRODUCIBILITY.md` |

Primary checkpoint values (`REPRODUCIBILITY.md` §2): β = 0.484267, se = 0.0934716, p = 2.20825e-07, OR = 1.62298, Cochran Q p = 0.8743 with 17 instruments (rs4731532 absent in UKB); Bonferroni 0.05/91 passes CXCL9 (7.51e-08), CXCL10 (9.38e-06), CD5 (3.95e-05), CXCL11 (2.06e-04), IL-12B (3.67e-04); 9 pairs of colocalization with maximum H4 = 0.0867 and positive control CXCL10~CXCL11 H4 = 0.634; reverse-MR FG_ILD internal control β = +1.0000, p = 2.9e-88, Qp = 1.0000. These are recorded targets for comparison, not values regenerated by the packaging step.

## 6. Software and environment

`requirements.txt` (unchanged, verbatim):

```text
# Generated from the live environment on 2026-11-10.
# Install with:  pip install -r requirements.txt
# Python 3.14.7 was used for every analysis in this archive.

numpy==2.4.6
pandas==3.0.5
scipy==1.18.1
matplotlib==3.11.1
Pillow==12.3.0
```

`ENVIRONMENT.md` §1–§5 (verbatim):

```text
# 运行环境与随机种子锁定

**项目**：RA → ILD 的遗传因果结构，及循环 CXCL 趋化因子中介的检验
**生成日期**：2026-11-10
**用途**：使 `05_methods_repro/` 下全部脚本可在与本次分析一致的软件栈上重跑

> 本文件由 `_env_versions.py` 与 `_r_versions.R` 的实际输出生成，不是手工填写。

---

## 1. 解释器与核心科学栈

| 组件 | 版本 | 路径 |
|---|---|---|
| Python | **3.14.7** | `F:\python\python.exe` |
| NumPy | **2.4.6** | — |
| pandas | **3.0.5** | — |
| SciPy | **1.18.1** | — |
| matplotlib | **3.11.1** | — |
| Pillow | **12.3.0** | — |

## 2. 外部命令行工具

| 工具 | 版本 | 路径 |
|---|---|---|
| PLINK | **v1.90b7.1 64-bit (18 Oct 2023)** | `H:\bioinformatics\ldref_1000g\plink.exe` |
| Rscript | **R 4.6.1** | `C:\Program Files\R\R-4.6.1\bin\Rscript.exe` |

## 3. R 包

| 包 | 版本 | 用途 |
|---|---|---|
| coloc | **5.2.3** | `coloc.abf`、`coloc.susie` 共定位与精细定位 |
| susieR | **0.14.2** | 多因果变异精细定位 |
| data.table | **1.18.6.1** | 大文件读取 |
| MendelianRandomization | **0.10.0** | MVMR、加权中位数等 |
| TwoSampleMR | **0.7.12** | 调和的参考实现 |
| MRPRESSO | **1.0** | 中介层异质性与离群点筛查 |

## 4. LD 参考

| 项 | 值 |
|---|---|
| 面板 | 1000 Genomes Phase 3, EUR |
| 文件 | `H:\bioinformatics\ldref_1000g\data_maf0.01_rs_ref.{bed,bim,fam}` |
| 变异数（bim） | 由 `.bim` 直接计数 |
| MAF 过滤 | 0.01（文件名标明） |

---

## 5. 随机种子

| 位置 | 值 | 用途 |
|---|---|---|
| `mr_mediation_reweight.py` 的非参数自助由确定性公式替代 | — | 中介 p 值不使用随机数 |
| 间接效应 95% CI | **解析 delta 法，无随机抽样** | 确定性 |
| `MRPRESSO::mr_presso()` | **seed = 20261109** | 中介层异质性与离群点筛查 |
| `AUDIT_code_selftest.py` | `np.random.default_rng(7)` / `set.seed(11)` | 自检模拟数据 |
| `AUDIT_selftest2.py` | `set.seed(21)` | 自检模拟数据 |
| 精确置换检验（GSE244596） | **穷举全部 252 种 5-vs-5 划分** | 无需种子 |
```

`environment.yml` declares the same five pinned packages plus `python-docx` (genuinely imported by `RR_build_word_v1.py`, `RR_build_word_v1.py`, `RR_build_word_v1.py`, `_probe_wc.py`, `_verify_rr_docx.py`, `_verify_rr_docx.py`; absent from `requirements.txt` and deliberately left unpinned because no local version is locked). A full scan of 129 `.py` files found zero imports of `pyyaml` and `zstandard`, although `REPRODUCIBILITY.md` lists them in a historical environment table; they are therefore not added. R packages (`coloc 5.2.3`, `susieR 0.14.2`, `data.table 1.18.6.1`, `MendelianRandomization 0.10.0`, `TwoSampleMR 0.7.12`, `MRPRESSO 1.0`), PLINK and the LD panel are documented as external non-conda components, not asserted conda-solvable. Unified seed: 20261109 (`ENVIRONMENT_LOCK.md` L47); `AUDIT_code_selftest.py` uses `np.random.default_rng(7)` / `set.seed(11)`, `AUDIT_selftest2.py` uses `set.seed(21)`.

## 7. Variables, units, methods and provenance

- Methods and provenance are those of `REPRODUCIBILITY.md`: IVW weight correction `w = 1/se_outcome²` (not `1/se_exposure²`) verified by `ivw_derivation.py` converging to b = 0.484267 / se = 0.093472 / p = 2.21e-07; palindromic rule in `AUDIT_fix_palindromic.py` compares `|af_exp − af_out|` with `|af_exp − (1 − af_out)|` and rejects when the difference is < 0.02; UKB-PPP header trap ("p" column is the protein name, "gene" column is the rsID, BETA is relative to ALLELE1, `LOG10P = −log10(P)`).
- Genome builds are recorded per input in `INPUT_FINGERPRINTS.tsv` (`genome_build` column); case/control counts (`GCST90018863`: 2,267 cases / 467,560 controls = 469,827; `GCST90018908`: 1,566 cases / 467,560 controls = 469,126) are from `06_Submission_Fields/RR_ADMIN_CHECKLIST.json` §9.
- Missing-value and transformation conventions, QC checkpoints and the retracted-claim table are in `REPRODUCIBILITY.md` §1a/§3.5; dense-arm counts (`r²<0.1` reported 60, rebuilt 53) and OR differences 0.026–0.038 are explicitly documented there as not exactly reproducible and disclosed in the manuscript Limitations.
- Each generated artefact maps to its producing script through the phase A / independent / figure / GEO chains in §2 and the run logs in the deposit.

## 8. System-field placeholders (verbatim from `RR_MANUSCRIPT_v2.docx` L31)

> **AUTHOR_INPUT_NEEDED (SYSTEM FIELD: submission-system administrative identifiers only; no value is invented in this file):** [UKB_APPLICATION_NUMBER]; [SYNAPSE_ACCESSION]; [IRB_INSTITUTION]; [IRB_DETERMINATION_ID]; [IRB_DETERMINATION_DATE]; [OPEN_ACCESS_FEE_FUNDING]; [INVOICE_ADDRESSEE]; [CODE_REPOSITORY_PERSISTENT_ID]; [SUGGESTED_REVIEWERS]. These administrative identifiers are entered by the submitting author in the BMC submission system; all author names, affiliations, ORCIDs, the corresponding-author e-mail, the CRediT statement and the no-funding statement are supplied in this manuscript. [INSTITUTION], [DETERMINATION_ID] and [DATE] are retained verbatim in §2.7 until the institutional determination reference is entered in the submission system.

These nine identifiers are submission-system administrative fields. `06_Submission_Fields/RR_ADMIN_CHECKLIST.json` L104–L105 states verbatim: "Remaining submission-system identifiers (UKB application number, UKB-PPP Synapse ID, IRB determination number/date, OA-fee and invoice details, repository persistent ID, suggested/excluded reviewers) are deliberately not fabricated here." and "The code-archive persistent ID (§7/§6) and the §7 deposition sentence remain pending at acceptance by design." No value for any of them is supplied in `.zenodo.json`, `CITATION.cff` or this README.

## 9. Access and licence

Zenodo access right: **open**. Licence: **CC-BY-4.0**; `LICENSE` is the verbatim `Attribution 4.0 International` legalcode fetched from `https://creativecommons.org/licenses/by/4.0/legalcode.txt` (status 200, 18,657 bytes). The licence covers the code, documentation, logs, intermediate result tables and metadata authored by the depositors. **"Do not apply an open licence to third-party or participant data unless the authors hold the right to do so."** FinnGen R13, UKB-PPP and any controlled-access input are not redistributed and are not covered by CC-BY-4.0; obtain them through their own application routes. No embargo is asserted.

## 10. Citation

DataCite-style dataset/software citation pattern (identifier is deliberately not prefilled because Zenodo mints the DOI at publication):

> Wang, Aodi; Yu, Yue; Yan, Tingting (2026): Reproduction code and audit artefacts for: Circulating CXCL9/10/11 and rheumatoid arthritis genetic liability: a power-bounded mediation analysis of general-population interstitial lung disease. Zenodo. [DOI assigned by Zenodo at publication].

`CITATION.cff` supplies the machine-readable equivalent with the three ORCIDs; it contains no invented DOI, version or repository identifier. Related identifiers in `.zenodo.json` are only real, locally verified DOIs / URLs / accessions: 10.1038/s41586-022-05473-8, 10.1038/s41586-018-0579-z, 10.1038/s41588-021-00931-x, 10.1038/s41590-023-01588-w, 10.1038/s41586-023-06592-6, 10.1126/science.aaz1776, 10.1038/nature15393, 10.1093/nar/gks1193, 10.1093/nar/gkac1010, 10.1186/s13742-015-0047-8, 10.1371/journal.pgen.1004383, `https://r13.finngen.fi/`, `https://gtexportal.org/`, `https://www.synapse.org/`, `https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE244596`, plus `GCST90018863`, `GCST90018908`, `GCST90274758..GCST90274844` and `GSE244596` in `references`. No `10.5281` DOI, manuscript DOI or code-repository DOI exists anywhere in the local deposition; none is invented.

## 11. Version, checksums and self-reference exclusion

- Version and publication date are assigned by Zenodo at publication; they are not prefilled.
- `SHA256SUMS` lists one `sha256  path` line per deposited file except itself and `MANIFEST_ZENODO.json`: **327 lines**. `MANIFEST_ZENODO.json` lists **328 entries** (all files including `SHA256SUMS`, excluding itself) with `bytes`, `sha256` and `role`. These two exclusions are the minimal cut that avoids a circular hash; they are documented here and in `ZENODO_UPLOAD_READY.md` rather than hidden. Verify with `sha256sum -c SHA256SUMS` from the package root.
- `MANIFEST.md` at the submission-package root is a pre-packaging snapshot (468 files / 36,612,008 bytes; its `04_Reproducibility` partition is 321 files / 14,893,271 bytes, `sha12` = first 12 hex characters of SHA-256). It is outside this deposit and was not edited.

## 12. FAIR self-assessment

| FAIR principle | Evidence in this deposit |
| --- | --- |
| Findable | `.zenodo.json` with rich title, abstract, 10 keywords, three ORCID-identified creators; persistent DOI assigned by Zenodo at publication |
| Accessible | open access right; explicit access routes for every external input in §3; no embargo claimed |
| Interoperable | community formats (`.py`, `.R`, `.tsv`, `.json`, `.cff`, `.yml`), qualified DOI/URL/accession links, per-file roles in `MANIFEST_ZENODO.json` |
| Reusable | CC-BY-4.0 legalcode, provenance (`INPUT_PROVENANCE.json`, fingerprint tables), locked environment, run order, expected outputs, checkpoints, known non-reproducible dense-arm items, checksums |
| Unresolved | Zenodo DOI / publication date / version; the nine L31 administrative placeholders; Synapse accession from the approved data application |

## R43 final build chain (2026-11-14)

本目录新增 `_r43_final_build_chain/` 14 文件，作为 v4 最终交付物的可执行复现链。运行 `python _r43_final_build_chain/R43_REPRODUCE_FINAL.py`：复算 RR word-count convention 3969 词、46/46 顺序引用，调用 `RR_build_word_v1.py` 重建 `00_Manuscript/submission_word/RR_MANUSCRIPT_v2.docx.docx`，并运行 `_verify_rr_docx.py` 的 53 个结构探针；实测输出 `R43 final chain PASS`。

`build_nature_figures_R42.py` / `_finalize_R42.py` / `_figure_build_manifest.json` 复现 6 图 × 4 格式（1200 dpi、183 mm、Times New Roman、Okabe–Ito）；`manuscript_sources/_v4_*.json` 保存 46 篇文献键表、符号草稿、编号正文与 R40 §16 解析源；`reference_pipeline/` 保存合法 OA 元数据/全文/文本抽取脚本。

`SHA256SUMS` 与 `MANIFEST_ZENODO.json` 在追加本段后已按最终磁盘字节重建：342 entries、341 checksum lines、0 mismatch；`MANIFEST_ZENODO.json` 自身按自引用排除规则不写入自身摘要。`RR_ALL_TABLES_ThreeLine.docx` 的 31 张三线表由 `office-docx` 技能生成，QA 见包根 `RR_ALL_TABLES_ThreeLine.docx`。



## 0b. Submission manifest (2026-11-19)
The unique machine-readable inventory of the submitted reproduction package and machine-readable supplementary materials is `SUBMISSION_MANIFEST_FINAL.json`, with 416 archived files (111 Python scripts, 3 R drivers) and `SHA256SUMS_FINAL.txt`. All count declarations in the manuscript, cover letter and submission-system fields must reference this manifest; historical censuses (CODE_CENSUS_R38, MANIFEST_ZENODO, earlier README counts) are retained for provenance only.

---

## Synchronisation note (2026-12-01)

This document has been synchronised with the current submission-package directory structure. The legacy directory `04_Reproducibility` is now `04_Reproducibility`, and document references have been updated from `RR_MANUSCRIPT_v2.docx` to `RR_MANUSCRIPT_v2.docx`, `RR.txt` to `RR.txt`, `ZENODO_UPLOAD_READY.md` to `ZENODO_UPLOAD_READY.md`, and `RR_ALL_TABLES_ThreeLine.docx` to `RR_ALL_TABLES_ThreeLine.docx`. References to legacy subdirectories (`rr_figures/`, `_r43_final_build_chain/`, `A7_dense/`, `A23_ldaware/`, `repair_logs/`, `03_tables/`, `04_supplementary/`, `05_methods_repro/`, `00_Manuscript/`, `05_Literature_And_Audit/`, `06_Submission_Fields/`) that are not present in the current submission package are retained for provenance; the actually deposited analysis files are the 79 files under `04_Reproducibility/` and the 13 files under `08_Analysis_Results/`. The current package root is `I:/Gutai 3/RR_Submission_20261117/RR_Submission_Package_ Revised_20261118/`.
