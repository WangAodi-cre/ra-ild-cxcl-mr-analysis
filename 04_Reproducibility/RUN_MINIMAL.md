# RUN_MINIMAL — 最小复跑脚本链（从原始输入到主结果）

生成日期：2026-11-12（pre-submission review清单第 10 项）。本文档只描述调用关系，不改任何脚本逻辑。
运行环境见 ENVIRONMENT.md 与 ENVIRONMENT_LOCK.md；输入文件指纹见 INPUT_FINGERPRINTS.tsv。

## 0. 运行前提

- Python 3.14.7（F:\\python\\python.exe）+ numpy / pandas / scipy / matplotlib / Pillow（版本见 ENVIRONMENT_LOCK.md）
- R 4.6.1 + coloc / susieR / data.table / MendelianRandomization / TwoSampleMR / MRPRESSO（仅 A13 第 4 项与共定位复算需要；sessionInfo 获取方法见 ENVIRONMENT_LOCK.md）
- PLINK v1.90b7.1（H:\\bioinformatics\\ldref_1000g\\plink.exe）与 1000G EUR Phase3 LD 参考面板
- 原始 GWAS：FinnGen R13（E:\\DATA\\FinnGen_R13\\GWAS\\）、GWAS Catalog GCST90018863 / GCST90018908、SCALLOP 87 蛋白本地工作集（coloc_work\\inflam_scan）、UKB-PPP 5 个 CXCL cis-pQTL（coloc_work\\ukbppp）
- GTEx v11 eGenes 12 组织文件（build_egtl.py 输入）

## 1. 最小脚本链与运行顺序

### 阶段 A：主结果重建（从原始数据，不读任何沉积中间表）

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

说明：A15/A17-A21 是稿件修补脚本（写稿件与验收文件，不重算结果），不属最小结果链；A21_mvmr_condF_sw.py 例外——它产出 MVMR_condF_corrected.json（稿件 L139-141/L350-363 的依据），如需复现该文件也应运行。

### 独立复核主链（不再依赖 A 系列缓存）

| 顺序 | 脚本 | 主要输入 | 主要输出 |
|---|---|---|---|
| 1 | AUDIT_primary_rederive.py | FinnGen M13_RHEUMA.gz + GCST90018863.h.tsv.gz + mrtools/{RHEUMA_gws.tsv, pr_RHEUMA.prune.in} | 主结果独立重算（控制台，A-E 五项检查） |
| 2 | mr_step1_robust.py | coloc_work/inflam_scan/*__ra.tsv + inflam91_meta.json + mrtools/{RHEUMA_gws.tsv, pr_RHEUMA.prune.in} | mr_step1_robust.csv（本目录） |
| 3 | mr_step2_inflam.py | inflam_scan + inflam_ivsets + inflam_outcome_lookup.tsv + FinnGen/UKB GWAS | mr_step2_inflam.csv（本目录） |
| 4 | mr_mediation_reweight.py | mr_step1_robust.csv + mr_step2_inflam.csv + mr_step2_inflam_reweighted.csv + ld_diag_fixed.json | 中介合成结果（控制台/CSV） |

### 图件（如需复现六图）

rr_figures/make_fig1.py → make_fig2.py → make_fig3.py → make_fig4.py → make_supp1.py → make_supp2.py
（依赖 figstyle_rr.py；输出到 02_figures/rr_figures/。注意 make_fig3.py 带 UTF-8 BOM，导出映射为 Fig4.*，make_fig4.py 导出 Fig3.*，见 DIRECTORY_NOTE.md。）

### GEO 验证链（§3.5）

GEO_DL.py（下载 GSE244596）→ GEO_CHECK3.py（原始 counts 确认）→ GEO_VALIDATE2.py（CPM + 精确置换检验）。
输入：04_supplementary/geo/GSE244596_gene-name.txt.gz；输出：GSE244596_validation.json、GSE244596_permutation.json（04_supplementary/）。

## 2. 种子与确定性

- 主链（A1-A16、AUDIT_primary_rederive.py、mr_step*.py）全部为确定性计算，不消费随机数。
- GSE244596 置换检验为穷举 252 种 5-vs-5 划分，无随机性。
- PLINK 的 "Random number seed" 日志仅是本次运行的运行期记录；--indep-pairwise / --clump 结果由输入文件唯一决定，与该种子无关。
- 间接效应 95% CI 与 p 值：mr_mediation_reweight.py 走解析 delta / z 合成路径，不使用 Monte-Carlo 抽样（详见 ENVIRONMENT_LOCK.md）。

## 3. 预计耗时

约 90 分钟（主要成本是重复扫描 767 MB FinnGen GWAS 与 350 MB 蛋白文件；A7_dense/ 缓存 PLINK 中间文件可加速重跑）。

---

## Synchronisation note (2026-12-01)

This document has been synchronised with the current submission-package directory structure. The legacy directory `04_Reproducibility` is now `04_Reproducibility`, and document references have been updated from `RR_MANUSCRIPT_v2.docx` to `RR_MANUSCRIPT_v2.docx`, `RR.txt` to `RR.txt`, `ZENODO_UPLOAD_READY.md` to `ZENODO_UPLOAD_READY.md`, and `RR_ALL_TABLES_ThreeLine.docx` to `RR_ALL_TABLES_ThreeLine.docx`. References to legacy subdirectories (`rr_figures/`, `_r43_final_build_chain/`, `A7_dense/`, `A23_ldaware/`, `repair_logs/`, `03_tables/`, `04_supplementary/`, `05_methods_repro/`, `00_Manuscript/`, `05_Literature_And_Audit/`, `06_Submission_Fields/`) that are not present in the current submission package are retained for provenance; the actually deposited analysis files are the 79 files under `04_Reproducibility/` and the 13 files under `08_Analysis_Results/`. The current package root is `I:/Gutai 3/RR_Submission_20261117/RR_Submission_Package_ Revised_20261118/`.
