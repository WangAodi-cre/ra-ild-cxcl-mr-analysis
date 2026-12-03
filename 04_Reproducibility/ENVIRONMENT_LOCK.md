# ENVIRONMENT_LOCK — 本机环境实测锁定

生成日期：2026-11-12（pre-submission review清单第 10 项）。所有数值为当日在本机实测（python -c / Rscript 直读），非手工填写。与 ENVIRONMENT.md（2026-11-10 生成）一致。

## 1. Python 与关键包（实测）

- 解释器：F:\\python\\python.exe，Python **3.14.7**（sys.version 实测：3.14.7 tags/v3.14.7:823f032, Aug 5 2026, MSC v.1944 64 bit AMD64）
- numpy **2.4.6**
- pandas **3.0.5**
- scipy **1.18.1**
- matplotlib **3.11.1**
- Pillow **12.3.0**

pip freeze 获取方法（他机复现时用）：

    F:\\python\\python.exe -m pip freeze > requirements_lock.txt

## 2. R 与包版本（实测）

- R **4.6.1**（R version 4.6.1 (2026-06-24 ucrt)），Rscript 路径 C:\\Program Files\\R\\R-4.6.1\\bin\\Rscript.exe
- 用户包库：C:\\Users\\Administrator\\AppData\\Local\\R\\win-library\\4.6
- coloc **5.2.3**、susieR **0.14.2**、data.table **1.18.6.1**、MendelianRandomization **0.10.0**、TwoSampleMR **0.7.12**、MRPRESSO **1.0**

### R sessionInfo 位置指引

他机或本机复现时获取完整 sessionInfo：

    Rscript -e ".libPaths(c('C:/Users/Administrator/AppData/Local/R/win-library/4.6', .libPaths())); sessionInfo()"

注意：系统库（C:/Program Files/R/R-4.6.1/library）只含 base 包，全部分析包在上述用户库；不复配 .libPaths() 会误报 NOT INSTALLED。

## 3. 随机种子固定状态（实测后处置）

逐脚本核查结果（2026-11-12，全目录扫描 np.random / random / set.seed / default_rng / rnorm）：

| 脚本 | 实测状态 | 处置 |
|---|---|---|
| mr_mediation_reweight.py | **无随机数消费**：间接效应 p 值走解析路径（由两臂 p 反推 z 合成），全程确定性 | 只记录，不改脚本 |
| mr_step1_robust.py / mr_step2_inflam.py / mr_egtl_reweight.py | 无随机数消费（IVW / 加权中位数 / Egger / leave-one-out 均为确定性） | 只记录，不改脚本 |
| AUDIT_primary_rederive.py、A1-A16 | 确定性 | 只记录 |
| AUDIT_code_selftest.py | 自检模拟数据已固定：np.random.default_rng(7)、set.seed(11) | 已固定，只记录 |
| AUDIT_selftest2.py | 自检模拟数据已固定：set.seed(21) | 已固定，只记录 |
| GSE244596 置换检验（GEO_VALIDATE2.py） | 穷举全部 252 种 5-vs-5 划分，无随机性 | 只记录 |
| MRPRESSO（R 侧） | 按稿件约定 seed = 20261109 | 已固定，只记录 |
| PLINK 日志 "Random number seed" | 运行期记录；--indep-pairwise / --clump 结果由输入唯一决定 | 只记录 |

结论：**全部脚本已固定或确定性，无未固定随机源需要打补丁**；间接效应标准误与任何 95% 区间均由解析 delta 法给出，全链路不使用 Monte-Carlo 数值积分或随机抽样。约定统一种子为 **20261109**（与 MRPRESSO 一致）；若未来任何脚本引入随机抽样，一律用 np.random.seed(20261109) / set.seed(20261109)。

## 4. 与 ENVIRONMENT.md 的关系

ENVIRONMENT_LOCK.md 是 2026-11-12 的实测快照；ENVIRONMENT.md 的软件栈表与本文件完全一致（Python 3.14.7 / numpy 2.4.6 / pandas 3.0.5 / scipy 1.18.1 / matplotlib 3.11.1 / Pillow 12.3.0 / R 4.6.1 / coloc 5.2.3 / susieR 0.14.2 / data.table 1.18.6.1 / MendelianRandomization 0.10.0 / TwoSampleMR 0.7.12 / MRPRESSO 1.0）。

---

## Synchronisation note (2026-12-01)

This document has been synchronised with the current submission-package directory structure. The legacy directory `04_Reproducibility` is now `04_Reproducibility`, and document references have been updated from `RR_MANUSCRIPT_v2.docx` to `RR_MANUSCRIPT_v2.docx`, `RR.txt` to `RR.txt`, `ZENODO_UPLOAD_READY.md` to `ZENODO_UPLOAD_READY.md`, and `RR_ALL_TABLES_ThreeLine.docx` to `RR_ALL_TABLES_ThreeLine.docx`. References to legacy subdirectories (`rr_figures/`, `_r43_final_build_chain/`, `A7_dense/`, `A23_ldaware/`, `repair_logs/`, `03_tables/`, `04_supplementary/`, `05_methods_repro/`, `00_Manuscript/`, `05_Literature_And_Audit/`, `06_Submission_Fields/`) that are not present in the current submission package are retained for provenance; the actually deposited analysis files are the 79 files under `04_Reproducibility/` and the 13 files under `08_Analysis_Results/`. The current package root is `I:/Gutai 3/RR_Submission_20261117/RR_Submission_Package_ Revised_20261118/`.
