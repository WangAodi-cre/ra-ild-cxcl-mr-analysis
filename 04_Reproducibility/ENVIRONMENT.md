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

**关于间接效应区间**：`mr_mediation_reweight.py` 的间接效应 p 值走解析路径（由两臂 p 反推 z 再合成），间接效应标准误与任何 95% 置信区间均由解析 delta 法给出，全链路不使用 Monte-Carlo 随机抽样，因此完全确定性、无需种子。稿件 §2.3 与 §2.9 已统一为解析 delta 法表述，与沉积脚本 `mr_mediation_reweight.py` 的确定性区间一致。

---

## 6. PLINK 调用（工具集构建的完整参数）

### 6.1 稀疏集（r²<0.001，n=18）——与沉积完全一致

```powershell
# 1) 取 FinnGen R13 RA 的 GWS 变异，剔除 MHC（chr6:25-35 Mb）
#    得到 1,918 个非 MHC 变异
# 2) LD 剪枝
plink --bfile <REF> --extract RA.nonmhc.gws.snplist `
      --indep-pairwise 2000 1 0.001 --allow-no-sex --out prune_r2_0.001
```

### 6.2 密集集（r²<0.01 / 0.1 / 0.2）

```powershell
# r²<0.01 复现沉积的 37 个；0.1 与 0.2 分别得 53 / 67（沉积报 60 / 78，见审计报告 §4）
plink --bfile <REF> --clump RA.assoc `
      --clump-p1 5e-8 --clump-p2 1 `
      --clump-r2 <0.01|0.1|0.2> --clump-kb 10000 --allow-no-sex --out clump_r<R2>
```

四档工具 rsID 全表已沉积为 `03_tables/T0b_instrument_sets.tsv`（174 行），
密集臂在本审计中的重建结果沉积为 `03_tables/T0c_dense_reproduced.tsv`。

---

## 7. 已知的复现边界（据实记录）

| 项 | 状态 |
|---|---|
| 稀疏工具集、稀疏 OR、步骤 1 五蛋白、共定位、区域 χ²、反向 MR、MVMR、等功效对照、中介 MDE | **可从原始数据精确复现** |
| 密集工具集计数（r²<0.1 的 60、r²<0.2 的 78） | **不可复现**：`--clump` 得 53 / 67，10 组 `--indep-pairwise` 参数均未命中 |
| 密集臂 OR（1.3792 / 1.3771） | 重建值高 0.025–0.038，方向与量级一致 |
| IVW 权重文字描述 | 已修正为与代码一致（标准 IVW，Wald 比尺度 bx²/se²） |

详见 `09_rigor_audit_20261110/FULL_RIGOR_AND_CODE_AUDIT.md`。

---

## 8. 复跑顺序

```
A1  → A2  → A3  → A4  → A5  → A6      # 原始数据重算与验证
A7  → A8  → A9  → A10                 # 工具集重建与密集臂
A11 → A12 → A13 → A14 → A16           # 其余断言核验与沉积
L6_acceptance.py                       # 稿件 47 项验收
```

预计总耗时约 90 分钟（主要成本是重复扫描 767 MB × 多个 FinnGen GWAS 与
350 MB × 5 个蛋白文件；`A7_dense/` 会缓存 PLINK 中间文件以加速重跑）。

---

## 9. R36 修订记录（2026-11-12）

- 图件重渲染：六图统一 180 mm 双栏、300 dpi（TIFF/PNG 像素 2125×~2100），面板标签为 SVG/PDF 可编辑文本并采用 (A)(B)(C) 大写括号；旧 1200 dpi/130–180 mm 版本保留在 `02_figures/rr_figures/_backup_pre_R36_narrow/`。
- Fig3/Fig4 导出映射修正：`make_fig3.py` 现导出 Fig4.*（tissue eQTL / cross-platform），`make_fig4.py` 现导出 Fig3.*（mediation landscape / blood panel），与 §12 图注编号一致。
- MVMR 条件 F 修正：`A21_mvmr_condF_sw.py` 按 Sanderson–Windmeijer 定义（exposure-z 尺度，uncentered）重算，conditional F(RA)=11.10、F(smoking)=25.54，与 marginal 11.12/25.57 一致；旧 transposed 值（1.2e-4/1.1e-4）保留在 `MVMR_valid.json`/`MVMR_condF_diag.json` 作审计，修正结果在 `04_supplementary/MVMR_condF_corrected.json`（含 design rows）。
- `INPUT_FINGERPRINTS.tsv` 重建：20 行全部为真实 SHA-256（对本地实际使用副本计算，与 `05_Literature_And_Audit/audit/INPUT_PROVENANCE.json` 一致），不再存在 PENDING_LOCAL_FETCH 占位。
- 新增 SI 实体：`SupplementaryTableS5_primary_enumerable.csv`（Table 3b 的 standalone 版）、`SupplementaryTableS4_number_index.csv`（英文数字索引；旧中文 .md 保留为内部件，不再作为 SI 引用）。
- 参考文献共 72 条（含数据、软件与数据集引文，全部经 PubMed efetch / Crossref 在线核验；[63] 修正为 Wu 2016 真实题名），§13 按引用顺序编排。

---

## Synchronisation note (2026-12-01)

This document has been synchronised with the current submission-package directory structure. The legacy directory `04_Reproducibility` is now `04_Reproducibility`, and document references have been updated from `RR_MANUSCRIPT_v2.docx` to `RR_MANUSCRIPT_v2.docx`, `RR.txt` to `RR.txt`, `ZENODO_UPLOAD_READY.md` to `ZENODO_UPLOAD_READY.md`, and `RR_ALL_TABLES_ThreeLine.docx` to `RR_ALL_TABLES_ThreeLine.docx`. References to legacy subdirectories (`rr_figures/`, `_r43_final_build_chain/`, `A7_dense/`, `A23_ldaware/`, `repair_logs/`, `03_tables/`, `04_supplementary/`, `05_methods_repro/`, `00_Manuscript/`, `05_Literature_And_Audit/`, `06_Submission_Fields/`) that are not present in the current submission package are retained for provenance; the actually deposited analysis files are the 79 files under `04_Reproducibility/` and the 13 files under `08_Analysis_Results/`. The current package root is `I:/Gutai 3/RR_Submission_20261117/RR_Submission_Package_ Revised_20261118/`.
