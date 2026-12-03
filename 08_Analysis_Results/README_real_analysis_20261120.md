# RR 课题真实数据分析代码（2026-11-20）

本目录包含对每个可本地获取的真实数据集逐一定制的分析代码，直接读取本地包内真实数据，运行后产出结果表与图。所有统计均由脚本从真实数据重新计算，不依赖占位或虚构数据。

## 运行环境
- Python: `F:\python\python.exe`（numpy 2.4.6 / pandas 3.0.5 / scipy 1.18.1 / statsmodels 0.15.0 / matplotlib 3.11.1 / seaborn 0.13.2 / scikit-learn 1.9.0）
- 一键运行：`F:\python\python.exe G:\Gutai 3\RR_Submission_20261117\RR_Submission_Package_ Revised_20261118\analysis_real_20261120\run_all.py`
- 输出：`results/`（TSV结果表）、`figures/`（PDF图）、`logs/`（逐脚本日志）

## 脚本与数据集对应
| 脚本 | 真实数据来源 | 核心分析 |
|---|---|---|
| `01_GSE244596_blood.py` | `03_Supplementary/geo/GSE244596_gene-name.txt.gz`（36,698基因 × 10 PBMC样本；5 RA-ILD vs 5 RA-nonILD） | CPM/log2 + DESeq2 size-factor；全转录组 Welch DE + BH；CXCL9/10/11/IFNG 等 15 目标基因精确双侧置换（C(10,5)=252）；IFN 模块精确置换；火山图 + 目标热图 |
| `02_GSE199152_lung.py` | `08_Public_Data_Expansion_20261118/public_data/GSE199152_GeneCount.tsv.gz`（27 肺活检；series_matrix 提取诊断：20 IPF-UIP、3 RA-UIP、4 CTL） | DESeq2 归一化；3 组对比全转录组 DE + BH；目标基因精确置换（RA-UIP vs IPF-UIP 1771、vs CTL 35、IPF vs CTL 10626 分割）；纤维化/IFN 模块置换；hub 基因 Spearman 相关网络与 degree proxy；火山图 |
| `03_GSE142540_BALF.py` | 已有真实结果表 `S16_GSE142540_BALF_module_results.tsv` + `S18_mechanistic_evidence_matrix.tsv`（RAW.tar 不在本地包内，使用真实汇总表做二次分析） | 模块结果 BH 重算、排序；机制证据矩阵标准化打分；模块条形图 |
| `04_zenodo_olink.py` | `03_Supplementary/validation_zenodo_7872791/validation_data/` 下 AIFI（101×43）、JH（364×29）、C2 biomarker AUC（85×5）真实 Olink 数据 | 两队列 Olink 蛋白组差异分析（Welch+BH）；核心趋化因子精确/大样本置换；Score 与蛋白 Spearman 相关 + 高 Score AUC；跨队列方向一致性；C2 标志物 AUC 表 |
| `05_GWAS_region.py` | `S1_chr4_region_sumstats.tsv`（58,297 变异 × 6 outcome）+ `SupplementaryTableS17_IPF_GWAS_chr4_CXCL_region_variants.tsv`（7,166 变异）+ T6共定位 | 分结局区域汇总；CXCL10 rs143799975 / CXCL11 rs35170645 ±100kb/±500kb cis 窗口；top30 变异；50kb 距离独立信号；与 IPF 变异注释合并；区域曼哈顿/局部图 |
| `06_MR_integration.py` | `T1`–`T4`、`T6` 真实 MR/中介/组织 eQTL 汇总表 | BH FDR 重算；显著性判定；中介 indirect=b1×b2 重算并校验与表一致；eQTL MR 显著性；共定位最佳模型判定；Step1 MR 森林图 |
| `07_cross_dataset_integration.py` | 上述 01–06 的真实输出 + 原 `S18` 机制矩阵 | 按基因/蛋白跨血液转录组、肺转录组、两队列蛋白组、GWAS/MR 汇总证据；每特征层数、显著层数、方向一致性；跨组学证据条形图 |

## 主要结果（运行后核对）
- GSE244596 PBMC：5v5 小样本，全转录组 1,444 基因 p<0.05，BH q 无 <0.05；CXCL9/10/11 精确置换方向为正但 q>0.05（与原文低功效方向性结论一致）。
- GSE199152 肺：RA-UIP vs IPF-UIP 有 223 个 q<0.05；CXCL9 log2FC=1.94、精确 p=0.049（BH q=0.134，方向性）；IPF-UIP vs CTL 纤维化基因 THBS2/TIMP1/POSTN/CD19 均 q<0.001。
- Zenodo Olink：AIFI 炎症组 42 vs 非炎症 59，32/36 蛋白 q<0.05；JH Healthy 289 vs Inflammatory PASC 34，16/17 蛋白 q<0.05；CXCL9/10/11/IFNG/TNF/IL6 两队列方向完全一致。
- GWAS：6 个 outcome 的区域汇总；rs143799975 (CXCL10) 与 rs35170645 (CXCL11) 在 ±100kb/±500kb 窗口内均存在，cis 窗口存在更强区域信号（如 rs117924727 p≈2e-5）。
- MR：T1/T2/T4 显著性经 BH 重算；T3 中介 indirect=b1×b2 与表内值完全一致（如 GCST90274758-FG_ILD：-0.0047181），结构正确。
- 跨组学：CXCL10/CXCL11 在 6 个证据层出现、各 2 层 q<0.05 且方向一致；纤维化基因 POSTN/THBS2/TIMP1/CD19 主要在肺组织层显著。

## 数据边界（真实、不虚构）
- `GSE142540` 的 RAW.tar、`GSE307297` 单细胞 RAW（~2.7Gb）、`GCST90935581` 完整 GWAS、`GCST90984755.h.tsv.gz` 均不在本地包内；相应脚本使用包内已有的真实汇总结果表，不生成伪造的单细胞计数或空间转录组结果。
- `C2` 表实际为 5 列（Marker/pAUC/pAUC_low/pAUC_hi/Biomarker），脚本按真实列读取。

## 文件位置
- 代码：本目录 `.py` 文件；结果：`results/`；图：`figures/`；日志：`logs/`。
- 汇总表：`真实数据分析结果汇总_20261120.xlsx`（本目录）。

## 14. 投稿级绘图规范（2026-11-20 更新）
- 所有图均统一使用 Times New Roman（由 C:\Windows\Fonts\times.ttf 等字体文件嵌入；PDF 使用 pdf.fonttype=42 嵌入为 Type42，保留矢量文字）。
- 所有图均通过 common_utils.setup_plot() 设置：字号 8 pt，标题 9 pt，白色背景，mathtext.fontset="stix"，figure.dpi=1200，savefig.dpi=1200。
- common_utils.save_fig() 同时输出两套文件：矢量版 *.pdf，以及逐图 1200 dpi 的 *.png（PNG 元数据内嵌 DPI，便于投稿系统与审稿端检查）。
- 图形样式参考：
  1. Scanpy plotting API（scatter/heatmap/dotplot/tracksplot/violin/stacked_violin/matrixplot，及其 settings 字体/颜色配置）；
  2. Seurat visualization/spatial vignette（DotPlot、FeaturePlot、VlnPlot、DoHeatmap、SpatialFeaturePlot，粗框轴与内刻度）；
  3. scverse/SquidPy 教程中的单细胞与空间组学制图规范；
  4. REA 逆向本地论文 C:\Users\Administrator\Desktop\单细胞肿瘤.pdf：A macrophage co-expression signature enables robust prognostic prediction in glioblastoma, Translational Oncology 68 (2026) 102784, doi:10.1016/j.tranon.2026.102784。其 Fig 1-4 的 UMAP、marker dot/violin、通路 NES 热图、森林图、C-index 热图等为本次配色、布局、粗框轴、红蓝发散热力图与分类色板提供参考。
- 当前共 13 张成图，每张均含 .pdf 与 .png 两个版本。字体/DPI 已用 verify_figure_style.py 校验：13 张 PNG 均为约 1200 dpi，13 张 PDF 均含 TimesNewRomanPSMT/TimesNewRomanPS-BoldMT 嵌入字体。
- 结果汇总 Excel 真实数据分析结果汇总_20261120.xlsx 的“图文件清单”现已记录图文件名、字体、DPI、样式来源；“分析总览”的图文件字段已更新为 .pdf/.png 双版本。
