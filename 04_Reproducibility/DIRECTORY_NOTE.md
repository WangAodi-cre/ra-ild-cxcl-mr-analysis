> **R39 authoritative values (2026-11-13)** — `04_supplementary/CODE_CENSUS_R38.json`: archived `.py` = **122** (111 top level + 11 `rr_figures/`), ten functional buckets sum to 122, recursive working-tree `.py` = 165, excluded `_backup_pre_*` `.py` = 43, excluded `.pyc` = 139. The `117 / 106 / 11 / 114 / 103 / 150 / 160` figures appearing in the historical snapshots below are earlier R36/R38 counts and are retained for provenance only; the manuscript §8, `06_Submission_Fields/RR_ADMIN_CHECKLIST.json` §10 and `04_supplementary/README_AUDITS.md` R39 note all use 122. The current working tree holds 126 `.py` (113 + 13), i.e. four scripts added after the 2026-11-13 census; they do not change the deposited census.

# DIRECTORY_NOTE — archive contents and exclusions

This directory is the code and results archive deposited as Supplementary Data with the manuscript.

## Included
- 05_methods_repro/: 117 Python files (106 at top level, 11 under rr_figures/).
- 03_tables/ and 04_supplementary/: deposited result tables and audit outputs.
- ENVIRONMENT.md, requirements.txt, REPRODUCIBILITY.md.

## Excluded, and why
- Compiled artifacts under __pycache__: build products, not source. Excluded so that a recursive file count matches the 117 stated in the manuscript's Code availability section.
- Pre-revision script backups under rr_figures/_backup_pre_* (68 files, 43 of them .py, in seven directories plus one top-level directory holding a single superseded Markdown copy; measured 2026-11-13; see the correction section below): working history during revision, deliberately not deposited because each is superseded by the current script of the same name.
- Superseded figure sets at 220 mm and RGBA: excluded. The submission artwork is 02_figures/rr_figures/ only.

## Note on counts
A recursive listing of the archived source returns 117 .py files (106 at top level, 11 under rr_figures/). A listing that also counted the excluded backup copies returns 160; that number describes the working tree, not the deposit. Compiled caches (__pycache__, 139 .pyc files at the 2026-11-13 census) are build products and are excluded. The file-by-file census, its exclusion rule and the ten functional groups that sum to 117 are machine-readable in 04_supplementary/CODE_CENSUS_R38.json, emitted by 05_methods_repro/R38_code_census.py.

## Regenerating the figures to the journal's minimum text size
Two changes are needed together in `rr_figures/make_fig*.py` and `rr_figures/make_supp*.py`, and applying either one alone does not work.

1. Scale every explicit `fontsize=` literal up by a factor of at least 1.6. The scripts carry two classes of text: implicit sizes, which `figstyle.apply_style()` already lifts through `RR_MIN_LINEWIDTH=1`, and explicit `fontsize=` literals inside each panel, which that environment variable never touches. The explicit literals are the ones that fall below 8 pt, so they have to be scaled in the source.
2. Disable `bbox_inches="tight"` on every `savefig`. With tight bounding enabled the canvas grows along with the text, so enlarging the fonts enlarges the drawn width in step; measured at a fixed 180 mm column that leaves the effective point size unchanged or lower. Setting `bbox_inches=None` makes the declared canvas width authoritative, so an enlarged font raises the effective point size at 180 mm instead of cancelling out.

Do not reach for a wider canvas instead: widening the declared width lowers the effective point size at a fixed 180 mm column, which is the opposite of the intended effect.

## Maintenance convention: verify paths after any mechanical edit
The manuscript cites deposited files by their literal names inside code spans. A search-and-replace that normalises citation wording will also rewrite those names, because to a regular expression they look the same. Before any such pass, exclude code spans and path-like tokens; after it, re-read every cited path and confirm it still resolves to a real file. This is not hypothetical: normalising the supplementary-table citation form once rewrote two filenames (`TableS6_weight_sensitivity.csv` and `TableS1_step1_full_panel.tsv`) before the error was caught by re-reading the tree.

The scripts use `wd = rr_figures/` for their own working files and export to the absolute path `G:/Gutai 3/submission/02_figures/rr_figures`. A batch re-render into a scratch directory therefore has to rewrite that absolute prefix in the source before exec, not the shorter relative fragment `submission/02_figures/rr_figures`, or the render will write over the deposited artwork. `rr_figures/make_fig3.py` carries a UTF-8 BOM, so read the scripts with `encoding="utf-8-sig"`.

---

## 修正段（2026-11-12，pre-submission review清单第 12 项，实测）

稿件 L484 原文写"36 个备份（六个目录）与 11 个直接脚本"，经本日实测修正如下：

| 项目 | 稿件原值 | 2026-11-12 实测 |
|---|---|---|
| `rr_figures/` 直接 `.py` 脚本数 | 11 | **11（不变，正确）** |
| `_backup_pre_*` 备份文件数（所有文件，递归） | 36（六目录） | **68（七个 `_backup_pre_*` 目录）**：rr_figures/ 下 `_backup_pre_rr_linewidth` 12、`_backup_pre_rr_fontfloor` 12、`_backup_pre_rr_explicit_fontsize` 12、`_backup_pre_rr_floor_v3` 12（各含 6 个 `.py` + 元数据/中间件）、`_backup_pre_R32_rerender` 6、`_backup_pre_R32_rerender2` 6（各 6 个 `.py`）、`_backup_pre_RR_fix_20261112` 7（7 个 `.py`）；顶层 `_backup_pre_RR_fix_20261112` 1（REPRODUCIBILITY.md 修订前副本） |
| 全目录 `.py`（不含 `_backup_pre_*` 与 `__pycache__`） | — | **114**（顶层 103 + rr_figures/ 11），与本文件"Included"节及稿件 L480 一致 |

计数口径说明：36 → 68 的差额来自 R36 六图重渲染期的四轮字体修正备份（每轮 12 个文件）与本日 RR 修复的图件脚本备份（7 个 `.py`）与文档备份（1 个）。备份目录始终不属于沉积内容，稿件 §7 的排除声明不变；L484 的数字由稿件轨道按本表更新。

---

## R38 计数刷新（2026-11-13，现行值）

上表为 2026-11-12 快照，其 114/103 为当日实测；本日新增 `A19_enumerable_ci_rederived.py`、`A20_first_citation_audit.py`、`R38_code_census.py` 三个脚本后，现行值由 `R38_code_census.py` 重新普查：

| 项目 | 2026-11-12 快照 | 2026-11-13 现行 |
|---|---|---|
| 归档 `.py`（排除备份与 `__pycache__`） | 114 | **117**（顶层 106 + rr_figures/ 11） |
| 递归 `.py`（含备份） | 150 | **160** |
| 备份 | 68 文件 | **43 `.py`**（68 文件含元数据） |
| 编译 `.pyc` | 135 | **139**（构建产物，随本地运行变化） |

本文件 "Included" 节、"Note on counts" 节与稿件 §7 已按现行值更新；历史快照保留在本节以存审计轨迹。机器可读凭证：`04_supplementary/CODE_CENSUS_R38.json`。


## R40/R41 v3 build entry (2026-11-14)

`RR_build_word_v1.py` is derived verbatim from `RR_build_word_v1.py` with only four identifier substitutions (docstring, `MD`, `DOCX`, `TMP_MD`); pandoc 3.12.1 + python-docx pipeline unchanged. `_verify_rr_docx.py` replaces the v2 probe set with R41-aware probes (published 5788 / strict 6609, 289-word single-paragraph abstract, eight first-use definitions, KS/χ², §S-E.3 pointer, guards). Both scripts are additive; the v2 chain remains intact for audit.

---

## Synchronisation note (2026-12-01)

This document has been synchronised with the current submission-package directory structure. The legacy directory `04_Reproducibility` is now `04_Reproducibility`, and document references have been updated from `RR_MANUSCRIPT_v2.docx` to `RR_MANUSCRIPT_v2.docx`, `RR.txt` to `RR.txt`, `ZENODO_UPLOAD_READY.md` to `ZENODO_UPLOAD_READY.md`, and `RR_ALL_TABLES_ThreeLine.docx` to `RR_ALL_TABLES_ThreeLine.docx`. References to legacy subdirectories (`rr_figures/`, `_r43_final_build_chain/`, `A7_dense/`, `A23_ldaware/`, `repair_logs/`, `03_tables/`, `04_supplementary/`, `05_methods_repro/`, `00_Manuscript/`, `05_Literature_And_Audit/`, `06_Submission_Fields/`) that are not present in the current submission package are retained for provenance; the actually deposited analysis files are the 79 files under `04_Reproducibility/` and the 13 files under `08_Analysis_Results/`. The current package root is `I:/Gutai 3/RR_Submission_20261117/RR_Submission_Package_ Revised_20261118/`.
