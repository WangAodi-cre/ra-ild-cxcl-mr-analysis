# 复现工作流（Reproducibility Workflow）

**项目**：RA → ILD 的遗传因果结构，及 CXCL 趋化因子中介的否证
**最后更新**：2026-11-08 22:10
**适用环境**：Windows / PowerShell

---

## 0. 环境与工具

| 组件 | 路径 | 版本/说明 |
|---|---|---|
| Python | `F:\python\python.exe` | 含 numpy / pandas / scipy / pyyaml / zstandard |
| PLINK 1.9 | `H:\bioinformatics\ldref_1000g\plink.exe` | v1.90b7.1 |
| Rscript | `C:\Program Files\R\R-4.6.1\bin\Rscript.exe` | 含 coloc / susieR / data.table / MendelianRandomization |
| 工作目录 | `G:\Gutai 3` | 所有脚本与中间产物 |
| 投稿目录 | `G:\Gutai 3\submission` | 最终交付物 |

**注意**：
- 无 `ldsc` 模块；`eur_w_ld_chr.tar.bz2` 为 0 字节，两个官方下载 URL 均 404 → **LDSC 不可用**
- PowerShell 内联 `python -c "...f-string..."` 易触发引号转义错误 → **一律写 `.py` 文件再执行**

---

## 1. 输入数据（不可变基座）

| 文件 | 大小 | SHA-256 前 16 位 | 用途 |
|---|---|---|---|
| `E:\DATA\FinnGen_R13\GWAS\finngen_R13_ILD_ENDPOINTS.gz` | 803.3 MB | `9760798636261880` | ILD 结局 / 反向暴露 |
| `...\finngen_R13_M13_RHEUMA.gz` | 805.2 MB | `842b735ddc899636` | RA 暴露 |
| `...\finngen_R13_M13_SJOGREN.gz` | 801.0 MB | `20d7be3e0557716b` | 反向对照 |
| `...\finngen_R13_M13_SYSTCONNECT.gz` | 805.1 MB | `b47007429eae8371` | 等功效对照 |
| `...\finngen_R13_M13_SYSTSLCE.gz` | 787.9 MB | `47c7a05027eea3b6` | 梯度 |
| `...\finngen_R13_L12_LUPUS.gz` | 788.3 MB | `522bd1b2bee3865a` | 梯度 |
| `...\finngen_R13_M13_MYOSITIS.gz` | 790.2 MB | `692572c066be18d8` | 梯度 |
| `...\finngen_R13_L12_PSORIASIS.gz` | 805.1 MB | `113066e4bbe38fb0` | 梯度 |
| `...\finngen_R13_I9_CHD.gz` | 810.4 MB | `780fe917bdeca2e0` | 梯度（非自免对照） |
| `G:\Gutai 3\coloc_work\gwas_catalog\GCST90018863.h.tsv.gz` | 606.4 MB | `2f6621074877ebce` | UKB ILD |
| `...\GCST90018908.h.tsv.gz` | 649.6 MB | `af59a3f25ff67e09` | UKB PF |
| `H:\bioinformatics\SMR\SMR\30.SMR\1000G.EUR.hg38\1000G_EUR_Phase3_hg38_nodup.bim` | 2041.3 MB | `6e5b06de3361e9ff` | LD 参考 |
| `coloc_work\egtl_sig_all.tsv` | 0.5 MB | `26300078e55fc50d` | GTEx v11 eQTL |
| `coloc_work\inflam_outcome_lookup.tsv` | 10.7 MB | `4acdb1e2d0e56c6d` | 91 因子结局查找 |
| `coloc_work\mrtools\RHEUMA_gws.tsv` | 0.1 MB | `5f74065d9c576f40` | RA 工具效应量 |
| `coloc_work\mrtools\pr_RHEUMA.prune.in` | — | `cffb16960dadcd4f` | RA 18 工具 rsID |
| `coloc_work\ukbppp\CXCL9/10/11*.txt.gz` | 各 0.4 MB | 见 provenance | UKB-PPP cis-pQTL |
| `coloc_work\cxcl_coloc\cxcl_region_all.tsv` | 4.6 MB | `47fa32bd42e847a9` | chr4 区域 sumstats |

**完整指纹**：`submission/05_Literature_And_Audit/audit/INPUT_PROVENANCE.json`

### 数据来源与许可

| 数据 | 来源 | 说明 |
|---|---|---|
| FinnGen R13 | `https://r13.finngen.fi/`（需申请） | 官方 API `https://r13.finngen.fi/api/phenos` 可取病例数（本次已抓，2026-11-08） |
| UKB ILD/PF（Sakaue 2021） | GWAS Catalog `GCST90018863` / `GCST90018908` | hg19 as distributed，GRCh38 after rsID harmonisation（GCST90018863：469,827；GCST90018908：469,126） |
| GTEx v11 eQTL | `GTEx_Analysis_v11_eQTL`（本地 parquet） | GRCh38 |
| UKB-PPP cis-pQTL | 本地课程包 `cis_ukb.zip` | **格式陷阱见 §5.3** |
| SCALLOP 91 蛋白 | Zhao JH 2023 *Nat Immunol*（本地课程包） | GRCh37，**合规风险需自查** |
| 1000G EUR hg38 | SMR 参考面板 | GRCh38 |

---

## 2. 全流程（按依赖顺序）

> 每一步都标注 **输入 → 脚本 → 输出 → 校验点**。可单独重跑。

### 阶段 A：暴露侧工具变量

```powershell
cd 'G:\Gutai 3\coloc_work'
# A1. RA 工具 18 个（已预先用 PLINK 剪枝，r2<0.001，MHC 已剔）
Get-Content mrtools\pr_RHEUMA.prune.in
# -> 18 个 rsID

# 校验：F 全部 >10（用 AUDIT_primary_rederive.py [A] 段）
F:\python\python.exe AUDIT_primary_rederive.py
```

**校验点**：18 个 rsID；F min 29.8 / median 34.2 / max 74.3；sum R²=4.63%

### 阶段 B：主结果（RA → UKB ILD）

```powershell
F:\python\python.exe AUDIT_primary_rederive.py
```

**输出**：`audit_primary_rederived.json`
**校验点**（必须完全命中）：

| 量 | 期望值 |
|---|---|
| β (1/sy²) | 0.484267 |
| se | 0.0934716 |
| p | 2.20825e-07 |
| OR | 1.62298 |
| Cochran Q p | 0.8743 |
| 可用工具数 | 17（rs4731532 在 UKB 缺失） |

**等位对齐 ledger** 会逐 SNP 打印解算方式（`match` / `swap` / `strand_flip_palindromic`）。

### 阶段 C：第一步 MR（RA → 91 炎症蛋白）

```powershell
F:\python\python.exe mr_step1_robust.py       # 已修正为 w=1/sy^2
F:\python\python.exe AUDIT_step1_rederive.py  # 独立复核
```

**输出**：`mr_step1_robust.csv`（87 行）、`AUDIT_step1_rederived.csv`
**校验点**：Bonferroni（0.05/91）通过 **5 个**：CXCL9 (7.51e-08)、CXCL10 (9.38e-06)、CD5 (3.95e-05)、CXCL11 (2.06e-04)、IL-12B (3.67e-04)

### 阶段 D：第二步 MR + 中介合成

```powershell
F:\python\python.exe mr_step2_inflam.py             # 550 行
F:\python\python.exe mr_mediation_final.py          # 188 行
F:\python\python.exe mr_mediation_reweight.py       # 764 行（双口径对照）
F:\python\python.exe mr_mediation_ukbppp.py         # 20 行（UKB-PPP cis）
```

**校验点**：中介层新口径 `p_ind<0.05` 仅 4–5 条同向，**0 条过 Bonferroni（α=0.05/382=1.3e-4）**

### 阶段 E：组织层 eQTL MR

```powershell
F:\python\python.exe mr_egtl_reweight.py
```

**输出**：`mr_egtl_reweighted.csv`（80 行）
**校验点**：

| 基因 | 组织 | 结局 | β | p |
|---|---|---|---|---|
| DSP | Lung | FG_ILD | −0.1866 | 1.10e-11 |
| DSP | Lung | UKB_ILD | −0.2213 | 2.90e-09 |
| MUC5B | Skin_Sun_Exposed | FG_ILD | +0.4921 | 2.62e-32 |

### 阶段 F：反向 MR（ILD → 各结局）

```powershell
F:\python\python.exe AUDIT_reverse_equalpower.py
```

**做什么**：
1. 流式扫 `finngen_R13_ILD_ENDPOINTS.gz`（21,327,043 行）→ 1,047 个 p<5e-8 GWS
2. `plink --extract ... --indep-pairwise 1000 50 0.001` → **9 个独立工具**
3. 对 9 个结局跑 IVW（最近链回文规则）

**校验点**：

| 结局 | n | β | p | Qp |
|---|---|---|---|---|
| FG_ILD（内部对照） | 9 | **+1.0000** | 2.9e-88 | **1.0000** |
| FG_RA | 9 | +0.0742 | 0.0234 | 0.0225 |
| FG_MYOSITIS | 9 | +0.3799 | 0.0033 | 0.3822 |
| FG_SYSTCONNECT | 9 | +0.0171 | 0.592 | 0.0867 |

**内部对照 β=1.0000 / Q=0 是流程正确性的关键判据** —— 若此值不为 1，说明抽取或对齐有误。

### 阶段 G：等功效配对（同阶段 F 脚本）

**校验点**：FG_RA (N_eff=15,911, χ²=38.30) vs FG_SYSTCONNECT (N_eff=16,307, χ²=10.23) → **N_eff 比 1.025、χ² 比 3.745**

### 阶段 H：共定位（依赖已有区域 sumstats）

```powershell
cd 'G:\Gutai 3\coloc_work'
& 'C:\Program Files\R\R-4.6.1\bin\Rscript.exe' run_cxcl_coloc.R
& 'C:\Program Files\R\R-4.6.1\bin\Rscript.exe' run_cxcl_controls.R
```

**输入**：`cxcl_coloc/cxcl_region_all.tsv`（58,297 行）
**校验点**：9 对 H4 **最大 0.0867**；阳性对照 CXCL10~CXCL11 **H4=0.634**

### 阶段 I：代码自检（改动代码后必跑）

```powershell
F:\python\python.exe AUDIT_code_selftest.py    # T1 等位 / T2 IVW
F:\python\python.exe AUDIT_selftest2.py        # T3 LD  / T4 coloc
```

**校验点**：T2 要求 IVW 从合成数据恢复植入 β=0.50（容差 0.05）；T3 要求 `--r2 == (--r)^2`；T4 要求共享信号 H4>0.8、独立信号 H4<0.2。

### 阶段 J：文献核验

```powershell
F:\python\python.exe AUDIT_literature_verify.py
```

**校验点**：RA×ILD×MR 命中 17；RA×IPF 共享遗传 4；CXCL10×fibrosis×inhibitory 45。

---

## 3. 已知偏差与决策记录

### 3.1 IVW 权重（最关键的修正）

**错误**：`w = 1/se_exposure²`（10 个脚本）
**正确**：`w = 1/se_outcome²`

**代数证明**（`ivw_derivation.py` 三式互验）：

```
Wald 比值        r_i = by_i / bx_i
一阶方差         v_i = sy_i² / bx_i²
IVW             b   = Σ(r_i/v_i) / Σ(1/v_i)
                se  = 1/√(Σ(1/v_i))

代入：Σ(r_i/v_i) = Σ(bx_i·by_i/sy_i²)
     Σ(1/v_i)   = Σ(bx_i²/sy_i²)
=>   b  = Σ(w bx by)/Σ(w bx²),  se = 1/√(Σ(w bx²)),  w = 1/sy_i²
```

**三种写法（Wald 比值 / WLS w=1/sy² / 比值尺度 w=bx²/sy²）实测收敛到同一点**：
`b=0.484267, se=0.093472, p=2.21e-07`

### 3.2 回文位点链方向

**规则**（`AUDIT_fix_palindromic.py`）：A/T 或 C/G 对，比较 `|af_exp − af_out|`（同链）与 `|af_exp − (1−af_out)|`（反链），取更近者；两者差 <0.02 时拒绝。

**受影响**：主结果 2/17（rs2149083、rs143365361）；反向 2/9（rs2251795、rs2541693）
**影响**：主结果 OR ±3.2%，p 仍在 1e-06～1e-07

### 3.3 UKB-PPP 表头陷阱

文件表头 `... LOG10P EXTRA p gene rsids2` 中：
- **`p` 列实为蛋白名**（如 `CXCL10`）
- **`gene` 列实为 rsID**（如 `rs62314890`）
- BETA 相对 **ALLELE1**（= 代码里的 `ea`）
- `LOG10P` = −log10(P)，需变换

**误读后果**：完全读错。任何重跑必须先核对这一列语义。

### 3.4 数据版本

| 数据 | 版本 | 坐标 |
|---|---|---|
| FinnGen R13 | GRCh38 | #chrom/pos/ref/alt/rsids/pval/beta/sebeta/af_alt |
| UKB GCST90018xxx | GRCh38 harmonised | chromosome/base_pair_location/effect_allele/other_allele/... |
| GTEx v11 | GRCh38 | parquet `variant_id` = `chr_pos_ref_alt_b38` |
| SCALLOP 91 蛋白 | **GRCh37** | 与结局一律 **rsID 匹配**，不用坐标 |
| eQTLGen (历史) | GRCh37 | IFNAR1 探针 GRCh37 34,714,451 ↔ GRCh38 33,005,177–33,197,661，偏移 **−1,593,772 bp** |

### 3.5 已废弃/撤回的历史结论

| 结论 | 状态 | 原因 |
|---|---|---|
| 主结果 p=3.26e-34 / se=0.0393 | ❌ 撤回 | `w=1/sx²` 权重错误 |
| 第一步「已修正为 1/sy²」 | ❌ 撤回 | 审计证明当时仍为 `1/sx²` |
| CXCL10 中介 3.5% / 4.9% / 13.0% | ❌ 撤回 | 正确权重下 p_ind 0.10–0.83 |
| 「RA→ILD MR 未检出」 | ❌ 撤回 | 实为 16–17 篇 |
| 「加性双轴未检出」 | ❌ 撤回 | 41174273、40090204 |
| 「CXCL10 不促成纤维化首次提出」 | ❌ 撤回 | **15205180 (2004)** |
| 「RA→ILD 中介 MR 未做过」 | ❌ 撤回 | 39260308、42862269 |
| PLINK `--r` 当 r² 读 | ❌ 撤回 | 应使用 `--r2` |
| 条件分析 `z_cond = z − R·z[j]` | ❌ 撤回 | 35 倍过度离散，必然选 H3 |

---

## 4. 一键复跑（推荐）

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

---

## 5. 故障排查

| 症状 | 原因 | 处理 |
|---|---|---|
| `SyntaxError: '(' was never closed` | PowerShell here-string 吞掉尾括号 | 用 `write` 工具直接写文件，勿用 `-c` 内联 |
| `UnicodeEncodeError: 'gbk' codec` | Windows 默认编码 | 脚本首行加 `sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')` |
| PLINK `Invalid --from-bp parameter 'NA'` | 位置未定义 | 先确认 `.bim` 里有该坐标 |
| `FileNotFoundError: *_ref.bim` | `--extract` 后无变异（面板不含该位点） | 换完整参考面板而非裁剪面板 |
| `zstandard.ZstdDecompressor().decompress` 报 content size | DSH 会话日志流式压缩 | 用 `stream_reader` |
| 反向 MR `Q p < 0.001` 且 b 符号翻转 | 工具集全在单一位点（如 chr5 TERT） | 从**全量 GWAS** 重新抽 GWS + 全基因组剪枝 |
| coloc `minimum p value is: 0.99` 警告 | `varbeta` 误传成 `sd` | 传方差 `se^2`，并显式给 `sdY` |

---



---

## 阶段 K：MVMR 排除吸烟（pre-submission review人必问）

```powershell
cd 'G:\Gutai 3\coloc_work'
F:\python\python.exe MVMR_valid.py        # 最终版：独立构造两套工具
F:\python\python.exe MVMR_condF_DIAG.py   # 条件 F 诊断（记录为何不报）
```

**关键设计**：
- RA 工具：`mrtools/pr_RHEUMA.prune.in`（18 个，marginal F 38.3）
- 吸烟工具：`finngen_R13_EVER_SMOKER.gz` **自身**的 GWS 集合（4,792 个，剪枝至 37 个，marginal F 25.6）
- 合并后严格再剪枝（r2<0.001）→ **37 个可用**

**校验点**：

| 暴露 | OR | p |
|---|---|---|
| RA | **1.5753** | **1.71e-08** |
| Ever-smoking | 1.0124 | 0.9118 |

- 同 37 SNP 单变量 RA：OR 1.5758 → **MVMR 衰减 −0.1%**
- 暴露效应向量相关 r = **+0.0010**（工具完全可分）

**不报条件 F**：Sanderson 2019 的条件 F 需个体级残差化，汇总数据实现返回退化值（F≈0，与 marginal F 11.1/25.6 矛盾）。改为报告 marginal F + 暴露可分性 + 估计本身。

**⚠️ 早期版本已废弃**：`MVMR_smoking.py` / `MVMR_smoking2.py` 用 RA 工具代理吸烟，marginal F 仅 1.2（无效）。保留作审计轨迹。

---

## 阶段 L：GEO 人体组织验证（validation 条款）

```powershell
cd 'G:\Gutai 3\coloc_work'
F:\python\python.exe GEO_DL.py          # 下载 GSE244596 表达矩阵
F:\python\python.exe GEO_CHECK3.py      # 确认是原始 counts
F:\python\python.exe GEO_VALIDATE2.py   # CPM 归一化 + 精确置换检验
```

**数据**：GSE244596（外周血 PBMC，**5 RA-ILD vs 5 RA-nonILD**），36,698 基因 × 10 样本（组织身份依 GEO 官方 Series 记录修正，原稿误写"人肺组织"）

**方法要求**：
1. **必须 CPM 归一化**（原始 counts 库大小差 1.24 倍）
2. **必须用精确置换检验**（n=5 vs 5，渐近检验不可靠；252 种 5-vs-5 切分）
3. **必须做 BH-FDR**
4. **必须报管家基因阴性对照**

**校验点**：

| 基因 | log2 差异 | 置换 p | FDR |
|---|---|---|---|
| CXCL9 | +0.039 | 0.865 | 1.00 |
| CXCL10 | +0.138 | 0.746 | 1.00 |
| CXCL11 | +0.113 | 0.183 | 0.90 |

- **管家基因阴性对照**：7 个中 0 个 p<0.05（期望随机约 0.4 个）→ 无系统偏倚
- **功效边界**：n=5 vs 5 只能检出约 1.6–2.0 log2 单位的差异 → 阴性=功效不足，不是「无差异」

**⚠️ 严格约束**：不得写「CXCL 在 RA-ILD 肺中升高但不因果」——本数据集**未检出升高**。只能写「独立组织一致性检验，与 MR 阴性一致，但功效不足」。

---

## 阶段 M：期刊政策实证核验（RR）

```powershell
cd 'G:\Gutai 3\coloc_work'
F:\python\python.exe RR_JOURNAL_REQUIREMENTS.md   # 扫描 RR 全部 MR 论文的湿实验关键词
F:\python\python.exe RR_JOURNAL_REQUIREMENTS.md    # 2023-24 vs 2025-26 趋势
F:\python\python.exe validation_assets.json   # 我方验证资产盘点
F:\python\python.exe JOURNAL_VERIFY2.py  # 40 本期刊收录量
F:\python\python.exe JOURNAL_FIT.py      # 期刊 RA×ILD 发文倾向
```

**关键校验点**：
- RR 2023–2024：MR 论文中 **88.3%** 无湿实验
- RR 2025–2026：降至 **23.3%** → 验证要求在收紧
- RA×ILD×MR 发文：Rheumatology 2、Seminars 6、Clinical Rheumatology 5、Thorax 3、BMJ Open Resp Res 3、Respiratory Research 4

---
## 6. 目录约定

```
G:\Gutai 3\
├─ coloc_work\                      # 全部分析脚本与中间产物
│  ├─ AUDIT_*.py / .json            # 本次审计
│  ├─ AUDIT_backup_scripts\         # 补丁前原始脚本
│  ├─ mrtools\                      # RA 工具
│  ├─ inflam_scan\                  # 91 因子 × RA 位点 / GWS 位点
│  ├─ ukbppp\                       # UKB-PPP cis-pQTL
│  ├─ cxcl_coloc\                   # chr4 区域 sumstats + coloc 结果
│  └─ gwas_catalog\                 # UKB ILD/PF 全量
├─ ra_ild_counter\                  # 反证检索
├─ scoop_ra_ild\  scoop_dsp\        # 撞车检测
├─ verify_rs2076295\                # 位点级确认
└─ submission\                      # 投稿交付
   ├─ 01_manuscript\
   ├─ 02_figures\
   ├─ 03_tables\
   ├─ 04_supplementary\
   ├─ 05_methods_repro\             # 本文件
   ├─ 06_literature\
   └─ 05_Literature_And_Audit/audit\                     # 输入指纹 + 审计报告
```

---

## 1a. 修复轮新增脚本（v1.2，2026-11-10）

本节脚本为响应五轮模拟审稿的修复而新增；每个脚本都可独立重跑，输出即稿件所报数字。

| 脚本 | 用途 | 输出 |
|---|---|---|
| `L1_mediation_mde.py` | 用 delta 方法从沉积的 b1/p1/b2/p2 反算每个中介单元格的间接效应标准误，据此给出该筛查在 Bonferroni α 与 80% 功效下的最小可检出间接效应与对应介导比例 | `04_supplementary/AUDIT_mediation_mde.json` |
| `L2_apply_repairs.py` | 以精确字面替换方式应用稿件修订（55 处），目标串缺失即报错中止 | 修改 `01_manuscript/RR_MANUSCRIPT_v2.docx` |
| `L3_reformat_refs.py` / `L3b_fix_refs.py` | 把参考文献从 ICMJE 式改写为 RR:L261 的 Vancouver 形态 | 同上 |
| `L4_typography.py` / `L4b_panels_italics.py` | 基因符号斜体、面板引用改为 `Figure 1(A)` 形式、英式拼写改美式 | 同上 |
| `L5c_fig2_combined.py` | 重排 Fig2 使 tight-bbox 宽度 ≤180 mm，并同步图内文字（87 分母、NEUTRAL 判定） | `02_figures/rr_figures/Fig2.*` |
| `L6_acceptance.py` | 验收：47 项逐条核验（含图件规格、字数、引用闭合、MDE 一致性） | 控制台 PASS/FAIL |
| `L7_final_cleanup.py` / `L9_recount.py` | 字数申报与引用覆盖重算 | 写入稿件首页申报 |
| `L8_restore_citations.py` / `L10_abstract.py` / `L12_legends.py` | 恢复 41/42/43/45 的引用、压缩摘要、同步图注 | 同上 |

**运行顺序**：`L1 → L2 → L3 → L3b → L4 → L4b → L5c → L8 → L10 → L12 → L9 → L6`。

**关键数字的可复算来源**

| 稿件数字 | 复算方式 |
|---|---|
| 中介最小可检出介导比例 ≈11% | `L1_mediation_mde.py`；`AUDIT_mediation_mde.json` 的 `min_mediated_pct_median_cell_80pct = 11.4` |
| 衰减率 −15.1 / −18.7 / −21.0% | `T0_instrument_count_sensitivity.tsv` 的 OR 列直接算术 |
| 382 = 64 × 3 × 2 − 2 | `T3_mediation_dual_scope.csv` 的 NEW 权重行按 (acc, outcome, strategy) 去重计数 |
| 87 个蛋白 | `T1_step1_RA_to_inflammatory_proteins.csv` 行数；`TableS1_step1_full_panel.tsv` |
| 条件 F 1.2×10⁻⁴ / 1.1×10⁻⁴ | `MVMR_valid.json` 的 `condF_RA` / `condF_SMK` |
| 区域 χ² z = −6.77 | `ild_region_concentration.json`；z = (mean−1)/√(2/n) |
| 字数 5,777 | `L9_recount.py`，按 RR word-count convention 口径（排除标题、图表题注、参考文献） |

---

## 1b. 严谨性审计脚本（2026-11-10，从原始数据独立重算）

这 18 个脚本不读取任何既有中间结果表，而是直接从 `E:\DATA\FinnGen_R13\GWAS\*.gz`、
`coloc_work\gwas_catalog\*.h.tsv.gz` 与 1000G 参考重算稿件所报数字。

| 脚本 | 作用 |
|---|---|
| `A1_rederive_instruments.py` | 扫描 21.3M 变异，重建 GWS 与非 MHC 集合（1,918 个） |
| `A2_rederive_primary.py` | 重算四结局稀疏 OR（FinnGen ILD 1.6249 逐位吻合） |
| `A3_weighting_check.py` | 两种加权口径对照 + CI/se 自洽性检验 |
| `A4_rederive_step1.py` | 步骤 1 五蛋白重算 |
| `A5_step1_diagnostic.py` | 逐 SNP 调和诊断 |
| `A6_subset_search.py` | 136 种组合穷举，确认唯一调和解 |
| `A7_dense_instruments.py` | PLINK 重建四档工具集 |
| `A8_prune_params.py` | 10 组参数扫描 + `--clump` |
| `A9_dense_or.py` | 密集臂 OR 重算 |
| `A10_harmonisation_rule.py` | 精确复现沉积累和规则（5/5 命中） |
| `A11_sobel_defect.py` | Sobel 公式对照（证明数值等价） |
| `A12_mde_verify.py` | 中介 MDE 与功效曲线 |
| `A13_other_claims.py` | 共定位 / 区域 χ² / 反向 / MVMR / 等功效 |
| `A14_consolidate.py` | 代码合同核验 + 总表 |
| `A15_fix_weight_label.py` | 修复 IVW 权重描述 |
| `A16_deposit_instruments.py` | 沉积 T0b / T0c 与审计 JSON |
| `A17_wire_deposits.py` | 把新沉积接入稿件（§2.2、§2.9、Limitations） |
| `A19_sync_counts.py` | 同步脚本数、字数、引用闭合 |

**环境锁定**：`ENVIRONMENT.md`（版本、种子、PLINK 调用）+ `requirements.txt`。
**审计报告**：`09_rigor_audit_20261110/FULL_RIGOR_AND_CODE_AUDIT.md`。

**已知复现边界**（详见报告 §4 与 `AUDIT_dense_reproducibility.json`）：
稀疏臂、步骤 1、共定位、区域 χ²、反向 MR、MVMR、等功效对照、中介 MDE 可精确复现；
密集臂计数（r²<0.1 报 60、重建 53）与 OR（差 0.026–0.038）不可精确复现，已在稿
件 Limitations 第九点披露，并沉积 `T0b_instrument_sets.tsv` 供读者直接核对。

---

## Synchronisation note (2026-12-01)

This document has been synchronised with the current submission-package directory structure. The legacy directory `04_Reproducibility` is now `04_Reproducibility`, and document references have been updated from `RR_MANUSCRIPT_v2.docx` to `RR_MANUSCRIPT_v2.docx`, `RR.txt` to `RR.txt`, `ZENODO_UPLOAD_READY.md` to `ZENODO_UPLOAD_READY.md`, and `RR_ALL_TABLES_ThreeLine.docx` to `RR_ALL_TABLES_ThreeLine.docx`. References to legacy subdirectories (`rr_figures/`, `_r43_final_build_chain/`, `A7_dense/`, `A23_ldaware/`, `repair_logs/`, `03_tables/`, `04_supplementary/`, `05_methods_repro/`, `00_Manuscript/`, `05_Literature_And_Audit/`, `06_Submission_Fields/`) that are not present in the current submission package are retained for provenance; the actually deposited analysis files are the 79 files under `04_Reproducibility/` and the 13 files under `08_Analysis_Results/`. The current package root is `I:/Gutai 3/RR_Submission_20261117/RR_Submission_Package_ Revised_20261118/`.
