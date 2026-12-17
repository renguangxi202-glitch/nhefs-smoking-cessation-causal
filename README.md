# Smoking Cessation and 10-Year Weight Change: A Target-Trial Emulation in R

**Seven estimators for the same causal question — propensity-score weighting, regression adjustment, g-computation, AIPW, diagnostics, IPCW sensitivity, E-value and exploratory subgroup analyses in the NHEFS cohort.**

[English](#english) | [中文](#中文)

![R](https://img.shields.io/badge/R-4.x-276DC3?logo=r&logoColor=white)
![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)
![Design](https://img.shields.io/badge/design-target%20trial%20emulation-1b3a5c)
![Estimators](https://img.shields.io/badge/estimators-7-2a9d8f)
![Inference](https://img.shields.io/badge/inference-1%2C000%20bootstrap%20resamples-e9c46a)
![Sensitivity](https://img.shields.io/badge/sensitivity-IPCW%20%2B%20E--value-e76f51)
[![Reproduce analysis](https://github.com/renguangxi202-glitch/nhefs-smoking-cessation-causal/actions/workflows/reproduce.yml/badge.svg)](https://github.com/renguangxi202-glitch/nhefs-smoking-cessation-causal/actions/workflows/reproduce.yml)

---

## English

### Overview

This repository asks a simple but methodologically rich question in preventive medicine and causal inference:

> **Among adult cigarette smokers, what is the effect of quitting smoking on 10-year body-weight change?**

Using the public **NHEFS** cohort (National Health and Nutrition Examination Survey I Epidemiologic Follow-up Study), the project frames the analysis as a **target-trial emulation** and estimates the average treatment effect (ATE, in kg) across **seven estimators** that make different modelling assumptions:

1. **Target-trial specification** — eligibility, treatment strategies, time zero, outcome and estimand;
2. **Propensity-score model** — logistic regression with pre-specified baseline confounders, including quadratic terms;
3. **Estimator comparison** — naive, OLS regression adjustment, Horvitz–Thompson IPTW, normalized stabilized IPTW, truncated IPTW, parametric g-computation and AIPW;
4. **Causal diagnostics** — propensity-score overlap, standardized mean differences (SMD) before/after weighting, effective sample size and weight distributions;
5. **Inference** — 1,000 participant-level bootstrap resamples with full re-fitting of models and weights;
6. **Sensitivity analyses** — inverse probability of censoring weighting (IPCW) for missing 1982 weight, approximate E-value for unmeasured confounding, and exploratory subgroup AIPW analyses;
7. **Reproducible outputs** — 13 tables and 5 publication-ready figures, checked by 35 automated integrity tests.

### Why this project

Public causal-inference teaching examples usually show one estimator; applied papers often report one adjusted estimate without showing how estimators behave side by side. This repository sits in between: a **compact, fully commented, one-command reproducible R workflow** for one pre-specified causal question in a classic cohort, where **every analytical choice is written down, computed and checked**.

The goal is methodological transparency: change the estimand, the confounding set or the estimator, and you can see exactly what changes and what does not. See [METHODS.md](METHODS.md) for the target-trial protocol, formulas, identification assumptions and limitations.

### Target-trial emulation

| Component | Specification |
|---|---|
| **Population** | NHEFS adult cigarette smokers aged 25–74 at the 1971 baseline questionnaire |
| **Analytic cohort** | 1,566 participants with observed 1982 weight and complete pre-specified baseline confounders (403 quit; 1,163 continued) |
| **Treatment strategies** | Quit smoking between the 1971 questionnaire and 1982 (`qsmk = 1`) vs. continued smoking (`qsmk = 0`) |
| **Time zero & follow-up** | 1971 baseline; 10-year follow-up to 1982 |
| **Outcome** | 10-year body-weight change in kilograms (`wt82_71`) |
| **Contrast (estimand)** | Average treatment effect (ATE): mean difference in 10-year weight change if everyone quit smoking vs. if everyone continued smoking |
| **Primary estimator** | Augmented inverse probability weighting (AIPW), doubly robust |
| **Inference** | Percentile bootstrap 95% CI from 1,000 participant-level resamples (seed `20261218`) |
| **Key assumptions** | Consistency, exchangeability given measured baseline confounders, positivity/overlap, no informative measurement error; censoring handled in sensitivity analysis |

### Cohort selection

Table source: [`outputs/tables/sample_flow.csv`](outputs/tables/sample_flow.csv).

| Step | N | % of initial |
|---|---:|---:|
| NHEFS participants with 1971 baseline questionnaire | 1,629 | 100.0% |
| Excluded: missing 1982 weight (censored before 1982) | 63 | 3.9% |
| Complete-case analytic cohort | 1,566 | 96.1% |
| — Quit smoking 1971–1982 | 403 | 24.7% |
| — Continued smoking | 1,163 | 71.4% |

Selected baseline characteristics (full table in [`outputs/tables/table1_baseline.csv`](outputs/tables/table1_baseline.csv)):

| Characteristic | Continued smoking (n = 1,163) | Quit smoking (n = 403) | Unweighted SMD |
|---|---:|---:|---:|
| Age, years, mean (SD) | 42.8 (11.8) | 46.2 (12.2) | 0.282 |
| Female sex, n (%) | 621 (53.4%) | 183 (45.4%) | −0.160 |
| Black or other race, n (%) | 170 (14.6%) | 36 (8.9%) | −0.177 |
| Smoking intensity, cig/day, mean (SD) | 21.2 (11.5) | 18.6 (12.4) | −0.217 |
| Smoking duration, years, mean (SD) | 24.1 (11.7) | 26.0 (12.7) | 0.159 |
| Baseline weight (1971), kg, mean (SD) | 70.3 (15.2) | 72.4 (15.6) | 0.133 |

Quitters were older, more likely to be male and White, and smoked fewer cigarettes per day but for more years — exactly the structure that makes unadjusted comparisons misleading.

### Primary results

**All adjusted estimators point to a ~3.4–3.5 kg greater 10-year weight gain after quitting smoking, compared with a naive difference of 2.54 kg.**

| Estimator | Estimate (kg) | 95% CI | Notes |
|---|---:|---:|---|
| Naive (unadjusted) | 2.54 | 1.64 to 3.54 | Unadjusted mean difference |
| OLS regression adjustment | 3.46 | 2.57 to 4.46 | Constant-effect linear model |
| IPTW (Horvitz–Thompson) | 3.42 | 2.53 to 4.52 | Unstabilized ATE weights |
| Stabilized IPTW (normalized) | 3.44 | 2.54 to 4.54 | Stable weights, mean ≈ 1 |
| Truncated IPTW (1st/99th pct) | 3.46 | 2.61 to 4.52 | Extreme weights truncated at 1.08 and 7.41 |
| G-computation (interaction model) | 3.51 | 2.65 to 4.57 | Outcome model with effect modification |
| **AIPW (doubly robust)** | **3.45** | **2.58 to 4.49** | **Primary estimator** |

![Estimator forest plot](outputs/figures/fig3_estimator_forest.png)

The unadjusted analysis understates the effect because quitters differed from continuing smokers at baseline — they were older, more likely to be male, smoked fewer cigarettes per day, and weighed slightly more at baseline. Once measured confounding is addressed, the estimate is stable across weighting, regression and doubly robust estimators.

### Diagnostics

| Diagnostic | Value |
|---|---:|
| Propensity-score range | 5.1% – 77.7% |
| Propensity-score model AUC | 0.663 |
| Maximum \|SMD\| before weighting | 0.282 |
| Maximum \|SMD\| after stabilized IPTW | 0.037 |
| Covariates with \|SMD\| < 0.10 after weighting | 18 / 18 |
| Participants inside common support | 99.4% |
| Unstabilized weight range | 1.05 – 16.70 (99th pct 7.41) |
| Stabilized weight mean (range) | 0.999 (0.33 – 4.30) |
| Truncated participants (1st/99th pct) | 32 (2.0%) |
| Effective sample size, treated / control | 326 / 1,129 |
| Outcome model R² (main terms) | 0.147 |

![Covariate balance](outputs/figures/fig1_balance_love.png)

![Propensity-score overlap](outputs/figures/fig2_ps_overlap.png)

![Weight distributions](outputs/figures/fig4_weight_diagnostics.png)

Balance after weighting is excellent: every one of the 18 model covariates has an absolute SMD below 0.04. The treated arm loses effective sample size (326 of 403) because some quitters have low propensity scores, but overlap remains adequate and trimming is not needed for the primary analysis.

### Sensitivity analyses

#### Missing 1982 weight (IPCW)

A logistic model for observing the 1982 weight was fitted in the full cohort (n = 1,629), using treatment and the same baseline confounders; observed participants were then weighted by the inverse probability of observation in addition to IPTW.

| Analysis | Estimate (kg) | 95% CI |
|---|---:|---:|
| Complete-case stabilized IPTW | 3.44 | 2.54 to 4.54 |
| IPCW + IPTW | 3.40 | 2.46 to 4.38 |

The quitting coefficient in the observation model corresponds to OR 0.60 (95% CI 0.34 to 1.05; p = 0.072), indicating modest evidence that quitters were less likely to have an observed 1982 weight. Accounting for this changes the estimate by only −0.04 kg.

#### Unmeasured confounding (E-value)

Approximate continuous-outcome E-values were computed with `EValue::evalues.OLS` (Chinn 2000 / VanderWeele 2017 conversion) using the adjusted OLS estimate:

| Basis | E-value (point) | E-value (CI bound) |
|---|---:|---:|
| OLS, conservative SD(Y) = 7.88 kg | 2.35 | 2.04 |
| OLS, residual SD = 7.32 kg | 2.45 | 2.11 |
| AIPW, conservative SD(Y) (approximate) | 2.34 | 2.00 |

An unmeasured confounder would need to be associated with both smoking cessation and weight change by a risk ratio of at least **2.35** (and at least **2.04** to move the 95% CI to include the null), conditional on measured covariates, to explain away the observed association. This is moderate rather than negligible sensitivity.

#### Exploratory subgroup analyses (AIPW)

| Subgroup | Level | n | AIPW estimate (kg) | 95% CI |
|---|---|---:|---:|---:|
| Sex | Male | 762 | 3.36 | 2.12 to 4.59 |
| Sex | Female | 804 | 3.80 | 2.29 to 5.31 |
| Baseline smoking intensity | < 20 cig/day | 561 | 2.64 | 1.36 to 3.91 |
| Baseline smoking intensity | ≥ 20 cig/day | 1,005 | 3.91 | 2.55 to 5.27 |
| Age at baseline | < 45 years | 818 | 3.09 | 1.69 to 4.49 |
| Age at baseline | ≥ 45 years | 748 | 3.73 | 2.48 to 4.97 |

![Subgroup forest plot](outputs/figures/fig5_subgroup_forest.png)

Subgroup estimates are exploratory: confidence intervals overlap and are not adjusted for multiplicity, so they should not be interpreted as confirmed effect modification.

### Interpretation and limitations

- **Direction and magnitude:** quitting smoking was associated with about **3.4–3.5 kg more 10-year weight gain** than continuing smoking after adjustment. The crude 2.54 kg difference is attenuated by measured confounding.
- **Clinical framing:** a ~3.5 kg average weight gain is modest relative to the well-established benefits of smoking cessation; these findings should not be used to discourage quitting.
- **Design limits:** this is an observational cohort analysis, not a randomized trial. Exchangeability relies on measured baseline confounders only; treatment timing during 1971–1982 is unknown; residual confounding by motivation, diet, illness or other factors remains possible.
- **Missing data:** the primary analysis uses complete cases (n = 1,566); 63 participants with missing 1982 weight were excluded. IPCW sensitivity analysis assumes missingness is independent of weight change given treatment and measured confounders.
- **Model dependence:** parametric logistic and linear models are used for the PS and outcome models; AIPW offers partial protection against misspecification of one model, not both. The E-value is an approximate continuous-outcome conversion.
- **Scope:** results are illustrative and educational, not clinical or policy advice.

### Reproduce

Requirements: R ≥ 4.1 and the R packages `ggplot2`, `dplyr`, `tidyr`, `patchwork`, `scales`, `EValue`. The data snapshot is included in `data/nhefs.csv` (exported from `causaldata::nhefs` by `data-raw/export_nhefs.R`).

```bash
# from the repository root
Rscript R/run_all.R        # ~40 seconds on a laptop; 13 tables + 5 figures
Rscript tests/check_model.R  # 35 automated checks
```

The full pipeline runs on every push via GitHub Actions ([`.github/workflows/reproduce.yml`](.github/workflows/reproduce.yml)), including the integrity tests.

### Repository structure

```text
├── data/
│   ├── nhefs.csv                 # public NHEFS cohort snapshot (1,629 × 67)
│   └── nhefs_codebook.csv        # variable descriptions
├── data-raw/
│   └── export_nhefs.R            # recreates data/nhefs.csv from causaldata::nhefs
├── R/
│   ├── 01_data.R                 # cohort definition, confounders, sample flow
│   ├── 02_estimators.R           # PS model, 7 estimators, bootstrap
│   ├── 03_diagnostics.R          # SMD balance, Table 1, weight diagnostics
│   ├── 04_sensitivity.R          # IPCW, E-value, subgroup AIPW
│   ├── 05_figures.R              # 5 publication-ready figures
│   └── run_all.R                 # one-command reproduction
├── tests/
│   └── check_model.R             # 35 integrity checks
├── outputs/
│   ├── tables/                   # 13 CSV result tables
│   └── figures/                  # 5 PNG figures
├── METHODS.md                    # formulas, assumptions and protocol
├── CITATION.cff
└── LICENSE
```

Key output files: `estimator_results.csv`, `bootstrap_estimates.csv`, `balance_table.csv`, `weight_diagnostics.csv`, `table1_baseline.csv`, `ipcw_sensitivity.csv`, `evalue_sensitivity.csv`, `subgroup_results.csv`.

### Data and references

- Hernán MA, Robins JM. *Causal Inference: What If*. Boca Raton: Chapman & Hall/CRC; 2020. (NHEFS smoking-cessation example and target-trial framing.)
- Huntington-Klein N, Barrett M. *causaldata: Example Data Sets for Causal Inference Textbooks*. R package version 0.1.4; 2024. doi:10.32614/CRAN.package.causaldata.
- VanderWeele TJ, Ding P. Sensitivity analysis in observational research: introducing the E-value. *Ann Intern Med*. 2017;167(4):268–274.
- Chinn S. A simple method for converting an odds ratio to effect size for use in meta-analysis. *Stat Med*. 2000;19(22):3127–3131.
- Robins JM, Rotnitzky A, Zhao LP. Estimation of regression coefficients when some regressors are not always observed. *J Am Stat Assoc*. 1994;89(427):846–866.
- Glynn AN, Quinn KM. An introduction to the augmented inverse propensity weighted estimator. *Polit Anal*. 2010;18(1):36–56.

---

## 中文

### 项目简介

本仓库用 R 对一个经典的预防医学因果推断问题做**目标试验模拟（target-trial emulation）**：

> **成年吸烟者戒烟对 10 年体重变化的影响有多大？**

数据来自公开的 **NHEFS 队列**（美国 NHANES I 流行病学随访研究，1971 年基线、1982 年随访）。项目不是只跑一个模型，而是把同一个因果问题拆成完整的分析流程：

1. **目标试验设定** — 明确目标人群、治疗策略、时间零点、结局与估计目标（ATE，单位 kg）；
2. **倾向性评分模型** — 用预先设定的基线混杂因素（含二次项与分类变量）估计戒烟概率；
3. **七种估计量对比** — 未校正均值差、OLS 回归校正、Horvitz–Thompson IPTW、标准化稳定 IPTW、截尾 IPTW、参数化 g-computation、AIPW；
4. **因果诊断** — 倾向性评分重叠、加权前后标准化均值差（SMD）、有效样本量、权重分布；
5. **统计推断** — 1,000 次参与者层面 bootstrap，每次重估模型与权重；
6. **敏感性分析** — 针对 1982 年体重缺失的 IPCW、未测量混杂的近似 E 值、探索性亚组 AIPW；
7. **可复现产物** — 13 张结果表、5 张出版级图，以及 35 项自动完整性检查。

### 为什么做这个项目

公开的因果推断教学示例通常只演示一种估计量，应用论文又往往只报告一个校正后的数字，读者看不到不同方法之间的差异。这个项目定位在两者之间：**围绕一个预先设定的因果问题，给出一套结构紧凑、注释完整、一条命令即可复现的 R 分析模板**，把建模选择、诊断、敏感性分析和不确定性全部摊开。

公式、识别假设、目标试验方案与局限性见 [METHODS.md](METHODS.md)。

### 目标试验设定

| 组成部分 | 设定 |
|---|---|
| 目标人群 | 1971 年基线时 25–74 岁的 NHEFS 成年吸烟者 |
| 分析队列 | 1982 年体重可观测、基线混杂因素完整者 1,566 人（戒烟 403 人，继续吸烟 1,163 人） |
| 治疗策略 | 1971–1982 年间戒烟（`qsmk = 1`） vs. 继续吸烟（`qsmk = 0`） |
| 时间零点与随访 | 1971 年基线，随访 10 年至 1982 年 |
| 结局 | 10 年体重变化（kg，`wt82_71`） |
| 估计目标（estimand） | 平均处理效应（ATE）：所有人戒烟与所有人继续吸烟相比，10 年体重变化的平均差 |
| 主估计量 | AIPW（增强逆概率加权，双稳健） |
| 推断 | 1,000 次参与者层面 bootstrap 的百分位 95% CI（随机种子 `20261218`） |
| 关键假设 | 一致性、给定测量基线混杂因素的可交换性、正性/重叠、无信息性测量误差；删失在敏感性分析中处理 |

### 队列筛选

| 步骤 | 人数 | 占初始队列比例 |
|---|---:|---:|
| 1971 年基线问卷的 NHEFS 参与者 | 1,629 | 100.0% |
| 排除：1982 年体重缺失（1982 年前删失） | 63 | 3.9% |
| 完整病例分析队列 | 1,566 | 96.1% |
| — 1971–1982 年间戒烟 | 403 | 24.7% |
| — 继续吸烟 | 1,163 | 71.4% |

戒烟者基线时更年长、男性比例更高、白人比例更高，每日吸烟支数更少但吸烟年数更长，同时基线体重略高。这些差异说明未校正的组间比较会受到混杂影响。

### 主要结果

**校正后，戒烟与 10 年体重多增加约 3.4–3.5 kg 相关；未校正的粗略差异仅为 2.54 kg。**

| 估计量 | 估计值（kg） | 95% CI | 说明 |
|---|---:|---:|---|
| 未校正（naive） | 2.54 | 1.64 至 3.54 | 组间均值差 |
| OLS 回归校正 | 3.46 | 2.57 至 4.46 | 常数效应线性模型 |
| IPTW（Horvitz–Thompson） | 3.42 | 2.53 至 4.52 | 未稳定化 ATE 权重 |
| 稳定化 IPTW（组内归一化） | 3.44 | 2.54 至 4.54 | 稳定权重，均值约 1 |
| 截尾 IPTW（1%/99%） | 3.46 | 2.61 至 4.52 | 极端权重截尾于 1.08 与 7.41 |
| g-computation（含交互） | 3.51 | 2.65 至 4.57 | 结局模型允许效应修饰 |
| **AIPW（双稳健）** | **3.45** | **2.58 至 4.49** | **主估计量** |

七种校正方法的结果高度一致（3.42–3.51 kg），而粗略比较低估了效应，说明基线混杂使戒烟者与继续吸烟者的体重变化差异被压缩。

### 诊断与平衡

| 诊断指标 | 数值 |
|---|---:|
| 倾向性评分范围 | 5.1% – 77.7% |
| 倾向性评分模型 AUC | 0.663 |
| 加权前最大 \|SMD\| | 0.282 |
| 稳定 IPTW 加权后最大 \|SMD\| | 0.037 |
| 加权后 \|SMD\| < 0.10 的协变量 | 18 / 18 |
| 位于共同支持区间的参与者 | 99.4% |
| 未稳定化权重范围 | 1.05 – 16.70（第 99 百分位 7.41） |
| 稳定化权重均值（范围） | 0.999（0.33 – 4.30） |
| 被截尾参与者（1%/99%） | 32（2.0%） |
| 有效样本量（戒烟组 / 继续吸烟组） | 326 / 1,129 |
| 结局模型 R²（主效应） | 0.147 |

加权后 18 个模型协变量的绝对 SMD 均低于 0.04；戒烟组有效样本量从 403 降至约 326，但重叠仍可接受，主分析没有做修剪（trimming）。

### 敏感性分析

**1982 年体重缺失（IPCW）。** 在全队列（n = 1,629）中拟合“1982 年体重是否可观测”的 logistic 模型，再将观测概率的倒数与 IPTW 权重相乘：

| 分析 | 估计值（kg） | 95% CI |
|---|---:|---:|
| 完整病例稳定 IPTW | 3.44 | 2.54 至 4.54 |
| IPCW + IPTW | 3.40 | 2.46 至 4.38 |

删失模型中戒烟项的 OR 为 0.60（95% CI 0.34 至 1.05；p = 0.072），提示戒烟者 1982 年体重可观测的概率可能略低；纳入 IPCW 后估计值仅变化 −0.04 kg。

**未测量混杂（E 值）。** 基于校正 OLS 估计与 `EValue::evalues.OLS` 的连续结局近似换算：

| 计算基础 | E 值（点估计） | E 值（CI 界值） |
|---|---:|---:|
| OLS，保守使用 SD(Y) = 7.88 kg | 2.35 | 2.04 |
| OLS，使用残差 SD = 7.32 kg | 2.45 | 2.11 |
| AIPW，保守使用 SD(Y)（近似） | 2.34 | 2.00 |

若存在未测量混杂，它与戒烟和体重变化的风险比都需要至少达到 **2.35**（若要把 95% CI 推到包含无效值，则至少 **2.04**），且必须在已测协变量条件下成立，才能完全解释掉观察到的关联。这说明结论对未测量混杂具有中等敏感性，而非“完全稳健”。

**探索性亚组分析（AIPW）。** 男性 3.36 kg（2.12–4.59），女性 3.80 kg（2.29–5.31）；每日吸烟 < 20 支者 2.64 kg（1.36–3.91），≥ 20 支者 3.91 kg（2.55–5.27）；< 45 岁者 3.09 kg（1.69–4.49），≥ 45 岁者 3.73 kg（2.48–4.97）。各亚组置信区间明显重叠，且未做多重校正或正式交互检验，只能作为探索性结果。

### 解读与局限

- **方向与量级：** 校正已测混杂后，戒烟与 10 年体重多增加约 3.4–3.5 kg 相关；未校正的 2.54 kg 因混杂而被低估。
- **临床解读：** 平均约 3.5 kg 的体重增加相对于戒烟明确的健康获益是温和的，不应据此劝人继续吸烟。
- **设计局限：** 这是观察性队列分析，不是随机试验；可交换性依赖已测基线混杂因素；1971–1982 年间具体戒烟时点未知；动机、饮食、疾病等未测因素仍可能造成残余混杂。
- **缺失数据：** 主分析采用完整病例（n = 1,566），63 名 1982 年体重缺失者被排除；IPCW 敏感性分析假设在给定治疗与已测混杂因素后，缺失与体重变化独立。
- **模型依赖：** 倾向性评分与结局模型均为参数化的 logistic / 线性模型；AIPW 只能在一个模型正确时提供保护，不能同时保护两个模型；E 值是连续结局的近似换算。
- **定位：** 结果用于方法学展示与教学，不构成临床或政策建议。

### 复现方式

环境要求：R ≥ 4.1，R 包 `ggplot2`、`dplyr`、`tidyr`、`patchwork`、`scales`、`EValue`。数据快照已放在 `data/nhefs.csv`（由 `data-raw/export_nhefs.R` 从 `causaldata::nhefs` 导出）。

```bash
# 在仓库根目录运行
Rscript R/run_all.R         # 约 40 秒；生成 13 张表 + 5 张图
Rscript tests/check_model.R # 35 项自动完整性检查
```

每次 push 都会通过 GitHub Actions 自动运行完整流程与检查（[`.github/workflows/reproduce.yml`](.github/workflows/reproduce.yml)）。

### 目录结构

```text
├── data/                         # NHEFS 数据快照与变量字典
├── data-raw/export_nhefs.R       # 从 causaldata 重新导出数据
├── R/
│   ├── 01_data.R                 # 队列定义、混杂因素、样本流程
│   ├── 02_estimators.R           # 倾向性评分、7 种估计量、bootstrap
│   ├── 03_diagnostics.R          # SMD 平衡、Table 1、权重诊断
│   ├── 04_sensitivity.R          # IPCW、E 值、亚组 AIPW
│   ├── 05_figures.R              # 5 张出版级图
│   └── run_all.R                 # 一条命令复现
├── tests/check_model.R           # 35 项完整性检查
├── outputs/tables/               # 13 张 CSV 结果表
├── outputs/figures/              # 5 张 PNG 图
├── METHODS.md                    # 公式、假设与目标试验方案
├── CITATION.cff
└── LICENSE
```

主要结果表：`estimator_results.csv`、`bootstrap_estimates.csv`、`balance_table.csv`、`weight_diagnostics.csv`、`table1_baseline.csv`、`ipcw_sensitivity.csv`、`evalue_sensitivity.csv`、`subgroup_results.csv`。

### 数据来源与参考文献

- Hernán MA, Robins JM. *Causal Inference: What If*. Boca Raton: Chapman & Hall/CRC; 2020.
- Huntington-Klein N, Barrett M. *causaldata: Example Data Sets for Causal Inference Textbooks*. R package version 0.1.4; 2024. doi:10.32614/CRAN.package.causaldata.
- VanderWeele TJ, Ding P. Sensitivity analysis in observational research: introducing the E-value. *Ann Intern Med*. 2017;167(4):268–274.
- Chinn S. A simple method for converting an odds ratio to effect size for use in meta-analysis. *Stat Med*. 2000;19(22):3127–3131.
- Robins JM, Rotnitzky A, Zhao LP. Estimation of regression coefficients when some regressors are not always observed. *J Am Stat Assoc*. 1994;89(427):846–866.
- Glynn AN, Quinn KM. An introduction to the augmented inverse propensity weighted estimator. *Polit Anal*. 2010;18(1):36–56.

### License

MIT © Antide