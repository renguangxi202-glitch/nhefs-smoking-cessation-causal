# Smoking Cessation and 10-Year Weight Change: A Target-Trial Emulation in R

**`nhefscausal`: an R package and reproducible NHEFS analysis comparing
nine causal estimators — IPTW, g-computation, AIPW, TMLE and
cross-fitted DML — with diagnostics, IPCW / E-value / subgroup
sensitivity analyses and quantitative bias analysis.**

[English](#english) \| [中文](#%E4%B8%AD%E6%96%87)

![R](https://img.shields.io/badge/R-4.x-276DC3?logo=r&logoColor=white)![License:
MIT](https://img.shields.io/badge/License-MIT-green.svg)![Design](https://img.shields.io/badge/design-target%20trial%20emulation-1b3a5c)![Estimators](https://img.shields.io/badge/estimators-9-2a9d8f)![Inference](https://img.shields.io/badge/inference-1%2C000%20bootstrap%20resamples-e9c46a)![Bias
analysis](https://img.shields.io/badge/bias%20analysis-quantitative-e76f51)[![Reproduce
analysis](https://github.com/renguangxi202-glitch/nhefs-smoking-cessation-causal/actions/workflows/reproduce.yml/badge.svg)](https://github.com/renguangxi202-glitch/nhefs-smoking-cessation-causal/actions/workflows/reproduce.yml)
[![R-CMD-check](https://github.com/renguangxi202-glitch/nhefs-smoking-cessation-causal/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/renguangxi202-glitch/nhefs-smoking-cessation-causal/actions/workflows/R-CMD-check.yaml)
[![pkgdown](https://github.com/renguangxi202-glitch/nhefs-smoking-cessation-causal/actions/workflows/pkgdown.yaml/badge.svg)](https://github.com/renguangxi202-glitch/nhefs-smoking-cessation-causal/actions/workflows/pkgdown.yaml)

------------------------------------------------------------------------

## English

### Overview

> **Among adult cigarette smokers, what is the effect of quitting
> smoking on 10-year body-weight change?**

Using the public **NHEFS** cohort (National Health and Nutrition
Examination Survey I Epidemiologic Follow-up Study), this project frames
the question as a **target-trial emulation** and estimates the average
treatment effect (ATE, kg) with **nine estimators** under different
modelling assumptions:

1.  **Target-trial specification** — eligibility, treatment strategies,
    time zero, outcome and estimand;
2.  **Propensity-score model** — logistic regression with pre-specified
    baseline confounders, including quadratic terms and categorical
    variables;
3.  **Nine estimators** — naive difference, OLS regression adjustment,
    Horvitz–Thompson IPTW, normalized stabilized IPTW, truncated IPTW,
    parametric g-computation, AIPW, **TMLE** (Gaussian linear
    fluctuation) and **cross-fitted DML** (random-forest nuisances);
4.  **Causal diagnostics** — propensity-score overlap, standardized mean
    differences (SMD) before/after weighting, effective sample size and
    weight distributions;
5.  **Inference** — 1,000 participant-level bootstrap resamples with
    full re-fitting for the eight fast estimators; influence-function
    Wald intervals for TMLE and DML;
6.  **Sensitivity analyses** — inverse probability of censoring
    weighting (IPCW) for missing 1982 weight, approximate E-values,
    exploratory subgroup AIPW;
7.  **Quantitative bias analysis** — deterministic 12-scenario grid and
    2,000-draw probabilistic analysis for an unmeasured binary
    confounder;
8.  **Packaged and reproducible** — installable R package `nhefscausal`,
    `testthat` tests, a vignette, pkgdown site, 16 output tables and 6
    figures checked by 42 automated integrity tests plus CI workflows.

METHODS.md documents the target-trial protocol, formulas, identification
assumptions and limitations.

### Target-trial emulation

| Component | Specification |
|----|----|
| **Population** | NHEFS adult cigarette smokers aged 25–74 at the 1971 baseline questionnaire |
| **Analytic cohort** | 1,566 participants with observed 1982 weight and complete pre-specified baseline confounders (403 quit; 1,163 continued) |
| **Treatment strategies** | Quit smoking between 1971 and 1982 (`qsmk = 1`) vs. continued smoking (`qsmk = 0`) |
| **Time zero & follow-up** | 1971 baseline; 10-year follow-up to 1982 |
| **Outcome** | 10-year body-weight change in kilograms (`wt82_71`) |
| **Contrast (estimand)** | ATE: mean difference in 10-year weight change if everyone quit vs. if everyone continued |
| **Primary estimator** | AIPW (doubly robust); TMLE and DML as doubly robust / machine-learning comparators |
| **Inference** | Percentile bootstrap 95% CI from 1,000 participant-level resamples (seed `20261218`); DML Wald CI from cross-fitted influence function |
| **Key assumptions** | Consistency, exchangeability given measured baseline confounders, positivity/overlap, no informative measurement error; censoring handled in sensitivity analysis |

### Cohort selection

Source:
[`outputs/tables/sample_flow.csv`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/outputs/tables/sample_flow.csv).

| Step                                                 |     N | % of initial |
|------------------------------------------------------|------:|-------------:|
| NHEFS participants with 1971 baseline questionnaire  | 1,629 |       100.0% |
| Excluded: missing 1982 weight (censored before 1982) |    63 |         3.9% |
| Complete-case analytic cohort                        | 1,566 |        96.1% |
| — Quit smoking 1971–1982                             |   403 |        24.7% |
| — Continued smoking                                  | 1,163 |        71.4% |

Quitters were older, more likely male and White, smoked fewer cigarettes
per day but for more years, and had slightly higher baseline weight —
baseline differences that make unadjusted comparisons misleading. Full
Table 1:
[`outputs/tables/table1_baseline.csv`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/outputs/tables/table1_baseline.csv).

### Primary results

**All adjusted estimators point to a ~3.2–3.5 kg greater 10-year weight
gain after quitting, compared with a naive difference of 2.54 kg.**

| Estimator | Estimate (kg) | 95% CI | Notes |
|----|---:|---:|----|
| Naive (unadjusted) | 2.54 | 1.64 to 3.54 | Unadjusted mean difference |
| OLS regression adjustment | 3.46 | 2.57 to 4.46 | Constant-effect linear model |
| IPTW (Horvitz–Thompson) | 3.42 | 2.53 to 4.52 | Unstabilized ATE weights |
| Stabilized IPTW (normalized) | 3.44 | 2.54 to 4.54 | Stable weights, mean ≈ 1 |
| Truncated IPTW (1st/99th pct) | 3.46 | 2.61 to 4.52 | Extreme weights truncated at 1.08 and 7.41 |
| G-computation (interaction model) | 3.51 | 2.65 to 4.57 | Outcome model with effect modification |
| **AIPW (doubly robust)** | **3.45** | **2.58 to 4.49** | **Primary estimator** |
| TMLE (Gaussian linear fluctuation) | 3.44 | 2.57 to 4.49 | Bootstrap CI in table; influence-function SE 0.487 (95% CI 2.49–4.40) |
| Cross-fitted DML (random forest) | 3.22 | 1.97 to 4.47 | 5-fold cross-fitting, 500 trees; influence-function SE 0.638 |

![Estimator forest plot](reference/figures/fig3_estimator_forest.png)

Estimator forest plot

The unadjusted analysis understates the effect because quitters differed
from continuing smokers at baseline. Once measured confounding is
addressed, the parametric estimators (OLS, IPTW, g-computation, AIPW,
TMLE) cluster tightly around 3.44–3.51 kg; AIPW and TMLE agree to three
decimals (3.4451 vs. 3.4449). The flexible random-forest DML estimate is
slightly lower at 3.22 kg with a wider CI, consistent with a
small-sample nonparametric price rather than a contradictory conclusion:
every estimator’s 95% CI remains well above zero.

### Diagnostics

| Diagnostic | Value |
|----|---:|
| Propensity-score range | 5.1% – 77.7% |
| Propensity-score model AUC | 0.663 |
| Maximum \|SMD\| before weighting | 0.282 |
| Maximum \|SMD\| after stabilized IPTW | 0.037 |
| Covariates with \|SMD\| \< 0.10 after weighting | 18 / 18 |
| Participants inside common support | 99.4% |
| Unstabilized weight range | 1.05 – 16.70 (99th pct 7.41) |
| Stabilized weight mean (range) | 0.999 (0.33 – 4.30) |
| Truncated participants (1st/99th pct) | 32 (2.0%) |
| Effective sample size, treated / control | 326 / 1,129 |
| Outcome model R² (main terms) | 0.147 |
| DML out-of-fold PS range | 0.017 – 0.754 (0 trimmed) |

![Covariate balance](reference/figures/fig1_balance_love.png)

Covariate balance

![Propensity-score overlap](reference/figures/fig2_ps_overlap.png)

Propensity-score overlap

![Weight distributions](reference/figures/fig4_weight_diagnostics.png)

Weight distributions

Balance after weighting is excellent: every one of the 18 model
covariates has an absolute SMD below 0.04. The treated arm loses
effective sample size (326 of 403) because some quitters have low
propensity scores, but overlap remains adequate and no participant is
trimmed in the primary analysis.

### Sensitivity analyses

#### Missing 1982 weight (IPCW)

A logistic model for observing 1982 weight was fitted in the full cohort
(n = 1,629) with treatment and the same baseline confounders; observed
participants were weighted by inverse probability of observation in
addition to IPTW.

| Analysis                      | Estimate (kg) |    SE |       95% CI |
|-------------------------------|--------------:|------:|-------------:|
| Complete-case stabilized IPTW |          3.44 | 0.499 | 2.54 to 4.54 |
| IPCW + IPTW                   |          3.40 | 0.507 | 2.46 to 4.38 |

The quitting coefficient in the observation model corresponds to OR 0.60
(95% CI 0.34 to 1.05; p = 0.072), indicating modest evidence that
quitters were less likely to have an observed 1982 weight. Accounting
for this changes the estimate by only −0.04 kg; predicted observation
probabilities range 0.548–0.998 (mean 0.964).

#### Unmeasured confounding (E-value)

Approximate continuous-outcome E-values were computed with
[`EValue::evalues.OLS`](https://rdrr.io/pkg/EValue/man/evalues.OLS.html)
(Chinn 2000 / VanderWeele 2017 conversion):

| Basis                                  | E-value (point) | E-value (CI bound) |
|----------------------------------------|----------------:|-------------------:|
| OLS, conservative SD(Y) = 7.88 kg      |            2.35 |               2.04 |
| OLS, residual SD = 7.32 kg             |            2.45 |               2.11 |
| AIPW, conservative SD(Y) (approximate) |            2.34 |               2.00 |

An unmeasured confounder would need associations with both smoking
cessation and weight change of at least a risk ratio of **2.35** (and at
least **2.04** to move the 95% CI to include the null), conditional on
measured covariates, to explain away the association. This is moderate
rather than negligible sensitivity.

#### Exploratory subgroup analyses (AIPW)

| Subgroup | Level | n | AIPW estimate (kg) | 95% CI |
|----|----|---:|---:|---:|
| Sex | Male | 762 | 3.36 | 2.12 to 4.59 |
| Sex | Female | 804 | 3.80 | 2.29 to 5.31 |
| Baseline smoking intensity | \< 20 cig/day | 561 | 2.64 | 1.36 to 3.91 |
| Baseline smoking intensity | ≥ 20 cig/day | 1,005 | 3.91 | 2.55 to 5.27 |
| Age at baseline | \< 45 years | 818 | 3.09 | 1.69 to 4.49 |
| Age at baseline | ≥ 45 years | 748 | 3.73 | 2.48 to 4.97 |

![Subgroup forest plot](reference/figures/fig5_subgroup_forest.png)

Subgroup forest plot

Subgroup estimates are exploratory: confidence intervals overlap and are
not adjusted for multiplicity or a formal interaction test.

#### Quantitative bias analysis for an unmeasured binary confounder

Under the simple bias model `bias ≈ δ_Y × (p1 − p0)`, where `p0` is the
unmeasured confounder’s prevalence among the untreated, `OR_AU` links
`U` to smoking cessation and `δ_Y` is `U`’s effect on 10-year weight
change (kg):

- **Deterministic grid** (`p0 = 0.30`; `OR_AU ∈ {1.5, 2, 2.5, 3}`;
  `δ_Y ∈ {0.5, 1, 2}` kg): 12 scenarios give bias-adjusted AIPW
  estimates from **3.40 to 2.92 kg**; all 12 adjusted 95% CIs still
  exclude zero. The largest scenario (`OR = 3`, `δ_Y = 2 kg`)
  corresponds to 0.525 kg bias (15.2% of the observed AIPW estimate).
- **Probabilistic analysis** (2,000 draws;
  `p0 ~ Beta(mean 0.30, SD 0.08)`,
  `OR ~ log-normal(median 2, log-SD 0.25)`,
  `δ_Y ~ log-normal(median 1 kg, log-SD 0.5)`, observed ATE ~
  Normal(AIPW, bootstrap SE)): mean bias **0.18 kg**, median **0.15 kg**
  (95% simulation interval 0.03–0.49); median bias-adjusted ATE **3.25
  kg** (95% simulation interval 2.27–4.21); `P(adjusted ≤ 0) = 0.000`,
  `P(adjusted < 2 kg) = 0.006`.

![Quantitative bias analysis](reference/figures/fig6_bias_analysis.png)

Quantitative bias analysis

These are approximate bias models with illustrative priors; they
complement, not replace, the E-value. Both point in the same direction:
the conclusion is moderately sensitive to an unmeasured confounder with
strong associations with both treatment and outcome, but ordinary-sized
confounding would not remove the positive effect.

### Interpretation and limitations

- **Direction and magnitude:** quitting smoking is associated with about
  **3.2–3.5 kg more 10-year weight gain** than continuing smoking after
  adjustment; the crude 2.54 kg difference is attenuated by measured
  confounding.
- **Clinical framing:** a ~3.5 kg average weight gain is modest relative
  to the established benefits of smoking cessation and should not be
  used to discourage quitting.
- **Design limits:** observational cohort, not randomized.
  Exchangeability relies on measured baseline confounders only;
  treatment timing during 1971–1982 is unknown; residual confounding by
  motivation, diet, illness and other factors remains possible.
- **Missing data:** primary analysis is complete-case (n = 1,566); 63
  participants missing 1982 weight were excluded. IPCW assumes
  missingness is independent of weight change given treatment and
  measured confounders.
- **Model dependence:** parametric logistic/linear models for the fast
  estimators; AIPW/TMLE protect against misspecification of one nuisance
  model, not both; DML relaxes functional form but has higher variance
  in this sample. The Gaussian TMLE fluctuation is a simple
  linear-update implementation, not SuperLearner TMLE.
- **Bias analysis:** the binary-U bias formula is an approximation;
  priors are stated assumptions rather than estimates from data.
  E-values are continuous-outcome approximations.
- **Scope:** methods demonstration and teaching; not clinical or policy
  advice.

### Install and use the R package

``` r
# From the repository root (Imports: stats, ranger, EValue)
R CMD INSTALL .

library(nhefscausal)

dat <- analytic_cohort()                 # 1,566 complete cases
estimate_effects(dat)                    # nine point estimates
res <- summarise_effects(dat, n_boot = 1000)
res$estimates

tmle_effect(dat)                         # IF SE 0.487, 95% CI 2.49-4.40
dml_effect(dat, n_folds = 5, n_trees = 500)

balance_table(dat)
weight_diagnostics(dat)
quantitative_bias_analysis(dat, n_sim = 2000)
```

Reproduce all tables and figures from the command line:

``` bash
R CMD INSTALL .
Rscript analysis/run_all.R      # 16 tables + 6 figures + 42 integrity checks
Rscript analysis/check_model.R  # checks only
```

Continuous integration runs `testthat`, the full replication pipeline
and `R CMD check`; pkgdown publishes the package site to GitHub Pages.
Data snapshots are bundled as `data/nhefs.rda` /
`data/nhefs_codebook.rda`, with CSV copies in `inst/extdata/` (rebuilt
by `data-raw/export_nhefs.R` from `causaldata`).

### Repository structure

``` text
├── DESCRIPTION, NAMESPACE, _pkgdown.yml
├── R/                            # package source: data, weights, estimators,
│                                 # diagnostics, DML, sensitivity, bias, workflow
├── man/                          # roxygen2-generated Rd documentation
├── data/                         # nhefs.rda, nhefs_codebook.rda
├── inst/extdata/                 # nhefs.csv, nhefs_codebook.csv
├── data-raw/export_nhefs.R       # rebuild snapshots from causaldata::nhefs
├── vignettes/nhefscausal.Rmd     # getting-started vignette
├── analysis/
│   ├── run_all.R                 # full pipeline entry point
│   ├── figures.R                 # fig1-fig6
│   └── check_model.R             # 42 integrity checks
├── tests/
│   ├── testthat.R
│   └── testthat/                 # unit tests for data, weights, estimators,
│                                 # DML, sensitivity, bias and workflow
├── content/                      # Chinese methodology long-form article
├── outputs/tables/               # 16 CSV result tables
├── outputs/figures/              # 6 PNG figures
├── .github/workflows/            # reproduce, R-CMD-check, pkgdown
├── METHODS.md                    # formulas, assumptions and protocol
├── CITATION.cff
└── LICENSE
```

Key output files: `estimator_results.csv`, `bootstrap_estimates.csv`,
`model_fit_stats.csv`, `balance_table.csv`, `weight_diagnostics.csv`,
`table1_baseline.csv`, `ipcw_sensitivity.csv`, `evalue_sensitivity.csv`,
`subgroup_results.csv`, `bias_scenario_grid.csv`,
`bias_probabilistic_summary.csv`.

### Data and references

- Hernán MA, Robins JM. *Causal Inference: What If*. Boca Raton: Chapman
  & Hall/CRC; 2020.
- Huntington-Klein N, Barrett M. *causaldata: Example Data Sets for
  Causal Inference Textbooks*. R package; 2024.
  <doi:10.32614/CRAN.package.causaldata>.
- VanderWeele TJ, Ding P. Sensitivity analysis in observational
  research: introducing the E-value. *Ann Intern Med*.
  2017;167(4):268–274.
- Chinn S. A simple method for converting an odds ratio to effect size
  for use in meta-analysis. *Stat Med*. 2000;19(22):3127–3131.
- Robins JM, Rotnitzky A, Zhao LP. Estimation of regression coefficients
  when some regressors are not always observed. *J Am Stat Assoc*.
  1994;89(427):846–866.
- Glynn AN, Quinn KM. An introduction to the augmented inverse
  propensity weighted estimator. *Polit Anal*. 2010;18(1):36–56.
- van der Laan MJ, Rubin D. Targeted maximum likelihood learning. *Int J
  Biostat*. 2006;2(1):Article 11.
- Chernozhukov V, Chetverikov D, Demirer M, et al. Double/debiased
  machine learning for treatment and structural parameters. *Econom J*.
  2018;21(1):C1–C68.
- Lash TL, Fox MP, Fink AK. *Applying Quantitative Bias Analysis to
  Epidemiologic Data*. New York: Springer; 2009.

------------------------------------------------------------------------

## 中文

### 项目简介

> **成年吸烟者戒烟对 10 年体重变化的影响有多大？**

本仓库把这个问题做成一套**目标试验模拟 + 可安装 R 包**
`nhefscausal`，数据来自公开的 **NHEFS 队列**（1971 年基线、1982
年随访）。核心内容：

1.  **目标试验设定** — 明确目标人群、治疗策略、时间零点、结局与 ATE；
2.  **倾向性评分模型** — logistic
    回归，纳入预先设定的基线混杂因素（含二次项与分类变量）；
3.  **九种估计量** — naive 均值差、OLS、Horvitz–Thompson
    IPTW、归一化稳定 IPTW、截尾 IPTW、参数化
    g-computation、AIPW、**TMLE**、**交叉拟合 DML（随机森林
    nuisance）**；
4.  **诊断** — 倾向性评分重叠、加权前后 18 个模型协变量的
    SMD、共同支持、有效样本量、权重分布；
5.  **推断** — 前八种估计量做 1,000 次参与者层面
    bootstrap（每次重估模型与权重）；TMLE / DML 提供影响函数标准误和
    Wald 区间；
6.  **敏感性分析** — 1982 年体重缺失的 IPCW、未测量混杂 E 值、探索性亚组
    AIPW；
7.  **定量偏倚分析** — 针对未测量二分类混杂因素的 12 场景确定性网格 +
    2,000 次概率抽样；
8.  **可复现交付** — 可安装 R 包、`testthat` 测试、vignette、pkgdown
    站点、16 张结果表、6 张图、42 项输出一致性检查与 GitHub Actions。

### 主要结果

**校正后，戒烟与 10 年体重多增加约 3.2–3.5 kg 相关；未校正的粗略差异仅
2.54 kg。**

| 估计量 | 估计值（kg） | 95% CI | 说明 |
|----|---:|---:|----|
| 未校正（naive） | 2.54 | 1.64 至 3.54 | 组间均值差 |
| OLS 回归校正 | 3.46 | 2.57 至 4.46 | 常数效应线性模型 |
| IPTW（Horvitz–Thompson） | 3.42 | 2.53 至 4.52 | 未稳定化 ATE 权重 |
| 稳定化 IPTW（归一化） | 3.44 | 2.54 至 4.54 | 稳定权重均值约 1 |
| 截尾 IPTW（1%/99%） | 3.46 | 2.61 至 4.52 | 截尾界限 1.08 与 7.41 |
| g-computation（含交互） | 3.51 | 2.65 至 4.57 | 允许效应修饰的结局模型 |
| **AIPW（双稳健）** | **3.45** | **2.58 至 4.49** | **主估计量** |
| TMLE（高斯线性波动） | 3.44 | 2.57 至 4.49 | 表中为 bootstrap CI；影响函数 SE 0.487，Wald 区间 2.49–4.40 |
| 交叉拟合 DML（随机森林） | 3.22 | 1.97 至 4.47 | 5 折交叉拟合、500 棵树；影响函数 SE 0.638 |

参数类估计量集中在 3.44–3.51 kg，AIPW 与 TMLE 几乎完全一致（3.4451
vs. 3.4449）；随机森林 DML 略低（3.22
kg）且区间更宽，反映小样本非参数估计的方差代价，但所有方法的 95% CI
都明显高于 0。完整森林图见
[`outputs/figures/fig3_estimator_forest.png`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/man/figures/fig3_estimator_forest.png)。

### 诊断与平衡

倾向性评分 AUC 0.663，范围 5.1%–77.7%；共同支持 99.4%。加权前最大
\|SMD\| 0.282，稳定化 IPTW 后降至 0.037，18 / 18 个模型协变量 \|SMD\| \<
0.10；截尾人数 32（2.0%）；稳定化权重均值 0.999（范围
0.33–4.30）；有效样本量戒烟组 326、继续吸烟组 1,129；结局模型 R² =
0.147。DML 的折外倾向性评分范围 0.017–0.754，无截断。

### 敏感性分析与定量偏倚分析

- **IPCW**：完整病例稳定 IPTW 3.44 kg（95% CI 2.54–4.54），IPCW + IPTW
  3.40 kg（2.46–4.38）；删失模型中戒烟项 OR 0.60（0.34–1.05，p =
  0.072），提示戒烟者被观测到 1982 年体重的概率略低，但校正后估计仅变化
  −0.04 kg。
- **E 值**：OLS（保守 SD）2.35（CI 界值 2.04）；OLS（残差
  SD）2.45（2.11）；AIPW 近似
  2.34（2.00）。未测量混杂需同时与戒烟和体重变化达到约 2.35
  的风险比关联，才可能解释掉点估计；要达到 2.04 才能把 95% CI
  推到无效值，属于中等敏感性。
- **探索性亚组**：男性 3.36、女性 3.80；每日吸烟 \< 20 支 2.64、≥ 20 支
  3.91；\< 45 岁 3.09、≥ 45 岁 3.73
  kg。各区间重叠，未做多重校正或交互检验。
- **定量偏倚分析**：在 `bias ≈ δ_Y × (p1 − p0)` 模型下，确定性 12
  个情景（p0 = 0.30，OR 1.5–3，δ_Y 0.5–2 kg）给出的偏倚校正 ATE 为
  2.92–3.40 kg，所有校正后 95% CI 仍排除 0；最大情景偏倚 0.525 kg（占
  AIPW 估计的 15.2%）。2,000 次概率抽样（p0 ~ Beta(均值 0.30, SD
  0.08)，OR ~ 对数正态(中位 2, log-SD 0.25)，δ_Y ~ 对数正态(中位 1 kg,
  log-SD 0.5)）得到平均偏倚 0.18 kg、中位偏倚 0.15 kg，偏倚校正后中位
  ATE 3.25 kg（95% 模拟区间 2.27–4.21），P(校正后 ≤ 0) = 0.000。详见
  [`outputs/figures/fig6_bias_analysis.png`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/man/figures/fig6_bias_analysis.png)。

### 解读与局限

- 观察性队列分析，不是随机试验；可交换性仅依赖已测基线混杂因素，1971–1982
  年间戒烟时点未知，残余混杂仍可能存在。
- 约 3.5 kg
  的平均体重增加相对戒烟的明确健康获益是温和的，不应据此劝人继续吸烟。
- 主分析为完整病例（n = 1,566）；63 名 1982 年体重缺失者被排除。IPCW
  假设给定治疗与已测混杂后缺失与体重变化独立。
- AIPW / TMLE 只能在一个 nuisance
  模型正确时提供保护，不能同时保护两个；DML
  放宽函数形式假设但方差更大；本包 TMLE 采用高斯线性波动，不是
  SuperLearner TMLE。
- 偏倚分析是近似模型，先验参数是明示假设而非数据估计；E
  值是连续结局近似换算。结果用于方法学展示与教学，不构成临床或政策建议。

### 安装与复现

``` r

# 在仓库根目录安装（依赖：stats, ranger, EValue）
# R CMD INSTALL .
library(nhefscausal)

dat <- analytic_cohort()
estimate_effects(dat)
res <- summarise_effects(dat, n_boot = 1000)
quantitative_bias_analysis(dat, n_sim = 2000)
```

``` bash
R CMD INSTALL .
Rscript analysis/run_all.R      # 16 张表 + 6 张图 + 42 项一致性检查
```

### 目录结构

``` text
├── DESCRIPTION, NAMESPACE, _pkgdown.yml
├── R/                            # R 包源码：数据、权重、估计量、DML、
│                                 # 诊断、敏感性、偏倚分析、流水线
├── man/                          # roxygen2 生成的文档
├── data/                         # nhefs.rda, nhefs_codebook.rda
├── inst/extdata/                 # nhefs.csv, nhefs_codebook.csv
├── data-raw/export_nhefs.R       # 从 causaldata 重建数据快照
├── vignettes/nhefscausal.Rmd     # 入门 vignette
├── analysis/run_all.R, figures.R, check_model.R
├── tests/testthat/               # 单元测试
├── content/                      # 中文方法学长文
├── outputs/tables/               # 16 张 CSV
├── outputs/figures/              # 6 张 PNG
├── .github/workflows/            # reproduce / R-CMD-check / pkgdown
├── METHODS.md, CITATION.cff, LICENSE
```

### 数据来源与参考文献

- Hernán MA, Robins JM. *Causal Inference: What If*. Chapman & Hall/CRC;
  2020.
- Huntington-Klein N, Barrett M. *causaldata: Example Data Sets for
  Causal Inference Textbooks*. 2024.
- VanderWeele TJ, Ding P. *Ann Intern Med*. 2017;167(4):268–274.
- Chinn S. *Stat Med*. 2000;19(22):3127–3131.
- Robins JM, Rotnitzky A, Zhao LP. *J Am Stat Assoc*.
  1994;89(427):846–866.
- Glynn AN, Quinn KM. *Polit Anal*. 2010;18(1):36–56.
- van der Laan MJ, Rubin D. *Int J Biostat*. 2006;2(1):Article 11.
- Chernozhukov V, et al. *Econom J*. 2018;21(1):C1–C68.
- Lash TL, Fox MP, Fink AK. *Applying Quantitative Bias Analysis to
  Epidemiologic Data*. Springer; 2009.

### License

MIT © Antide
