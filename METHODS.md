# Methods — Target-Trial Emulation of Smoking Cessation and 10-Year Weight Change

This document is the protocol and methodological appendix for `nhefs-smoking-cessation-causal`. It states the causal question, the target trial, identification assumptions, estimator definitions, diagnostics, sensitivity analyses and limitations before the results are shown. All steps are implemented in `R/01_data.R`–`R/05_figures.R` and reproduced by `Rscript R/run_all.R`.

## 1. Causal question and target trial

**Question.** Among adult cigarette smokers in the NHEFS cohort, what is the effect of quitting smoking between 1971 and 1982 on 10-year body-weight change (1971 to 1982)?

We emulate a hypothetical randomized trial with the following components:

| Component | Specification |
|---|---|
| Eligibility | Participants in the NHEFS public-use cohort, aged 25–74 at the 1971 baseline questionnaire, who were cigarette smokers at baseline |
| Treatment strategies | (1) Quit smoking between the 1971 questionnaire and 1982 (`qsmk = 1`); (2) continued smoking (`qsmk = 0`) |
| Assignment | Observed, non-randomized in the source cohort; emulated in analysis using baseline confounders |
| Time zero | 1971 baseline questionnaire |
| Follow-up | 10 years, to the 1982 follow-up questionnaire |
| Outcome | Change in body weight, `wt82_71 = wt82 - wt71` (kg) |
| Causal contrast | Average treatment effect (ATE): mean difference in 10-year weight change if everyone in the population quit vs. if everyone continued smoking |
| Analysis sample | Complete cases on treatment, outcome and all pre-specified baseline confounders: n = 1,566 (403 quit; 1,163 continued) |

The treatment is a binary contrast over the 1971–1982 interval. Because the exact date of quitting is not recorded, the contrast is best interpreted as **quitting at any time between the 1971 and 1982 questionnaires vs. continuing to smoke**, not as a trial of quitting at a precisely defined time zero. This is a recognised limitation of the teaching example (Hernán & Robins, 2020).

## 2. Identification assumptions

The ATE is identified under the following assumptions:

1. **Consistency / SUTVA:** the observed outcome under a participant's own treatment strategy equals the potential outcome for that strategy; no interference between participants.
2. **Exchangeability (no unmeasured confounding):** conditional on baseline confounders $X$, treatment assignment is independent of potential outcomes:
   $$Y^a \perp A \mid X, \quad a \in \{0,1\}.$$
3. **Positivity / overlap:** for all strata of $X$ with positive probability, $0 < P(A = 1 \mid X = x) < 1$.
4. **Well-defined outcome and no informative measurement error:** 10-year weight change is measured consistently across groups; missing 1982 weight is addressed in a sensitivity analysis.
5. **Correct model specification:** the logistic propensity-score model and/or the linear outcome model approximate the true conditional distributions (the AIPW estimator is doubly robust, so only one of the two needs to be correctly specified in large samples).

The primary analysis is **not** a formal time-to-event or sustained-cessation analysis; participants who quit and later relapsed are classified by the questionnaire item as quitters. This limitation is discussed in Section 9.

## 3. Pre-specified confounders

The confounder set follows the NHEFS teaching example in *Causal Inference: What If* and is fixed before estimation. All baseline covariates are from the 1971 questionnaire:

| Domain | Variables | Model terms |
|---|---|---|
| Demographics | Sex (0 male, 1 female), race (0 White, 1 Black/other) | Linear indicators |
| Age | Age in 1971 (25–74 years) | Age + age² |
| Socioeconomic status | Education (5 categories: 8th grade or less, HS dropout, HS graduate, college dropout, college or more) | Factor (4 indicators vs. reference) |
| Smoking history | Smoking intensity (cigarettes/day), smoking years | Each + quadratic term |
| Physical activity | Recreational exercise (3 categories), usual daily activity (3 categories) | Factors (2 indicators each) |
| Anthropometry | Baseline weight in 1971 (kg) | Weight + weight² |

The propensity-score model uses all 18 model degrees of freedom (continuous main and quadratic terms plus factor indicators):

```text
qsmk ~ sex + race + age + I(age^2) + education +
       smokeintensity + I(smokeintensity^2) +
       smokeyrs + I(smokeyrs^2) + exercise + active +
       wt71 + I(wt71^2)
```

The main outcome model uses the same terms plus `qsmk`; the g-computation model adds treatment interactions with sex, age, baseline weight and smoking intensity. The subgroup analyses refit both the PS model and the main outcome model within each subgroup.

## 4. Cohort flow and missing data

- Initial NHEFS cohort: n = 1,629.
- Excluded because 1982 weight is missing (`wt82_71` NA; `censored = 1`, i.e. censored before 1982): n = 63 (3.9%).
- Analytic complete-case cohort: n = 1,566 (403 quit, 1,163 continued).
- The pre-specified confounders, treatment and 1992 death indicator are complete for all 1,629 participants. Other variables not used in the primary models (income, cholesterol, 1982 blood pressure) have small amounts of missingness; see `outputs/tables/missingness_summary.csv`.

**Primary approach:** complete-case analysis (n = 1,566) with a sensitivity analysis for the 63 missing 1982 weights using inverse probability of censoring weighting (Section 7.1).

## 5. Propensity-score model and weights

Let $A_i$ be the treatment indicator (`qsmk`), $Y_i$ the 10-year weight change, and $X_i$ the pre-specified confounders. Fit a logistic propensity-score model:

$$e(X_i) = \hat P(A_i = 1 \mid X_i) = \text{expit}(\hat\alpha_0 + \hat\alpha^\top X_i).$$

The estimated propensity score is used in five weighting-based or doubly robust estimators:

- **Horvitz–Thompson IPTW (unstabilized):**
  $$\hat\tau_{\text{HT}} = \frac{1}{n}\sum_{i=1}^n \left( \frac{A_i Y_i}{e_i} - \frac{(1-A_i)Y_i}{1-e_i} \right).$$
- **Stabilized IPTW (normalized / Hajek):** with $\hat p = \frac{1}{n}\sum_i A_i$,
  $$w_i = \frac{A_i \hat p}{e_i} + \frac{(1-A_i)(1-\hat p)}{1-e_i},$$
  $$\hat\tau_{\text{stab}} = \frac{\sum_i w_i A_i Y_i}{\sum_i w_i A_i} - \frac{\sum_i w_i (1-A_i) Y_i}{\sum_i w_i (1-A_i)}.$$
  Stabilization multiplies treated weights by $\hat p$ and control weights by $1-\hat p$; after within-arm normalization this leaves the estimate unchanged relative to normalized unstabilized weights but produces weights centered near 1 and reduces variance of the weights themselves.
- **Truncated IPTW:** unstabilized weights $w_i^{un} = A_i/e_i + (1-A_i)/(1-e_i)$ are truncated at their 1st and 99th sample percentiles (observed values 1.079 and 7.410), producing $w_i^{tr}$; the normalized weighted mean difference is then computed with $w_i^{tr}$. This bounds the influence of extreme propensity scores. In the primary cohort, 32 participants (2.0%) are truncated.
- **G-computation (parametric g-formula):** fit an outcome model with treatment interactions:
  ```text
  wt82_71 ~ qsmk * (sex + age + wt71 + smokeintensity) +
            race + I(age^2) + education + I(smokeintensity^2) +
            smokeyrs + I(smokeyrs^2) + exercise + active + I(wt71^2)
  ```
  Predict $\hat m_1(X_i)$ and $\hat m_0(X_i)$ for every participant by setting $A=1$ and $A=0$, then
  $$\hat\tau_{\text{gcomp}} = \frac{1}{n}\sum_i \left[\hat m_1(X_i) - \hat m_0(X_i)\right].$$
  The interaction model allows the effect of quitting to vary with sex, age, baseline weight and smoking intensity, and standardizes over the empirical confounder distribution.
- **AIPW (augmented inverse probability weighting; primary):** combine the main-terms outcome model $\hat m_a(X)$ and the PS model $e(X)$:
  $$\hat\tau_{\text{AIPW}} = \frac{1}{n}\sum_i \left[\hat m_1(X_i) - \hat m_0(X_i) + \frac{A_i(Y_i - \hat m_1(X_i))}{e_i} - \frac{(1-A_i)(Y_i - \hat m_0(X_i))}{1-e_i}\right].$$
  AIPW is consistent if either the PS model or the outcome model is correctly specified (in large samples), and it uses the two models in a complementary way.

For comparison, the **ordinary least squares (OLS) regression adjustment** fits `wt82_71 ~ qsmk + confounders` and reports the coefficient on `qsmk` (constant-effect assumption), while the **naive estimator** is the unadjusted difference in group means. With these specifications, OLS and g-computation answer related but distinct questions: OLS estimates a constant adjusted coefficient, whereas g-computation allows effect modification and returns a marginal ATE.

**Propensity-score diagnostics.**

- Standardized mean difference (SMD) for each of the 18 model covariates, before weighting and after stabilized IPTW. For continuous/binary covariate $X$:
  $$\text{SMD} = \frac{\bar X_1 - \bar X_0}{\sqrt{(s_1^2 + s_0^2)/2}},$$
  computed with unweighted sample moments for the "before" column and with normalized within-arm stabilized weights for the "after" column. Convention: $|\text{SMD}| < 0.10$ indicates adequate balance; all 18 covariates are below 0.10 (maximum 0.037).
- Propensity-score overlap: min/max, mean by group, range of the intersection of observed PS supports, and AUC (Mann–Whitney C-statistic).
- Effective sample size (ESS) of stabilized weights within each arm: $\text{ESS} = (\sum_i w_i)^2 / \sum_i w_i^2$.
- Weight distributions: min, median, 99th percentile, max, mean, and truncation count/bounds.

## 6. Statistical inference

All confidence intervals in the main estimator comparison table (`outputs/tables/estimator_results.csv`) are **95% percentile bootstrap intervals** from 1,000 participant-level nonparametric bootstrap resamples (`set.seed(20261218)`). In every resample, the propensity-score model, weights (including re-computed 1st/99th truncation bounds) and outcome models are refitted from scratch, and all seven estimators are re-estimated. The full 1,000 resamples succeeded for every estimator.

The bootstrap draws are stored in `outputs/tables/bootstrap_estimates.csv`; the standard deviation of each column equals `se_boot` in the results table, and the 2.5th/97.5th percentiles equal `ci_low`/`ci_high`. These checks are enforced in `tests/check_model.R`.

## 7. Sensitivity analyses

### 7.1 Missing 1982 weight: IPCW

Among the 63 excluded participants, 1982 weight is missing (`censored = 1`), primarily because they were censored before the 1982 follow-up. To assess sensitivity to excluding them, fit a logistic model for whether the 1982 weight is observed ($R_i = 1$) in the full cohort (n = 1,629):

$$P(R_i = 1 \mid A_i, X_i) = \text{expit}(\hat\gamma_0 + \hat\gamma_A A_i + \hat\gamma^\top X_i).$$

For participants with observed outcome, form the combined weight $w_i^{ipcw} = w_i^{un} / \hat P(R_i = 1 \mid A_i, X_i)$, and estimate the ATE by normalized weighted means within treatment arms. Inference uses 500 bootstrap resamples of the full cohort (n = 1,629), refitting both the observation model and the PS model in each resample. This sensitivity analysis assumes that, conditional on treatment and measured baseline confounders, missingness is independent of the unobserved weight change (missing at random / non-informative censoring).

### 7.2 Unmeasured confounding: E-value

For a continuous outcome, approximate E-values are obtained with `EValue::evalues.OLS` (VanderWeele & Ding, 2017; Chinn, 2000 conversion from a standardized mean difference to an approximate risk ratio). The E-value is the minimum strength of association (on the risk-ratio scale) that an unmeasured confounder would need with **both** the treatment and the outcome to fully explain away the observed treatment–outcome association, conditional on measured covariates; the CI-bound E-value is the corresponding minimum association needed to shift the 95% CI to include the null.

Calculations use the adjusted OLS estimate (3.46 kg, classical SE 0.438) and:

- conservative outcome SD: `sd(wt82_71) = 7.88 kg`;
- residual SD from the outcome model: 7.32 kg;
- additionally, an approximate E-value applying the same continuous-outcome conversion to the AIPW estimate (3.45 kg) and its bootstrap SE (0.490), using the conservative SD.

Because the E-value conversion was developed for linear regression coefficients and continuous outcomes, the AIPW row is explicitly labelled approximate; the primary reported E-value is the OLS conservative-SD row.

### 7.3 Exploratory subgroup analyses

Pre-specified stratifiers: sex (male/female), baseline smoking intensity (< 20 vs. ≥ 20 cigarettes/day) and baseline age (< 45 vs. ≥ 45 years). Within each subgroup, the propensity-score model and main-terms outcome model are refitted and the AIPW estimator is computed using the subgroup's empirical covariate distribution. Standard errors use the AIPW influence function:

$$\hat\psi_i = \hat m_1(X_i) - \hat m_0(X_i) + \frac{A_i(Y_i - \hat m_1(X_i))}{e_i} - \frac{(1-A_i)(Y_i - \hat m_0(X_i))}{1-e_i} - \hat\tau_{\text{AIPW}},$$
$$\widehat{\text{SE}}(\hat\tau_{\text{AIPW}}) = \sqrt{\frac{1}{n}\cdot \frac{1}{n-1}\sum_i (\hat\psi_i - \bar{\hat\psi})^2}.$$

Wald 95% CIs are reported. These analyses are exploratory and pointwise: no multiplicity adjustment and no formal interaction test are performed.

## 8. Software and reproducibility

- R version tested: R 4.6.0 (Windows); GitHub Actions runs current R on Ubuntu with public RSPM packages.
- Required R packages: `ggplot2`, `dplyr`, `tidyr`, `patchwork`, `scales`, `EValue`.
- Data preparation only: `causaldata` (for `data-raw/export_nhefs.R`); the analysis pipeline itself reads the committed `data/nhefs.csv` snapshot so it does not depend on `causaldata` at runtime.
- Random seed: `20261218` for the main 1,000 bootstrap resamples and for the 500 IPCW bootstrap resamples.
- One-command reproduction: `Rscript R/run_all.R` (about 40 seconds locally; 13 CSV tables and 5 PNG figures).
- Automated integrity checks: `Rscript tests/check_model.R` (35 checks: cohort size, PS range, weight positivity, stabilized mean weight, truncation bounds, estimator identities, bootstrap consistency, balance thresholds, ESS, IPCW, E-value, subgroup sample sizes, output files).

## 9. Limitations

1. **Observational design:** treatment is not randomized; exchangeability requires no unmeasured confounding. The E-value shows that a moderate unmeasured confounder could materially weaken the finding.
2. **Treatment timing and definition:** `qsmk` records whether a participant quit between the 1971 and 1982 questionnaires; date of quitting, relapse and duration of cessation are not observed. The estimate should be interpreted as the contrast between quitting at some point in the interval and continuing smoking.
3. **Confounder measurement:** baseline variables were measured in 1971; time-varying factors (e.g. changes in diet, physical activity, illness, medication, pregnancy) are not modelled. Education, income and baseline health variables are coarse.
4. **Missing outcome:** 63 participants (3.9%) lack 1982 weight. Complete-case analysis can bias estimates if missingness depends on unobserved weight change; IPCW sensitivity analysis assumes missingness is explained by treatment and measured baseline confounders. Informative censoring due to death or illness cannot be fully ruled out.
5. **Parametric models:** the PS model is logistic and the outcome models are linear with selected quadratic terms and treatment interactions. Both could be misspecified; AIPW is doubly robust only if at least one of the two models is correct. No machine-learning or spline sensitivity analysis is included.
6. **Small subgroups and multiplicity:** subgroup estimates have wide, overlapping CIs; they are exploratory, not confirmatory.
7. **Outcome scope:** weight change is a surrogate/outcome of interest for the metabolic consequences of smoking cessation; this analysis does not estimate mortality or other health outcomes, and no causal claim about net health benefit should be drawn from weight change alone.
8. **Generalizability:** NHEFS is a US cohort followed from 1971 to 1982; estimates may not transport to contemporary populations or different smoking patterns.
9. **Educational use:** this repository is a methods portfolio piece, not clinical or policy advice.

## 10. References

- Hernán MA, Robins JM. *Causal Inference: What If*. Boca Raton: Chapman & Hall/CRC; 2020.
- Huntington-Klein N, Barrett M. *causaldata: Example Data Sets for Causal Inference Textbooks*. R package version 0.1.4; 2024. doi:10.32614/CRAN.package.causaldata.
- Robins JM, Rotnitzky A, Zhao LP. Estimation of regression coefficients when some regressors are not always observed. *J Am Stat Assoc*. 1994;89(427):846–866.
- Glynn AN, Quinn KM. An introduction to the augmented inverse propensity weighted estimator. *Polit Anal*. 2010;18(1):36–56.
- VanderWeele TJ, Ding P. Sensitivity analysis in observational research: introducing the E-value. *Ann Intern Med*. 2017;167(4):268–274.
- Chinn S. A simple method for converting an odds ratio to effect size for use in meta-analysis. *Stat Med*. 2000;19(22):3127–3131.
- Austin PC. An introduction to propensity score methods for reducing the effects of confounding in observational studies. *Multivariate Behav Res*. 2011;46(3):399–424.