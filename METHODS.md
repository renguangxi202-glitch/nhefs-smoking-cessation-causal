# Methods — Target-Trial Emulation of Smoking Cessation and 10-Year Weight Change

This document is the protocol and methodological appendix for the
`nhefscausal` R package and the `nhefs-smoking-cessation-causal`
repository. It states the causal question, target trial, identification
assumptions, estimator definitions (including TMLE and cross-fitted
DML), diagnostics, sensitivity analyses, quantitative bias analysis and
limitations. The methods are implemented in the `R/` package source and
run by `Rscript analysis/run_all.R`.

## 1. Causal question and target trial

**Question.** Among adult cigarette smokers in the NHEFS cohort, what is
the effect of quitting smoking between 1971 and 1982 on 10-year
body-weight change (1971 to 1982)?

We emulate a hypothetical randomized trial with the following
components:

| Component | Specification |
|----|----|
| Eligibility | NHEFS public-use cohort participants aged 25–74 at the 1971 baseline questionnaire who were cigarette smokers at baseline |
| Treatment strategies | \(1\) Quit smoking between the 1971 questionnaire and 1982 (`qsmk = 1`); (2) continued smoking (`qsmk = 0`) |
| Assignment | Observed, non-randomized; emulated using baseline confounders |
| Time zero | 1971 baseline questionnaire |
| Follow-up | 10 years, to the 1982 follow-up questionnaire |
| Outcome | Change in body weight, `wt82_71 = wt82 - wt71` (kg) |
| Causal contrast | ATE: mean difference in 10-year weight change if everyone quit vs. if everyone continued |
| Analysis sample | Complete cases on treatment, outcome and all pre-specified baseline confounders: n = 1,566 (403 quit; 1,163 continued) |
| Primary estimator | AIPW; TMLE and cross-fitted DML as doubly robust / machine-learning comparators |

The treatment is a binary contrast over the 1971–1982 interval. Because
the exact date of quitting is not recorded, the contrast is best
interpreted as **quitting at any time between the 1971 and 1982
questionnaires vs. continuing to smoke**, not as quitting at a precisely
defined time zero (Hernán & Robins, 2020).

## 2. Identification assumptions

1.  **Consistency / SUTVA:** the observed outcome under a participant’s
    own treatment strategy equals the potential outcome for that
    strategy; no interference between participants.
2.  **Exchangeability:** conditional on baseline confounders $`X`$,
    $`Y^a \perp A \mid X`$ for $`a \in \{0,1\}`$.
3.  **Positivity / overlap:** $`0 < P(A = 1 \mid X = x) < 1`$ for all
    covariate strata with positive probability.
4.  **Well-defined outcome and no informative measurement error:**
    10-year weight change is measured consistently across groups;
    missing 1982 weight is addressed in an IPCW sensitivity analysis.
5.  **Nuisance-model specification:** the logistic propensity-score
    model or the linear outcome model must approximate the true
    conditional distributions for AIPW/TMLE double robustness to apply;
    DML relaxes parametric functional-form assumptions through random
    forests and cross-fitting.

## 3. Pre-specified confounders

All confounders are measured at the 1971 baseline:

| Domain | Variables | Model terms |
|----|----|----|
| Demographics | Sex (0 male, 1 female), race (0 White, 1 Black/other) | Indicators |
| Age | Age in 1971 (25–74 years) | Age + age² |
| Socioeconomic status | Education (5 categories: 8th grade or less, HS dropout, HS graduate, college dropout, college or more) | Factor (4 indicators) |
| Smoking history | Smoking intensity (cigarettes/day), smoking years | Each + quadratic term |
| Physical activity | Recreational exercise (3 categories), usual daily activity (3 categories) | Factors (2 indicators each) |
| Anthropometry | Baseline weight in 1971 (kg) | Weight + weight² |

The propensity-score model uses all 18 model degrees of freedom:

``` text
qsmk ~ sex + race + age + I(age^2) + education +
       smokeintensity + I(smokeintensity^2) +
       smokeyrs + I(smokeyrs^2) + exercise + active +
       wt71 + I(wt71^2)
```

The main outcome model uses the same terms plus `qsmk`; the
g-computation model adds treatment interactions with sex, age, baseline
weight and smoking intensity. Subgroup analyses refit both the PS model
and the main outcome model within each subgroup.

## 4. Cohort flow and missing data

- Initial NHEFS cohort: n = 1,629.
- Excluded because 1982 weight is missing (`wt82_71` NA; censored before
  1982): n = 63 (3.9%).
- Complete-case analytic cohort: n = 1,566 (403 quit, 1,163 continued).
- Treatment, outcome and pre-specified confounders are complete for all
  1,566 analytic participants; other variables not used in primary
  models have small amounts of missingness
  (`outputs/tables/missingness_summary.csv`).

Primary approach: complete-case analysis (n = 1,566) plus an IPCW
sensitivity analysis for the 63 missing 1982 weights (Section 7.1).

## 5. Propensity-score model, weights and estimators

Let $`A_i`$ be `qsmk`, $`Y_i`$ the 10-year weight change, and $`X_i`$
the pre-specified confounders. The logistic propensity score is
$`e(X_i) = \hat P(A_i = 1 \mid X_i) = \text{expit}(\hat\alpha_0 + \hat\alpha^\top X_i)`$.

### 5.1 Classic estimators

- **Naive:** $`\hat\tau_{\text{naive}} = \bar Y_{A=1} - \bar Y_{A=0}`$.
- **OLS regression adjustment:** coefficient on `qsmk` in
  `wt82_71 ~ qsmk + confounders` (constant-effect linear model).
- **Horvitz–Thompson IPTW:**
  ``` math
  \hat\tau_{\text{HT}} = \frac{1}{n}\sum_{i=1}^n \left( \frac{A_i Y_i}{e_i} - \frac{(1-A_i)Y_i}{1-e_i} \right).
  ```
- **Stabilized (normalized) IPTW:** with $`\hat p = n^{-1}\sum_i A_i`$,
  $`w_i = A_i \hat p / e_i + (1-A_i)(1-\hat p)/(1-e_i)`$, and
  ``` math
  \hat\tau_{\text{stab}} = \frac{\sum_i w_i A_i Y_i}{\sum_i w_i A_i} - \frac{\sum_i w_i (1-A_i)Y_i}{\sum_i w_i (1-A_i)}.
  ```
- **Truncated IPTW:** unstabilized weights
  $`w_i^{un} = A_i/e_i + (1-A_i)/(1-e_i)`$ are winsorized at their 1st
  and 99th sample percentiles (1.079 and 7.410 in the analytic cohort;
  32 participants, 2.0%, are truncated), then normalized weighted means
  are computed with the truncated weights.
- **G-computation:** fit the outcome model with treatment interactions:
  `wt82_71 ~ qsmk * (sex + age + wt71 + smokeintensity) + race + I(age^2) + education + I(smokeintensity^2) + smokeyrs + I(smokeyrs^2) + exercise + active + I(wt71^2)`;
  predict $`\hat m_1(X_i)`$ and $`\hat m_0(X_i)`$ under $`A=1`$ and
  $`A=0`$ and average $`\hat m_1(X_i) - \hat m_0(X_i)`$.
- **AIPW (primary):** using main-terms outcome predictions
  $`\hat m_a(X_i)`$ and $`e_i`$,
  ``` math
  \hat\tau_{\text{AIPW}} = \frac{1}{n}\sum_i \left[\hat m_1(X_i) - \hat m_0(X_i) + \frac{A_i(Y_i - \hat m_1(X_i))}{e_i} - \frac{(1-A_i)(Y_i - \hat m_0(X_i))}{1-e_i}\right].
  ```

### 5.2 TMLE

[`tmle_effect()`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/reference/tmle_effect.md)
implements Gaussian TMLE with a linear fluctuation around the main-terms
outcome regression. Let
``` math
H_i = \frac{A_i}{e_i} - \frac{1-A_i}{1-e_i}, \qquad \epsilon = \frac{\sum_i H_i (Y_i - \hat Q_{A_i}(X_i))}{\sum_i H_i^2}.
```
The updated potential-outcome predictions are
$`\hat Q_1^*(X_i) = \hat m_1(X_i) + \epsilon/e_i`$ and
$`\hat Q_0^*(X_i) = \hat m_0(X_i) - \epsilon/(1-e_i)`$, giving
``` math
\hat\tau_{\text{TMLE}} = \frac{1}{n}\sum_i \left[\hat Q_1^*(X_i) - \hat Q_0^*(X_i)\right].
```
The efficient influence function is
$`D_i = H_i (Y_i - \hat Q_{A_i}^*(X_i)) + \hat Q_1^*(X_i) - \hat Q_0^*(X_i) - \hat\tau_{\text{TMLE}}`$,
with $`\widehat{\mathrm{SE}} = \operatorname{sd}(D_i)/\sqrt{n}`$.
[`tmle_effect()`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/reference/tmle_effect.md)
reports the influence-function interval (estimate 3.4449 kg, SE 0.4870,
95% CI 2.490–4.399; fluctuation $`\epsilon = -0.00285`$). In the main
comparison table, the TMLE row uses the same 1,000-resample percentile
bootstrap CI as the other fast estimators (95% CI 2.574–4.492).

### 5.3 Cross-fitted DML

[`dml_effect()`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/reference/dml_effect.md)
estimates the ATE by 5-fold cross-fitting (fold assignment with seed
`20261218`) using `ranger` random forests (500 trees,
`min.node.size = 5`, one fold per nuisance fit):

1.  Out-of-fold propensity score: probability forest of `qsmk` on the
    nine baseline variables (sex, race, age, education, smoking
    intensity, smoking years, exercise, daily activity, baseline
    weight). Predicted probabilities are clipped to
    $`[10^{-6}, 1-10^{-6}]`$ and winsorized to $`[0.01, 0.99]`$
    (observed range 0.0168–0.7536, so no observations are trimmed).
2.  Out-of-fold outcome surfaces: separate T-learner regression forests
    fitted among treated and control participants, predicting
    $`\hat m_1(X_i)`$ and $`\hat m_0(X_i)`$ for held-out participants.

The orthogonal score is evaluated with out-of-fold nuisances:
``` math
\psi_i = \hat m_1(X_i) - \hat m_0(X_i) + \frac{A_i(Y_i - \hat m_1(X_i))}{\hat e_i} - \frac{(1-A_i)(Y_i - \hat m_0(X_i))}{1-\hat e_i},
```
``` math
\hat\tau_{\text{DML}} = \frac{1}{n}\sum_i \psi_i, \qquad \widehat{\mathrm{SE}} = \frac{\operatorname{sd}(\psi_i - \bar\psi)}{\sqrt{n}}.
```
Result: 3.2188 kg, SE 0.6375, Wald 95% CI 1.969–4.468.

### 5.4 Diagnostics

- **SMD** for each of the 18 model covariates, unweighted and after
  stabilized IPTW:
  $`\text{SMD} = (\bar X_1 - \bar X_0)/\sqrt{(s_1^2 + s_0^2)/2}`$, with
  weighted arm means/variances using normalized weights after weighting.
  Threshold: $`|\text{SMD}| < 0.10`$.
- **Propensity-score overlap:** min/max, AUC (Mann–Whitney C-statistic),
  intersection of observed PS supports and share of participants inside
  it.
- **Effective sample size:**
  $`\text{ESS} = (\sum_i w_i)^2 / \sum_i w_i^2`$ within each arm and
  overall for stabilized weights.
- **Weight summaries:** min, median, 99th percentile, max, mean,
  truncation bounds and count.

## 6. Statistical inference

[`summarise_effects()`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/reference/summarise_effects.md)
reports 95% percentile bootstrap intervals from 1,000 participant-level
nonparametric resamples (`seed = 20261218`) for the eight fast
estimators (naive, OLS, IPTW variants, g-computation, AIPW, TMLE). In
each resample, the PS model, weights (including recomputed 1st/99th
truncation bounds), outcome models and TMLE fluctuation are refitted
from scratch. All 1,000 resamples succeeded. For DML, the cross-fitted
random forests are fitted once and the interval is a Wald interval using
the influence-function SE; this is labelled in `estimator_results.csv`
(`ci_method`). Bootstrap draws are stored in
`outputs/tables/bootstrap_estimates.csv`; the standard deviation of each
column equals the `se` column for the eight fast estimators, and the
2.5th/97.5th percentiles equal `ci_low`/`ci_high`.

## 7. Sensitivity and bias analyses

### 7.1 Missing 1982 weight: IPCW

Fit a logistic model for observing 1982 weight ($`R_i = 1`$) in the full
cohort (n = 1,629):
``` math
P(R_i = 1 \mid A_i, X_i) = \text{expit}(\hat\gamma_0 + \hat\gamma_A A_i + \hat\gamma^\top X_i).
```
For observed participants, form
$`w_i^{ipcw} = w_i^{un} / \hat P(R_i = 1 \mid A_i, X_i)`$ and estimate
the ATE by normalized weighted means within arms. Inference uses 500
bootstrap resamples of the full cohort with both the observation model
and PS model refitted each time. The analysis assumes missingness is
independent of unobserved weight change given treatment and measured
confounders. Results: complete-case stabilized IPTW 3.4405 kg (95% CI
2.544–4.544); IPCW + IPTW 3.4045 kg (SE 0.5066, 95% CI 2.459–4.382);
censoring-model `qsmk` OR 0.596 (95% CI 0.339–1.048; p = 0.072);
predicted observation probability range 0.548–0.998 (mean 0.964).

### 7.2 Unmeasured confounding: E-value

Approximate continuous-outcome E-values use
[`EValue::evalues.OLS`](https://rdrr.io/pkg/EValue/man/evalues.OLS.html)
(Chinn, 2000; VanderWeele & Ding, 2017) with the adjusted OLS estimate
(3.4626 kg, SE 0.4385), conservative SD(Y) = 7.88 kg and residual SD =
7.32 kg, plus an approximate AIPW row using the AIPW estimate (3.4451
kg) and bootstrap SE (0.4905) with conservative SD. Results: OLS
conservative 2.35 (CI-bound 2.04); OLS residual-SD 2.45 (2.11); AIPW
approximate 2.34 (2.00). The AIPW row is explicitly approximate; the
primary E-value is the OLS conservative-SD row.

### 7.3 Exploratory subgroup analyses

Pre-specified stratifiers: sex, baseline smoking intensity (\< 20 vs. ≥
20 cigarettes/day) and baseline age (\< 45 vs. ≥ 45 years). Within each
subgroup, the PS model and main-terms outcome model are refitted and the
AIPW estimator and influence-function SE are computed:
``` math
\hat\psi_i = \hat m_1(X_i) - \hat m_0(X_i) + \frac{A_i(Y_i - \hat m_1(X_i))}{e_i} - \frac{(1-A_i)(Y_i - \hat m_0(X_i))}{1-e_i} - \hat\tau_{\text{AIPW}}.
```
Wald 95% CIs are pointwise; no multiplicity adjustment or formal
interaction test is performed.

### 7.4 Quantitative bias analysis for an unmeasured binary confounder

For an unmeasured binary confounder $`U`$, let
$`p_0 = P(U=1 \mid A=0)`$, $`p_1 = P(U=1 \mid A=1)`$,
$`OR_{AU} = \frac{p_1(1-p_0)}{p_0(1-p_1)}`$, and let $`\delta_Y`$ be the
effect of $`U`$ on 10-year weight change (kg). The approximate
confounding bias is
``` math
\text{bias} \approx \delta_Y (p_1 - p_0), \qquad
p_1 = \frac{OR_{AU}\, p_0/(1-p_0)}{1 + OR_{AU}\, p_0/(1-p_0)}.
```
Bias-adjusted estimates subtract this bias from the observed AIPW
estimate, and bias-adjusted confidence limits shift the observed 95%
bootstrap limits by the same amount.

- **Deterministic grid:** $`p_0 = 0.30`$,
  $`OR_{AU} \in \{1.5, 2, 2.5, 3\}`$, $`\delta_Y \in \{0.5, 1, 2\}`$ kg
  (12 scenarios). Bias ranges 0.046–0.525 kg (1.3%–15.2% of the AIPW
  estimate); adjusted estimates range 3.40–2.92 kg; all 12 adjusted 95%
  CIs still exclude zero.
- **Probabilistic analysis:** 2,000 Monte Carlo draws
  (`seed = 20261218`): $`p_0 \sim \text{Beta}`$ with mean 0.30 and SD
  0.08 (shape1 = 9.54, shape2 = 22.27);
  $`\log(OR_{AU}) \sim N(\log 2, 0.25^2)`$;
  $`\delta_Y \sim \text{LogNormal}(\text{median } 1\text{ kg}, \text{log-SD } 0.5)`$;
  observed ATE
  $`\sim N(\hat\tau_{\text{AIPW}}, \text{SE}_{\text{boot}}^2)`$;
  adjusted draw $`= \text{observed draw} - \text{bias draw}`$. Results:
  mean bias 0.180 kg, median 0.150 kg (95% simulation interval
  0.031–0.490); median adjusted ATE 3.251 kg (95% interval 2.271–4.208);
  `P(adjusted <= 0) = 0.000`; `P(adjusted < 2 kg) = 0.006`;
  `P(bias >= 0.5 * observed) = 0.000`.

The formula is an approximation for a single binary confounder and does
not replace the E-value; the prior distributions are explicit
assumptions rather than data estimates.

## 8. Software and reproducibility

- **Package:** `nhefscausal` (R ≥ 4.1). Imports: `stats`, `ranger`,
  `EValue`. Suggests: `testthat`, `ggplot2`, `dplyr`, `tidyr`,
  `patchwork`, `scales`, `knitr`, `rmarkdown`, `pkgload`.
- **Data:** bundled snapshots `data/nhefs.rda` and
  `data/nhefs_codebook.rda`; CSV copies in `inst/extdata/`; rebuilt from
  `causaldata` with `Rscript data-raw/export_nhefs.R`. The analysis
  pipeline uses the bundled snapshot and does not require `causaldata`.
- **Commands:** `R CMD INSTALL .`; `Rscript analysis/run_all.R` (16
  tables, 6 figures, 42 integrity checks; about 40–60 seconds locally);
  `Rscript analysis/check_model.R`; `testthat::test_local(".")`.
- **Seeds:** `20261218` for main bootstrap, IPCW bootstrap, DML
  folds/trees and probabilistic bias draws.
- **Continuous integration:** GitHub Actions workflows run package
  checks (`R-CMD-check.yaml`), the full replication pipeline
  (`reproduce.yml`) and pkgdown site deployment (`pkgdown.yaml`).
- **Documentation:** roxygen2 man pages, `vignettes/nhefscausal.Rmd`,
  `_pkgdown.yml` and the Chinese methodology article in `content/`.

## 9. Limitations

1.  **Observational design:** treatment is not randomized;
    exchangeability requires no unmeasured confounding. The E-value
    (2.35) and bias analysis show that moderate unmeasured confounding
    would weaken, though not easily eliminate, the positive estimate.
2.  **Treatment timing and definition:** `qsmk` records quitting at any
    time between 1971 and 1982; quitting date, relapse and duration are
    unobserved.
3.  **Confounder measurement:** baseline variables were measured in
    1971; time-varying factors (diet, activity, illness, medication,
    pregnancy) are not modelled; education and baseline health variables
    are coarse.
4.  **Missing outcome:** 63 participants (3.9%) lack 1982 weight.
    Complete-case analysis can be biased if missingness depends on
    unobserved weight change; IPCW assumes missingness is explained by
    treatment and measured confounders. Informative censoring due to
    death or illness cannot be fully ruled out.
5.  **Model dependence and machine learning:** the fast estimators use
    parametric logistic/linear models. AIPW and TMLE are doubly robust
    only if at least one nuisance model is correct;
    [`tmle_effect()`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/reference/tmle_effect.md)
    uses a single main-terms outcome model and a Gaussian linear
    fluctuation rather than an ensemble SuperLearner. DML uses random
    forests in a T-learner and has visibly wider intervals in this
    moderate-sized cohort; results can depend on forest tuning and
    cross-fitting randomness.
6.  **Bias analysis assumptions:** the quantitative bias analysis
    assumes one binary unmeasured confounder, no interaction and a
    simple additive bias approximation; priors are illustrative.
7.  **Small subgroups and multiplicity:** subgroup estimates have wide,
    overlapping CIs and are exploratory.
8.  **Outcome scope and generalizability:** weight change is one
    metabolic outcome; NHEFS is a US cohort followed 1971–1982. Results
    are methods demonstrations, not clinical or policy advice.

## 10. References

- Hernán MA, Robins JM. *Causal Inference: What If*. Boca Raton: Chapman
  & Hall/CRC; 2020.
- Huntington-Klein N, Barrett M. *causaldata: Example Data Sets for
  Causal Inference Textbooks*. 2024.
  <doi:10.32614/CRAN.package.causaldata>.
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
- VanderWeele TJ, Ding P. Sensitivity analysis in observational
  research: introducing the E-value. *Ann Intern Med*.
  2017;167(4):268–274.
- Chinn S. A simple method for converting an odds ratio to effect size
  for use in meta-analysis. *Stat Med*. 2000;19(22):3127–3131.
- Austin PC. An introduction to propensity score methods for reducing
  the effects of confounding in observational studies. *Multivariate
  Behav Res*. 2011;46(3):399–424.
- Lash TL, Fox MP, Fink AK. *Applying Quantitative Bias Analysis to
  Epidemiologic Data*. New York: Springer; 2009.
- Wright MN, Ziegler A. ranger: a fast implementation of random forests
  for high dimensional data in C++ and R. *J Stat Softw*.
  2017;77(1):1–17.
