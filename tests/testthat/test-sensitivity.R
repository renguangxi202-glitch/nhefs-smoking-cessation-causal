test_that("E-values are computed for OLS and AIPW variants", {
  skip_if_not_installed("EValue")
  ev <- evalue_sensitivity()
  expect_equal(nrow(ev), 3L)
  expect_true(all(c("ols_adjusted_conservative_sd_y",
                    "ols_adjusted_residual_sd",
                    "aipw_conservative_sd_y_approx") %in% ev$estimator))
  expect_true(all(is.finite(ev$evalue_point)))
  expect_true(all(ev$evalue_point > 2))
  expect_true(all(ev$evalue_ci > 1.8))
  expect_true(all(ev$rr_ci_lower <= ev$rr_point))
  expect_true(all(ev$rr_ci_upper >= ev$rr_point))
  expect_gt(ev$evalue_point[1], 2.3)
})

test_that("subgroup analyses cover six strata and match overall AIPW", {
  sg <- subgroup_analysis()
  expect_equal(nrow(sg), 6L)
  expect_setequal(unique(sg$subgroup_variable),
                  c("Sex", "Baseline smoking intensity", "Age at baseline"))
  expect_true(all(sg$n_treated + sg$n_control == sg$n))
  expect_true(all(is.finite(sg$aipw_estimate_kg)))
  expect_true(all(sg$ci_low < sg$aipw_estimate_kg))
  expect_true(all(sg$ci_high > sg$aipw_estimate_kg))
  expect_equal(length(unique(round(sg$overall_aipw_kg, 6))), 1L)
  expect_equal(unique(sg$overall_aipw_kg), 3.445086, tolerance = 1e-4)
})

test_that("IPCW sensitivity refits the censoring model", {
  ipcw <- ipcw_sensitivity(n_boot = 12, seed = 1)
  expect_equal(nrow(ipcw$table), 2L)
  expect_equal(nrow(ipcw$censoring), 1L)
  expect_equal(ipcw$n_successful, 12L)
  expect_true(all(is.finite(ipcw$table$estimate_kg)))
  expect_gt(ipcw$table$estimate_kg[2], 2.5)
  expect_lt(ipcw$table$estimate_kg[2], 4.5)
  expect_gt(ipcw$censoring$odds_ratio, 0.3)
  expect_lt(ipcw$censoring$odds_ratio, 1.0)
  expect_true(ipcw$censoring$p_obs_analytic_min > 0.5)
  expect_true(ipcw$censoring$p_obs_analytic_max <= 1)
})