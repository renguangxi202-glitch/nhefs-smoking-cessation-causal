test_that("propensity scores and IPTW weights are constructed correctly", {
  dat <- analytic_cohort()
  ps_fit <- fit_propensity_score(dat)
  expect_s3_class(ps_fit, "glm")
  w <- add_iptw_weights(dat)
  expect_equal(nrow(w), 1566L)
  expect_true(all(w$ps > 0 & w$ps < 1))
  expect_equal(w$w_un, ifelse(w$qsmk == 1, 1 / w$ps, 1 / (1 - w$ps)))
  expect_equal(mean(w$w_st), 1, tolerance = 0.02)
  bounds <- as.numeric(quantile(w$w_un, c(0.01, 0.99), names = FALSE))
  expect_true(all(w$w_un_trunc >= bounds[1] & w$w_un_trunc <= bounds[2]))
  expect_equal(w$truncated, as.integer(w$w_un < bounds[1] | w$w_un > bounds[2]))
  expect_equal(sum(w$truncated), 32L)
})

test_that("effective_sample_size computes Kish ESS", {
  expect_equal(effective_sample_size(c(1, 1, 2, 2)), 36 / 10)
  expect_error(effective_sample_size(c(1, -1)), "non-negative")
  expect_error(effective_sample_size(numeric(0)), "non-empty")
})

test_that("balance and weight diagnostics reproduce known summaries", {
  bal <- balance_table()
  expect_equal(nrow(bal), 18L)
  expect_gt(max(bal$abs_smd_before), 0.25)
  expect_lt(max(bal$abs_smd_after), 0.10)
  expect_true(all(bal$abs_smd_after < 0.10))

  diag <- weight_diagnostics()
  val <- function(metric) diag$value[diag$metric == metric]
  expect_equal(val("n_total"), 1566)
  expect_equal(val("n_treated"), 403)
  expect_equal(val("n_covariates_after_abs_smd_lt_0.1"), 18)
  expect_lt(val("ps_auc"), 0.75)
  expect_gt(val("ps_auc"), 0.60)
  expect_lt(val("max_abs_smd_after"), 0.10)
  expect_gt(val("ess_total_stabilized"), 1000)

  t1 <- table1_baseline()
  expect_true(nrow(t1) >= 15L)
  expect_true(all(c("overall", "continued_smoking", "quit_smoking") %in%
                    names(t1)))
})