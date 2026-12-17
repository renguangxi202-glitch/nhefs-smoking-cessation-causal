test_that("TMLE reproduces the validated prototype", {
  tm <- tmle_effect()
  expect_equal(tm$estimate, 3.444925, tolerance = 1e-4)
  expect_equal(tm$se, 0.486968, tolerance = 1e-4)
  expect_equal(tm$ci_low, 2.490486, tolerance = 1e-4)
  expect_equal(tm$ci_high, 4.399365, tolerance = 1e-4)
  expect_equal(tm$epsilon, -0.002847377, tolerance = 1e-5)
  expect_lt(tm$se, 0.6)
  expect_gt(tm$estimate, 3)
  expect_lt(tm$estimate, 4)
})

test_that("eight fast estimators match validated point estimates", {
  est <- estimate_effects(include_dml = FALSE)
  expect_equal(nrow(est), 8L)
  expect_false("dml" %in% est$estimator)
  expected <- c(naive = 2.540581, ols = 3.462622, iptw_ht = 3.424012,
                iptw_stabilized = 3.440535, iptw_truncated = 3.459298,
                gcomp = 3.514784, aipw = 3.445086, tmle = 3.444925)
  got <- setNames(est$estimate_kg, est$estimator)
  expect_equal(got[names(expected)], expected, tolerance = 1e-4)
  expect_true(all(nzchar(est$label)))
})

test_that("summarise_effects returns bootstrap CIs and DML row", {
  res <- summarise_effects(n_boot = 25, seed = 1, include_dml = FALSE)
  expect_equal(nrow(res$estimates), 8L)
  expect_equal(res$n_boot_requested, 25L)
  expect_equal(res$n_boot_successful, 25L)
  expect_true(all(res$estimates$se > 0))
  expect_true(all(res$estimates$ci_low <= res$estimates$estimate_kg))
  expect_true(all(res$estimates$estimate_kg <= res$estimates$ci_high))
  expect_true(all(grepl("bootstrap", res$estimates$ci_method)))
  expect_equal(nrow(res$bootstrap_draws), 25L)
  expect_true(all(c("boot_id", "aipw", "tmle") %in% names(res$bootstrap_draws)))
})

test_that("bootstrap resampling is reproducible with a fixed seed", {
  b1 <- bootstrap_effects(n_boot = 12, seed = 42)
  b2 <- bootstrap_effects(n_boot = 12, seed = 42)
  expect_identical(b1, b2)
  expect_equal(attr(b1, "n_requested"), 12L)
  expect_error(bootstrap_effects(n_boot = 0), "positive integer")
})

test_that("summarise_effects can include cross-fitted DML", {
  skip_if_not_installed("ranger")
  res <- summarise_effects(n_boot = 10, seed = 1, include_dml = TRUE,
                           dml_folds = 2, dml_trees = 30)
  expect_equal(nrow(res$estimates), 9L)
  dml <- res$estimates[res$estimates$estimator == "dml", ]
  expect_equal(nrow(dml), 1L)
  expect_true(is.finite(dml$estimate_kg))
  expect_true(dml$se > 0)
  expect_true(dml$ci_low <= dml$estimate_kg && dml$estimate_kg <= dml$ci_high)
  expect_match(dml$ci_method, "Wald")
  expect_false(is.null(res$dml))
})