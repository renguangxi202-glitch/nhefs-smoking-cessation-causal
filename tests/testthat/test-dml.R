test_that("DML with random-forest nuisances returns valid inference", {
  skip_if_not_installed("ranger")
  dm <- dml_effect(n_folds = 3, n_trees = 80, seed = 1)
  expect_true(is.finite(dm$estimate))
  expect_gt(dm$estimate, 2)
  expect_lt(dm$estimate, 5)
  expect_gt(dm$se, 0)
  expect_equal(dm$ci_low, dm$estimate - qnorm(0.975) * dm$se)
  expect_equal(dm$ci_high, dm$estimate + qnorm(0.975) * dm$se)
  expect_equal(dm$n_folds, 3L)
  expect_equal(dm$n_trees, 80L)
  expect_true(all(dm$ps_range > 0 & dm$ps_range < 1))
  expect_true(all(dm$ps_trimmed_range >= 0.01 & dm$ps_trimmed_range <= 0.99))
  expect_gte(dm$ps_trimmed_range[1], dm$ps_range[1])
  expect_lte(dm$ps_trimmed_range[2], dm$ps_range[2])
})

test_that("DML is deterministic with a fixed seed", {
  skip_if_not_installed("ranger")
  dm1 <- dml_effect(n_folds = 2, n_trees = 30, seed = 7)
  dm2 <- dml_effect(n_folds = 2, n_trees = 30, seed = 7)
  expect_identical(dm1, dm2)
})

test_that("DML validates arguments", {
  expect_error(dml_effect(n_folds = 1), "at least 2")
  expect_error(dml_effect(trim = 0.6), "trim")
})