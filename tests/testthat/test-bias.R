test_that("quantitative bias grid follows the bias formula", {
  qba <- quantitative_bias_analysis(n_sim = 200, seed = 1)
  grid <- qba$grid
  expect_equal(nrow(grid), 12L)
  expect_true(all(grid$p1 > grid$p0))
  expect_equal(grid$bias_kg, grid$delta_y * (grid$p1 - grid$p0))
  expect_equal(grid$adjusted_estimate_kg, grid$bias_kg * -1 + 3.445086,
               tolerance = 1e-2)
  expect_true(all(grid$adjusted_ci_low < grid$adjusted_estimate_kg))
  expect_true(all(grid$adjusted_ci_high > grid$adjusted_estimate_kg))
  expect_true(all(grid$bias_kg > 0))
  expect_true(all(grid$ci_excludes_null))
})

test_that("probabilistic bias draws and summaries are coherent", {
  qba <- quantitative_bias_analysis(n_sim = 500, seed = 2026)
  expect_equal(nrow(qba$draws), 500L)
  expect_true(all(c("p0_u", "odds_ratio_u", "delta_y_u", "bias_kg",
                    "tau_draw_kg", "adjusted_estimate_kg") %in% names(qba$draws)))
  expect_gt(mean(qba$draws$bias_kg > 0), 0.95)
  expect_equal(qba$draws$adjusted_estimate_kg,
               qba$draws$tau_draw_kg - qba$draws$bias_kg)
  s <- qba$summary
  val <- function(metric) s$value[s$metric == metric]
  expect_equal(val("n_sim"), 500)
  expect_equal(val("observed_aipw_kg"), 3.445086, tolerance = 1e-4)
  expect_true(val("adjusted_mean_kg") > 2 && val("adjusted_mean_kg") < 3.445086)
  expect_true(val("prob_adjusted_le_0") >= 0 && val("prob_adjusted_le_0") < 0.05)
  expect_equal(mean(qba$draws$p0_u), 0.30, tolerance = 0.04)
  qba2 <- quantitative_bias_analysis(n_sim = 500, seed = 2026)
  expect_identical(qba$draws, qba2$draws)
})

test_that("bias analysis accepts external estimate and validates inputs", {
  qba <- quantitative_bias_analysis(tau_hat = 4, se_tau = 0.5, n_sim = 50,
                                    seed = 3, or_scenarios = 2,
                                    delta_scenarios = 1)
  expect_equal(qba$grid$adjusted_estimate_kg[1],
               4 - qba$grid$bias_kg[1])
  expect_error(quantitative_bias_analysis(tau_hat = 3, se_tau = 0, n_sim = 10),
               "positive")
})