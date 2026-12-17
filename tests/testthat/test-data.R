test_that("bundled NHEFS data has expected dimensions", {
  expect_s3_class(nhefs, "data.frame")
  expect_s3_class(nhefs_codebook, "data.frame")
  expect_equal(nrow(nhefs), 1629)
  expect_true(all(c("qsmk", "wt82_71", "sex", "race", "age", "education",
                    "smokeintensity", "smokeyrs", "exercise", "active", "wt71") %in%
                    names(nhefs)))
  expect_true(all(c("variable", "description") %in% names(nhefs_codebook)))
  expect_false(anyDuplicated(names(nhefs)) > 0)
})

test_that("prepare_nhefs recodes factors and is idempotent", {
  d1 <- prepare_nhefs(nhefs)
  d2 <- prepare_nhefs(d1)
  expect_s3_class(d1$education, "factor")
  expect_s3_class(d1$exercise, "factor")
  expect_s3_class(d1$active, "factor")
  expect_equal(nrow(d1), 1629L)
  expect_equal(d1$obs_wt82, as.integer(!is.na(d1$wt82_71)))
  expect_identical(d1, d2)
})

test_that("analytic_cohort yields the complete-case cohort", {
  dat <- analytic_cohort()
  expect_equal(nrow(dat), 1566L)
  expect_equal(sum(dat$qsmk == 1), 403L)
  expect_equal(sum(dat$qsmk == 0), 1163L)
  expect_false(anyNA(dat[, c("qsmk", "wt82_71", nhefs_confounders())]))
  expect_equal(length(nhefs_confounders()), 9L)
})

test_that("sample_flow and missingness summaries are coherent", {
  flow <- sample_flow()
  expect_equal(flow$n[flow$step == "initial"], 1629L)
  expect_equal(flow$n[flow$step == "analytic"], 1566L)
  expect_equal(flow$n[flow$step == "excluded_missing_wt82"], 63L)
  expect_equal(flow$n[flow$step == "analytic"],
               flow$n[flow$step == "treated_quit"] +
                 flow$n[flow$step == "control_continued"])

  ms <- missingness_summary()
  expect_true("wt82_71" %in% ms$variable)
  expect_equal(ms$n_missing_full[ms$variable == "wt82_71"], 63)
  expect_equal(ms$n_missing_analytic[ms$variable == "wt82_71"], 0)
})