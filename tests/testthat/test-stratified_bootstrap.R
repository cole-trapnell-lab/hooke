context('test-stratified_bootstrap')

# Stratified bootstrap for the coefficient covariance (#65). Small simulated
# PLN fits; each test fits a few PLN models in well under a second.

sim_pln_data <- function(n_ctrl, n_ko, stages = c(18, 24, 36), p = 4, seed = 1) {
  set.seed(seed)
  d <- rbind(
    expand.grid(rep = seq_len(n_ctrl), knockout = FALSE, timepoint = stages),
    expand.grid(rep = seq_len(n_ko), knockout = TRUE, timepoint = stages)
  )
  rownames(d) <- paste0("s", seq_len(nrow(d)))
  eta <- outer(2 + 0.01 * d$timepoint - 0.8 * d$knockout, rep(1, p)) +
    matrix(rnorm(nrow(d) * p, 0, 0.3), nrow(d), p)
  Y <- matrix(rpois(length(eta), exp(eta)), nrow(d), p,
              dimnames = list(rownames(d), paste0("cg", seq_len(p))))
  PLNmodels::prepare_data(counts = Y, covariates = d, offset = setNames(rep(1, nrow(d)), rownames(d)))
}

# do.call, as new_cell_count_model() does: PLN() needs the formula itself in its call, not a symbol
fit_pln <- function(formula, pln_data, bootstrap) {
  do.call(PLNmodels::PLN, list(formula, data = pln_data,
    control = PLNmodels::PLN_param(covariance = "spherical", trace = 0,
      config_post = list(bootstrap = bootstrap, variational_var = FALSE, rsquared = FALSE))))
}

test_that('every resample keeps each stratum and its size', {
  strata <- factor(c("a", "a", "a", "b", "b", "c"))
  set.seed(3)
  rs <- stratified_resamples(strata, 50)
  expect_length(rs, 50)
  for (r in rs) {
    expect_length(r, length(strata))
    expect_equal(as.vector(table(strata[r])), as.vector(table(strata)))
  }
  # a single-sample stratum always contributes that sample
  expect_true(all(vapply(rs, function(r) sum(r == 6) == 1, logical(1))))
})

test_that('with one stratum it reproduces PLNmodels\' own bootstrap exactly', {
  pln_data <- sim_pln_data(n_ctrl = 4, n_ko = 4)
  f <- Abundance ~ knockout + offset(log(Offset))
  set.seed(7)
  ref <- fit_pln(f, pln_data, bootstrap = 12)
  set.seed(7)
  fit <- fit_pln(f, pln_data, bootstrap = FALSE)
  stratified_bootstrap_variance(fit, formula = f, pln_data = pln_data,
    strata = factor(rep("all", nrow(pln_data))), n_resamples = 12,
    config_optim = PLNmodels::PLN_param(covariance = "spherical", trace = 0)$config_optim)
  expect_equal(as.matrix(attr(coef(fit), "vcov_bootstrap")), as.matrix(attr(coef(ref), "vcov_bootstrap")))
  expect_equal(attr(coef(fit), "variance_bootstrap"), attr(coef(ref), "variance_bootstrap"))
})

test_that('stratifying by knockout x stage keeps the knockout-by-time variance (#65)', {
  # 2 knockout embryos per stage of 30 samples: an unstratified draw misses a stage's
  # knockouts with probability ~ 3 * (28/30)^30 = 38%, so 20 draws almost surely include one.
  pln_data <- sim_pln_data(n_ctrl = 8, n_ko = 2)
  pln_data$timepoint_f <- factor(pln_data$timepoint)
  f <- Abundance ~ timepoint_f + timepoint_f:knockout + offset(log(Offset))
  ko_stage <- interaction(pln_data$knockout, pln_data$timepoint, drop = TRUE)
  # The premise, checked on unstratified draws themselves: some resample misses a stage's knockouts.
  # What PLNmodels' own (unstratified) bootstrap then reports for that coefficient depends on the
  # environment (NA with the cluster's PLNmodels, no NA in the CI image), so it is not asserted here.
  set.seed(11)
  plain_draws <- replicate(20, sample.int(nrow(pln_data), replace = TRUE), simplify = FALSE)
  expect_true(any(vapply(plain_draws, function(r) any(table(ko_stage[r]) == 0), logical(1))))

  set.seed(11)
  fit <- fit_pln(f, pln_data, bootstrap = FALSE)
  stratified_bootstrap_variance(fit, formula = f, pln_data = pln_data,
    strata = ko_stage, n_resamples = 20,
    config_optim = PLNmodels::PLN_param(covariance = "spherical", trace = 0)$config_optim)
  v <- as.matrix(attr(coef(fit), "vcov_bootstrap"))
  expect_false(anyNA(v))
  expect_true(all(diag(v) > 0))
  expect_equal(sum(attr(coef(fit), "bootstrap_strata")), nrow(pln_data))
})

test_that('a single-sample stratum warns', {
  pln_data <- sim_pln_data(n_ctrl = 3, n_ko = 1, stages = c(24, 48))
  f <- Abundance ~ knockout + offset(log(Offset))
  fit <- fit_pln(f, pln_data, bootstrap = FALSE)
  expect_warning(
    stratified_bootstrap_variance(fit, formula = f, pln_data = pln_data,
      strata = interaction(pln_data$knockout, pln_data$timepoint, drop = TRUE), n_resamples = 3,
      config_optim = PLNmodels::PLN_param(covariance = "spherical", trace = 0)$config_optim),
    "single sample")
})
