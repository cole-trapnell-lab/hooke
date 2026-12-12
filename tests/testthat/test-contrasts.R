context('test-contrasts')


test_that('estimate_abundances works', {

  # On Github Actions
  skip_if_not(identical(Sys.getenv("GITHUB_ACTIONS"), "true"))

  set.seed(2016)

})


test_that('estimate_abundances works', {

  # Not on Github Actions
  skip_if(identical(Sys.getenv("GITHUB_ACTIONS"), "true"))

  set.seed(2016)

})


test_that('estimate_abundances problems', {

  # On Github Actions
  # skip_if_not(identical(Sys.getenv("GITHUB_ACTIONS"), "true"))

  set.seed(2016)

})


test_that('compare_abundances works', {

  # On Github Actions
  skip_if_not(identical(Sys.getenv("GITHUB_ACTIONS"), "true"))

  set.seed(2016)

})


test_that('compare_abundances works', {

  # Not on Github Actions
  skip_if(identical(Sys.getenv("GITHUB_ACTIONS"), "true"))

  set.seed(2016)

})


test_that('compare_abundances problems', {

  # Not on Github Actions
  # skip_if(identical(Sys.getenv("GITHUB_ACTIONS"), "true"))

  set.seed(2016)

})



# ---------------------------------------------------------------------------
# power / mdfc replacement: mdfc80 and power_at_margin
# ---------------------------------------------------------------------------

test_that('calculate_mdfc no longer depends on the observed effect', {

  se_x <- c(0.1, 0.4, 1.2)
  se_y <- c(0.2, 0.4, 0.3)

  mdfc80 <- calculate_mdfc(se_x, se_y, alpha = 0.05, power = 0.8, df = 40)

  # A strictly increasing function of the contrast SE and nothing else. The
  # column it replaces was essentially uncorrelated with precision.
  se <- sqrt(se_x^2 + se_y^2)
  expect_equal(order(mdfc80), order(se))
  expect_true(all(diff(mdfc80[order(se)]) > 0))
  expect_equal(cor(mdfc80, se, method = "spearman"), 1)

  # Closed form, with t quantiles to match delta_p_value.
  expect_equal(mdfc80, exp((qt(0.975, 40) + qt(0.8, 40)) * se))

  # Requesting more power demands a larger detectable effect.
  expect_true(all(
    calculate_mdfc(se_x, se_y, power = 0.9, df = 40) > mdfc80
  ))
})


test_that('calculate_mdfc is base aware', {

  # SEs on a log2 scale must exponentiate in base 2, not base e. The removed
  # calculate_mdfc() hardcoded exp(), inflating log2 results.
  se <- sqrt(0.5^2 + 0.5^2)
  expect_equal(
    calculate_mdfc(0.5, 0.5, power = 0.8, df = 40, base = 2),
    2^((qt(0.975, 40) + qt(0.8, 40)) * se)
  )
  expect_equal(
    calculate_mdfc(0.5, 0.5, power = 0.8, df = 40, base = 10),
    10^((qt(0.975, 40) + qt(0.8, 40)) * se)
  )
  expect_gt(
    calculate_mdfc(0.5, 0.5, power = 0.8, df = 40, base = exp(1)),
    calculate_mdfc(0.5, 0.5, power = 0.8, df = 40, base = 2)
  )

  expect_equal(log_base_value("log"), exp(1))
  expect_equal(log_base_value("log2"), 2)
  expect_equal(log_base_value("log10"), 10)
  expect_error(log_base_value("ln"), "Unrecognized log scale")
})


test_that('calculate_power_at_margin does not depend on the observed effect', {

  se_x <- c(0.1, 0.4, 1.2)
  se_y <- c(0.2, 0.4, 0.3)
  se <- sqrt(se_x^2 + se_y^2)
  margin_log <- log(2)

  pwr <- calculate_power_at_margin(se_x, se_y, alpha = 0.05,
                                   margin_log = margin_log, df = 40)

  # Strictly DEcreasing in SE: the noisier the contrast, the less power.
  expect_equal(order(pwr), rev(order(se)))
  expect_equal(cor(pwr, se, method = "spearman"), -1)

  # Closed form: two-sided noncentral t.
  tcrit <- qt(0.975, 40)
  expect_equal(
    pwr,
    (1 - pt(tcrit, 40, ncp = margin_log / se)) + pt(-tcrit, 40, ncp = margin_log / se)
  )

  # A bigger change is easier to detect; a stricter alpha is harder.
  expect_true(all(
    calculate_power_at_margin(se_x, se_y, margin_log = log(4), df = 40) > pwr
  ))
  expect_true(all(
    calculate_power_at_margin(se_x, se_y, alpha = 0.01,
                              margin_log = margin_log, df = 40) < pwr
  ))

  # Sign of the margin is irrelevant -- it is a magnitude.
  expect_equal(
    calculate_power_at_margin(se_x, se_y, margin_log = -margin_log, df = 40), pwr
  )

  # Bounded by alpha from below (a zero margin is just the type I error rate).
  expect_equal(
    calculate_power_at_margin(0.3, 0.3, margin_log = 0, df = 40), 0.05
  )
})


test_that('mdfc80 and power_at_margin are duals of each other', {

  # The two columns answer the same question from opposite ends: fixing the
  # power and reporting the effect, or fixing the effect and reporting the
  # power. Powering against a row's own mdfc80 must return the power that
  # mdfc80 was computed at.
  se_x <- c(0.1, 0.3, 0.8)
  se_y <- c(0.2, 0.3, 0.5)

  for (target in c(0.8, 0.9)) {
    mdfc <- calculate_mdfc(se_x, se_y, power = target, df = 40)
    back <- calculate_power_at_margin(se_x, se_y, margin_log = log(mdfc), df = 40)
    # Not exact: mdfc80 uses the (tcrit + t_power) normal-theory form rather
    # than inverting the noncentral t, which is very slightly conservative.
    expect_equal(back, rep(target, length(se_x)), tolerance = 0.02)
    expect_true(all(back >= target))
  }
})


test_that('the new columns return NA where no answer is defined', {

  # A degenerate fit has no detection limit. It must not report a 1-fold limit,
  # which is what the removed calculate_mdfc() did once the observed-power
  # contamination it accidentally depended on was taken away.
  expect_true(is.na(calculate_mdfc(0, 0, power = 0.8, df = 40)))
  expect_true(is.na(calculate_power_at_margin(0, 0, margin_log = log(2), df = 40)))

  expect_true(is.na(calculate_mdfc(NA_real_, 0.3, power = 0.8, df = 40)))
  expect_true(is.na(calculate_power_at_margin(NA_real_, 0.3, margin_log = log(2), df = 40)))

  # Invalid residual df yields no answer either, rather than falling back to a
  # normal approximation that hides the problem.
  for (bad_df in list(0, -1, NULL, NA_real_)) {
    expect_true(is.na(calculate_mdfc(0.3, 0.3, power = 0.8, df = bad_df)))
    expect_true(is.na(calculate_power_at_margin(0.3, 0.3, margin_log = log(2), df = bad_df)))
  }

  # Valid rows are untouched by the guard, and keep their position.
  mdfc80 <- calculate_mdfc(c(0, 0.3), c(0, 0.3), power = 0.8, df = 40)
  pwr <- calculate_power_at_margin(c(0, 0.3), c(0, 0.3), margin_log = log(2), df = 40)
  expect_true(is.na(mdfc80[1]) && is.finite(mdfc80[2]))
  expect_true(is.na(pwr[1]) && is.finite(pwr[2]))
})


test_that('t based detection limits are not the normal approximation', {

  # delta_p_value has always been t based while power/mdfc were z based. With
  # few samples per arm that mismatch is material, which is why mdfc80 uses t.
  se <- sqrt(0.3^2 + 0.3^2)
  z_based <- exp((qnorm(0.975) + qnorm(0.8)) * se)

  expect_gt(calculate_mdfc(0.3, 0.3, power = 0.8, df = 8) / z_based, 1.1)
  expect_equal(calculate_mdfc(0.3, 0.3, power = 0.8, df = 1e6), z_based,
               tolerance = 1e-4)
})


test_that('observed_power reproduces the 0.0.2 power column', {

  # `power` survives as a deprecated alias of `observed_power`, so its values
  # must not move. This pins them against a from-scratch restatement of the
  # 0.0.2 formula.
  set.seed(2016)
  n <- 500
  se_x <- c(0, abs(rnorm(n - 1, 0.3, 0.1)))
  se_y <- c(0, abs(rnorm(n - 1, 0.3, 0.1)))
  beta_x <- rnorm(n)
  beta_y <- rnorm(n)

  legacy_power <- local({
    Z <- (beta_x - beta_y) / sqrt(se_x^2 + se_y^2)
    Z_alpha <- qnorm(1 - 0.05 / 2)
    p <- 1 - pnorm(Z_alpha - Z) + pnorm(-Z_alpha - Z)
    ifelse(se_x == 0 & se_y == 0, 0, p)
  })
  expect_identical(
    calculate_observed_power(beta_x, se_x, beta_y, se_y, alpha = 0.05),
    legacy_power
  )
})


test_that('mdfc80 is not the old mdfc, and differs in the documented direction', {

  # calculate_mdfc() is fixed rather than frozen, so the published quantity
  # moves. This records how, so the change stays deliberate.
  set.seed(2016)
  n <- 2000
  se_x <- abs(rnorm(n, 0.3, 0.1))
  se_y <- abs(rnorm(n, 0.3, 0.1))
  beta_x <- rnorm(n)
  beta_y <- rnorm(n)
  se <- sqrt(se_x^2 + se_y^2)

  obs_power <- calculate_observed_power(beta_x, se_x, beta_y, se_y, alpha = 0.05)

  # The 0.0.2 value: the observed power vector fed in where a requested power
  # level belonged, and exp() regardless of scale.
  legacy_mdfc <- exp((qnorm(0.975) + qnorm(obs_power)) * se)
  mdfc80 <- calculate_mdfc(se_x, se_y, alpha = 0.05, power = 0.8, df = 40)

  # It moves nearly everywhere, and understates on the clear majority of rows.
  moved <- mean(abs(legacy_mdfc - mdfc80) > 1e-9, na.rm = TRUE)
  expect_gt(moved, 0.99)
  finite <- is.finite(legacy_mdfc) & is.finite(mdfc80)
  expect_gt(mean(legacy_mdfc[finite] < mdfc80[finite]), 0.5)

  # The old value tracked the observed effect; the new one tracks precision.
  expect_lt(abs(cor(legacy_mdfc[finite], se[finite], method = "spearman")), 0.5)
  expect_equal(cor(mdfc80, se, method = "spearman"), 1)

  # The old Inf rows were the MOST significant ones (qnorm(1) = Inf), not the
  # degenerate ones. mdfc80 is finite there and NA only for a degenerate fit.
  inf_rows <- !is.finite(legacy_mdfc)
  if (any(inf_rows)) {
    expect_true(all(obs_power[inf_rows] > 0.99))
    expect_true(all(is.finite(mdfc80[inf_rows])))
  }
  expect_true(is.na(calculate_mdfc(0, 0, alpha = 0.05, power = 0.8, df = 40)))
})

test_that("compare_abundances() margin default is the dual of a 0.5 log-fold cut", {
  # The margin is derived from the calling threshold, not chosen alongside it:
  # a "we were powered" claim only means something if it refers to a change
  # that would have been CALLED. At the 0.5 log-fold cut used across the
  # screens, that is exp(0.5). A larger margin (the old `2`) is wrong in the
  # lenient direction, so pin the default rather than leave it to drift.
  default_margin <- eval(formals(compare_abundances)$margin)
  expect_equal(default_margin, exp(0.5))
  expect_equal(log(default_margin), 0.5)

  # And the hazard it guards against: with a margin above the calling
  # threshold, a contrast whose detection limit sits between the two reads as
  # powered even though it could not have caught a callable change.
  #
  # At df = 57, mdfc80 = exp(2.8504 * se), so the (exp(0.5), 2] window is
  # se in (0.1754, 0.2432). Pick from the middle of it rather than near an
  # edge, and assert the window itself so a df change cannot silently move
  # the example out of the band it is supposed to illustrate.
  df <- 57
  se <- 0.21
  mdfc80 <- exp((qt(0.975, df) + qt(0.8, df)) * se)
  expect_gt(mdfc80, exp(0.5))   # could NOT detect a callable change
  expect_lt(mdfc80, 2)          # yet the old default would have called it powered
})

# decorate_contrast_detectability(): add 0.0.3 columns without refitting

make_legacy_tbl <- function(df = 57, se = c(0.05, 0.2, 0.5), effect = c(-0.1, 0.3, 0.9)) {
  tstat <- effect / se
  tibble::tibble(
    cell_group = paste0("c", seq_along(se)),
    delta_log_abund = effect,
    delta_log_abund_se = se,
    delta_p_value = 2 * pt(-abs(tstat), df)
  )
}

test_that("df_resid is recovered exactly from delta_p_value", {
  for (true_df in c(10, 33, 57, 150)) {
    tbl <- make_legacy_tbl(df = true_df)
    expect_equal(recover_df_resid(tbl$delta_log_abund, tbl$delta_log_abund_se,
                                  tbl$delta_p_value), true_df)
  }
})

test_that("recovery refuses when rows disagree on df", {
  # Two rows produced under different df cannot come from one fit.
  a <- make_legacy_tbl(df = 20, se = 0.2, effect = 0.4)
  b <- make_legacy_tbl(df = 200, se = 0.2, effect = 0.4)
  mixed <- rbind(a, b)
  expect_true(is.na(recover_df_resid(mixed$delta_log_abund, mixed$delta_log_abund_se,
                                     mixed$delta_p_value)))
  expect_error(decorate_contrast_detectability(mixed), "Pass `df` explicitly")
})

test_that("decoration matches compare_abundances' own formulas", {
  tbl <- make_legacy_tbl(df = 57)
  out <- decorate_contrast_detectability(tbl, alpha = 0.05, power = 0.8,
                                         margin = exp(0.5))
  expect_equal(unique(out$df_resid), 57)
  expect_equal(unique(out$margin_fold_change), exp(0.5))
  expect_equal(out$mdfc80,
               calculate_mdfc(tbl$delta_log_abund_se, 0, alpha = 0.05,
                              power = 0.8, df = 57, base = exp(1)))
  expect_equal(out$power_at_margin,
               calculate_power_at_margin(tbl$delta_log_abund_se, 0, alpha = 0.05,
                                         margin_log = 0.5, df = 57))
  tcrit <- qt(0.975, 57)
  expect_equal(out$delta_log_abund_lo,
               tbl$delta_log_abund - tcrit * tbl$delta_log_abund_se)
})

test_that("decorated power_at_margin does not depend on the observed effect", {
  # Same standard errors, different effects -> identical detectability. This is
  # the whole point: `power` would move, power_at_margin must not.
  a <- decorate_contrast_detectability(make_legacy_tbl(df = 57, effect = c(-0.1, 0.3, 0.9)))
  b <- decorate_contrast_detectability(make_legacy_tbl(df = 57, effect = c(2.0, -1.5, 0.05)))
  expect_equal(a$power_at_margin, b$power_at_margin)
  expect_equal(a$mdfc80, b$mdfc80)
})

test_that("degenerate rows get NA and a reason, not a number", {
  tbl <- make_legacy_tbl(df = 57)
  tbl$delta_log_abund_se[2] <- 0
  out <- decorate_contrast_detectability(tbl, df = 57)
  expect_true(is.na(out$mdfc80[2]))
  expect_true(is.na(out$power_at_margin[2]))
  expect_equal(out$contrast_note[2], "degenerate_fit")
  expect_true(is.na(out$contrast_note[1]))
})

test_that("a table that already has the columns is left alone unless overwritten", {
  tbl <- decorate_contrast_detectability(make_legacy_tbl(df = 57))
  tbl$mdfc80 <- 999                       # pretend a real 0.0.3 run wrote these
  expect_message(again <- decorate_contrast_detectability(tbl), "nothing to do")
  expect_equal(again$mdfc80, rep(999, nrow(tbl)))
  forced <- decorate_contrast_detectability(tbl, overwrite = TRUE)
  expect_false(any(forced$mdfc80 == 999))
})

test_that("missing inputs fail loudly", {
  tbl <- make_legacy_tbl(df = 57)
  expect_error(decorate_contrast_detectability(tbl[, c("cell_group", "delta_log_abund")]),
               "missing column")
})


# power_status: the thresholded column, and its recomputability

test_that('calculate_power_status never returns NA', {

  # A contrast we could not assess must not be reported as powered, and must
  # not be reported as an unknown that a downstream ifelse might coerce. NA in,
  # "Underpowered" out; contrast_note carries the reason.
  expect_equal(calculate_power_status(NA_real_), "Underpowered")
  expect_equal(
    calculate_power_status(c(0.95, NA_real_, 0.1)),
    c("Powered", "Underpowered", "Underpowered")
  )
  expect_false(any(is.na(calculate_power_status(c(NA_real_, NA_real_)))))

  # The boundary is inclusive, matching mdfc80 <= margin.
  expect_equal(calculate_power_status(0.8, 0.8), "Powered")
  expect_equal(calculate_power_status(0.8 - 1e-12, 0.8), "Underpowered")

  expect_error(calculate_power_status(0.9, powered_thresh = 1))
  expect_error(calculate_power_status(0.9, powered_thresh = c(0.5, 0.8)))
})


test_that('power_status keys on precision, not on the observed effect', {

  # The distinction the column exists to make. Both rows are equally
  # significant by construction; only the second was measured precisely enough
  # to certify. A label keyed on observed_power would call them the same.
  loose  <- calculate_power_at_margin(0.9, 0.9, margin_log = 0.5, df = 40)
  tight  <- calculate_power_at_margin(0.1, 0.1, margin_log = 0.5, df = 40)

  expect_equal(calculate_power_status(loose), "Underpowered")
  expect_equal(calculate_power_status(tight), "Powered")
})


test_that('power_status is recomputable from the columns beside it', {

  # The point of publishing powered_thresh: the stored label is reproducible
  # from the table alone, so it is an assertion a reader can check rather than
  # one they must trust. This is what `mdfc` lacked.
  se <- c(0.05, 0.15, 0.30, 0.60)
  tbl <- data.frame(
    power_at_margin = calculate_power_at_margin(se, 0, margin_log = 0.5, df = 40)
  )
  tbl$powered_thresh <- 0.8
  tbl$power_status <- calculate_power_status(tbl$power_at_margin, 0.8)

  expect_equal(
    calculate_power_status(tbl$power_at_margin, tbl$powered_thresh[1]),
    tbl$power_status
  )

  # And recomputable at a different cutoff without refitting anything.
  stricter <- calculate_power_status(tbl$power_at_margin, 0.95)
  expect_true(all(stricter[stricter == "Powered"] == "Powered"))
  expect_true(sum(stricter == "Powered") <= sum(tbl$power_status == "Powered"))
})


test_that('power_status is the dual of mdfc80 at the threshold the table used', {

  # Consumers label off either column; at the requested power they must agree,
  # which is what lets platt/zscape_portal size a node by one and caption it
  # with the other.
  se_x <- c(0.05, 0.10, 0.20, 0.40, 0.80)
  se_y <- rep(0, length(se_x))
  margin_fc <- exp(0.5)

  mdfc80 <- calculate_mdfc(se_x, se_y, power = 0.8, df = 40)
  pam    <- calculate_power_at_margin(se_x, se_y, margin_log = 0.5, df = 40)

  via_mdfc  <- ifelse(!is.na(mdfc80) & mdfc80 <= margin_fc, "Powered", "Underpowered")
  via_power <- calculate_power_status(pam, 0.8)

  expect_equal(via_power, via_mdfc)
})


test_that("estimate_abundances(scale = 'log2') keeps its SE and SD columns", {
  skip_if_not_installed("monocle3")
  ccm <- suppressWarnings(new_cell_count_model(small_ccs(),
    main_model_formula_str = "~ condition",
    vhat_method = "variational_var", num_threads = 1
  ))
  nd <- tibble::tibble(condition = "ko")
  ln <- estimate_abundances(ccm, nd)
  l2 <- estimate_abundances(ccm, nd, scale = "log2")

  expect_true(all(c("log2_abund", "log2_abund_se", "log2_abund_sd") %in% names(l2)))
  expect_false(any(c("log_abund", "log_abund_se", "log_abund_sd") %in% names(l2)))
  expect_equal(l2$log2_abund, ln$log_abund / log(2))
  expect_equal(l2$log2_abund_se, ln$log_abund_se / log(2))
  expect_equal(l2$log2_abund_sd, ln$log_abund_sd / log(2))
  expect_true(all(l2$log2_abund_se > 0))
})


test_that("compare_abundances' method error lists only real methods", {
  skip_if_not_installed("monocle3")
  ccm <- suppressWarnings(new_cell_count_model(small_ccs(),
    main_model_formula_str = "~ condition",
    vhat_method = "variational_var", num_threads = 1
  ))
  cond_x <- estimate_abundances(ccm, tibble::tibble(condition = "ctrl"))
  cond_y <- estimate_abundances(ccm, tibble::tibble(condition = "ko"))
  err <- tryCatch(compare_abundances(ccm, cond_x, cond_y, method = "bogus"), error = conditionMessage)
  expect_match(err, '"BH", "bonferroni"', fixed = TRUE)
  expect_no_match(err, "size_factors", fixed = TRUE)
})
