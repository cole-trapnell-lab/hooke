#' Draw stratified bootstrap resamples
#'
#' Each resample draws, with replacement, as many samples from every stratum as
#' the stratum holds, so every stratum is present in every resample.
#'
#' @param strata factor, one level per sample.
#' @param n_resamples positive integer.
#' @return a list of `n_resamples` integer vectors of row indices, each of
#'   length `length(strata)`.
#' @noRd
stratified_resamples <- function(strata, n_resamples) {
  strata <- as.factor(strata)
  rows_by_stratum <- split(seq_along(strata), strata, drop = TRUE)
  replicate(n_resamples, {
    unlist(lapply(rows_by_stratum, function(rows) {
      # sample(x) on a length-1 x would draw from 1:x; index instead
      rows[sample.int(length(rows), length(rows), replace = TRUE)]
    }), use.names = FALSE)
  }, simplify = FALSE)
}

#' Bootstrap variance of a PLN fit's coefficients, stratified (#65)
#'
#' The same computation as PLNmodels' own bootstrap (PLNfit private method
#' `variance_bootstrap`, PLNmodels 1.2.x): each resample is refitted with the
#' fit's optimizer from `compute_PLN_starting_point()`, and the variances and
#' block-diagonal covariance of `B` are stored as the `variance_bootstrap` and
#' `vcov_bootstrap` attributes of `B`, where `new_cell_count_model()` reads them.
#' Only the resamples differ: they are drawn within strata (see
#' `stratified_resamples()`), so a design cell such as "knockout embryos at 24
#' hpf" can never be missing from a resample.
#'
#' @param pln_fit a fitted `PLNmodels::PLN` object (fitted without bootstrap).
#' @param formula the model formula the fit used.
#' @param pln_data the data the fit used (from `PLNmodels::prepare_data()`).
#' @param strata factor with one level per row of `pln_data`.
#' @param n_resamples positive integer.
#' @param config_optim the optimizer configuration the fit used
#'   (`PLNmodels::PLN_param(...)$config_optim`).
#' @return `pln_fit`, invisibly (modified in place).
#' @noRd
stratified_bootstrap_variance <- function(pln_fit, formula, pln_data, strata, n_resamples, config_optim) {
  if (!identical(config_optim$backend, "nlopt")) {
    stop("stratified bootstrap: only the nlopt backend is supported", call. = FALSE)
  }
  private <- pln_fit$.__enclos_env__$private
  if (is.null(private$optimizer$main)) {
    stop("stratified bootstrap: this PLNmodels version's fit has no private optimizer; ",
         "it was written against PLNmodels 1.2.x", call. = FALSE)
  }
  model_args <- PLNmodels:::extract_model(call("PLN", formula = formula, data = quote(pln_data)), environment())
  Y <- model_args$Y
  X <- model_args$X
  O <- model_args$O
  w <- model_args$w
  if (length(strata) != nrow(Y)) {
    stop("stratified bootstrap: ", length(strata), " strata labels for ", nrow(Y), " samples", call. = FALSE)
  }
  stratum_sizes <- table(droplevels(as.factor(strata)))
  if (any(stratum_sizes < 2)) {
    warning("stratified bootstrap: ", sum(stratum_sizes < 2), " stratum/strata hold a single sample (",
            paste(names(stratum_sizes)[stratum_sizes < 2], collapse = ", "),
            "); every resample repeats it, so variances there are underestimated", call. = FALSE)
  }

  # The draws use R's RNG (new_cell_count_model() has set the seed); the refits use none, so a plain
  # lapply gives the same result as PLNmodels' future_lapply under the default sequential plan.
  resamples <- stratified_resamples(strata, n_resamples)
  boots <- lapply(resamples, function(resample) {
    data <- list(
      Y = Y[resample, , drop = FALSE], X = X[resample, , drop = FALSE],
      O = O[resample, , drop = FALSE], w = w[resample]
    )
    args <- list(data = data, params = do.call(PLNmodels:::compute_PLN_starting_point, data), config = config_optim)
    optim_out <- do.call(private$optimizer$main, args)
    optim_out[c("B", "Omega", "monitoring")]
  })

  B_list <- lapply(boots, `[[`, "B")
  B_mean <- Reduce(`+`, B_list) / n_resamples
  B_var <- Reduce(`+`, lapply(B_list, function(b) (b - B_mean)^2)) / n_resamples
  dimnames(B_var) <- dimnames(private$B)
  attr(private$B, "variance_bootstrap") <- B_var
  attr(private$B, "vcov_bootstrap") <- private$compute_vcov_from_resamples(boots)
  Omega_list <- lapply(boots, `[[`, "Omega")
  Omega_mean <- Reduce(`+`, Omega_list) / n_resamples
  Omega_var <- Reduce(`+`, lapply(Omega_list, function(o) (o - Omega_mean)^2)) / n_resamples
  dimnames(Omega_var) <- dimnames(private$Omega)
  attr(private$Omega, "variance_bootstrap") <- Omega_var
  attr(private$B, "bootstrap_strata") <- as.integer(stratum_sizes)
  names(attr(private$B, "bootstrap_strata")) <- names(stratum_sizes)
  invisible(pln_fit)
}
