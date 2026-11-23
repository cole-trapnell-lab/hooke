#' Fit a PLNnetwork penalty path that survives a breakdown of its dense end
#'
#' `PLNmodels::PLNnetwork()` fits one model per penalty, from the largest penalty (sparsest network)
#' to the smallest, each starting from the previous one. Inside a model's fit, every outer iteration
#' calls `glassoFast::glassoFast()`; when that returns `NA`, PLNmodels leaves the loop silently. If
#' this happens on a model's FIRST iteration, the model never gets a precision matrix, and
#' `PLNnetwork()` then stops in its post-treatment with
#' "attempt to set 'colnames' on an object with less than two dimensions", after every penalty has
#' been fitted. With few samples and many cell types (a single-timepoint contrast: 15 embryos, 347
#' cell types) the small penalties are in that regime, and which iteration the `NA` lands on differs
#' from run to run, so the same fit crashes on some runs and not on others.
#'
#' This function runs the same three steps as `PLNmodels::PLNnetwork()` (build the family, fit the
#' models in order with the same warm starts, post-treatment), but stops the path at the first
#' model that has no precision matrix and drops that penalty and every smaller one, with a
#' warning. The models before it are fitted by the same calls in the same order as in
#' `PLNnetwork()`, so a path that does not break gives the same family.
#'
#' It needs three PLNmodels internals: the `PLNnetworkfamily` class, `extract_model()`, and the
#' family's private `params` / `penalties_weights` fields (to drop penalties). It stops with a
#' clear message if they are not what it expects.
#'
#' @param args list of arguments for `PLNmodels::PLNnetwork()`, as given to `do.call()`: the
#'   formula (or formula string), `data`, `control`, optionally `penalties`, `subset`, `weights`.
#' @param envir environment the model frame is evaluated in (as `parent.frame()` in `PLNnetwork()`).
#' @return list(family = the fitted `PLNnetworkfamily`, path = data frame with one row per penalty
#'   of the requested path: `penalty`, `status`, `iterations`, `loglik`, `n_edges`). `status` is
#'   `"converged"`, `"not_converged"` (stopped at `maxit_out`), `"glasso_na_exit"` (glasso returned
#'   `NA` after the first iteration: the model keeps the previous iteration's precision matrix and
#'   its covariance is `NA`), `"no_precision_matrix"` (the model the path stopped at; dropped) or
#'   `"not_fitted"` (smaller penalties, never fitted; dropped).
#' @noRd
fit_pln_network_path <- function(args, envir = parent.frame()) {
  family_class <- utils::getFromNamespace("PLNnetworkfamily", "PLNmodels")
  extract_model <- utils::getFromNamespace("extract_model", "PLNmodels")

  # The call PLNnetwork() sees when run through do.call(): argument values, matched to its formals.
  cl <- match.call(PLNmodels::PLNnetwork,
    as.call(c(list(quote(PLNmodels::PLNnetwork)), args)),
    expand.dots = FALSE
  )
  control <- if (is.null(args[["control"]])) PLNmodels::PLNnetwork_param() else args[["control"]]
  data_ <- extract_model(cl, envir)

  family <- family_class$new(args[["penalties"]], data_, control)
  n_models <- length(family$models)
  requested_penalties <- family$penalties

  # Networkfamily$optimize(), one penalty at a time, stopping at a model without a precision matrix
  stopped_at <- NA_integer_
  for (m in seq_len(n_models)) {
    family$models[[m]]$optimize(data_, control$config_optim)
    if (control$trace > 0) {
      message(sprintf(
        "\tpenalty %d of %d (%.4g): %d outer iteration(s)", m, n_models, requested_penalties[m],
        family$models[[m]]$optim_par$iterations
      ))
    }
    if (is.null(family$models[[m]]$model_par$Omega)) {
      stopped_at <- m
      break
    }
    if (m < n_models) {
      family$models[[m + 1]]$update(
        B = family$models[[m]]$model_par$B,
        M = family$models[[m]]$var_par$M,
        S = family$models[[m]]$var_par$S
      )
    }
  }

  path <- data.frame(
    penalty = requested_penalties, status = "not_fitted", iterations = NA_integer_,
    loglik = NA_real_, n_edges = NA_real_, stringsAsFactors = FALSE
  )
  last_fitted <- if (is.na(stopped_at)) n_models else stopped_at
  ftol_out <- control$config_optim$ftol_out
  for (m in seq_len(last_fitted)) {
    model <- family$models[[m]]
    monitoring <- model$optim_par
    path$iterations[m] <- monitoring$iterations
    if (is.null(model$model_par$Omega)) {
      path$status[m] <- "no_precision_matrix"
      next
    }
    path$loglik[m] <- model$loglik
    path$n_edges[m] <- model$n_edges
    path$status[m] <- if (anyNA(model$model_par$Sigma)) {
      "glasso_na_exit"
    } else if (!is.null(ftol_out) && monitoring$convergence[monitoring$iterations] >= ftol_out) {
      "not_converged"
    } else {
      "converged"
    }
  }

  if (!is.na(stopped_at)) {
    keep <- seq_len(stopped_at - 1L)
    if (length(keep) == 0L) {
      stop("PLNnetwork path: glasso returned NA on the first iteration of the largest penalty (",
        signif(requested_penalties[1], 4), "), so no model has a precision matrix.",
        call. = FALSE
      )
    }
    private <- family$.__enclos_env__$private
    if (!is.environment(private) || length(private$params) != n_models ||
      length(private$penalties_weights) != n_models) {
      stop("fit_pln_network_path: PLNmodels' network family no longer keeps its penalties in the ",
        "private fields `params` and `penalties_weights`; cannot drop the penalties that broke down.",
        call. = FALSE
      )
    }
    family$models <- family$models[keep]
    private$params <- private$params[keep]
    private$penalties_weights <- private$penalties_weights[keep]
    warning("PLNnetwork path stopped at penalty ", signif(requested_penalties[stopped_at], 4),
      " (", stopped_at, " of ", n_models, "): glasso returned NA on its first iteration, so it has no ",
      "precision matrix. That penalty and the ", n_models - stopped_at, " smaller one(s) were dropped; ",
      length(keep), " model(s) kept.",
      call. = FALSE
    )
  }

  family$postTreatment(control$config_post, control$config_optim)
  list(family = family, path = path)
}
