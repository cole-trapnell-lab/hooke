# fit_pln_network_path(): the reduced model's PLNnetwork path, surviving a glasso breakdown.

network_path_args <- function(n = 10, p = 12, n_penalties = 6, seed = 1) {
  set.seed(seed)
  mu <- matrix(rnorm(p, 1.5, 1), n, p, byrow = TRUE) + matrix(rnorm(n * p, 0, 0.6), n, p)
  Y <- matrix(rpois(n * p, exp(mu)), n, p, dimnames = list(paste0("e", seq_len(n)), paste0("ct", seq_len(p))))
  pln_data <- PLNmodels::prepare_data(Y, data.frame(row.names = rownames(Y), g = rep(1, n)), offset = "none")
  pln_data$Offset <- rowSums(Y) / mean(rowSums(Y))
  list("Abundance ~ 1 + offset(log(Offset))",
    data = pln_data,
    control = PLNmodels::PLNnetwork_param(
      backend = "nlopt", trace = 0, n_penalties = n_penalties, min_ratio = 0.01,
      config_post = list(jackknife = FALSE, bootstrap = FALSE, variational_var = FALSE, sandwich_var = FALSE, rsquared = FALSE),
      config_optim = list(algorithm = "CCSAQ", maxeval = 10000, ftol_rel = 1e-6, xtol_rel = 1e-6, ftol_out = 1e-6,
                          maxit_out = 50, ftol_abs = 0, xtol_abs = 0, maxtime = -1)
    )
  )
}

# glassoFast that returns NA once the penalty matrix is smaller than `below` (as the real one does,
# erratically, for small penalties when there are far fewer samples than cell types)
glasso_breaking_below <- function(below) {
  real_glasso <- glassoFast::glassoFast
  function(S, rho, ...) {
    out <- real_glasso(S, rho, ...)
    if (max(rho) < below) out$wi[] <- NA_real_
    out
  }
}

test_that("a path that does not break down is the family PLNnetwork() gives", {
  args <- network_path_args()
  ref <- do.call(PLNmodels::PLNnetwork, args)
  fit <- fit_pln_network_path(args)
  expect_identical(fit$family$penalties, ref$penalties)
  expect_equal(length(fit$family$models), length(ref$models))
  for (m in seq_along(ref$models)) {
    expect_identical(fit$family$models[[m]]$loglik, ref$models[[m]]$loglik)
    expect_identical(as.matrix(fit$family$models[[m]]$model_par$Omega), as.matrix(ref$models[[m]]$model_par$Omega))
    expect_identical(fit$family$models[[m]]$model_par$B, ref$models[[m]]$model_par$B)
  }
  expect_identical(fit$family$criteria, ref$criteria)
  expect_equal(fit$path$penalty, ref$penalties)
  expect_true(all(fit$path$status %in% c("converged", "not_converged")))
  expect_true(all(fit$path$kept))
  expect_equal(fit$path$n_edges, vapply(ref$models, function(m) m$n_edges, numeric(1)))
})

test_that("a penalty glasso cannot solve ends the path instead of the fit", {
  args <- network_path_args()
  penalties <- do.call(PLNmodels::PLNnetwork, args)$penalties
  # break at the 4th of 6 penalties
  testthat::local_mocked_bindings(glassoFast = glasso_breaking_below(mean(penalties[3:4])), .package = "glassoFast")

  # PLNmodels::PLNnetwork() fits every penalty and then fails in its post-treatment
  expect_error(do.call(PLNmodels::PLNnetwork, args), "less than two dimensions")

  expect_warning(fit <- fit_pln_network_path(args), "stopped at penalty")
  expect_equal(length(fit$family$models), 3)
  expect_equal(fit$family$penalties, penalties[1:3])
  expect_equal(nrow(fit$family$criteria), 3)
  expect_equal(fit$path$penalty, penalties)
  expect_equal(fit$path$status[4:6], c("no_precision_matrix", "not_fitted", "not_fitted"))
  expect_equal(fit$path$kept, c(TRUE, TRUE, TRUE, FALSE, FALSE, FALSE))
  expect_true(all(fit$path$status[1:3] %in% c("converged", "not_converged")))
  # the kept models are usable: named precision matrices, model selection works
  best <- PLNmodels::getBestModel(fit$family, "EBIC")
  expect_true(best$penalty %in% penalties[1:3])
  expect_identical(colnames(best$model_par$Omega), paste0("ct", 1:12))
  expect_warning(closest <- PLNmodels::getModel(fit$family, var = penalties[6]), "closest value")
  expect_equal(closest$penalty, penalties[3])
})

# glassoFast that returns NA from the SECOND call onward for penalties below `below`: the model keeps
# its first iteration's precision matrix and gets an NA covariance (PLNmodels' silent mid-fit exit)
glasso_breaking_later_below <- function(below) {
  real_glasso <- glassoFast::glassoFast
  seen <- new.env()
  function(S, rho, ...) {
    out <- real_glasso(S, rho, ...)
    key <- format(max(rho), digits = 12)
    if (max(rho) < below) {
      if (isTRUE(seen[[key]])) {
        out$wi[] <- NA_real_
        out$w[] <- NA_real_
      }
      seen[[key]] <- TRUE
    }
    out
  }
}

test_that("a penalty that breaks down partway ends the path, so EBIC never sees it", {
  args <- network_path_args()
  penalties <- do.call(PLNmodels::PLNnetwork, args)$penalties
  below <- mean(penalties[3:4])

  # PLNmodels::PLNnetwork() fits through it without an error and keeps the broken models
  ref <- testthat::with_mocked_bindings(do.call(PLNmodels::PLNnetwork, args),
    glassoFast = glasso_breaking_later_below(below), .package = "glassoFast"
  )
  expect_equal(length(ref$models), 6)
  expect_true(anyNA(ref$models[[4]]$model_par$Sigma))

  # (a fresh mock: each one remembers which penalties it has seen)
  expect_warning(
    fit <- testthat::with_mocked_bindings(fit_pln_network_path(args),
      glassoFast = glasso_breaking_later_below(below), .package = "glassoFast"
    ),
    "partway through its fit"
  )
  expect_equal(length(fit$family$models), 3)
  expect_equal(fit$family$penalties, penalties[1:3])
  expect_equal(fit$path$status[4:6], c("glasso_na_exit", "not_fitted", "not_fitted"))
  expect_equal(fit$path$kept, c(TRUE, TRUE, TRUE, FALSE, FALSE, FALSE))
  for (m in 1:3) expect_false(anyNA(fit$family$models[[m]]$model_par$Sigma))
  best <- PLNmodels::getBestModel(fit$family, "EBIC")
  expect_true(best$penalty %in% penalties[1:3])
})

test_that("a breakdown at the largest penalty is an error that says so", {
  args <- network_path_args()
  testthat::local_mocked_bindings(glassoFast = glasso_breaking_below(Inf), .package = "glassoFast")
  expect_error(fit_pln_network_path(args), "no model in the path is intact")
})
