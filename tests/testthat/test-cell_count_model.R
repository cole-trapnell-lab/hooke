context('test-cell_count_model')


test_that('new_cell_count_model works', {

  # On Github Actions
  skip_if_not(identical(Sys.getenv("GITHUB_ACTIONS"), "true"))

  set.seed(2016)

})


test_that('new_cell_count_model works', {

  # Not on Github Actions
  skip_if(identical(Sys.getenv("GITHUB_ACTIONS"), "true"))

  set.seed(2016)

})


test_that('new_cell_count_model problems', {

  set.seed(2016)

})


test_that('select_model works', {

  # On Github Actions
  #  skip_if_not(identical(Sys.getenv("GITHUB_ACTIONS"), "true"))

  # Not on Github Actions
  skip_if(identical(Sys.getenv("GITHUB_ACTIONS"), "true"))

  set.seed(2016)

})


test_that('select_model works', {

  # On Github Actions
  skip_if_not(identical(Sys.getenv("GITHUB_ACTIONS"), "true"))

  # Not on Github Actions
  # skip_if(identical(Sys.getenv("GITHUB_ACTIONS"), "true"))

  set.seed(2016)

})


test_that('select_model problems', {

  # On Github Actions
  #  skip_if_not(identical(Sys.getenv("GITHUB_ACTIONS"), "true"))

  # Not on Github Actions
  #  skip_if(identical(Sys.getenv("GITHUB_ACTIONS"), "true"))

  set.seed(2016)

})



test_that("select_model honours models_to_update", {
  skip_if_not_installed("monocle3")
  ccm <- suppressWarnings(new_cell_count_model(small_ccs(),
    main_model_formula_str = "~ condition",
    vhat_method = "variational_var", num_threads = 1
  ))

  expect_error(select_model(ccm, models_to_update = "full"), "single PLN fit")

  # getModel() warns that the scaled penalty is off its grid and takes the closest
  sparse <- suppressWarnings(select_model(ccm, sparsity_factor = 10, models_to_update = "reduced"))
  expect_false(identical(sparse@best_reduced_model$penalty, ccm@best_reduced_model$penalty))
  expect_identical(sparse@best_full_model, ccm@best_full_model)

  both <- suppressWarnings(select_model(ccm, sparsity_factor = 10))
  expect_identical(both@best_reduced_model$penalty, sparse@best_reduced_model$penalty)
})
