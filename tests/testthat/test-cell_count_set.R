context('test-cell_count_set')


test_that('new_cell_count_set works', {

  set.seed(2016)

})


test_that('new_cell_count_set problems', {

  set.seed(2016)

})



test_that("user-supplied size_factors become the model offset", {
  skip_if_not_installed("monocle3")
  default_ccs <- small_ccs()
  user_sf <- setNames(seq(0.5, 1.6, length.out = 12), colnames(default_ccs))
  # extra names are dropped; order need not match
  user_sf_shuffled <- c(rev(user_sf), extra_sample = 3)

  ccs <- small_ccs(size_factors = user_sf_shuffled)

  expect_equal(unname(monocle3::size_factors(ccs)), unname(user_sf[colnames(ccs)]))
  expect_false(isTRUE(all.equal(
    unname(monocle3::size_factors(ccs)),
    unname(monocle3::size_factors(default_ccs))
  )))
  expect_error(small_ccs(size_factors = user_sf[-1]), "size factor names")
})
