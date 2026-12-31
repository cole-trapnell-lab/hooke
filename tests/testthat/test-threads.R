os_threads <- function() length(list.files("/proc/self/task"))

test_that("set_blas_threads() starts the number of threads asked for, not 64", {
  skip_if_not(uses_flexiblas(), "R's BLAS is not FlexiBLAS")
  old <- get_blas_threads()
  on.exit(set_blas_threads(old))
  skip_if(old > 8, "BLAS already has a large thread pool")
  for (n in c(1, 2, 4)) {
    set_blas_threads(n)
    expect_equal(get_blas_threads(), n)
  }
  if (dir.exists("/proc/self/task")) expect_lt(os_threads(), 64)
})

test_that("a fit leaves the thread counts as they were", {
  skip_if_not(uses_flexiblas(), "R's BLAS is not FlexiBLAS")
  old <- c(get_blas_threads(), RhpcBLASctl::omp_get_max_threads())
  on.exit({ set_blas_threads(old[1]); RhpcBLASctl::omp_set_num_threads(old[2]) })
  set_blas_threads(3)
  RhpcBLASctl::omp_set_num_threads(1)
  capture.output(suppressMessages(suppressWarnings(new_cell_count_model(small_ccs(), "~ 1", num_threads = 2))))
  expect_equal(get_blas_threads(), 3)
  expect_equal(RhpcBLASctl::omp_get_max_threads(), 1)
})
