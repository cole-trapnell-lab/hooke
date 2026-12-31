# The number of threads the linear algebra library (BLAS) uses.
#
# When R's BLAS is FlexiBLAS, use its own functions: there RhpcBLASctl::blas_set_num_threads(n) starts 64 threads
# whatever n is (R 4.4.1, FlexiBLAS 3.4.4, OpenBLAS 0.3.20). On a job with 4 cores they compete with each other, and a
# fit that takes minutes can take hours.

uses_flexiblas <- function() {
  requireNamespace("flexiblas", quietly = TRUE) && isTRUE(flexiblas::flexiblas_avail())
}

get_blas_threads <- function() {
  if (uses_flexiblas()) flexiblas::flexiblas_get_num_threads() else RhpcBLASctl::blas_get_num_procs()
}

set_blas_threads <- function(n) {
  if (uses_flexiblas()) flexiblas::flexiblas_set_num_threads(as.integer(n)) else RhpcBLASctl::blas_set_num_threads(n)
  invisible(n)
}
