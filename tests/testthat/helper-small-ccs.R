# A small simulated cell_count_set: 4 cell types, 12 samples (6 ctrl, 6 ko),
# with a fake UMAP so new_cell_count_model() can build its penalty matrix.
small_ccs <- function(seed = 1, ...) {
  set.seed(seed)
  cell_types <- paste0("type_", 1:4)
  samples <- sprintf("s%02d", 1:12)
  condition <- rep(c("ctrl", "ko"), each = 6)
  rows <- lapply(seq_along(samples), function(i) {
    lambda <- c(60, 40, 30, 20) * if (condition[i] == "ko") c(1, 1, 0.3, 1) else 1
    n <- rpois(4, lambda)
    data.frame(
      sample = samples[i], condition = condition[i],
      cell_type = rep(cell_types, n)
    )
  })
  cell_df <- do.call(rbind, rows)
  row.names(cell_df) <- paste0("cell", seq_len(nrow(cell_df)))

  expr <- Matrix::Matrix(
    rpois(5 * nrow(cell_df), 2), nrow = 5, sparse = TRUE,
    dimnames = list(paste0("g", 1:5), row.names(cell_df))
  )
  cds <- monocle3::new_cell_data_set(expr,
    cell_metadata = cell_df,
    gene_metadata = data.frame(gene_short_name = row.names(expr), row.names = row.names(expr))
  )
  centre <- match(cell_df$cell_type, cell_types)
  umap <- cbind(centre * 5 + rnorm(nrow(cell_df)), centre * 3 + rnorm(nrow(cell_df)))
  row.names(umap) <- row.names(cell_df)
  SingleCellExperiment::reducedDims(cds)[["UMAP"]] <- umap

  # new_cell_count_set() warns about gene_short_name and tidyselect internally
  suppressWarnings(new_cell_count_set(cds, sample_group = "sample", cell_group = "cell_type", ...))
}
