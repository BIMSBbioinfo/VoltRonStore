# helpers of the pre-processing tests

.counts <- function() {
  set.seed(1)
  m <- matrix(
    rpois(200 * 30, 2),
    nrow = 200,
    ncol = 30,
    dimnames = list(paste0("gene", seq_len(200)), paste0("cell", seq_len(30)))
  )
  m[1:5, ] <- 0 # features without counts
  m
}

# one matrix of each on-disk class, all holding the same counts
.backends <- function(m) {
  list(
    BPCells = as(as(m, "dgCMatrix"), "IterableMatrix"),
    DelayedArray = DelayedArray::DelayedArray(m),
    HDF5Array = HDF5Array::writeHDF5Array(m, tempfile(fileext = ".h5"), "counts"),
    ZarrArray = ZarrArray::writeZarrArray(
      DelayedArray::DelayedArray(m),
      zarr_path = tempfile(fileext = ".zarr"),
      chunkdim = c(50, 30)
    ),
    ZarrSparseMatrix = ZarrArray::writeZarrSparseMatrix(
      m,
      zarr_store = tempfile(fileext = ".zarr"),
      group = "counts",
      sparse.layout = "csc",
      verbose = FALSE
    )
  )
}

.as_dense <- function(x) {
  if (inherits(x, "IterableMatrix")) {
    x <- as(x, "dgCMatrix")
  }
  as.matrix(x)
}

# DelayedMatrixStats might not be loadable (e.g. out of sync with
# DelayedArray in Bioconductor devel)
.skip_if_no_delayedmatrixstats <- function() {
  testthat::skip_if_not(
    requireNamespace("DelayedMatrixStats", quietly = TRUE),
    "DelayedMatrixStats cannot be loaded"
  )
}
