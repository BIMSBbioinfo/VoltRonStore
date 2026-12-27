# pre-processing methods of on-disk matrices, i.e. BPCells (IterableMatrix) and
# DelayedArray, HDF5Array and ZarrArray (Array) backed matrices.
# VoltRon defines the generics and the methods for in-memory matrices, so the
# in-memory result is used as the reference for each on-disk backend.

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

test_that("methods are defined by VoltRonStore for on-disk matrices", {
  for (gen in c("LogNorm", "getDivideSweep", "getVstData", "getMaxCount")) {
    for (cls in c("IterableMatrix", "Array")) {
      method <- selectMethod(gen, cls)
      expect_identical(
        environmentName(environment(method@.Data)),
        "VoltRonStore",
        info = paste(gen, cls)
      )
    }
  }
})

test_that("LogNorm for on-disk matrices", {
  m <- .counts()
  depth <- colSums(m)
  expected <- LogNorm(m, depth, 10000)

  backends <- .backends(m)
  for (nm in names(backends)) {
    normdata <- LogNorm(backends[[nm]], depth, 10000)
    expect_equal(.as_dense(normdata), expected, ignore_attr = TRUE, info = nm)
  }

  # the result stays on-disk (lazy)
  expect_s4_class(LogNorm(backends$BPCells, depth, 10000), "IterableMatrix")
  expect_s4_class(LogNorm(backends$HDF5Array, depth, 10000), "DelayedArray")
  expect_s4_class(LogNorm(backends$ZarrArray, depth, 10000), "DelayedArray")
})

test_that("getDivideSweep for on-disk matrices", {
  m <- .counts()
  divisor <- colSums(m) / exp(mean(log(colSums(m))))
  expected <- getDivideSweep(m, divisor)

  backends <- .backends(m)
  for (nm in names(backends)) {
    divided <- getDivideSweep(backends[[nm]], divisor)
    expect_equal(.as_dense(divided), expected, ignore_attr = TRUE, info = nm)
  }
})

test_that("getVstData for on-disk matrices", {
  m <- .counts()
  expected <- getVstData(m)
  expect_named(expected, c("mean", "var"))

  backends <- .backends(m)
  # BPCells
  vst <- getVstData(backends$BPCells)
  expect_named(vst, c("mean", "var"))
  expect_equal(vst, expected, ignore_attr = TRUE)

  # DelayedArray, HDF5Array and ZarrArray
  .skip_if_no_delayedmatrixstats()
  for (nm in c("DelayedArray", "HDF5Array", "ZarrArray")) {
    vst <- getVstData(backends[[nm]])
    expect_named(vst, c("mean", "var"))
    expect_equal(vst, expected, ignore_attr = TRUE, info = nm)
  }
})

test_that("getMaxCount for on-disk matrices", {
  m <- .counts()
  expected <- getMaxCount(m, 3)
  expect_true(length(expected) > 0 && length(expected) < nrow(m))
  expect_false(any(1:5 %in% expected))

  backends <- .backends(m)
  # BPCells
  expect_equal(getMaxCount(backends$BPCells, 3), expected, ignore_attr = TRUE)

  # DelayedArray, HDF5Array and ZarrArray
  .skip_if_no_delayedmatrixstats()
  for (nm in c("DelayedArray", "HDF5Array", "ZarrArray")) {
    expect_equal(
      getMaxCount(backends[[nm]], 3),
      expected,
      ignore_attr = TRUE,
      info = nm
    )
  }
})
