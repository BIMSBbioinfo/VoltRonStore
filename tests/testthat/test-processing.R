# pre-processing methods of on-disk matrices, i.e. BPCells (IterableMatrix) and
# DelayedArray, HDF5Array and ZarrArray (Array) backed matrices.
# VoltRon defines the generics and the methods for in-memory matrices, so the
# in-memory result is used as the reference for each on-disk backend.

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

  # DelayedArray, HDF5Array and ZarrArray, with scrapper
  for (nm in c("DelayedArray", "HDF5Array", "ZarrArray", "ZarrSparseMatrix")) {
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

  # DelayedArray, HDF5Array and ZarrArray, with beachmat
  for (nm in c("DelayedArray", "HDF5Array", "ZarrArray", "ZarrSparseMatrix")) {
    expect_equal(
      getMaxCount(backends[[nm]], 3),
      expected,
      ignore_attr = TRUE,
      info = nm
    )
  }
})

test_that("getPCA for on-disk matrices", {
  # without the features without counts, they have no variance
  m <- .counts()[-(1:5), ]
  expected <- getPCA(t(m), dims = 5)

  # observations x features, as VoltRon gives them
  backends <- .backends(m)
  for (nm in c("DelayedArray", "HDF5Array", "ZarrArray", "ZarrSparseMatrix")) {
    pca <- getPCA(t(backends[[nm]]), dims = 5)
    expect_equal(colnames(pca), colnames(expected), info = nm)
    # the same components, up to their signs
    expect_equal(abs(cor(pca, expected))[cbind(1:5, 1:5)], rep(1, 5), info = nm)
  }
})

test_that("Zarr-backed matrices without beachmat.zarr say how to install it", {
  m <- .counts()
  backends <- .backends(m)
  local_mocked_bindings(.is_installed = function(pkg) pkg != "beachmat.zarr")

  for (nm in c("ZarrArray", "ZarrSparseMatrix")) {
    normdata <- LogNorm(backends[[nm]], colSums(m), 10000)
    expect_true(.is_zarr_backed(normdata), info = nm)
    expect_message(getVstData(backends[[nm]]), "beachmat.zarr.*r-universe")
  }
  expect_false(.is_zarr_backed(backends$HDF5Array))
  expect_no_message(getVstData(backends$HDF5Array), message = "beachmat.zarr")
})
