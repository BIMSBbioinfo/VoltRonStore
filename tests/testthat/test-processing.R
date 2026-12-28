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
