# regression tests for bugs found in the on-disk writers/readers

test_that("re-saving a disk-backed object does not recreate the existing h5 file", {

  # get data
  data("xenium_data")
  output_h5 <- tempfile("fix_h5_")

  xenium_disk <- saveVoltRon(xenium_data,
                             output = output_h5,
                             format = "HDF5VoltRon",
                             replace = TRUE,
                             verbose = FALSE)

  # save again to the existing paths
  msgs <- character()
  withCallingHandlers(
    saveVoltRon(xenium_disk, verbose = FALSE),
    message = function(m) {
      msgs <<- c(msgs, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  expect_false(any(grepl("^file '.*assays.h5' already exists", msgs)))

  # remove files
  unlink(output_h5, recursive = TRUE)
})

test_that("shortening links of merged (matrix_list) BPCells matrices", {

  # get data
  data("xenium_data")
  output_1 <- tempfile("fix_merge1_")
  output_2 <- tempfile("fix_merge2_")

  xenium_disk_1 <- saveVoltRon(xenium_data,
                               output = output_1,
                               format = "HDF5VoltRon",
                               replace = TRUE,
                               verbose = FALSE)
  xenium_data2 <- xenium_data
  xenium_data2$Sample <- "XeniumR2"
  xenium_disk_2 <- saveVoltRon(xenium_data2,
                               output = output_2,
                               format = "HDF5VoltRon",
                               replace = TRUE,
                               verbose = FALSE)
  xenium_merged <- merge(xenium_disk_1, xenium_disk_2, verbose = FALSE)

  # paths of merged matrices are shortened to file names
  mat <- vrData(xenium_merged, norm = FALSE)
  expect_equal(length(getIterableMatrixPath(mat)), 2)
  mat_short <- .shorten_assay_links_bpcells(mat)
  expect_equal(getIterableMatrixPath(mat_short),
               basename(getIterableMatrixPath(mat)))

  # remove files
  unlink(output_1, recursive = TRUE)
  unlink(output_2, recursive = TRUE)
})

test_that("saveVoltRon does not replace the directory an object is backed by", {

  # get data
  data("xenium_data")
  output_h5 <- tempfile("fix_replace_h5_")
  output_zarr <- tempfile("fix_replace_zarr_")

  # HDF5
  xenium_disk <- saveVoltRon(xenium_data,
                             output = output_h5,
                             format = "HDF5VoltRon",
                             replace = TRUE,
                             verbose = FALSE)
  expect_error(
    saveVoltRon(xenium_disk,
                output = output_h5,
                format = "HDF5VoltRon",
                replace = TRUE,
                verbose = FALSE),
    "backed by"
  )
  expect_true(file.exists(file.path(output_h5, "assays.h5")))
  xenium_loaded <- loadVoltRon(dir = output_h5)
  expect_equal(ncol(vrData(xenium_loaded)), ncol(vrData(xenium_data)))

  # Zarr
  xenium_disk_zarr <- saveVoltRon(xenium_data,
                                  output = output_zarr,
                                  format = "ZarrVoltRon",
                                  replace = TRUE,
                                  verbose = FALSE)
  expect_error(
    saveVoltRon(xenium_disk_zarr,
                output = output_zarr,
                format = "ZarrVoltRon",
                replace = TRUE,
                verbose = FALSE),
    "backed by"
  )
  xenium_loaded <- loadVoltRon(dir = output_zarr)
  expect_equal(ncol(vrData(xenium_loaded)), ncol(vrData(xenium_data)))

  # merged objects force 'replace', one of the source directories as output
  output_2 <- tempfile("fix_replace_2_")
  xenium_data2 <- xenium_data
  xenium_data2$Sample <- "XeniumR2"
  xenium_disk_2 <- saveVoltRon(xenium_data2,
                               output = output_2,
                               format = "HDF5VoltRon",
                               replace = TRUE,
                               verbose = FALSE)
  xenium_merged <- merge(xenium_disk, xenium_disk_2, verbose = FALSE)
  expect_error(
    saveVoltRon(xenium_merged,
                output = output_2,
                format = "HDF5VoltRon",
                verbose = FALSE),
    "backed by"
  )
  expect_true(file.exists(file.path(output_2, "assays.h5")))

  # a different directory still works
  output_3 <- tempfile("fix_replace_3_")
  xenium_merged_disk <- saveVoltRon(xenium_merged,
                                    output = output_3,
                                    format = "HDF5VoltRon",
                                    verbose = FALSE)
  expect_equal(ncol(vrData(xenium_merged_disk)), ncol(vrData(xenium_data)) * 2)

  # remove files
  unlink(output_h5, recursive = TRUE)
  unlink(output_zarr, recursive = TRUE)
  unlink(output_2, recursive = TRUE)
  unlink(output_3, recursive = TRUE)
})
