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

test_that("saveVoltRon infers the format of a disk-backed object when 'format' is omitted", {

  # get data
  data("xenium_data")
  xenium_data2 <- xenium_data
  xenium_data2$Sample <- "XeniumR2"
  output_zarr <- tempfile("fix_format_zarr_")
  output_h5_2 <- tempfile("fix_format_h5_2_")
  output_zarr_2 <- tempfile("fix_format_zarr_2_")

  xenium_zarr <- saveVoltRon(xenium_data,
                             output = output_zarr,
                             format = "ZarrVoltRon",
                             replace = TRUE,
                             verbose = FALSE)

  # one zarr store (paths are assays.zarr and the arrays inside of it)
  new_zarr <- tempfile("fix_format_new_zarr_")
  xenium_zarr_new <- saveVoltRon(xenium_zarr, output = new_zarr, verbose = FALSE)
  expect_true(dir.exists(file.path(new_zarr, "assays.zarr")))
  expect_false(file.exists(file.path(new_zarr, "assays.h5")))
  expect_equal(ncol(vrData(loadVoltRon(dir = new_zarr))), ncol(vrData(xenium_data)))

  # merged objects, several paths
  xenium_disk_h5 <- saveVoltRon(xenium_data,
                                output = tempfile("fix_format_h5_"),
                                format = "HDF5VoltRon",
                                replace = TRUE,
                                verbose = FALSE)
  xenium_disk_h5_2 <- saveVoltRon(xenium_data2,
                                  output = output_h5_2,
                                  format = "HDF5VoltRon",
                                  replace = TRUE,
                                  verbose = FALSE)
  new_h5 <- tempfile("fix_format_new_h5_")
  saveVoltRon(merge(xenium_disk_h5, xenium_disk_h5_2, verbose = FALSE),
              output = new_h5,
              verbose = FALSE)
  expect_true(file.exists(file.path(new_h5, "assays.h5")))
  expect_false(dir.exists(file.path(new_h5, "assays.zarr")))

  # mixed formats cannot be inferred
  xenium_zarr_2 <- saveVoltRon(xenium_data2,
                               output = output_zarr_2,
                               format = "ZarrVoltRon",
                               replace = TRUE,
                               verbose = FALSE)
  xenium_mixed <- merge(xenium_disk_h5, xenium_zarr_2, verbose = FALSE)
  expect_error(
    saveVoltRon(xenium_mixed, output = tempfile("fix_format_mixed_"), verbose = FALSE),
    "different formats"
  )

  # an unknown format is refused before anything is written
  expect_error(
    saveVoltRon(xenium_zarr, output = tempfile("fix_format_bad_"), format = "foo", verbose = FALSE),
    "should be one of"
  )

  # in-memory objects without a format are still saved as rds only
  output_rds <- tempfile("fix_format_rds_")
  suppressMessages(saveVoltRon(xenium_data, output = output_rds, verbose = FALSE))
  expect_true(file.exists(paste0(output_rds, "_se.rds")))

  # remove files
  unlink(c(output_zarr, new_zarr, new_h5, output_h5_2, output_zarr_2,
           paste0(output_rds, "_se.rds")), recursive = TRUE)
})
