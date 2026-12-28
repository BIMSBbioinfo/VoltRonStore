# helpers of the on-disk tests

# the on-disk formats and engines of feature x observation matrices, the tests
# run for each, BPCells matrices in Zarr stores need BPCellsZarr
ondisk <- list(
  "HDF5 with BPCells" = list(format = "HDF5VoltRon", engine = "BPCells"),
  "HDF5 with DelayedArray" = list(format = "HDF5VoltRon", engine = "DelayedArray"),
  "Zarr with BPCells" = list(format = "ZarrVoltRon", engine = "BPCells"),
  "Zarr with DelayedArray" = list(format = "ZarrVoltRon", engine = "DelayedArray")
)
if (!.bpcellszarr_available()) {
  ondisk[["Zarr with BPCells"]] <- NULL
}
matrix_class <- c(BPCells = "IterableMatrix", DelayedArray = "DelayedArray")
column_class <- c(HDF5VoltRon = "HDF5ColumnVector", ZarrVoltRon = "ZarrColumnVector")

# TODO: saving Zarr stores in place, i.e. without 'output', is not supported
# yet, each of their arrays is a separate path
inplace <- names(ondisk)[vapply(ondisk, \(cfg) cfg$format == "HDF5VoltRon", logical(1))]

# save an object on disk, in a new directory by default
save_ondisk <- function(object, cfg, output = tempfile("voltron_")) {
  saveVoltRon(object,
              output = output,
              format = cfg$format,
              replace = TRUE,
              verbose = FALSE,
              feature.vs.obs.engine = cfg$engine)
}

as_dgc <- function(x) as(x, "dgCMatrix")

# is a metadata column on disk
expect_ondisk_column <- function(object, column, cfg, name) {
  expect_true(is(Metadata(object)@listData[[column]], column_class[[cfg$format]]),
              info = name)
}

# HDF5 and Zarr give the same results for each engine
expect_formats_agree <- function(results) {
  for (engine in names(matrix_class)) {
    zarr <- results[[paste("Zarr with", engine)]]
    if (!is.null(zarr)) {
      expect_equal(zarr, results[[paste("HDF5 with", engine)]], info = engine)
    }
  }
}
