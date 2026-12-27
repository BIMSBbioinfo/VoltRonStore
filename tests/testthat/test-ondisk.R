# packages
skip_if_not_installed("VoltRonStore")

test_that("save/load single assay", {

  # get data
  data("xenium_data")
  counts <- as_dgc(vrData(xenium_data, norm = FALSE))

  for (name in names(ondisk)) {
    cfg <- ondisk[[name]]
    output <- tempfile("single_")
    xenium_data2 <- save_ondisk(xenium_data, cfg, output)
    expect_true(inherits(vrData(xenium_data2, norm = FALSE), matrix_class[[cfg$engine]]),
                info = name)

    # load, also after moving the directory
    moved <- tempfile("moved_")
    expect_true(file.rename(output, moved))
    xenium_data2 <- loadVoltRon(dir = moved)
    expect_equal(as_dgc(vrData(xenium_data2, norm = FALSE)), counts, info = name)
  }
})

test_that("save/load multiple assay", {

  # get data
  data("merged_object")

  for (name in names(ondisk)) {
    output <- tempfile("multiple_")
    merged_object2 <- save_ondisk(merged_object, ondisk[[name]], output)
    merged_object2 <- loadVoltRon(dir = output)
    expect_equal(vrAssayNames(merged_object2, assay = "all"),
                 vrAssayNames(merged_object, assay = "all"),
                 info = name)
  }
})

test_that("double write and merging", {

  # get data
  data("xenium_data")
  xenium_data2 <- xenium_data
  xenium_data2$Sample <- "XeniumR2"
  n <- ncol(vrData(xenium_data)) * 2

  for (name in names(ondisk)) {
    cfg <- ondisk[[name]]

    # merged in memory
    merged <- save_ondisk(merge(xenium_data, xenium_data2, verbose = FALSE), cfg)
    expect_equal(ncol(vrData(merged)), n, info = name)

    # merged on disk, written to one file
    merged <- merge(save_ondisk(xenium_data, cfg),
                    save_ondisk(xenium_data2, cfg),
                    verbose = FALSE)
    output <- tempfile("merged_")
    merged <- save_ondisk(merged, cfg, output)
    expect_equal(ncol(vrData(merged)), n, info = name)
    expect_equal(ncol(vrData(loadVoltRon(dir = output))), n, info = name)

    # merged on disk with memory
    # TODO: vrData() of the merged object fails, merge_data() of VoltRon
    # cannot cbind on-disk and in-memory matrices
    merged <- merge(save_ondisk(xenium_data, cfg), xenium_data2, verbose = FALSE)
    expect_equal(length(vrSpatialPoints(merged)), n, info = name)
  }
})

test_that("subsetting", {

  # get data
  data("xenium_data")

  for (name in names(ondisk)) {
    xenium_data2 <- save_ondisk(xenium_data, ondisk[[name]])

    # by spatialpoints
    spatpoints <- vrSpatialPoints(xenium_data2)[1:30]
    xenium_data2_subset <- subset(xenium_data2, spatialpoints = spatpoints)
    expect_equal(vrSpatialPoints(xenium_data2_subset), spatpoints, info = name)

    # visualize
    vrSpatialPlot(xenium_data2_subset)
    vrSpatialFeaturePlot(xenium_data2_subset, features = "KRT15")

    # by image
    xenium_data2_subset <- subset(xenium_data2, image = "290x202+98+17")
    expect_equal(length(vrSpatialPoints(xenium_data2_subset)), 392, info = name)
    expect_contains(is(vrImages(xenium_data2_subset)), "magick-image")
    expect_equal(is(vrImages(xenium_data2_subset, as.raster = TRUE)), "ImageArray",
                 info = name)

    # visualize
    vrSpatialPlot(xenium_data2_subset)
    vrSpatialFeaturePlot(xenium_data2_subset, features = "KRT15")
  }
})

test_that("metadata", {

  # get data
  data("xenium_data")

  for (name in inplace) {
    cfg <- ondisk[[name]]
    output <- tempfile("metadata_")
    xenium_data2 <- save_ondisk(xenium_data, cfg, output)

    # add column to metadata
    xenium_data2$new_column <- vrSpatialPoints(xenium_data2)

    # save updated metadata
    xenium_data2 <- saveVoltRon(xenium_data2, verbose = FALSE)
    expect_ondisk_column(xenium_data2, "new_column", cfg, name)

    # load after update
    xenium_data2 <- loadVoltRon(output)
    expect_ondisk_column(xenium_data2, "new_column", cfg, name)
    expect_equal(xenium_data2$new_column, vrSpatialPoints(xenium_data2), info = name)
  }
})

test_that("normalization", {

  # get data
  data("xenium_data")
  normdata <- as_dgc(vrData(normalizeData(xenium_data), norm = TRUE))

  results <- lapply(ondisk, function(cfg) {
    as_dgc(vrData(normalizeData(save_ondisk(xenium_data, cfg)), norm = TRUE))
  })

  # BPCells gives the in-memory result, HDF5 and Zarr agree for each engine
  # TODO: DelayedArray gives NaN for cells without counts (20665_Assay1),
  # in-memory and BPCells give 0
  expect_equal(results[["HDF5 with BPCells"]], normdata)
  expect_formats_agree(results)
})

test_that("feature selection", {

  # get data
  data("visium_data")

  features <- lapply(ondisk, function(cfg) {
    vrFeatureData(getFeatures(save_ondisk(visium_data, cfg), n = 3000))
  })

  # HDF5 and Zarr agree for each engine
  # TODO: for now it looks like bpcells and delayedarray feature selection
  # results are not the same (but i think slightly equal)
  expect_formats_agree(features)
})

test_that("embeddings", {

  # get data
  data("xenium_data")

  # TODO:
  # remove 20665_Assay1 since it causes BPCells::svds to fail,
  # existing nans after scaling
  spatialpoints <- vrSpatialPoints(xenium_data)
  spatialpoints <- spatialpoints[!spatialpoints %in% "20665_Assay1"]
  xenium_data <- subset(xenium_data, spatialpoints = spatialpoints)

  for (name in names(ondisk)) {
    xenium_data2 <- save_ondisk(xenium_data, ondisk[[name]])
    xenium_data2 <- getPCA(xenium_data2,
                           features = vrFeatures(xenium_data2),
                           pca.key = "pca_key")

    # check embeddings
    emb <- vrEmbeddings(xenium_data2, type = "pca_key")
    expect_true(all(dim(emb) > 1), info = name)
    expect_true(
      all(vrEmbeddingNames(xenium_data2) == c("pca", "umap", "pca_key")),
      info = name)
  }
})

test_that("visualization", {

  # get data
  data("visium_data")
  data("merged_object")

  for (name in names(ondisk)) {

    # check spatial plots
    visium_data2 <- save_ondisk(visium_data, ondisk[[name]])
    vrSpatialPlot(visium_data2, group.by = "Sample")
    vrSpatialFeaturePlot(visium_data2, features = "Count")

    # check multilayer spatial plots
    merged_object2 <- save_ondisk(merged_object, ondisk[[name]])
    vrSpatialPlot(merged_object2, plot.segments = FALSE, n.tile = 100) |>
      addSpatialLayer(merged_object2, assay = "Assay3", group.by = "Sample", alpha = 0.4, colors = list(Block = "blue"))
    vrSpatialPlot(merged_object2, plot.segments = TRUE, n.tile = 100) |>
      addSpatialLayer(merged_object2, assay = "Assay3", group.by = "Sample", alpha = 0.4, colors = list(Block = "blue"))
    vrSpatialPlot(merged_object2, assay = "Assay2", group.by = "gene", alpha = 1, colors = list(KRT15 = "blue", KRT14 = "green"), n.tile = 100) |>
      addSpatialLayer(merged_object2, assay = "Assay3", group.by = "Sample", alpha = 0.4, colors = list(Block = "blue"))
  }

  expect_equal(1,1L)
})

test_that("neighbors", {

  # get data
  data("xenium_data")

  for (name in names(ondisk)) {
    cfg <- ondisk[[name]]
    output <- tempfile("neighbors_")
    xenium_data2 <- save_ondisk(xenium_data, cfg, output)

    # spatial neighbors, delaunay
    xenium_data2 <- getSpatialNeighbors(xenium_data2, method = "delaunay")
    graphs <- vrGraph(xenium_data2, graph.type = "delaunay")
    expect_true(inherits(graphs,"igraph"), info = name)
    expect_true(length(igraph::E(graphs)) > 0, info = name)

    # profile neighbors, kNN
    xenium_data2 <- getProfileNeighbors(xenium_data2, method = "kNN", k = 10, data.type = "pca")
    graphs <- vrGraph(xenium_data2, graph.type = "kNN")
    expect_true(inherits(graphs,"igraph"), info = name)
    expect_true(length(igraph::E(graphs)) > 0, info = name)
    xenium_data2 <- getClusters(xenium_data2, graph = "kNN", label = "cluster_knn")
    expect_true(is.numeric(unique(xenium_data2$cluster_knn)), info = name)

    # update metadata, and load after update
    if (name %in% inplace) {
      clusters <- xenium_data2$cluster_knn
      xenium_data2 <- saveVoltRon(xenium_data2, verbose = FALSE)
      expect_ondisk_column(xenium_data2, "cluster_knn", cfg, name)
      xenium_data2 <- loadVoltRon(output)
      expect_ondisk_column(xenium_data2, "cluster_knn", cfg, name)
      expect_equal(xenium_data2$cluster_knn, clusters, info = name)
    }
  }
})

test_that("without BPCellsZarr, Zarr stores are written with DelayedArray", {

  # get data
  data("xenium_data")

  local_mocked_bindings(.bpcellszarr_available = function() FALSE)
  expect_message(
    xenium_data2 <- save_ondisk(xenium_data,
                                list(format = "ZarrVoltRon", engine = "BPCells")),
    "needs BPCellsZarr.*r-universe"
  )
  expect_true(inherits(vrData(xenium_data2, norm = FALSE), "DelayedArray"))
})

test_that("loading BPCells matrices of Zarr stores without BPCellsZarr says so", {
  skip_if(is.null(ondisk[["Zarr with BPCells"]]))

  # get data
  data("xenium_data")

  output <- tempfile("missing_")
  save_ondisk(xenium_data, ondisk[["Zarr with BPCells"]], output)
  rds_path <- file.path(output, "se.rds")
  expect_contains(.class_packages(readRDS(rds_path)), "BPCellsZarr")

  local_mocked_bindings(.is_installed = function(pkg) pkg != "BPCellsZarr")
  expect_error(.stop_if_missing_packages(rds_path), "needs BPCellsZarr.*r-universe")
})
