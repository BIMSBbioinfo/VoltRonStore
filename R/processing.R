####
# Normalization ####
####

#' @importFrom VoltRon normalizeData
#' @importFrom VoltRon getPCA
#' @importFrom VoltRon LogNorm getDivideSweep getVstData getMaxCount
#' @importFrom beachmat initializeCpp tatami.compare tatami.row.sums
#' @importFrom scrapper normalizeCounts computeRnaQcMetrics modelGeneVariances
#' @importFrom scrapper runPca
#' @importClassesFrom S4Arrays Array
#' @import BPCells
#' @import VoltRon

.normalizeDataMatrix <- function(
    object,
    method = "LogNorm",
    desiredQuantile = 0.9,
    scale = 0.2,
    sizefactor = 10000
) {
  
  if (!is.numeric(desiredQuantile)) {
    stop("desiredQuantile should be numeric")
  } else {
    if (!findInterval(desiredQuantile, c(0, 1)) == 1L) {
      stop("desiredQuantile should be between [0,1]")
    }
  }
  
  # normalization method
  if (method == "LogNorm") {
    normdata <- LogNorm(object, .col_sums(object), sizefactor)
  } else if (method == "Q3Norm") {
    qs <- getColQuantiles(object, desiredQuantile)
    normdata <- getDivideSweep(object, qs / exp(mean(log(qs))))
  } else if (method == "LogQ3Norm") {
    qs <- getColQuantiles(object, desiredQuantile)
    normdata <- getDivideSweep(object, qs / exp(mean(log(qs))))
    normdata <- log(normdata + 1)
  } else if (method == "CLR") {
    normdata <- getDivideSweep(object, colSums(object))
    normdata <- apply(normdata, 2, function(x) {
      log1p(
        x = x /
          (exp(x = sum(log1p(x = x[x > 0]), na.rm = TRUE) / length(x = x)))
      )
    })
  } else if (method == "hyper.arcsine") {
    normdata <- asinh(object / scale)
  } else {
    stop(
      'Please select one of these methods: "LogNorm",',
      ' "Q3Norm", "LogQ3Norm" or "CLR"'
    )
  }
  
  # return
  return(normdata)
}

.LogNormIterableMatrix <- function(rawdata, coldepth, sizefactor) {
  normdata <- BPCells::t(BPCells::t(rawdata) / coldepth)
  BPCells::log1p_slow(normdata * sizefactor)
}

.LogNormArray <- function(rawdata, coldepth, sizefactor) {
  # log(x / coldepth * sizefactor + 1), delayed. Observations without counts
  # stay 0, as in memory, a zero size factor would give NaN (and an error when
  # the matrix is read as sparse)
  size.factors <- coldepth / sizefactor
  size.factors[size.factors == 0] <- 1
  scrapper::normalizeCounts(
    rawdata,
    size.factors = size.factors,
    log.base = exp(1)
  )
}

# column sums, with scrapper for DelayedArray matrices
.col_sums <- function(object) {
  if (is(object, "IterableMatrix")) {
    return(colSums(object))
  }
  .load_beachmat_zarr(object)
  scrapper::computeRnaQcMetrics(object, subsets = list())$sum
}

#' @export
setMethod("LogNorm", "IterableMatrix", .LogNormIterableMatrix)

#' @export
setMethod("LogNorm", "Array", .LogNormArray)

.getDivideSweepIterableMatrix <- function(rawdata, divisor) {
  BPCells::t(BPCells::t(rawdata) / divisor)
}

.getDivideSweepArray <- function(rawdata, divisor) {
  t(t(rawdata) / divisor)
}

#' @export
setMethod("getDivideSweep", "IterableMatrix", .getDivideSweepIterableMatrix)

#' @export
setMethod("getDivideSweep", "Array", .getDivideSweepArray)

####
# Features ####
####

.getVstDataIterableMatrix <- function(rawdata) {
  mean_data <- BPCells::rowMeans(rawdata)
  var_data <- BPCells::rowVars(rawdata)
  data.frame(mean = mean_data, var = var_data)
}

.getVstDataArray <- function(rawdata) {
  .load_beachmat_zarr(rawdata)
  stats <- scrapper::modelGeneVariances(rawdata, fit.trend = FALSE)$statistics
  data.frame(
    mean = stats$means,
    var = stats$variances,
    row.names = rownames(rawdata)
  )
}

#' @export
setMethod("getVstData", "IterableMatrix", .getVstDataIterableMatrix)

#' @export
setMethod("getVstData", "Array", .getVstDataArray)

.getMaxCountIterableMatrix <- function(rawdata, max.count) {
  rawdata <- rawdata > max.count
  which(BPCells::rowSums(rawdata) > 0)
}

.getMaxCountArray <- function(rawdata, max.count) {
  .load_beachmat_zarr(rawdata)
  above <- beachmat::tatami.compare(
    beachmat::initializeCpp(rawdata),
    op = ">",
    val = max.count,
    by.row = TRUE,
    right = TRUE
  )
  which(beachmat::tatami.row.sums(above, num.threads = 1) > 0)
}

#' @export
setMethod("getMaxCount", "IterableMatrix", .getMaxCountIterableMatrix)

#' @export
setMethod("getMaxCount", "Array", .getMaxCountArray)

getColQuantiles <- function(data, desiredQuantile) {
  if (inherits(data, "IterableMatrix")) {
    return(BPCells::colQuantiles(data, probs = desiredQuantile))
  } else {
    return(apply(data, 2, function(x) stats::quantile(x, desiredQuantile)))
  }
}

####
# vrEmbeddings ####
####

#' @export
setMethod("normalizeData", 
          "IterableMatrix", 
          .normalizeDataMatrix)

#' @export
setMethod("normalizeData", 
          "Array", 
          .normalizeDataMatrix)

.getPCAIterableMatrix <- function(
    object,
    dims = 30,
    n.workers = 1,
    data.type = "norm",
    seed = 1
) {
  set.seed(seed)
  
  # Compute PCA
  stats <- BPCells::matrix_stats(object, row_stats="variance")
  gene_means <- stats$row_stats["mean",]
  gene_vars <- stats$row_stats["variance",]
  object <- (object - gene_means) / sqrt(gene_vars)
  svd <- BPCells::svds(object, k = dims, threads = as.integer(n.workers))
  pr.data <- BPCells::multiply_cols(svd$v, svd$d)
  
  # Label and save
  colnames(pr.data) <- paste0("PC", seq_len(dims))
  
  return(pr.data)
}

#' @export
setMethod("getPCA",
          "IterableMatrix",
          .getPCAIterableMatrix)

.getPCAArray <- function(
    object,
    dims = 30,
    n.workers = 1,
    data.type = "norm",
    seed = 1
) {
  .load_beachmat_zarr(object)

  # Compute PCA, object is observations x features, scrapper takes
  # features x observations
  pca <- scrapper::runPca(
    t(object),
    number = dims,
    scale = TRUE,
    seed = seed,
    num.threads = n.workers
  )
  pr.data <- t(pca$components)

  # Label and save
  dimnames(pr.data) <- list(rownames(object), paste0("PC", seq_len(dims)))

  return(pr.data)
}

####
# beachmat.zarr ####
####

#' .load_beachmat_zarr
#'
#' scrapper reads Zarr-backed matrices with beachmat.zarr, which is suggested,
#' loading it registers its methods. Without it, matrices are read in blocks.
#'
#' @noRd
.load_beachmat_zarr <- function(x) {
  if (.is_zarr_backed(x) && !.is_installed("beachmat.zarr")) {
    message(
      "Zarr-backed matrices are processed faster with beachmat.zarr, ",
      "which is not installed. ", .runiverse_install("beachmat.zarr")
    )
  }
  invisible()
}

#' .is_zarr_backed
#'
#' does a DelayedArray read from a Zarr store, also through the normalized
#' matrices of scrapper
#'
#' @noRd
.is_zarr_backed <- function(x) {
  any(unlist(DelayedArray::seedApply(x, function(s) {
    if (is(s, "LogNormalizedMatrixSeed")) {
      return(.is_zarr_backed(s@seed))
    }
    is(s, "ZarrArraySeed") || is(s, "ZarrSparseMatrixSeed")
  })))
}

#' @export
setMethod("getPCA", 
          "Array",
          .getPCAArray)