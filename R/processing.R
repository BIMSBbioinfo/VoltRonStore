#' @importFrom VoltRon normalizeData
#' @importFrom VoltRon getPCA
#' @importFrom BiocParallel MulticoreParam
#' @importFrom BiocSingular runPCA FastAutoParam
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
    normdata <- LogNorm(object, colSums(object), sizefactor)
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

LogNorm <- function(rawdata, coldepth, sizefactor) {
  if (inherits(rawdata, "IterableMatrix")) {
    normdata <- BPCells::t(BPCells::t(rawdata) / coldepth)
    normdata <- BPCells::log1p_slow(normdata * sizefactor)
  } else if (inherits(rawdata, "DelayedArray")) {
    normdata <- t(t(rawdata) / coldepth)
    normdata <- log(normdata * sizefactor + 1)
  } else {
    normdata <- sweep(rawdata, 2L, coldepth, FUN = "/")
    normdata <- log(normdata * sizefactor + 1)
  }
  return(normdata)
}

getDivideSweep <- function(rawdata, divisor) {
  if (inherits(rawdata, "IterableMatrix")) {
    return(BPCells::t(BPCells::t(rawdata) / divisor))
  } else if (inherits(rawdata, "DelayedArray")) {
    return(t(t(rawdata) / divisor))
  } else {
    return(sweep(rawdata, 2L, divisor, FUN = "/"))
  }
  return(rawdata)
}

getColQuantiles <- function(data, desiredQuantile) {
  if (inherits(data, "IterableMatrix")) {
    return(BPCells::colQuantiles(data, probs = desiredQuantile))
  } else {
    return(apply(data, 2, function(x) stats::quantile(x, desiredQuantile)))
  }
}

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
  set.seed(seed)
  
  # Compute PCA
  # # transpose because (Delayed)Array and regular matrices needs it.
  # object <- t(object)
  
  if (n.workers > 1) {
    pr.data <- BiocSingular::runPCA(
      object,
      rank = dims,
      scale = TRUE,
      center = TRUE,
      BPPARAM = BiocParallel::MulticoreParam(n.workers),
      BSPARAM = BiocSingular::FastAutoParam()
    )$x
  } else {
    pr.data <- BiocSingular::runPCA(
      object,
      rank = dims,
      scale = TRUE,
      center = TRUE,
      BSPARAM = BiocSingular::FastAutoParam()
    )$x
  }
  
  # Label and save
  colnames(pr.data) <- paste0("PC", seq_len(dims))
  
  return(pr.data)
}

#' @export
setMethod("getPCA", 
          "Array",
          .getPCAArray)