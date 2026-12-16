#' slice_tardis
#'
#' Subset a tardis graph to a contiguous range of layer. Unlike with
#' `slice_geoglist()`, the range must be contiguous to retain full temporal
#' connectivity between layer.
#'
#' @param tardis `tardis`. The output of `build_tardis()`.
#' @param layer `numeric`. A single positive integer giving the layer to subset
#' from `tardis` or a vector of two positive integers denoting the layer range
#' to subset. By default, the first layer is selected. One of `time` or
#' `layer` must be specified.
#' @param time `numeric`. A single positive number giving the age of the layer
#' to subset from `tardis`, or vector of two positive numbers denoting layer
#' age range to subset. One of `time` or `layer` must be specified.
#' @param adjust.id `logical`. Should cell IDs be adjusted so that they correspond
#' to the new layer numbering of the subsetted `tardis` object? Defaults to
#' `TRUE`. Otherwise, this argument may be useful when working with single
#' layer from a `tardis` object, but where retaining original spatiotemporal
#' indexing is desirable.
#' @return A `tardis` graph of the requested subset of layer.
#' @export
#'
#' @details
#' This function was developed for instances where successive analyses do not
#' require the entire `tardis` graph, in which case it is more efficient to
#' weight and analyse subsets, rather than operate on the entire graph or create
#' subsets from scratch. Note that layer are counted in decreasing age order,
#' so the oldest time layer will be 1 and so forth.
#'
#' When adjusting cell IDs (default behaviour), all cells in the first selected
#' layer will be adjusted to the range `1:tardis$gdat["ncell"]`. Cells in the
#' second layer start from `tardis$gdat["ncell"] + 1` and so forth.
#'
#' @examples
#' \donttest{
#' library(terra)
#' library(rTARDIS)
#'
#' gal <- galapagos()
#' gal_m <- classify(gal, matrix(c(-Inf, 0, NA, 0, Inf, 1), ncol = 3,
#'                   byrow = TRUE), right = FALSE)
#'
#' rasts <- rast_to_geoglist(gal[[1:2]], gal_m[[1:2]], time = c(2.25, 2, 1.75))
#' rtd <- build_tardis(rasts)
#'
#' gts <- slice_tardis(rtd, time = c(2.2, 1.8))
#' gts <- slice_tardis(rtd, layer = 2)
#' }

slice_tardis <- function(tardis, layer = 1, time = NULL, adjust.id = TRUE) {

  #tardis <- ob
  #time <- NULL
  #layer <- i
  #adjust = F

  if (!exists("tardis")) {
    stop("Supply tardis as the output of create_tardis")
  }
  if (!inherits(tardis, "tardis")) {
    stop("Supply tardis as the output of create_tardis")
  }
  if(is.null(tardis$tdat)) {
    stop("Temporal subsetting can only be applied to tardis objects with multiple layer")
  }

  # check subsetting conflict
  if(is.null(time) & is.null(layer)) {
    stop("One of time or layer must be not be NULL")
  }
  if(!is.null(time) & !is.null(layer)) {
    stop("One of time or layer must be left as NULL")
  }

  # check time
  if(!is.null(time)) {

    if(!is.numeric(time) | length(time) > 2) {
      stop("time must be a single age, or a vector of two numbers defining an age range")
    }
    if(any(is.na(time))) {
      stop("time cannot contain NA values")
    }
    if(any(time < 0)) {
      stop("time must only contain values >= 0")
    }
    time <- time[order(time, decreasing = T)]
    if(time[1] > tardis$tdat[1] | time[length(time)] < tardis$tdat[length(tardis$tdat)]) {
      stop("time must fall within the temporal range of tardis")
    }
    layer <- c(sum(time[1] <= tardis$tdat), sum(time[length(time)] < tardis$tdat))
  }

  # check layer
  if(!is.null(layer)) {

    if(!is.numeric(layer) | length(layer) > 2) {
      stop("layer must be a single integer, or a vector of two integers defining a layer range")
    }
    if(any(is.na(layer))) {
      stop("layer cannot contain NA values")
    }
    if(any(layer < 0) | any(layer %% 1 != 0)) {
      stop("layer must only contain positive integers")
    }
    layer <- layer[order(layer, decreasing = F)]
    if(layer[1] > length(tardis$tdat) - 1 | layer[length(layer)] > length(tardis$tdat) - 1) {
      stop("The values in layer cannot exceed the number of layer in tardis")
    }
  }

  # get the cell id range for the requested layer range
  cls <- as.character((((layer[1] - 1) * tardis$gdat[5]) + 1):(layer[length(layer)] * tardis$gdat[5]))

  # subset edges and dict
  valid <- tardis$tgraph$src %in% cls & tardis$tgraph$dst %in% cls
  tardis$tgraph$src <- tardis$tgraph$src[valid]
  tardis$tgraph$dst <- tardis$tgraph$dst[valid]
  tardis$edges <- tardis$edges[valid,]
  tardis$tgraph$dict <- tardis$tgraph$dict[which(tardis$tgraph$dict$ref %in% c(tardis$tgraph$src, tardis$tgraph$dst)),]

  # adjust tardis graph parameters
  tardis$tdat <- tardis$tdat[layer[1]:(layer[length(layer)] + 1)]
  tardis$tgraph$nbnode <- nrow(tardis$tgraph$dict)
  tardis$tgraph$dict$id <- (1:tardis$tgraph$nbnode) - 1

  if(adjust.id) {
    tardis$edges[,1:2] <- tardis$edges[,1:2] - (as.numeric(cls[1]) - 1)
    tardis$tgraph$dict$ref <- as.character(as.numeric(tardis$tgraph$dict$ref) - (as.numeric(cls[1]) - 1))
    tardis$tgraph$src <- as.character(as.numeric(tardis$tgraph$src) - (as.numeric(cls[1]) - 1))
    tardis$tgraph$dst <- as.character(as.numeric(tardis$tgraph$dst) - (as.numeric(cls[1]) - 1))
  }

  # return
  return(tardis)
}
