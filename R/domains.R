#' domains
#'
#' Calculate Voronoi domains around islands in a `geoglist`. These polygonal
#' domains are the basis for how connections are determined across masked areas.
#'
#' @param geog `geoglist`. The output of `rast_to_geoglist()`.
#' @return A `SpatVectorCollection` with each element containing the Voronoi
#' polygons for the corresponding layer in the input `geoglist`.
#' @import terra
#' @export
#'
#' @examples
#' \donttest{
#' library(terra)
#' library(rTARDIS)
#'
#' # load a dataset of the Galapagos archipelago through geological time
#' gal <- galapagos()
#'
#' # create a land-sea mask from the archipelago raster set
#' gal_m <- classify(gal, matrix(c(-Inf, 0, NA, 0, Inf, 1), ncol = 3,
#'                   byrow = TRUE), right = FALSE)
#'
#' # create a geoglist with hexagonal resampling and mask the sea
#' hexes <- rast_to_geoglist(gal[[1]], gal_m[[1]], as.hex = TRUE, hex = 6)
#'
#' dms <- domains(hexes)
#' plot(hexes, 1)
#' plot(dms, add = TRUE)
#' }

domains <- function(geog) {

  #geog = rasts

  if(!exists("geog")) {
    stop("Supply geog as a geoglist from rast_to_geoglist()")
  }
  if(!inherits(geog, "geoglist")) {
    stop("Supply geog as a geoglist from rast_to_geoglist()")
  }
  if(inherits(geog$layers, "SpatRaster")) {

    bounds <- lapply(geog$layers, function(x) {
      islands <- patches(x, directions = 8, allowGaps = F)
      pt <- as.points(mask(islands, classify(boundaries(islands), cbind(0, NA))))
      aggregate(pt, by = "patches")
    })

  } else {

    bounds <- lapply(geog$layers, function(z) {
      z <- na.omit(z, field = names(z)[1])
      bar <- relate(z, z, "intersects", pairs = T)
      z$patches <- components(graph_from_edgelist(bar))$membership
      z2 <- centroids(z[which(table(bar[,1]) != 7)])
      aggregate(z2, by = "patches")
    })
  }

  vors <- lapply(bounds, function(x) {

    vv <- makeValid(voronoi(x))
    vv <- crop(vv, x)
    aggregate(vv, by = "patches")
  })
  return(svc(vors))
}
