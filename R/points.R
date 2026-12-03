#' Sum number of points within distance and polygon
#'
#' @inheritParams lg_points
#' @param dist The distance
#'
#' @returns list containing sum of points and area in buffer zone
#' @export
#'
sum_within_dist <- function(x, y, bound_poly, dist){
  buff <- sf::st_buffer(x, dist)
  y_in_buff <- sf::st_contains(buff, y)
  sum_y_in_buff <- sapply(y_in_buff, length)
  if(!is.null(bound_poly)){
    suppressWarnings(area_in_buff <- sf::st_area(sf::st_intersection(buff, bound_poly)))
  } else{
    area_in_buff <- rep(NA, length(sum_y_in_buff))
  }
  list(npoints = sum_y_in_buff, area = area_in_buff)
}


#' Get number of points within varying distances
#'
#' @param x The measurement points
#' @param y The points to be summed
#' @param dist_seq The sequence of distance values
#' @param bound_poly Optional polygon to be kept within
#' @param mindist The minimum distance, ignored if dist_seq is specified
#' @param maxdist The maximum distance, ignored if dist_seq is specified
#' @param incdist The distance increment, ignored if dist_seq is specified
#' @param z_var The name of a variable within y to split y by, to allow 3D models,
#'   default is \code{NULL}, i.e. no splitting
#' @param z_seq The sequence of values to split \code{z_var} by, will be handed
#'   to cut()
#' @param z_labels The labels for the \code{z_var} split, by default
#'   \code{"FALSE"} and the output is labelled as integers
#'
#'
#' @returns list containing matrices of the number of points
#'   (\code{buffer_values}), buffer area (\code{buffer_area}) and average number of
#'   points per unit area  (\code{value_parea}) for every distance increment.
#'   All matrices will have number of rows equal to the number of measurement
#'   points unless \code{bound_poly = NULL} in which case \code{buffer_area} and
#'   \code{points_parea} will be returned as \code{NA}.
#' @export
#'
lg_points <- function(x, y, dist_seq = NULL, bound_poly = NULL,
                      mindist = NULL, maxdist = NULL, incdist = NULL,
                      z_var = NULL, z_seq = NULL, z_labels = FALSE){
  # check if sf
  x <- .sf_conversion(x, "x")
  y <- .sf_conversion(y, "y")

  # check if points
  if(!all(stats::na.omit(sf::st_geometry_type(x) == "POINT")))
    stop("x must be a sf object including only POINT geometries")
  if(!all(stats::na.omit(sf::st_geometry_type(y) == "POINT")))
    stop("y must be a sf object including only POINT geometries")

  # check if bound_poly is sf and a single polygon class
  if(!is.null(bound_poly)){
    bound_poly <- .sf_conversion(bound_poly, "bound_poly")
    if(length(bound_poly) != 1 | length(sf::st_geometry_type(bound_poly)) != 1)
      stop("bound_poly must be a sf object comprising a single polygon")
    if(sf::st_geometry_type(bound_poly) != "POLYGON")
      stop("bound_poly must be a sf object comprising a single polygon")
  }

  if(!is.null(z_var)){
    if(is.null(z_seq)){
      stop("Must supply z_seq")
    }
    if(!z_var %in% colnames(y)){
      stop("z_var must be the name of a column in y")
    }
    y$z_cat <- cut(x = y[[z_var]], breaks = z_seq, labels = z_labels)
    if(isTRUE(anyNA(y$z_cat))){
      if(all(is.na(y$z_cat))){
        stop("No non NA z_var values after cutting into categories.")
      }
      warning(paste("NAs generated when cutting z_var, in total there are",
                    sum(is.na(y$z_cat)),"NA values in z after cut."))
    }
    z_split <- TRUE
  } else{
    z_split <- FALSE
  }
  # check if distance sequence makes sense
  dist <- .index_check(minindex = mindist, maxindex = maxdist,
                       incindex = incdist, index_seq = dist_seq)
  if(isFALSE(z_split)){
    sumdist <- .sumdist(dist = dist, x = x, y = y, bound_poly = bound_poly)
    buffer_values <- sumdist$num_points
    buffer_area <- sumdist$buffer_area
    points_parea <- sumdist$points_parea
  } else {
    unique_zcat <- sort(unique(y$z_cat))
    sumdist <- lapply(unique_zcat, function(zcat){
      y2 <- y[y$z_cat == zcat,]
      sumdist <- .sumdist(dist = dist, x = x, y = y2, bound_poly = bound_poly)
      return(list(buffer_values = sumdist[["num_points"]],
                  buffer_area = sumdist[["buffer_area"]],
                  value_parea = sumdist[["points_parea"]]))
    })
    buffer_values <- do.call(cbind, lapply(sumdist, "[[", "buffer_values"))
    buffer_area <- do.call(cbind, lapply(sumdist, "[[", "buffer_area"))
    points_parea <- do.call(cbind, lapply(sumdist, "[[", "value_parea"))
    if(is.null(bound_poly)){
      buffer_area <- NA
      points_parea <- NA
    }
  }

  return(list(buffer_values = buffer_values,
              buffer_area = buffer_area,
              value_parea = points_parea))
}

.sumdist <- function(dist, x, y, bound_poly){
  sumdist <- lapply(dist, sum_within_dist, x = x, y = y, bound_poly = bound_poly)
  num_points <- sapply(sumdist, "[[", 1)

  # convert from cumulative
  num_points <- t(apply(num_points, 1, function(x) diff(c(0,x))))
  if(!is.null(bound_poly)){
    buffer_area <- sapply(sumdist, "[[", 2)
    buffer_area <- t(apply(buffer_area, 1, function(x) diff(c(0,x))))
    points_parea <- num_points/buffer_area
  } else{
    buffer_area <- NA
    points_parea <- NA
  }
  return(list(num_points = num_points,
              buffer_area = buffer_area,
              points_parea = points_parea))
}
