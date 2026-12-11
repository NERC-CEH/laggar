# simulate data

set.seed(100230)
boundary <- sf::st_polygon(list(matrix(c(0,1000,1000,0,0,
                                         0,0,1000,1000,0),ncol=2)))
seedtraps <- data.frame(
  x = rep(seq(50,950,100), 10),
  y = rep(seq(50,950,100), each = 10)
) |>
  sf::st_as_sf(coords = c("x","y"), remove = FALSE,
               crs = "EPSG:32630")

dist_seq <- seq(10,200,length.out=10)

renv <- terra::rast(terra::vect(boundary), nrow = 100, ncol = 100, vals = 1, crs = "EPSG:32630")
terra::values(renv) <- runif(terra::ncell(renv))
# renv <- prioritizr::simulate_data(x = r, n = 1, scale = 0.8, intensity = 22, sd = 1)

growth_rate <- stats::rnorm(100)


# test run
test_that("raster data extraction works", {
  expect_error(lg_rast(x = seedtraps, y = renv, func = 2,
                       dist_seq = dist_seq, mindist = NULL, maxdist = NULL, incdist = NULL,
                       plot_doughnuts = FALSE),
               "'func' must be of class 'character' or 'function'")

  expect_error(lg_rast(x = seedtraps, y = renv, func = NULL,
                       dist_seq = dist_seq, mindist = NULL, maxdist = NULL, incdist = NULL,
                       plot_doughnuts = FALSE),
               "'func' must be of class 'character' or 'function'")


  expect_error(lg_rast(x = seedtraps, y = renv, func = "mean",
                       dist_seq = dist_seq[1:5], mindist = NULL, maxdist = NULL, incdist = NULL,
                       plot_doughnuts = TRUE, bg_layer = matrix(1:10)),
               "bg_layer to be anything other than 'SpatRaster'")

  expect_message(rast_sum <- lg_rast(x = seedtraps, y = renv,
                                     dist_seq = c(10,20), mindist = NULL, maxdist = NULL, incdist = NULL,
                                     plot_doughnuts = TRUE, bg_layer = renv),
                 "plotting object indices")
  expect_named(rast_sum, c("buffer_values", "buffer_area", "value_parea"))

  rast_sum <- lg_rast(x = seedtraps,
                      y = renv,
                      func = "mean",
                      dist_seq = dist_seq, mindist = NULL, maxdist = NULL, incdist = NULL,
                      plot_doughnuts = FALSE)
  expect_named(rast_sum, c("buffer_values", "buffer_area", "value_parea"))
  expect_equal(dim(rast_sum$buffer_values), c(100,10))
  expect_equal(dim(rast_sum$buffer_area), c(100,10))
  expect_equal(dim(rast_sum$value_parea), c(100,10))

  lgr <- lg_assembly(response = growth_rate,
                     covariate = rast_sum$value_parea,
                     index_seq = dist_seq)
  expect_named(lgr, c("response", "covariate", "index"))
  expect_length(lgr$response, 100)
  expect_equal(dim(lgr$covariate), c(100,10))
  expect_equal(dim(lgr$index), c(100,10))

  pl <- lg_plot(lgr)
  expect_s3_class(pl, "patchwork")
  expect_length(pl, 3)
})


renv <- terra::rast(terra::vect(boundary), nrow = 100, ncol = 100, nlyrs = 7,
                    vals = 1, crs = "EPSG:32630")
suppressWarnings(terra::values(renv) <- runif(terra::ncell(renv)))
# renv <- prioritizr::simulate_data(x = r, n = 1, scale = 0.8, intensity = 22, sd = 1)

growth_rate <- stats::rnorm(100)

test_that("3D data errors appropriately", {
  expect_error(lg_rast(x = seedtraps, y = renv, func = "mean", z_dims = "A",
                       dist_seq = dist_seq, mindist = NULL, maxdist = NULL, incdist = NULL,
                       plot_doughnuts = FALSE),
               "z_dims must be a vector")
  expect_error(lg_rast(x = seedtraps, y = renv, func = "mean", z_dims = 1:8,
                       dist_seq = dist_seq, mindist = NULL, maxdist = NULL, incdist = NULL,
                       plot_doughnuts = FALSE),
               "must not go above the number of layers")
  expect_error(lg_rast(x = seedtraps, y = renv, func = "mean", z_dims = 0:5,
                       dist_seq = dist_seq, mindist = NULL, maxdist = NULL, incdist = NULL,
                       plot_doughnuts = FALSE),
               "must not go below 1")
  expect_error(lg_rast(x = seedtraps, y = renv, func = "mean", z_dims = LETTERS[1:4],
                       dist_seq = dist_seq, mindist = NULL, maxdist = NULL, incdist = NULL,
                       plot_doughnuts = FALSE),
               "values of z_dims must be within names of y")

  expect_error(lg_rast(x = seedtraps, y = renv, func = "mean", z_dims = matrix(LETTERS[1:4]),
                       dist_seq = dist_seq, mindist = NULL, maxdist = NULL, incdist = NULL,
                       plot_doughnuts = FALSE),
               "must have number of rows equal")

  expect_error(lg_rast(x = seedtraps, y = renv, func = "mean",
                       z_dims = matrix(0:4, nrow = 100,ncol=3),
                       dist_seq = dist_seq, mindist = NULL, maxdist = NULL, incdist = NULL,
                       plot_doughnuts = FALSE),
               "must not go below 1")

  expect_error(lg_rast(x = seedtraps, y = renv, func = "mean",
                       z_dims = matrix(1:20, nrow = 100,ncol=3),
                       dist_seq = dist_seq, mindist = NULL, maxdist = NULL, incdist = NULL,
                       plot_doughnuts = FALSE),
               "must not go above the number of layers")

  expect_error(lg_rast(x = seedtraps, y = renv, func = "mean",
                       z_dims = matrix(c("lyr.10","lyr.11","lyr.12"), nrow = 100,ncol=3),
                       dist_seq = dist_seq, mindist = NULL, maxdist = NULL, incdist = NULL,
                       plot_doughnuts = FALSE),
               "must be within names of y")

  expect_error(lg_rast(x = seedtraps, y = renv, func = "mean",
                       z_dims = matrix(1:5, nrow = 100,ncol=10),
                       dist_seq = dist_seq, mindist = NULL, maxdist = NULL, incdist = NULL,
                       plot_doughnuts = FALSE),
               "must have fewer columns than layers present")
})

test_that("3D raster data works with z_dim NULL", {
  expect_message(rast_sum <- lg_rast(x = seedtraps,
                                     y = renv, z_dims = NULL,
                                     func = "mean",
                                     dist_seq = dist_seq, mindist = NULL,
                                     maxdist = NULL, incdist = NULL,
                                     plot_doughnuts = FALSE),
                 "Extracting all layers of raster")
  expect_named(rast_sum, c("buffer_values", "buffer_area", "value_parea"))
  expect_equal(dim(rast_sum$buffer_values), c(100,70))
  expect_equal(dim(rast_sum$buffer_area), c(100,70))
  expect_equal(dim(rast_sum$value_parea), c(100,70))

  lgr <- lg_assembly(response = growth_rate,
                     covariate = rast_sum$value_parea,
                     index_seq = dist_seq,
                     index2_seq = 1:7)
  expect_named(lgr, c("response", "covariate", "index1","index2"))
  expect_length(lgr$response, 100)
  expect_equal(dim(lgr$covariate), c(100,70))
  expect_equal(dim(lgr$index1), c(100,70))
  expect_equal(dim(lgr$index2), c(100,70))

  pl <- lg_plot(lgr, index = "index1")
  expect_s3_class(pl, "patchwork")
  expect_length(pl, 4)
})

test_that("3D raster data works with z_dim numeric", {
  rast_sum <- lg_rast(x = seedtraps,
                      y = renv,
                      func = "mean", z_dim = 1:5,
                      dist_seq = dist_seq, mindist = NULL, maxdist = NULL, incdist = NULL,
                      plot_doughnuts = FALSE)
  expect_named(rast_sum, c("buffer_values", "buffer_area", "value_parea"))
  expect_equal(dim(rast_sum$buffer_values), c(100,50))
  expect_equal(dim(rast_sum$buffer_area), c(100,50))
  expect_equal(dim(rast_sum$value_parea), c(100,50))

  lgr <- lg_assembly(response = growth_rate,
                     covariate = rast_sum$value_parea,
                     index_seq = dist_seq,
                     index2_seq = 1:5,
                     response_name = "growth",
                     covariate_name = "adults",
                     index_name = "dist",
                     index2_name = "DBH")
  expect_named(lgr, c("growth", "adults", "dist","DBH"))
  expect_length(lgr$growth, 100)
  expect_equal(dim(lgr$adults), c(100,50))
  expect_equal(dim(lgr$dist), c(100,50))
  expect_equal(dim(lgr$DBH), c(100,50))

  pl <- lg_plot(lgr, response = "growth", covariate = "adults",
                index = "dist", index2 = "DBH")
  expect_s3_class(pl, "patchwork")
  expect_length(pl, 4)
})


test_that("3D raster data works with z_dim character", {
  rast_sum <- lg_rast(x = seedtraps,
                      y = renv,
                      func = "mean", z_dim = c("lyr.1","lyr.3","lyr.5","lyr.7"),
                      dist_seq = dist_seq, mindist = NULL, maxdist = NULL, incdist = NULL,
                      plot_doughnuts = FALSE)
  expect_named(rast_sum, c("buffer_values", "buffer_area", "value_parea"))
  expect_equal(dim(rast_sum$buffer_values), c(100,40))
  expect_equal(dim(rast_sum$buffer_area), c(100,40))
  expect_equal(dim(rast_sum$value_parea), c(100,40))

  lgr <- lg_assembly(response = growth_rate,
                     covariate = rast_sum$value_parea,
                     index_seq = dist_seq,
                     index2_seq = c(1,3,5,7))
  expect_named(lgr, c("response", "covariate", "index1","index2"))
  expect_length(lgr$response, 100)
  expect_equal(dim(lgr$covariate), c(100,40))
  expect_equal(dim(lgr$index1), c(100,40))
  expect_equal(dim(lgr$index2), c(100,40))

  pl <- lg_plot(lgr, index = "index1")
  expect_s3_class(pl, "patchwork")
  expect_length(pl, 4)
})


test_that("3D raster data works with z_dim matrix", {
  z_dim <- matrix(rep(c(1:5,3:7),50),
                  nrow=100,ncol=5,byrow=TRUE)
  expect_warning(rast_sum <- lg_rast(x = seedtraps,
                      y = renv,
                      func = "mean", z_dim = z_dim,
                      dist_seq = dist_seq, mindist = NULL, maxdist = NULL, incdist = NULL,
                      plot_doughnuts = TRUE, bg_layer = renv),
                 "has more than one layer")
  expect_named(rast_sum, c("buffer_values", "buffer_area", "value_parea"))
  expect_equal(dim(rast_sum$buffer_values), c(100,50))
  expect_equal(dim(rast_sum$buffer_area), c(100,50))
  expect_equal(dim(rast_sum$value_parea), c(100,50))

  lgr <- lg_assembly(response = growth_rate,
                     covariate = rast_sum$value_parea,
                     index_seq = dist_seq,
                     index2_seq = 1:5,
                     index_name = "space",
                     index2_name = "time")
  expect_named(lgr, c("response", "covariate", "space","time"))
  expect_length(lgr$response, 100)
  expect_equal(dim(lgr$covariate), c(100,50))
  expect_equal(dim(lgr$space), c(100,50))
  expect_equal(dim(lgr$time), c(100,50))

  pl <- lg_plot(lgr, index = "space", index2 = "time")
  expect_s3_class(pl, "patchwork")
  expect_length(pl, 4)
})
