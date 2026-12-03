#' Visualise scalar-on-function regression data
#'
#' Plots the response, covariate matrix and index matrix for a given SoFR term
#'
#' @param data Either a data.frame, sf object, or a list
#' @param response string giving the name of the column with the response in it
#' @param covariate string giving the name of the matrix-column with covariate values in it
#' @param index string giving the name of the matrix-column with index values in it
#' @param index2 string giving the name of the matrix-column with the second index values in it
#' @param widths the widths of the different plots
#' @param ... Other arguments passed to [patchwork::wrap_plots()]
#'
#'
#' @return a `patchwork` combination of `ggplot2` objects
#'
#' @export
lg_plot <- function(...) UseMethod("lg_plot")

#' @describeIn lg_plot sf interface
#' @export
lg_plot.sf <- function(data, ...){
  # drop geometries
  data <- sf::st_drop_geometry(data)
  lg_plot.data.frame(data, ...)
}

#' @describeIn lg_plot data.frame interface
#' @export
#' @importFrom rlang .data
lg_plot.data.frame <- function(data, response = "response",
                               covariate = "covariate",
                               index = "index",
                               widths = c(0.1, 0.5, 0.5), ...){
  lg_plot.list(data = data, response = response,
               covariate = covariate, index = index, widths = widths, ...)
  # re-arrange the data to be ggplot2-compatible
  # covm <- as.data.frame(data[[covariate]])
  # indm <- as.data.frame(data[[index]])
  #
  # data$.sample_id <- 1:nrow(data)
  # colnames(covm) <- paste0(covariate,1:ncol(covm))
  # colnames(indm) <- paste0(index,1:ncol(indm))
  #
  # covdata <- cbind(data, covm) |>
  #   dplyr::select(.data[[colnames(covm)]],  .data[[response]], ".sample_id") |>
  #   tidyr::pivot_longer(!c(.data[[response]], ".sample_id"),
  #                values_to=covariate, names_to="mo") |>
  #   dplyr::mutate(mo = as.numeric(sub(covariate, "", .data$mo)))
  # inddata <- cbind(data, indm) |>
  #   dplyr::select(.data[[colnames(indm)]],  .data[[response]], ".sample_id") |>
  #   tidyr::pivot_longer(!c(.data[[response]], ".sample_id"),
  #                values_to=index, names_to="mo") |>
  #   dplyr::mutate(mo = as.numeric(sub(index, "", .data$mo)))
  #
  # data$.x <- 1
  #
  #
  # .make_plot(data = data, response = response,
  #            covdata = covdata, covariate = covariate,
  #            inddata = inddata, index = index, widths = widths, ...)
}

#' @describeIn lg_plot list interface
#' @export
lg_plot.list <- function(data, response = "response",
                         covariate = "covariate",
                         index = "index", index2 = "index2",
                         widths = c(0.1, 0.5, 0.5), ...){
  if(any(!c(response, covariate, index) %in% names(data))){
    fl <- !c(response, covariate, index) %in% names(data)
    stop(paste(paste(c(response, covariate, index)[fl], collapse = ", "),
               "is not a named part of data"))
  }
  if(index2 %in% names(data)){
    ind2 <- TRUE
  } else {
    if(length(data)>3){
      message("ignoring index2 as not within names of data")
    }
    ind2 <- FALSE
  }

  # re-arrange the data to be ggplot2-compatible
  covdata <- as.data.frame(data[[covariate]])
  inddata <- as.data.frame(data[[index]])
  respdf <- data.frame(resp = data[[response]])

  colnames(covdata) <- paste0(covariate,1:ncol(covdata))
  colnames(inddata) <- paste0(index,1:ncol(inddata))

  covdata$.sample_id <- 1:nrow(respdf)
  inddata$.sample_id <- 1:nrow(respdf)
  respdf$.sample_id <- 1:nrow(respdf)

  covdata <- tidyr::pivot_longer(covdata, !".sample_id",
                                 values_to = covariate, names_to = "mo")
  covdata$mo <- as.numeric(sub(covariate, "", covdata$mo))
  inddata <- tidyr::pivot_longer(inddata, !".sample_id",
                                 values_to = index, names_to = "mo")
  inddata$mo <- as.numeric(sub(index, "", inddata$mo))

  if(isTRUE(ind2)){
    inddata2 <- as.data.frame(data[[index2]])
    colnames(inddata2) <- paste0(index2,1:ncol(inddata2))
    inddata2$.sample_id <- 1:nrow(respdf)
    inddata2 <- tidyr::pivot_longer(inddata2, !".sample_id",
                                    values_to = index2, names_to = "mo")
    inddata2$mo <- as.numeric(sub(index2, "", inddata2$mo))

  } else{
    inddata2 <- NULL
    index2 <- NULL
  }

  respdf$.x <- 1
  .make_plot(respdata = respdf, response = "resp",
             covdata = covdata, covariate = covariate,
             inddata = inddata, index = index,
             inddata2 = inddata2, index2 = index2, ind2 = ind2,
             widths = widths, ...)
}

.make_plot <- function(respdata, response,
                       covdata, covariate,
                       inddata, index, widths,
                       inddata2, index2, ind2, ...){
  pl <- list(ggplot2::ggplot(respdata) +
               ggplot2::geom_tile(ggplot2::aes(x=.data[[".x"]], y=.data[[".sample_id"]],
                                               fill=.data[[response]])) +
               ggplot2::scale_fill_viridis_c() +
               ggplot2::scale_x_continuous(expand=ggplot2::expansion(0)) +
               ggplot2::scale_y_continuous(expand=ggplot2::expansion(0)) +
               ggplot2::labs(x=response, y="Sample") +
               ggplot2::theme_minimal() +
               ggplot2::theme(legend.position="bottom",
                              axis.text.x=ggplot2::element_blank()),
             ggplot2::ggplot(covdata) +
               ggplot2::geom_tile(ggplot2::aes(x=.data[["mo"]], y=.data[[".sample_id"]],
                                               fill=.data[[covariate]])) +
               ggplot2::scale_fill_viridis_c() +
               ggplot2::scale_x_continuous(expand=ggplot2::expansion(0)) +
               ggplot2::scale_y_continuous(expand=ggplot2::expansion(0)) +
               ggplot2::labs(x=index, y="") +
               ggplot2::theme_minimal() +
               ggplot2::theme(legend.position="bottom",
                              axis.text.y=ggplot2::element_blank()),
             ggplot2::ggplot(inddata) +
               ggplot2::geom_tile(ggplot2::aes(x=.data[["mo"]], y=.data[[".sample_id"]],
                                               fill=.data[[index]])) +
               ggplot2::scale_fill_viridis_c() +
               ggplot2::scale_x_continuous(expand=ggplot2::expansion(0)) +
               ggplot2::scale_y_continuous(expand=ggplot2::expansion(0)) +
               ggplot2::labs(x=index, y="") +
               ggplot2::theme_minimal() +
               ggplot2::theme(legend.position="bottom",
                              axis.text.y=ggplot2::element_blank()))
  if(isTRUE(ind2)){
    pl[[4]] <-  ggplot2::ggplot(inddata2) +
      ggplot2::geom_tile(ggplot2::aes(x=.data[["mo"]], y=.data[[".sample_id"]],
                                      fill=.data[[index2]])) +
      ggplot2::scale_fill_viridis_c() +
      ggplot2::scale_x_continuous(expand=ggplot2::expansion(0)) +
      ggplot2::scale_y_continuous(expand=ggplot2::expansion(0)) +
      ggplot2::labs(x=index2, y="") +
      ggplot2::theme_minimal() +
      ggplot2::theme(legend.position="bottom",
                     axis.text.y=ggplot2::element_blank())
  }

  patchwork::wrap_plots(pl, ncol=length(pl), widths=widths, ...)
}
