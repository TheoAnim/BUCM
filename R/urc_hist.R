#' @title Plot Posterior Histograms
#'
#' @description
#' Creates posterior histograms for parameters from a JAGS MCMC model.
#' Parameters can be selected individually or by their base parameter name.
#' The resulting \code{ggplot2} object can be further customized using
#' standard \code{ggplot2} functionality.
#'
#' @param model A fitted JAGS model object containing posterior samples.
#'
#' @param parameters Optional character vector specifying the parameters
#'   to plot. If \code{NULL}, all available parameters are plotted except
#'   \code{loglik} and, by default, \code{deviance}. Parameters can be
#'   specified by their exact name (e.g., \code{"lambda[1]"}) or by their
#'   base name (e.g., \code{"lambda"}), which selects all indexed
#'   parameters.
#'
#' @param exclude Optional character vector specifying parameters to
#'   exclude from the plot. Exact parameter names or base parameter names
#'   can be used.
#'
#' @param deviance Logical; should posterior deviance be included?
#'   Defaults to \code{FALSE}.
#'
#' @param labels Optional named character vector used to rename parameter
#'   labels in the facets. Names can correspond to exact parameter names
#'   or base parameter names.
#'
#' @param bins Number of histogram bins. Defaults to \code{30}.
#'
#' @param binwidth Optional numeric value specifying the width of the
#'   histogram bins. If \code{NULL}, \code{ggplot2} determines the bin
#'   width automatically.
#'
#' @param fill Character string specifying the histogram fill color.
#'   Defaults to \code{NA}, producing an unfilled histogram.
#'
#' @param color Character string specifying the histogram outline color.
#'   Defaults to \code{"#333333"}.
#'
#' @param alpha Numeric value between 0 and 1 specifying histogram
#'   transparency. Defaults to \code{1}.
#'
#' @param linewidth Numeric value specifying the histogram outline width.
#'   Defaults to \code{0.4}.
#'
#' @param scales Character string specifying the scales used for the
#'   facets. Must be one of \code{"fixed"}, \code{"free"}, \code{"free_x"},
#'   or \code{"free_y"}. Defaults to \code{"free"}.
#'
#' @param ncol Number of columns in the facet layout.
#'
#' @param nrow Number of rows in the facet layout.
#'
#' @param x_label Character string specifying the x-axis label.
#'   Defaults to \code{"Posterior"}.
#'
#' @param y_label Character string specifying the y-axis label.
#'   Defaults to \code{"Density"}.
#'
#' @param title Optional plot title.
#'
#' @param subtitle Optional plot subtitle.
#'
#' @param caption Optional plot caption.
#'
#' @param theme A ggplot2 theme object. Defaults to
#'   \code{ggplot2::theme_minimal()}.
#'
#' @param theme_args Named list of arguments passed to
#'   \code{ggplot2::theme()}.
#'
#' @param histogram_args Named list of additional arguments passed to
#'   \code{ggplot2::geom_histogram()}.
#'
#' @param ... Additional ggplot2 layers or components added to the plot.
#'
#' @return A \code{ggplot} object showing posterior histograms.
#'
#' @export
#'
#' @examples
#' \dontrun{
#' output <- urc_mcmc(x = mydata)
#'
#' # Plot all parameters
#' urc_hist(output$models$poisson)
#'
#' # Plot selected parameters
#' urc_hist(
#'   output$models$zip,
#'   parameters = c("lambda", "pi")
#' )
#'
#' # Plot a specific indexed parameter
#' urc_hist(
#'   output$models$zip,
#'   parameters = "lambda[1]"
#' )
#'
#' # Plot all lambda parameters
#' urc_hist(
#'   output$models$zip,
#'   parameters = "lambda"
#' )
#'
#' # Exclude a parameter
#' urc_hist(
#'   output$models$zip,
#'   exclude = "pi"
#' )
#'
#' # Rename parameters
#' urc_hist(
#'   output$models$zip,
#'   labels = c(
#'     lambda = "Mean Count",
#'     pi = "Zero-Inflation Probability"
#'   )
#' )
#'
#' # Add color
#' urc_hist(
#'   output$models$poisson,
#'   fill = "#0072B2",
#'   color = "#0072B2",
#'   alpha = 0.3
#' )
#'
#' # Publication-style plot
#' urc_hist(
#'   output$models$poisson,
#'   theme = ggplot2::theme_classic(),
#'   bins = 25
#' )
#'
#' # Add additional ggplot components
#' urc_hist(output$models$poisson) +
#'   ggplot2::geom_vline(
#'     xintercept = 0,
#'     linetype = "dashed"
#'   )
#' }
urc_hist <- function(
  model,
  parameters = NULL,
  exclude = NULL,
  deviance = FALSE,
  labels = NULL,
  bins = 30,
  binwidth = NULL,
  fill = NA,
  color = "#333333",
  alpha = 1,
  linewidth = 0.4,
  scales = "free",
  ncol = NULL,
  nrow = NULL,
  x_label = "Posterior",
  y_label = "Density",
  title = NULL,
  subtitle = NULL,
  caption = NULL,
  theme = ggplot2::theme_minimal(),
  theme_args = list(),
  histogram_args = list(),
  ...
) {
  # -------------------------------------------------------------------
  # Check model object
  # -------------------------------------------------------------------

  if (is.null(model$BUGSoutput$sims.matrix)) {
    stop(
      "`model` does not contain a valid BUGS posterior sample matrix.",
      call. = FALSE
    )
  }

  # -------------------------------------------------------------------
  # Extract posterior samples
  # -------------------------------------------------------------------

  samples <- as.data.frame(
    model$BUGSoutput$sims.matrix
  )

  # -------------------------------------------------------------------
  # Convert to long format
  # -------------------------------------------------------------------

  plot_data <- samples |>
    tibble::rownames_to_column(
      var = ".iter"
    ) |>
    tidyr::pivot_longer(
      cols = -".iter",
      names_to = "parameter",
      values_to = "value"
    ) |>
    dplyr::mutate(
      base_parameter = sub(
        "\\[.*$",
        "",
        parameter
      )
    )

  # -------------------------------------------------------------------
  # Remove log-likelihood
  # -------------------------------------------------------------------

  plot_data <- plot_data |>
    dplyr::filter(
      base_parameter != "loglik"
    )

  # -------------------------------------------------------------------
  # Remove deviance unless requested
  # -------------------------------------------------------------------

  if (!deviance) {
    plot_data <- plot_data |>
      dplyr::filter(
        base_parameter != "deviance"
      )
  }

  # -------------------------------------------------------------------
  # Validate scales
  # -------------------------------------------------------------------

  if (!is.character(scales) ||
    length(scales) != 1 ||
    !scales %in% c(
      "fixed",
      "free",
      "free_x",
      "free_y"
    )) {
    stop(
      paste0(
        "`scales` must be one of: ",
        "'fixed', 'free', 'free_x', or 'free_y'."
      ),
      call. = FALSE
    )
  }

  # -------------------------------------------------------------------
  # Validate parameters
  # -------------------------------------------------------------------

  if (!is.null(parameters)) {
    if (!is.character(parameters)) {
      stop(
        "`parameters` must be a character vector or NULL.",
        call. = FALSE
      )
    }

    available_parameters <- unique(
      plot_data$parameter
    )

    available_base_parameters <- unique(
      plot_data$base_parameter
    )

    valid_parameters <- parameters[
      parameters %in% available_parameters |
        parameters %in% available_base_parameters
    ]

    missing_parameters <- setdiff(
      parameters,
      valid_parameters
    )

    if (length(missing_parameters) > 0) {
      warning(
        "The following parameters were not found: ",
        paste(
          missing_parameters,
          collapse = ", "
        ),
        call. = FALSE
      )
    }

    plot_data <- plot_data |>
      dplyr::filter(
        parameter %in% valid_parameters |
          base_parameter %in% valid_parameters
      )
  }

  # -------------------------------------------------------------------
  # Validate exclusions
  # -------------------------------------------------------------------

  if (!is.null(exclude)) {
    if (!is.character(exclude)) {
      stop(
        "`exclude` must be a character vector or NULL.",
        call. = FALSE
      )
    }

    plot_data <- plot_data |>
      dplyr::filter(
        !(
          parameter %in% exclude |
            base_parameter %in% exclude
        )
      )
  }

  # -------------------------------------------------------------------
  # Check that parameters remain
  # -------------------------------------------------------------------

  if (nrow(plot_data) == 0) {
    stop(
      "No posterior samples available for the selected parameters.",
      call. = FALSE
    )
  }

  # -------------------------------------------------------------------
  # Validate labels
  # -------------------------------------------------------------------

  if (!is.null(labels)) {
    if (!is.character(labels) ||
      is.null(names(labels)) ||
      any(names(labels) == "")) {
      stop(
        "`labels` must be a named character vector.",
        call. = FALSE
      )
    }
  }

  # -------------------------------------------------------------------
  # Validate histogram arguments
  # -------------------------------------------------------------------

  if (!is.numeric(bins) ||
    length(bins) != 1 ||
    is.na(bins) ||
    bins <= 0) {
    stop(
      "`bins` must be a positive numeric value.",
      call. = FALSE
    )
  }

  if (!is.null(binwidth)) {
    if (!is.numeric(binwidth) ||
      length(binwidth) != 1 ||
      is.na(binwidth) ||
      binwidth <= 0) {
      stop(
        "`binwidth` must be NULL or a positive numeric value.",
        call. = FALSE
      )
    }
  }

  if (!is.numeric(alpha) ||
    length(alpha) != 1 ||
    is.na(alpha) ||
    alpha < 0 ||
    alpha > 1) {
    stop(
      "`alpha` must be a single value between 0 and 1.",
      call. = FALSE
    )
  }

  if (!is.list(histogram_args)) {
    stop(
      "`histogram_args` must be a named list.",
      call. = FALSE
    )
  }

  if (!is.list(theme_args)) {
    stop(
      "`theme_args` must be a named list.",
      call. = FALSE
    )
  }

  # -------------------------------------------------------------------
  # Apply parameter labels
  # -------------------------------------------------------------------

  parameter_labels <- plot_data |>
    dplyr::distinct(
      parameter,
      base_parameter
    ) |>
    dplyr::mutate(
      parameter_label = dplyr::coalesce(
        if (!is.null(labels)) {
          unname(labels[parameter])
        } else {
          NA_character_
        },
        if (!is.null(labels)) {
          unname(labels[base_parameter])
        } else {
          NA_character_
        },
        parameter
      )
    )

  plot_data <- plot_data |>
    dplyr::left_join(
      parameter_labels,
      by = c(
        "parameter",
        "base_parameter"
      )
    )

  # -------------------------------------------------------------------
  # Create histogram layer
  # -------------------------------------------------------------------

  histogram_arguments <- list(
    mapping = ggplot2::aes(
      x = value,
      y = ggplot2::after_stat(density)
    ),
    bins = bins,
    fill = fill,
    color = color,
    alpha = alpha,
    linewidth = linewidth
  )

  if (!is.null(binwidth)) {
    histogram_arguments$binwidth <- binwidth
  }

  histogram_layer <- do.call(
    ggplot2::geom_histogram,
    c(
      histogram_arguments,
      histogram_args
    )
  )

  # -------------------------------------------------------------------
  # Create plot
  # -------------------------------------------------------------------

  p <- ggplot2::ggplot(
    plot_data
  ) +
    histogram_layer +
    ggplot2::facet_wrap(
      ~parameter_label,
      scales = scales,
      ncol = ncol,
      nrow = nrow
    ) +
    ggplot2::labs(
      x = x_label,
      y = y_label,
      title = title,
      subtitle = subtitle,
      caption = caption
    ) +
    theme

  # -------------------------------------------------------------------
  # Apply theme arguments
  # -------------------------------------------------------------------

  if (length(theme_args) > 0) {
    p <- p +
      do.call(
        ggplot2::theme,
        theme_args
      )
  }

  # -------------------------------------------------------------------
  # Add additional ggplot components
  # -------------------------------------------------------------------

  additional_layers <- list(...)

  if (length(additional_layers) > 0) {
    for (layer in additional_layers) {
      p <- p + layer
    }
  }

  # -------------------------------------------------------------------
  # Return plot
  # -------------------------------------------------------------------

  p
}
