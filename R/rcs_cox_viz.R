#' Fit Cox model with restricted cubic spline (rms::cph) and extract P values
#'
#' @param data data.frame
#' @param time character, time variable name
#' @param event character, event variable name (0/1)
#' @param x character, exposure variable name (e.g., "RC")
#' @param covars character vector, covariate names
#' @param knots integer, number of knots for rcs(), default 3
#' @param drop_const_for_datadist logical, drop constant columns before datadist(), default TRUE
#' @return list with fit, anova table, p_overall, p_nonlinear
#' @export
rcs_fit_cox <- function(data, time, event, x, covars,
                        knots = 3,
                        drop_const_for_datadist = TRUE) {

  stopifnot(is.data.frame(data))
  vars_need <- c(time, event, x, covars)
  miss <- setdiff(vars_need, names(data))
  if (length(miss) > 0) stop("Missing variables in data: ", paste(miss, collapse = ", "))

  # datadist (rms needs this)
  dd_data <- data
  if (isTRUE(drop_const_for_datadist)) {
    is_const <- vapply(dd_data, function(z) {
      z2 <- z[!is.na(z)]
      length(unique(z2)) <= 1
    }, logical(1))
    dd_data <- dd_data[, !is_const, drop = FALSE]
  }

  dd <- rms::datadist(dd_data)
  assign("dd", dd, envir = .GlobalEnv)

  old_datadist <- getOption("datadist")   # may be NULL
  options(datadist = "dd")

  on.exit({
    options(datadist = old_datadist)
  }, add = TRUE)

  fml <- stats::as.formula(
    paste0(
      "survival::Surv(", time, ", ", event, ") ~ ",
      "rms::rcs(", x, ", ", knots, ") + ",
      paste(covars, collapse = " + ")
    )
  )

  fit <- rms::cph(fml, data = data, x = TRUE, y = TRUE)
  an  <- stats::anova(fit)

  # overall p: variable main line
  if (x %in% rownames(an)) {
    p_overall <- an[x, "P"]
  } else {
    rid <- grep(paste0("^", x, "$"), rownames(an))
    p_overall <- if (length(rid) >= 1) an[rid[1], "P"] else NA_real_
  }

  # nonlinear p: prefer line that contains both x and Nonlinear; else first Nonlinear
  rid_nl <- grep("Nonlinear", rownames(an), ignore.case = TRUE)
  if (length(rid_nl) == 0) {
    p_nonlinear <- NA_real_
  } else {
    rid_nl_x <- rid_nl[grep(x, rownames(an)[rid_nl], ignore.case = TRUE)]
    pick <- if (length(rid_nl_x) >= 1) rid_nl_x[1] else rid_nl[1]
    p_nonlinear <- an[pick, "P"]
  }

  list(fit = fit, anova = an, p_overall = p_overall, p_nonlinear = p_nonlinear)
}


#' Plot one RCS Cox panel with histogram (percent) + HR curve + CI band
#'
#' @param fit rms::cph object
#' @param data data.frame used for histogram / x-range
#' @param x character, exposure variable name
#' @param p_overall numeric
#' @param p_nonlinear numeric
#' @param xlab character
#' @param ylab character
#' @param hr_ylim numeric length 2, default c(0,2)
#' @param pct_max numeric, max percent on secondary axis, default 20
#' @param breaks integer, histogram bins, default 30
#' @param ref_zero logical, passed to Predict(ref.zero=), default TRUE
#' @param fun function, default exp
#' @param col_hist histogram fill
#' @param col_line curve color
#' @param col_ci CI fill
#' @param ci_alpha numeric, default 0.7
#' @param label_x numeric optional, position of P label on x-axis
#' @param label_y numeric optional, position of P label on y-axis (in HR scale)
#' @param theme_base ggplot theme
#' @param xlim numeric length 2, manual x-axis range for this panel (default NULL -> auto)
#' @param xprob numeric length 2, quantile probs used for auto xlim, default c(0.01,0.99)
#' @param min_unique integer, if unique(x) < min_unique then use full range, default 10
#' @param expand_mult numeric length 2, scale expansion, default c(0,0) to remove blank margins
#' @return ggplot object
#' @export
rcs_plot_one <- function(fit, data, x,
                         p_overall, p_nonlinear,
                         xlab = x,
                         ylab = "Hazard ratio",
                         hr_ylim = c(0, 2),
                         pct_max = 20,
                         breaks = 30,
                         ref_zero = TRUE,
                         fun = exp,
                         col_hist = "#E0E7FF",
                         col_line = "#D73027",
                         col_ci   = "#FDD9BF",
                         ci_alpha = 0.7,
                         label_x = NULL,
                         label_y = NULL,
                         theme_base = NULL,
                         xlim = NULL,
                         xprob = c(0.01, 0.99),
                         min_unique = 10,
                         expand_mult = c(0, 0)) {

  stopifnot(is.data.frame(data))
  stopifnot(x %in% names(data))

  # Predict curve
  pred <- as.data.frame(do.call(rms::Predict, list(fit, x, fun = fun, ref.zero = ref_zero)))
  if (!x %in% names(pred)) stop("Predict output does not contain column: ", x)

  # histogram -> percent
  h <- graphics::hist(data[[x]], breaks = breaks, plot = FALSE)
  hist_df <- data.frame(
    mid = h$mids,
    width = diff(h$breaks)[1],
    pct = h$counts / sum(h$counts) * 100
  )

  scale_factor <- diff(hr_ylim) / pct_max

  # ---- AUTO xlim (per panel) to avoid blank space ----
  if (is.null(xlim)) {
    xx <- data[[x]]
    xx <- xx[is.finite(xx)]
    if (length(xx) == 0) stop("No finite values in x: ", x)

    if (length(unique(xx)) >= min_unique) {
      xlim <- as.numeric(stats::quantile(xx, probs = xprob, na.rm = TRUE))
    } else {
      xlim <- range(xx, na.rm = TRUE)
    }
  }

  # avoid identical limits
  if (isTRUE(all.equal(xlim[1], xlim[2]))) {
    eps <- ifelse(is.finite(xlim[1]) && xlim[1] != 0, abs(xlim[1]) * 0.05, 0.5)
    xlim <- c(xlim[1] - eps, xlim[2] + eps)
  }

  # label positions (after xlim decided)
  if (is.null(label_x)) label_x <- xlim[1] + 0.35 * (xlim[2] - xlim[1])
  if (is.null(label_y)) label_y <- hr_ylim[2] * 0.95

  if (is.null(theme_base)) {
    theme_base <- ggplot2::theme_classic() +
      ggplot2::theme(
        panel.border = ggplot2::element_rect(colour = "black", fill = NA, linewidth = 0.6),
        panel.grid = ggplot2::element_blank(),
        axis.title = ggplot2::element_text(size = 12),
        axis.text  = ggplot2::element_text(size = 10, colour = "black"),
        axis.line  = ggplot2::element_line(colour = "black"),
        text       = ggplot2::element_text(colour = "black")
      )
  }

  ggplot2::ggplot() +
    ggplot2::geom_col(
      data = hist_df,
      ggplot2::aes(x = .data$mid, y = .data$pct * scale_factor),
      fill = col_hist,
      width = hist_df$width[1] * 0.8
    ) +
    ggplot2::geom_ribbon(
      data = pred,
      ggplot2::aes(x = .data[[x]], ymin = .data$lower, ymax = .data$upper),
      fill = col_ci, alpha = ci_alpha
    ) +
    ggplot2::geom_line(
      data = pred,
      ggplot2::aes(x = .data[[x]], y = .data$yhat),
      colour = col_line, linewidth = 1
    ) +
    ggplot2::geom_hline(yintercept = 1, linetype = "dashed") +
    ggplot2::scale_x_continuous(xlab, expand = ggplot2::expansion(mult = expand_mult)) +
    ggplot2::scale_y_continuous(
      ylab,
      limits = hr_ylim,
      sec.axis = ggplot2::sec_axis(~ . / scale_factor, name = "Per cent of total population (%)")
    ) +
    ggplot2::coord_cartesian(xlim = xlim) +
    ggplot2::annotate(
      "text",
      x = label_x, y = label_y,
      hjust = 0, vjust = 1,
      label = sprintf("P for overall = %.3f\nP for non-linear = %.3f",
                      p_overall, p_nonlinear),
      size = 3.8
    ) +
    theme_base
}


#' Plot a grid of multiple RCS Cox panels (patchwork)
#'
#' @param data data.frame
#' @param time,event variable names
#' @param xs character vector of exposures, e.g. c("RC","LPA","Triglyceride","LDLC")
#' @param covars character vector
#' @param knots integer, default 3
#' @param xlab_map named character vector for x labels (optional)
#' @param ylab character, default "Hazard ratios"
#' @param hr_ylim numeric length 2
#' @param pct_max numeric
#' @param breaks integer
#' @param ncol integer columns in patchwork, default 2
#' @param xlim_map named list of numeric length-2 vectors for manual xlim per variable (optional)
#' @param xprob numeric length 2, quantile probs used for auto xlim, default c(0.01,0.99)
#' @param ... passed to rcs_plot_one (colors/theme etc.)
#' @return patchwork object
#' @export
rcs_plot_grid <- function(data, time, event,
                          xs, covars,
                          knots = 3,
                          xlab_map = NULL,
                          ylab = "Hazard ratios",
                          hr_ylim = c(0, 2),
                          pct_max = 20,
                          breaks = 30,
                          ncol = 2,
                          xlim_map = NULL,
                          xprob = c(0.01, 0.99),
                          ...) {

  plots <- vector("list", length(xs))
  names(plots) <- xs

  for (i in seq_along(xs)) {
    x <- xs[i]

    fit_res <- rcs_fit_cox(
      data = data, time = time, event = event,
      x = x, covars = covars, knots = knots
    )

    xlab <- if (!is.null(xlab_map) && x %in% names(xlab_map)) xlab_map[[x]] else x
    xlim_i <- if (!is.null(xlim_map) && x %in% names(xlim_map)) xlim_map[[x]] else NULL

    plots[[i]] <- rcs_plot_one(
      fit = fit_res$fit,
      data = data,
      x = x,
      p_overall = fit_res$p_overall,
      p_nonlinear = fit_res$p_nonlinear,
      xlab = xlab,
      ylab = ylab,
      hr_ylim = hr_ylim,
      pct_max = pct_max,
      breaks = breaks,
      xlim = xlim_i,
      xprob = xprob,
      ...
    )
  }

  ncol_use <- min(ncol, length(xs))
  patchwork::wrap_plots(plots, ncol = ncol_use)
}
