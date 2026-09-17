# Define global variables at the package level to satisfy R CMD check
if (getRversion() >= "2.15.1") {
  utils::globalVariables(c("BHDiameter", "Height", "Quad", "PW", "NL"))
}

#' Fit and Compare Complex Models on Spruce Tree Data
#'
#' This function automates the fitting, plotting, and statistical comparison of
#' three advanced models (Quadratic, Non-linear Asymptotic, and Piecewise)
#' using the SPRUCE tree dataset.
#'
#' @param df A data frame containing the SPRUCE dataset. Must contain columns \code{Height} and \code{BHDiameter}.
#' @param xk A numeric value specifying the knot/breakpoint for the piecewise regression. Default is 18.
#'
#' @return A list containing the fitted model objects, their AIC/BIC values, and summary comparisons.
#' @import ggplot2
#' @importFrom stats lm nls AIC BIC predict coef residuals
#' @importFrom graphics abline lines plot text
#' @export
mymodels <- function(df, xk = 18) {

  # Ensure necessary columns exist
  if (!all(c("Height", "BHDiameter") %in% names(df))) {
    stop("Data frame must contain 'Height' and 'BHDiameter' variables.")
  }

  # -------------------------------------------------------------
  # 1. Model Fitting
  # -------------------------------------------------------------

  # Model A: Quadratic
  quad_mod <- lm(Height ~ BHDiameter + I(BHDiameter^2), data = df)

  # Model B: Non-linear Asymptotic E(Y) = beta0 * (1 - exp(-beta1 * x))
  # Using selfStart or smart guessing for initial parameters
  start_vals <- list(b0 = max(df$Height), b1 = 0.05)
  nl_mod <- tryCatch({
    nls(Height ~ b0 * (1 - exp(-b1 * BHDiameter)), data = df, start = start_vals)
  }, error = function(e) {
    warning("Non-linear model convergence failed with default starts. Returning NULL.")
    NULL
  })

  # Model C: Piecewise
  df$BHDiameter_minus_xk <- ifelse(df$BHDiameter > xk, df$BHDiameter - xk, 0)
  pw_mod <- lm(Height ~ BHDiameter + BHDiameter_minus_xk, data = df)

  # -------------------------------------------------------------
  # 2. Informative Tables & Metrics Generation
  # -------------------------------------------------------------
  aic_quad <- AIC(quad_mod)
  bic_quad <- BIC(quad_mod)
  r2_quad  <- summary(quad_mod)$r.squared

  aic_pw   <- AIC(pw_mod)
  bic_pw   <- BIC(pw_mod)
  r2_pw    <- summary(pw_mod)$r.squared

  if (!is.null(nl_mod)) {
    aic_nl <- AIC(nl_mod)
    bic_nl <- BIC(nl_mod)
    # Pseudo R-squared for non-linear model
    rss <- sum(residuals(nl_mod)^2)
    tss <- sum((df$Height - mean(df$Height))^2)
    r2_nl <- 1 - (rss / tss)
  } else {
    aic_nl <- bic_nl <- r2_nl <- NA
  }

  comparison_table <- data.frame(
    Model = c("Quadratic", "Non-linear Asymptotic", "Piecewise (Knot=18)"),
    AIC = c(aic_quad, aic_nl, aic_pw),
    BIC = c(bic_quad, bic_nl, bic_pw),
    R_Squared = c(r2_quad, r2_nl, r2_pw)
  )

  cat("\n=== MODEL PERFORMANCE METRICS ===\n")
  print(comparison_table)

  # -------------------------------------------------------------
  # 3. High-Quality Comparative Plotting
  # -------------------------------------------------------------
  x_seq <- seq(min(df$BHDiameter), max(df$BHDiameter), length.out = 300)

  pred_df <- data.frame(BHDiameter = x_seq)
  pred_df$Quad <- predict(quad_mod, newdata = pred_df)
  if (!is.null(nl_mod)) {
    pred_df$NL <- predict(nl_mod, newdata = pred_df)
  }

  pred_df_pw <- data.frame(
    BHDiameter = x_seq,
    BHDiameter_minus_xk = ifelse(x_seq > xk, x_seq - xk, 0)
  )
  pred_df$PW <- predict(pw_mod, newdata = pred_df_pw)

  # Re-shaping predictions for ggplot overlay mapping
  g <- ggplot2::ggplot(df, ggplot2::aes(x = BHDiameter, y = Height)) +
    ggplot2::geom_point(color = "darkgray", alpha = 0.8, size = 2.5) +
    ggplot2::geom_line(data = pred_df, ggplot2::aes(x = BHDiameter, y = Quad, color = "Quadratic"), size = 1.1) +
    ggplot2::geom_line(data = pred_df, ggplot2::aes(x = BHDiameter, y = PW, color = "Piecewise"), size = 1.1)

  if (!is.null(nl_mod)) {
    g <- g + ggplot2::geom_line(data = pred_df, ggplot2::aes(x = BHDiameter, y = NL, color = "Non-linear"), size = 1.1)
  }

  g <- g + ggplot2::geom_vline(xintercept = xk, linetype = "dashed", color = "brown", alpha = 0.7) +
    ggplot2::labs(
      title = "Advanced Model Comparison on Spruce Data",
      subtitle = paste("Vertical dashed line indicates structural knot point at xk =", xk),
      x = "Breast Height Diameter (cm)",
      y = "Tree Height (m)",
      color = "Model Specifications"
    ) +
    ggplot2::scale_color_manual(values = c("Quadratic" = "firebrick", "Non-linear" = "forestgreen", "Piecewise" = "royalblue")) +
    ggplot2::theme_minimal(base_size = 13) +
    ggplot2::theme(legend.position = "top", plot.title = ggplot2::element_text(face = "bold"))

  print(g)

  # Return items systematically
  return(invisible(list(
    quadratic = quad_mod,
    nonlinear = nl_mod,
    piecewise = pw_mod,
    metrics = comparison_table
  )))
}
