# ============================================================
# 09_plots.R —— Publication-quality figures (English labels only)
#
# Every figure is written twice: a vector PDF for LaTeX and a 320-dpi PNG
# for general use. Captions are supplied by the paper; short internal titles
# make the stand-alone files self-explanatory without crowding the panels.
# ============================================================

COL_SEX <- c(female = "#D55E00", male = "#0072B2")
COL_FAMILY <- c(
  independence = "#000000", clayton = "#0072B2", frank = "#009E73",
  gumbel = "#D55E00", gaussian = "#CC79A7")
LTY_FAMILY <- c(
  independence = "dashed", clayton = "solid", frank = "longdash",
  gumbel = "dotdash", gaussian = "twodash")
LAB_SEX <- c(female = "Female", male = "Male")
LAB_FAMILY <- c(
  independence = "Independence", clayton = "Clayton", frank = "Frank",
  gumbel = "Gumbel", gaussian = "Gaussian")
FAMILY_LEVELS <- c("clayton", "frank", "gumbel", "gaussian")
PLOT_FONT <- "serif"

#' Common publication theme: restrained grid, legible labels, no clipped legend.
theme_proj <- function(base_size = 11) {
  ggplot2::theme_bw(base_size = base_size, base_family = PLOT_FONT) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_line(colour = "#E5E7EB", linewidth = 0.3),
      panel.border = ggplot2::element_rect(colour = "#6B7280", linewidth = 0.45),
      strip.background = ggplot2::element_rect(fill = "#F3F4F6", colour = "#9CA3AF"),
      strip.text = ggplot2::element_text(face = "bold", size = ggplot2::rel(0.92)),
      legend.position = "bottom",
      legend.title = ggplot2::element_blank(),
      legend.text = ggplot2::element_text(size = ggplot2::rel(0.9)),
      legend.key.width = grid::unit(1.25, "lines"),
      plot.title = ggplot2::element_text(face = "bold", size = ggplot2::rel(1.02),
                                         margin = ggplot2::margin(b = 6)),
      plot.subtitle = ggplot2::element_text(colour = "#4B5563", size = ggplot2::rel(0.88)),
      axis.title = ggplot2::element_text(size = ggplot2::rel(0.96)),
      plot.margin = ggplot2::margin(8, 10, 8, 8))
}

#' Save a figure as both vector PDF and high-resolution PNG.
save_fig <- function(p, name, width = 7.4, height = 4.6) {
  stem <- sub("\\.png$", "", name)
  ggplot2::ggsave(file.path(DIR_FIGURES, paste0(stem, ".png")), p,
                  width = width, height = height, dpi = 320, bg = "white",
                  device = ragg::agg_png)
  ggplot2::ggsave(file.path(DIR_FIGURES, paste0(stem, ".pdf")), p,
                  width = width, height = height, bg = "white",
                  device = grDevices::cairo_pdf)
}

sc_sex <- function() {
  ggplot2::scale_colour_manual(values = COL_SEX, labels = LAB_SEX, name = NULL)
}

.fam_scales <- function() {
  list(
    ggplot2::scale_colour_manual(values = COL_FAMILY, labels = LAB_FAMILY,
                                 name = NULL, drop = FALSE),
    ggplot2::scale_linetype_manual(values = LTY_FAMILY, labels = LAB_FAMILY,
                                   name = NULL, drop = FALSE))
}

.tau_labeller <- ggplot2::as_labeller(function(x) paste0("Kendall's tau = ", x))

#' Figures 1--3: fitted Lee--Carter parameters and projected time index.
plot_lc <- function(fits, fcs) {
  ax <- do.call(rbind, lapply(names(fits), function(s)
    data.frame(sex = s, age = fits[[s]]$ages, value = fits[[s]]$a_x)))
  bx <- do.call(rbind, lapply(names(fits), function(s)
    data.frame(sex = s, age = fits[[s]]$ages, value = fits[[s]]$b_x)))
  kt <- do.call(rbind, lapply(names(fits), function(s) rbind(
    data.frame(sex = s, year = fits[[s]]$years, value = fits[[s]]$k_t,
               source = "Fitted"),
    data.frame(sex = s, year = FORECAST_YEARS,
               value = as.numeric(fcs[[s]]$k_hat), source = "Projected"))))

  p1 <- ggplot2::ggplot(ax, ggplot2::aes(age, value, colour = sex)) +
    ggplot2::geom_line(linewidth = 0.75) + sc_sex() +
    ggplot2::labs(x = "Age (years)", y = expression(a[x]),
                  title = "Lee--Carter age intercept") + theme_proj()
  p2 <- ggplot2::ggplot(bx, ggplot2::aes(age, value, colour = sex)) +
    ggplot2::geom_line(linewidth = 0.75) + sc_sex() +
    ggplot2::labs(x = "Age (years)", y = expression(b[x]),
                  title = "Age sensitivity to the mortality index") + theme_proj()
  p3 <- ggplot2::ggplot(kt, ggplot2::aes(year, value, colour = sex, linetype = source)) +
    ggplot2::geom_line(linewidth = 0.75) + sc_sex() +
    ggplot2::scale_linetype_manual(values = c(Fitted = "solid", Projected = "dashed")) +
    ggplot2::labs(x = "Calendar year", y = expression(k[t]),
                  title = "Mortality index: fitted values and projection") + theme_proj()
  save_fig(p1, "fig_lc_ax.png")
  save_fig(p2, "fig_lc_bx.png")
  save_fig(p3, "fig_lc_kt.png")
}

#' Figure 4: projected death probabilities at selected calendar years.
plot_mx_forecast <- function(fc_df) {
  yrs <- unique(c(BASE_YEAR, 2030, 2040, 2050, 2060, max(FORECAST_YEARS)))
  d <- fc_df[fc_df$year %in% yrs, ]
  d$year_f <- factor(d$year)
  d$sex <- factor(d$sex, levels = c("female", "male"), labels = c("Female", "Male"))
  year_cols <- c("#440154", "#414487", "#2A788E", "#22A884", "#7AD151", "#FDE725")
  p <- ggplot2::ggplot(d, ggplot2::aes(age, qx_hat, colour = year_f)) +
    ggplot2::geom_line(linewidth = 0.7) +
    ggplot2::facet_wrap(~sex) +
    ggplot2::scale_colour_manual(values = year_cols) +
    ggplot2::scale_y_log10() +
    ggplot2::labs(x = "Age (years)", y = "One-year death probability (log scale)",
                  colour = "Year", title = "Observed 2021 rates and projections to 2071") +
    theme_proj() + ggplot2::theme(legend.title = ggplot2::element_text())
  save_fig(p, "fig_mx_forecast.png", width = 8.2, height = 4.5)
}

#' Figure 5: sex-specific cohort survival curves.
plot_surv_marginal <- function(S_marginal) {
  d <- rbind(
    data.frame(k = S_marginal$k, survival = S_marginal$S_female, sex = "female"),
    data.frame(k = S_marginal$k, survival = S_marginal$S_male, sex = "male"))
  p <- ggplot2::ggplot(d, ggplot2::aes(k, survival, colour = sex)) +
    ggplot2::geom_line(linewidth = 0.85) + sc_sex() +
    ggplot2::scale_x_continuous(breaks = seq(0, 50, 10)) +
    ggplot2::scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
    ggplot2::labs(x = "Policy year k", y = "Marginal survival probability",
                  title = "Cohort survival from age 45") + theme_proj()
  save_fig(p, "fig_surv_marginal.png")
}

#' Figures 6--15: dependence, pricing, annual decomposition, and age bands.
plot_extra <- function(joint_surv, price, yearly, stage, params, S_marginal) {
  ind <- joint_surv[joint_surv$copula == "independence", ]

  # Figure 6: marginal and independent joint survival on one probability scale.
  marg6 <- rbind(
    data.frame(k = S_marginal$k, probability = S_marginal$S_female,
               series = "Female marginal"),
    data.frame(k = S_marginal$k, probability = S_marginal$S_male,
               series = "Male marginal"),
    data.frame(k = ind$k, probability = ind$p_joint,
               series = "Joint under independence"))
  marg6$series <- factor(marg6$series,
    levels = c("Female marginal", "Male marginal", "Joint under independence"))
  p6 <- ggplot2::ggplot(marg6,
      ggplot2::aes(k, probability, colour = series, linetype = series)) +
    ggplot2::geom_line(linewidth = 0.85) +
    ggplot2::scale_colour_manual(values = c(
      "Female marginal" = unname(COL_SEX["female"]),
      "Male marginal" = unname(COL_SEX["male"]),
      "Joint under independence" = "black")) +
    ggplot2::scale_linetype_manual(values = c(
      "Female marginal" = "solid", "Male marginal" = "solid",
      "Joint under independence" = "dashed")) +
    ggplot2::scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
    ggplot2::labs(x = "Policy year k", y = "Survival probability",
                  title = "Marginal survival and the independent joint-life benchmark") +
    theme_proj()
  save_fig(p6, "fig_joint_surv_indep.png")

  # Figures 7--8: annuity values and increments across dependence structures.
  pr <- price[price$copula != "independence", ]
  pr$copula <- factor(pr$copula, levels = FAMILY_LEVELS)
  base_pv <- price$annuity_pv[price$copula == "independence"]
  p7 <- ggplot2::ggplot(pr, ggplot2::aes(tau, annuity_pv, colour = copula, linetype = copula)) +
    ggplot2::geom_hline(yintercept = base_pv, colour = "black", linewidth = 0.6) +
    ggplot2::geom_line(linewidth = 0.85) +
    ggplot2::geom_point(size = 2.0, stroke = 0.25) +
    .fam_scales() +
    ggplot2::annotate("text", x = 0.52, y = base_pv - 0.055,
                      label = sprintf("Independence = %.4f", base_pv),
                      family = PLOT_FONT, size = 3.2) +
    ggplot2::scale_x_continuous(breaks = TAU_GRID) +
    ggplot2::coord_cartesian(ylim = c(base_pv - 0.09, max(pr$annuity_pv) + 0.08)) +
    ggplot2::labs(x = expression("Kendall's "*tau), y = "Actuarial present value",
                  title = "Annuity values across dependence structures") + theme_proj()
  save_fig(p7, "fig_tau_price.png")

  p8 <- ggplot2::ggplot(pr, ggplot2::aes(tau, delta_A, colour = copula, linetype = copula)) +
    ggplot2::geom_line(linewidth = 0.85) + ggplot2::geom_point(size = 2.0) +
    .fam_scales() + ggplot2::scale_x_continuous(breaks = TAU_GRID) +
    ggplot2::labs(x = expression("Kendall's "*tau),
                  y = expression("Price increment "*Delta*A),
                  title = "Underpricing relative to the independent benchmark") + theme_proj()
  save_fig(p8, "fig_deltaA_tau.png")

  dep <- joint_surv[joint_surv$copula != "independence", ]
  dep$copula <- factor(dep$copula, levels = FAMILY_LEVELS)
  ref <- ind[, c("k", "p_joint")]
  p9 <- ggplot2::ggplot() +
    ggplot2::geom_line(data = ref, ggplot2::aes(k, p_joint),
                       colour = "black", linetype = "dashed", linewidth = 0.65) +
    ggplot2::geom_line(data = dep,
      ggplot2::aes(k, p_joint, colour = copula, linetype = copula), linewidth = 0.75) +
    ggplot2::facet_wrap(~tau, labeller = .tau_labeller, ncol = 2) +
    .fam_scales() +
    ggplot2::labs(x = "Policy year k", y = "Joint survival probability",
                  title = "Joint survival curves; dashed black denotes independence") +
    theme_proj()
  save_fig(p9, "fig_joint_surv_family.png", width = 8.4, height = 6.2)

  yd <- yearly[yearly$copula != "independence", ]
  yd$copula <- factor(yd$copula, levels = FAMILY_LEVELS)
  p10 <- ggplot2::ggplot(yd,
      ggplot2::aes(k, delta_k, colour = copula, linetype = copula)) +
    ggplot2::geom_line(linewidth = 0.78) +
    ggplot2::facet_wrap(~tau, labeller = .tau_labeller, ncol = 2) +
    .fam_scales() +
    ggplot2::labs(x = "Policy year k", y = expression(delta[k]),
                  title = "Annual excess joint survival over independence") + theme_proj()
  save_fig(p10, "fig_delta_k.png", width = 8.4, height = 6.2)

  # Lines replace the former dense grouped bars: 200 bars per panel obscured trends.
  p11 <- ggplot2::ggplot(yd, ggplot2::aes(k, dk, colour = copula, linetype = copula)) +
    ggplot2::geom_line(linewidth = 0.78) +
    ggplot2::facet_wrap(~tau, labeller = .tau_labeller, ncol = 2) +
    .fam_scales() +
    ggplot2::labs(x = "Policy year k", y = expression(d[k]),
                  title = "Discounted annual contribution to the price increment") + theme_proj()
  save_fig(p11, "fig_dk_year.png", width = 8.4, height = 6.2)

  p12 <- ggplot2::ggplot(yd, ggplot2::aes(k, Dk, colour = copula, linetype = copula)) +
    ggplot2::geom_line(linewidth = 0.78) +
    ggplot2::facet_wrap(~tau, labeller = .tau_labeller, ncol = 2) +
    .fam_scales() +
    ggplot2::labs(x = "Policy year k", y = expression(D[k]),
                  title = "Cumulative discounted price increment") + theme_proj()
  save_fig(p12, "fig_Dk_cum.png", width = 8.4, height = 6.2)

  st <- stage[stage$copula != "independence", ]
  st$copula <- factor(st$copula, levels = FAMILY_LEVELS)
  st$stage_lab <- factor(sprintf("%d--%d", st$age_from, st$age_to),
                         levels = c("45--54", "55--64", "65--74", "75--84", "85--94"))
  p13 <- ggplot2::ggplot(st, ggplot2::aes(stage_lab, share_pct, fill = copula)) +
    ggplot2::geom_col(position = ggplot2::position_dodge2(width = 0.82, preserve = "single"),
                      width = 0.76, colour = NA) +
    ggplot2::facet_wrap(~tau, labeller = .tau_labeller, ncol = 2) +
    ggplot2::scale_fill_manual(values = COL_FAMILY, labels = LAB_FAMILY, drop = FALSE) +
    ggplot2::labs(x = "Attained-age band (years)", y = "Share of total price increment (%)",
                  title = "Where the dependence-induced price adjustment arises") +
    theme_proj() + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 0))
  save_fig(p13, "fig_stage_contrib.png", width = 8.4, height = 6.2)

  pp <- params[params$copula != "independence", ]
  pp$copula <- factor(pp$copula, levels = FAMILY_LEVELS)
  tl <- rbind(
    data.frame(copula = pp$copula, tau = pp$tau,
               tail = "Upper tail of survival copula", value = pp$lambda_U_CS),
    data.frame(copula = pp$copula, tau = pp$tau,
               tail = "Lower tail of survival copula", value = pp$lambda_L_CS))
  tl$tail <- factor(tl$tail, levels = c("Lower tail of survival copula",
                                        "Upper tail of survival copula"))
  p14 <- ggplot2::ggplot(tl, ggplot2::aes(copula, value, fill = tail)) +
    ggplot2::geom_col(position = ggplot2::position_dodge2(width = 0.82, preserve = "single"),
                      width = 0.76) +
    ggplot2::facet_wrap(~tau, labeller = .tau_labeller, ncol = 2) +
    ggplot2::scale_fill_manual(values = c("#56B4E9", "#E69F00")) +
    ggplot2::scale_x_discrete(labels = LAB_FAMILY) +
    ggplot2::scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
    ggplot2::labs(x = "Copula family", y = "Tail-dependence coefficient",
                  title = "Tail dependence after the survival-copula transformation") +
    theme_proj()
  save_fig(p14, "fig_tail_dependence.png", width = 8.4, height = 6.2)

  # Figure 15: annual payment values and their decomposition at tau = 0.4.
  # The upper panel includes independence as a valuation benchmark; the lower
  # panel isolates the discounted increment attributable to each copula family.
  annual <- yearly[yearly$tau == 0.4, ]
  annual$copula <- factor(annual$copula,
                          levels = c("independence", FAMILY_LEVELS))
  annual_dep <- annual[annual$copula != "independence", ]
  annual_dep$copula <- factor(as.character(annual_dep$copula), levels = FAMILY_LEVELS)

  p15a <- ggplot2::ggplot(annual,
      ggplot2::aes(attained_age, copula_contrib, colour = copula, linetype = copula)) +
    ggplot2::geom_line(linewidth = 0.72) +
    # Draw the dashed independent benchmark last so it remains visible where
    # the five total-value curves are close together.
    ggplot2::geom_line(
      data = annual[annual$copula == "independence", ],
      ggplot2::aes(attained_age, copula_contrib),
      colour = "black", linetype = "dashed", linewidth = 0.9,
      show.legend = FALSE) +
    ggplot2::scale_colour_manual(values = COL_FAMILY, labels = LAB_FAMILY,
                                 breaks = c("independence", FAMILY_LEVELS), drop = FALSE) +
    ggplot2::scale_linetype_manual(values = LTY_FAMILY, labels = LAB_FAMILY,
                                   breaks = c("independence", FAMILY_LEVELS), drop = FALSE) +
    ggplot2::scale_x_continuous(breaks = seq(45, 95, 10)) +
    ggplot2::labs(x = "Attained age (years)", y = expression(v^k*p[k]),
                  title = "A. Discounted annual payment value") +
    theme_proj() + ggplot2::theme(legend.position = "bottom")

  p15b <- ggplot2::ggplot(annual_dep,
      ggplot2::aes(attained_age, dk, colour = copula, linetype = copula)) +
    ggplot2::geom_line(linewidth = 0.82) + .fam_scales() +
    ggplot2::scale_x_continuous(breaks = seq(45, 95, 10)) +
    ggplot2::labs(x = "Attained age (years)", y = expression(d[k]),
                  title = "B. Discounted increment over independence") +
    theme_proj() + ggplot2::theme(legend.position = "none")

  p15 <- p15a / p15b
  save_fig(p15, "fig_annual_decomp.png", width = 8.2, height = 7.2)
}
