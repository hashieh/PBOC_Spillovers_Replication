# Plot the monthly VIX local projection.


library(ggplot2)
library(ggthemes)
library(here)

here::i_am("(4) Local Projections/VIX and Global Factor LPs/LP_Analysis_Monthly_VIX_Global.R")

data_dir <- here::here("(4) Local Projections", "VIX and Global Factor LPs")
figure_dir <- here::here("Figures")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

matlab_vix_csv <- file.path(data_dir, "LP_IRF_monthly_VIX_matlab.csv")
if (!file.exists(matlab_vix_csv)) {
  stop(
    "Missing ", matlab_vix_csv, " -- run VIXLP_Monthly.m first, then re-source ",
    "this script."
  )
}

irf_data <- read.csv(matlab_vix_csv)
required_cols <- c("horizon", "beta", "lower", "upper", "shock")
missing_cols <- setdiff(required_cols, names(irf_data))
if (length(missing_cols) > 0) {
  stop("LP_IRF_monthly_VIX_matlab.csv is missing: ", paste(missing_cols, collapse = ", "))
}

plot_monthly_irfs <- function(irf_data, plot_title, y_label, panel_labels) {
  plot_data <- irf_data
  plot_data$panel <- factor(
    panel_labels[plot_data$shock],
    levels = panel_labels[c("Target", "Path")]
  )

  ggplot(plot_data, aes(x = horizon, y = beta)) +
    geom_ribbon(aes(ymin = lower, ymax = upper), fill = "#8FB8D0", alpha = 0.45) +
    geom_hline(yintercept = 0, color = "black", linetype = "dashed", linewidth = 0.4) +
    geom_line(color = "#005488", linewidth = 1) +
    geom_point(color = "#005488", size = 2.1) +
    facet_wrap(~ panel, ncol = 1, scales = "free_y") +
    scale_x_continuous(
      breaks = sort(unique(plot_data$horizon)),
      limits = range(plot_data$horizon)
    ) +
    labs(
      title = plot_title,
      x = "Horizon",
      y = y_label
    ) +
    theme_fivethirtyeight() +
    theme(
      legend.position = "none",
      plot.title = element_text(size = 18, face = "bold"),
      axis.title = element_text(size = 14, face = "bold"),
      axis.text = element_text(size = 14),
      strip.text = element_text(size = 15, face = "bold", hjust = 0),
      panel.spacing.y = unit(1.1, "lines")
    )
}

sd_data <- irf_data
sd_data$beta  <- sd_data$beta  * sd_data$shock_sd
sd_data$lower <- sd_data$lower * sd_data$shock_sd
sd_data$upper <- sd_data$upper * sd_data$shock_sd

panel_labels_1sd <- c(
  Target = "Response of VIX to a 1SD Target Shock",
  Path   = "Response of VIX to a 1SD Path Shock"
)

sd_plot <- plot_monthly_irfs(
  sd_data,
  plot_title = "Monthly VIX Response",
  y_label = "VIX Points",
  panel_labels = panel_labels_1sd
)

ggsave(
  file.path(figure_dir, "Figure_22.png"),
  sd_plot,
  dpi = 600,
  width = 12,
  height = 6,
  units = "in"
)

cat("Wrote Figure_22.png (1-SD scaled)\n")
