library(ggplot2)
library(ggthemes)
library(here)

here::i_am("(4) Local Projections/PPI LPs/PlotPPI.R")

data_dir <- here::here("(4) Local Projections", "PPI LPs")
figure_dir <- here::here("Figures")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

country_adjective <- c(
  Germany = "German",
  Japan = "Japanese",
  Korea = "South Korean"
)

figure_file <- c(
  Germany = "Figure_23.png",
  Japan = "Figure_16.png",
  Korea = "Figure_17.png"
)

plot_ppi_irfs <- function(irf_data, label) {
  adjective <- country_adjective[[label]]
  panel_labels <- c(
    Target = paste0("Response of ", adjective, " PPI Manufacturing (YoY Growth) to a 1SD Target Shock"),
    Path = paste0("Response of ", adjective, " PPI Manufacturing (YoY Growth) to a 1SD Path Shock")
  )

  irf_data$panel <- factor(
    panel_labels[irf_data$shock],
    levels = panel_labels[c("Target", "Path")]
  )

  ggplot(irf_data, aes(x = horizon, y = beta)) +
    geom_ribbon(aes(ymin = lower, ymax = upper), fill = "#8FB8D0", alpha = 0.45) +
    geom_hline(yintercept = 0, color = "black", linetype = "dashed", linewidth = 0.4) +
    geom_line(color = "#005488", linewidth = 1) +
    geom_point(color = "#005488", size = 2.1) +
    facet_wrap(~ panel, ncol = 1, scales = "free_y") +
    scale_x_continuous(
      breaks = sort(unique(irf_data$horizon)),
      limits = range(irf_data$horizon)
    ) +
    labs(
      title = paste0(adjective, " PPI Response"),
      x = "Horizon",
      y = "Percentage Points"
    ) +
    theme_fivethirtyeight() +
    theme(
      legend.position = "none",
      plot.title = element_text(size = 18, face = "bold"),
      axis.title = element_text(size = 14, face = "bold"),
      axis.text = element_text(size = 14),
      strip.text = element_text(size = 15, face = "bold", hjust = 0),
      panel.spacing.y = grid::unit(1.1, "lines")
    )
}

for (label in names(country_adjective)) {
  irf_data <- read.csv(
    file.path(data_dir, paste0("LP_IRF_monthly_", label, ".csv")),
    stringsAsFactors = FALSE
  )

  irf_data$beta <- irf_data$beta * irf_data$shock_sd * 100
  irf_data$lower <- irf_data$lower * irf_data$shock_sd * 100
  irf_data$upper <- irf_data$upper * irf_data$shock_sd * 100

  p <- plot_ppi_irfs(irf_data, label)
  ggsave(
    file.path(figure_dir, figure_file[[label]]),
    p,
    dpi = 600,
    width = 12,
    height = 6,
    units = "in"
  )
}
