# Plot the industrial-production IRFs exported by IndustrialProduction.m.


library(ggplot2)
library(ggthemes)
library(dplyr)
library(here)

here::i_am("(4) Local Projections/Industrial Production LP/PlotIndustrialProduction.R")

data_dir <- here::here("(4) Local Projections", "Industrial Production LP")
figure_dir <- here::here("Figures")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

plot_irfs <- function(irf_data, country_name, outcome_label, y_label,
                      shock_desc) {
  irf_blue <- "#005488"
  irf_band_blue <- "#8FB8D0"
  h_min <- min(irf_data[["horizon"]], na.rm = TRUE)
  h_max <- max(irf_data[["horizon"]], na.rm = TRUE)

  subtitle_target <- paste0(
    "Response of ", outcome_label, " to ", shock_desc[["Target"]],
    " Target Shock"
  )
  subtitle_path <- paste0(
    "Response of ", outcome_label, " to ", shock_desc[["Path"]],
    " Path Shock"
  )

  plot_data <- irf_data %>%
    filter(.data[["shock"]] %in% c("Target", "Path")) %>%
    mutate(
      panel_subtitle = case_when(
        .data[["shock"]] == "Target" ~ subtitle_target,
        .data[["shock"]] == "Path" ~ subtitle_path
      ),
      panel_subtitle = factor(
        panel_subtitle,
        levels = c(subtitle_target, subtitle_path)
      )
    )

  ggplot(plot_data, aes(x = horizon, y = beta)) +
    geom_ribbon(
      aes(ymin = lower, ymax = upper),
      fill = irf_band_blue,
      alpha = 0.45
    ) +
    geom_hline(
      yintercept = 0,
      color = "black",
      linetype = "dashed",
      linewidth = 0.4
    ) +
    geom_line(color = irf_blue, linewidth = 1) +
    geom_point(color = irf_blue, size = 2.25) +
    facet_wrap(~ panel_subtitle, ncol = 1, scales = "free_y") +
    scale_x_continuous(
      breaks = h_min:h_max,
      limits = c(h_min, h_max),
      expand = expansion(mult = c(0.01, 0.02))
    ) +
    labs(
      title = country_name,
      x = "Horizon",
      y = y_label
    ) +
    theme_fivethirtyeight() +
    theme(
      legend.position = "none",
      plot.title = element_text(face = "bold"),
      plot.caption = element_text(size = 14),
      axis.title.x = element_text(size = 14, face = "bold", vjust = -1),
      axis.title.y = element_text(size = 14, face = "bold"),
      axis.text.x = element_text(size = 14),
      axis.text.y = element_text(size = 14),
      strip.text = element_text(face = "bold", size = 13, hjust = 0),
      panel.spacing.y = unit(1.2, "lines")
    )
}

csv_name <- "LP_IRF_IndustrialProduction_matlab.csv"
csv_path <- file.path(data_dir, csv_name)

irf_data <- read.csv(csv_path, stringsAsFactors = FALSE)
stopifnot(all(c("horizon", "beta", "lower", "upper", "shock", "shock_sd") %in% names(irf_data)))

sd_pct <- irf_data
sd_pct$beta  <- 100 * (exp(irf_data$beta  * irf_data$shock_sd) - 1)
sd_pct$lower <- 100 * (exp(irf_data$lower * irf_data$shock_sd) - 1)
sd_pct$upper <- 100 * (exp(irf_data$upper * irf_data$shock_sd) - 1)

sd_plot_obj <- plot_irfs(
  irf_data      = sd_pct,
  country_name  = "Chinese Macro Response",
  outcome_label = "Industrial Production (YoY Growth)",
  y_label       = "Percent Change",
  shock_desc    = c(Target = "1SD", Path = "1SD")
)
print(sd_plot_obj)

out_png_sd <- file.path(
  figure_dir,
  "Figure_05.png"
)
ggsave(out_png_sd, sd_plot_obj, dpi = 600, width = 12, height = 6, units = "in")
cat("Saved", out_png_sd, "\n")
