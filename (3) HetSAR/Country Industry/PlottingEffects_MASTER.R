library(dplyr)
library(ggplot2)
library(ggthemes)
library(here)
library(latex2exp)
library(tidyr)

rm(list = ls())

here::i_am("(3) HetSAR/Country Industry/PlottingEffects_MASTER.R")

model_dir <- here("(3) HetSAR", "Country Industry")
input_dir <- file.path(model_dir, "output")
figure_dir <- here("Figures")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

country_label <- function(x) {
  recode(
    x,
    "Australia" = "Australia",
    "Canada" = "Canada",
    "Germany" = "Germany",
    "India" = "India",
    "Japan" = "Japan",
    "Korea" = "South Korea",
    "PRChina" = "China",
    "Taiwan" = "Taiwan",
    "Thailand" = "Thailand",
    "UK" = "United Kingdom",
    "USA" = "United States"
  )
}

industry_label <- function(x) {
  recode(
    x,
    "ConsDisc" = "Cons. Disc.",
    "ConsStaple" = "Cons. Staple",
    "Financials" = "Financials",
    "HealthCare" = "Healthcare",
    "Industrials" = "Industrials",
    "InfoTech" = "Info Tech / Comms",
    "Materials" = "Materials"
  )
}

panel <- read.csv(file.path(model_dir, "CountryIndustryReturns_Balanced.csv"))
nodes <- unique(data.frame(Country = panel$countryISO, Ind = panel$industry_i)) %>%
  mutate(
    updatex = country_label(Country),
    updateind = industry_label(Ind)
  )

save_plot <- function(plot, filename) {
  ggsave(
    file.path(figure_dir, filename),
    plot,
    dpi = 600,
    width = 12,
    height = 6,
    units = "in",
    type = "cairo"
  )
}

load_effects <- function(direction) {
  rho <- read.csv(
    file.path(input_dir, sprintf("Rho_%s_2019.csv", direction)),
    header = FALSE
  )
  direct <- read.csv(
    file.path(input_dir, sprintf("Direct_AAK_%s_2019.csv", direction)),
    header = FALSE
  )
  indirect <- read.csv(
    file.path(input_dir, sprintf("Indirect_AAK_%s_2019.csv", direction)),
    header = FALSE
  )

  nodes %>%
    mutate(
      rho = rho[[1]],
      DirectTarget = direct[[1]],
      DirectPath = direct[[2]],
      IndirectTarget = indirect[[1]],
      IndirectPath = indirect[[2]]
    )
}

rho_heatmap <- function(data, direction) {
  ggplot(data, aes(x = updatex, y = updateind, fill = rho)) +
    geom_tile() +
    geom_text(aes(label = round(rho, 2))) +
    scale_fill_gradient2(
      low = "white",
      high = "red",
      midpoint = 0,
      limits = c(-1, 1)
    ) +
    theme_fivethirtyeight() +
    theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1)) +
    ggtitle(TeX(
      sprintf("%s Spatial Spillover Estimates ($\\rho$)", direction),
      bold = TRUE
    )) +
    labs(
      y = "",
      x = "",
      fill = TeX(r'($\rho$)'),
      caption = "Authors' Construction",
      subtitle = TeX(r'($W_{2019}$, 11 Countries, and 7 Industries)'),
      color = "Legend"
    ) +
    theme(
      legend.position = "right",
      legend.direction = "vertical",
      legend.title = element_text(size = 14),
      legend.text = element_text(size = 14),
      plot.subtitle = element_text(size = 14),
      plot.caption = element_text(size = 14),
      axis.title.x = element_text(size = 14, face = "bold", vjust = -1),
      axis.text.x = element_text(size = 14),
      axis.text.y = element_text(size = 14)
    )
}

country_indirect_plot <- function(data, shock, direction) {
  variable <- paste0("Indirect", shock)
  label_gap <- 0.05 * diff(range(data[[variable]], na.rm = TRUE))
  means <- data %>%
    group_by(Country) %>%
    summarize(
      mean_value = mean(.data[[variable]]),
      max_value = boxplot.stats(.data[[variable]])[["stats"]][5],
      .groups = "drop"
    ) %>%
    mutate(
      updatex = country_label(Country),
      label_y = max_value + label_gap,
      label_y = if_else(
        label_y > -label_gap & label_y < label_gap,
        label_gap,
        label_y
      )
    )

  ggplot(data, aes(x = updatex, y = .data[[variable]])) +
    geom_boxplot(fill = "#005488", alpha = 1, outlier.shape = NA) +
    scale_y_continuous(expand = expansion(mult = c(0.10, 0.20))) +
    geom_hline(yintercept = 0, col = "black", linetype = "dashed") +
    geom_text(
      data = means,
      aes(label = round(mean_value, 2), y = label_y),
      vjust = 0,
      color = "black"
    ) +
    theme_fivethirtyeight() +
    labs(
      x = "",
      y = "MP",
      caption = "Authors' Construction",
      subtitle = TeX(r'(By Country ($W_{2019}$))', bold = FALSE),
      color = "Legend"
    ) +
    theme(axis.text.x = element_text(angle = 45, vjust = 0.5, hjust = 0.5)) +
    ggtitle(sprintf("Indirect %s Shock Point Estimates (%s)", shock, direction)) +
    theme(
      legend.title = element_text(size = 14),
      legend.text = element_text(size = 14),
      plot.subtitle = element_text(size = 15),
      plot.caption = element_text(size = 14),
      axis.title.x = element_text(size = 14, face = "bold", vjust = -1),
      axis.text.x = element_text(size = 14),
      axis.text.y = element_text(size = 14)
    )
}

effect_distribution <- function(data, effect, shock, direction) {
  variable <- paste0(effect, shock)

  ggplot(data, aes(x = .data[[variable]])) +
    geom_histogram(color = "black", fill = "#005488") +
    theme_fivethirtyeight() +
    ggtitle(TeX(
      sprintf(
        "Distribution of %s %s Shock Effects (%s)",
        effect,
        shock,
        direction
      ),
      bold = TRUE
    )) +
    labs(
      fill = sprintf("%s %s Shock", effect, shock),
      y = "",
      x = "",
      caption = "Authors' Construction",
      subtitle = TeX(r'($W_{2019}$, 11 Countries, and 7 Industries)'),
      color = "Legend"
    ) +
    theme(
      legend.position = "right",
      legend.direction = "vertical",
      legend.title = element_text(size = if (effect == "Direct") 13 else 14),
      legend.text = element_text(size = 14),
      plot.subtitle = element_text(size = 15),
      plot.caption = element_text(size = 14),
      axis.title.x = element_text(size = 14, face = "bold", vjust = -1),
      axis.text.x = element_text(size = 14),
      axis.text.y = element_text(size = 14)
    )
}

persistence_plot <- function(data, shock, direction) {
  impact <- as.matrix(read.csv(
    file.path(
      input_dir,
      sprintf("Impact_Estimate_%s_%s_2019.csv", shock, direction)
    ),
    header = FALSE,
    check.names = FALSE
  ))

  persistence <- as.data.frame(t(impact[2:6, , drop = FALSE]))
  names(persistence) <- paste0("D", 1:5)

  country_means_long <- bind_cols(data, persistence) %>%
    group_by(updatex) %>%
    summarize(across(D1:D5, ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>%
    pivot_longer(
      cols = D1:D5,
      names_to = "degree",
      values_to = "persistence"
    ) %>%
    mutate(degree = factor(degree, levels = paste0("D", 1:5)))

  ggplot(
    country_means_long,
    aes(x = degree, y = updatex, fill = persistence)
  ) +
    geom_tile() +
    geom_text(aes(label = round(persistence, 2)), size = 4) +
    scale_fill_gradient(
      low = "white",
      high = "red",
      name = TeX(r'($\rho$)')
    ) +
    scale_x_discrete(labels = paste("Deg", 1:5)) +
    theme_fivethirtyeight() +
    theme(
      axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, size = 14),
      axis.text.y = element_text(size = 14)
    ) +
    ggtitle(sprintf(
      "Average %s Persistence Across Industries, by Country",
      shock
    )) +
    labs(
      x = "",
      y = "",
      caption = "Authors' Construction",
      subtitle = TeX(sprintf("($W_{2019}$, %s)", direction))
    ) +
    theme(
      legend.position = "right",
      legend.direction = "vertical",
      legend.title = element_text(size = 14),
      legend.text = element_text(size = 14),
      plot.subtitle = element_text(size = 14),
      plot.caption = element_text(size = 14)
    )
}

figure_files <- list(
  Upstream = list(
    rho = "Figure_08.png",
    indirect_target = "Figure_09.png",
    indirect_path = "Figure_10.png",
    DirectTarget = "Figure_24.png",
    DirectPath = "Figure_25.png",
    IndirectTarget = "Figure_26.png",
    IndirectPath = "Figure_27.png",
    target_persistence = "Figure_06.png",
    path_persistence = "Figure_07.png"
  ),
  Downstream = list(
    rho = "Figure_11.png",
    indirect_target = "Figure_12.png",
    indirect_path = "Figure_13.png",
    DirectTarget = "Figure_28.png",
    DirectPath = "Figure_29.png",
    IndirectTarget = "Figure_30.png",
    IndirectPath = "Figure_31.png",
    target_persistence = "Figure_20.png",
    path_persistence = "Figure_21.png"
  )
)

plot_run <- function(direction) {
  effects <- load_effects(direction)
  files <- figure_files[[direction]]

  save_plot(
    rho_heatmap(effects, direction),
    files$rho
  )
  save_plot(
    country_indirect_plot(effects, "Target", direction),
    files$indirect_target
  )
  save_plot(
    country_indirect_plot(effects, "Path", direction),
    files$indirect_path
  )

  for (effect in c("Direct", "Indirect")) {
    for (shock in c("Target", "Path")) {
      save_plot(
        effect_distribution(effects, effect, shock, direction),
        files[[paste0(effect, shock)]]
      )
    }
  }

  save_plot(
    persistence_plot(effects, "Target", direction),
    files$target_persistence
  )
  save_plot(
    persistence_plot(effects, "Path", direction),
    files$path_persistence
  )
}

plot_run("Upstream")
plot_run("Downstream")
