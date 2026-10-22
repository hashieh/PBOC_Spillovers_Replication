rm(list = ls())

library(readxl)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggthemes)
library(here)

here::i_am("Figure Construction/IntermediateGoodsVisualization.R")

trade <- read_excel(
  here("(2) Data", "Intermediate Goods Trade", "WITS-Partner2018.xlsx"),
  sheet = "Partner"
)

countries <- c(
  "China (inc. Hong Kong SAR and Macau SAR)",
  "United States",
  "South Korea",
  "Japan",
  "Thailand",
  "Germany",
  "Australia"
)

country_values <- function(value_column) {
  world_total <- sum(trade[[value_column]])

  tibble(
    Category = countries,
    Value = c(
      sum(trade[[value_column]][trade$`Partner Name` %in%
        c("China", "Hong Kong, China", "Macao")]),
      sum(trade[[value_column]][trade$`Partner Name` == "United States"]),
      sum(trade[[value_column]][trade$`Partner Name` == "Korea, Rep."]),
      sum(trade[[value_column]][trade$`Partner Name` == "Japan"]),
      sum(trade[[value_column]][trade$`Partner Name` == "Thailand"]),
      sum(trade[[value_column]][trade$`Partner Name` == "Germany"]),
      sum(trade[[value_column]][trade$`Partner Name` == "Australia"])
    ) / world_total * 100
  )
}

plot_trade_shares <- function(data, flow) {
  palette <- c(
    "China (inc. Hong Kong SAR and Macau SAR)" = "#005488",
    "United States" = "#fc4f30",
    "South Korea" = "darkgreen",
    "Japan" = "red",
    "Thailand" = "darkorange",
    "Germany" = "purple",
    "Australia" = "#a9d171"
  )

  ggplot(data, aes(x = Value, y = Category, fill = Category)) +
    geom_col() +
    facet_wrap(~Category, scales = "free_y", ncol = 1) +
    labs(
      x = "",
      fill = "Category",
      caption = "Authors' Construction \n Source: WITS (World Bank)",
      subtitle = sprintf("Share of %s (%%) %s the World (2018)",
                         flow, ifelse(flow == "Exports", "to", "from"))
    ) +
    ggtitle(sprintf("Intermediate Goods %s by Country", flow)) +
    theme_fivethirtyeight() +
    theme(
      legend.position = "none",
      strip.text = element_text(size = 14),
      axis.text.y = element_blank(),
      plot.subtitle = element_text(size = 15),
      plot.caption = element_text(size = 14),
      axis.title.x = element_text(size = 14, face = "bold", vjust = -1),
      axis.title.y = element_blank(),
      axis.text.x = element_text(size = 14)
    ) +
    scale_fill_manual(values = palette, breaks = countries)
}

export_plot <- plot_trade_shares(
  country_values("Export (US$ Thousand)"),
  "Exports"
)

import_plot <- plot_trade_shares(
  country_values("Import (US$ Thousand)"),
  "Imports"
)

figure_dir <- here("Figures")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

ggsave(
  file.path(figure_dir, "Figure_01b.png"),
  export_plot,
  dpi = 600,
  width = 12,
  height = 6,
  units = "in",
  type = "cairo"
)

ggsave(
  file.path(figure_dir, "Figure_01a.png"),
  import_plot,
  dpi = 600,
  width = 12,
  height = 6,
  units = "in",
  type = "cairo"
)
