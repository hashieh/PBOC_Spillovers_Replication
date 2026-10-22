suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(ggthemes)
  library(haven)
  library(here)
  library(latex2exp)
  library(readxl)
  library(robustHD)
})

here::i_am("(2) Data/Country Industry Returns/build_country_industry_panels.R")

data_dir <- here::here("(2) Data", "Country Industry Returns")
figure_dir <- here::here("Figures")
table4_dir <- here::here("(3) HetSAR", "Table 4 Initial")
factor_file <- here::here("(1) Chinese MP Shocks", "PBOC_Factors.xlsx")
robust_factor_file <- here::here("(1) Chinese MP Shocks", "PBOC_Factors_NOSCBOJ.xlsx")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

returns <- read_dta(file.path(data_dir, "CountryIndustryReturns.dta")) %>%
  select(-Date, -Target, -Path) %>%
  filter(Year >= 2009, !CountryID %in% c(2, 5, 14)) %>%
  mutate(
    DD = as.Date(sprintf("%04d-%02d-01", Year, Month)),
    Date = format(DD, "%b %Y")
  ) %>%
  arrange(CountryID, GICS, DD) %>%
  group_by(ci) %>%
  mutate(returnwin99 = winsorize(Return, probs = c(0.01, 0.99))) %>%
  ungroup()

write.csv(
  returns,
  file.path(table4_dir, "CountryIndustryReturns_Full_Win99.csv"),
  row.names = FALSE
)

returns_plot <- ggplot(returns, aes(x = Return * 100)) +
  geom_histogram(color = "black", fill = "#005488") +
  theme_fivethirtyeight() +
  ggtitle(TeX(r'(Distribution of Returns)', bold = TRUE)) +
  labs(
    fill = "Returns",
    y = "",
    x = "Return (%)",
    caption = "Authors' Construction",
    subtitle = "Monthly Returns, All Industries",
    color = "Legend"
  ) +
  theme(
    legend.position = "right",
    legend.direction = "vertical",
    legend.title = element_text(size = 14),
    legend.text = element_text(size = 14),
    plot.subtitle = element_text(size = 15),
    plot.caption = element_text(size = 14),
    axis.title.x = element_text(size = 14, face = "bold", vjust = -1),
    axis.text.x = element_text(size = 14),
    axis.text.y = element_text(size = 14)
  )

ggsave(
  file.path(figure_dir, "Figure_18.png"),
  returns_plot,
  dpi = 600,
  width = 12,
  height = 6,
  units = "in",
  type = "cairo"
)

returns_plot_win99 <- ggplot(returns, aes(x = returnwin99 * 100)) +
  geom_histogram(color = "black", fill = "#005488") +
  theme_fivethirtyeight() +
  ggtitle(TeX(r'(Distribution of Returns (Winsorized))', bold = TRUE)) +
  labs(
    fill = "Returns",
    y = "",
    x = "Return (%)",
    caption = "Authors' Construction",
    subtitle = "Monthly Returns, All Industries",
    color = "Legend"
  ) +
  theme(
    legend.position = "right",
    legend.direction = "vertical",
    legend.title = element_text(size = 14),
    legend.text = element_text(size = 14),
    plot.subtitle = element_text(size = 15),
    plot.caption = element_text(size = 14),
    axis.title.x = element_text(size = 14, face = "bold", vjust = -1),
    axis.text.x = element_text(size = 14),
    axis.text.y = element_text(size = 14)
  )

ggsave(
  file.path(figure_dir, "Figure_19.png"),
  returns_plot_win99,
  dpi = 600,
  width = 12,
  height = 6,
  units = "in",
  type = "cairo"
)

build_panel <- function(end_year, output_dir, factors_file) {
  factors <- read_excel(factors_file, sheet = "Monthly_Factors") %>%
    transmute(DD = as.Date(Date), Target, Path)

  panel <- returns %>%
    filter(Year <= end_year) %>%
    left_join(factors, by = "DD") %>%
    mutate(
      Target = Target / sd(Target),
      Path = Path / sd(Path),
      Return = returnwin99 * 12 * 100,
      date = Date,
      key = paste(Country, Industry, Date, sep = "-"),
      countryISO = Country,
      industry_i = Industry,
      year = Year,
      MonthName = format(DD, "%b"),
      MonthNum = format(DD, "%m")
    )

  panel$Return <- residuals(
    lm(Return ~ dlNEER + VIX + PolicyRate + Shadow, data = panel)
  )

  panel <- panel %>%
    transmute(
      date,
      key,
      countryISO,
      industry_i,
      Return,
      year,
      Target,
      Path,
      Month = MonthName,
      MonthNum,
      DD
    )

  write.csv(
    panel,
    file.path(output_dir, "CountryIndustryReturns_Balanced.csv")
  )
}

build_panel(2019, here::here("(3) HetSAR", "Country Industry"), factor_file)
build_panel(2015, here::here("(3) HetSAR", "Country Industry (Truncated)"), factor_file)
build_panel(
  2019,
  here::here("(3) HetSAR", "Country Industry (Robust Shock)"),
  robust_factor_file
)
