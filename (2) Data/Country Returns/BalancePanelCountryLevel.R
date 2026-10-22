suppressPackageStartupMessages({
  library(dplyr)
  library(haven)
  library(here)
  library(readxl)
  library(robustHD)
})

here::i_am("(2) Data/Country Returns/BalancePanelCountryLevel.R")

data_dir <- here::here("(2) Data", "Country Returns")
factor_file <- here::here("(1) Chinese MP Shocks", "PBOC_Factors.xlsx")
output_dir <- here::here("(3) HetSAR", "Country Level")

returns <- read_dta(file.path(data_dir, "CountryIndustryReturns.dta")) %>%
  select(-Date, -Target, -Path) %>%
  filter(Year >= 2009, Year <= 2019, !CountryID %in% c(2, 5, 14)) %>%
  mutate(
    DD = as.Date(sprintf("%04d-%02d-01", Year, Month)),
    Date = format(DD, "%b %Y")
  ) %>%
  arrange(CountryID, GICS, DD) %>%
  group_by(ci) %>%
  mutate(returnwin99 = winsorize(Return, probs = c(0.01, 0.99))) %>%
  ungroup()

factors <- read_excel(factor_file, sheet = "Monthly_Factors") %>%
  transmute(DD = as.Date(Date), Target, Path)

panel <- returns %>%
  group_by(CountryID, Country, DD, Date, Year) %>%
  summarise(
    Return = mean(returnwin99),
    PolicyRate = mean(PolicyRate),
    dlNEER = mean(dlNEER),
    dlREER = mean(dlREER),
    VIX = mean(VIX),
    dlVIX = mean(dlVIX),
    Shadow = mean(Shadow),
    .groups = "drop"
  ) %>%
  left_join(factors, by = "DD") %>%
  arrange(CountryID, DD) %>%
  mutate(
    Target = Target / sd(Target),
    Path = Path / sd(Path),
    Return = Return * 12 * 100,
    industry_i = 1,
    countryISO = CountryID,
    Time = Date,
    year = Year,
    key = paste(CountryID, Date, sep = "-")
  )

panel$Return <- residuals(
  lm(Return ~ dlNEER + VIX + PolicyRate + Shadow, data = panel)
)

panel <- panel %>%
  transmute(
    Date,
    key,
    countryISO,
    Country,
    Return,
    PolicyRate,
    dlNEER,
    dlREER,
    industry_i,
    VIX,
    dlVIX,
    Shadow,
    Target,
    Path,
    Time,
    year,
    DD
  )

write.csv(
  panel,
  file.path(output_dir, "CountryBalancePanel.csv"),
  row.names = FALSE
)
