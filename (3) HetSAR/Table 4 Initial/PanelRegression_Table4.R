
##### Journey to the (North, South, East, and) West: Global Spillovers of Chinese Monetary Policy
##### Authors: Harrison Shieh and Anirban Sanyal 
##### Table 4 Replication File 
##### Last Modified: December 19th, 2026 


##### Instructions ##### 
#     First, run the creation files for the Chinese MP shocks found in (1) and the returns data in (2) per readme.
#     Table 4 runs all require Country Industry returns and the estimated Chinese MP Factors 
#     This program handles the shock standardization 


library(dplyr)
library(purrr)
library(rlang)
library(stargazer)
library(tidyr)
library(stringr)
# Data I/O and time handling
library(readxl)
library(here)
library(zoo)   # you'll need this for time-series ops later
library(lubridate)
library(openxlsx)
library(plm)

# Plotting
library(ggplot2)
library(ggthemes)
rm(list = ls())

#Set root for replication 
here::i_am("(3) HetSAR/Table 4 Initial/PanelRegression_Table4.R")

#Import in Returns Data (File generated in (2) Data)
returns <- read.csv(
  here("(3) HetSAR", "Table 4 Initial", "CountryIndustryReturns_Full_Win99.csv"),
  header = TRUE
)
names(returns)
dim(returns)

#Annualize
returns$returnwin99 = returns$returnwin99*12*100
tt = unique(data.frame(Country = returns$Country,Ind = returns$Industry))
returns$Return = returns$returnwin99


#Drop what we don't need
drop <- c("returnwin99", "Index", "PolicyShock", "NEER", "REER", "dlVIX", "gfc")

returns <- returns %>%
  select(-any_of(drop))


#Import in Chinese MP Shocks after running (1), per readme. 
newfactors = read_excel(
  here("(1) Chinese MP Shocks", "PBOC_Factors.xlsx"),
  sheet = "Monthly_Factors"
)
newfactors <- newfactors %>%
  mutate(Date = as.Date(Date)) %>%
  filter(Date >= as.Date("2009-01-01"), Date <= as.Date("2019-12-01"))

returns$Date <- as.Date(returns$DD)

t1 <- returns %>%
  left_join(newfactors, by = "Date") %>%
  mutate(
    Target_SD = Target / sd(Target),
    Path_SD   = Path   / sd(Path)
  )


### Initial Non-Spatial Regression ### 

## Set up bootstrap function for panel since Target/Path are constructed 

boot_plm <- function(formula, data, index,
                         model  = c("pooling", "within"),
                         effect = "individual",
                         B = 1000,
                         seed = 123,
                         label = "panel model") {
  set.seed(seed)
  model <- match.arg(model)
  
  # baseline model
  base_mod <- plm(
    formula = formula,
    data    = data,
    index   = index,
    model   = model,
    effect  = effect
  )
  
  base_coef <- coef(base_mod)
  k <- length(base_coef)
  n <- nrow(data)
  
  boot_coefs <- matrix(NA_real_, nrow = B, ncol = k)
  colnames(boot_coefs) <- names(base_coef)

  cat(sprintf("\nBootstrapping %s (%s replications)\n", label, format(B, big.mark = ",")))
  pb <- txtProgressBar(min = 0, max = B, style = 3)
  progress_every <- max(1L, floor(B / 100))
  
  for (b in seq_len(B)) {
    # iid bootstrap over rows
    idx_b  <- sample.int(n, size = n, replace = TRUE)
    data_b <- data[idx_b, , drop = FALSE]
    
    fit_b <- try(
      plm(
        formula = formula,
        data    = data_b,
        index   = index,
        model   = model,
        effect  = effect
      ),
      silent = TRUE
    )
    
    if (!inherits(fit_b, "try-error")) {
      boot_coefs[b, ] <- coef(fit_b)
    }

    if (b %% progress_every == 0L || b == B) {
      setTxtProgressBar(pb, b)
    }
  }

  close(pb)
  cat("\n")
  
  boot_se <- apply(boot_coefs, 2, sd, na.rm = TRUE)
  
  list(
    model      = base_mod,
    boot_se    = boot_se,
    boot_coefs = boot_coefs
  )
}

## Mean Group (MG) Bootstrap following Pesaran, et al. (1999) 
boot_mg <- function(formula, data,
                           index = c("ci", "Date"),
                           B = 1000,
                           seed = 123,
                           label = "mean-group model") {
  set.seed(seed)
  
  # baseline MG estimator
  base_mod <- pmg(
    formula = formula,
    data    = data,
    index   = index,
    model   = "mg"
  )
  
  base_coef <- coef(base_mod)
  k <- length(base_coef)
  
  ci_var <- index[1]
  ids    <- unique(data[[ci_var]])
  n_ids  <- length(ids)
  
  boot_coefs <- matrix(NA_real_, nrow = B, ncol = k)
  colnames(boot_coefs) <- names(base_coef)

  cat(sprintf("\nBootstrapping %s (%s replications)\n", label, format(B, big.mark = ",")))
  pb <- txtProgressBar(min = 0, max = B, style = 3)
  progress_every <- max(1L, floor(B / 100))
  
  for (b in seq_len(B)) {
    # resample ci groups with replacement
    sampled_ids <- sample(ids, size = n_ids, replace = TRUE)
    
    boot_data <- bind_rows(lapply(sampled_ids, function(g) {
      data[data[[ci_var]] == g, , drop = FALSE]
    }))
    
    fit_b <- try(
      pmg(
        formula = formula,
        data    = boot_data,
        index   = index,
        model   = "mg"
      ),
      silent = TRUE
    )
    
    if (!inherits(fit_b, "try-error")) {
      boot_coefs[b, ] <- coef(fit_b)
    }

    if (b %% progress_every == 0L || b == B) {
      setTxtProgressBar(pb, b)
    }
  }

  close(pb)
  cat("\n")
  
  boot_se <- apply(boot_coefs, 2, sd, na.rm = TRUE)
  
  list(
    model      = base_mod,
    boot_se    = boot_se,
    boot_coefs = boot_coefs
  )
}

## Model Specs


spec1 <- Return ~ Target_SD + Path_SD + dlNEER + VIX + Shadow + PolicyRate

## Pooled OLS (no FE)
res_pool <- boot_plm(
  formula = spec1,
  data    = t1,
  index   = c("ci", "Date"),
  model   = "pooling",
  effect  = "individual",
  B       = 1000,
  seed    = 123,
  label   = "pooled model"
)

spec2 <- Return ~ Target_SD + Path_SD + dlNEER + VIX + Shadow + PolicyRate + factor(CountryID)
## Country fixed effects 
res_cfe <- boot_plm(
  formula = spec2,
  data    = t1,
  index   = c("ci", "Date"),
  model   = "pooling",
  effect  = "individual",
  B       = 1000,
  seed    = 123,
  label   = "country fixed-effects model"
)
spec3 <- Return ~ Target_SD + Path_SD + dlNEER + VIX + Shadow + PolicyRate 

## Country-industry fixed effects 
res_cife <- boot_plm(
  formula = spec3,
  data    = t1,
  index   = c("ci", "Date"),
  model   = "within",
  effect  = "individual",
  B       = 1000,
  seed    = 123,
  label   = "country-industry fixed-effects model"
)

## Mean Group estimator over ci 
res_mg<- boot_mg(
  formula = spec3,
  data    = t1,
  index   = c("ci", "Date"),
  B       = 1000,
  seed    = 123,
  label   = "mean-group model"
)

## Output
models <- list(
  res_pool$model,
  res_cfe$model,
  res_cife$model,
  res_mg$model
)

bootstrap_se <- list(
  res_pool$boot_se,
  res_cfe$boot_se,
  res_cife$boot_se,
  res_mg$boot_se
)

stargazer(
  res_pool$model,
  res_cfe$model,
  res_cife$model,
  res_mg$model,
  se = bootstrap_se,
  type = "text",
  dep.var.caption = "",
  dep.var.labels = "Stock Returns",
  model.names = FALSE,
  column.labels = c("Pooled", "FE", "FE", "Mean Group"),
  keep = c("Target_SD", "Path_SD"),
  order = c("Target_SD", "Path_SD"),
  covariate.labels = c("Target Factor", "Path Factor"),
  add.lines = list(c("Fixed Effects", "×", "m", "mi", "×")),
  omit.stat = c("rsq", "adj.rsq", "ser", "f"),
  no.space = TRUE,
  star.cutoffs = c(0.10, 0.05, 0.01)
)

star_suffix <- function(estimate, standard_error) {
  p_value <- 2 * pnorm(abs(estimate / standard_error), lower.tail = FALSE)
  if (p_value < 0.01) {
    "***"
  } else if (p_value < 0.05) {
    "**"
  } else if (p_value < 0.10) {
    "*"
  } else {
    ""
  }
}

format_estimate <- function(model, standard_errors, term) {
  estimate <- unname(coef(model)[term])
  standard_error <- unname(standard_errors[term])
  paste0(sprintf("%.3f", estimate), star_suffix(estimate, standard_error))
}

format_standard_error <- function(standard_errors, term) {
  sprintf("(%.3f)", unname(standard_errors[term]))
}

target_estimates <- map2_chr(models, bootstrap_se, format_estimate, term = "Target_SD")
target_se <- map_chr(bootstrap_se, format_standard_error, term = "Target_SD")
path_estimates <- map2_chr(models, bootstrap_se, format_estimate, term = "Path_SD")
path_se <- map_chr(bootstrap_se, format_standard_error, term = "Path_SD")
observations <- map_chr(models, ~ format(nobs(.x), big.mark = ",", scientific = FALSE))

table_output <- data.frame(
  `Stock Returns` = c(
    "",
    "Target Factor",
    "",
    "Path Factor",
    "",
    "Fixed Effects",
    "Observations",
    "Bootstrapped standard errors in parentheses",
    "*** p<0.01, ** p<0.05, * p<0.1",
    "Table 4: Baseline Regression Results (rho = 0)"
  ),
  `(1)` = c(
    "Pooled",
    target_estimates[1],
    target_se[1],
    path_estimates[1],
    path_se[1],
    "×",
    observations[1],
    "",
    "",
    ""
  ),
  `(2)` = c(
    "FE",
    target_estimates[2],
    target_se[2],
    path_estimates[2],
    path_se[2],
    "m",
    observations[2],
    "",
    "",
    ""
  ),
  `(3)` = c(
    "FE",
    target_estimates[3],
    target_se[3],
    path_estimates[3],
    path_se[3],
    "mi",
    observations[3],
    "",
    "",
    ""
  ),
  `(4)` = c(
    "Mean Group",
    target_estimates[4],
    target_se[4],
    path_estimates[4],
    path_se[4],
    "×",
    observations[4],
    "",
    "",
    ""
  ),
  check.names = FALSE
)

output_file <- here(
  "(3) HetSAR",
  "Table 4 Initial",
  "Table4_BaselineRegressionResults.csv"
)

write.csv(
  table_output,
  output_file,
  row.names = FALSE,
  na = "",
  fileEncoding = "UTF-8"
)
cat(sprintf("\nSaved manuscript-formatted results to %s\n", output_file))
