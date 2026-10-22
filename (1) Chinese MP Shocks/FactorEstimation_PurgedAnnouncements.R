# PBOC target/path factor estimation after State Council and BOJ overlap purges

suppressPackageStartupMessages({
  library(dplyr)
  library(purrr)
  library(tidyr)
  library(here)
  library(lubridate)
  library(openxlsx)
  library(readxl)
  library(ggplot2)
  library(ggthemes)
})

here::i_am("(1) Chinese MP Shocks/FactorEstimation_PurgedAnnouncements.R")

data_dir <- here::here("(2) Data", "Monetary Policy Shocks")
output_dir <- here::here("(1) Chinese MP Shocks")
plot_dir <- here::here("Figures", "Diagnostics")
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

input_file <- file.path(data_dir, "ProcessedIRSSurprise.csv")
processed_file <- file.path(data_dir, "ProcessedIRSSurprise_NOSCBOJ.csv")
output_file <- file.path(output_dir, "PBOC_Factors_NOSCBOJ.xlsx")

ProcessedSurprises <- read.csv(input_file, check.names = FALSE)[, -1, drop = FALSE]

ProcessedSurprises <- ProcessedSurprises %>%
  mutate(AnnouncementDate = as.Date(AnnouncementDate)) %>%
  filter(
    AnnouncementDate < as.Date("2020-01-01"),
    !AnnouncementDate %in% as.Date(c("2011-02-18", "2011-03-18"))
  ) %>%
  arrange(AnnouncementDate)

sc_dates <- read.csv(file.path(data_dir, "communique_classified.csv")) %>%
  transmute(
    AnnouncementDate = as.Date(communique_date),
    meeting_type_code
  ) %>%
  filter(meeting_type_code %in% c(2, 3)) %>%
  distinct(AnnouncementDate)

boj_dates <- read_excel(
  file.path(data_dir, "BOJShocks.xlsx"),
  sheet = "BOJ_Shocks"
) %>%
  transmute(AnnouncementDate = as.Date(date)) %>%
  distinct(AnnouncementDate)

ProcessedSurprises <- ProcessedSurprises %>%
  filter(!AnnouncementDate %in% sc_dates$AnnouncementDate) %>%
  filter(!AnnouncementDate %in% boj_dates$AnnouncementDate) %>%
  arrange(AnnouncementDate)

write.csv(ProcessedSurprises, processed_file)

# Cragg-Donald factor-rank test.
ranktest <- function(X, maxrank = 2, minrank = 0, scale_cols = TRUE,
                     verbose = TRUE, seed = 10) {
  X <- as.matrix(X)
  X <- X[complete.cases(X), , drop = FALSE]
  Tn <- nrow(X)
  n <- ncol(X)

  if (scale_cols) {
    sds <- sqrt(diag(stats::cov(X)))
    X <- sweep(X, 2, sds, "/")
  }

  meanX <- colMeans(X)
  covX <- stats::cov(X)
  lt_idx <- lower.tri(covX, diag = TRUE)
  vecsigma <- covX[lt_idx]
  bigN <- length(vecsigma)
  Xc <- sweep(X, 2, meanX, "-")

  varvecsig <- array(0, dim = c(n, n, n, n))
  for (i1 in seq_len(n)) for (i2 in seq_len(n)) {
    for (i3 in seq_len(n)) for (i4 in seq_len(n)) {
      term1 <- sum(Xc[, i1] * Xc[, i2] * Xc[, i3] * Xc[, i4]) / (Tn^2)
      term2 <- covX[i1, i2] * covX[i3, i4] / Tn
      varvecsig[i1, i2, i3, i4] <- term1 - term2
    }
  }

  idx_mat <- which(lt_idx, arr.ind = TRUE)
  index1 <- idx_mat[, 1]
  index2 <- idx_mat[, 2]
  Vhat <- matrix(0, bigN, bigN)
  for (i in seq_len(bigN)) for (j in seq_len(bigN)) {
    Vhat[i, j] <- varvecsig[index1[i], index2[i], index1[j], index2[j]]
  }

  Vhat_inv <- tryCatch(solve(Vhat), error = function(e) NULL)
  if (is.null(Vhat_inv)) {
    ridge <- max(1e-12, 1e-8 * mean(diag(Vhat)))
    Vhat_inv <- solve(Vhat + diag(ridge, nrow(Vhat)))
  }

  obj_fun <- function(theta_vec, k, n, vecsigma, Vhat_inv) {
    theta <- matrix(theta_vec, nrow = k + 1, ncol = n, byrow = TRUE)
    diag_idio <- diag(theta[1, ]^2, n, n)
    if (k >= 1) {
      L <- theta[-1, , drop = FALSE]
      sigmamat <- diag_idio + t(L) %*% L
    } else {
      sigmamat <- diag_idio
    }
    diff <- sigmamat[lt_idx] - vecsigma
    as.numeric(t(diff) %*% Vhat_inv %*% diff)
  }

  set.seed(seed)
  results <- list()
  rows <- list()
  for (k in minrank:maxrank) {
    if (verbose) {
      cat("\n-------------------------------------------------------------\n")
      cat(sprintf("Testing null of rank %d (data has %d columns)\n", k, n))
    }
    df <- (n - k) * (n - k + 1) / 2 - n
    if (df < 1L) {
      if (verbose) cat("Rank test has no degrees of freedom for this k.\n")
      rows[[length(rows) + 1L]] <- data.frame(
        k = k, df = df, minval = NA_real_, pval = NA_real_
      )
      next
    }

    inits <- list(
      rbind(rep(1 / 3, n), matrix(0, nrow = k, ncol = n)),
      rbind(rep(1 / 3, n), matrix(1 / (2 * k), nrow = k, ncol = n)),
      rbind(rep(1 / 3, n), diag(1, k, n) * (1 / (2 * k))),
      rbind(rep(1 / 3, n), matrix(rnorm(k * n, 0, 0.1), nrow = k, ncol = n))
    )

    best_val <- Inf
    best_theta <- NULL
    for (theta0 in inits) {
      opt <- stats::optim(
        par = as.numeric(theta0), fn = obj_fun,
        k = k, n = n, vecsigma = vecsigma, Vhat_inv = Vhat_inv,
        method = "BFGS", control = list(maxit = 5000, reltol = 1e-10)
      )
      if (is.finite(opt$value) && opt$value < best_val) {
        best_val <- opt$value
        best_theta <- matrix(opt$par, nrow = k + 1, ncol = n, byrow = TRUE)
      }
    }

    pval <- 1 - stats::pchisq(best_val, df)
    if (verbose) {
      cat(sprintf("Minimum distance: %0.6f   df: %d   p-value: %0.6f\n",
                  best_val, df, pval))
      if (k >= 1) {
        cat("Factor loadings (rows 2..k+1):\n")
        print(round(best_theta[-1, , drop = FALSE], 4))
      }
    }

    rows[[length(rows) + 1L]] <- data.frame(
      k = k, df = df, minval = best_val, pval = pval
    )
    results[[paste0("k", k)]] <- list(
      k = k, df = df, minval = best_val, pval = pval, theta = best_theta
    )
  }

  results$summary <- do.call(rbind, rows)
  results
}

tenors <- c("dIRS3", "dIRS6", "dIRS9", "dIRS12", "dIRS24")
X <- ProcessedSurprises %>% select(all_of(tenors)) %>% as.matrix()
rank_results <- ranktest(X, maxrank = 4, minrank = 0, scale_cols = TRUE, seed = 10)
print(rank_results$summary)

# Correlation PCA and the same rotation/normalization used in the original code.
X_df <- ProcessedSurprises %>% select(all_of(tenors))
keep <- stats::complete.cases(X_df)
X_complete <- X_df[keep, , drop = FALSE]
Dates_used <- ProcessedSurprises$AnnouncementDate[keep]

pca <- stats::prcomp(X_complete, center = TRUE, scale. = TRUE)
f1 <- pca$x[, 1]
f2 <- pca$x[, 2]
evec <- pca$rotation[, 1:2]

explained_var <- pca$sdev^2 / sum(pca$sdev^2)
explained_df <- data.frame(
  Component = paste0("PC", seq_along(explained_var)),
  Variance_Explained = round(100 * explained_var, 2),
  Cumulative = round(100 * cumsum(explained_var), 2)
)
print(explained_df)

a1 <- evec[1, 1] / (evec[1, 1] + evec[1, 2])
a2 <- evec[1, 2] / (evec[1, 1] + evec[1, 2])
vf1 <- stats::var(f1)
vf2 <- stats::var(f2)
b1 <- -a2 * vf2 / (a1 * vf1 - a2 * vf2)
b2 <- a1 * vf1 / (a1 * vf1 - a2 * vf2)

transfact1 <- a1 * f1 + a2 * f2
transfact2 <- b1 * f1 + b2 * f2

normalization_data <- cbind(
  X_complete, transfact1 = transfact1, transfact2 = transfact2
) %>% as.data.frame()

target_model <- stats::lm(dIRS3 ~ transfact1, data = normalization_data)
beta1 <- stats::coef(target_model)[["transfact1"]]
transfact1 <- transfact1 * beta1

path_model <- stats::lm(
  dIRS12 ~ transfact1 + transfact2,
  data = transform(normalization_data, transfact1 = transfact1)
)
beta2 <- stats::coef(path_model)[["transfact2"]]
transfact2 <- transfact2 * beta2

PBOC_Factors <- tibble::tibble(
  AnnouncementDate = Dates_used,
  Target = transfact1,
  Path = transfact2
)

loadings_rotated <- pca$rotation[, 1:2, drop = FALSE]
colnames(loadings_rotated) <- c("f1", "f2")
final_loadings <- data.frame(
  Tenor = rownames(loadings_rotated),
  Target = round(a1 * loadings_rotated[, "f1"] + a2 * loadings_rotated[, "f2"], 4),
  Path = round(b1 * loadings_rotated[, "f1"] + b2 * loadings_rotated[, "f2"], 4),
  row.names = NULL
)
print(final_loadings)

MonthlyFactors <- PBOC_Factors %>%
  mutate(Year = year(AnnouncementDate), Month = month(AnnouncementDate)) %>%
  group_by(Year, Month) %>%
  summarise(Target = sum(Target, na.rm = TRUE),
            Path = sum(Path, na.rm = TRUE), .groups = "drop") %>%
  mutate(YearMonth = as.Date(sprintf("%04d-%02d-01", Year, Month))) %>%
  select(YearMonth, Target, Path) %>%
  arrange(YearMonth)

full_months <- tibble::tibble(
  YearMonth = seq(
    from = floor_date(min(MonthlyFactors$YearMonth), "month"),
    to = floor_date(max(MonthlyFactors$YearMonth), "month"),
    by = "month"
  )
)

MonthlyFactors <- full_months %>%
  left_join(MonthlyFactors, by = "YearMonth") %>%
  mutate(Target = replace_na(Target, 0), Path = replace_na(Path, 0)) %>%
  arrange(YearMonth) %>%
  rename(Date = YearMonth)

# Observation-level bootstrap used for the diagnostic IRS regressions.
.boot_se_p <- function(data, formula, R = 1000, seed = 10) {
  model_data <- model.frame(formula, data = data, na.action = na.omit)
  n <- nrow(model_data)
  fit <- stats::lm(formula, data = model_data)
  coef_names <- names(stats::coef(fit))
  set.seed(seed)
  index_matrix <- replicate(R, sample.int(n, replace = TRUE))
  boot_matrix <- apply(index_matrix, 2, function(index) {
    coefs <- try(stats::coef(stats::lm(formula, data = model_data[index, , drop = FALSE])),
                 silent = TRUE)
    if (inherits(coefs, "try-error")) return(rep(NA_real_, length(coef_names)))
    result <- rep(NA_real_, length(coef_names))
    names(result) <- coef_names
    result[names(coefs)] <- coefs
    result
  })
  ses <- apply(boot_matrix, 1, stats::sd, na.rm = TRUE)
  coefs <- stats::coef(fit)
  pvals <- 2 * stats::pnorm(abs(coefs) / ses, lower.tail = FALSE)
  list(fit = fit, se = ses[coef_names], p = pvals[coef_names])
}

run_diag_table <- function(data, y_vars, labels, R = 1000, seed = 10) {
  boot_list <- purrr::map(
    y_vars,
    ~ .boot_se_p(data, stats::as.formula(paste(.x, "~ Target + Path")),
                 R = R, seed = seed)
  )
  models <- lapply(boot_list, `[[`, "fit")

  purrr::map2_dfr(seq_along(models), labels, function(i, label) {
    coefficients <- stats::coef(models[[i]])
    tibble::tibble(
      Dependent = label,
      Term = c("Target", "Path"),
      Coef = unname(coefficients[c("Target", "Path")]),
      BootSE = unname(boot_list[[i]]$se[c("Target", "Path")]),
      Pval = unname(boot_list[[i]]$p[c("Target", "Path")]),
      R2 = summary(models[[i]])$r.squared,
      N = stats::nobs(models[[i]])
    )
  })
}

diagnostic_data <- ProcessedSurprises %>%
  left_join(PBOC_Factors, by = "AnnouncementDate")
diagnostic_results <- run_diag_table(
  diagnostic_data,
  y_vars = tenors,
  labels = c("3m 7-Day IRS", "6m 7-Day IRS", "9m 7-Day IRS",
             "12m 7-Day IRS", "24m 7-Day IRS"),
  R = 1000,
  seed = 10
)
cat("\nIRS diagnostic regressions (observation-level bootstrap):\n")
print(diagnostic_results, n = Inf)

# Factor-variation plots using the original manuscript style.
plot_theme <- theme_fivethirtyeight() +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 13),
    legend.text = element_text(size = 14),
    plot.subtitle = element_text(size = 15),
    plot.caption = element_text(size = 12),
    axis.text.x = element_text(size = 14),
    axis.text.y = element_text(size = 14)
  )

irs_plot <- ggplot(ProcessedSurprises,
                   aes(x = AnnouncementDate, y = dIRS12 * 100)) +
  geom_col(color = "#005488", linewidth = 2, position = "identity") +
  labs(
    title = "1 Year IRS on 7-day Repo Surprises (bps)",
    subtitle = "State Council and BOJ overlaps excluded",
    caption = "Source: CEIC, PBOC, and Author's Construction",
    x = "Year",
    y = "Basis Points"
  ) +
  plot_theme +
  geom_hline(yintercept = 0, linewidth = 0.5, colour = "black") +
  scale_x_date(breaks = "2 year", date_labels = "%Y")

target_plot <- ggplot(PBOC_Factors,
                      aes(x = AnnouncementDate, y = Target * 100)) +
  geom_col(color = "#005488", linewidth = 2, position = "identity") +
  labs(
    title = "Target Factor (bps)",
    subtitle = "State Council and BOJ overlaps excluded",
    caption = "Source: CEIC, PBOC, and Author's Construction.",
    x = "Year",
    y = "Basis Points"
  ) +
  plot_theme +
  geom_hline(yintercept = 0, linewidth = 0.5, colour = "black") +
  scale_x_date(breaks = "2 year", date_labels = "%Y")

path_plot <- ggplot(PBOC_Factors,
                    aes(x = AnnouncementDate, y = Path * 100)) +
  geom_col(color = "#005488", linewidth = 2, position = "identity") +
  labs(
    title = "Path Factor (bps)",
    subtitle = "State Council and BOJ overlaps excluded",
    caption = "Source: CEIC, PBOC, and Author's Construction.",
    x = "Year",
    y = "Basis Points"
  ) +
  plot_theme +
  geom_hline(yintercept = 0, linewidth = 0.5, colour = "black") +
  scale_x_date(breaks = "2 year", date_labels = "%Y")

ggsave(file.path(plot_dir, "IRS12_NOSCBOJ.png"), irs_plot,
       dpi = 400, width = 12, height = 6, units = "in", type = "cairo")
ggsave(file.path(plot_dir, "Target_NOSCBOJ.png"), target_plot,
       dpi = 400, width = 12, height = 6, units = "in", type = "cairo")
ggsave(file.path(plot_dir, "Path_NOSCBOJ.png"), path_plot,
       dpi = 400, width = 12, height = 6, units = "in", type = "cairo")

workbook <- createWorkbook()
for (sheet_name in c("Daily_Factors", "Monthly_Factors", "PCA_Explained",
                     "PCA_Loadings", "Cragg_Donald", "Diag_Regression")) {
  addWorksheet(workbook, sheet_name)
}
writeData(workbook, "Daily_Factors", PBOC_Factors)
writeData(workbook, "Monthly_Factors", MonthlyFactors)
writeData(workbook, "PCA_Explained", explained_df)
writeData(workbook, "PCA_Loadings", final_loadings)
writeData(workbook, "Cragg_Donald", rank_results$summary)
writeData(workbook, "Diag_Regression", diagnostic_results)
saveWorkbook(workbook, output_file, overwrite = TRUE)

cat("\nWorkbook successfully written to:", normalizePath(output_file), "\n")
cat("Input observations used:", nrow(PBOC_Factors), "\n")
