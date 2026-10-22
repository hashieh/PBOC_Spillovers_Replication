rm(list = ls())

library(dplyr)
library(readxl)
library(here)

here::i_am("(1) Chinese MP Shocks/announcement_overlap_table.R")

data_dir <- here("(2) Data", "Monetary Policy Shocks")
output_dir <- here("(1) Chinese MP Shocks")

pboc_dates <- read.csv(
  file.path(data_dir, "ProcessedIRSSurprise.csv"),
  check.names = FALSE
)[, -1, drop = FALSE] |>
  transmute(AnnouncementDate = as.Date(AnnouncementDate)) |>
  filter(
    AnnouncementDate < as.Date("2020-01-01"),
    !AnnouncementDate %in% as.Date(c("2011-02-18", "2011-03-18"))
  ) |>
  distinct()

state_council_dates <- read.csv(
  file.path(data_dir, "communique_classified.csv")
) |>
  transmute(
    AnnouncementDate = as.Date(communique_date),
    meeting_type_code
  ) |>
  filter(meeting_type_code %in% c(2, 3)) |>
  distinct(AnnouncementDate)

boj_dates <- read_excel(
  file.path(data_dir, "BOJShocks.xlsx"),
  sheet = "BOJ_Shocks"
) |>
  transmute(AnnouncementDate = as.Date(date)) |>
  distinct()

politburo_dates <- read_excel(
  file.path(data_dir, "Politburo Meeting Topics.xlsx"),
  sheet = "Sheet1"
) |>
  filter(.data[["Meeting Topic"]] %in% c("Economic Related", "Economic Specific")) |>
  transmute(AnnouncementDate = as.Date(.data[["Announcement Date"]])) |>
  distinct()

overlaps <- pboc_dates |>
  mutate(
    Politburo = AnnouncementDate %in% politburo_dates$AnnouncementDate,
    StateCouncil = AnnouncementDate %in% state_council_dates$AnnouncementDate,
    BOJ = AnnouncementDate %in% boj_dates$AnnouncementDate
  )

counts <- c(
  nrow(overlaps),
  sum(overlaps$Politburo & !overlaps$StateCouncil & !overlaps$BOJ),
  sum(overlaps$StateCouncil & !overlaps$BOJ & !overlaps$Politburo),
  sum(overlaps$BOJ & !overlaps$StateCouncil & !overlaps$Politburo),
  sum(overlaps$StateCouncil & overlaps$BOJ),
  sum(overlaps$StateCouncil | overlaps$BOJ),
  sum(!(overlaps$StateCouncil | overlaps$BOJ))
)

overlap_table <- tibble(
  `Overlap Category` = c(
    "PBOC announcement dates",
    "Politburo only",
    "State Council only",
    "BOJ only",
    "State Council w/ BOJ",
    "Any State Council or BOJ overlap",
    "Non-overlapping PBOC announcement dates"
  ),
  Count = counts,
  `Share of PBOC (%)` = round(100 * counts / counts[1], 1)
)

print(overlap_table, n = Inf)

write.csv(
  overlap_table,
  file.path(output_dir, "AnnouncementOverlapTable.csv"),
  row.names = FALSE
)
