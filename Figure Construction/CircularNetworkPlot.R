rm(list = ls())
gc()

library(RColorBrewer)
library(circlize)
library(here)

here::i_am("Figure Construction/CircularNetworkPlot.R")

d <- read.csv(
  here("(2) Data", "IO Tables", "Tables", "2019MRIO_Aggregate_NoBRHKVN.csv"),
  header = TRUE
)

make_circle <- function(flag) {
  d1 <- as.matrix(d[, -1])
  file_name <- if (flag == 1) {
    "UpstreamCircle_Reconstructed.png"
  } else {
    "DownstreamCircle_Reconstructed.png"
  }

  if (flag == 2) {
    d1 <- t(d1)
  }

  d2 <- matrix(0, nrow = nrow(d1), ncol = ncol(d1))
  for (i in seq_len(nrow(d1))) {
    d2[i, ] <- d1[i, ] / sum(d1[i, ])
  }

  for (i in 1:11) {
    block <- ((i - 1) * 7 + 1):(i * 7)
    d2[block, block] <- 0
  }

  country <- c(
    "Australia", "Canada", "Germany", "India", "Japan", "Korea",
    "China", "Taiwan", "Thailand", "UK", "USA"
  )
  industry <- c("C1", "C2", "C3", "C4", "C5", "C6", "C7")

  DD <- expand.grid(Country = country, Industry = industry)
  DD$Group <- paste(DD$Country, DD$Industry, sep = "-")
  DD <- DD[order(DD$Country), ]

  edges <- expand.grid(to = DD$Group, from = DD$Group)
  edges$Weight <- c(t(d2))

  qual_col_pals <- brewer.pal.info[brewer.pal.info$category == "qual", ]
  cols <- unlist(mapply(
    brewer.pal,
    qual_col_pals$maxcolors,
    rownames(qual_col_pals)
  ))
  Type_Cols1 <- c(
    C1 = cols[1], C2 = cols[2], C3 = cols[3], C4 = cols[4],
    C5 = cols[5], C6 = cols[6], C7 = cols[7]
  )

  sectors <- sort(unique(c(edges$from, edges$to)))
  cc <- sort(rep(country, 7))
  gg <- structure(cc, names = as.character(sectors))
  ii <- rep(industry, 11)

  output_dir <- here("Figures", "Diagnostics")
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  output_file <- file.path(output_dir, file_name)
  png(output_file, res = 1200, width = 12, height = 6, units = "in")

  circos.clear()
  chordDiagram(
    edges,
    annotationTrack = "grid",
    preAllocateTracks = list(track.height = 0.1),
    group = gg,
    grid.col = structure(
      Type_Cols1[match(as.character(ii), labels(Type_Cols1))],
      names = as.character(sectors)
    ),
    direction.type = "arrows",
    link.arr.col = c("black", rep("white", nrow(edges) - 1))
  )

  circos.trackPlotRegion(track.index = 1, panel.fun = function(x, y) {
    xlim <- get.cell.meta.data("xlim")
    ylim <- get.cell.meta.data("ylim")
    sector.name <- get.cell.meta.data("sector.index")
    ss <- strsplit(sector.name, "-")[[1]][2]
    circos.text(
      mean(xlim), ylim[1], ss,
      facing = "clockwise", niceFacing = TRUE,
      adj = c(-1.5, 0), cex = 0.5
    )
  }, bg.border = NA)

  for (i in unique(gg)) {
    highlight.sector(
      grep(i, get.all.sector.index(), value = TRUE),
      track.index = 1,
      text = i,
      text.vjust = 1,
      padding = c(-0.2, 0, -0.5, 0)
    )
  }

  dev.off()
}

make_circle(1)
make_circle(2)
