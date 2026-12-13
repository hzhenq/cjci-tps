# ============================================================
# helpers.R — Shared ggplot2 theme and semantic palette helpers
# for cJCI-TPS publication figures
# ============================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(dplyr)
  library(tidyr)
})

find_repo_root <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0) {
    script_dir <- dirname(normalizePath(sub("^--file=", "", file_arg[1])))
    cand <- normalizePath(file.path(script_dir, "..", ".."), mustWork = FALSE)
    if (file.exists(file.path(cand, "pyproject.toml"))) return(cand)
  }
  d <- normalizePath(getwd())
  for (i in 1:6) {
    if (file.exists(file.path(d, "pyproject.toml"))) return(d)
    pd <- dirname(d)
    if (pd == d) break
    d <- pd
  }
  normalizePath(getwd())
}

cjci_theme <- function(base_size = 11) {
  theme_bw(base_size = base_size) +
    theme(
      panel.grid.major = element_line(color = "grey88", linewidth = 0.3),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5),
      axis.text = element_text(colour = "black", size = base_size * 0.85),
      axis.title = element_text(size = base_size * 1.0),
      strip.background = element_rect(fill = "grey93", colour = "black"),
      strip.text = element_text(size = base_size * 0.9, face = "bold"),
      legend.title = element_text(size = base_size * 0.8),
      legend.text = element_text(size = base_size * 0.8),
      plot.title = element_text(size = base_size * 1.1, face = "plain")
    )
}

C <- c(
  ours       = "#E64B35",
  ours_light = "#F7B6A2",
  contrast   = "#8491B4",
  nonfocus   = "#C9CED8",
  discrepant = "#B07AA1",
  comparator = "#4DBBD5",
  dir_pos    = "#7FA1C9",
  dir_neg    = "#27456B"
)

dir_cols <- c(
  "Positive" = C[["dir_pos"]],
  "Negative" = C[["dir_neg"]],
  "TRUE"     = C[["dir_pos"]],
  "FALSE"    = C[["dir_neg"]],
  "Up"       = C[["dir_pos"]],
  "Down"     = C[["dir_neg"]]
)
