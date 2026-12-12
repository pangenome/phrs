#!/usr/bin/env Rscript
# Main Figure 4c -- mouse meiotic Hi-C, all-points (per-PHR-pair), 20 kbp, 1 Mb flank.
# Left: zygotene scatter, one dot per inter-chromosomal mouse PHR sequence pair
#       (length-normalised Hi-C contact vs PHR Jaccard; no averaging, as Fig 4a).
# The per-stage trajectory and the meiosis scheme were removed on 2026-12-11: the mouse shared
#       sequence is satellite, so the paper no longer compares stages (Erik, user option 1).
#       The four stage files are still read to log the per-stage rho.
# Base R only. Paths resolve from the script's location, so run from anywhere:
#   Rscript submission/scripts/figures/make_fig4c_mouse_zygotene.R
# Input  (override dir with DATA_DIR=...):
#   data/mouse_{leptotene,zygotene,pachytene,diplotene}_phr_20000bp_seqlevel.tsv
#   columns: ... chr_a arm_a chr_b arm_b ... jaccard hic_contact_raw hic_contact_norm hic_bins
# Output (override dir with OUT_DIR=...):
#   submission/fig/MainFigures/Fig3c_mouse_zygotene.{png,pdf}

# Resolve the repo root from this script's own location
# (submission/scripts/figures/), so it runs from any working directory.
.cmd_args  <- commandArgs(trailingOnly = FALSE)
.this_file <- sub("^--file=", "", .cmd_args[grep("^--file=", .cmd_args)])
script_dir <- if (length(.this_file)) normalizePath(dirname(.this_file)) else getwd()
repo_root  <- normalizePath(file.path(script_dir, "..", "..", ".."))
data_dir <- Sys.getenv("DATA_DIR", file.path(repo_root, "data"))
out_dir  <- Sys.getenv("OUT_DIR",  file.path(repo_root, "submission/fig/MainFigures"))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

fmt_rho <- function(x) formatC(x, format = "f", digits = 3)

RES <- "20000bp"   # per-PHR-pair contacts at 20 kbp (1 Mb flank)
stage_keys <- c(lepto = "leptotene", zygo = "zygotene",
                pachy = "pachytene", diplo = "diplotene")
load_stage <- function(s) {
  d <- read.delim(file.path(data_dir,
                  sprintf("mouse_%s_phr_%s_seqlevel.tsv", s, RES)),
                  sep = "\t", header = TRUE, check.names = FALSE,
                  stringsAsFactors = FALSE)
  d[d$chr_a != d$chr_b & !is.na(d$jaccard) & !is.na(d$hic_contact_norm), ]
}
dl  <- lapply(stage_keys, load_stage)
cts <- lapply(dl, function(d) suppressWarnings(
         cor.test(d$jaccard, d$hic_contact_norm, method = "spearman", exact = FALSE)))

# per-stage trajectory = the same per-PHR-pair Spearman, one value per stage
stages <- data.frame(
  stage = factor(names(stage_keys), levels = names(stage_keys)),
  rho   = vapply(cts, function(c) unname(c$estimate), numeric(1)))

# zygotene is the left-hand scatter
d   <- dl[["zygo"]]
ct  <- cts[["zygo"]]
rho <- unname(ct$estimate); n <- nrow(d)

draw <- function() {
  # cex 0.83 = the size R gave this panel inside the old 2 x 2 layout, so fonts stay as before
  par(mar = c(5.6, 5.8, 1.4, 1.0), mgp = c(3.6, 1.0, 0), family = "sans", pty = "s", cex = 0.83)

  # left: all-points zygotene scatter (no title; inset stats bottom-right as in 4a)
  x <- d$jaccard; y <- d$hic_contact_norm
  pos <- y[y > 0]; floor_y <- if (length(pos)) min(pos) / 2 else 1e-9
  y_plot <- pmax(y, floor_y)
  plot(x, y_plot, log = "y", pch = 21, xlim = c(0, 1),
       bg = adjustcolor("#1f77b4", alpha.f = 0.22),
       col = adjustcolor("#1f1f1f", alpha.f = 0.12), lwd = 0.25, cex = 0.6,
       xlab = "PHR-pair Jaccard similarity",
       ylab = "Zygotene 3D contact frequency",
       main = "", cex.lab = 1.92, cex.axis = 1.68)
  grid(col = "#e6e6e6", lwd = 0.7)
  if (length(unique(x)) > 2) {
    fit <- lm(log10(y_plot) ~ x)
    xs <- seq(min(x), max(x), length.out = 100)
    lines(xs, 10 ^ predict(fit, data.frame(x = xs)), col = "#111111", lwd = 1.35)
  }
  legend("bottomright", inset = c(0.02, 0.04), bty = "n", cex = 1.6,
         text.col = "#222222",
         legend = c(sprintf("n = %s PHR pairs", format(n, big.mark = ",")),
                    sprintf("Spearman rho = %s",
                            fmt_rho(rho))))
  legend("topleft", legend = "y axis: log scale; 0 shown at floor", bty = "n",
         cex = 1.45, text.col = "black", text.font = 3, inset = c(-0.04, -0.01))

}

png(file.path(out_dir, "Fig3c_mouse_zygotene.png"),
    width = 900, height = 900, res = 180, type = "cairo"); draw(); dev.off()
pdf(file.path(out_dir, "Fig3c_mouse_zygotene.pdf"),
    width = 5.0, height = 5.0); draw(); dev.off()

cat(sprintf("mouse zygotene  n=%d  descriptive pointwise rho=%s\n", n, fmt_rho(rho)))
cat("per-stage rho (logged only): ", paste(sprintf("%s %s", stages$stage, fmt_rho(stages$rho)), collapse = ", "), "\n", sep = "")
cat("wrote ", file.path(out_dir, "Fig3c_mouse_zygotene.{png,pdf}"), "\n", sep = "")
