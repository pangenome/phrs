#!/usr/bin/env Rscript
# Main Figure 4c -- mouse meiotic Hi-C, all-points (per-PHR-pair), 20 kbp, 1 Mb flank.
# Left: zygotene scatter, one dot per inter-chromosomal mouse PHR sequence pair
#       (length-normalised Hi-C contact vs PHR Jaccard; no averaging, as Fig 4a).
# Right: per-stage pointwise Spearman trajectory, the SAME per-PHR-pair
#       statistic computed here from the four stage files. At 20 kbp it is
#       strongest at zygotene (rho 0.614) and lowest at diplotene (rho 0.245);
#       reported as descriptive point estimates, no formal stage-contrast test.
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

# the four-stage meiotic scheme is a vendored standalone figure (telomere bouquet
# at zygotene, chiasmata at diplotene); embed it under the stage trajectory.
draw_meiosis <- function() {
  img <- png::readPNG(file.path(out_dir, "Fig4d_meiosis_stages.png"))
  asp <- dim(img)[1] / dim(img)[2]                # image height/width
  plot(NA, xlim = c(0, 1), ylim = c(0, 1), axes = FALSE, xlab = "", ylab = "",
       xaxs = "i", yaxs = "i")
  pin <- par("pin"); pasp <- pin[2] / pin[1]      # panel height/width (inches)
  imgH <- asp / pasp                              # image height in y-units if it fills width
  if (imgH <= 1) { yb <- (1 - imgH) / 2; rasterImage(img, 0, yb, 1, yb + imgH) }
  else { imgW <- pasp / asp; xb <- (1 - imgW) / 2; rasterImage(img, xb, 0, xb + imgW, 1) }
}

# Drawn at print size (1 pt in the PDF = 1 pt on the page) with fig_style.R. Left: the scatter of
# Fig. 3a (st_logscatter, same size). Right: the per-stage rho, its frame as wide as the scatter
# square, so the Fig. 3b matrix square sits above it; below it the four-stage scheme.
source(file.path(script_dir, "fig_style.R"))
G <- st_logscatter_geom()
RY <- c("0.7", "0.2")                                     # widest y labels of the stage panel
RG <- local({ pdf(NULL, width = 7, height = 7); par(cex = 0.83, family = "sans"); st_scale(1)
              m <- st_mar(RY, "0"); dev.off(); m })
WR <- (RG[2] + RG[4]) * G$lu + ST_Q                       # right column width (inches)
HR <- 0.62 * G$h                                          # stage panel height, scheme below

draw <- function() {
  layout(matrix(c(1, 1, 2, 3), nrow = 2), widths = c(G$w, WR), heights = c(HR, G$h - HR))
  par(cex = 0.83, family = "sans"); st_scale(1)
  par(mar = G$mar, pty = "s")
  st_logscatter(d$jaccard, d$hic_contact_norm, "#1f77b4",
                "PHR-pair Jaccard similarity", "Zygotene 3D contact frequency", rho)

  # top-right: per-stage rho
  par(mar = RG, pty = "m")
  plot(seq_len(nrow(stages)), stages$rho, type = "n", axes = FALSE, xlab = "", ylab = "",
       xlim = c(0.68, nrow(stages) + 0.32), ylim = c(0.13, 0.72))
  lines(seq_len(nrow(stages)), stages$rho, lwd = 1, col = "#111111")
  points(seq_len(nrow(stages)), stages$rho, pch = 21, bg = "#1f77b4", col = "#111111", cex = st_cex(7))
  box(lwd = 0.75)
  st_axes(seq_len(nrow(stages)), seq(0.2, 0.7, 0.1), "Meiotic prophase stage", "Spearman rho",
          xlabels = unname(stage_keys[levels(stages$stage)]), ylabels = format(seq(0.2, 0.7, 0.1)),
          ylabels_w = RY)
  text(seq_len(nrow(stages)) + c(-0.14, 0, 0, 0), stages$rho + c(0.06, 0.06, 0.06, -0.065),
       sprintf("%.3f", stages$rho), cex = st_cex(ST[["text"]]), xpd = NA)

  # bottom-right: four-stage meiotic scheme, as wide as the stage frame
  par(mar = c(0, RG[2], 0.2, RG[4]))
  draw_meiosis()
}

png(file.path(out_dir, "Fig3c_mouse_zygotene.png"), width = round((G$w + WR) * 600),
    height = round(G$h * 600), res = 600, type = "cairo"); draw(); dev.off()
pdf(file.path(out_dir, "Fig3c_mouse_zygotene.pdf"), width = G$w + WR, height = G$h); draw(); dev.off()
cat(sprintf("device %.3f x %.3f in\n", G$w + WR, G$h))

cat(sprintf("mouse zygotene  n=%d  descriptive pointwise rho=%s\n", n, fmt_rho(rho)))
cat("wrote ", file.path(out_dir, "Fig3c_mouse_zygotene.{png,pdf}"), "\n", sep = "")
