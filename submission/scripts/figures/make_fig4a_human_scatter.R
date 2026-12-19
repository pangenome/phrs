#!/usr/bin/env Rscript
# Main Figure 4a -- HG002 Pore-C: one dot per inter-chromosomal PHR sequence pair
# (single-sample: HG002's own PHRs vs its own contact), 20 kbp.
# x = PHR-pair Jaccard similarity; y = length-normalized 3D contact (log).
# CHM13 Hi-C is now the companion Extended Data figure (make_ed1_chm13_hic.R);
# the full 2-panel HG002+CHM13 version is kept in
# _backup/make_fig4a_human_scatter_full.R.
# Base R only. Paths resolve from the script's location, so run from anywhere:
#   Rscript submission/scripts/figures/make_fig4a_human_scatter.R
# Input  (override dir with DATA_DIR=...):
#   data/human_HG002_porec_20000bp_seqlevel.tsv
#   columns: ... chr_a arm_a chr_b arm_b ... jaccard hic_contact_raw hic_contact_norm hic_bins
# Outputs (override dir with OUT_DIR=...):
#   submission/fig/MainFigures/Fig3a_human_scatter.{png,pdf}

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

sources <- list(
  list(dataset = "HG002 Pore-C 20 kbp",
       path = file.path(data_dir, "human_HG002_porec_20000bp_seqlevel.tsv"),
       color = "#007a78")
)

load_seq_pair <- function(path) {
  d <- read.delim(path, sep = "\t", header = TRUE, check.names = FALSE,
                  stringsAsFactors = FALSE)
  d <- d[d$chr_a != d$chr_b, ]                                   # inter-chromosomal only
  d[!is.na(d$jaccard) & !is.na(d$hic_contact_norm), ]
}

items <- lapply(sources, function(src) {
  d  <- load_seq_pair(src$path)
  ct <- suppressWarnings(cor.test(d$jaccard, d$hic_contact_norm,
                                  method = "spearman", exact = FALSE))
  list(src = src, d = d, n = nrow(d),
       rho = unname(ct$estimate), p = ct$p.value)
})

# Drawn at print size (1 pt in the PDF = 1 pt on the page, so paper.tex includes it unscaled)
# with st_logscatter() of fig_style.R, the same function as the left panel of Fig. 3c.
source(file.path(script_dir, "fig_style.R"))
G <- st_logscatter_geom()
# The note "y axis: log scale; 0 shown at floor" is two lines right-aligned above the n and rho box (2026-12-18): on one line
# at the top left it ran under the fit line, which leaves the top of the panel at x about 0.95. The check stops the script if the
# fit line crosses the stats or note box, and logs how many dots lie under each box.
STATS_INSET <- c(0.02, 0.09)
check_boxes <- function(it) {
  x <- it$d$jaccard; y <- it$d$hic_contact_norm; yp <- pmax(y, min(y[y > 0]) / 2); ly <- log10(yp); fit <- lm(ly ~ x)
  B <- list(stats = stats_box(it), note = note_box(it))
  for (k in names(B)) {
    b <- B[[k]]; xs <- seq(max(b[["l"]], min(x)), min(b[["r"]], max(x)), length.out = 400)
    fy <- predict(fit, data.frame(x = xs)); cross <- any(fy >= b[["b"]] & fy <= b[["t"]])
    under <- sum(x >= b[["l"]] & x <= b[["r"]] & ly >= b[["b"]] & ly <= b[["t"]])
    cat(sprintf("%-20s %-5s box y %.2f..%.2f (log10), fit line crosses: %s, dots under the box: %d of %d\n",
                it$src$dataset, k, b[["b"]], b[["t"]], cross, under, it$n))
    if (cross) stop(it$src$dataset, ": fit line crosses the ", k, " box")
  }
  if (B$note[["t"]] > par("usr")[4] + 1e-6) stop(it$src$dataset, ": note box leaves the panel")
}
box_of <- function(r) c(l = r$rect$left, r = r$rect$left + r$rect$w, b = r$rect$top - r$rect$h, t = r$rect$top)
stats_args <- function(it) list(x = "bottomright", inset = STATS_INSET, cex = st_cex(ST[["text"]]),
  legend = c(sprintf("n = %s PHR pairs", format(it$n, big.mark = ",")), sprintf("Spearman rho = %s", fmt_rho(it$rho))))
stats_box <- function(it) box_of(do.call(legend, c(stats_args(it), plot = FALSE)))
note_args <- function(it) list(x = "bottomright", inset = c(STATS_INSET[1], STATS_INSET[2] + (stats_box(it)[["t"]] - stats_box(it)[["b"]]) / diff(par("usr")[3:4])),
  cex = st_cex(ST[["text"]]), text.font = 3, legend = c("y axis: log scale;", "0 shown at floor"))
note_box <- function(it) box_of(do.call(legend, c(note_args(it), plot = FALSE)))
draw <- function() {
  par(cex = 0.83, family = "sans", mar = G$mar, pty = "s"); st_scale(1)
  it <- items[[1]]
  st_logscatter(it$d$jaccard, it$d$hic_contact_norm, it$src$color,
                "PHR-pair Jaccard similarity", "3D contact frequency", it$rho, legend_inset = STATS_INSET, note = FALSE)
  do.call(legend, c(note_args(it), list(bty = "o", bg = adjustcolor("white", 0.8), box.col = NA)))
  box(lwd = 0.75)
  check_boxes(it)
}
png(file.path(out_dir, "Fig3a_human_scatter.png"),
    width = round(G$w * 600), height = round(G$h * 600), res = 600, type = "cairo"); draw(); dev.off()
pdf(file.path(out_dir, "Fig3a_human_scatter.pdf"), width = G$w, height = G$h); draw(); dev.off()
cat(sprintf("device %.3f x %.3f in, mar %s\n", G$w, G$h, paste(round(G$mar, 2), collapse = " ")))

for (it in items)
  cat(sprintf("%-20s n=%d  descriptive pointwise rho=%s\n",
              it$src$dataset, it$n, fmt_rho(it$rho)))
cat("wrote ", file.path(out_dir, "Fig3a_human_scatter.{png,pdf}"), "\n", sep = "")
