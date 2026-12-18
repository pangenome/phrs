#!/usr/bin/env Rscript
# Extended Data Fig. 1 -- replication of the Fig 4a sequence<->3D coupling across
# additional human contact assays and a second genome, all at 20 kbp, all-points
# (one dot per inter-chromosomal PHR sequence pair; single-sample, no averaging):
#   panel 1  CHM13 Hi-C        (second genome, Hi-C)
#   panel 2  HG002 Hi-C        (same genome as Fig 4a Pore-C, different assay)
#   panel 3  HG002 CiFi        (third assay; sparse, hence weaker)
# x = PHR-pair Jaccard similarity; y = mean contact per bin-pair (density, log).
# Base R only. Paths resolve from the script's location, so run from anywhere:
#   Rscript submission/scripts/figures/make_ed1_human_contacts.R
# Input  (override dir with DATA_DIR=...):
#   data/human_CHM13_hic_20000bp_seqlevel.tsv
#   data/human_HG002_hic_20000bp_seqlevel.tsv
#   data/human_HG002_cifi_20000bp_seqlevel.tsv
# Outputs (override dir with OUT_DIR=...):
#   submission/fig/ExtendedDataFigures/ED_Fig1_human_contacts.{png,pdf}

.cmd_args  <- commandArgs(trailingOnly = FALSE)
.this_file <- sub("^--file=", "", .cmd_args[grep("^--file=", .cmd_args)])
script_dir <- if (length(.this_file)) normalizePath(dirname(.this_file)) else getwd()
repo_root  <- normalizePath(file.path(script_dir, "..", "..", ".."))
data_dir <- Sys.getenv("DATA_DIR", file.path(repo_root, "data"))
out_dir  <- Sys.getenv("OUT_DIR",  file.path(repo_root, "submission/fig/ExtendedDataFigures"))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

fmt_rho <- function(x) formatC(x, format = "f", digits = 3)

sources <- list(
  list(dataset = "CHM13 Hi-C", path = file.path(data_dir, "human_CHM13_hic_20000bp_seqlevel.tsv"),
       color = "#b64b2a"),
  list(dataset = "HG002 Hi-C", path = file.path(data_dir, "human_HG002_hic_20000bp_seqlevel.tsv"),
       color = "#2a6fb6"),
  list(dataset = "HG002 CiFi", path = file.path(data_dir, "human_HG002_cifi_20000bp_seqlevel.tsv"),
       color = "#7a4fb6")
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
  list(src = src, d = d, n = nrow(d), rho = unname(ct$estimate), p = ct$p.value)
})

# Drawn at print size (1 pt in the PDF = 1 pt on the page) with st_logscatter() of fig_style.R,
# the function of Fig. 3a: same 111 pt square, text sizes, labels and axis titles. Three such
# panels do not fit one 338.6 pt text line, so a and b form the top row and c sits below a.
# The panel's dataset (caption a-c) is written above n and rho, bold, 6 pt.
source(file.path(script_dir, "fig_style.R"))
G <- st_logscatter_geom()
# In these panels the fit line runs under the text: every legend gets a white, 80% opaque
# background (st_logscatter() calls legend(); this wrapper only adds the background).
legend <- function(..., bty) graphics::legend(..., bty = "o", bg = adjustcolor("white", 0.8), box.col = NA)
plot_one <- function(it) {
  par(mar = G$mar, pty = "s")
  st_logscatter(it$d$jaccard, it$d$hic_contact_norm, it$src$color,
                "PHR-pair Jaccard similarity", "3D contact frequency", it$rho,
                legend_inset = c(0.02, 0.09))
  legend("bottomright", inset = c(0.02, 0.25), bty = "n", cex = st_cex(ST[["text"]]),
         text.font = 2, text.col = "#222222", legend = it$src$dataset)
  box(lwd = 0.75)                               # the note background covers the top frame line
}
draw <- function() {
  layout(matrix(c(1, 2, 3, 0), 2, byrow = TRUE), widths = c(G$w, G$w), heights = c(G$h, G$h))
  par(cex = 0.83, family = "sans"); st_scale(1)
  invisible(lapply(items, plot_one))
}
png(file.path(out_dir, "ED_Fig1_human_contacts.png"), width = round(2 * G$w * 600),
    height = round(2 * G$h * 600), res = 600, type = "cairo"); draw(); dev.off()
pdf(file.path(out_dir, "ED_Fig1_human_contacts.pdf"), width = 2 * G$w, height = 2 * G$h); draw(); dev.off()
cat(sprintf("device %.2f x %.2f pt, panel %.2f x %.2f pt\n", 144 * G$w, 144 * G$h, 72 * G$w, 72 * G$h))

for (it in items)
  cat(sprintf("%-12s n=%d  descriptive pointwise rho=%s\n",
              it$src$dataset, it$n, fmt_rho(it$rho)))
cat("wrote ", file.path(out_dir, "ED_Fig1_human_contacts.{png,pdf}"), "\n", sep = "")
