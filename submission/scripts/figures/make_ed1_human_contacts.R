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
       color = "#b64b2a", raise = 0, note = "above"),
  list(dataset = "HG002 Hi-C", path = file.path(data_dir, "human_HG002_hic_20000bp_seqlevel.tsv"),
       color = "#2a6fb6", raise = 0, note = "above"),
  list(dataset = "HG002 CiFi", path = file.path(data_dir, "human_HG002_cifi_20000bp_seqlevel.tsv"),
       color = "#7a4fb6", raise = 0.50, note = "topleft")       # note: "topleft" (one line, as Fig. 3a) or "above" (two lines right-aligned above the dataset name, 2026-12-18: the fit line of a and b leaves the top of the panel through the top-left note). raise: the label block of the CiFi panel sits 0.50 of the panel height higher (2026-12-18), where the fit line no longer crosses it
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
# Label boxes of a panel (n and rho; dataset name) as drawn below, in user coordinates (log10 y). The fit line and the
# top-left note must not cross them: the check stops the script otherwise, and logs how many dots lie under each box.
label_inset <- function(it) list(stats = c(0.02, 0.09 + it$src$raise), name = c(0.02, 0.25 + it$src$raise))
# The note under or beside the labels, as arguments of legend(): top-left on one line, or two lines right-aligned with its
# bottom on the top edge of the dataset-name box (needs the panel drawn, for the box height in user coordinates).
note_args <- function(it) {
  base <- list(cex = st_cex(ST[["text"]]), text.font = 3)
  if (it$src$note == "topleft") return(c(list(x = "topleft", inset = c(-0.03, -0.01), legend = "y axis: log scale; 0 shown at floor"), base))
  nm <- legend("bottomright", inset = label_inset(it)$name, plot = FALSE, cex = st_cex(ST[["text"]]), text.font = 2, legend = it$src$dataset)
  c(list(x = "bottomright", inset = c(0.02, label_inset(it)$name[2] + nm$rect$h / diff(par("usr")[3:4])),
         legend = c("y axis: log scale;", "0 shown at floor")), base)
}
check_labels <- function(it) {
  x <- it$d$jaccard; y <- it$d$hic_contact_norm; yp <- pmax(y, min(y[y > 0]) / 2); ly <- log10(yp)
  fit <- lm(ly ~ x); I <- label_inset(it)
  box_of <- function(r) c(l = r$rect$left, r = r$rect$left + r$rect$w, b = r$rect$top - r$rect$h, t = r$rect$top)
  B <- list(stats = box_of(legend("bottomright", inset = I$stats, plot = FALSE, cex = st_cex(ST[["text"]]),
                                  legend = c(sprintf("n = %s PHR pairs", format(it$n, big.mark = ",")), sprintf("Spearman rho = %s", fmt_rho(it$rho))))),
            name = box_of(legend("bottomright", inset = I$name, plot = FALSE, cex = st_cex(ST[["text"]]), text.font = 2,
                                 legend = it$src$dataset)),
            note = box_of(do.call(legend, c(note_args(it), plot = FALSE))))
  for (k in c("stats", "name", "note")) {
    b <- B[[k]]; xs <- seq(max(b[["l"]], min(x)), min(b[["r"]], max(x)), length.out = 400)
    fy <- predict(fit, data.frame(x = xs)); cross <- any(fy >= b[["b"]] & fy <= b[["t"]])
    under <- sum(x >= b[["l"]] & x <= b[["r"]] & ly >= b[["b"]] & ly <= b[["t"]])
    cat(sprintf("%-12s %-5s box y %.2f..%.2f (log10), fit line crosses: %s, dots under the box: %d of %d\n",
                it$src$dataset, k, b[["b"]], b[["t"]], cross, under, it$n))
    if (cross) stop(it$src$dataset, ": fit line crosses the ", k, " label box")
  }
  if (B$name[["t"]] > B$note[["b"]] + 1e-6 && B$name[["r"]] > B$note[["l"]] && B$name[["l"]] < B$note[["r"]] && B$name[["b"]] < B$note[["t"]])
    stop(it$src$dataset, ": name box overlaps the note")
  if (it$src$note == "above" && B$note[["t"]] > par("usr")[4] + 1e-6) stop(it$src$dataset, ": note box leaves the panel")
}
plot_one <- function(it) {
  par(mar = G$mar, pty = "s"); I <- label_inset(it)
  st_logscatter(it$d$jaccard, it$d$hic_contact_norm, it$src$color,
                "PHR-pair Jaccard similarity", "3D contact frequency", it$rho,
                legend_inset = I$stats, note = it$src$note == "topleft")
  if (it$src$note != "topleft") do.call(legend, c(note_args(it), list(bty = "o", bg = adjustcolor("white", 0.8), box.col = NA, text.col = "#000000")))
  legend("bottomright", inset = I$name, bty = "o", bg = adjustcolor("white", 0.8), box.col = NA, cex = st_cex(ST[["text"]]),
         text.font = 2, text.col = "#222222", legend = it$src$dataset)
  box(lwd = 0.75)                               # the note background covers the top frame line
  check_labels(it)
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
