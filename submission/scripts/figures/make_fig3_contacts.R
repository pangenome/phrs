#!/usr/bin/env Rscript
# Fig. 3: contacts between PHRs of different chromosomes. a, direction of the two pieces of a contact. b, density of certain contacts between similar arms against the others, by map and group of ends. c, the same ratio next to the PHRs.
# Rscript submission/scripts/figures/make_fig3_contacts.R [DIR [FIG_STYLE_R [OUT_PREFIX]]] from the repo root (DIR holds direction.tsv, ratio.tsv and near.tsv, made by submission/scripts/source_data/make_source_data_fig3.py. Writes OUT_PREFIX.pdf and .png)
a <- commandArgs(TRUE); a <- c(a, c("data/final33/fig3_contacts", "submission/scripts/figures/fig_style.R", "submission/fig/MainFigures/Fig3_contacts")[seq_len(3) > length(a)]); source(a[2])
M <- c("four maps", "hg002hic", "chm13", "porec", "cifi"); LAB <- c("four maps" = "Four maps", hg002hic = "HG002 Hi-C", chm13 = "CHM13 Hi-C", porec = "HG002 Pore-C", cifi = "HG002 CiFi"); COL <- c("four maps" = "#111111", hg002hic = "#2a6fb6", chm13 = "#b64b2a", porec = "#007a78", cifi = "#7a4fb6")
d <- read.delim(file.path(a[1], "direction.tsv")); r <- read.delim(file.path(a[1], "ratio.tsv")); near <- read.delim(file.path(a[1], "near.tsv"))
frame_ <- function(xlim, ylim, xat, xlab, rows, y, log = "", xl = as.character(xat)) {
  plot(NA, xlim = xlim, ylim = ylim, axes = FALSE, xlab = "", ylab = "", log = log, xaxs = "i", yaxs = "i"); abline(v = xat, col = "#e6e6e6", lwd = 0.5); L <- st_lines(rows, xl); tcl <- -.pl(ST[["tick_len"]]) * .lu() / (par("cin")[2] * par("cex"))
  axis(1, at = xat, labels = FALSE, tcl = tcl, mgp = c(0, L$tx, 0)); mtext(xl, side = 1, at = xat, line = L$tx, padj = 0, cex = st_cex(ST[["tick"]]) * par("cex")); mtext(xlab, side = 1, line = L$x, padj = 0, cex = st_cex(ST[["title"]]) * par("cex"))
  mtext(rows, side = 2, at = y, line = L$t - .pl(1), las = 1, cex = st_cex(ST[["tick"]]) * par("cex")); box(lwd = 0.75)
}
point <- function(x, lo, hi, y, col, pch, bg = col) { if (!is.na(lo) && !is.na(hi)) segments(lo, y, hi, y, col = col, lwd = 1); points(x, y, pch = pch, col = col, bg = bg, cex = st_cex(5), lwd = 0.75) }
draw <- function() {
  layout(rbind(1:2, c(3, 0)), widths = c(162, 174), heights = c(150, 138)); par(cex = 0.83, family = "sans"); st_scale(1); m <- st_mar("HG002 Pore-C", "0", top_pt = 26, right_pt = 5)
  # a
  par(mar = m); k <- M[-1]; y <- rev(seq_along(k)); frame_(c(-6, 106), c(.4, length(k) + 1.7), c(0, 25, 50, 75, 100), "Contacts with the same direction (%)", LAB[k], y); abline(v = 50, lty = 2, lwd = 0.75, col = "#555555")
  for (i in seq_along(k)) { u <- d[d$map == k[i] & d$kind != "certain", ]; v <- d[d$map == k[i] & d$kind == "certain", ]; point(u$same_pct, u$same_pct - 1.96 * u$se, u$same_pct + 1.96 * u$se, y[i], COL[k[i]], 21, "white"); point(v$same_pct, v$same_pct - 1.96 * v$se, v$same_pct + 1.96 * v$se, y[i], COL[k[i]], 21) }
  mtext(c("uncut piece\n(Hi-C)", "ligation", "uncut piece\n(Pore-C, CiFi)"), side = 3, at = c(0, 50, 100), line = .pl(2), cex = st_cex(ST[["small"]]) * par("cex"), adj = c(0.2, .5, 0.8), padj = 0)
  legend("top", legend = c("one chromosome explains the contact", "no single chromosome explains it"), pch = 21, pt.bg = c("white", "#555555"), col = "#555555", pt.cex = st_cex(5), cex = st_cex(ST[["small"]]), bg = "white", box.col = "white", box.lwd = .1, inset = .012, y.intersp = .85)
  # b
  par(mar = m); y <- rev(seq_along(M)); xat <- c(.5, 1, 2, 4, 8, 16); frame_(c(.36, 20), c(.4, length(M) + 2.1), xat, "Contact density ratio", LAB[M], y, "x", as.character(xat)); abline(v = 1, lty = 2, lwd = 0.75, col = "#555555")
  G <- c("all chromosome ends", "without acrocentric short arms", "also without X and Y"); P <- c(21, 22, 24)
  for (i in seq_along(M)) for (g in 0:2) { u <- r[r$map == M[i] & r$left_out == g, ]; point(u$ratio, max(u$low, .36), min(u$high, 20), y[i] + c(.22, 0, -.22)[g + 1], COL[M[i]], P[g + 1], c(COL[M[i]], "white", "white")[g + 1]) }
  legend("top", legend = G, pch = P, pt.bg = c("#555555", "white", "white"), col = "#555555", pt.cex = st_cex(5), cex = st_cex(ST[["small"]]), bg = "white", box.col = "white", box.lwd = .1, inset = .012, ncol = 1, y.intersp = .85)
  # c
  N <- unique(near$place); par(mar = st_mar("inside, unambiguous arm", "0", top_pt = 14, right_pt = 5)); y <- rev(seq_along(N)); xat <- c(.5, 1, 2, 4, 8); frame_(c(.36, 10), c(.4, length(N) + .6), xat, "Contact density ratio", N, y, "x"); abline(v = 1, lty = 2, lwd = 0.75, col = "#555555"); abline(h = y[2] - .5, lwd = .5, col = "#999999")
  for (i in seq_along(N)) for (g in 0:2) { u <- near[near$place == N[i] & near$left_out == g, ]; point(u$ratio, max(u$low, .36), min(u$high, 10), y[i] + c(.22, 0, -.22)[g + 1], COL["four maps"], P[g + 1], c("#111111", "white", "white")[g + 1]) }
}
pdf(paste0(a[3], ".pdf"), width = 336 / 72, height = 288 / 72, useDingbats = FALSE); draw(); invisible(dev.off()); png(paste0(a[3], ".png"), width = 336 / 72 * 400, height = 288 / 72 * 400, res = 400, type = "cairo"); draw(); invisible(dev.off())
