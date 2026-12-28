#!/usr/bin/env Rscript
# Fig 5 panel B -- identity-crossover zoom(s) for detected exchange events.
# Default run writes the chosen 9q/3q panel as the paper asset
# fig/MainFigures/Fig5B_zoom9q3q.{pdf,png}. Passing --out=<dir> instead writes a
# review PNG per candidate (Fig5B_zoom_<id>.png) for choosing among events.
# Along a query subtelomere, plot best-match sequence identity to its own
# chromosome (same_chrom winner) versus to the donor / best non-homologous
# chromosome (interchrom winner). The dip in own-chromosome identity across the
# called tract, where the donor stays near-identical, is the exchange signal.
# Reads the vendored 10:10 IMPG class-winner tables.
# Naming follows PEDIGREE_NAMING.md: PAN027 = SELF (focal), PAN011 = DAD,
# PAN010 = MOM, PAN028 = KID, KID's father = PARTNER (unsampled). The retired
# KID-side panel (21p/4p) is not built: it was called on KID's paternal copy.
# Environment (defaults = the panel of the paper, released v1.3.1 and corrected v1.3.2; the shifts are 0 when a table is given): FIG5_ZOOM_REL / FIG5_ZOOM_CORR (released / corrected class winners),
# FIG5_ZOOM_SHIFT (bp added to the 9q3q window and tract, v1.1 -> the drawn coordinates, e.g. 7731 for v1.3.1),
# FIG5_ZOOM_REL_SHIFT / FIG5_ZOOM_CORR_SHIFT (bp added to each table's positions to reach the drawn coordinates),
# FIG5_ZOOM_OUTDIR (where the canonical panel is written, default submission/fig/MainFigures).

suppressPackageStartupMessages({library(ggplot2); library(data.table)})

.args <- commandArgs(trailingOnly = FALSE)
.f    <- sub("^--file=", "", .args[grep("^--file=", .args)])
root  <- if (length(.f)) normalizePath(file.path(dirname(.f), "..", "..", "..")) else getwd()
mfig  <- file.path(root, "submission/fig/MainFigures")
rarg  <- .args[grep("^--out=", .args)]
REVIEW <- length(rarg) > 0
env <- function(k, d) { v <- Sys.getenv(k); if (nzchar(v)) v else d }
mfig  <- env("FIG5_ZOOM_OUTDIR", mfig)
outdir <- if (REVIEW) sub("^--out=", "", rarg) else mfig
final <- !nzchar(paste0(Sys.getenv("FIG5_ZOOM_REL"), Sys.getenv("FIG5_ZOOM_CORR")))
pat <- env("FIG5_ZOOM_REL", file.path(root, "data/fig5_rel131_PAN027pat_vs_PAN011_joint.class_winners.impg_similarity.tsv.gz"))
pat11 <- env("FIG5_ZOOM_REL", file.path(root, "data/fig5_PAN027pat_vs_PAN011_joint.class_winners.impg_similarity.tsv.gz"))   # v1.1, the coordinates of the two other review candidates
p28 <- file.path(root, "data/fig5_PAN028mat_vs_PAN027_joint.class_winners.impg_similarity.tsv.gz")
# the same comparison on the corrected assemblies (whole chromosomes, 10:10 filter; scripts/pedigree/fig5_v131_check/wholecmp)
patc <- env("FIG5_ZOOM_CORR", file.path(root, "data/fig5_v132_PAN027pat_vs_PAN011_joint.class_winners.impg_similarity.tsv.gz"))
SH <- as.numeric(env("FIG5_ZOOM_SHIFT", if (final) "7731" else "0")); RSH <- as.numeric(env("FIG5_ZOOM_REL_SHIFT", "0")); CSH <- as.numeric(env("FIG5_ZOOM_CORR_SHIFT", if (final) "67" else "0"))
cat("zoom inputs: released", pat, "shift", RSH, "; corrected", patc, "shift", CSH, "; 9q3q window shift", SH, "\n")
TEXT <- "#202124"; GREY <- "#6f6f6f"
# Print size (1 pt in the PDF = 1 pt on the page; paper.tex sets it at 195 pt): text sizes of
# submission/scripts/figures/fig_style.R (axis titles 7 pt, ticks, legend and labels 6 pt); line and
# point sizes are the former ones times K, the scale at which the former 6.6 in panel was printed.
W_IN <- 195 / 72; H_IN <- W_IN * 3.0 / 6.6; K <- W_IN / 6.6

cfgs <- list(
  list(id="9q3q", file=pat, corr=patc, qchr="chr9",  lo=136130000 + SH, hi=136190000 + SH, tlo=136168000 + SH, thi=136188000 + SH, fsh=RSH, csh=CSH,
       donor="other chr.", own="chr9q released", owncorr="chr9q corrected", legend="PAN011:",  col="#D95F02", ylo=0.97, xlab="PAN027 paternal chr9q position (Mb)",  tract="former tract, 20 kb"),
  list(id="5q1p", file=pat11, qchr="chr5",  lo=182020000, hi=182100000, tlo=182052000, thi=182080000,
       donor="1p/5q ancestral homology", own="DAD.h1.chr5q (homolog)",  col="#1F77B4", ylo=0.95, xlab="SELF.p.chr5q position (Mb)",  tract="1p/5q ancestral homology, 28 kb"),
  list(id="PAR1", file=pat11, qchr="chrX",  lo=0,        hi=200000,    tlo=14000,     thi=156000,
       donor="DAD chrY",  own="DAD chrX",  col="#E7298A", ylo=0.20, xlab="SELF.p.chrX PAR1 position (Mb)", tract="PAR1, 138 kb")
)

build <- function(cfg) {
  fsh <- if (is.null(cfg$fsh)) 0 else cfg$fsh; csh <- if (is.null(cfg$csh)) 0 else cfg$csh
  dt <- fread(cmd = sprintf("zcat %s", shQuote(cfg$file)))[, `:=`(start = start + fsh, end = end + fsh)]
  d  <- dt[query_chrom == cfg$qchr & start >= cfg$lo & end <= cfg$hi,
           .(mid = (start + 1000) / 1e6, winner_class, id = estimated.identity)]
  d[, series := ifelse(winner_class == "same_chrom", cfg$own, cfg$donor)]
  lev <- c(cfg$donor, cfg$own); COL <- setNames(c(cfg$col, GREY), lev)
  if (!is.null(cfg$corr)) {  # corrected assemblies: their same-chromosome series is added, the donor series is taken from them
    dc <- fread(cmd = sprintf("zcat %s", shQuote(cfg$corr)))[, `:=`(start = start + csh, end = end + csh)][query_chrom == cfg$qchr & start >= cfg$lo & end <= cfg$hi,
            .(mid = (start + 1000) / 1e6, winner_class, id = estimated.identity)]
    dc[, series := ifelse(winner_class == "same_chrom", cfg$owncorr, cfg$donor)]
    d <- rbind(d[series == cfg$own], dc); lev <- c(cfg$donor, cfg$own, cfg$owncorr)
    COL <- setNames(c(cfg$col, GREY, "#1F77B4"), lev)
  }
  d$series <- factor(d$series, levels = lev)
  yann <- cfg$ylo + 0.05 * (1 - cfg$ylo)
  ggplot(d, aes(mid, id, color = series)) +
    annotate("rect", xmin = cfg$tlo/1e6, xmax = cfg$thi/1e6, ymin = -Inf, ymax = Inf,
             fill = cfg$col, alpha = 0.08) +
    annotate("text", x = (cfg$tlo + cfg$thi)/2/1e6, y = yann,
             label = cfg$tract, size = 6 / .pt, color = cfg$col, fontface = "bold") +
    geom_line(linewidth = 0.9 * K) + geom_point(size = 1.7 * K) +
    scale_color_manual(values = COL, name = cfg$legend) +
    scale_y_continuous("best-match\nidentity", limits = c(cfg$ylo, 1.002)) +
    scale_x_continuous(cfg$xlab) +
    theme_classic(base_size = 7, base_line_size = 16 / 22 * K) +
    theme(legend.position = "bottom", legend.direction = "horizontal", legend.margin = margin(0, 0, 0, 0),
          legend.key.height = unit(15 * K, "pt"), legend.key.width = unit(7, "pt"), legend.background = element_blank(),
          legend.key.spacing.x = unit(2, "pt"),
          legend.text = element_text(size = 6, color = TEXT, margin = margin(l = 1.5)), legend.title = element_text(size = 6, color = TEXT),
          axis.title = element_text(size = 7, color = TEXT),
          axis.title.x = element_text(margin = margin(t = 2.5)), axis.title.y = element_text(margin = margin(r = 2.5)),
          axis.text  = element_text(size = 6, color = TEXT), axis.ticks.length = unit(2, "pt"),
          plot.margin = margin(8, 12, 6, 6) * K)
}

if (REVIEW) {
  for (cfg in cfgs) {
    ggsave(file.path(outdir, sprintf("Fig5B_zoom_%s.png", cfg$id)), build(cfg),
           width = 6.6, height = 3.0, dpi = 300, bg = "white")
    cat("wrote review", cfg$id, "\n")
  }
} else {
  p <- build(cfgs[[1]])   # 9q/3q is the chosen paper panel
  ggsave(file.path(mfig, "Fig5B_zoom9q3q.pdf"), p, width = W_IN, height = H_IN, bg = "white")
  ggsave(file.path(mfig, "Fig5B_zoom9q3q.png"), p, width = W_IN, height = H_IN, dpi = 732, bg = "white")
  cat("wrote canonical", file.path(mfig, "Fig5B_zoom9q3q.{pdf,png}"), "\n")
}
