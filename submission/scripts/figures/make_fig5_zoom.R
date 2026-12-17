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
# Environment (defaults = the v1.1 panel): FIG5_ZOOM_REL / FIG5_ZOOM_CORR (released / corrected class winners),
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
pat <- env("FIG5_ZOOM_REL", file.path(root, "data/fig5_PAN027pat_vs_PAN011_joint.class_winners.impg_similarity.tsv.gz"))
p28 <- file.path(root, "data/fig5_PAN028mat_vs_PAN027_joint.class_winners.impg_similarity.tsv.gz")
# the same comparison on the final corrected v1.1 assemblies (18:18 filter, 2 Mb query pieces; scripts/pedigree/fig5_v131_check)
patc <- env("FIG5_ZOOM_CORR", file.path(root, "data/fig5_corrected_v11_PAN027pat_vs_PAN011_joint.class_winners.impg_similarity.tsv.gz"))
SH <- as.numeric(env("FIG5_ZOOM_SHIFT", "0")); RSH <- as.numeric(env("FIG5_ZOOM_REL_SHIFT", "0")); CSH <- as.numeric(env("FIG5_ZOOM_CORR_SHIFT", "0"))
cat("zoom inputs: released", pat, "shift", RSH, "; corrected", patc, "shift", CSH, "; 9q3q window shift", SH, "\n")
TEXT <- "#202124"; GREY <- "#6f6f6f"

cfgs <- list(
  list(id="9q3q", file=pat, corr=patc, qchr="chr9",  lo=136130000 + SH, hi=136190000 + SH, tlo=136164000 + SH, thi=136188000 + SH, fsh=RSH, csh=CSH,
       donor="chr3q", own="chr9q released", owncorr="chr9q corrected", legend="PAN011 hap 2:",  col="#D95F02", ylo=0.97, xlab="PAN027 paternal chr9q position (Mb)",  tract="former tract, 20 kb"),
  list(id="5q1p", file=pat, qchr="chr5",  lo=182020000, hi=182100000, tlo=182052000, thi=182080000,
       donor="1p/5q ancestral homology", own="DAD.h1.chr5q (homolog)",  col="#1F77B4", ylo=0.95, xlab="SELF.p.chr5q position (Mb)",  tract="1p/5q ancestral homology, 28 kb"),
  list(id="PAR1", file=pat, qchr="chrX",  lo=0,        hi=200000,    tlo=14000,     thi=156000,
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
             label = cfg$tract, size = 5.2, color = cfg$col, fontface = "bold") +
    geom_line(linewidth = 0.9) + geom_point(size = 1.7) +
    scale_color_manual(values = COL, name = cfg$legend) +
    scale_y_continuous("best-match\nidentity", limits = c(cfg$ylo, 1.002)) +
    scale_x_continuous(cfg$xlab) +
    theme_classic(base_size = 16) +
    theme(legend.position = "bottom", legend.direction = "horizontal", legend.margin = margin(0, 0, 0, 0),
          legend.key.height = unit(15, "pt"), legend.background = element_blank(),
          legend.text = element_text(size = 13, color = TEXT), legend.title = element_text(size = 13, color = TEXT),
          axis.title = element_text(size = 15, color = TEXT),
          axis.text  = element_text(size = 13, color = TEXT),
          plot.margin = margin(8, 12, 6, 6))
}

if (REVIEW) {
  for (cfg in cfgs) {
    ggsave(file.path(outdir, sprintf("Fig5B_zoom_%s.png", cfg$id)), build(cfg),
           width = 6.6, height = 3.0, dpi = 300, bg = "white")
    cat("wrote review", cfg$id, "\n")
  }
} else {
  p <- build(cfgs[[1]])   # 9q/3q is the chosen paper panel
  ggsave(file.path(mfig, "Fig5B_zoom9q3q.pdf"), p, width = 6.6, height = 3.0, bg = "white")
  ggsave(file.path(mfig, "Fig5B_zoom9q3q.png"), p, width = 6.6, height = 3.0, dpi = 300, bg = "white")
  cat("wrote canonical", file.path(mfig, "Fig5B_zoom9q3q.{pdf,png}"), "\n")
}
