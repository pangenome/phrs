#!/usr/bin/env Rscript
# ED8 (module maps, submission numbering since 2026-12-19, this directory keeps the old name) - see README.md: legacy paper_prep/figures/ed3/ holds an unrelated
# superseded TAR1/telomere figure, so this figure lives in its own directory.
# Module maps of subtelomeric arm ends: 25 kb bins labelled by the partner arm that
# contributes the most aligned bp to them (HPRCv2 all-vs-all flank alignments).
# Rows are exemplar arms, one per Leiden community; fill is the partner's community,
# and tiles wide enough carry the partner arm label.
suppressPackageStartupMessages({library(ggplot2); library(data.table)})
.args <- commandArgs(trailingOnly = FALSE)
.f <- sub("^--file=", "", .args[grep("^--file=", .args)])
here <- if (length(.f)) dirname(normalizePath(.f)) else getwd()
d <- fread(file.path(here, "module_tiling.tsv"))
setnames(d, c("arm","bin","start","end","partner_arm","partner_community","bp"))
# exemplars: the 12 arm ends with the most labelled bins (as before); rows grouped by the end's own community
own <- fread(file.path(here, "../../../data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv"))
short <- function(x) sub("^chr([0-9XY]+)_([pq])$", "\\1\\2", x)
ex <- d[, .(nbins = .N), by = arm][order(-nbins)][1:min(12, .N)]
ex <- merge(ex, own[, .(arm = ChromArm, own = Community)], by = "arm", all.x = TRUE)
stopifnot(!anyNA(ex$own))
ex[, k := as.integer(sub("C", "", own))]; setorder(ex, k, -nbins)
ex[, lab := sprintf("%s  (%s)", short(arm), own)]
cat("rows:", paste(ex$lab, collapse = ", "), "\n")
dd <- merge(d[arm %in% ex$arm], ex[, .(arm, lab)], by = "arm")
dd[, y := match(arm, rev(ex$arm))]
# merge consecutive bins with the same partner into one block
setorder(dd, arm, bin)
dd[, run := cumsum(c(1, diff(bin) != 1 | partner_arm[-1] != partner_arm[-.N])), by = arm]
blk <- dd[, .(xmin = min(start) / 1e3, xmax = max(end) / 1e3, n = .N, partner = short(partner_arm[1]),
              comm = partner_community[1], y = y[1]), by = .(arm, run)]
cat("blocks:", nrow(blk), "from", nrow(dd), "bins, all labelled\n")
# Print size: drawn 338.6 pt (the paper text width) wide and included at scale 1, so sizes are page
# points (geom_text size in mm = pt / .pt). Paper style (submission/scripts/figures/fig_style.R): axis
# title 7 pt, ticks, row labels and legend 6 pt, partner labels 5 pt (3.5 pt before). Line widths keep
# their former page width (old 15 in device printed at 0.3135).
K <- 0.3135; PT <- ggplot2::.pt
# legend position and colours as ED2 (make_functional_component_heatmap.R), canonical paper community palette
# (submission/scripts/figures/make_fig2a_pggb_layout.R)
pal <- c(C1 = "#2E6FBB", C2 = "#D95F02", C3 = "#1B9E77", C4 = "#7570B3", C5 = "#E7298A", C6 = "#66A61E",
         C7 = "#E6AB02", C8 = "#A6761D", C9 = "#17BECF", C10 = "#B2DF8A", C11 = "#FB9A99", C12 = "#FDBF6F",
         C13 = "#CAB2D6", C14 = "#6A3D9A", C15 = "#B15928")
lum <- function(h) { v <- col2rgb(h) / 255; drop(c(0.299, 0.587, 0.114) %*% v) }
blk[, txt := ifelse(lum(pal[comm]) < 0.6, "white", "#1f1f1f")]
ylab_col <- ifelse(grepl("_p$", rev(ex$arm)), "#CC3B38", "#1F5EA8")   # p/q colours of ED2 and Fig. 2
p <- ggplot(blk) +
  geom_rect(data = data.table(y = seq_len(nrow(ex))), aes(xmin = 0, xmax = 500, ymin = y - 0.45, ymax = y + 0.45),
            fill = "#f2f2f2", inherit.aes = FALSE) +
  geom_rect(aes(xmin = xmin, xmax = xmax, ymin = y - 0.45, ymax = y + 0.45, fill = comm), colour = "white", linewidth = 0.35 * K) +
  geom_text(aes(x = (xmin + xmax) / 2, y = y, label = partner, colour = txt), size = 5 / PT, fontface = "bold") +
  scale_colour_identity() +
  scale_fill_manual(values = pal, breaks = intersect(paste0("C", 1:15), unique(blk$comm)), name = "Partner community") +
  scale_x_continuous(breaks = seq(0, 500, 100), limits = c(0, 500), expand = c(0.005, 0)) +
  scale_y_continuous(breaks = seq_len(nrow(ex)), labels = rev(ex$lab), expand = c(0.01, 0)) +
  labs(x = "Distance from the telomere (kb)", y = NULL, title = NULL) +
  theme_minimal(base_size = 6) +
  theme(panel.grid = element_blank(),
        axis.text.y = element_text(size = 6, colour = ylab_col),
        axis.text.x = element_text(size = 6),
        axis.title.x = element_text(size = 7, margin = margin(t = 2.5)),
        legend.position = "bottom", legend.key.size = unit(6, "pt"), legend.key.spacing.x = unit(1.5, "pt"), legend.box.spacing = unit(2, "pt"),
        legend.margin = margin(0, 0, 0, 0), legend.title = element_text(size = 6),
        legend.text = element_text(size = 6, margin = margin(l = 1.5)), plot.margin = margin(3, 6, 2, 3)) +
  guides(fill = guide_legend(nrow = 1, label.position = "right"))
ggsave(file.path(here, "figure_ed3_module_maps.pdf"), p, width = 338.59 / 72, height = 2.04, units = "in", device = cairo_pdf, bg = "white")
ggsave(file.path(here, "figure_ed3_module_maps.png"), p, width = 338.59 / 72, height = 2.04, units = "in", dpi = 600, bg = "white")
cat("wrote", file.path(here, "figure_ed3_module_maps.pdf"), "\n")
