#!/usr/bin/env Rscript
# ED3 (module maps) - see README.md: legacy paper_prep/figures/ed3/ holds an unrelated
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
cat("blocks:", nrow(blk), "from", nrow(dd), "bins;", sum(blk$n >= 3), "labelled (>= 3 bins)\n")
pal <- c(C1="#1f77b4",C2="#ff7f0e",C3="#2ca02c",C4="#d62728",C5="#9467bd",C6="#8c564b",C7="#e377c2",
         C8="#7f7f7f",C9="#bcbd22",C10="#17becf",C11="#aec7e8",C12="#ffbb78",C13="#98df8a",C14="#ff9896",C15="#c5b0d5")
dark <- c("C1","C3","C4","C5","C6","C8","C10")   # fills on which the label is white
blk[, txt := ifelse(comm %in% dark, "white", "#202124")]
p <- ggplot(blk) +
  geom_rect(data = data.table(y = seq_len(nrow(ex))), aes(xmin = 0, xmax = 500, ymin = y - 0.4, ymax = y + 0.4),
            fill = "#efefef", inherit.aes = FALSE) +
  geom_rect(aes(xmin = xmin, xmax = xmax, ymin = y - 0.4, ymax = y + 0.4, fill = comm), colour = "white", linewidth = 0.3) +
  geom_text(data = blk[n >= 3], aes(x = (xmin + xmax) / 2, y = y, label = partner, colour = txt), size = 2.9) +
  scale_colour_identity() +
  scale_fill_manual(values = pal, breaks = intersect(paste0("C", 1:15), unique(blk$comm)), name = "community of\nthe partner end") +
  scale_x_continuous(breaks = seq(0, 500, 100), limits = c(0, 500), expand = c(0.01, 0)) +
  scale_y_continuous(breaks = seq_len(nrow(ex)), labels = rev(ex$lab), expand = c(0.02, 0)) +
  labs(x = "distance from the telomere (kb)", y = NULL, title = "Subtelomeric module maps") +
  theme_classic(base_size = 10.5) +
  theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(),
        axis.text.y = element_text(size = 9.5, colour = "black"), axis.text.x = element_text(size = 9, colour = "black"),
        plot.title = element_text(size = 11), legend.key.size = unit(0.8, "lines"), legend.text = element_text(size = 9),
        legend.title = element_text(size = 9.5))
ggsave(file.path(here, "figure_ed3_module_maps.pdf"), p, width = 7, height = 4.2)
ggsave(file.path(here, "figure_ed3_module_maps.png"), p, width = 7, height = 4.2, dpi = 150)
cat("wrote", file.path(here, "figure_ed3_module_maps.pdf"), "\n")
