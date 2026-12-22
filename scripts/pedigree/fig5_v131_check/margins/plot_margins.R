#!/usr/bin/env Rscript
# Genome-wide identity margins of the three true transmissions on the v1.3.2 assemblies (histogram of scored 2 kb windows,
# x on asinh(margin / 0.001)), with the runs of the scan and the two initial candidates marked. ED2 style.
# usage (repo root): Rscript plot_margins.R DIR   (reads DIR/margins_hist.tsv and DIR/margins_items.tsv from margins.py and the verdict of every run in
# submission/supporting_material/Fig5_pedigree_runs.tsv, writes DIR/margins.{pdf,png})
suppressMessages({library(ggplot2); library(data.table)})
d <- commandArgs(TRUE)[1]; S <- 0.001; tr <- function(m) asinh(m / S)
cat(format(Sys.time(), "[%FT%T%z]"), "start, dir", d, "\n")
lab <- c(pat = "PAN011 to PAN027", mat = "PAN010 to PAN027", kid = "PAN027 to PAN028")
h <- fread(file.path(d, "margins_hist.tsv"))[state == "v132" & n > 0]
h[, `:=`(x0 = tr(lo), x1 = tr(pmin(hi, 1)), panel = factor(lab[transmission], lab))]
it <- fread(file.path(d, "margins_items.tsv"))[!is.na(margin)]
it[, panel := factor(lab[transmission], lab)]
runs <- it[state == "v132" & grepl("^run_", kind)]
LV <- c(inherited = "Run, own chromosome identical or closer", PAR1 = "Run, PAR1", other = "Run, other chromosome closer")
v <- fread("submission/supporting_material/Fig5_pedigree_runs.tsv")[, .(transmission = c(PAN011_to_PAN027 = "pat", PAN010_to_PAN027 = "mat", PAN027_to_PAN028 = "kid")[transmission], pos = sub(".*#", "", query), verdict)]
runs[, pos := sub(".*#", "", interval)]  # the scan names every scanned copy of PAN028 #1, the run table names the haplotype it comes from
runs <- merge(runs, v, by = c("transmission", "pos"), all = TRUE); stopifnot(!anyNA(runs$verdict), !anyNA(runs$margin))
runs[, type := factor(LV[verdict], LV)]; print(runs[, .N, by = .(transmission, type)])
# candidate tracts; the v1.3.2 kid row is only a same-distance position on the other (maternal) copy, so it is not drawn
cand <- it[kind == "candidate" & grepl("chr9q|chr5q", item) & !(state == "v132" & transmission == "kid")]
cand[, pair := fifelse(grepl("chr9q", item), "chr9q to chr3q", "chr5q to chr1p")]
cand[, version := factor(c(v132 = "v1.3.2", rel131 = "v1.3.1 released", v11 = "Submission scan")[state],
                         c("Submission scan", "v1.3.1 released", "v1.3.2"))]
cand[, y := 10^(6.25 - 0.5 * (as.integer(version) - 1) - 0.22 * (pair == "chr9q to chr3q"))]
cat("histogram bins", nrow(h), "windows", sum(h$n), "; runs", nrow(runs), "; candidate points", nrow(cand), "\n")
print(cand[, .(state, transmission, item, margin, rank_percentile)])
br <- c(-0.1, -0.01, -0.001, 0, 0.001, 0.01, 0.1, 1)
p <- ggplot() +
  geom_rect(data = h, aes(xmin = x0, xmax = x1, ymin = 1, ymax = pmax(n, 1)), fill = "#b8bdc3", colour = NA) +
  geom_vline(xintercept = 0, colour = "#4d4d4d", linewidth = 0.3, linetype = "dashed") +
  geom_segment(data = runs, aes(x = tr(margin), xend = tr(margin), y = 0.35, yend = 0.75, colour = type), linewidth = 0.6) +
  geom_point(data = cand, aes(x = tr(margin), y = y, fill = pair, shape = version), size = 3.6, colour = "#202124", stroke = 0.5) +
  facet_wrap(~panel, ncol = 1) +
  scale_y_log10(breaks = c(1, 10, 100, 1e3, 1e4, 1e5), labels = c("1", "10", "100", "1,000", "10,000", "100,000")) +
  scale_x_continuous(breaks = tr(br), labels = c("-0.1", "-0.01", "-0.001", "0", "0.001", "0.01", "0.1", "1")) +
  coord_cartesian(xlim = tr(c(-0.35, 1)), ylim = c(0.35, 10^6.55), expand = FALSE) +
  scale_colour_manual(NULL, values = setNames(c("#6f6f6f", "#E7298A", "#1F5EA8"), LV)) +
  scale_fill_manual(NULL, values = c("chr9q to chr3q" = "#D95F02", "chr5q to chr1p" = "#2E6FBB")) +
  scale_shape_manual(NULL, values = c("Submission scan" = 24, "v1.3.1 released" = 22, "v1.3.2" = 21)) +
  labs(x = "Identity margin (homolog minus best non-homologous parental sequence)", y = "2 kb windows") +
  theme_minimal(base_size = 14) +
  theme(plot.background = element_rect(fill = "white", colour = NA), panel.background = element_rect(fill = "white", colour = NA),
        panel.grid = element_blank(), axis.line = element_line(colour = "#4d4d4d", linewidth = 0.3),
        axis.text = element_text(size = 13), axis.title = element_text(size = 16), strip.text = element_text(size = 15, hjust = 0),
        legend.position = "bottom", legend.box = "vertical", legend.key = element_rect(fill = "white", colour = NA),
        legend.key.size = unit(0.6, "cm"), legend.text = element_text(size = 14), legend.spacing.y = unit(0.05, "cm"),
        plot.margin = margin(t = 10, r = 14, b = 8, l = 10)) +
  guides(fill = guide_legend(nrow = 1, order = 1, override.aes = list(shape = 21, size = 4)),
         shape = guide_legend(nrow = 1, order = 2, override.aes = list(fill = "white", size = 4)),
         colour = guide_legend(nrow = 1, order = 3, override.aes = list(linewidth = 1.2)))
for (ext in c("pdf", "png")) {
  f <- file.path(d, paste0("margins.", ext))
  if (ext == "pdf") ggsave(f, p, width = 11, height = 9.5, units = "in", device = cairo_pdf, bg = "white")
  else ggsave(f, p, width = 11, height = 9.5, units = "in", dpi = 220, bg = "white")
  cat(format(Sys.time(), "[%FT%T%z]"), "wrote", f, file.size(f), "bytes\n")
}
