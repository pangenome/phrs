#!/usr/bin/env Rscript
# Clade support from the arm-matrix bootstrap (jaccard_boot_matrices.py): per replicate, neighbour-joining (ape::nj) and
# UPGMA (hclust average) on the off-diagonal arm distances; a clade is recovered when its arms form one side of a split of
# the tree (tree rooted on an arm outside the clade). Clades: every community of the 754-seed partition with 2+ arms, the
# acrocentric p arms with and without 4p, and the 213-seed community 3q 7p 9q 11p 16q 19p.
# usage: jaccard_boot_trees.R ARM_BOOT_TSV_GZ ASSIGNMENTS_TSV OUT_TSV
suppressPackageStartupMessages(library(ape))
a <- commandArgs(TRUE); log <- function(...) message(format(Sys.time(), "%F %T "), ...)
b <- read.delim(gzfile(a[1]), check.names = FALSE); asg <- read.delim(a[2])
pairs <- do.call(rbind, strsplit(names(b)[-1], "|", fixed = TRUE)); arms <- unique(c(pairs[, 1], pairs[, 2]))
log(nrow(b) - 1, " replicates, ", length(arms), " arms, assignments ", a[2])
mat <- function(v) { m <- matrix(0, length(arms), length(arms), dimnames = list(arms, arms))
  m[cbind(pairs[, 1], pairs[, 2])] <- v; m[cbind(pairs[, 2], pairs[, 1])] <- v; diag(m) <- 0; as.dist(m) }
cl <- split(asg$ChromArm, asg$Community); cl <- cl[lengths(cl) >= 2]
acro <- paste0("chr", c(13, 14, 15, 21, 22), "_p")
cl[["acro_p"]] <- acro; cl[["acro_p+4p"]] <- c(acro, "chr4_p")
cl[["C3+C8 (213-seed)"]] <- c("chr3_q", "chr7_p", "chr9_q", "chr11_p", "chr16_q", "chr19_p")
stopifnot(all(unlist(cl) %in% arms))
split_has <- function(tr, s) { tr <- root(unroot(tr), outgroup = setdiff(tr$tip.label, s)[1], resolve.root = TRUE); is.monophyletic(tr, s) }
trees <- function(d) list(nj = nj(d), upgma = as.phylo(hclust(d, method = "average")))
hit <- array(FALSE, c(nrow(b), length(cl), 2), dimnames = list(NULL, names(cl), c("nj", "upgma")))
for (r in seq_len(nrow(b))) { t2 <- trees(mat(unlist(b[r, -1])))
  for (k in names(cl)) for (m in c("nj", "upgma")) hit[r, k, m] <- split_has(t2[[m]], cl[[k]])
  if (r %% 200 == 0) log("  replicate ", r - 1) }
stopifnot(b$rep[1] == 0)
o <- data.frame(clade = names(cl), arms = sapply(cl, function(x) paste(sub("chr", "", sort(x)), collapse = " ")),
  n_arms = lengths(cl), observed_nj = hit[1, , "nj"], observed_upgma = hit[1, , "upgma"],
  support_nj_pct = round(100 * colMeans(hit[-1, , "nj", drop = FALSE]), 1),
  support_upgma_pct = round(100 * colMeans(hit[-1, , "upgma", drop = FALSE]), 1))
names(o) <- c("clade", "arms", "n_arms", "observed_nj", "observed_upgma", "support_nj_pct", "support_upgma_pct")
write.table(o, a[3], sep = "\t", quote = FALSE, row.names = FALSE); print(o, row.names = FALSE); log("wrote ", a[3])
