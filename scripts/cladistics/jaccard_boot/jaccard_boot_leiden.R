#!/usr/bin/env Rscript
# How often the arm communities come back when the PHRs are resampled: the arm-level Leiden of the paper (similarity exp(-d / median nonzero d), resolution scan 0.1 to 3 by 0.01 chosen by mean silhouette,
# then one more cluster_leiden at that resolution, as detect_communities.R) on every replicate matrix of jaccard_boot_matrices.py, with SEEDS seeds per replicate.
# usage: jaccard_boot_leiden.R ARM_BOOT.tsv.gz ASSIGNMENTS.tsv SEEDS CORES OUT_PREFIX
suppressMessages({library(igraph); library(cluster); library(parallel)}); a <- commandArgs(TRUE); ns <- as.integer(a[3])
B <- read.delim(gzfile(a[1]), check.names = FALSE); pr <- do.call(rbind, strsplit(names(B)[-1], "|", fixed = TRUE)); arms <- unique(pr[, 1])
ref <- read.delim(a[2]); ref <- setNames(as.character(ref[[2]]), sub("arm$", "", ref[[1]])); stopifnot(setequal(names(ref), arms)); C <- split(names(ref), ref)
one <- function(i) {
  m <- matrix(0, length(arms), length(arms), dimnames = list(arms, arms)); v <- as.numeric(B[i, -1]); m[pr] <- v; m[pr[, 2:1]] <- v; diag(m) <- 0; dd <- as.dist(m)
  s <- exp(-m / median(m[m > 0])); diag(s) <- 0; g <- graph_from_adjacency_matrix(s, mode = "undirected", weighted = TRUE, diag = FALSE); rs <- seq(0.1, 3, by = 0.01)
  do.call(rbind, lapply(seq_len(ns), function(k) {
    set.seed(1000 * B$rep[i] + k)
    sil <- sapply(rs, function(r) {cm <- membership(cluster_leiden(g, resolution = r, objective_function = "modularity")); n <- max(cm); if (n >= 2 && n < length(arms)) mean(silhouette(as.integer(cm), dd)[, 3]) else NA})
    f <- membership(cluster_leiden(g, resolution = rs[which.max(sil)], objective_function = "modularity")); names(f) <- arms; P <- split(names(f), f)
    data.frame(rep = B$rep[i], seed = k, k = max(f), t(sapply(C, function(x) as.integer(any(sapply(P, setequal, x))))), partition = paste(sort(sapply(P, function(x) paste(sort(x), collapse = "+"))), collapse = " | "))
  }))
}
d <- do.call(rbind, mclapply(seq_len(nrow(B)), one, mc.cores = as.integer(a[4]), mc.preschedule = FALSE)); stopifnot(nrow(d) == nrow(B) * ns)
write.table(d, gzfile(paste0(a[5], ".replicates.tsv.gz")), sep = "\t", quote = FALSE, row.names = FALSE)
x <- d[d$rep > 0, ]; o <- d[d$rep == 0, ]
r <- data.frame(community = names(C), arms = sapply(C, paste, collapse = " "), observed_seeds_percent = sapply(names(C), function(n) 100 * mean(o[[n]])), replicates_percent = sapply(names(C), function(n) 100 * mean(x[[n]])))
write.table(r, paste0(a[5], ".tsv"), sep = "\t", quote = FALSE, row.names = FALSE); print(r); cat("communities per replicate:\n"); print(table(x$k)); cat("whole partition of the paper:", 100 * mean(rowSums(x[names(C)]) == length(C)), "% of runs\n")
