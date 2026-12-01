#!/usr/bin/env Rscript
# mash dist -t table (all PHR sequences vs all) -> square data.frame of 1 - Jaccard, the format of the paper's cached RDS
# (detect_communities.R --cached-rds). Jaccard from the mash distance D with k-mer size K: x = exp(-K D), J = x / (2 - x).
# With a reference RDS (the paper's pggb Jaccard distances) and/or a reference arm matrix, logs Spearman correlations on the shared items.
# usage: mash_dist_rds.R TABLE.tsv K OUT.rds [REF.rds|-] [REF_ARM.tsv OUR_ARM.tsv]
suppressMessages(library(data.table))
a <- commandArgs(TRUE); k <- as.numeric(a[2]); t0 <- Sys.time()
log <- function(...) message(format(Sys.time(), "[%F %T] "), sprintf(...))
if (a[3] != "-") {
  d <- fread(a[1], header = TRUE, sep = "\t", nThread = 8); q <- d[[1]]; d[[1]] <- NULL; m <- as.matrix(d); rm(d)
  log("%s: %d x %d, NA %d, D range %.4f..%.4f", a[1], nrow(m), ncol(m), sum(is.na(m)), min(m, na.rm = TRUE), max(m, na.rm = TRUE))
  stopifnot("square" = nrow(m) == ncol(m), "no NA" = !anyNA(m)); rownames(m) <- q
  stopifnot("same names in rows and columns" = setequal(q, colnames(m))); m <- m[q, q]
  x <- exp(-k * m); j <- x / (2 - x); dj <- 1 - j; rm(x, j, m)
  log("1 - Jaccard: median %.4f, pairs with J > 0.5: %d; asymmetry max %.2e", median(dj), sum(dj < 0.5), max(abs(dj - t(dj))))
  saveRDS(as.data.frame(dj), a[3]); log("wrote %s", a[3])
  if (length(a) >= 4 && a[4] != "-") {
    r <- as.matrix(readRDS(a[4])); r[is.na(r)] <- 1; s <- intersect(rownames(dj), rownames(r))
    log("reference %s: %d items, %d shared with mash (%d mash only, %d reference only)", a[4], nrow(r), length(s), nrow(dj) - length(s), nrow(r) - length(s))
    ut <- upper.tri(matrix(0, length(s), length(s))); u <- dj[s, s][ut]; v <- r[s, s][ut]
    log("sequence pairs %d: Spearman (mash 1-J vs pggb 1-J) %.4f, Pearson %.4f", length(u), cor(u, v, method = "spearman"), cor(u, v))
  }
}
if (length(a) >= 6) {
  r <- as.matrix(read.delim(a[5], row.names = 1, check.names = FALSE)); o <- as.matrix(read.delim(a[6], row.names = 1, check.names = FALSE))
  s <- intersect(rownames(r), rownames(o)); ut <- upper.tri(matrix(0, length(s), length(s)))
  u <- o[s, s][ut]; v <- r[s, s][ut]; obs <- cor(u, v, method = "spearman")
  set.seed(1); perm <- replicate(10000, { p <- sample(s); cor(o[p, p][ut], v, method = "spearman") })
  nz <- function(z) if (length(z)) paste(z, collapse = ",") else "-"
  log("arm matrices: %d shared arms (ours only: %s; reference only: %s), %d pairs, Spearman %.4f, Mantel p %.1e (10,000 permutations)",
      length(s), nz(setdiff(rownames(o), s)), nz(setdiff(rownames(r), s)), length(u), obs, (sum(perm >= obs) + 1) / 10001)
}
log("done in %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins")))
