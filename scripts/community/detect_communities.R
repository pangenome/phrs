#!/usr/bin/env Rscript
# Leiden Community Detection for Subtelomeric Similarity/Contact Matrices
#
# Shared script for Step 1 (sequence-based) and Step 2 (Hi-C-based) community calling.
# Extracted from plot-similarity-subtelo.R; takes a Jaccard similarity matrix or
# O/E contact matrix and runs Leiden community detection.
#
# Usage:
#   # Arm-level communities from sequence similarity
#   Rscript detect_communities.R \
#     --similarity sim.tsv.gz --organism human --level arm \
#     --output-prefix output/hprcv2.subtelo
#
#   # Sequence-level communities (k-NN graph)
#   Rscript detect_communities.R \
#     --similarity sim.tsv.gz --organism human --level sequence --k-nn 10 \
#     --output-prefix output/hprcv2.subtelo.seq
#
#   # Hi-C O/E contact matrix
#   Rscript detect_communities.R \
#     --similarity oe_matrix.tsv --input-type contact --organism human --level arm \
#     --output-prefix output/hg002_hic
#
# Outputs:
#   {prefix}.communities.tsv        — arm/sequence -> community mapping
#   {prefix}.dist_matrix.tsv        — arm-level distance matrix (arm-level only)
#   {prefix}.leiden_scan.tsv        — resolution scan results

suppressPackageStartupMessages({
  library(tidyverse)
  library(cluster)    # silhouette
  library(igraph)     # Leiden clustering
  library(optparse)
})

# =============================================================================
# Command line arguments
# =============================================================================
option_list <- list(
  make_option("--similarity", type = "character", default = NULL,
              help = "Path to similarity/contact matrix (TSV or TSV.GZ from odgi similarity, or O/E matrix)"),
  make_option("--cached-rds", type = "character", default = NULL,
              help = "Path to cached RDS distance matrix (from plot-similarity-subtelo.R). Overrides --similarity for faster re-runs."),
  make_option("--input-type", type = "character", default = "similarity",
              help = "Input type: 'similarity' (odgi similarity 3-col), 'contact' (square O/E matrix TSV), or 'distance' (square 3D distance matrix TSV) [default: %default]"),
  make_option("--level", type = "character", default = "arm",
              help = "Clustering level: 'arm' (aggregate to chromosome arms) or 'sequence' (per-sequence k-NN) [default: %default]"),
  make_option("--organism", type = "character", default = "human",
              help = "Organism: 'human' or 'mouse' (controls arm name parsing) [default: %default]"),
  make_option("--resolution-min", type = "double", default = NULL,
              help = "Leiden resolution scan minimum [default: 0.1]"),
  make_option("--resolution-max", type = "double", default = NULL,
              help = "Leiden resolution scan maximum [default: 3.0]"),
  make_option("--resolution-step", type = "double", default = NULL,
              help = "Leiden resolution scan step [default: 0.01 for arm, 0.1 for sequence]"),
  make_option("--k-nn", type = "integer", default = 10,
              help = "k for k-NN graph (sequence-level only) [default: %default]"),
  make_option("--k-nn-scan", type = "character", default = NULL,
              help = "Comma-separated k values to scan for sequence-level (e.g., '20,30,50,75,100'). If NULL, uses --k-nn only."),
  make_option("--exclude-arms", type = "character", default = NULL,
              help = "Comma-separated arms to exclude (e.g., '18q,Yp')"),
  make_option("--min-communities", type = "integer", default = 5,
              help = "Minimum number of communities for valid result (sequence-level) [default: %default]"),
  make_option("--max-communities", type = "integer", default = 50,
              help = "Maximum number of communities for valid result (sequence-level) [default: %default]"),
  make_option("--seed", type = "integer", default = 42,
              help = "Random seed for reproducible Leiden clustering [default: %default]"),
  make_option("--output-prefix", type = "character", default = NULL,
              help = "Output file prefix (required)")
)

opt <- parse_args(OptionParser(option_list = option_list))

# Set random seed for reproducible Leiden clustering
set.seed(opt$seed)

# Validate required args
if (is.null(opt$similarity) && is.null(opt$`cached-rds`)) stop("ERROR: --similarity or --cached-rds is required")
if (is.null(opt$`output-prefix`)) stop("ERROR: --output-prefix is required")
if (!opt$level %in% c("arm", "sequence")) stop("ERROR: --level must be 'arm' or 'sequence'")
if (!opt$organism %in% c("human", "mouse")) stop("ERROR: --organism must be 'human' or 'mouse'")
if (!opt$`input-type` %in% c("similarity", "contact", "distance")) stop("ERROR: --input-type must be 'similarity', 'contact', or 'distance'")

# Set resolution defaults based on level
res_min  <- if (!is.null(opt$`resolution-min`))  opt$`resolution-min`  else 0.1
res_max  <- if (!is.null(opt$`resolution-max`))  opt$`resolution-max`  else 3.0
res_step <- if (!is.null(opt$`resolution-step`)) opt$`resolution-step` else if (opt$level == "arm") 0.01 else 0.1

prefix <- opt$`output-prefix`
output_dir <- dirname(prefix)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

message("=" %>% strrep(60))
message("detect_communities.R")
message("=" %>% strrep(60))
message("  Input:         ", if (!is.null(opt$`cached-rds`)) opt$`cached-rds` else opt$similarity)
message("  Input type:    ", opt$`input-type`)
message("  Level:         ", opt$level)
message("  Organism:      ", opt$organism)
message("  Resolution:    ", res_min, " to ", res_max, " by ", res_step)
if (opt$level == "sequence") {
  message("  k-NN:          ", opt$`k-nn`)
  if (!is.null(opt$`k-nn-scan`)) message("  k-NN scan:     ", opt$`k-nn-scan`)
  message("  Community range: ", opt$`min-communities`, "-", opt$`max-communities`)
}
if (!is.null(opt$`exclude-arms`)) message("  Exclude arms:  ", opt$`exclude-arms`)
message("  Output prefix: ", prefix)

# =============================================================================
# Arm name parsing functions
# =============================================================================

extract_chromosome_human <- function(name) {
  # "HG03050#1#CM098763.1:5615-505614_chr6_parm" -> "chr6"
  str_extract(name, "chr[0-9XYM]+")
}

extract_arm_suffix <- function(name) {
  # "_parm" -> "p", "_qarm" -> "q"
  if (grepl("_parm", name)) return("p")
  if (grepl("_qarm", name)) return("q")
  # Also handle already-parsed "_p" / "_q" suffixes (contact matrix labels)
  if (grepl("_p$", name)) return("p")
  if (grepl("_q$", name)) return("q")
  return(NA)
}

extract_chromosome_mouse <- function(name) {
  # "B6_chr2_parm:9287-499287" -> "chr2"
  str_extract(name, "chr[0-9XYM]+")
}

extract_strain_mouse <- function(name) {
  # "B6#1#chr2_parm:9287-499287" -> "B6"
  # "CAST#2#chr19_qarm:..." -> "CAST"
  m <- str_match(name, "^([^#]+)")
  if (!is.na(m[1, 1])) return(m[1, 1])
  return(NA)
}

extract_haplotype_mouse <- function(name) {
  # "B6#1#chr2_parm:9287-499287" -> "1"
  # "CAST#2#chr19_qarm:..." -> "2"
  m <- str_match(name, "^[^#]+#([^#]+)#")
  if (!is.na(m[1, 2])) return(m[1, 2])
  return(NA)
}

# Map sequence name -> arm label
map_to_arm <- function(names, organism) {
  if (organism == "human") {
    chroms <- sapply(names, extract_chromosome_human)
    arms <- sapply(names, extract_arm_suffix)
    paste0(chroms, "_", arms)
  } else {
    # Mouse: arm label = chrN_p (collapse strains/haplotypes, same as human)
    # Per-haplotype treatment is for Hi-C validation, not community detection
    chroms <- sapply(names, extract_chromosome_mouse)
    arms <- sapply(names, extract_arm_suffix)
    paste0(chroms, "_", arms)
  }
}

# =============================================================================
# k-NN graph builder (from plot-similarity-subtelo.R)
# =============================================================================
build_knn_graph <- function(dist_mat, k) {
  n <- nrow(dist_mat)
  message(sprintf("  Building %d-NN graph for %d items...", k, n))
  stopifnot("k must be < n" = k < n)

  # Find k nearest neighbors for each item (exclude self)
  nn_idx <- t(apply(dist_mat, 1, function(x) order(x)[2:(k + 1)]))

  # Convert distances to similarities (exponential decay)
  scale_factor <- median(dist_mat[dist_mat > 0])
  message(sprintf("  [DEBUG] Scale factor (median nonzero dist): %.4f", scale_factor))

  # Build edge list
  edges <- data.frame(
    from = rep(1:n, each = k),
    to = as.vector(t(nn_idx)),
    weight = numeric(n * k)
  )

  for (i in seq_len(n)) {
    idx_range <- ((i - 1) * k + 1):(i * k)
    edges$weight[idx_range] <- exp(-dist_mat[i, nn_idx[i, ]] / scale_factor)
  }

  g <- graph_from_data_frame(edges, directed = FALSE)
  E(g)$weight <- edges$weight
  g <- simplify(g, edge.attr.comb = "max")

  message(sprintf("  [DEBUG] Graph: %d vertices, %d edges", vcount(g), ecount(g)))
  return(g)
}

# =============================================================================
# Load input data
# =============================================================================
message("\nLoading input data...")

if (opt$`input-type` == "contact") {
  # Square O/E matrix: rows and columns are arm labels
  message("  Reading square contact/O/E matrix: ", opt$similarity)
  raw_mat <- read.delim(opt$similarity, row.names = 1, check.names = FALSE)
  dist_mat <- as.matrix(raw_mat)
  message(sprintf("  [CHECK] Contact matrix: %d x %d", nrow(dist_mat), ncol(dist_mat)))

  # For contact data, convert to distance: 1 - normalized_contact
  max_val <- max(dist_mat[dist_mat > 0], na.rm = TRUE)
  if (max_val > 0) {
    dist_mat <- 1.0 - dist_mat / max_val
  }
  diag(dist_mat) <- 0
  dist_mat[is.na(dist_mat)] <- 1

  # Arm labels are already the row/col names
  all_names <- rownames(dist_mat)
  message(sprintf("  [CHECK] Items: %d (%s ... %s)",
                  length(all_names), all_names[1], all_names[length(all_names)]))

} else if (opt$`input-type` == "distance") {
  # Square 3D distance matrix (e.g. from community_3d_enrichment.py)
  message("  Reading square 3D distance matrix: ", opt$similarity)
  raw_mat <- read.delim(opt$similarity, row.names = 1, check.names = FALSE)
  dist_mat <- as.matrix(raw_mat)
  message(sprintf("  [CHECK] Distance matrix: %d x %d", nrow(dist_mat), ncol(dist_mat)))

  # Already a distance matrix — just ensure symmetry, zero diagonal, no NAs
  dist_mat <- (dist_mat + t(dist_mat)) / 2
  diag(dist_mat) <- 0
  dist_mat[is.na(dist_mat)] <- max(dist_mat, na.rm = TRUE)

  all_names <- rownames(dist_mat)
  message(sprintf("  [CHECK] Items: %d (%s ... %s)",
                  length(all_names), all_names[1], all_names[length(all_names)]))

} else if (!is.null(opt$`cached-rds`)) {
  # Cached RDS from plot-similarity-subtelo.R (data.frame of Jaccard distances)
  message("  Loading cached RDS distance matrix: ", opt$`cached-rds`)
  jaccard_dist_df <- readRDS(opt$`cached-rds`)
  dist_mat <- as.matrix(jaccard_dist_df)
  rm(jaccard_dist_df)
  message(sprintf("  [CHECK] Cached distance matrix: %d x %d", nrow(dist_mat), ncol(dist_mat)))
  stopifnot("Distance matrix must be square" = nrow(dist_mat) == ncol(dist_mat))
  dist_mat[is.na(dist_mat)] <- 1
  all_names <- rownames(dist_mat)
  message(sprintf("  [CHECK] Items: %d (%s ... %s)",
                  length(all_names), all_names[1], all_names[length(all_names)]))

} else {
  # Similarity mode: odgi similarity TSV (has jaccard.similarity column)
  message("  Reading similarity file: ", opt$similarity)
  df <- read_tsv(opt$similarity,
                 col_select = c(group.a, group.b, jaccard.similarity),
                 show_col_types = FALSE)
  message(sprintf("  [CHECK] Loaded %d pairwise similarities", nrow(df)))
  message(sprintf("  [CHECK] Jaccard similarity range: [%.4f, %.4f]",
                  min(df$jaccard.similarity), max(df$jaccard.similarity)))

  # Convert similarity to distance
  df <- df %>% mutate(jaccard.distance = 1 - jaccard.similarity)

  # Make symmetric
  df_sym <- bind_rows(
    df %>% select(group.a, group.b, jaccard.distance),
    df %>% select(group.a = group.b, group.b = group.a, jaccard.distance)
  ) %>%
    distinct(group.a, group.b, .keep_all = TRUE)
  message(sprintf("  [CHECK] After symmetrization: %d pairs", nrow(df_sym)))

  # Pivot to square matrix
  dist_mat <- df_sym %>%
    arrange(group.a, group.b) %>%
    pivot_wider(names_from = group.b, values_from = jaccard.distance) %>%
    column_to_rownames(var = "group.a") %>%
    as.matrix()
  rm(df_sym, df)

  n_na <- sum(is.na(dist_mat))
  message(sprintf("  [CHECK] Distance matrix: %d x %d, NA values: %d (%.2f%%)",
                  nrow(dist_mat), ncol(dist_mat), n_na, 100 * n_na / length(dist_mat)))
  dist_mat[is.na(dist_mat)] <- 1  # Missing = max distance
  all_names <- rownames(dist_mat)
  message(sprintf("  [CHECK] Items: %d (%s ... %s)",
                  length(all_names), all_names[1], all_names[length(all_names)]))
}

# =============================================================================
# Exclude arms (optional)
# =============================================================================
if (!is.null(opt$`exclude-arms`)) {
  arms_to_exclude <- trimws(unlist(strsplit(opt$`exclude-arms`, ",")))
  exclude_patterns <- sapply(arms_to_exclude, function(a) {
    chr_num <- gsub("[pq]$", "", a)
    arm_letter <- gsub("^.*([pq])$", "\\1", a)
    paste0("_chr", chr_num, "_", arm_letter, "arm$")
  })
  rows_before <- nrow(dist_mat)
  keep_idx <- !grepl(paste(exclude_patterns, collapse = "|"), rownames(dist_mat))
  dist_mat <- dist_mat[keep_idx, keep_idx]
  all_names <- rownames(dist_mat)
  message(sprintf("  [CHECK] Excluded arms [%s]: removed %d items, %d remaining",
                  opt$`exclude-arms`, rows_before - nrow(dist_mat), nrow(dist_mat)))
}

# =============================================================================
# ARM-LEVEL clustering
# =============================================================================
if (opt$level == "arm") {

  if (opt$`input-type` %in% c("contact", "distance")) {
    # Contact/distance matrix labels are already arm-level (e.g., chr4_q, chr4_p)
    arm_labels <- all_names
    arm_dist_mat <- dist_mat
    n_arms <- length(arm_labels)
    message(sprintf("\n[ARM-LEVEL] Using %d arm labels directly from %s matrix", n_arms, opt$`input-type`))

  } else {
    # Similarity mode: aggregate sequence-level distances to arm-level
    message("\n[ARM-LEVEL] Aggregating sequences to arms...")
    chrom_arm <- map_to_arm(all_names, opt$organism)

    unique_arms <- unique(chrom_arm)
    unique_arms <- unique_arms[!grepl("NA", unique_arms)]
    n_arms <- length(unique_arms)
    message(sprintf("  [CHECK] Unique arms: %d (%s)", n_arms, paste(sort(unique_arms), collapse = ", ")))

    seqs_per_arm <- table(chrom_arm[!grepl("NA", chrom_arm)])
    message(sprintf("  [CHECK] Sequences per arm (min=%d, max=%d, median=%d)",
                    min(seqs_per_arm), max(seqs_per_arm), as.integer(median(seqs_per_arm))))
    for (arm in sort(names(seqs_per_arm))) {
      message(sprintf("    %s: %d sequences", arm, seqs_per_arm[arm]))
    }

    # Compute arm-level distance matrix
    message("  Computing arm-level distance matrix...")
    arm_dist_mat <- matrix(0, nrow = n_arms, ncol = n_arms,
                           dimnames = list(unique_arms, unique_arms))
    for (i in seq_along(unique_arms)) {
      for (j in seq_along(unique_arms)) {
        if (i <= j) {
          idx_i <- which(chrom_arm == unique_arms[i])
          idx_j <- which(chrom_arm == unique_arms[j])
          if (length(idx_i) > 0 && length(idx_j) > 0) {
            submat <- dist_mat[idx_i, idx_j, drop = FALSE]
            arm_dist_mat[i, j] <- mean(as.numeric(submat))
            arm_dist_mat[j, i] <- arm_dist_mat[i, j]
          }
        }
      }
    }
    arm_labels <- unique_arms
  }

  # --- Leiden clustering ---
  message("  Running Leiden clustering...")

  # Convert distance to similarity using exponential decay
  scale_factor <- median(arm_dist_mat[arm_dist_mat > 0])
  message(sprintf("  [DEBUG] Scale factor (median nonzero dist): %.4f", scale_factor))
  similarity <- exp(-arm_dist_mat / scale_factor)
  diag(similarity) <- 0

  g <- graph_from_adjacency_matrix(similarity, mode = "undirected",
                                   weighted = TRUE, diag = FALSE)
  message(sprintf("  [DEBUG] Graph: %d vertices, %d edges", vcount(g), ecount(g)))

  # Resolution scan
  resolution_range <- seq(res_min, res_max, by = res_step)
  message(sprintf("  Scanning %d resolutions (%.2f to %.2f by %.3f)...",
                  length(resolution_range), res_min, res_max, res_step))

  leiden_results <- data.frame(
    resolution = resolution_range,
    n_communities = integer(length(resolution_range)),
    modularity = numeric(length(resolution_range)),
    silhouette = numeric(length(resolution_range))
  )

  for (i in seq_along(resolution_range)) {
    res <- resolution_range[i]
    leiden_result <- cluster_leiden(g, resolution = res,
                                    objective_function = "modularity")
    communities <- membership(leiden_result)
    n_comm <- max(communities)
    leiden_results$n_communities[i] <- n_comm
    leiden_results$modularity[i] <- modularity(g, communities, weights = E(g)$weight)

    if (n_comm >= 2 && n_comm < n_arms) {
      sil <- silhouette(as.integer(communities), as.dist(arm_dist_mat))
      leiden_results$silhouette[i] <- mean(sil[, 3])
    } else {
      leiden_results$silhouette[i] <- NA
    }
  }

  # Find optimal resolution (by silhouette)
  valid_leiden <- leiden_results[!is.na(leiden_results$silhouette), ]
  if (nrow(valid_leiden) == 0) stop("ERROR: No valid Leiden results found (all silhouettes NA)")

  optimal_idx <- which.max(valid_leiden$silhouette)
  optimal_resolution <- valid_leiden$resolution[optimal_idx]
  optimal_k <- valid_leiden$n_communities[optimal_idx]
  optimal_sil <- valid_leiden$silhouette[optimal_idx]
  optimal_mod <- valid_leiden$modularity[optimal_idx]

  message(sprintf("  [RESULT] Optimal resolution: %.2f (k=%d, silhouette=%.3f, modularity=%.4f)",
                  optimal_resolution, optimal_k, optimal_sil, optimal_mod))

  # Run at optimal resolution
  leiden_result_optimal <- cluster_leiden(g, resolution = optimal_resolution,
                                          objective_function = "modularity")
  leiden_communities <- as.integer(membership(leiden_result_optimal))
  names(leiden_communities) <- arm_labels

  # Print community compositions
  message("\n  Community compositions:")
  for (c in sort(unique(leiden_communities))) {
    members <- names(leiden_communities[leiden_communities == c])
    # Shorten labels for display
    short <- gsub("chr", "", members)
    short <- gsub("_", "", short)
    message(sprintf("    C%d: %s", c, paste(sort(short), collapse = ", ")))
  }

  # --- Save outputs (arm-level prefix: {prefix}.arm-leiden.*) ---
  arm_prefix <- paste0(prefix, ".arm-leiden")

  # 1. Communities TSV
  comm_df <- tibble(
    arm = names(leiden_communities),
    community = paste0("C", leiden_communities)
  )
  comm_path <- paste0(arm_prefix, ".communities.tsv")
  write_tsv(comm_df, comm_path)
  message(sprintf("\n  [OUTPUT] Communities: %s (%d arms, %d communities)",
                  comm_path, nrow(comm_df), length(unique(comm_df$community))))

  # 2. Distance matrix TSV (for Mantel test in Step 5)
  dist_df <- as.data.frame(arm_dist_mat)
  dist_path <- paste0(prefix, ".dist_matrix.tsv")
  write.table(dist_df, dist_path, sep = "\t", quote = FALSE, col.names = NA)
  message(sprintf("  [OUTPUT] Distance matrix: %s (%d x %d)", dist_path, nrow(dist_df), ncol(dist_df)))

  # 3. Leiden scan TSV
  scan_path <- paste0(arm_prefix, ".leiden_scan.tsv")
  write_tsv(leiden_results, scan_path)
  message(sprintf("  [OUTPUT] Leiden scan: %s (%d resolutions tested)", scan_path, nrow(leiden_results)))

  # Validation checks
  stopifnot("All arms must be assigned" = length(leiden_communities) == n_arms)
  message(sprintf("\n  [CHECK] %d arms assigned to %d communities", n_arms, optimal_k))
  message(sprintf("  [CHECK] Output files written to: %s", output_dir))

# =============================================================================
# SEQUENCE-LEVEL clustering
# =============================================================================
} else {  # level == "sequence"

  message(sprintf("\n[SEQUENCE-LEVEL] %d sequences", length(all_names)))

  # Determine k values to scan
  if (!is.null(opt$`k-nn-scan`)) {
    k_values <- as.integer(trimws(unlist(strsplit(opt$`k-nn-scan`, ","))))
  } else {
    k_values <- opt$`k-nn`
  }

  # Cap k values at n-1
  n_seqs <- nrow(dist_mat)
  k_values <- k_values[k_values < n_seqs]
  message(sprintf("  k-NN values to test: %s", paste(k_values, collapse = ", ")))

  k_results <- data.frame(
    k = integer(),
    resolution = numeric(),
    n_communities = integer(),
    modularity = numeric()
  )

  resolution_range <- seq(res_min, res_max, by = res_step)
  message(sprintf("  Resolution range: %.1f to %.1f by %.2f (%d values)",
                  res_min, res_max, res_step, length(resolution_range)))

  for (k in k_values) {
    message(sprintf("\n  Testing k=%d...", k))
    g_seqs <- build_knn_graph(dist_mat, k = k)

    for (res in resolution_range) {
      leiden_result <- cluster_leiden(g_seqs, resolution = res,
                                      objective_function = "modularity")
      memb <- membership(leiden_result)
      mod_val <- modularity(g_seqs, memb, weights = E(g_seqs)$weight)
      k_results <- rbind(k_results, data.frame(
        k = k, resolution = res,
        n_communities = max(memb), modularity = mod_val
      ))
    }
  }

  # Find optimal (k, resolution) within the valid community count range
  min_comm <- opt$`min-communities`
  max_comm <- opt$`max-communities`
  message(sprintf("  Filtering for %d-%d communities...", min_comm, max_comm))
  valid_results <- k_results %>% filter(n_communities >= min_comm & n_communities <= max_comm)
  if (nrow(valid_results) == 0) {
    message(sprintf("  [WARN] No results with %d-%d communities, using all results", min_comm, max_comm))
    message(sprintf("  Community range in scan: %d-%d", min(k_results$n_communities), max(k_results$n_communities)))
    message("  Consider adjusting --min-communities / --max-communities or --k-nn-scan values")
    valid_results <- k_results
  }

  optimal_row <- valid_results[which.max(valid_results$modularity), ]
  optimal_k_nn <- optimal_row$k
  optimal_res_seq <- optimal_row$resolution
  optimal_n_comm <- optimal_row$n_communities

  message(sprintf("\n  [RESULT] Optimal: k=%d, resolution=%.2f, n_communities=%d, modularity=%.4f",
                  optimal_k_nn, optimal_res_seq, optimal_n_comm, optimal_row$modularity))

  # Build final graph and cluster
  message("  Building final k-NN graph with optimal k...")
  g_final <- build_knn_graph(dist_mat, k = optimal_k_nn)
  leiden_final <- cluster_leiden(g_final, resolution = optimal_res_seq,
                                  objective_function = "modularity")
  seq_communities <- as.integer(membership(leiden_final))
  names(seq_communities) <- all_names

  # Map to arm info for composition analysis
  chrom_arm <- map_to_arm(all_names, opt$organism)

  # Analyze composition
  message("\n  Community composition:")
  comp_df <- data.frame(
    Name = all_names,
    Community = seq_communities,
    ChromArm = chrom_arm,
    stringsAsFactors = FALSE
  )

  for (c in sort(unique(seq_communities))) {
    subset <- comp_df[comp_df$Community == c, ]
    arm_tab <- sort(table(subset$ChromArm), decreasing = TRUE)
    dominant <- names(arm_tab)[1]
    dom_pct <- round(100 * arm_tab[1] / nrow(subset), 1)
    top_arms <- paste(head(names(arm_tab), 3), collapse = ", ")
    message(sprintf("    C%d: %d seqs, %d arms (dominant: %s %.1f%%, top: %s)",
                    c, nrow(subset), length(arm_tab), dominant, dom_pct, top_arms))
  }

  # --- Save outputs (seq-level prefix: {prefix}.seq-leiden.*) ---
  seq_prefix <- paste0(prefix, ".seq-leiden")

  # 1. Communities TSV (per-sequence)
  comm_df <- tibble(
    arm = names(seq_communities),
    community = paste0("C", seq_communities)
  )
  comm_path <- paste0(seq_prefix, ".communities.tsv")
  write_tsv(comm_df, comm_path)
  message(sprintf("\n  [OUTPUT] Communities: %s (%d sequences, %d communities)",
                  comm_path, nrow(comm_df), length(unique(comm_df$community))))

  # 2. k-scan results
  scan_path <- paste0(seq_prefix, ".leiden_scan.tsv")
  write_tsv(k_results, scan_path)
  message(sprintf("  [OUTPUT] k-scan: %s (%d rows)", scan_path, nrow(k_results)))

  # Validation
  stopifnot("All sequences must be assigned" = length(seq_communities) == n_seqs)
  message(sprintf("\n  [CHECK] %d sequences assigned to %d communities", n_seqs, optimal_n_comm))
}

message("\n", "=" %>% strrep(60))
message("detect_communities.R completed successfully")
message("=" %>% strrep(60))
