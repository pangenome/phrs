#!/usr/bin/env python3
"""Sequence-level correlation: odgi Jaccard similarity vs Hi-C contact.

For each pair of subtelomeric sequences on different chromosomes, compares:
  - Jaccard similarity from the pangenome graph (odgi similarity)
  - Hi-C/Pore-C/CiFi contact at their exact genomic coordinates (cooler)

No arm-level aggregation — each sequence pair is one data point.
The Hi-C data determines which sample and pairs to check.

Supports three organisms:
  - rpe1:  RPE1#1#chr10_parm:4233-500000 → chr10_HAP1:4233-500000
  - human: HG002#1#CM088242.1:82897078-82942077_chr17_qarm → chr17_PATERNAL:82897078-82942077
  - mouse: B6#1#chr10_parm:8494-500000:1-490000 → B6#1#chr10:8494-498494

Usage:
    python3 sequence_hic_correlation.py \
        --similarity pggb/sim.tsv.gz \
        --fai flanks.fa.gz.fai \
        --matrix porec.mcool --resolution 50000 \
        --organism rpe1 \
        --output-prefix rpe1_seqlevel

    python3 sequence_hic_correlation.py \
        --similarity pggb/sim.tsv.gz \
        --fai hprcv2.telo_trimmed.p95.id95.fa.gz.fai \
        --matrix HG002.mcool --resolution 50000 \
        --organism human --sample HG002 \
        --hap-map "1:PATERNAL,2:MATERNAL" \
        --output-prefix hg002_seqlevel
"""

import argparse
import gzip
import itertools
import logging
import os
import re
import sys
import warnings

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

warnings.filterwarnings("ignore", category=FutureWarning)

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s %(levelname)s %(message)s",
)
logger = logging.getLogger(__name__)


# ============================================================================
# Sequence name → cooler coordinate mapping
# ============================================================================

def _parse_pansn(seq_name):
    """Split PanSN name into (sample, haplotype, rest).
    E.g., 'RPE1#1#chr10_parm:4233-500000' → ('RPE1', '1', 'chr10_parm:4233-500000')
    """
    parts = seq_name.split("#")
    if len(parts) >= 3:
        return parts[0], parts[1], "#".join(parts[2:])
    return None, None, seq_name


def _get_chr_arm(seq_name):
    """Extract (chromosome, arm) from sequence name.
    Returns (chr10, p) or (chr17, q) etc.
    """
    stripped = seq_name.split("#")[-1] if "#" in seq_name else seq_name
    m_chr = re.search(r"(chr[0-9XYM]+)", stripped)
    if not m_chr:
        return None, None
    chrom = m_chr.group(1)
    if "_parm" in seq_name:
        arm = "p"
    elif "_qarm" in seq_name:
        arm = "q"
    else:
        arm = None
    return chrom, arm


def seq_to_cooler_region(seq_name, organism, hap_map=None):
    """Map a sequence name to cooler coordinates.

    Returns (cooler_chrom, start, end, base_chr, arm) or None.
    """
    sample, hap, rest = _parse_pansn(seq_name)
    base_chr, arm = _get_chr_arm(seq_name)
    if not base_chr or not arm:
        return None

    if organism == "rpe1":
        # RPE1#1#chr10_parm:4233-500000 → chr10_HAP1:4233-500000
        # Also handles flanking: RPE1#1#chr10_parm_flank:69233-169233
        m = re.match(r"(chr\w+)_[pq]arm(?:_flank)?:(\d+)-(\d+)", rest)
        if not m:
            return None
        start, end = int(m.group(2)), int(m.group(3))
        cooler_chrom = f"{base_chr}_HAP{hap}"
        return cooler_chrom, start, end, base_chr, arm

    elif organism == "human":
        # HG002#1#CM088242.1:82897078-82942077_chr17_qarm
        # Also handles flanking: CHM13#0#chr10_parm_flank:72489-172489
        # Coordinates are absolute chromosome coordinates.
        m_coords = re.match(r"[^:]+:(\d+)-(\d+)", rest)
        if not m_coords:
            return None
        start, end = int(m_coords.group(1)), int(m_coords.group(2))
        # Default human hap mapping: 0="" (CHM13 bare chroms), 1=_PATERNAL, 2=_MATERNAL
        default_human_hap = {"0": "", "1": "_PATERNAL", "2": "_MATERNAL"}
        if hap_map:
            suffix = hap_map.get(hap, default_human_hap.get(hap, f"_HAP{hap}"))
        else:
            suffix = default_human_hap.get(hap, f"_HAP{hap}")
        cooler_chrom = f"{base_chr}{suffix}"
        return cooler_chrom, start, end, base_chr, arm

    elif organism == "mouse":
        # B6#1#chr10_parm:8494-500000:1-490000 (PHR with subregion)
        # or B6#1#chr10_parm:8494-500000 (full flank)
        m = re.match(r"(chr\w+)_[pq]arm(?:_flank)?:(\d+)-(\d+)(?::(\d+)-(\d+))?", rest)
        if not m:
            return None
        flank_start = int(m.group(2))
        flank_end = int(m.group(3))
        if m.group(4) is not None:
            # Subregion: absolute coords = flank_start + sub_start - 1
            sub_start = int(m.group(4))
            sub_end = int(m.group(5))
            start = flank_start + sub_start - 1
            end = flank_start + sub_end - 1
        else:
            start = flank_start
            end = flank_end
        # Cooler chrom: use hap_map if provided (e.g., B6→PATERNAL, CAST→MATERNAL)
        # Otherwise fall back to PanSN naming (sample#hap#chr)
        if hap_map:
            suffix = hap_map.get(hap, hap_map.get(sample, f"_{sample}"))
            cooler_chrom = f"{base_chr}{suffix}"
        else:
            cooler_chrom = f"{sample}#{hap}#{base_chr}"
        return cooler_chrom, start, end, base_chr, arm

    return None


# ============================================================================
# Hi-C contact extraction
# ============================================================================

def extract_hic_contact(clr, region_a, region_b):
    """Extract total balanced Hi-C contact between two regions.

    Returns (contact_sum, n_valid_bins) or (0.0, 0).
    """
    try:
        mat = clr.matrix(balance=True).fetch(region_a, region_b)
        valid = ~np.isnan(mat)
        if valid.any():
            return float(np.nansum(mat)), int(valid.sum())
        return 0.0, 0
    except Exception as e:
        logger.debug("  Cooler fetch failed for %s vs %s: %s", region_a, region_b, e)
        return 0.0, 0


# ============================================================================
# Similarity lookup
# ============================================================================

def load_similarity_matrix(sim_path, seq_set=None):
    """Load odgi similarity TSV into a dict of {(seq_a, seq_b): jaccard}.

    If seq_set is provided, only load pairs where both sequences are in the set.
    """
    logger.info("Loading similarity matrix from %s", sim_path)
    opener = gzip.open if sim_path.endswith(".gz") else open
    sim = {}
    n_total = 0
    n_kept = 0
    with opener(sim_path, "rt") as f:
        header = f.readline()
        for line in f:
            n_total += 1
            if n_total % 5_000_000 == 0:
                logger.info("  Read %dM lines, kept %d pairs", n_total // 1_000_000, n_kept)
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 6:
                continue
            seq_a, seq_b = cols[0], cols[1]
            jaccard = float(cols[5])
            # Filter to sequences of interest
            if seq_set and (seq_a not in seq_set or seq_b not in seq_set):
                continue
            # Store both directions for lookup
            sim[(seq_a, seq_b)] = jaccard
            sim[(seq_b, seq_a)] = jaccard
            n_kept += 1

    logger.info("  Loaded %d pairs from %d total lines", n_kept, n_total)
    return sim


# ============================================================================
# Main
# ============================================================================

def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--similarity", required=True,
                        help="odgi similarity TSV or TSV.GZ (from odgi similarity --all)")
    parser.add_argument("--fai", required=True,
                        help="FAI index of the sequences used for similarity (defines the sequence universe)")
    parser.add_argument("--matrix", required=True,
                        help="Hi-C/Pore-C/CiFi matrix (.mcool or .cool)")
    parser.add_argument("--resolution", type=int, default=50000,
                        help="Resolution for .mcool [default: 50000]")
    parser.add_argument("--organism", required=True, choices=["rpe1", "human", "mouse"],
                        help="Organism (determines coordinate mapping)")
    parser.add_argument("--sample", default=None,
                        help="For human: sample name to filter sequences (e.g., HG002). "
                             "If None, uses all sequences.")
    parser.add_argument("--hap-map", default=None,
                        help="Haplotype→suffix mapping, comma-separated. "
                             "E.g., '1:PATERNAL,2:MATERNAL' for HG002. "
                             "Default: 1:_HAP1,2:_HAP2 for rpe1; 1:_PATERNAL,2:_MATERNAL for human")
    parser.add_argument("--output-prefix", required=True,
                        help="Output prefix for TSV and plot")
    parser.add_argument("--min-region-bp", type=int, default=5000,
                        help="Minimum region size in bp to include [default: 5000]")
    parser.add_argument("--exclude-arms", default=None,
                        help="Comma-separated arms to exclude (e.g. chr13_p,chrX_q)")
    parser.add_argument("--arm-filter", default=None, choices=["p", "q"],
                        help="Keep only sequences on this chromosome arm (p or q). "
                             "Restricts the correlation to within-arm inter-chromosomal "
                             "pairs (p-p or q-q). Default: all arms.")
    args = parser.parse_args()

    # Parse haplotype mapping
    hap_map = {}
    if args.hap_map:
        for item in args.hap_map.split(","):
            k, v = item.split(":")
            hap_map[k] = f"_{v}" if v and not v.startswith("_") else v
    elif args.organism == "rpe1":
        hap_map = {"1": "_HAP1", "2": "_HAP2"}
    elif args.organism == "human":
        hap_map = {"1": "_PATERNAL", "2": "_MATERNAL"}
    # mouse: no default (uses PanSN chrom names)

    # --- Step 1: Read FAI to get sequence universe ---
    logger.info("Step 1: Reading sequence universe from %s", args.fai)
    sequences = {}  # seq_name → (cooler_chrom, start, end, base_chr, arm)
    with open(args.fai) as f:
        for line in f:
            cols = line.strip().split("\t")
            seq_name = cols[0]
            seq_len = int(cols[1])

            # Filter by sample if specified (human: only use HG002's sequences)
            if args.sample:
                sample, _, _ = _parse_pansn(seq_name)
                if sample != args.sample:
                    continue

            # Filter by minimum size
            if seq_len < args.min_region_bp:
                logger.debug("  Skipping %s: %d bp < %d bp minimum", seq_name, seq_len, args.min_region_bp)
                continue

            result = seq_to_cooler_region(seq_name, args.organism, hap_map)
            if result is None:
                logger.warning("  Could not parse coordinates for: %s", seq_name)
                continue
            sequences[seq_name] = result

    logger.info("  %d sequences mapped to cooler coordinates", len(sequences))

    # Filter excluded arms
    if args.exclude_arms:
        exclude_set = set(a.strip() for a in args.exclude_arms.split(","))
        before = len(sequences)
        sequences = {k: v for k, v in sequences.items()
                     if v[3] + "_" + v[4] not in exclude_set}  # base_chr + "_" + arm
        logger.info("  Excluded %d sequences (arms: %s), %d remaining",
                     before - len(sequences), args.exclude_arms, len(sequences))

    # Restrict to a single chromosome arm (p or q) if requested.
    # arm field (v[4]) is "p" or "q" from _get_chr_arm().
    if args.arm_filter:
        before = len(sequences)
        sequences = {k: v for k, v in sequences.items() if v[4] == args.arm_filter}
        logger.info("  Arm filter '%s': kept %d of %d sequences",
                     args.arm_filter, len(sequences), before)

    if len(sequences) < 2:
        logger.error("Too few sequences (%d). Check --organism, --sample, --fai.", len(sequences))
        sys.exit(1)

    # --- Step 2: Load cooler ---
    logger.info("Step 2: Loading cooler %s", args.matrix)
    if args.matrix.endswith(".mcool"):
        uri = f"{args.matrix}::resolutions/{args.resolution}"
    else:
        uri = args.matrix
    import cooler
    clr = cooler.Cooler(uri)
    cooler_chroms = set(clr.chromnames)
    logger.info("  Cooler has %d chromosomes, resolution %d bp",
                len(cooler_chroms), clr.binsize)

    # Validate that our sequences map to cooler chromosomes
    valid_seqs = {}
    for seq_name, (cooler_chrom, start, end, base_chr, arm) in sequences.items():
        if cooler_chrom in cooler_chroms:
            chrom_size = clr.chromsizes[cooler_chrom]
            # Clamp coordinates to chromosome size
            start = max(0, start)
            end = min(end, chrom_size)
            if end - start >= args.min_region_bp:
                valid_seqs[seq_name] = (cooler_chrom, start, end, base_chr, arm)
        else:
            logger.debug("  Cooler chrom not found: %s (from %s)", cooler_chrom, seq_name)

    logger.info("  %d sequences have valid cooler coordinates (from %d total)",
                len(valid_seqs), len(sequences))

    if len(valid_seqs) < 2:
        logger.error("Too few valid sequences (%d). Check cooler chromosome names.", len(valid_seqs))
        sys.exit(1)

    # --- Step 3: Load similarity matrix (filtered to valid sequences) ---
    logger.info("Step 3: Loading similarity matrix")
    sim = load_similarity_matrix(args.similarity, seq_set=set(valid_seqs.keys()))

    # --- Step 4: Enumerate inter-chromosomal pairs and query Hi-C ---
    logger.info("Step 4: Querying Hi-C contacts for inter-chromosomal pairs")
    seq_names = sorted(valid_seqs.keys())
    results = []
    n_pairs = 0
    n_inter = 0

    for i, seq_a in enumerate(seq_names):
        cooler_chrom_a, start_a, end_a, chr_a, arm_a = valid_seqs[seq_a]
        if (i + 1) % 20 == 0:
            logger.info("  Processing sequence %d/%d (%s), %d inter-chr pairs so far",
                        i + 1, len(seq_names), seq_a, n_inter)

        for j in range(i + 1, len(seq_names)):
            seq_b = seq_names[j]
            cooler_chrom_b, start_b, end_b, chr_b, arm_b = valid_seqs[seq_b]

            # Skip intra-chromosomal pairs (same base chromosome)
            if chr_a == chr_b:
                continue

            n_inter += 1

            # Get Hi-C contact at exact coordinates
            region_a = f"{cooler_chrom_a}:{start_a}-{end_a}"
            region_b = f"{cooler_chrom_b}:{start_b}-{end_b}"
            contact, n_bins = extract_hic_contact(clr, region_a, region_b)

            # Skip pairs where all bins are ICE-masked (missing data, not "no contact")
            if n_bins == 0:
                continue

            # Normalize: average balanced contact per valid bin pair
            # (consistent with cooltools expected_trans approach)
            contact_norm = contact / n_bins

            # Get Jaccard similarity
            jaccard = sim.get((seq_a, seq_b), 0.0)

            results.append({
                "seq_a": seq_a,
                "seq_b": seq_b,
                "chr_a": chr_a,
                "arm_a": f"{chr_a}_{arm_a}",
                "chr_b": chr_b,
                "arm_b": f"{chr_b}_{arm_b}",
                "size_a": end_a - start_a,
                "size_b": end_b - start_b,
                "jaccard": jaccard,
                "hic_contact_raw": contact,
                "hic_contact_norm": contact_norm,
                "hic_bins": n_bins,
            })

    logger.info("  Total inter-chromosomal pairs: %d", n_inter)

    # --- Step 5: Output and correlate ---
    logger.info("Step 5: Computing correlation and writing output")
    df = pd.DataFrame(results)

    # Write full table
    out_tsv = f"{args.output_prefix}_seqlevel.tsv"
    df.to_csv(out_tsv, sep="\t", index=False)
    logger.info("  Wrote %d pairs to %s", len(df), out_tsv)

    # Spearman correlation (all pairs, including zero Jaccard and zero contact)
    rho_all, p_all = spearmanr(df["jaccard"], df["hic_contact_norm"])
    logger.info("  Spearman (all %d pairs): rho=%.4f, p=%.2e", len(df), rho_all, p_all)

    # Spearman on pairs with nonzero Jaccard
    df_nz = df[df["jaccard"] > 0]
    if len(df_nz) > 2:
        rho_nz, p_nz = spearmanr(df_nz["jaccard"], df_nz["hic_contact_norm"])
        logger.info("  Spearman (nonzero Jaccard, %d pairs): rho=%.4f, p=%.2e",
                    len(df_nz), rho_nz, p_nz)
    else:
        rho_nz, p_nz = np.nan, np.nan

    # Spearman on pairs with nonzero contact
    df_nc = df[df["hic_contact_norm"] > 0]
    if len(df_nc) > 2:
        rho_nc, p_nc = spearmanr(df_nc["jaccard"], df_nc["hic_contact_norm"])
        logger.info("  Spearman (nonzero contact, %d pairs): rho=%.4f, p=%.2e",
                    len(df_nc), rho_nc, p_nc)
    else:
        rho_nc, p_nc = np.nan, np.nan

    # Write summary
    out_summary = f"{args.output_prefix}_seqlevel_summary.tsv"
    with open(out_summary, "w") as f:
        f.write("test\tn_pairs\tspearman_rho\tp_value\n")
        f.write(f"all_pairs\t{len(df)}\t{rho_all}\t{p_all}\n")
        f.write(f"nonzero_jaccard\t{len(df_nz)}\t{rho_nz}\t{p_nz}\n")
        f.write(f"nonzero_contact\t{len(df_nc)}\t{rho_nc}\t{p_nc}\n")
    logger.info("  Summary written to %s", out_summary)

    # --- Step 6: Scatter plot ---
    logger.info("Step 6: Generating scatter plot")
    fig, axes = plt.subplots(1, 2, figsize=(14, 6))

    # Left: all pairs
    ax = axes[0]
    ax.scatter(df["jaccard"], df["hic_contact_norm"], alpha=0.3, s=8, c="steelblue", edgecolors="none")
    ax.set_xlabel("Jaccard similarity (per sequence pair)", fontsize=10)
    ax.set_ylabel("Hi-C contact (size-normalized, O/E)", fontsize=10)
    ax.set_title(f"All pairs (n={len(df):,})\nSpearman \u03c1={rho_all:.3f}, p={p_all:.2e}",
                 fontsize=11)
    ax.axhline(0, color="gray", linewidth=0.5, linestyle="--")

    # Right: log-scale contact for pairs with nonzero contact
    ax = axes[1]
    if len(df_nc) > 0:
        ax.scatter(df_nc["jaccard"], df_nc["hic_contact_norm"],
                   alpha=0.3, s=8, c="steelblue", edgecolors="none")
        ax.set_yscale("log")
        ax.set_title(f"Nonzero contact (n={len(df_nc):,})\nSpearman \u03c1={rho_nc:.3f}, p={p_nc:.2e}",
                     fontsize=11)
    else:
        ax.set_title("No nonzero contact pairs")
    ax.set_xlabel("Jaccard similarity (per sequence pair)", fontsize=10)
    ax.set_ylabel("Hi-C contact (size-normalized, O/E, log scale)", fontsize=10)

    plt.suptitle(f"{os.path.basename(args.output_prefix)}: Sequence-level similarity vs Hi-C contact",
                 fontsize=13, fontweight="bold")

    detail = (
        f"SEQUENCE-LEVEL: each dot = one pairwise comparison between two subtelomeric sequences "
        f"from different chromosome arms. X = Jaccard similarity (odgi). "
        f"Y = O/E normalized inter-chromosomal Hi-C contact at the corresponding bins."
    )
    fig.text(0.5, 0.01, detail, fontsize=6.5, ha='center', va='bottom',
             color='#888888', fontstyle='italic')

    plt.tight_layout(rect=[0, 0.03, 1, 0.96])
    out_plot = f"{args.output_prefix}_seqlevel_scatter.pdf"
    plt.savefig(out_plot, dpi=150, bbox_inches="tight")
    logger.info("  Plot saved to %s", out_plot)

    logger.info("Done.")


if __name__ == "__main__":
    main()
