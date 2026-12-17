#!/usr/bin/env python3
"""
Hi-C Validation of Subtelomeric Community Structure

Tests whether chromosome arms in the same sequence-similarity community
show elevated inter-chromosomal Hi-C contacts at their subtelomeric regions.

Supports .mcool and .cool formats via cooler. For HiCExplorer .h5 files,
convert first: hicConvertFormat -m in.h5 -o out.cool --inputFormat h5 --outputFormat cool

  - Diploid .mcool with --chrom-parts BED (maternal/paternal haplotypes)
  - Haploid .cool with --fai (any PanSN-named assembly, converted from .h5)

Usage:
  # Diploid .mcool
  python analyze_hic_communities.py \
    --sample HG002 \
    --matrix HG002.mcool \
    --resolution 160000 \
    --chrom-parts HG002_chrom_parts.bed \
    --output-dir PHR_III/hic_validation

  # Haploid .cool (converted from .h5)
  python analyze_hic_communities.py \
    --sample CHM13 \
    --matrix chm13.hic.merged50.corrected.cool \
    --fai chm13v2.0_maskedY_rCRS.fa.PanSN.fa.gz.fai \
    --output-dir PHR_III/hic_validation
"""

import argparse
import itertools
import os
import random
import re
import sys
import warnings

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
from scipy.spatial.distance import squareform, pdist
from scipy.stats import mannwhitneyu, spearmanr
from sklearn.manifold import MDS

warnings.filterwarnings("ignore", category=FutureWarning)

# Canonical nuclear chromosomes per organism
CANONICAL_CHROMS_HUMAN = {f"chr{i}" for i in range(1, 23)} | {"chrX", "chrY"}
CANONICAL_CHROMS_MOUSE = {f"chr{i}" for i in range(1, 20)} | {"chrX", "chrY"}
CANONICAL_CHROMS = CANONICAL_CHROMS_HUMAN  # default, overridden by --organism

# Mutable globals — populated in main() from --communities-tsv
ARM_COMMUNITIES = {}
ARM_TO_COMMUNITY = {}
COMMUNITY_PALETTE = {}
SINGLETON_COMMUNITIES = set()
MULTI_ARM_COMMUNITIES = {}
SUPPLEMENTARY_ARMS = []  # arms assigned S1, S2, ... labels

_BASE_PALETTE = [
    "#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", "#FF7F00", "#A65628",
    "#F781BF", "#999999", "#66C2A5", "#FC8D62", "#8DA0CB", "#E78AC3",
    "#A6D854", "#FFD92F", "#E5C494", "#B3B3B3", "#1B9E77", "#D95F02",
    "#7570B3", "#E7298A", "#66A61E", "#E6AB02", "#A6761D", "#666666",
]


def _community_sort_key(name):
    """Sort community names like C1, C2, ..., C10, MC1, SC12 numerically."""
    digits = re.sub(r"[^0-9]", "", name)
    prefix = re.sub(r"[0-9]", "", name)
    return (prefix, int(digits) if digits else 0)


def _normalize_arm_label(arm):
    """Normalize arm label to short format: chr10_parm -> chr10_p, B6#1#chr10_p -> chr10_p."""
    arm = re.sub(r"^[^#]+#[^#]+#", "", arm)  # Strip PanSN prefix
    arm = re.sub(r"arm$", "", arm)             # Strip 'arm' suffix (chr10_parm -> chr10_p)
    return arm


def load_communities_tsv(path):
    """Load communities TSV (from detect_communities.R).

    Format: two columns, tab-separated, with header: arm\tcommunity
    Arm labels are normalized (PanSN prefix stripped) so they match contact matrix arm labels.
    Returns: dict of {community_name: [arm_labels]}
    """
    comm_to_arms = {}
    arm_to_comm = {}
    with open(path) as f:
        header = f.readline()
        for line in f:
            parts = line.strip().split("\t")
            if len(parts) < 2:
                continue
            arm, comm = _normalize_arm_label(parts[0]), parts[1]
            arm_to_comm[arm] = comm
            if comm not in comm_to_arms:
                comm_to_arms[comm] = []
            comm_to_arms[comm].append(arm)
    return comm_to_arms, arm_to_comm


def _init_communities(communities_tsv=None, force_unassigned=None, organism="human"):
    """Initialize global ARM_COMMUNITIES etc. from TSV or defaults.

    If force_unassigned is provided, those arms are removed from their Leiden community
    and assigned supplementary labels S1, S2, ... (singleton communities).
    Arms not present in any community also get S labels.
    All S-labelled arms are pooled as S_all for a grouped W/B bootstrap.
    """
    global ARM_COMMUNITIES, ARM_TO_COMMUNITY, COMMUNITY_PALETTE
    global SINGLETON_COMMUNITIES, MULTI_ARM_COMMUNITIES, SUPPLEMENTARY_ARMS

    if communities_tsv:
        print(f"  Loading communities from: {communities_tsv}")
        ARM_COMMUNITIES, ARM_TO_COMMUNITY = load_communities_tsv(communities_tsv)
        n_comms = len(ARM_COMMUNITIES)
        n_arms = sum(len(v) for v in ARM_COMMUNITIES.values())
        print(f"  [DEBUG] Loaded {n_comms} communities, {n_arms} arm mappings")
        for name in sorted(ARM_COMMUNITIES.keys(), key=_community_sort_key):
            print(f"    {name}: {', '.join(ARM_COMMUNITIES[name])}")
    else:
        raise ValueError(
            "No --communities-tsv provided. "
            "Pass the arm-level communities TSV file."
        )

    # Force-unassign specified arms from their Leiden community
    if force_unassigned:
        for arm_str in force_unassigned:
            if arm_str in ARM_TO_COMMUNITY:
                old_comm = ARM_TO_COMMUNITY.pop(arm_str)
                if old_comm in ARM_COMMUNITIES:
                    ARM_COMMUNITIES[old_comm] = [
                        a for a in ARM_COMMUNITIES[old_comm] if a != arm_str
                    ]
                    if not ARM_COMMUNITIES[old_comm]:
                        del ARM_COMMUNITIES[old_comm]
                print(f"  Force-unassigned: {arm_str} (was {old_comm})")

    # Assign supplementary labels (S1, S2, ...) to community-less arms
    canon = CANONICAL_CHROMS_MOUSE if organism == "mouse" else CANONICAL_CHROMS_HUMAN
    all_possible_arms = set()
    for chrom in canon:
        all_possible_arms.add(f"{chrom}_p")
        all_possible_arms.add(f"{chrom}_q")
    unassigned = sorted(all_possible_arms - set(ARM_TO_COMMUNITY.keys()))
    SUPPLEMENTARY_ARMS.clear()
    for i, arm in enumerate(unassigned, 1):
        label = f"S{i}"
        ARM_TO_COMMUNITY[arm] = label
        ARM_COMMUNITIES[label] = [arm]
        SUPPLEMENTARY_ARMS.append(arm)
    if SUPPLEMENTARY_ARMS:
        print(f"  Supplementary arms (S1-S{len(SUPPLEMENTARY_ARMS)}): "
              f"{', '.join(SUPPLEMENTARY_ARMS)}")

    # Build palette (auto-generate for unknown names)
    COMMUNITY_PALETTE.clear()
    for i, name in enumerate(sorted(ARM_COMMUNITIES.keys(), key=_community_sort_key)):
        COMMUNITY_PALETTE[name] = _BASE_PALETTE[i % len(_BASE_PALETTE)]

    # Identify singletons (includes supplementary S labels)
    SINGLETON_COMMUNITIES.clear()
    for k, v in ARM_COMMUNITIES.items():
        if len(v) < 2:
            SINGLETON_COMMUNITIES.add(k)
    MULTI_ARM_COMMUNITIES.clear()
    MULTI_ARM_COMMUNITIES.update({k: v for k, v in ARM_COMMUNITIES.items()
                                   if k not in SINGLETON_COMMUNITIES})


# ============================================================================
# Data loading
# ============================================================================

def parse_chrom_parts_bed(bed_path):
    """Parse HG002_chrom_parts.bed -> dict of {chrom: {part: (start, end)}}."""
    parts = {}
    with open(bed_path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            fields = line.split("\t")
            chrom, start, end, part = fields[0], int(fields[1]), int(fields[2]), fields[3]
            if chrom not in parts:
                parts[chrom] = {}
            parts[chrom][part] = (start, end)
    return parts


def make_subtelomeric_regions(chrom_parts, window_size=500000, per_haplotype=False):
    """Create subtelomeric region definitions from chromosome part boundaries.

    For each chromosome arm, define a 500kb window at the telomeric end:
      - p-arm: first 500kb (0 to window_size)
      - q-arm: last 500kb (chrom_end - window_size to chrom_end)

    If per_haplotype=True, keep haplotype in arm_label (e.g., chr1_MATERNAL_p)
    so that maternal and paternal are treated as separate physical chromosomes.

    Returns: list of (chrom, start, end, arm_label) tuples.
    """
    regions = []
    for chrom, parts in sorted(chrom_parts.items()):
        # Keep only canonical chromosomes (skip chrM, random/unplaced scaffolds)
        base_chr = chrom.replace("_MATERNAL", "").replace("_PATERNAL", "").replace("_HAP1", "").replace("_HAP2", "")
        if base_chr not in CANONICAL_CHROMS:
            continue

        label_prefix = chrom if per_haplotype else base_chr

        if "p" in parts:
            p_start, p_end = parts["p"]
            # p-arm subtelomeric: first window_size bp from chromosome start
            reg_end = min(p_start + window_size, p_end)
            arm_label = label_prefix + "_p"
            regions.append((chrom, p_start, reg_end, arm_label))

        if "q" in parts:
            q_start, q_end = parts["q"]
            # q-arm subtelomeric: last window_size bp of chromosome
            # For q-arm, the telomeric end is at q_end (end of chromosome)
            chrom_end = q_end
            reg_start = max(chrom_end - window_size, q_start)
            arm_label = label_prefix + "_q"
            regions.append((chrom, reg_start, chrom_end, arm_label))

    return regions


def make_haploid_subtelomeric_regions(fai_path, window_size=500000, per_haplotype=False,
                                      hap_map=None):
    """Create subtelomeric regions from .fai for any PanSN-named haploid assembly.

    Strips PanSN prefix (e.g., CHM13#0#, HG002#2#, HG02559#1#) to get base
    chromosome name. Takes first/last window_size bp as p/q arm regions.

    If per_haplotype=True, keep the full PanSN name in arm labels. For truly
    haploid assemblies this has no effect (one entry per chromosome).

    If hap_map is provided (e.g., {"1": "_PATERNAL", "2": "_MATERNAL"}), PanSN
    haplotype numbers are mapped to cooler-compatible chromosome name suffixes.
    Without hap_map, the FAI chromosome name is used as-is for the BED chrom
    column (works when FAI already has cooler-compatible names like chr1_PATERNAL).

    Returns: list of (chrom, start, end, arm_label) tuples.
    """
    regions = []
    with open(fai_path) as f:
        for line in f:
            fields = line.strip().split("\t")
            chrom = fields[0]
            chrom_len = int(fields[1])

            # Strip PanSN prefix: SAMPLE#HAP# → chr...
            # Also handle HiC-Pro naming: chr1_PATERNAL → chr1
            pansn_match = re.match(r"^([^#]+)#([^#]+)#(.+)$", chrom)
            if pansn_match:
                hap = pansn_match.group(2)
                raw_chr = pansn_match.group(3)
            else:
                hap = None
                raw_chr = chrom

            base_chr = re.sub(r"_(PATERNAL|MATERNAL|HAP[12])$", "", raw_chr)
            if base_chr not in CANONICAL_CHROMS:
                continue

            # Map FAI chrom name to cooler-compatible chrom name
            if hap is not None and hap_map:
                suffix = hap_map.get(hap, "")
                cooler_chrom = base_chr + suffix
            elif hap is not None and not hap_map:
                raise ValueError(
                    f"FAI has PanSN names (e.g. '{chrom}') but no --hap-map provided. "
                    f"Cooler bins won't match. Pass --hap-map 'HAP:SUFFIX,...' "
                    f"(e.g. '1:PATERNAL,2:MATERNAL') to map PanSN haplotype numbers "
                    f"to cooler chromosome name suffixes."
                )
            else:
                # No PanSN prefix — use FAI name as-is (e.g. chr1_PATERNAL, chr1)
                cooler_chrom = chrom

            label_prefix = cooler_chrom if per_haplotype else base_chr

            # p-arm: first window_size bp
            arm_label = label_prefix + "_p"
            regions.append((cooler_chrom, 0, min(window_size, chrom_len), arm_label))

            # q-arm: last window_size bp
            arm_label = label_prefix + "_q"
            regions.append((cooler_chrom, max(0, chrom_len - window_size), chrom_len, arm_label))

    return regions


HAP_TO_SUFFIX = {"0": "", "1": "_PATERNAL", "2": "_MATERNAL"}

# RPE-1 uses _HAP1/_HAP2 naming in the cooler
RPE1_HAP_TO_SUFFIX = {"1": "_HAP1", "2": "_HAP2"}


def make_phr_regions(phr_tsv, sample, per_haplotype=False, hap_map=None):
    """Create subtelomeric regions from PHR intervals instead of fixed windows.

    Reads the all-vs-all PHR TSV and extracts actual PHR coordinates for the
    given sample. Only includes arms where a PHR was found (region_start != '.').

    Args:
        phr_tsv: path to all-vs-all.p95.id95.len.tsv
        sample: sample name (e.g., 'HG002', 'CHM13'), or None to load all samples
        per_haplotype: if True, keep haplotype in arm label
        hap_map: dict mapping PanSN haplotype number to cooler suffix (e.g., {"1": "_PATERNAL"})

    Returns: list of (chrom, start, end, arm_label) tuples in mcool coordinates.
    """
    regions = []
    with open(phr_tsv) as f:
        f.readline()  # skip header
        for line in f:
            parts = line.strip().split("\t")
            seq = parts[0]
            arm_type = parts[1]  # parm or qarm
            self_chr = parts[2]  # chr10, etc.
            region_start = parts[3]
            region_end = parts[4]

            # Parse PanSN: SAMPLE#HAP#chrN:start-end_chrN_Xarm
            tokens = seq.split("#")
            if len(tokens) < 3:
                continue
            sname = tokens[0]
            hap = tokens[1]
            if sample is not None and sname.upper() != sample.upper():
                continue

            # Skip arms with no PHR
            if region_start == "." or region_end == ".":
                continue

            region_start = int(region_start)
            region_end = int(region_end)

            # Parse assembly coordinates from the seq name (column 0), not self_chr (column 2).
            # e.g., HG002#1#chr10:135209917-135709916_chr10_qarm
            # or    HG00658#1#CM088773.1:2111-502110_chr1_parm (GenBank accession)
            # or    RPE1#1#chr10_parm:4233-500000 (no self_chr coordinates)
            seq_field = seq
            m_coords = re.search(r":(\d+)-(\d+)", seq_field)
            if m_coords:
                window_start = int(m_coords.group(1))
            else:
                print(f"  WARNING: Cannot parse coordinates from {seq_field}, skipping")
                continue

            # Extract base chromosome from self_chr (column 3).
            # Human: 'chr10:134254995-134754994' → 'chr10'
            # RPE-1/mouse: 'chr10' → 'chr10'
            chrom_name = self_chr.split(":")[0]

            # Absolute PHR coordinates in assembly
            abs_start = window_start + region_start
            abs_end = window_start + region_end

            # Map to mcool chromosome name
            # RPE-1 uses _HAP1/_HAP2, human/mouse uses _PATERNAL/_MATERNAL
            # If hap_map provided (F1 hybrid), use it for suffix mapping
            if hap_map:
                suffix = hap_map.get(hap, "")
            elif sname.startswith("RPE1"):
                suffix = RPE1_HAP_TO_SUFFIX.get(hap, "")
            else:
                suffix = HAP_TO_SUFFIX.get(hap, "")
            mcool_chrom = chrom_name + suffix

            # Base chromosome for canonical check
            if chrom_name not in CANONICAL_CHROMS:
                continue

            # Arm label
            pq = "p" if arm_type == "parm" else "q"
            if per_haplotype and suffix:
                arm_label = mcool_chrom + "_" + pq
            else:
                arm_label = chrom_name + "_" + pq

            regions.append((mcool_chrom, abs_start, abs_end, arm_label))

    return regions


def make_phr_flanking_regions(phr_tsv, sample, flanking_kb, per_haplotype=False,
                              hap_map=None):
    """Create flanking regions adjacent to PHRs (centromere-ward).

    Instead of returning the PHR coordinates themselves, returns the region
    just outside each PHR boundary toward the centromere:
      - p-arm: PHR is near telomere (position 0). Flanking = [abs_end, abs_end + flanking_kb*1000]
      - q-arm: PHR is near telomere (chromosome end). Flanking = [abs_start - flanking_kb*1000, abs_start]

    Same parsing logic as make_phr_regions().
    If sample is None, loads PHR entries from all samples (for F1 hybrid).
    """
    flank_bp = flanking_kb * 1000
    regions = []
    with open(phr_tsv) as f:
        f.readline()  # skip header
        for line in f:
            parts = line.strip().split("\t")
            seq = parts[0]
            arm_type = parts[1]  # parm or qarm
            self_chr = parts[2]  # chr10, etc.
            region_start = parts[3]
            region_end = parts[4]

            # Parse PanSN: SAMPLE#HAP#chrN:start-end_chrN_Xarm
            tokens = seq.split("#")
            if len(tokens) < 3:
                continue
            sname = tokens[0]
            hap = tokens[1]
            if sample is not None and sname.upper() != sample.upper():
                continue

            # Skip arms with no PHR
            if region_start == "." or region_end == ".":
                continue

            region_start = int(region_start)
            region_end = int(region_end)

            # Parse assembly coordinates from seq field
            seq_field = seq
            m_coords = re.search(r":(\d+)-(\d+)", seq_field)
            if m_coords:
                window_start = int(m_coords.group(1))
            else:
                print(f"  WARNING: Cannot parse coordinates from {seq_field}, skipping")
                continue

            chrom_name = self_chr.split(":")[0]

            # Absolute PHR coordinates in assembly
            abs_start = window_start + region_start
            abs_end = window_start + region_end

            # Map to mcool chromosome name
            # RPE-1 uses _HAP1/_HAP2, human/mouse uses _PATERNAL/_MATERNAL
            # If hap_map provided (F1 hybrid), use it for suffix mapping
            if hap_map:
                suffix = hap_map.get(hap, "")
            elif sname.startswith("RPE1"):
                suffix = RPE1_HAP_TO_SUFFIX.get(hap, "")
            else:
                suffix = HAP_TO_SUFFIX.get(hap, "")
            mcool_chrom = chrom_name + suffix

            if chrom_name not in CANONICAL_CHROMS:
                continue

            # Arm label
            pq = "p" if arm_type == "parm" else "q"
            if per_haplotype and suffix:
                arm_label = mcool_chrom + "_" + pq
            else:
                arm_label = chrom_name + "_" + pq

            # Flanking region: centromere-ward of the PHR boundary
            if pq == "p":
                # p-arm: PHR near telomere (low coords), flanking is after PHR end
                flank_start = abs_end
                flank_end = abs_end + flank_bp
            else:
                # q-arm: PHR near telomere (high coords), flanking is before PHR start
                flank_start = max(0, abs_start - flank_bp)
                flank_end = abs_start

            regions.append((mcool_chrom, flank_start, flank_end, arm_label))

    return regions


def _extract_contacts(clr, regions):
    """Core logic: extract inter-chromosomal Hi-C contacts from a cooler object.

    Works for both haploid (CHM13, 1 region per arm) and diploid (HG002,
    2 regions per arm = maternal + paternal). For diploid, averages across
    haplotype pairs.

    Args:
        clr: cooler.Cooler object (already opened)
        regions: list of (chrom, start, end, arm_label) tuples

    Returns:
        contact_matrix: NxN numpy array (normalized to [0,1])
        arm_labels: list of arm labels
    """
    # Group regions by arm_label
    arm_regions = {}
    for chrom, start, end, arm_label in regions:
        if arm_label not in arm_regions:
            arm_regions[arm_label] = []
        arm_regions[arm_label].append((chrom, start, end))

    arm_labels = sorted(arm_regions.keys(),
                       key=lambda x: (x.replace("chr", "").replace("X", "23").replace("Y", "24").split("_")[0].zfill(3),
                                      x.split("_")[1]))

    n = len(arm_labels)
    contact_matrix = np.zeros((n, n))

    mat = clr.matrix(balance=True)
    available_chroms = set(clr.chromnames)

    for i, arm_i in enumerate(arm_labels):
        for j, arm_j in enumerate(arm_labels):
            if i > j:
                contact_matrix[i, j] = contact_matrix[j, i]
                continue

            total_contact = 0.0
            n_pairs = 0

            for chrom_i, start_i, end_i in arm_regions[arm_i]:
                if chrom_i not in available_chroms:
                    continue
                for chrom_j, start_j, end_j in arm_regions[arm_j]:
                    if chrom_j not in available_chroms:
                        continue

                    # Skip intra-chromosomal contacts (same full chromosome name)
                    if chrom_i == chrom_j:
                        continue

                    try:
                        region_i = f"{chrom_i}:{start_i}-{end_i}"
                        region_j = f"{chrom_j}:{start_j}-{end_j}"
                        submat = mat.fetch(region_i, region_j)
                        val = np.nansum(submat)
                        if np.isfinite(val):
                            total_contact += val
                            n_pairs += 1
                    except Exception:
                        continue

            if n_pairs > 0:
                contact_matrix[i, j] = total_contact / n_pairs
            else:
                contact_matrix[i, j] = total_contact

    # Size normalization (Sum method)
    sizes = {}
    for arm_label in arm_labels:
        total_size = sum(end - start for _, start, end in arm_regions[arm_label])
        sizes[arm_label] = total_size

    for i in range(n):
        for j in range(n):
            if i != j:
                size_sum = sizes[arm_labels[i]] + sizes[arm_labels[j]]
                if size_sum > 0:
                    contact_matrix[i, j] /= size_sum

    # Zero diagonal (intra-arm contacts from different haplotypes are not meaningful)
    np.fill_diagonal(contact_matrix, 0)

    # Normalize to [0, 1] range using off-diagonal max
    max_val = contact_matrix.max()
    if max_val > 0:
        contact_matrix /= max_val

    return contact_matrix, arm_labels


def load_contact_matrix_mcool(mcool_path, resolution, regions):
    """Load from .mcool (multi-resolution cooler, e.g. HG002)."""
    import cooler
    clr = cooler.Cooler(f"{mcool_path}::/resolutions/{resolution}")
    return _extract_contacts(clr, regions)


def load_contact_matrix_cool(cool_path, regions):
    """Load inter-chromosomal Hi-C contacts from a single-resolution .cool file.

    For CHM13: convert .h5 to .cool first with hicConvertFormat, then use this.
    Same logic as load_contact_matrix_mcool but opens directly (no resolution suffix).
    """
    import cooler

    clr = cooler.Cooler(cool_path)
    return _extract_contacts(clr, regions)


def load_arm_dist_matrix(tsv_path):
    """Load arm-level Jaccard distance matrix exported from R.

    Labels are normalized (PanSN prefix stripped) so they match contact matrix arm labels.
    """
    df = pd.read_csv(tsv_path, sep="\t", index_col=0)
    df.index = [_normalize_arm_label(x) for x in df.index]
    df.columns = [_normalize_arm_label(x) for x in df.columns]
    return df.values, list(df.index)


def load_seq_communities(seq_tsv, sample, per_haplotype=False, contact_arm_labels=None):
    """Load sequence-level community assignments for a given sample.

    Reads seq-leiden-k{N}.assignments.tsv and builds community
    mappings using sequence-level Leiden communities instead of arm-level.

    Columns: Name, Community, Sample, Haplotype, Chromosome, Arm, ChromArm,
             chr_arm, Superpopulation

    For per_haplotype=True: each haplotype-arm (e.g., chr10_PATERNAL_q) maps
    to its own seq community. Uses contact_arm_labels to detect naming convention.
    For per_haplotype=False: if both haplotypes of an arm have different seq
    communities, use the dominant one (or the first if tied).

    Returns:
        seq_arm_communities: dict mapping "SC{n}" -> list of arm_labels
        seq_arm_to_community: dict mapping arm_label -> "SC{n}"
    """
    # Read entries for this sample
    hap_entries = {}  # (chrom_arm, hap) -> community
    with open(seq_tsv) as f:
        header = f.readline()
        for line in f:
            parts = line.strip().split("\t")
            if len(parts) < 7:
                continue
            seq_comm = parts[1]      # community number
            seq_sample = parts[2]    # sample name
            hap = parts[3]           # haplotype (0, 1, 2)
            chrom = parts[4]         # chr10
            arm_letter = parts[5]    # p or q
            chrom_arm = parts[6]     # chr10_q

            if seq_sample != sample:
                continue

            comm_label = f"SC{seq_comm}"
            hap_entries[(chrom_arm, hap)] = comm_label

    if not hap_entries:
        return {}, {}

    # Build arm -> community mapping
    arm_to_comm = {}

    if per_haplotype:
        # Each haplotype-arm gets its own mapping
        for (chrom_arm, hap), comm_label in hap_entries.items():
            if hap == "1":
                # Build haplotype-specific label: chr10_PATERNAL_q or chr10_HAP1_q
                base = chrom_arm.rsplit("_", 1)  # ['chr10', 'q']
                # Detect naming convention from contact matrix arm labels
                ref_labels = contact_arm_labels or []
                hap_suffix = "_PATERNAL" if any("_PATERNAL" in c for c in ref_labels) else "_HAP1"
                hap_arm = f"{base[0]}{hap_suffix}_{base[1]}"
            elif hap == "2":
                base = chrom_arm.rsplit("_", 1)
                ref_labels = contact_arm_labels or []
                hap_suffix = "_MATERNAL" if any("_MATERNAL" in c for c in ref_labels) else "_HAP2"
                hap_arm = f"{base[0]}{hap_suffix}_{base[1]}"
            else:
                # Haploid (hap=0), no suffix
                hap_arm = chrom_arm
            arm_to_comm[hap_arm] = comm_label
    else:
        # Group by chrom_arm, take dominant community
        from collections import Counter
        arm_comms = {}
        for (chrom_arm, hap), comm_label in hap_entries.items():
            if chrom_arm not in arm_comms:
                arm_comms[chrom_arm] = []
            arm_comms[chrom_arm].append(comm_label)
        for chrom_arm, comms in arm_comms.items():
            counts = Counter(comms)
            dominant = counts.most_common(1)[0][0]
            arm_to_comm[chrom_arm] = dominant

    # Invert to build communities dict
    comm_to_arms = {}
    for arm, comm in arm_to_comm.items():
        if comm not in comm_to_arms:
            comm_to_arms[comm] = []
        comm_to_arms[comm].append(arm)

    return comm_to_arms, arm_to_comm


def _within_vs_between_generic(contact_matrix, arm_labels, arm_to_community):
    """Global within-vs-between test using a generic arm->community mapping.

    Same logic as within_vs_between_test() but uses the provided mapping
    instead of the global ARM_TO_COMMUNITY.
    """
    within = []
    between = []

    for i, j in itertools.combinations(range(len(arm_labels)), 2):
        arm_i = arm_labels[i]
        arm_j = arm_labels[j]
        val = contact_matrix[i, j]

        comm_i = arm_to_community.get(arm_i)
        comm_j = arm_to_community.get(arm_j)

        if comm_i is not None and comm_j is not None and comm_i == comm_j:
            within.append(val)
        else:
            between.append(val)

    if len(within) < 2 or len(between) < 2:
        return None, None, within, between

    stat, p_value = mannwhitneyu(within, between, alternative="greater")
    return stat, p_value, within, between


# ============================================================================
# Statistical tests
# ============================================================================

def bootstrap_community_test(contact_matrix, arm_labels, community_arms,
                             n_permutations=10000, seed=42):
    """Test if within-community contacts are elevated vs random groups.

    For a community of size k, compare the mean pairwise contact among
    community members to the distribution of mean pairwise contacts
    among random groups of size k drawn from all arms.

    Returns: observed_mean, random_means, p_value
    """
    rng = random.Random(seed)

    # Get indices of community arms in the matrix (deduplicate)
    arm_idx = {arm: i for i, arm in enumerate(arm_labels)}
    comm_indices = list(set(arm_idx[a] for a in community_arms if a in arm_idx))

    if len(comm_indices) < 2:
        return None, None, None

    # Observed mean pairwise contact
    observed_pairs = [contact_matrix[i, j]
                      for i, j in itertools.combinations(comm_indices, 2)]
    observed_mean = np.mean(observed_pairs)

    # Random permutations
    all_indices = list(range(len(arm_labels)))
    k = len(comm_indices)
    if k > len(all_indices):
        logging.warning(f"  Community has {k} arms but only {len(all_indices)} total arms — "
                        f"cannot bootstrap. Returning NA.")
        return observed_mean, np.array([observed_mean]), float('nan')
    random_means = []

    for _ in range(n_permutations):
        sample = rng.sample(all_indices, k)
        pairs = [contact_matrix[i, j]
                 for i, j in itertools.combinations(sample, 2)]
        random_means.append(np.mean(pairs))

    random_means = np.array(random_means)

    # One-sided p-value: fraction of random means >= observed
    p_value = np.mean(random_means >= observed_mean)

    return observed_mean, random_means, p_value


def mantel_test(dist_matrix_1, dist_matrix_2, labels_1, labels_2,
                n_permutations=10000, seed=42):
    """Mantel test: Spearman correlation between two distance/contact matrices.

    Aligns matrices by shared arm labels, then tests correlation.

    Returns: rho, p_value, n_shared
    """
    # Find shared arms
    shared = [a for a in labels_1 if a in labels_2]
    if len(shared) < 4:
        return None, None, len(shared)

    idx_1 = {a: i for i, a in enumerate(labels_1)}
    idx_2 = {a: i for i, a in enumerate(labels_2)}

    # Extract upper triangle values for shared arms
    vals_1, vals_2 = [], []
    for i, j in itertools.combinations(range(len(shared)), 2):
        a_i, a_j = shared[i], shared[j]
        vals_1.append(dist_matrix_1[idx_1[a_i], idx_1[a_j]])
        vals_2.append(dist_matrix_2[idx_2[a_i], idx_2[a_j]])

    vals_1 = np.array(vals_1)
    vals_2 = np.array(vals_2)

    # Observed Spearman correlation
    rho_obs, _ = spearmanr(vals_1, vals_2)

    # Permutation test
    rng = random.Random(seed)
    n = len(shared)
    count_extreme = 0

    for _ in range(n_permutations):
        perm = list(range(n))
        rng.shuffle(perm)
        perm_vals = []
        for i, j in itertools.combinations(range(n), 2):
            perm_vals.append(dist_matrix_2[idx_2[shared[perm[i]]], idx_2[shared[perm[j]]]])
        rho_perm, _ = spearmanr(vals_1, np.array(perm_vals))
        # For negative correlation (high similarity = low distance, high contact)
        if rho_obs < 0:
            if rho_perm <= rho_obs:
                count_extreme += 1
        else:
            if rho_perm >= rho_obs:
                count_extreme += 1

    p_value = count_extreme / n_permutations

    return rho_obs, p_value, len(shared)


def within_vs_between_test(contact_matrix, arm_labels):
    """Global test: within-community contacts vs between-community contacts.

    Returns: U statistic, p_value, within_contacts, between_contacts
    """
    within = []
    between = []

    arm_idx = {arm: i for i, arm in enumerate(arm_labels)}

    for i, j in itertools.combinations(range(len(arm_labels)), 2):
        arm_i = arm_labels[i]
        arm_j = arm_labels[j]
        val = contact_matrix[i, j]

        comm_i = ARM_TO_COMMUNITY.get(arm_i)
        comm_j = ARM_TO_COMMUNITY.get(arm_j)

        if comm_i is not None and comm_j is not None and comm_i == comm_j:
            within.append(val)
        else:
            between.append(val)

    if len(within) < 2 or len(between) < 2:
        return None, None, within, between

    stat, p_value = mannwhitneyu(within, between, alternative="greater")
    return stat, p_value, within, between


def analyze_singletons(contact_matrix, arm_labels, community_name, singleton_arm):
    """For singleton communities: rank all other arms by Hi-C contact.

    Returns: DataFrame with arm, contact, community, rank
    """
    arm_idx = {arm: i for i, arm in enumerate(arm_labels)}
    if singleton_arm not in arm_idx:
        return None

    s_idx = arm_idx[singleton_arm]
    records = []

    for i, arm in enumerate(arm_labels):
        if i == s_idx:
            continue
        comm = ARM_TO_COMMUNITY.get(arm, "unknown")
        records.append({
            "arm": arm,
            "contact": contact_matrix[s_idx, i],
            "community": comm,
        })

    df = pd.DataFrame(records)
    df = df.sort_values("contact", ascending=False).reset_index(drop=True)
    df["rank"] = df.index + 1
    return df


def bh_correction(p_values):
    """Benjamini-Hochberg FDR correction."""
    n = len(p_values)
    if n == 0:
        return []

    # Sort p-values
    indexed = sorted(enumerate(p_values), key=lambda x: x[1])
    corrected = [0.0] * n

    prev_bh = 1.0
    for rank_idx in range(n - 1, -1, -1):
        orig_idx, p = indexed[rank_idx]
        rank = rank_idx + 1
        bh = min(prev_bh, p * n / rank)
        corrected[orig_idx] = bh
        prev_bh = bh

    return corrected


# ============================================================================
# Visualization
# ============================================================================

def plot_community_heatmap(contact_matrix, arm_labels, output_path):
    """Heatmap of subtelomeric contacts, ordered by community."""
    # Order arms by community
    comm_order = []
    boundaries = []
    current_pos = 0

    for comm_name in sorted(ARM_COMMUNITIES.keys(),
                            key=_community_sort_key):
        comm_arms = ARM_COMMUNITIES[comm_name]
        present = [a for a in comm_arms if a in arm_labels]
        comm_order.extend(present)
        current_pos += len(present)
        boundaries.append(current_pos)

    # Add any arms not in communities
    remaining = [a for a in arm_labels if a not in comm_order]
    comm_order.extend(remaining)

    # Reorder matrix
    idx_map = {arm: i for i, arm in enumerate(arm_labels)}
    order = [idx_map[a] for a in comm_order if a in idx_map]
    reordered = contact_matrix[np.ix_(order, order)]
    ordered_labels = [arm_labels[i] for i in order]

    fig, ax = plt.subplots(1, 1, figsize=(12, 10))

    # Mask diagonal for better color contrast
    mask = np.eye(len(reordered), dtype=bool)
    plot_data = reordered.copy()
    plot_data[mask] = np.nan

    im = ax.imshow(plot_data, cmap="YlOrRd", aspect="equal",
                   interpolation="nearest")
    plt.colorbar(im, ax=ax, label="Normalized Hi-C contact", shrink=0.8)

    # Community boundary lines
    for b in boundaries[:-1]:
        ax.axhline(b - 0.5, color="black", linewidth=1.5)
        ax.axvline(b - 0.5, color="black", linewidth=1.5)

    # Tick labels
    ax.set_xticks(range(len(ordered_labels)))
    ax.set_xticklabels(ordered_labels, rotation=90, fontsize=6)
    ax.set_yticks(range(len(ordered_labels)))
    ax.set_yticklabels(ordered_labels, fontsize=6)

    # Community labels on right side
    prev_b = 0
    for comm_idx, comm_name in enumerate(sorted(ARM_COMMUNITIES.keys(),
                                                  key=_community_sort_key)):
        b = boundaries[comm_idx]
        mid = (prev_b + b) / 2 - 0.5
        color = COMMUNITY_PALETTE.get(comm_name, "#000000")
        ax.text(len(ordered_labels) + 0.5, mid, comm_name,
                va="center", ha="left", fontsize=7, fontweight="bold",
                color=color)
        prev_b = b

    ax.set_title("Subtelomeric Hi-C contacts ordered by sequence-similarity community")
    plt.tight_layout()
    plt.savefig(output_path, dpi=300, bbox_inches="tight")
    plt.close()
    print(f"  Saved: {output_path}")


def plot_bootstrap_distributions(results, output_path):
    """Small multiples of bootstrap distributions for each community."""
    testable = [(name, res) for name, res in results.items()
                if res["observed_mean"] is not None]

    if not testable:
        print("  No testable communities for bootstrap plot.")
        return

    n = len(testable)
    ncols = 4
    nrows = (n + ncols - 1) // ncols

    fig, axes = plt.subplots(nrows, ncols, figsize=(4 * ncols, 3 * nrows))
    if nrows == 1:
        axes = axes.reshape(1, -1)

    for idx, (comm_name, res) in enumerate(testable):
        row, col = idx // ncols, idx % ncols
        ax = axes[row, col]

        random_means = res["random_means"]
        observed = res["observed_mean"]
        p_val = res["p_value"]
        p_adj = res.get("p_adjusted", p_val)

        ax.hist(random_means, bins=50, color="#CCCCCC", edgecolor="#999999",
                alpha=0.8, density=True)
        ax.axvline(observed, color="red", linewidth=2, linestyle="-")

        color = COMMUNITY_PALETTE.get(comm_name, "#000000")
        n_arms = len(ARM_COMMUNITIES.get(comm_name, []))
        ax.set_title(f"{comm_name} (n={n_arms})", fontsize=10, fontweight="bold",
                     color=color)

        sig = "***" if p_adj < 0.001 else "**" if p_adj < 0.01 else "*" if p_adj < 0.05 else "ns"
        ax.text(0.95, 0.95, f"p={p_val:.4f}\nq={p_adj:.4f} {sig}",
                transform=ax.transAxes, ha="right", va="top", fontsize=7,
                bbox=dict(boxstyle="round,pad=0.3", facecolor="white", alpha=0.8))

        ax.set_xlabel("Mean contact", fontsize=8)
        ax.set_ylabel("Density", fontsize=8)

    # Hide empty subplots
    for idx in range(n, nrows * ncols):
        row, col = idx // ncols, idx % ncols
        axes[row, col].set_visible(False)

    plt.suptitle("Bootstrap permutation tests: observed (red) vs random", fontsize=13)
    plt.tight_layout()
    plt.savefig(output_path, dpi=300, bbox_inches="tight")
    plt.close()
    print(f"  Saved: {output_path}")


def plot_similarity_vs_contact(contact_matrix, contact_labels, dist_matrix,
                               dist_labels, mantel_rho, mantel_p, output_path):
    """Scatter plot: sequence similarity distance vs Hi-C contact."""
    # Align matrices by shared labels
    shared = [a for a in contact_labels if a in dist_labels]
    c_idx = {a: i for i, a in enumerate(contact_labels)}
    d_idx = {a: i for i, a in enumerate(dist_labels)}

    distances, contacts, same_community, colors = [], [], [], []

    for i, j in itertools.combinations(range(len(shared)), 2):
        a_i, a_j = shared[i], shared[j]
        dist_val = dist_matrix[d_idx[a_i], d_idx[a_j]]
        cont_val = contact_matrix[c_idx[a_i], c_idx[a_j]]

        distances.append(dist_val)
        contacts.append(cont_val)

        comm_i = ARM_TO_COMMUNITY.get(a_i)
        comm_j = ARM_TO_COMMUNITY.get(a_j)
        is_same = comm_i is not None and comm_j is not None and comm_i == comm_j
        same_community.append(is_same)
        if is_same:
            colors.append(COMMUNITY_PALETTE.get(comm_i, "#E41A1C"))
        else:
            colors.append("#CCCCCC")

    fig, ax = plt.subplots(figsize=(8, 6))

    # Plot between-community pairs first (background)
    between_d = [d for d, s in zip(distances, same_community) if not s]
    between_c = [c for c, s in zip(contacts, same_community) if not s]
    ax.scatter(between_d, between_c, c="#CCCCCC", alpha=0.3, s=15,
               label="Between communities", zorder=1, edgecolors="none")

    # Plot within-community pairs on top
    within_d = [d for d, s in zip(distances, same_community) if s]
    within_c = [c for c, s in zip(contacts, same_community) if s]
    within_colors = [col for col, s in zip(colors, same_community) if s]
    ax.scatter(within_d, within_c, c=within_colors, alpha=0.8, s=30,
               label="Within community", zorder=2, edgecolors="black", linewidths=0.5)

    # Annotate Mantel test
    sig = "***" if mantel_p < 0.001 else "**" if mantel_p < 0.01 else "*" if mantel_p < 0.05 else "ns"
    ax.text(0.05, 0.95, f"Mantel rho = {mantel_rho:.3f}\np = {mantel_p:.4f} {sig}",
            transform=ax.transAxes, ha="left", va="top", fontsize=10,
            bbox=dict(boxstyle="round,pad=0.5", facecolor="lightyellow", alpha=0.9))

    ax.set_xlabel("Sequence similarity distance (1 \u2212 Jaccard, arm-level)", fontsize=11)
    ax.set_ylabel("Hi-C contact (size-normalized, O/E)", fontsize=11)
    ax.set_title("Each dot = one inter-chromosomal arm pair; arm-level Jaccard distance vs Hi-C contact",
                 fontsize=9, color='#555555', pad=4)
    fig = ax.get_figure()
    fig.suptitle("Subtelomeric sequence similarity vs Hi-C 3D proximity",
                 fontsize=13, fontweight='bold', y=0.98)
    ax.legend(loc="upper right", fontsize=9)

    n_pairs = len(distances)
    n_within = sum(same_community)
    detail = (
        f"ARM-LEVEL: X = Jaccard distance (1 \u2212 mean Jaccard across all haplotype sequences per arm pair). "
        f"Y = O/E normalized inter-chromosomal Hi-C contact at subtelomeric bins, size-normalized. "
        f"{n_pairs} arm pairs total, {n_within} within-community (colored by community)."
    )
    fig.text(0.99, 0.005, detail, fontsize=6, ha='right', va='bottom',
             color='#888888', fontstyle='italic')

    fig.subplots_adjust(top=0.92, bottom=0.10)
    plt.savefig(output_path, dpi=300, bbox_inches="tight")
    plt.close()
    print(f"  Saved: {output_path}")


def plot_mds_comparison(contact_matrix, contact_labels, dist_matrix, dist_labels,
                        output_path):
    """Side-by-side MDS: sequence similarity vs Hi-C contact."""
    fig, axes = plt.subplots(1, 2, figsize=(16, 7))

    for ax, matrix, labels, title in [
        (axes[0], dist_matrix, dist_labels, "Sequence similarity MDS"),
        (axes[1], 1.0 - contact_matrix / (contact_matrix.max() + 1e-10),
         contact_labels, "Hi-C contact MDS"),
    ]:
        # Ensure valid distance matrix
        dm = matrix.copy()
        np.fill_diagonal(dm, 0)
        dm = (dm + dm.T) / 2  # ensure symmetry
        dm = np.clip(dm, 0, None)  # no negative distances

        mds = MDS(n_components=2, dissimilarity="precomputed",
                  n_init=10, random_state=42, normalized_stress="auto")
        coords = mds.fit_transform(dm)

        # Color by community
        for arm, (x, y) in zip(labels, coords):
            comm = ARM_TO_COMMUNITY.get(arm, "none")
            color = COMMUNITY_PALETTE.get(comm, "#CCCCCC")
            ax.scatter(x, y, c=color, s=60, edgecolors="black", linewidths=0.5,
                       zorder=2)
            ax.annotate(arm.replace("chr", "").replace("_", ""),
                        (x, y), fontsize=5, ha="center", va="bottom",
                        xytext=(0, 4), textcoords="offset points")

        ax.set_title(title, fontsize=12, fontweight="bold")
        ax.set_xlabel("MDS dimension 1")
        ax.set_ylabel("MDS dimension 2")

    # Shared legend
    handles = []
    for comm in sorted(ARM_COMMUNITIES.keys(), key=_community_sort_key):
        color = COMMUNITY_PALETTE[comm]
        n_arms = len(ARM_COMMUNITIES[comm])
        handles.append(mpatches.Patch(color=color, label=f"{comm} (n={n_arms})"))
    fig.legend(handles=handles, loc="center right", fontsize=7,
               bbox_to_anchor=(1.0, 0.5), title="Community")

    plt.suptitle("Subtelomeric community structure: sequence similarity vs Hi-C 3D proximity",
                 fontsize=13, fontweight="bold")

    detail = (
        "MDS projection of arm-level pairwise distance matrices. "
        "Left: sequence similarity (Jaccard). Right: Hi-C contact (1 \u2212 normalized contact). "
        "Arms colored by Leiden community from sequence similarity."
    )
    fig.text(0.5, 0.01, detail, fontsize=6.5, ha='center', va='bottom',
             color='#888888', fontstyle='italic')

    plt.tight_layout(rect=[0, 0.03, 0.88, 0.95])
    plt.savefig(output_path, dpi=300, bbox_inches="tight")
    plt.close()
    print(f"  Saved: {output_path}")


# ============================================================================
# Interactive 3D MDS plots (Plotly)
# ============================================================================

# Chromosome colors (matching Dip-C plot_3dg.py palette)
CHROM_COLORS = {
    "chr1": "#E41A1C", "chr2": "#377EB8", "chr3": "#4DAF4A", "chr4": "#984EA3",
    "chr5": "#FF7F00", "chr6": "#A65628", "chr7": "#F781BF", "chr8": "#999999",
    "chr9": "#66C2A5", "chr10": "#FC8D62", "chr11": "#8DA0CB", "chr12": "#E78AC3",
    "chr13": "#A6D854", "chr14": "#FFD92F", "chr15": "#E5C494", "chr16": "#B3B3B3",
    "chr17": "#1B9E77", "chr18": "#D95F02", "chr19": "#7570B3", "chr20": "#E7298A",
    "chr21": "#66A61E", "chr22": "#E6AB02", "chrX": "#A6761D", "chrY": "#666666",
}


def _darken(hex_color, factor=0.6):
    """Darken a hex color by a factor."""
    h = hex_color.lstrip("#")
    r, g, b = int(h[:2], 16), int(h[2:4], 16), int(h[4:6], 16)
    r, g, b = int(r * factor), int(g * factor), int(b * factor)
    return f"#{r:02x}{g:02x}{b:02x}"


def _base_arm(arm_label):
    """Strip haplotype suffix from arm label: chr1_MATERNAL_p -> chr1_p, chr1_HAP1_p -> chr1_p.
    For mouse labels like B6#1#chr2_p, returns the same (strain identity is meaningful)."""
    return arm_label.replace("_MATERNAL", "").replace("_PATERNAL", "").replace("_HAP1", "").replace("_HAP2", "")


def _base_chrom(arm_label):
    """Get base chromosome from arm label: chr1_MATERNAL_p -> chr1, B6#1#chr2_p -> chr2."""
    base = _base_arm(arm_label)
    # Mouse PanSN format: STRAIN#1#chrN_p
    m = re.match(r"^[^#]+#[^#]+#(chr\w+)_[pq]$", base)
    if m:
        return m.group(1)
    return base.rsplit("_", 1)[0]


def _arm_type(arm_label):
    """Get arm type (p or q) from arm label."""
    return arm_label.rsplit("_", 1)[1]


def _contact_to_3d_coords(contact_matrix, arm_labels):
    """Convert contact matrix to 3D coordinates via MDS.

    Converts contacts to distances (1 - normalized_contact), then embeds
    in 3D using metric MDS.
    """
    dm = 1.0 - contact_matrix / (contact_matrix.max() + 1e-10)
    np.fill_diagonal(dm, 0)
    dm = (dm + dm.T) / 2
    dm = np.clip(dm, 0, None)

    mds = MDS(n_components=3, dissimilarity="precomputed",
              n_init=10, random_state=42, normalized_stress="auto")
    coords = mds.fit_transform(dm)
    return coords


def plot_interactive_3d_chrom(contact_matrix, arm_labels, output_path, title=None):
    """Interactive 3D MDS colored by chromosome, q-arms darker (like Dip-C 'all' mode)."""
    import plotly.graph_objects as go

    coords = _contact_to_3d_coords(contact_matrix, arm_labels)

    # Group by base chromosome (handles haplotype-specific labels)
    chrom_data = {}
    for i, arm in enumerate(arm_labels):
        chrom = _base_chrom(arm)
        at = _arm_type(arm)
        if chrom not in chrom_data:
            chrom_data[chrom] = []
        comm = ARM_TO_COMMUNITY.get(arm, "none")
        chrom_data[chrom].append((coords[i], arm, at, comm))

    fig = go.Figure()
    for chrom in sorted(chrom_data.keys(),
                        key=lambda c: (c.replace("chr", "").replace("X", "23")
                                       .replace("Y", "24").zfill(3))):
        base_color = CHROM_COLORS.get(chrom, "#333333")
        dark_color = _darken(base_color)
        entries = chrom_data[chrom]

        for coord, arm, at, comm in entries:
            color = dark_color if at == "q" else base_color
            size = 8 if at == "q" else 6
            hover = f"{arm} ({comm})"
            fig.add_trace(go.Scatter3d(
                x=[coord[0]], y=[coord[1]], z=[coord[2]],
                mode="markers+text",
                marker=dict(size=size, color=color, opacity=0.85,
                            line=dict(width=0.5, color="black")),
                text=[_base_arm(arm).replace("chr", "")],
                textposition="top center", textfont=dict(size=7),
                hovertext=[hover], hoverinfo="text",
                name=chrom, legendgroup=chrom,
                showlegend=(entries[0][1] == arm),
            ))

    fig.update_layout(
        title=title or "Hi-C 3D MDS — colored by chromosome (q-arms darker)",
        scene=dict(xaxis_title="MDS 1", yaxis_title="MDS 2", zaxis_title="MDS 3"),
        width=1000, height=800, margin=dict(l=0, r=0, t=40, b=0),
    )
    fig.write_html(output_path)
    print(f"  Saved: {output_path}")


def plot_interactive_3d_community(contact_matrix, arm_labels, output_path, title=None):
    """Interactive 3D MDS colored by community (like Dip-C 'community' mode).

    Community-assigned arms are colored; unassigned arms are gray.
    """
    import plotly.graph_objects as go

    coords = _contact_to_3d_coords(contact_matrix, arm_labels)

    # Group by community
    comm_data = {}
    for i, arm in enumerate(arm_labels):
        comm = ARM_TO_COMMUNITY.get(arm, "none")
        if comm not in comm_data:
            comm_data[comm] = []
        comm_data[comm].append((coords[i], arm))

    fig = go.Figure()

    # Plot unassigned arms first (gray, background)
    if "none" in comm_data:
        entries = comm_data["none"]
        fig.add_trace(go.Scatter3d(
            x=[e[0][0] for e in entries], y=[e[0][1] for e in entries],
            z=[e[0][2] for e in entries],
            mode="markers+text",
            marker=dict(size=5, color="#CCCCCC", opacity=0.5,
                        line=dict(width=0.5, color="#999999")),
            text=[_base_arm(e[1]).replace("chr", "") for e in entries],
            textposition="top center", textfont=dict(size=7, color="#999999"),
            hovertext=[e[1] for e in entries], hoverinfo="text",
            name="unassigned",
        ))

    # Plot community-assigned arms
    for comm in sorted(comm_data.keys(), key=lambda c: (c == "none", c)):
        if comm == "none":
            continue
        entries = comm_data[comm]
        color = COMMUNITY_PALETTE.get(comm, "#333333")
        arm_list = ", ".join(_base_arm(a).replace("chr", "") for _, a in entries)
        fig.add_trace(go.Scatter3d(
            x=[e[0][0] for e in entries], y=[e[0][1] for e in entries],
            z=[e[0][2] for e in entries],
            mode="markers+text",
            marker=dict(size=9, color=color, opacity=0.9,
                        line=dict(width=1, color="black")),
            text=[_base_arm(e[1]).replace("chr", "") for e in entries],
            textposition="top center", textfont=dict(size=7),
            hovertext=[f"{e[1]} ({comm})" for e in entries], hoverinfo="text",
            name=f"{comm} ({arm_list})",
        ))

        # Lines connecting community members
        if len(entries) >= 2:
            xs, ys, zs = [], [], []
            for j in range(len(entries)):
                for k in range(j + 1, len(entries)):
                    xs += [entries[j][0][0], entries[k][0][0], None]
                    ys += [entries[j][0][1], entries[k][0][1], None]
                    zs += [entries[j][0][2], entries[k][0][2], None]
            fig.add_trace(go.Scatter3d(
                x=xs, y=ys, z=zs, mode="lines",
                line=dict(color=color, width=2), opacity=0.3,
                hoverinfo="skip", showlegend=False,
            ))

    fig.update_layout(
        title=title or "Hi-C 3D MDS — colored by community",
        scene=dict(xaxis_title="MDS 1", yaxis_title="MDS 2", zaxis_title="MDS 3"),
        width=1000, height=800, margin=dict(l=0, r=0, t=40, b=0),
    )
    fig.write_html(output_path)
    print(f"  Saved: {output_path}")


def plot_interactive_3d_terminal(contact_matrix, arm_labels, output_path, title=None):
    """Interactive 3D MDS with only terminal-assigned arms colored (like Dip-C 'terminal' mode).

    All arms shown; community-assigned arms get their chromosome color,
    unassigned arms shown in gray.
    """
    import plotly.graph_objects as go

    coords = _contact_to_3d_coords(contact_matrix, arm_labels)

    fig = go.Figure()

    # First pass: unassigned arms (gray background)
    unassigned = [(i, arm) for i, arm in enumerate(arm_labels)
                  if ARM_TO_COMMUNITY.get(arm) is None]
    if unassigned:
        fig.add_trace(go.Scatter3d(
            x=[coords[i][0] for i, _ in unassigned],
            y=[coords[i][1] for i, _ in unassigned],
            z=[coords[i][2] for i, _ in unassigned],
            mode="markers",
            marker=dict(size=4, color="#DDDDDD", opacity=0.4),
            hovertext=[a for _, a in unassigned], hoverinfo="text",
            name="unassigned", showlegend=True,
        ))

    # Second pass: assigned arms colored by chromosome
    assigned = [(i, arm) for i, arm in enumerate(arm_labels)
                if ARM_TO_COMMUNITY.get(arm) is not None]
    for i, arm in assigned:
        chrom = _base_chrom(arm)
        at = _arm_type(arm)
        base_color = CHROM_COLORS.get(chrom, "#333333")
        color = _darken(base_color) if at == "q" else base_color
        comm = ARM_TO_COMMUNITY.get(arm, "none")
        fig.add_trace(go.Scatter3d(
            x=[coords[i][0]], y=[coords[i][1]], z=[coords[i][2]],
            mode="markers+text",
            marker=dict(size=8, color=color, opacity=0.9,
                        line=dict(width=0.5, color="black")),
            text=[_base_arm(arm).replace("chr", "")],
            textposition="top center", textfont=dict(size=7),
            hovertext=[f"{arm} ({comm})"], hoverinfo="text",
            name=chrom, legendgroup=chrom,
            showlegend=False,
        ))

    fig.update_layout(
        title=title or "Hi-C 3D MDS — terminal (community-assigned arms highlighted)",
        scene=dict(xaxis_title="MDS 1", yaxis_title="MDS 2", zaxis_title="MDS 3"),
        width=1000, height=800, margin=dict(l=0, r=0, t=40, b=0),
    )
    fig.write_html(output_path)
    print(f"  Saved: {output_path}")


# ============================================================================
# Main pipeline
# ============================================================================

def save_bed(regions, output_path):
    """Save subtelomeric regions as BED file."""
    with open(output_path, "w") as f:
        for chrom, start, end, label in regions:
            f.write(f"{chrom}\t{start}\t{end}\t{label}\n")
    print(f"  Saved: {output_path}")


def main():
    parser = argparse.ArgumentParser(
        description="Hi-C validation of subtelomeric community structure")
    parser.add_argument("--sample", required=True,
                        help="Sample name (used as output prefix)")
    parser.add_argument("--matrix", required=True,
                        help="Path to Hi-C matrix (.mcool or .cool)")
    parser.add_argument("--resolution", type=int, default=160000,
                        help="Matrix resolution in bp (default: 160000)")
    parser.add_argument("--chrom-parts", default=None,
                        help="Chromosome parts BED file (for HG002)")
    parser.add_argument("--fai", default=None,
                        help="FAI file (for haploid PanSN assemblies)")
    parser.add_argument("--phr-tsv", default=None,
                        help="PHR intervals TSV (all-vs-all.p95.id95.len.tsv); "
                             "use actual PHR regions instead of fixed windows")
    parser.add_argument("--arm-dist-matrix", default=None,
                        help="Arm-level Jaccard distance matrix TSV (from R)")
    parser.add_argument("--arm-filter", default=None, choices=["p", "q"],
                        help="Restrict the Mantel test to a single chromosome arm "
                             "(p or q). Subsets both the contact and distance matrices "
                             "to arms matching _p / _q before the test. Default: all arms.")
    parser.add_argument("--output-dir", required=True,
                        help="Output directory")
    parser.add_argument("--window-size", type=int, default=500000,
                        help="Subtelomeric window size in bp (default: 500000)")
    parser.add_argument("--n-permutations", type=int, default=10000,
                        help="Number of bootstrap permutations (default: 10000)")
    parser.add_argument("--seed", type=int, default=42,
                        help="Random seed")
    parser.add_argument("--interactive", action="store_true",
                        help="Generate interactive 3D MDS HTML plots (requires plotly)")
    parser.add_argument("--per-haplotype", action="store_true",
                        help="Keep maternal/paternal haplotypes separate (doubles arms for diploid)")
    parser.add_argument("--flanking-kb", type=int, default=None,
                        help="Use flanking regions (N kb centromere-ward of PHR boundary) "
                             "instead of PHR regions. Requires --phr-tsv.")
    parser.add_argument("--seq-communities-tsv", default=None,
                        help="Sequence-level Leiden community assignments TSV "
                             "(e.g. hprcv2.subtelo.seq-leiden-k48.assignments.tsv). "
                             "When provided, runs additional analysis using "
                             "sequence-level community groupings.")
    parser.add_argument("--communities-tsv", default=None,
                        help="Arm-level community assignments TSV from detect_communities.R "
                             "(two columns: arm, community). Replaces hardcoded communities.")
    parser.add_argument("--organism", default="human", choices=["human", "mouse"],
                        help="Organism (controls canonical chroms and arm name parsing)")
    parser.add_argument("--force-unassigned", default=None,
                        help="Comma-separated arms to force-unassign from their Leiden community "
                             "and assign supplementary labels S1, S2, ... "
                             "e.g. 'chr4_p,chr18_q'. "
                             "Note: with 1Mb Leiden communities, chr18_q is naturally unassigned "
                             "(no longer needs forcing). Arms not in any community automatically "
                             "get S labels. All S-labelled arms are pooled as S_all for a "
                             "grouped W/B bootstrap test.")
    parser.add_argument("--export-oe-matrix", action="store_true",
                        help="Export O/E-normalized contact matrix as TSV (for Hi-C community calling)")
    parser.add_argument("--hap-map", default=None,
                        help="Haplotype-to-suffix mapping for PanSN FAI → cooler chrom names. "
                             "Format: 'HAP:SUFFIX,...' e.g. '1:PATERNAL,2:MATERNAL'. "
                             "Underscores are added automatically (1:PATERNAL → _PATERNAL). "
                             "Required when --fai has PanSN names (e.g. B6#1#chr1) but cooler "
                             "uses renamed chroms (e.g. chr1_PATERNAL).")
    parser.add_argument("--hic-communities-tsv", default=None,
                        help="Hi-C-based community assignments TSV (from detect_communities.R on O/E matrix). "
                             "When provided, computes ARI between seq and Hi-C communities.")
    parser.add_argument("--phr-similarity", default=None,
                        help="Per-sequence Jaccard similarity TSV.GZ (from odgi similarity). "
                             "When provided, computes per-PHR-pair sequence similarity vs 3D proximity correlation.")
    args = parser.parse_args()

    if args.flanking_kb is not None and not args.phr_tsv:
        parser.error("--flanking-kb requires --phr-tsv")

    # Parse --hap-map: "1:PATERNAL,2:MATERNAL" → {"1": "_PATERNAL", "2": "_MATERNAL"}
    hap_map = None
    if args.hap_map:
        hap_map = {}
        for item in args.hap_map.split(","):
            k, v = item.split(":")
            hap_map[k] = f"_{v}" if v and not v.startswith("_") else v
        print(f"  Hap map: {hap_map}")

    # Set organism-specific canonical chroms
    global CANONICAL_CHROMS
    if args.organism == "mouse":
        CANONICAL_CHROMS = CANONICAL_CHROMS_MOUSE
        print(f"  Organism: mouse (chr1-19, X, Y)")
    else:
        CANONICAL_CHROMS = CANONICAL_CHROMS_HUMAN
        print(f"  Organism: human (chr1-22, X, Y)")

    os.makedirs(args.output_dir, exist_ok=True)
    prefix = args.sample.lower()

    # Parse force-unassigned arms
    force_unassigned = None
    if args.force_unassigned:
        force_unassigned = [a.strip() for a in args.force_unassigned.split(",")]
        print(f"  Force-unassign: {force_unassigned}")

    # Initialize community assignments (from TSV or defaults)
    _init_communities(args.communities_tsv, force_unassigned=force_unassigned,
                      organism=args.organism)

    # ----------------------------------------------------------------
    # Step 1: Define subtelomeric regions
    # ----------------------------------------------------------------
    print(f"\n{'='*60}")
    print(f"Hi-C Community Validation: {args.sample}")
    print(f"{'='*60}")

    if args.phr_tsv:
        # Use actual PHR intervals instead of fixed windows
        # Extract sample base name (strip _PoreC, _leptotene etc.)
        sample_base = args.sample.split("_")[0]
        # For F1 hybrid (--hap-map), load PHRs from ALL samples in the TSV
        # because PHR entries are per-strain (B6, CAST) but the cooler is hybrid
        phr_sample = sample_base
        if hap_map:
            phr_sample = None  # None = load all samples
        print(f"\nLoading PHR regions from: {args.phr_tsv}")
        print(f"  Sample filter: {phr_sample if phr_sample else 'ALL (F1 hybrid mode)'}")
        if args.flanking_kb:
            print(f"  Flanking mode: {args.flanking_kb}kb centromere-ward of PHR boundary")
            regions = make_phr_flanking_regions(args.phr_tsv, phr_sample,
                                                args.flanking_kb,
                                                per_haplotype=args.per_haplotype,
                                                hap_map=hap_map)
        else:
            regions = make_phr_regions(args.phr_tsv, phr_sample,
                                       per_haplotype=args.per_haplotype,
                                       hap_map=hap_map)
    elif args.chrom_parts:
        print(f"\nLoading chromosome parts from: {args.chrom_parts}")
        chrom_parts = parse_chrom_parts_bed(args.chrom_parts)
        regions = make_subtelomeric_regions(chrom_parts, args.window_size,
                                            per_haplotype=args.per_haplotype)
    elif args.fai:
        print(f"\nLoading chromosome info from: {args.fai}")
        regions = make_haploid_subtelomeric_regions(args.fai, args.window_size,
                                                     per_haplotype=args.per_haplotype,
                                                     hap_map=hap_map)
    else:
        parser.error("Provide --phr-tsv, --chrom-parts, or --fai")

    if args.per_haplotype:
        print(f"  Per-haplotype mode: maternal/paternal kept separate")
    if args.flanking_kb:
        print(f"  Defined {len(regions)} flanking regions ({args.flanking_kb}kb windows)")
    else:
        print(f"  Defined {len(regions)} subtelomeric regions ({args.window_size/1000:.0f}kb windows)")

    # Save BED
    bed_path = os.path.join(args.output_dir, f"{prefix}_subtelomeric_regions.bed")
    save_bed(regions, bed_path)

    # ----------------------------------------------------------------
    # Step 2: Load Hi-C contact matrix
    # ----------------------------------------------------------------
    print(f"\nLoading Hi-C contacts from: {args.matrix}")
    print(f"  Resolution: {args.resolution/1000:.0f}kb")

    if args.matrix.endswith(".mcool"):
        contact_matrix, arm_labels = load_contact_matrix_mcool(
            args.matrix, args.resolution, regions)
    elif args.matrix.endswith(".cool"):
        contact_matrix, arm_labels = load_contact_matrix_cool(
            args.matrix, regions)
    else:
        parser.error("Matrix must be .mcool or .cool (convert .h5 with hicConvertFormat first)")

    print(f"  Contact matrix: {contact_matrix.shape[0]} arms")
    print(f"  Arms: {', '.join(arm_labels[:5])}... ({len(arm_labels)} total)")

    # Per-haplotype: expand community mappings for haplotype-specific arm labels
    if args.per_haplotype:
        from collections import defaultdict
        base_to_hap = defaultdict(list)
        for arm in arm_labels:
            base = arm.replace("_MATERNAL", "").replace("_PATERNAL", "").replace("_HAP1", "").replace("_HAP2", "")
            base_to_hap[base].append(arm)

        # Expand ARM_TO_COMMUNITY: chr1_MATERNAL_p -> C11
        for arm in arm_labels:
            base = arm.replace("_MATERNAL", "").replace("_PATERNAL", "").replace("_HAP1", "").replace("_HAP2", "")
            if base in ARM_TO_COMMUNITY:
                ARM_TO_COMMUNITY[arm] = ARM_TO_COMMUNITY[base]

        # Expand ARM_COMMUNITIES: C11 -> [chr1_MATERNAL_p, chr1_PATERNAL_p, ...]
        for comm_name in list(ARM_COMMUNITIES.keys()):
            expanded = []
            for base_arm in ARM_COMMUNITIES[comm_name]:
                expanded.extend(base_to_hap.get(base_arm, [base_arm]))
            ARM_COMMUNITIES[comm_name] = expanded

        # Recalculate singletons (C8/C10/C13 may now have 2 haplotype arms)
        SINGLETON_COMMUNITIES.clear()
        for k, v in ARM_COMMUNITIES.items():
            present = [a for a in v if a in arm_labels]
            if len(present) < 2:
                SINGLETON_COMMUNITIES.add(k)

        print(f"  Expanded communities for {len(base_to_hap)} base arms -> "
              f"{len(arm_labels)} haplotype-arms")

    # Check data quality
    nonzero = np.count_nonzero(contact_matrix)
    total = contact_matrix.size
    print(f"  Non-zero entries: {nonzero}/{total} ({100*nonzero/total:.1f}%)")
    if nonzero < total * 0.1:
        print("  WARNING: Very sparse matrix. Results may be unreliable.")

    # Export O/E contact matrix if requested (for Hi-C community calling with detect_communities.R)
    if args.export_oe_matrix:
        oe_path = os.path.join(args.output_dir, f"{prefix}_oe_matrix.tsv")
        oe_df = pd.DataFrame(contact_matrix, index=arm_labels, columns=arm_labels)
        oe_df.to_csv(oe_path, sep="\t")
        print(f"  [OUTPUT] O/E contact matrix: {oe_path} ({contact_matrix.shape[0]}x{contact_matrix.shape[1]})")
        if not args.communities_tsv:
            # Export-only mode: no communities to test
            print("  Export-only mode (no communities provided). Done.")
            return

    # ----------------------------------------------------------------
    # Step 3: Per-community bootstrap tests
    # ----------------------------------------------------------------
    print(f"\nRunning bootstrap tests ({args.n_permutations} permutations)...")

    bootstrap_results = {}
    p_values_for_correction = []
    comm_names_for_correction = []

    for comm_name in sorted(ARM_COMMUNITIES.keys(), key=_community_sort_key):
        arms = ARM_COMMUNITIES[comm_name]
        present = [a for a in arms if a in arm_labels]

        if len(present) < 2:
            bootstrap_results[comm_name] = {
                "observed_mean": None, "random_means": None,
                "p_value": None, "n_arms": len(present),
                "type": "singleton"
            }
            continue

        obs, rand_means, p = bootstrap_community_test(
            contact_matrix, arm_labels, present,
            n_permutations=args.n_permutations, seed=args.seed)

        bootstrap_results[comm_name] = {
            "observed_mean": obs, "random_means": rand_means,
            "p_value": p, "n_arms": len(present), "type": "multi-arm"
        }
        p_values_for_correction.append(p)
        comm_names_for_correction.append(comm_name)

        rand_mean = np.mean(rand_means)
        ratio = obs / rand_mean if rand_mean > 0 else float("inf")
        sig = "***" if p < 0.001 else "**" if p < 0.01 else "*" if p < 0.05 else ""
        print(f"  {comm_name} (n={len(present)}): obs={obs:.4f}, rand={rand_mean:.4f}, "
              f"ratio={ratio:.1f}x, p={p:.4f} {sig}")

    # BH correction
    if p_values_for_correction:
        adjusted = bh_correction(p_values_for_correction)
        for comm_name, p_adj in zip(comm_names_for_correction, adjusted):
            bootstrap_results[comm_name]["p_adjusted"] = p_adj
    else:
        print("  No testable communities!")

    # ----------------------------------------------------------------
    # Step 4: Singleton analysis
    # ----------------------------------------------------------------
    print("\nSingleton community analysis...")
    singleton_results = {}

    for comm_name in SINGLETON_COMMUNITIES:
        arm = ARM_COMMUNITIES[comm_name][0]
        if arm not in arm_labels:
            print(f"  {comm_name} ({arm}): not in matrix, skipping")
            continue

        df = analyze_singletons(contact_matrix, arm_labels, comm_name, arm)
        if df is not None:
            singleton_results[comm_name] = df
            top3 = df.head(3)
            print(f"  {comm_name} ({arm}): top-3 Hi-C neighbors:")
            for _, row in top3.iterrows():
                print(f"    {row['arm']} ({row['community']}): contact={row['contact']:.4f}")

    # ----------------------------------------------------------------
    # Step 4b: S_all pooled bootstrap (supplementary arms as one group)
    # ----------------------------------------------------------------
    if SUPPLEMENTARY_ARMS:
        s_present = [a for a in SUPPLEMENTARY_ARMS if a in arm_labels]
        print(f"\nSupplementary arms pooled (S_all) bootstrap: "
              f"{len(s_present)}/{len(SUPPLEMENTARY_ARMS)} arms in matrix")
        if len(s_present) >= 2:
            obs, rand_means, p = bootstrap_community_test(
                contact_matrix, arm_labels, s_present,
                n_permutations=args.n_permutations, seed=args.seed)
            rand_mean = np.mean(rand_means)
            ratio = obs / rand_mean if rand_mean > 0 else float("inf")
            sig = "***" if p < 0.001 else "**" if p < 0.01 else "*" if p < 0.05 else ""
            print(f"  S_all (n={len(s_present)}): obs={obs:.4f}, rand={rand_mean:.4f}, "
                  f"ratio={ratio:.1f}x, p={p:.4f} {sig}")
            bootstrap_results["S_all"] = {
                "observed_mean": obs, "random_means": rand_means,
                "p_value": p, "n_arms": len(s_present), "type": "supplementary_pooled"
            }
        else:
            print(f"  S_all: <2 arms present, skipping")

    # ----------------------------------------------------------------
    # Step 5: Global within vs between test
    # ----------------------------------------------------------------
    print("\nGlobal within-community vs between-community test...")
    stat, p_global, within, between = within_vs_between_test(
        contact_matrix, arm_labels)

    if p_global is not None:
        w_mean = np.mean(within)
        b_mean = np.mean(between)
        ratio = w_mean / b_mean if b_mean > 0 else float("inf")
        print(f"  Within-community mean:  {w_mean:.4f} (n={len(within)})")
        print(f"  Between-community mean: {b_mean:.4f} (n={len(between)})")
        print(f"  Ratio: {ratio:.2f}x")
        print(f"  Wilcoxon U={stat:.1f}, p={p_global:.6f}")
    else:
        print("  Insufficient data for global test.")

    # ----------------------------------------------------------------
    # Step 6: Mantel test (if distance matrix provided)
    # ----------------------------------------------------------------
    mantel_rho, mantel_p = None, None
    if args.arm_dist_matrix:
        print(f"\nMantel test: sequence similarity vs Hi-C contact...")
        dist_matrix, dist_labels = load_arm_dist_matrix(args.arm_dist_matrix)
        print(f"  Distance matrix: {dist_matrix.shape[0]} arms")

        # For per-haplotype diploid samples, aggregate to arm-level contacts
        mantel_contact = contact_matrix
        mantel_labels = arm_labels
        if args.per_haplotype:
            hap_to_base = {}
            base_arms = []
            for arm in arm_labels:
                base = arm.replace("_MATERNAL", "").replace("_PATERNAL", "").replace("_HAP1", "").replace("_HAP2", "")
                hap_to_base[arm] = base
                if base not in base_arms:
                    base_arms.append(base)
            n_base = len(base_arms)
            base_idx = {a: i for i, a in enumerate(base_arms)}
            arm_idx = {a: i for i, a in enumerate(arm_labels)}
            agg_matrix = np.zeros((n_base, n_base))
            agg_counts = np.zeros((n_base, n_base))
            for arm_i in arm_labels:
                for arm_j in arm_labels:
                    bi, bj = base_idx[hap_to_base[arm_i]], base_idx[hap_to_base[arm_j]]
                    agg_matrix[bi, bj] += contact_matrix[arm_idx[arm_i], arm_idx[arm_j]]
                    agg_counts[bi, bj] += 1
            agg_counts[agg_counts == 0] = 1
            mantel_contact = agg_matrix / agg_counts
            mantel_labels = base_arms
            print(f"  Aggregated {len(arm_labels)} haplotype-arms -> {n_base} arm-level contacts")

        # Restrict to a single chromosome arm (p or q) if requested.
        # Labels look like chr10_p / chr10_q (optionally _PATERNAL etc). Subset
        # matrix and labels together so row/col indexing stays aligned.
        if args.arm_filter:
            pat = re.compile(r"_%s(?:_|$)" % args.arm_filter)
            def _subset_arm(mat, labels):
                keep = [i for i, l in enumerate(labels) if pat.search(l)]
                return mat[np.ix_(keep, keep)], [labels[i] for i in keep]
            mantel_contact, mantel_labels = _subset_arm(mantel_contact, mantel_labels)
            dist_matrix, dist_labels = _subset_arm(dist_matrix, dist_labels)
            print(f"  Arm filter '{args.arm_filter}': "
                  f"{len(mantel_labels)} contact arms, {len(dist_labels)} dist arms")

        # Convert distance to similarity (1 - dist) so rho is positive
        # (more similar arms = more contact → positive correlation)
        sim_matrix = 1.0 - dist_matrix
        mantel_rho, mantel_p, n_shared = mantel_test(
            sim_matrix, mantel_contact, dist_labels, mantel_labels,
            n_permutations=args.n_permutations, seed=args.seed)

        if mantel_rho is not None:
            print(f"  Mantel rho = {mantel_rho:.4f}, p = {mantel_p:.4f} (n={n_shared} shared arms)")
        else:
            print(f"  Too few shared arms ({n_shared}) for Mantel test.")

    # ----------------------------------------------------------------
    # Step 6b: Sequence-level community analysis (if provided)
    # ----------------------------------------------------------------
    seq_bootstrap_results = {}
    seq_stat, seq_p_global, seq_within, seq_between = None, None, [], []
    if args.seq_communities_tsv:
        sample_base = args.sample.split("_")[0]
        print(f"\n{'='*60}")
        print(f"Sequence-level community analysis")
        print(f"{'='*60}")
        print(f"Loading from: {args.seq_communities_tsv}")
        print(f"  Sample: {sample_base}")

        seq_comm_to_arms, seq_arm_to_comm = load_seq_communities(
            args.seq_communities_tsv, sample_base,
            per_haplotype=args.per_haplotype,
            contact_arm_labels=arm_labels)

        if not seq_arm_to_comm:
            print(f"  WARNING: No sequence-level communities found for {sample_base}")
        else:
            # Count communities and arms
            n_comms = len(seq_comm_to_arms)
            n_mapped = sum(1 for a in arm_labels if a in seq_arm_to_comm)
            multi_comms = {k: v for k, v in seq_comm_to_arms.items()
                          if len([a for a in v if a in arm_labels]) >= 2}
            print(f"  {n_comms} sequence-level communities, "
                  f"{n_mapped}/{len(arm_labels)} arms mapped, "
                  f"{len(multi_comms)} testable (>=2 arms)")

            # Per-community bootstrap tests
            print(f"\nSequence-level bootstrap tests ({args.n_permutations} permutations)...")
            seq_p_values = []
            seq_comm_names = []

            for comm_name in sorted(seq_comm_to_arms.keys(),
                                    key=_community_sort_key):
                arms = seq_comm_to_arms[comm_name]
                present = [a for a in arms if a in arm_labels]

                if len(present) < 2:
                    seq_bootstrap_results[comm_name] = {
                        "observed_mean": None, "random_means": None,
                        "p_value": None, "n_arms": len(present),
                        "type": "singleton"
                    }
                    continue

                obs, rand_means, p = bootstrap_community_test(
                    contact_matrix, arm_labels, present,
                    n_permutations=args.n_permutations, seed=args.seed)

                seq_bootstrap_results[comm_name] = {
                    "observed_mean": obs, "random_means": rand_means,
                    "p_value": p, "n_arms": len(present), "type": "multi-arm"
                }
                seq_p_values.append(p)
                seq_comm_names.append(comm_name)

                rand_mean = np.mean(rand_means)
                ratio = obs / rand_mean if rand_mean > 0 else float("inf")
                sig = "***" if p < 0.001 else "**" if p < 0.01 else "*" if p < 0.05 else ""
                print(f"  {comm_name} (n={len(present)}): obs={obs:.4f}, "
                      f"rand={rand_mean:.4f}, ratio={ratio:.1f}x, p={p:.4f} {sig}")

            # BH correction
            if seq_p_values:
                seq_adjusted = bh_correction(seq_p_values)
                for comm_name, p_adj in zip(seq_comm_names, seq_adjusted):
                    seq_bootstrap_results[comm_name]["p_adjusted"] = p_adj

            # Global within vs between test (sequence-level)
            print("\nSequence-level global within vs between test...")
            seq_stat, seq_p_global, seq_within, seq_between = \
                _within_vs_between_generic(contact_matrix, arm_labels,
                                           seq_arm_to_comm)

            if seq_p_global is not None:
                w_mean = np.mean(seq_within)
                b_mean = np.mean(seq_between)
                ratio = w_mean / b_mean if b_mean > 0 else float("inf")
                print(f"  Within-community mean:  {w_mean:.4f} (n={len(seq_within)})")
                print(f"  Between-community mean: {b_mean:.4f} (n={len(seq_between)})")
                print(f"  Ratio: {ratio:.2f}x")
                print(f"  Wilcoxon U={seq_stat:.1f}, p={seq_p_global:.6f}")
            else:
                print("  Insufficient data for sequence-level global test.")

    # ----------------------------------------------------------------
    # Step 6c: ARI comparison seq vs Hi-C communities (if Hi-C communities provided)
    # ----------------------------------------------------------------
    ari_result = None
    if args.hic_communities_tsv:
        print(f"\n{'='*60}")
        print(f"ARI: Sequence vs Hi-C communities")
        print(f"{'='*60}")
        print(f"  Hi-C communities: {args.hic_communities_tsv}")

        hic_comm_to_arms, hic_arm_to_comm = load_communities_tsv(args.hic_communities_tsv)
        n_hic_comms = len(hic_comm_to_arms)
        print(f"  [DEBUG] Hi-C communities: {n_hic_comms} communities")
        for name in sorted(hic_comm_to_arms.keys(), key=_community_sort_key):
            print(f"    {name}: {', '.join(hic_comm_to_arms[name])}")

        # Find shared arms between seq and Hi-C communities
        shared_arms = [a for a in arm_labels
                       if _base_arm(a) in ARM_TO_COMMUNITY and _base_arm(a) in hic_arm_to_comm]
        if not shared_arms:
            # Try without base_arm stripping
            shared_arms = [a for a in arm_labels
                           if a in ARM_TO_COMMUNITY and a in hic_arm_to_comm]
        print(f"  Shared arms: {len(shared_arms)}")

        if len(shared_arms) >= 4:
            from sklearn.metrics import adjusted_rand_score
            # Build label vectors for shared arms
            seq_labels = []
            hic_labels = []
            for arm in shared_arms:
                base = _base_arm(arm)
                seq_labels.append(ARM_TO_COMMUNITY.get(arm, ARM_TO_COMMUNITY.get(base, "none")))
                hic_labels.append(hic_arm_to_comm.get(arm, hic_arm_to_comm.get(base, "none")))
            ari = adjusted_rand_score(seq_labels, hic_labels)
            ari_result = {"ari": ari, "n_shared": len(shared_arms),
                          "n_seq_comms": len(set(seq_labels)), "n_hic_comms": len(set(hic_labels))}
            print(f"  ARI = {ari:.4f} (n={len(shared_arms)} arms, "
                  f"{len(set(seq_labels))} seq comms, {len(set(hic_labels))} Hi-C comms)")

            # Contingency table
            from collections import Counter
            contingency = Counter(zip(seq_labels, hic_labels))
            print(f"  Contingency (top 10 pairs):")
            for (sc, hc), count in contingency.most_common(10):
                print(f"    seq={sc}, hic={hc}: {count} arms")

            # Save ARI result
            ari_path = os.path.join(args.output_dir, f"{prefix}_seq_vs_hic_ari.tsv")
            ari_df = pd.DataFrame([ari_result])
            ari_df.to_csv(ari_path, sep="\t", index=False)
            print(f"  Saved: {ari_path}")
        else:
            print(f"  Too few shared arms ({len(shared_arms)}) for ARI comparison.")

    # ----------------------------------------------------------------
    # Step 6d: Per-PHR-pair correlation (sequence similarity vs 3D proximity)
    # ----------------------------------------------------------------
    phr_corr_result = None
    if args.phr_similarity:
        print(f"\n{'='*60}")
        print(f"Per-PHR-pair correlation: seq similarity vs 3D proximity")
        print(f"{'='*60}")

        import gzip
        import csv

        arm_idx_map = {arm: i for i, arm in enumerate(arm_labels)}
        base_arms_in_matrix = set()
        for arm in arm_labels:
            base_arms_in_matrix.add(_base_arm(arm))

        def _seq_to_base_arm(seq_name):
            """Map sequence name to base arm label (e.g., HG002#1#chr10:..._chr10_qarm -> chr10_q)."""
            m_chr = re.search(r"chr[0-9XYM]+", seq_name)
            if not m_chr:
                return None
            chrom = m_chr.group()
            if "_parm" in seq_name:
                return f"{chrom}_p"
            elif "_qarm" in seq_name:
                return f"{chrom}_q"
            return None

        # Check for cached arm-pair Jaccard file (avoids re-streaming 200M+ rows)
        sim_path = args.phr_similarity
        cache_path = sim_path + ".arm_pair_jaccard.tsv"
        pair_sum = {}
        pair_count = {}
        n_kept = 0

        if os.path.exists(cache_path):
            print(f"  Loading cached arm-pair Jaccard: {cache_path}")
            n_total_cached = 0
            with open(cache_path) as f:
                header = f.readline()
                for line in f:
                    parts = line.strip().split("\t")
                    a, b = parts[0], parts[1]
                    n_total_cached += 1
                    # Filter to arms in current contact matrix
                    if a not in base_arms_in_matrix or b not in base_arms_in_matrix:
                        continue
                    key = (min(a, b), max(a, b))
                    pair_sum[key] = float(parts[2]) * int(parts[3])  # mean * count -> sum
                    pair_count[key] = int(parts[3])
                    n_kept += int(parts[3])
            print(f"  [DEBUG] Cache: {n_total_cached} total pairs, {len(pair_sum)} matching contact matrix ({n_kept:,} seq pairs)")
        else:
            print(f"  Streaming per-sequence similarity: {sim_path}")
            print(f"  (first run builds cache at {cache_path})")
            n_read = 0

            opener = gzip.open if sim_path.endswith(".gz") else open
            with opener(sim_path, "rt") as f:
                reader = csv.DictReader(f, delimiter="\t")
                for row in reader:
                    n_read += 1
                    if n_read % 10_000_000 == 0:
                        print(f"  [DEBUG] Processed {n_read:,} rows, kept {n_kept:,} cross-chr pairs...",
                              flush=True)

                    arm_a = _seq_to_base_arm(row["group.a"])
                    arm_b = _seq_to_base_arm(row["group.b"])
                    if arm_a is None or arm_b is None:
                        continue

                    # Extract chromosome from arm label
                    chrom_a = arm_a.rsplit("_", 1)[0]
                    chrom_b = arm_b.rsplit("_", 1)[0]
                    if chrom_a == chrom_b:
                        continue

                    key = (min(arm_a, arm_b), max(arm_a, arm_b))
                    j = float(row["jaccard.similarity"])
                    pair_sum[key] = pair_sum.get(key, 0.0) + j
                    pair_count[key] = pair_count.get(key, 0) + 1
                    n_kept += 1

            print(f"  [DEBUG] Streamed {n_read:,} rows total, {n_kept:,} cross-chr pairs")

            # Save cache for future runs
            with open(cache_path, "w") as f:
                f.write("arm_a\tarm_b\tmean_jaccard\tn_pairs\n")
                for (a, b) in sorted(pair_sum.keys()):
                    cnt = pair_count[(a, b)]
                    f.write(f"{a}\t{b}\t{pair_sum[(a, b)] / cnt}\t{cnt}\n")
            print(f"  [DEBUG] Saved cache: {cache_path} ({len(pair_sum)} arm pairs)")

        print(f"  [DEBUG] Unique arm pairs: {len(pair_sum)}")

        if len(pair_sum) >= 10:
            # Build arm-pair stats dataframe
            records = []
            for (a, b), jsum in pair_sum.items():
                cnt = pair_count[(a, b)]
                # Get Hi-C contact for this arm pair (need to handle per-haplotype)
                # Average across haplotype expansions
                hic_vals = []
                for arm_i in arm_labels:
                    if _base_arm(arm_i) == a:
                        for arm_j in arm_labels:
                            if _base_arm(arm_j) == b:
                                hic_vals.append(contact_matrix[arm_idx_map[arm_i],
                                                                arm_idx_map[arm_j]])
                hic_contact = np.mean(hic_vals) if hic_vals else 0.0
                records.append({
                    "arm_a": a, "arm_b": b,
                    "mean_jaccard": jsum / cnt,
                    "n_pairs": cnt,
                    "hic_contact": hic_contact,
                })

            arm_pair_stats = pd.DataFrame(records)
            print(f"  [DEBUG] Arm pairs with Hi-C data: {len(arm_pair_stats)}")

            # Spearman correlation
            rho, p_val = spearmanr(arm_pair_stats["mean_jaccard"], arm_pair_stats["hic_contact"])
            phr_corr_result = {"spearman_rho": rho, "p_value": p_val,
                               "n_arm_pairs": len(arm_pair_stats),
                               "n_seq_pairs": n_kept}
            sig = "***" if p_val < 0.001 else "**" if p_val < 0.01 else "*" if p_val < 0.05 else "ns"
            print(f"  Spearman rho = {rho:.4f}, p = {p_val:.4e} {sig}")
            print(f"  ({len(arm_pair_stats)} arm pairs, {n_kept:,} sequence pairs)")

            # Save scatter data
            scatter_path = os.path.join(args.output_dir, f"{prefix}_phr_pair_correlation.tsv")
            arm_pair_stats.to_csv(scatter_path, sep="\t", index=False)
            print(f"  Saved: {scatter_path}")

            # Plot scatter
            fig, ax = plt.subplots(figsize=(8, 6))
            same_comm = []
            colors_scatter = []
            for _, row in arm_pair_stats.iterrows():
                c_a = ARM_TO_COMMUNITY.get(row["arm_a"])
                c_b = ARM_TO_COMMUNITY.get(row["arm_b"])
                is_same = c_a is not None and c_b is not None and c_a == c_b
                same_comm.append(is_same)
                colors_scatter.append(COMMUNITY_PALETTE.get(c_a, "#CCCCCC") if is_same else "#CCCCCC")

            between_mask = [not s for s in same_comm]
            within_mask = same_comm
            ax.scatter(arm_pair_stats.loc[between_mask, "mean_jaccard"],
                       arm_pair_stats.loc[between_mask, "hic_contact"],
                       c="#CCCCCC", alpha=0.3, s=15, label="Between", edgecolors="none")
            if any(within_mask):
                ax.scatter(arm_pair_stats.loc[within_mask, "mean_jaccard"],
                           arm_pair_stats.loc[within_mask, "hic_contact"],
                           c=[c for c, s in zip(colors_scatter, same_comm) if s],
                           alpha=0.8, s=30, label="Within", edgecolors="black", linewidths=0.5)
            ax.text(0.05, 0.95, f"Spearman rho = {rho:.3f}\np = {p_val:.2e} {sig}",
                    transform=ax.transAxes, ha="left", va="top", fontsize=10,
                    bbox=dict(boxstyle="round,pad=0.5", facecolor="lightyellow", alpha=0.9))
            ax.set_xlabel("Sequence similarity (Jaccard, mean across PHR sequences per arm pair)", fontsize=10)
            ax.set_ylabel("Hi-C contact (size-normalized, O/E)", fontsize=10)
            ax.set_title("Each dot = one inter-chromosomal arm pair; Jaccard averaged across PHR sequence pairs",
                         fontsize=8, color='#555555', pad=4)
            fig.suptitle(f"{args.sample}: PHR-pair sequence similarity vs Hi-C 3D proximity",
                         fontsize=12, fontweight='bold', y=0.98)
            ax.legend(fontsize=9)

            n_total = len(arm_pair_stats)
            n_within = sum(within_mask)
            detail = (
                f"ARM-LEVEL: X = mean Jaccard across all pairwise PHR sequence comparisons per arm pair. "
                f"Y = O/E normalized inter-chromosomal Hi-C contact. "
                f"{n_total} arm pairs, {n_within} within-community."
            )
            fig.text(0.99, 0.005, detail, fontsize=6, ha='right', va='bottom',
                     color='#888888', fontstyle='italic')

            fig.subplots_adjust(top=0.92, bottom=0.10)
            scatter_pdf = os.path.join(args.output_dir, f"{prefix}_phr_pair_scatter.pdf")
            plt.savefig(scatter_pdf, dpi=300, bbox_inches="tight")
            plt.close()
            print(f"  Saved: {scatter_pdf}")
        else:
            print(f"  Too few arm pairs ({len(pair_sum)}) for correlation.")

    # ----------------------------------------------------------------
    # Step 7: Save results
    # ----------------------------------------------------------------
    print(f"\nSaving results to {args.output_dir}...")

    # Bootstrap results TSV
    rows = []
    for comm_name in sorted(bootstrap_results.keys(), key=_community_sort_key):
        res = bootstrap_results[comm_name]
        row = {
            "community": comm_name,
            "n_arms": res["n_arms"],
            "type": res["type"],
            "arms": ";".join(ARM_COMMUNITIES.get(comm_name, ["pooled_supplementary"])),
            "observed_mean_contact": res["observed_mean"],
            "random_mean": np.mean(res["random_means"]) if res["random_means"] is not None else None,
            "random_sd": np.std(res["random_means"]) if res["random_means"] is not None else None,
            "p_value": res["p_value"],
            "p_adjusted_bh": res.get("p_adjusted"),
        }
        rows.append(row)

    bootstrap_df = pd.DataFrame(rows)
    bootstrap_path = os.path.join(args.output_dir, f"{prefix}_community_bootstrap_tests.tsv")
    bootstrap_df.to_csv(bootstrap_path, sep="\t", index=False, na_rep="NA")
    print(f"  Saved: {bootstrap_path}")

    # Singleton results
    for comm_name, df in singleton_results.items():
        path = os.path.join(args.output_dir, f"{prefix}_singleton_{comm_name}_neighbors.tsv")
        df.to_csv(path, sep="\t", index=False)
        print(f"  Saved: {path}")

    # Global test
    global_path = os.path.join(args.output_dir, f"{prefix}_global_test.tsv")
    global_df = pd.DataFrame([{
        "test": "within_vs_between",
        "within_mean": np.mean(within) if within else None,
        "between_mean": np.mean(between) if between else None,
        "n_within": len(within),
        "n_between": len(between),
        "U_statistic": stat,
        "p_value": p_global,
    }])
    if mantel_rho is not None:
        mantel_row = pd.DataFrame([{
            "test": "mantel",
            "within_mean": None,
            "between_mean": None,
            "n_within": None,
            "n_between": n_shared,
            "U_statistic": mantel_rho,
            "p_value": mantel_p,
        }])
        global_df = pd.concat([global_df, mantel_row], ignore_index=True)
    global_df.to_csv(global_path, sep="\t", index=False, na_rep="NA")
    print(f"  Saved: {global_path}")

    # Contact matrix
    contact_df = pd.DataFrame(contact_matrix, index=arm_labels, columns=arm_labels)
    contact_path = os.path.join(args.output_dir, f"{prefix}_contact_matrix.tsv")
    contact_df.to_csv(contact_path, sep="\t")
    print(f"  Saved: {contact_path}")

    # Sequence-level results (if computed)
    if seq_bootstrap_results:
        seq_rows = []
        for comm_name in sorted(seq_bootstrap_results.keys(),
                                key=_community_sort_key):
            res = seq_bootstrap_results[comm_name]
            row = {
                "community": comm_name,
                "n_arms": res["n_arms"],
                "type": res["type"],
                "arms": ";".join(seq_comm_to_arms.get(comm_name, [])),
                "observed_mean_contact": res["observed_mean"],
                "random_mean": (np.mean(res["random_means"])
                                if res["random_means"] is not None else None),
                "random_sd": (np.std(res["random_means"])
                              if res["random_means"] is not None else None),
                "p_value": res["p_value"],
                "p_adjusted_bh": res.get("p_adjusted"),
            }
            seq_rows.append(row)

        seq_bootstrap_df = pd.DataFrame(seq_rows)
        seq_bootstrap_path = os.path.join(
            args.output_dir, f"{prefix}_seq_community_bootstrap_tests.tsv")
        seq_bootstrap_df.to_csv(seq_bootstrap_path, sep="\t", index=False, na_rep="NA")
        print(f"  Saved: {seq_bootstrap_path}")

        # Sequence-level global test
        seq_global_path = os.path.join(
            args.output_dir, f"{prefix}_seq_global_test.tsv")
        seq_global_df = pd.DataFrame([{
            "test": "seq_within_vs_between",
            "within_mean": np.mean(seq_within) if seq_within else None,
            "between_mean": np.mean(seq_between) if seq_between else None,
            "n_within": len(seq_within),
            "n_between": len(seq_between),
            "U_statistic": seq_stat,
            "p_value": seq_p_global,
        }])
        seq_global_df.to_csv(seq_global_path, sep="\t", index=False, na_rep="NA")
        print(f"  Saved: {seq_global_path}")

    # ----------------------------------------------------------------
    # Step 8: Visualizations
    # ----------------------------------------------------------------
    print("\nGenerating visualizations...")

    # 1. Community-ordered heatmap
    plot_community_heatmap(
        contact_matrix, arm_labels,
        os.path.join(args.output_dir, f"{prefix}_hic_community_heatmap.pdf"))

    # 2. Bootstrap distributions
    plot_bootstrap_distributions(
        bootstrap_results,
        os.path.join(args.output_dir, f"{prefix}_hic_bootstrap_distributions.pdf"))

    # 3. Interactive 3D MDS plots (chromosome, terminal, community)
    if args.interactive:
        tech = "Pore-C" if "porec" in args.sample.lower() else "Hi-C"
        plot_interactive_3d_chrom(
            contact_matrix, arm_labels,
            os.path.join(args.output_dir, f"{prefix}_3d_chrom.html"),
            title=f"{args.sample} {tech} — 3D MDS colored by chromosome (q-arms darker)")
        plot_interactive_3d_terminal(
            contact_matrix, arm_labels,
            os.path.join(args.output_dir, f"{prefix}_3d_terminal.html"),
            title=f"{args.sample} {tech} — 3D MDS terminal (community-assigned arms highlighted)")
        plot_interactive_3d_community(
            contact_matrix, arm_labels,
            os.path.join(args.output_dir, f"{prefix}_3d_community.html"),
            title=f"{args.sample} {tech} — 3D MDS colored by community")

    # 4 & 5. Similarity vs contact scatter + MDS comparison (need distance matrix)
    if args.arm_dist_matrix and mantel_rho is not None:
        plot_similarity_vs_contact(
            mantel_contact, mantel_labels, dist_matrix, dist_labels,
            mantel_rho, mantel_p,
            os.path.join(args.output_dir, f"{prefix}_hic_similarity_contact_scatter.pdf"))

        plot_mds_comparison(
            mantel_contact, mantel_labels, dist_matrix, dist_labels,
            os.path.join(args.output_dir, f"{prefix}_hic_mds_comparison.pdf"))

    # ----------------------------------------------------------------
    # Summary
    # ----------------------------------------------------------------
    print(f"\n{'='*60}")
    print("SUMMARY")
    print(f"{'='*60}")

    sig_communities = [name for name, res in bootstrap_results.items()
                       if res.get("p_adjusted") is not None and res["p_adjusted"] < 0.05]
    if sig_communities:
        print(f"\nSignificant communities (BH q < 0.05): {', '.join(sig_communities)}")
    else:
        print("\nNo communities significant after BH correction.")

    for name in sig_communities:
        res = bootstrap_results[name]
        arms = ARM_COMMUNITIES[name]
        rand_mean = np.mean(res["random_means"])
        ratio = res["observed_mean"] / rand_mean if rand_mean > 0 else float("inf")
        print(f"  {name}: {', '.join(arms)} | obs={res['observed_mean']:.4f} | "
              f"ratio={ratio:.1f}x | p={res['p_value']:.4f} | q={res['p_adjusted']:.4f}")

    if p_global is not None:
        print(f"\nGlobal test: p={p_global:.4f}")
    if mantel_rho is not None:
        print(f"Mantel test: rho={mantel_rho:.4f}, p={mantel_p:.4f}")

    # Sequence-level summary
    if seq_bootstrap_results:
        seq_sig = [name for name, res in seq_bootstrap_results.items()
                   if res.get("p_adjusted") is not None and res["p_adjusted"] < 0.05]
        print(f"\nSequence-level communities:")
        if seq_sig:
            print(f"  Significant (BH q < 0.05): {', '.join(seq_sig)} "
                  f"({len(seq_sig)} of {len(seq_bootstrap_results)})")
        else:
            print(f"  No sequence-level communities significant after BH correction.")
        if seq_p_global is not None:
            print(f"  Global within vs between: p={seq_p_global:.6f}")

    print(f"\nDone. Results in: {args.output_dir}")


if __name__ == "__main__":
    main()

