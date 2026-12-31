# Lane E — Mouse contact reconciliation

Date: 2026-12-31. Worker: Lane E (`lunaroute/deepseek-4.1-flash`).
All writes are inside `reconciliation/lanes/E/`; no `submission/` or `response/` edits, no git commands.
Inputs: repo `/home/erikg/phrs` (`scripts/mouse/satmask/`, `data/audit_sources/mouse_discussion/`,
`data/audit_sources/contact3d/mouse/`) and
`/moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T/`, `/moosefs/guarracino/HPRCv2/PHR_III/simhic_final33/`.

---

## 0. Two mouse PHR/reference systems must not be confused

| system | reference / PHR call | PHRs | arms | inter-chromosomal arm pairs | used for |
|---|---|---|---|---|---|
| **published diploid** | B6 + CAST T2T; 78 trimmed 1 Mb flanks | 49 | 27 | 344 (`gate`), 318 after sat050 | published stage Mantel, satellite masking (M6) |
| **haploid B6+XY** | B6 chr1–19 + mhaESC v1.1 chrX/chrY + chrM | 27 (27 ends) | 27 | 345 (345 = 27×26/2 − 6 same-chromosome pairs) | contact_reads orientation diagnostics, MAPQ/strand tests, contact-free simulations |

The two arm sets differ: diploid has `chr17_q` (CAST-only PHR) and no `chrY_q`; haploid
has `chrY_q` and no `chr17_q`. In the diploid Hi-C reference only `chrX_MATERNAL` exists
(no `chrX_PATERNAL`), while the haploid index has `chrX_PATERNAL` and `chrY_PATERNAL`.
The `satmask/mask/sat.chrom.bed` RepeatMasker bed was built for the 78 diploid flanks, so it
contains no `chrX_PATERNAL`/`chrY_PATERNAL` entries; the haploid read-level bin mask treats
those three ends as unmasked (see §3.4).

---

## 1. Reproduction of the four-stage analysis and satellite masking

### 1.1 Four-stage arm-level Mantel (published 49-PHR system)

`scripts/reproduce_mantel.py` reproduces `scripts/mouse/satmask/mantel_all_summary.tsv`
exactly: 256 tested rows (8 variants × 4 stages × 2 resolutions × 4 pair classes), **0 rho
mismatches**; all 224 reference rows match to 4 decimals (`tables/mantel_reproduction.tsv`).
The same script reproduces `mantel_unmasked_on_satpairs.tsv` exactly and the committed
`mantel_arm_permutation.txt` (56/56 rows exact with per-row seed 7).

| stage | published unmasked 344 | sat050_orig 318 | same 318, unmasked contact | sat090_orig 344 | sat025_orig 167 | masked-PHR (both050) 35 | masked-PHR (seqmask) 35 |
|---|---|---|---|---|---|---|---|
| leptotene | 0.3991 | 0.8036 | 0.3878 | 0.7394 | 0.4289 | 0.4144 | 0.4346 |
| zygotene | 0.5813 | 0.8066 | 0.5656 | 0.6904 | 0.4092 | 0.3639 | 0.4144 |
| pachytene | 0.6289 | 0.7903 | 0.6210 | 0.7224 | 0.4015 | 0.4144 | 0.4447 |
| diplotene | 0.3301 | 0.8007 | 0.3353 | 0.7343 | 0.4134 | 0.3942 | 0.4043 |

20 kb values; all published/contact-masked p=9.999e-5 (10,000 permutations, seed 20260518);
masked-PHR p=0.0011–0.0126. Pair-type values (20 kb, sat050_orig, rho / permutation p):
pp 0.4864/0.4500/0.4693/0.4548 (n=171, p=1e-4);
pq 0.4702/0.3856/0.4132/0.4134 (n=126, p=1e-4);
qq 0.5493/0.5228/0.5379/0.5417 (n=21, similarity>0 in 4, p=0.0040–0.0082).
The masked-PHR variants retain 12 PHRs on 9 arms (3 p: chr7_p, chr11_p, chr18_p; 6 q:
chr10_q, chr11_q, chr19_q, chr8_q, chr17_q, chrX_q), 35 arm pairs, and only 3 arm pairs with
similarity >0 (chr7_p–chrX_q 0.6261, chr11_q–chr7_p 0.0600, chr11_q–chrX_q 0.0774; masked
distance matrix). In `both050` the 35-pair rho is carried by the pq subset (17 pairs, rho
0.5601, p 0.002–0.004); qq is 15 pairs, 1 zero-similarity>0, rho 0.06–0.25 ns.

### 1.2 Satellite-mask implementation verified independently

`scripts/verify_satmask_bins.py` recomputes from `satmask/mask/sat.chrom.bed` and the PHR
intervals, for every row of the masked contact tables, the satellite-bin counts per PHR and
the remaining bin-pair count (`tables/satmask_bincheck.tsv`):
9,692 rows across 28 tables (thresholds 0.25/0.50/0.90, 20 kb; plus 50 kb 0.50);
`bins_a_sat` and `bins_b_sat` match **all 9,692 rows**. `hic_bins` equals
`(valid bins A) × (valid bins B)` in the central sat050 20 kb table (2,848/2,848 rows) and in
all masked-PHR tables; it is smaller in 1,980/4,540 sat0.90 20 kb rows and 157/520 sat0.50
50 kb rows where the cooler balancing mask additionally removes bins (a property of the
cooler weights, not of the satellite interval calculation).

### 1.3 Why the published 49-PHR sat050 correlation rises to 0.80

`tables/satmask_leverage.tsv` (20 kb, leptotene): in `sat050_orig`, 61.9% of the 318 arm
pairs have mean ≤2 valid bin pairs and 37.4% have exactly 1; by pair type, 87.7% of pp pairs
have ≤2 bins (median 1, mean contact 0.0080), pq median 3 bins (mean 0.0025), qq median 6
(mean 0.00091). Mean similarity is 0.474 (pp), 0.004 (pq), 0.028 (qq). Within pair types
rho is 0.45–0.55; restricting to arm pairs with ≥2 valid bins gives 0.675 (n=167) and ≥5
bins 0.537 (n=26). Leave-one-arm-out rho ranges 0.784–0.827, so no single arm drives it.
Thus the pooled 0.80 is strongly affected (i) by pooling high-similarity/high-normalised-
contact pp pairs with low-similarity/low-contact pq/qq pairs and (ii) by single-bin
denominators after masking; it is not a uniform within-stratum correlation of 0.80.

### 1.4 Haploid B6+XY arm analysis and contact-free simulations

`scripts/haploid_null_mantel.py` reproduces `b6remap/contact*/mantel_arms.txt` and the
`b6remap/nocontact/contact_*` values (`tables/haploid_null_mantel.tsv`,
`tables/mouse_stage_reconciliation.tsv`):

| variant (20 kb, haploid PHRs) | leptotene | zygotene | pachytene | diplotene | n arm pairs |
|---|---|---|---|---|---|
| real, balanced (b6remap/contact) | 0.8050 | 0.7914 | 0.7910 | 0.8002 | 345 |
| real, raw/unbalanced | 0.7799 | 0.6585 | 0.7418 | 0.7238 | 345 |
| real, contact sat0.50 | 0.8139 | 0.7976 | 0.8063 | 0.8044 | 206 |
| real, contact sat0.90 | 0.7823 | 0.7484 | 0.7622 | 0.7702 | 345 |
| **contact-free far** | 0.8028 | 0.8028 | 0.8028 | 0.8028 | 273 |
| **contact-free near** | 0.7436 | 0.7436 | 0.7436 | 0.7436 | 320 |
| contact-free far, sat0.50 | 0.7150 | 0.7150 | 0.7150 | 0.7150 | 120 |
| contact-free near, sat0.50 | 0.5720 | 0.5720 | 0.5720 | 0.5720 | 187 |
| contact-free far, sat0.90 | 0.5123 | 0.5123 | 0.5123 | 0.5123 | 208 |
| contact-free near, sat0.90 | 0.5205 | 0.5205 | 0.5205 | 0.5205 | 320 |

The haploid real map is already ≈0.80 **without** any satellite masking, and contact-free
simulations with no inter-chromosomal contact reproduce 0.80 unscaled, 0.57–0.72 after
sat0.50 masking and 0.51–0.52 after sat0.90 masking. The revised “satellite masking
strengthens to 0.80” result therefore has a contact-free counterpart on the haploid PHR set.

---

## 2. Library and mapping verification (`tables/library_runs.tsv`, `tables/library_facts.tsv`)

- **Dataset/stages**: Zuo et al. 2021 Nat Commun 12:5827, GEO GSE155638, 8 paired-end runs
  (SRR12376885–SRR12376892), leptotene/zygotene/pachytene/diplotene × 2 replicates.
- **Read length**: 150 bp (all 872,348 monomer rows of `contact_reads/leptotene_rep1.tsv.gz`;
  `length` column; aligned mean slightly lower).
- **Library prep**: Hi-C; HiC-Pro 3.0.0 with bowtie2 `--very-sensitive-local -L 30
  --score-min G,20,8 --local --reorder`; `MIN_MAPQ=0`, `RM_DUP=1`, `RM_MULTI=0`,
  `RM_SINGLETON=1`; `LIGATION_SITE` and `GENOME_FRAGMENT` are empty (no restriction-fragment
  filtering in the mapping).
- **Enzyme**: the branch analysis (and the manuscript) uses GATC (DpnII/MboI). I verified:
  the 120-bp minor-satellite unit contains **0 GATC**; in the first 100,000 monomers the
  internal GATC frequency is 3.6e-4 per 4-mer position, while 3.63% of sequences begin or end
  with GATC (~50× the internal expectation), consistent with restriction ends; in the 32.1 Mb
  of `mouse_null.ext.fa.gz` the median GATC spacing is 328 bp, mean 2,331 bp (20% of
  spacings >1 kb), so a 1 kb sum-of-distances cutoff corresponds to roughly 3× median DpnII
  fragment spacing. The enzyme identity itself comes from the source protocol; it is not
  encoded in the deposited FASTQ/headers and was not independently re-derived from raw reads.
- **Reference completeness**: diploid reference = B6.PanSN.fa (chr1–19 + 218 unplaced, no
  X/Y) + CAST.PanSN.fa; 78 trimmed flanks → 49 PHRs on 27 arms; chrX is **only**
  `chrX_MATERNAL` (CAST), no B6 chrX. Haploid remap reference = B6 chr1–19 + mhaESC v1.1
  chrX/chrY + chrM (27 PHRs/27 ends).
- **Strain**: mapping the first 1M R1 reads per run to the diploid B6+CAST index gives
  CAST-share 13.5–21.0% of MAPQ≥30 reads (`tables/strain_check.tsv`,
  `b6remap/strain_check.tsv`). However 97% of those CAST hits are `chrX_MATERNAL`, which is
  the only X in the diploid index; CAST-specific reads outside X are only 0.38–0.52%
  (361–538 per 1M reads). This is consistent with a B6 sample, not an F1 hybrid; the raw
  CAST-share headline is a chrX-reference artefact.
- **Mapping alternatives**: 97.0–98.9% of PHR–PHR inter-chromosomal pairs have both-mate
  minimum MAPQ 0–1; only 1.1–3.0% have ≥2 and 0–9 contacts per run (3–13 per stage) have ≥20
  (`library_runs.tsv`). MAPQ-resolved Mantel (`tables/mapq_mantel.tsv`): rho 0.83–0.87 at
  MAPQ≥0/1/2/10, but only 0.09–0.16 at MAPQ≥20 (3–13 contacts per stage; 3–10 arm pairs) and no
  stable estimate at ≥30 (0–7 contacts). This is consistent with the satellite multi-mapping
  interpretation and also means MAPQ filtering cannot rescue an independent contact test.
- **Duplicates**: HiC-Pro `RM_DUP=1` removes 21.5–42.0% of raw valid pairs by position
  (`valid_interaction` → `valid_interaction_rmdup`; e.g. leptotene_rep1 554,727,909 →
  382,782,273). For the 2,712 certain contacts, the 30-mer opposite-strand overlap test of
  `contact_copies.py` flags 1,705 (62.9%) and 371 (13.7%) as copies; in the simulated
  `mousetrue72` certain set only 9/1,201 (0.75%) overlap and 0 copies occur. For the 67
  ligand candidates only 2 overlap and 3 are copies; for the 35 same-direction candidates 1
  overlaps and 2 are copies (`tables/copies_overlap.tsv`). The high certain-contact overlap
  rate is dominated by shared satellite repeat sequence, not physical mate overlap.

---

## 3. Orientation diagnostics, including the subsets that produced the positive associations

### 3.1 Exact reproduction of the published orientation numbers

`scripts/classify_mouse_map.py` reads `contact_reads/<stage>_repN.tsv.gz` + `.wg.tsv` and
reimplements `scripts/hic/contact_direction.py satellite` (120-bp unit 11-mers ≥15% and >5×
the other strand; distance from the 5′ end in reading direction to the next GATC; telomere
direction `(strand=='+') == end.endswith('p')`). It reproduces every row of
`data/audit_sources/contact3d/mouse/s.*.tsv` (44/44 rows, 0 mismatches,
`tables/orientation_check_s.tsv`) and `kind.tsv` (24/24, `tables/orientation_check_kind.tsv`).

Combined 8 maps (`tables/stage_totals.tsv`, `tables/orientation_stage_kind.tsv`):

- **6,272,911** read pairs between PHRs of two chromosomes;
- **5,045,957 (80.44%)** have both mates on minor satellite;
- of these, **5,428** have the same repeat-unit strand, i.e. **99.892% opposite**;
- **2,712 (0.043%)** are “certain” (extra edits ≥3, own edits ≤10) — the paper's
  “no single chromosome explains it”; **54** are strict (extra ≥9);
- of all contacts, 1,226,954 are not both on satellite: same telomere direction is 2.74%
  (33,581), 173,161 are within 1 kb of GATC and not both satellite, and only 9,167 (5.29%)
  of those have the ligation-like same direction.

Per stage (20 kb / full read table):

| stage | contacts | both on sat | same unit strand / both-sat | opposite unit strand | same telomere dir | within 1kb not both sat | same dir among within-1kb not both |
|---|---|---|---|---|---|---|---|
| leptotene | 1,166,584 | 871,837 (74.7%) | 242 (0.028%) | 99.972% | 20.05% | 40,908 | 2.43% |
| zygotene | 2,005,391 | 1,651,750 (82.4%) | 1,320 (0.080%) | 99.920% | 24.93% | 39,748 | 3.75% |
| pachytene | 1,558,360 | 1,300,618 (83.5%) | 2,768 (0.213%) | 99.787% | 27.83% | 40,498 | 6.46% |
| diplotene | 1,542,576 | 1,221,752 (79.2%) | 1,098 (0.090%) | 99.910% | 22.48% | 52,007 | 7.81% |

Pair-kind same-direction (telomere) percentages (all contacts) are 23.1–30.4% for p–p,
1.5–2.9% for p–q and 1.6–4.2% for q–q (`orientation_stage_kind.tsv`), i.e. nowhere near the
50% expected for random ligation (though p–p is affected by the reference orientation of
satellite arrays; the repeat-unit strand test is the cleaner one).

### 3.2 Confidence: the only ligation-like subset is tiny and almost all on satellite

`tables/orientation_confidence_summary.tsv` (all 8 maps):

| subset | contacts | both-sat | opposite unit strand (of both-sat) | same dir among not-both-sat | within1kb not-both-sat | same dir among those |
|---|---|---|---|---|---|---|
| all | 6,272,911 | 80.44% | 99.892% | 2.74% | 173,161 | 5.29% |
| one chromosome explains it | 6,269,950 | 80.44% | 99.893% | 2.73% | 173,084 | 5.27% |
| certain | 2,712 | 93.44% | 99.605% | 43.82% (78/178) | 67 | 52.24% (35/67) |
| certain, 9 extra edits | 54 | 25.93% | 100% | 62.5% (25/40) | 27 | 66.67% (18/27) |

The 2,712 certain contacts are 93.4% both-on-satellite and their repeat-unit orientation is
still 99.6% opposite; the 178 certain contacts outside satellite are the only sizeable group
with ligation-like direction (78/178 = 43.8%, and 35/67 = 52.2% when also within 1 kb of a
GATC). Genuine ligation-like support outside satellite therefore consists of order 35–78
read pairs across all 8 maps — far too few for an arm-level test.

### 3.3 Satellite-masked contact bins: still overwhelmingly opposite-direction

The haploid read-level analogue of the sat050 contact-bin mask (`bin50keep`: both mates'
20 kb bins <50% satellite; `tables/orientation_stage_kind.tsv`,
`tables/mouse_stage_reconciliation.tsv`):

| stage | bin50keep contacts (% of all) | both sat in bin50keep | opposite sat unit (of both-sat) | same telomere dir | within1kb not both | same dir among those | bin50keep certain |
|---|---|---|---|---|---|---|---|
| leptotene | 168,719 (14.46%) | 0.12% | 99.49% | 1.51% | 34,002 (20.2%) | 2.72% | 9 |
| zygotene | 173,880 (8.67%) | 0.22% | 99.73% | 1.77% | 31,139 (17.9%) | 4.35% | 9 |
| pachytene | 147,202 (9.45%) | 0.21% | 100% | 2.85% | 35,279 (24.0%) | 7.01% | 37 |
| diplotene | 174,625 (11.32%) | 0.18% | 100% | 3.11% | 44,570 (25.5%) | 8.39% | 19 |

Outside satellite-rich bins, contacts remain 96–98% opposite in telomere direction; among
the within-1kb candidate ligations only 2.7–8.4% have the ligation-like same direction; and
only 9–37 contacts per stage are “certain” after the bin mask. `bin25keep` is even more
depleted (same-direction 0–1.5% across kinds; `orientation_stage_kind.tsv`).

### 3.4 Arm-level association on raw-read subsets

`tables/raw_subset_mantel.tsv` (haploid 27-end system, 319 arm pairs shared with the diploid
distance matrix; each subset is a raw contact rate per PHR-bin pair, not cooler-balanced, and
on the haploid PHR set, so its `all` row is not numerically comparable to the published
0.34–0.63 or 0.80 values; it is used only for within-read orientation contrasts; rho over
319 arm pairs; n_nonzero in parentheses):

| subset | leptotene | zygotene | pachytene | diplotene |
|---|---|---|---|---|
| all raw contacts | 0.848 (214) | 0.841 (236) | 0.826 (252) | 0.850 (242) |
| bin50keep | 0.345 (100) | 0.321 (105) | 0.275 (112) | 0.302 (115) |
| bin25keep | 0.020 (41) | −0.005 (43) | −0.090 (52) | −0.033 (48) |
| bin50drop | 0.880 (193) | 0.878 (218) | 0.883 (225) | 0.893 (218) |
| both on satellite | 0.859 (137) | 0.857 (142) | 0.850 (152) | 0.854 (144) |
| not both on satellite | 0.694 (214) | 0.670 (236) | 0.578 (252) | 0.653 (242) |
| bin50keep, opposite direction | 0.370 (95) | 0.322 (98) | 0.313 (101) | 0.329 (103) |
| bin50keep, same direction | 0.020 (24) | 0.084 (37) | −0.011 (51) | 0.121 (60) |
| bin50keep, within1kb not both | 0.365 (98) | 0.334 (100) | 0.323 (102) | 0.311 (113) |
| bin50keep, within1kb same direction | 0.032 (22) | 0.085 (28) | −0.026 (31) | 0.118 (55) |
| certain | 0.173 (44) | 0.244 (61) | 0.221 (86) | 0.247 (69) |
| strict | −0.115 (3) | −0.070 (2) | −0.023 (23) | −0.103 (9) |

Sensitivity excluding `chrX_p`/`chrX_q` (the two shared ends without a satellite mask)
changes the bin50keep rho only to 0.333/0.293/0.224/0.253 and the bin50keep-same-direction
rho to −0.011/0.040/−0.116/0.067 (`masked_arms_*` rows). The non-satellite-bin association
is therefore weak, carried by opposite-direction and near-GATC contacts (p=1e-4 at all
stages) and not by ligation-like same-direction contacts (rho −0.12 to +0.12, p=0.017–0.68,
22–60 nonzero arm pairs); the “all” and “both-sat” rows are dominated by the
satellite-rich p-arm pairs.

### 3.5 The q–q subset (`tables/qq_subset.tsv`, `tables/qq_raw_mantel.tsv`)

In the published 49-PHR matrix the q–q subset is 21 arm pairs (7 q arms: chr10_q, chr11_q,
chr19_q, chr8_q, chr9_q, chr17_q, chrX_q; 4 with similarity >0), rho 0.5493/0.5228/0.5379/
0.5417 at 20 kb (p=0.004–0.008). The raw haploid read universe has a different 7 q ends:
it contains `chrY_q` and lacks `chr17_q`. In the haploid reads `chrX_q–chrY_q` alone holds
31,559 of 31,928 leptotene q–q contacts (98.8%; 26k–33k per stage), with 0 both-on-satellite,
494–1,386 same telomere direction (1.6–4.2%), 9,343–11,899 within1kb not-both and 0 certain
contacts. The 15 q–q pairs shared with the diploid distance matrix have only 325–461 raw
contacts per stage and only two similarity>0 pairs with reads: chr10_q–chr8_q (sim 0.1345;
95–144 contacts, 0–3 same direction, 0–2 certain) and chr11_q–chrX_q (sim 0.0774; 45–60
contacts, 0–6 same direction, 0–1 certain), with 0 same-direction among their within-1kb
candidates in leptotene/zygotene and 1–6 in pachytene/diplotene. Thus the published q–q
positive rho cannot be confirmed as ligation-driven by the raw reads; its high-contact q–q
arm pair in the haploid data is a different pair (`chrX_q–chrY_q`) that is absent from the
published matrix.

### 3.6 Restriction-site distance and the 1 kb cutoff

`tables/cutdist_thresholds.tsv` and `tables/orientation_calibration.tsv`: the 120-bp unit
has 0 GATC; median GATC spacing in the PHR extended sequences is 328 bp (mean 2,331 bp, 90th
percentile 1,876 bp, 20% >1 kb). In real contacts, 4.04% of all contacts, 14.1% of
not-both-satellite contacts and 17.9–25.5% of bin50keep contacts have a sum of distances to
the next GATC ≤1 kb. Among `certain` contacts, 67/2,712 are within 1 kb and not both
satellite; 35/67 (52.2%) have the ligation-like same direction, matching the 50% expectation;
`mousetrue72` simulated true contacts have 48.9% same strand among both-on-satellite,
50.9% same direction among certain within-1kb non-satellite, and 48.8% among all such
contacts. The 1 kb cutoff is therefore a reasonable DpnII-fragment-scale filter (≈3× median
GATC spacing), not an arbitrary threshold; it cannot by itself create the 35/67 ligation
candidates.

---

## 4. Does the revised artifact explanation account for the association outside satellite-rich regions?

At the resolution of the available data, **yes, largely**:
1. The contact-free simulations on the haploid PHR set reproduce rho ≈0.80 without any
   inter-chromosomal contact and still 0.51–0.72 after satellite-bin masking (§1.4).
2. Outside satellite bins, the overwhelming majority of reads are opposite-direction
   (96–98% by telomere direction; 99.5–100% by repeat-unit strand where both mates are
   satellite), `bin50keep` within-1kb candidates are only 2.7–8.4% same-direction, and only
   9–37 contacts per stage are certain. The weak residual similarity–contact association in
   the non-satellite-bin subset (raw-rate rho 0.28–0.34) is carried by opposite-direction
   contacts (0.31–0.37), while the same-direction subset is consistent with zero
   (−0.12 to +0.12, small n).
3. The published 0.80 after masking is additionally inflated by pair-type composition and
   single-bin denominators (§1.3); within pair types it is 0.45–0.55.

Caveats: the direct contact-free simulation exists on the haploid 27-PHR set, not on the
published 49-PHR sat050 matrix; the q–q subset has different arm universes in the two
systems; the haploid satmask bed lacks `chrX_PATERNAL`/`chrY_PATERNAL` (sensitivity excluding
the X arms leaves the conclusion unchanged); and the `mousetrue72` true-contact simulation
is not a restriction-fragment library simulation (it places reads at random positions), so
it calibrates strand direction but not absolute GATC-proximity rates.

---

## 5. Deliverable table index

- `tables/mouse_stage_reconciliation.tsv` — **main stage-level reconciliation** (published variants, haploid real/contact-free, orientation diagnostics, masked-bin subsets).
- `tables/mantel_reproduction.tsv` — all 256 Mantel reproductions vs `mantel_all_summary.tsv`.
- `tables/mantel_unmasked_on_satpairs.tsv` — 318-pair unmasked vs sat050.
- `tables/mantel_arm_permutation.tsv` — arm- and pair-permuted p-values (all variants).
- `tables/satmask_leverage.tsv` — pair-type/bin-count/leave-one-arm-out leverage.
- `tables/satmask_bincheck.tsv` — independent recomputation of masked bin counts.
- `tables/haploid_null_mantel.tsv` — haploid real, masked and contact-free simulations.
- `tables/haploid_phr_satellite.tsv` — satellite fraction of the 27 haploid PHRs.
- `tables/orientation_by_map.tsv`, `tables/orientation_stage_kind.tsv`, `tables/orientation_check_s.tsv`, `tables/orientation_check_kind.tsv`, `tables/orientation_confidence_summary.tsv`, `tables/stage_totals.tsv`, `tables/cutdist_thresholds.tsv`, `tables/mapq_orientation.tsv`, `tables/orientation_calibration.tsv`.
- `tables/armpair_orientation.tsv`, `tables/raw_subset_mantel.tsv`, `tables/qq_subset.tsv`, `tables/qq_raw_mantel.tsv`.
- `tables/copies_overlap.tsv`, `tables/library_runs.tsv`, `tables/mapq_mantel.tsv`, `tables/strain_check.tsv`, `tables/library_facts.tsv`.

Scripts: `scripts/explore_arms.py`, `classify_mouse_map.py`, `run_classify_all.sh`,
`reproduce_mantel.py`, `build_orientation_tables.py`, `build_arm_reconciliation.py`,
`haploid_null_mantel.py`, `mouse_copies_overlap.py`, `verify_satmask_bins.py`,
`build_library_tables.py`, `build_calibration.py`. Commands: `commands.log`.

---

**What is established**

- The four-stage arm-level Mantel numbers and all satellite-masking variants reproduce
  exactly (256/256 rho rows; 318-pair comparison exact; arm-permutation p exactly for 56
  rows), and the 20 kb sat050 bin mask is independently verified against the RepeatMasker
  intervals (9,692 rows; `bins_a_sat`/`bins_b_sat` exact; `hic_bins` exact where cooler
  balancing adds no extra NaN bins).
- The orientation reproduction is exact: 6,272,911 contacts; 5,045,957 both on minor
  satellite (80.44%); 5,428 same repeat-unit strand → 99.892% opposite; 2,712 certain
  contacts; 67 within-1kb not-both-satellite certain; 35 same-direction among them.
- Almost all PHR–PHR contacts have both-mate minimum MAPQ 0–1 (97.0–98.9%); MAPQ≥20 leaves
  0–9 contacts per run (3–13 per stage) and an unstable rho.
- Outside satellite-rich bins and among non-satellite contacts, contacts remain 96–99%
  opposite-direction; the ligation-like same-direction subset is tiny and concentrated in
  the 2,712 certain contacts (of which only 178 are outside satellite). Genuine ligation-like
  pairs are too few for an arm-level test.
- Contact-free simulations on the haploid PHR set reproduce the ~0.80 arm-level correlation
  and retain 0.51–0.72 after satellite-bin masking.
- The published sat050_orig 0.80 is inflated by pp composition and single-bin denominators:
  within pair types 0.45–0.55; ≥2 bins 0.675; ≥5 bins 0.537; haploid real unmasked is
  already 0.79–0.805.

**What is uncertain**

- Whether the residual weak association in the non-satellite `bin50keep` subset contains a
  genuine biological component: the contacts are overwhelmingly opposite-direction and
  ambiguous, but we cannot exclude a small genuine signal hidden among them; the certain
  subset is far too small to test.
- The exact published 49-PHR satmask result has no directly matched contact-free simulation
  on that same PHR set; the haploid contact-free simulation is the closest available.
- The q–q “nearly satellite-free” published subset cannot be directly mapped to the haploid
  read subsets (chr17_q vs chrY_q; chrX_q–chrY_q dominates raw q–q contacts) and has only
  4/21 similarity>0 pairs.
- The strain check is consistent with B6 on autosomes but the exact mouse strain/F1 status
  cannot be proven from the deposited metadata; the 13.5–21% CAST-share headline is due to
  `chrX_MATERNAL` being the only X in the diploid index.
- The enzyme motif GATC is strongly supported by read-end enrichment and the absence of
  GATC in the minor-satellite unit, but the enzyme identity comes from the source protocol,
  not from deposited metadata.
- `mousetrue72` is a random-position strand model, not a DpnII fragment library, so it does
  not calibrate absolute cut-site distances.

**What would distinguish**

1. A contact-free simulation on the **exact published 49-PHR diploid matrix** (same PHRs,
   same cooler balancing, same masking thresholds) — decisive for whether the 0.80 masked
   value itself is reproduced without contacts.
2. Stage-resolved mouse data with **unique non-satellite anchors** or haplotype-resolved
   B6×CAST genotypes (e.g. long-read Pore-C/HiFi/ONT phasing, or single-molecule optical
   mapping) that measure proximity between the q-arm ends and non-satellite p-arm sequence
   without satellite multi-mapping.
3. A much larger set of high-confidence (`extra_edits ≥3`, `own ≤10`) non-satellite
   contacts, and/or an assay that preserves ligation junctions (GATC-spanning reads) so that
   same-direction ligations can be counted at arm-pair resolution with adequate depth.
4. Direct library metadata (enzyme, strain, fragment size) and an independent test of
   whether `chrX_MATERNAL` / missing `chrX_PATERNAL` or the `chr17_q`/`chrY_q` arm mismatch
   affects the arm-level conclusions.
