# Lane C — Calibration of artifact and genuine-contact models

Date: 2026-12-31. Scope: Lane C of the PHR contact reconciliation (read `reconciliation/AGENDA.md`,
`LEDGER.md`, `briefs/COMMON.md`, `briefs/lane_C.md`). No git commands were run; no files outside
`reconciliation/lanes/C/` were modified. All derived tables are in `tables/`, scripts in `scripts/`,
commands in `commands.log`; input md5s in `tables/inputs_manifest.tsv`.

## 0. Bottom line

1. **`real` vs `real_def` is resolved.** `step2/HG002.real_def` and `step2/CHM13.real_def` are the valid
   default-balance, 100-kb-flank controls: their arm-level Mantel rho (0.524258 HG002, 0.532968 CHM13),
   haplotype-level global-test mantel (0.5224516 / 0.5251942) and within-haplotype mean
   (0.1076341 / 0.0875806) are identical to the published flank matrices
   (`upstream/flank_{HG002,CHM13}_50000`). `step2/*.real` is the discarded first attempt
   (`--mad-max 0`, no `--flanking-kb 100`, i.e. the 500-kb PHR-window definition): arm-level Mantel
   0.771479 / 0.760214, global 0.766765 / 0.738231, chr1p homolog element 0.1735 (vs 1.0 in the flank
   matrix), higher matrix correlation with the published PHR matrix than with the flank matrix. No
   claim in the flank bridge depends on `*.real`; the contact-free `step2` seed matrices are comparable
   to `real_def`, not to `real`. (`tables/real_vs_realdef_matrices.tsv`,
   `tables/gate_mantel_recomputed.tsv`.)
2. **The contact-free simulations reproduce the original published-bin correlation because those bins
   contain PHR sequence**, not because they reproduce clean-flank contacts. Recomputing from the real
   pairs reproduces the published-bin side shares exactly (CHM13 73.79% and HG002 37.66% of weight on
   PHR-side pairs) and the Mantel rho of the exact 100-kb window (0.2016 / 0.3415 all arms; 0.1005 /
   0.1599 clean arms); PHR-side pairs alone give 0.5649 / 0.5200. Contact-free seeds 301–303 give
   0.500–0.514 (HG002) / 0.517–0.544 (CHM13) on the published bins but only 0.13–0.18 / 0.13–0.16 on the
   exact 100-kb all-arm window. (`tables/published_bin_sim_mantel.tsv`,
   `tables/published_bins_decomposition.tsv`.)
3. **The contact-free simulation is not a calibrated explanation of the clean flanks.** It reproduces
   Hi-C read lengths, error rates, base-composition/repeat content and the total PHR-window contact
   counts reasonably, but on the exact clean-arm window it underproduces contacts by 2.5× (CHM13) and
   11.3× (HG002) raw (3.1× / 14.3× weighted), and by 6–100× in the low and third similarity classes.
   61% (CHM13) and 75% (HG002) of the real clean-arm weighted contact sits on arm pairs where the
   simulation predicts **zero** contacts, and those arm pairs themselves carry the full similarity
   correlation (Spearman 0.103 / 0.161). Per-end flank cis depth is calibrated (real/sim median 0.92 /
   0.84 across clean arms), so depth does not explain the deficit. (`tables/class_counts_real_vs_sim.tsv`,
   `tables/cleanarm_structure.tsv`, `tables/flank_vs_phr_cis_depth.tsv`.)
4. **The clean-flank "HG002 excess" is weaker than the reply letter states.** Matching the real pair
   count by thinning, the simulation lies inside the real thinning distribution in both genomes:
   CHM13 mean sim rho 0.091 ± 0.024 vs real-thinned 0.076 (per-seed 500-draw SD ≈0.030; mean share of
   draws ≤ sim 0.65); HG002 0.064 ± 0.031 vs 0.087 (per-draw SD ≈0.038; share 0.33). The HG002
   difference is −0.023, about 0.6 of the per-draw thinning SD, with 9/13 seeds below the thinned real
   mean, not the sharp excess implied by
   comparing pooled-sim 0.119 on 1,652 pairs with real 0.160 on 1,435 pairs. On the all-arm exact
   window the gap is large and clear in HG002 (sim 0.138–0.161 vs real-thinned 0.335 ± 0.009, 0/500
   draws ≤ sim), but small in CHM13. (`tables/thin13_comparison.tsv`, `tables/thinning_recheck.tsv`,
   `tables/headline_summary.tsv`.)
5. **The planted-contact table reproduces exactly, but its calibration does not transfer directly to
   the flank data.** The recomputed margin table matches `step4b_margin_other.tsv` to all printed digits
   (accuracy at margin 2–9 is 1.0 or 0.9995–1.0; margin 1 accuracy 0.989–0.9997). However (i) the
   stored denominator is only the searched subset (own edits ≤10 **and** pre-join extra edits ≥3 with
   `other_a/b` present), which drops 24–28% of the true contacts with own edits ≤10 from the loss
   denominator; the loss at margin 1 rises, e.g. for Hi-C HG002 from 44.6% to 58.2% if unsearched true
   contacts are counted; (ii) `NA_other` mixes contacts with own edits >10 and low-extra-edit contacts
   never searched; (iii) the planted contacts are PHR-placed (true contacts are hard to place: margin 3
   retains only 14–16% of Hi-C, 13.5% Pore-C, 31.5% CiFi true contacts), whereas real clean-flank
   contacts are much easier to place: margin 3 retains 61.1% (HG002) and 46.0% (CHM13) of real clean-arm
   weighted exact pairs; (iv) CiFi's table is computed on only a 25,000-contact random subset of 106,376
   contacts. (`tables/planted_denominators.tsv`, `tables/planted_recomputed.tsv`,
   `tables/planted_vs_stored.tsv`, `tables/margin_transfer.tsv`.)

## 1. What was recomputed, and how

* Independent reimplementations: `scripts/01_real_exact_series.py` (real exact-window series),
  `scripts/02_sim_exact.py` (per-seed exact-window Mantel/MAPQ/truth), `scripts/09_published_bins_decomposition.py`
  (mate-class decomposition), `scripts/06_planted_contacts.py` (planted truth/margin table).
* Inputs: `reconciliation/../data/hprcv2.1Mb.subtelo.arm_dist_matrix.final33.tsv`;
  `flank_bridge/data_fb/{HG002,CHM13}.windows.tsv`, `*_50000_bins.tsv.gz`, `armsets_phrflank.tsv`;
  `flank_bridge/step3/pairs_flank_*.v3.tsv.gz`; `realdist/neighbours/*.{reads,places}.tsv.gz`;
  `flank_bridge/step2b/*/sim.allValidPairs`; `flank_bridge/step2/*/stats_50000/*_contact_matrix.tsv`;
  `realdist/contact_reads/*`; `realdist/genome_split/*.wgh.tsv`; `certain/review/inter/wgh/*.wgh.tsv`;
  `hprc_repeatmasker/*.bed.gz`; real mcool and `step2b/*/sim.mcool` at 5 kb (cooler).
* We did **not** re-run HiC-Pro/bowtie2 alignment of the simulated FASTQ (the FASTQ/work directories are
  deleted); we verified the simulation outputs dug out of `sim.allValidPairs`, `eval.reads.tsv`,
  `sim.mcool` and the check tables against the real data.

## 2. `real` vs `real_def`

`tables/real_vs_realdef_matrices.tsv` and `tables/gate_mantel_recomputed.tsv`:

| key | Mantel (arm) | global mantel | within-mean | rho vs flank | rho vs PHR | chr1p homolog |
|---|---:|---:|---:|---:|---:|---:|
| HG002 `real_def` | 0.524258 | 0.522452 | 0.107634 | 1.000 | 0.566 | 1.000 |
| HG002 `real` | 0.771479 | 0.766765 | 0.059453 | 0.636 | 0.654 | 0.173 |
| HG002 upstream flank | 0.524258 | 0.522452 | 0.107634 | 1.000 | 0.566 | 1.000 |
| HG002 upstream PHR | 0.655415 | 0.655235 | 0.058296 | 0.566 | 1.000 | 0.263 |
| CHM13 `real_def` | 0.532968 | 0.525194 | 0.087581 | 1.000 | 0.598 | — |
| CHM13 `real` | 0.760214 | 0.738231 | 0.206680 | 0.603 | 0.688 | — |
| CHM13 upstream flank | 0.532968 | 0.525194 | 0.087581 | 1.000 | 0.598 | — |
| CHM13 upstream PHR | 0.673468 | 0.655317 | 0.159445 | 0.598 | 1.000 | — |

The stored `splice.txt` is identical for `.real` and `.real_def` (same splice); `weights.txt` differs
only by 2,000 more weighted bins in `.real` (`--mad-max 0`), and `analyze_hic_communities.py` defaults to
the 500-kb PHR window unless `--flanking-kb 100` is given. Recomputing the gate from the upstream flank
matrices gives HG002 50/20/10 kb = 0.524258 / 0.447038 / 0.382884 and CHM13 0.532968 / 0.443365 /
0.318689, exactly as in `series2`/gate. **Conclusion:** use `real_def` as the published-bin control;
`step2_mantel_inter.tsv` rows labelled `*.real` are the wrong window and should not be compared to the
contact-free seeds.

## 3. Published-bin signal decomposition (why contact-free 0.52 happens)

`tables/published_bins_decomposition.tsv` recomputes, from the real pairs and fixed balance weights,
the mate classes of `side_shares.tsv` (identical to printed precision):

| genome | in+in | in+PHR | PHR+PHR | in+far | PHR+far | far+far | PHR-side total | total weight |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| CHM13 | 13.348% | 35.638% | 33.759% | 9.699% | 4.397% | 3.159% | 73.794% | 1.1909 |
| HG002 | 35.152% | 18.124% | 17.827% | 20.028% | 1.710% | 7.160% | 37.661% | 3.8000 |

Mantel rho of subsets (all arms, 50 kb): published bins all 0.5330 / 0.5243; exact-window in+in
0.2016 / 0.3415; any PHR-side mate 0.5649 / 0.5200; PHR+PHR 0.4481 / 0.4020; PHR+in 0.5255 / 0.5023;
far+in 0.1197 / 0.2748; far+far 0.0721 / 0.1714. The original 0.52–0.53 is therefore the PHR-side
component; the exact-window value is much lower and the contact-free seeds reproduce the published-bin
number (0.500–0.514 HG002, 0.517–0.544 CHM13) by generating contacts in the PHR-rich part of the bins.
The contact-free published-bin matrices also match the real_def global within-mean (HG002 seeds
0.1068/0.1063/0.1066 vs 0.10763; CHM13 0.0917/0.0875/0.0871 vs 0.08758), confirming the depth splice is
well calibrated for that universe.

## 4. Do the contact-free simulations reproduce the real data?

### 4.1 Read/contact-level sequencing properties

Hi-C (`tables/hic_read_calibration.tsv`, `tables/hic_contact_calibration.tsv`,
`tables/hic_extra_edits_distribution.tsv`, `tables/contact_check_summary.tsv`):

* Hi-C monomer tables (contact_reads, PHR): lengths 150 exactly for CHM13; mean 245.2 real vs 247.6 sim
  for HG002 (median 251 both in `step7`). Zero-edit share 57.25% vs 59.99% (CHM13), 49.76% vs 50.92%
  (HG002); mean edits 2.03 vs 1.81 / 2.97 vs 3.28; edits per aligned base 0.0155 vs 0.0137 / 0.0169 vs
  0.0177. GC 46.2% vs 44.4% (CHM13), 45.8% vs 44.7% (HG002). RepeatMasker overlap of the aligned span
  62.7% vs 64.7% (CHM13), 92.4% vs 92.5% (HG002); satellite overlap 8.9% vs 8.7% and 24.5% vs 23.3%.
  Base qualities and mismatch positions come from real-read profiles by construction (profile files
  `profiles/*_hic_whole.tsv.gz`), so they are matched by input, not independently validated from the
  deleted FASTQs.
* Contact-level check tables: the real excess of multi-edit contacts is reproduced qualitatively and
  quantified: `extra_edits ≥ 3` is 0.854% real vs 0.064% sim (Hi-C HG002), 0.445% vs 0.0049% (CHM13),
  3.519% vs 0.950% (Pore-C), 3.242% vs 0.055% (CiFi); `one_end` a whole chromosome (real) 1.075%,
  0.611%, 2.707%, 3.248%; in the simulations `one_end` is always an end (0 whole-chromosome) because
  simulations contain no trans contacts. Own-edit ≤10 shares are 85.2%/81.2% (HG002),
  90.1%/91.2% (CHM13), 73.7%/57.0% (Pore-C), 90.3%/93.8% (CiFi). MAPQ≥2 contact shares: Hi-C HG002
  0.865%/0.718%, CHM13 1.262%/0.646%.

Pore-C/CiFi (`tables/porec_cifi_monomer_calibration.tsv`, `tables/porec_psim121_122_combined.tsv`):

* Pore-C real PHR recomputation (628,402 monomers) matches `point3_diag`: median length 218 (upper
  median; numpy median 217), mean edits 5.736, edits/aligned 0.02016, zero/one/two/3+ =
  39.07/12.04/8.46/40.43%. Original psim121+122 gives 686,027 monomers, 28.18/18.73/13.02/40.07%,
  mean edits 4.271 (not a calibrated edit null). The improved psim121g gets 38.75/13.16/8.93/39.16%
  (zero/one/two/3+), but its mean edits are 4.675 vs real 5.736 (19% low), edits/aligned 0.0141 vs
  0.0202 (30% low), PHR monomer mean length 344 vs real 297 (16% high; median 233 vs 218), and CATG
  sites per PHR monomer 0.769 vs real 0.938 (per bp 29% lower). Thus psim121g matches the quartile
  percentages but not the edit-tail intensity or restriction-site/length composition; "the null is
  close" is only true for the binned edit percentages.
* CiFi real PHR (98,000 monomers): 73.96% zero, median 501, mean 690, GATC/monomer 0.976; simulated
  control monomer tables available on disk are close in zero-edit and GATC (73.4–74.2%, 0.977; median
  493–520), and the `simfix.check.tsv` contact-level stats match `step7` (median aligned length 462
  both, zero-edit contact monomers 71.22% real vs 68.02% sim). Note `ctl/cifi.*` monomer table is not
  the exact 235,301-monomer `simfix` table used in `step7`; we verified real + check-table values and
  flag the missing exact simfix monomer table.
* Restriction fragments: Hi-C-Pro configs have empty `GENOME_FRAGMENT`/`LIGATION_SITE` fields; the Hi-C
  simulation draws mate distances from `realdist/dist_*.inner.tsv` (real pair distances) and reads from
  a uniform position over the PHR+flank domain. This matches length/error profiles but not the real
  positional/coverage structure. Pore-C/CiFi simulations do digest reference fragments (CATG/GATC) and
  draw monomer lengths from real monomer length classes; the Pore-C CATG density and length mismatch
  above shows this is not fully calibrated.

### 4.2 Alternative placements

Real check tables have `extra_edits` and `one_end`; the real `places.tsv.gz` tables have `other_a/b` for
reads in the re-aligned neighbour table. For simulations, no `other_a/b`/margin table exists for the
flank reads (only the PHR check tables with `extra_edits/one_end`), and the simulation check tables show
97.2–98.6% of contacts with `extra_edits=0` vs real 97.0–97.1% — i.e. the contact-free simulations
almost never produce a contact that no single chromosome explains, as expected for a null without trans
contacts, and the alternative-placement distribution of simulated flank reads is not directly measured.
Real PHR `extra_edits ≥3` contacts are 13–100× more frequent in real than sim (table above); this is the
main real-vs-sim mismatch in the check tables and is consistent with real trans contacts (or unmodeled
artifacts).

### 4.3 Absolute contact counts by arm pair and similarity class

Exact 100-kb window (50 kb, fixed real weights; `tables/headline_summary.tsv`,
`tables/class_counts_real_vs_sim.tsv`, `tables/armpair_real_vs_sim.tsv`):

| genome / arm set | real raw pairs | sim raw mean | ratio | real weighted | sim weighted | ratio |
|---|---:|---:|---:|---:|---:|---:|
| CHM13 all arms | 2,416 | 700.7 | 3.45× | 7.95e-7 | 2.31e-7 | 3.43× |
| CHM13 clean arms | 516 | 200.3 | 2.58× | 4.55e-7 | 1.48e-7 | 3.08× |
| HG002 all arms | 10,064 | 8,662.5 | 1.16× | 2.90e-6 | 2.77e-6 | 1.05× |
| HG002 clean arms | 1,442 | 127.7 | 11.29× | 2.63e-7 | 1.84e-8 | 14.31× |

Similarity-class raw counts (low / third / top, class cuts from the simulation pairs as in
`fb_exact_more.py`): HG002 all arms 441 / 511 / 9,112 real vs 13.3 / 12.6 / 8,636.6 sim (33× / 41× /
1.06×; weighted 34× / 43× / 0.98×); CHM13 all arms 137 / 118 / 2,161 vs 14.8 / 18.6 / 667.3 (9.3× /
6.3× / 3.2×); CHM13 clean 169 / 81 / 266 vs 25.9 / 7.5 / 166.9 (6.5× / 10.9× / 1.6×); HG002 clean
630 / 380 / 432 vs 17.9 / 4.5 / 105.2 (35× / 84× / 4.1×). The simulation matches the top class only
in HG002 all arms; in every other class/set real exceeds it, and in low/third classes it is off by an
order of magnitude or more. In clean arms 60.6% (CHM13) / 74.9% (HG002) of the real weighted contact
(and 47.1% / 27.4% of raw pairs) lies on arm pairs where the simulation predicts zero contacts across
all 13 seeds (`tables/cleanarm_structure.tsv`).

### 4.4 Depth calibration in the flanks

`tables/flank_vs_phr_cis_depth.tsv` (real mcool vs seed 301–303 mean sim, 5 kb raw cis contacts):
clean-arm flank real/sim cis depth median 0.917 (IQR 0.80–1.01) CHM13 and 0.837 (IQR 0.80–0.91) HG002;
PHR-window median 0.914 / 0.891. The simulation is therefore slightly *deeper* in the flanks than real
and its clean-arm cross-arm deficit is not a flank-depth calibration artifact. In the PHR windows
(`tables/phr_calibration_summary.tsv`, recomputed from `calib_real.pairs.tsv`) sim artefact totals are
324,788 vs observed 339,897 (HG002; E_lo/E_hi 354,559/390,414) and 124,980 vs 209,925 (CHM13;
196,028/287,166) — depth-scaled expected bounds cover observed, but the raw CHM13 simulation artefact is
only 60% of observed (E_hi/O 1.37). The `calib_real` residual correlation after subtracting E_hi is
negative (`rho_jaccard_excess_hi` −0.38 HG002, −0.22 CHM13), i.e. in PHR windows the artifact model
over-subtracts the similarity association.

### 4.5 Filter response: MAPQ and edit margins

`tables/mapq_response_real_vs_sim.tsv` (exact window; real weighted pairs vs mean sim weighted pairs):

| set | threshold | real pairs | sim pairs | real rho | sim rho (mean±sd) |
|---|---:|---:|---:|---:|---:|
| CHM13 clean | all | 489 | 199.0 | 0.1005 | 0.0909±0.0236 |
| CHM13 clean | MAPQ≥2 | 283 | 10.9 | 0.0994 | 0.0389±0.0556 |
| CHM13 clean | MAPQ≥3 | 239 | 5.54 | 0.1160 | 0.0354±0.0416 |
| HG002 clean | all | 1,435 | 127.1 | 0.1599 | 0.0644±0.0310 |
| HG002 clean | MAPQ≥1 | 737 | 60.5 | 0.0558 | 0.0545±0.0337 |
| HG002 clean | MAPQ≥2 | 26 | 3.69 | 0.0308 | 0.0261±0.0336 |
| CHM13 all | MAPQ≥2 | 397 | 33.9 | 0.2116 | 0.1012±0.0368 |
| HG002 all | MAPQ≥2 | 297 | 220.4 | 0.0727 | 0.1461±0.0127 |

The CHM13 clean-arm filter response is qualitatively wrong: real keeps 58% of weighted pairs at MAPQ≥2
and its rho stays ~0.10–0.12, while the simulation keeps only 5.5% (10.9 pairs/seed) and its rho falls
to 0.039. In HG002 clean arms the *fractions* surviving MAPQ thresholds match (51% vs 48% at ≥1; 1.8%
vs 2.9% at ≥2), and the rho values at ≥1 (0.056 vs 0.054) and ≥2 (0.031 vs 0.026) are similar, but
real counts are ~7–12× above sim at every threshold. In HG002 all arms, high-MAPQ simulations retain a
stronger similarity correlation (0.146) than real (0.073) — the opposite direction from CHM13. Thus the
simulation's MAPQ behaviour is not a uniform match to real.

For edit margins, a complete simulated flank margin distribution is missing (`other_a/b` not computed
for simulated flank reads). The real ladder was independently reproduced to match `series2_*_a3.tsv`
exactly (clean arms: CHM13 489 weight → MAPQ≥2 283 → edits≤10 431 → nooverlap/nocopies 423 →
margin 1/2/3/9 = 240/229/225/185, rho 0.103/0.099/0.110/0.113; HG002 1435 → 26 → 1159 → 1143 →
940/903/877/749, rho 0.136/0.142/0.143/0.115; all-arms values in `tables/real_exact_series_50k.tsv`).
On the real clean arms the margin filter removes 39% (HG002) / 54% (CHM13) of weighted pairs but leaves
rho roughly unchanged; in the simulation check tables the margin distribution of artifacts cannot be
formed. MAPQ is the only filter whose response can be compared directly in both real and simulated exact
windows.

## 5. Clean-flank signal and thinning

* `tables/real_exact_series_50k.tsv` reproduces every clean-arm row of `series2_*_a3.tsv` (0
  mismatches in `pairs_step`, `pairs_weight`, `rho`, `n_empty_pairs`); all-arm rows reproduce
  `exact3_*_real.tsv` (2,385/489 weight and rho 0.2016/0.1005 CHM13; 10,050/1,435 and 0.3415/0.1599
  HG002).
* Clean-arm partial-PHR arm `chr5_q` (15% PHR in both genomes) is not driving the signal: excluding it
  gives CHM13 real rho 0.1000 (vs 0.1005), HG002 0.1886 (vs 0.1599). Leave-one-arm-out ranges CHM13
  0.0731–0.1340, HG002 0.1321–0.1964 (`tables/cleanarm_sensitivity.tsv`).
* Our independent 500-draw thinning of the real clean-arm exact pairs reproduces `thin13_*.tsv` within
  Monte-Carlo error (`tables/thinning_recheck.tsv`). The per-seed comparison
  (`tables/thin13_comparison.tsv`): CHM13 sim mean 0.0909±0.0236 vs real-thinned mean 0.0760 (SD across
  seeds 0.0023; per-draw 500-draw SD ≈0.030; mean difference +0.015; mean share of draws ≤ sim 0.649;
  range 0.186–0.968; 4/13 seeds sim below real-thinned mean); HG002 sim 0.0644±0.0310 vs 0.0875 (SD
  across seeds 0.0024; per-draw SD ≈0.038; difference −0.023; mean share 0.332; range 0.012–0.676;
  9/13 seeds below). In both genomes the simulation is *inside* the matched-count thinning
  distribution; the HG002 difference is ~0.6 thinning SD, not a clear excess.
* Pooled simulation rho (0.113 CHM13, 0.119 HG002, matching `pool13_*`) uses 13× more pair observations
  than one real map and is not comparable to the real full rho (0.1005/0.1599) without matching n.
* For the all-arm exact window, stored `step2c_thinning.tsv` compares sim 0.130–0.148 (CHM13) / 0.138–
  0.161 (HG002) with real-thinned 0.142±0.028 / 0.335±0.009: CHM13 inside, HG002 far below (0% of
  draws ≤ sim). So the clear HG002 contact-free failure is at the all-arm exact window, not clean arms.
* Scaling the mean simulated arm-pair matrix by α = real total / sim total and subtracting it leaves
  residual Mantel rho (weighted; arm-bootstrap CI; arm-permutation p; `tables/artifact_residual_mantel.tsv`,
  `tables/residual_permutation.tsv`): CHM13 all 0.085 [−0.050, 0.212], p=0.048, α=3.43; CHM13 clean
  0.015 [−0.115, 0.133], p=0.40, α=3.08; HG002 all 0.265 [0.110, 0.402], p<1e-4, α=1.05; HG002 clean
  0.087 [−0.066, 0.230], p=0.11, α=14.31. Raw-count residuals give the same pattern (Spearman 0.069,
  0.022, 0.298, 0.108; `tables/simple_mixture_models.tsv`).
* The clean-arm residual is not a clean "genuine" signal: the artifact model predicts zero contacts on
  61%/75% of the real clean-arm weight, and those real contacts carry the full similarity correlation
  (rho 0.103 CHM13 / 0.161 HG002). Conversely, subtracting α×sim can drive the overall clean-arm rho to
  zero in CHM13 only by over-subtracting the few arm pairs the simulation does predict (negative residual
  on the high-similarity sim-positive pairs, positive diffuse residual elsewhere). Thus the artifact
  model and a similarity-driven genuine signal are not separated by the current comparison; the data
  reject the artifact model as a *complete* description (counts and classes) but do not establish the
  residual as genuine.

## 6. Planted-contact simulation

Denominator accounting (`tables/planted_denominators.tsv`, from the simulation read indices/truth files
and the genome_split check tables):

| set | total sim reads | planted trans | background cis | contact table | own edits ≤10 | searched C universe (true/false) | not searched |
|---|---:|---:|---:|---:|---:|---:|---:|
| Hi-C HG002 (`hictrue36`) | 43,098 | 42,885 | 213 | 34,389 | 28,933 | 15,832 (8,126/7,706) | 18,557 |
| Hi-C CHM13 (`chm13true36`) | 27,624 | 27,520 | 104 | 23,289 | 21,355 | 13,246 (7,671/5,575) | 10,043 |
| Pore-C (`ptrue127`) | 43,098 | 42,885 | 213 | 24,643 | 15,720 | 8,554 (4,270/4,284) | 16,089 |
| CiFi (`true116`) | 114,573 | 114,360 | 213 | 25,000* | 23,786 | 19,509 (13,442/6,067) | 5,491 |

\*CiFi genome-check table is a fixed-seed random subset of 25,000 contacts (SUBSET=25000) from the
106,376-contact pre-subset check table; all other sets use all contacts. Planted totals are confirmed by
the read-name indices (`max s` = 43,097, 27,623, 43,097, 114,572) and by the truth-file row counts.

The `not searched` column splits into own edits >10 (5,456 / 1,934 / 8,923 / 1,214) and own edits ≤10
contacts with pre-join extra edits <3 (13,101 / 8,109 / 7,166 / 4,277). The stored `NA_other` column
(18,557 / 10,043 / 16,089 / 5,491) is therefore a mixture of both exclusions, not "missing alternative
placements". Within the searched C universe there are no `other_a/b = NA`; `other = 9` is a censored
"no alternative placement within 8 extra edits" (true contacts: 115/199/84/971; false contacts: 0 in
all sets).

Recomputation exactly reproduces the stored margin table (`tables/planted_vs_stored.tsv`): all
`kept_true`, `kept_false`, accuracy and lost-share values match `step4b_margin_other.tsv` within
rounding; the extra-edits-based `step4_margin.tsv` is also reproduced at margin 0 (e.g. Hi-C HG002
10,769 true / 18,164 false; CHM13 10,135/11,220; Pore-C 5,904/9,816; CiFi 15,295/8,491). False
contacts are almost all margin 0 (min(other) histogram: Hi-C HG002 7,640/7,688 at 0, 48 at 1, 0 at ≥2;
CHM13 5,538/5,575 at 0, 36 at 1, 1 at 2; Pore-C 4,262/4,279 at 0, 17 at 1; CiFi 6,057/6,060 at 0, 3 at
1), so accuracy at margin ≥2 is 1.0 (or 0.99955 CHM13). True contacts are spread over margin 0–9 (e.g.
HG002 3,613 at 0, 2,480 at 1, 865 at 2, 1,043 at 3–8, 115 at 9).

**Denominator caveat.** Stored "true" and "lost_true_share" use only the C universe (true contacts with
`other_a/b` present), excluding 24.5% of Hi-C HG002, 24.3% CHM13, 27.8% Pore-C and 12.2% CiFi own-edit≤10
true contacts. Because `other_a/b` were never computed for them, their margin-filter fate is unknown;
the stored loss is the lower bound if they would all survive and our `lost_true_share_all_ed10` column is
the upper bound if none survives (Hi-C HG002 margin 1: 44.6% stored vs 58.2% upper bound; CHM13 36.1%
vs 51.6%; Pore-C 45.8% vs 60.8%; CiFi 29.1% vs 37.7%; at margin 3: 85.7% vs 89.2%, 83.6% vs 87.6%,
86.5% vs 90.3%, 68.4% vs 72.3%).

**Transfer to the flank.** `tables/margin_transfer.tsv`: planted Hi-C true contacts retain only 55.4%
(HG002) / 63.9% (CHM13) at margin 1, 24.9% / 28.9% at margin 2, 14.3% / 16.4% at margin 3, 1.4% / 2.6%
at margin 9. Real clean-arm exact weighted pairs retain 65.5% (HG002) / 49.1% (CHM13) at margin 1,
62.9% / 46.8% at margin 2, 61.1% / 46.0% at margin 3, 52.2% / 37.8% at margin 9. Real all-arm exact
pairs behave like planted true contacts at margin 1–3 (13.1% CHM13, 9.8% HG002 retained at margin 1;
9.7%/8.8% at margin 3), consistent with excluded PHR-flank arms being misplacement-dominated. The
planted true contacts are PHR-placed (highly similar alternative loci), hence much more ambiguous than
clean-flank contacts; the planted table cannot supply the flank false-positive prevalence. A 0.6%
survival of false contacts (48/7,706 at margin 1) is negligible at 50% true prevalence but would be
material at the low true prevalence implied for real PHR contacts (real PHR `extra_edits ≥3` share is
0.45–0.85% vs 0.005–0.06% in sim; if that excess is mostly true contacts, prevalence is below 1%).
The CiFi subset adds sampling uncertainty.

## 7. Model comparison: artifact-only, genuine-association, mixed

| model / evidence | CHM13 clean | HG002 clean | CHM13 all | HG002 all |
|---|---:|---:|---:|---:|
| real weighted total / mean sim | 3.08× | 14.31× | 3.43× | 1.05× |
| per-seed sim rho vs real-thinned rho | 0.091 vs 0.076 | 0.064 vs 0.087 | 0.148 vs 0.142* | 0.158 vs 0.335* |
| artifact-only weighted residual rho (p) | 0.015 (0.40) | 0.087 (0.11) | 0.085 (0.048) | 0.265 (<1e-4) |
| real weight on sim-zero arm pairs | 60.6% | 74.9% | 36.8% | 7.6% |
| rho on sim-zero real pairs | 0.103 | 0.161 | 0.179 | 0.341 |
| low/third-class real/sim raw ratio | 6.5× / 10.9× | 35× / 84× | 9.3× / 6.3× | 33× / 41× |

\*stored `step2c_thinning.tsv` all-arm comparison; sim 0.130–0.148 CHM13, 0.138–0.161 HG002.

* **Artifact-only** reproduces the original PHR-overhang published-bin Mantel and, in HG002 all arms,
  the top-similarity class count (ratio 1.06 raw, 0.98 weighted). It fails as a general explanation of
  the exact-flank data: absolute counts and low/third class counts are underpredicted by factors of
  2.5–14× in clean arms and 6–40× in low/third classes; the PHR-window depth-scaled model over-subtracts
  the similarity association. On clean-arm *correlation alone*, artifact-only is compatible in CHM13
  (residual p=0.40) and not rejected in HG002 (p=0.11), but it can cancel the global correlation only by
  over-subtracting the few predicted arm pairs while leaving 61–75% of the real weight unexplained.
* **Genuine-association-only** is not a model we can fit separately from the artifact; the real
  similarity correlation is present in the diffuse (sim-zero) component in both genomes but its magnitude
  beyond a calibrated artifact is unresolved.
* **Mixed** models cannot be estimated from these simulations because the contact-free artifact is
  missing the diffuse low/third-similarity component (likely candidates: random/chimeric trans ligations
  absent from a cis-only null; repeat/coverage or error-context mismatch in read generation; residual
  PHR-like sequence in flanks not called by the 5 Mb PHR caller). The simple Poisson mixture fit with
  exposure=end pairs is massively overdispersed (dispersion ~1e9; `tables/simple_mixture_models.tsv`)
  and is reported only as a diagnostic; its raw-residual Spearman values agree with the weighted
  residual analysis. A trustworthy mixture estimate needs arm-specific exposure/effects (Lane D) **and**
  an artifact model that reproduces low/third classes.

## 8. Quick verdict on each Lane C bullet

* **Contact-free simulations reproduce:** published-bin Mantel (0.50–0.54 vs 0.52–0.53) and depth-scaled
  PHR-window totals; Hi-C read lengths, error rates, zero-edit shares, repeat/satellite composition,
  extra_edit enrichment direction; CiFi monomer/contact properties; the PHR-window calibration.
* **Do not reproduce:** clean-flank absolute contacts (2.5× CHM13, 11× HG002 raw; 3.1×/14.3× weighted),
  low/third similarity class counts (6–100×), the CHM13 MAPQ filter response (real 283 vs sim 10.9
  pairs at MAPQ≥2; rho 0.099 vs 0.039), the exact-window all-arm HG002 correlation (sim 0.14–0.16 vs
  real-thinned 0.335), Pore-C edit-tail intensity / monomer length / CATG density (psim121g), and the
  diffuse non-similarity contact background.
* **What explains the original signal:** the PHR-side overhang bins of the published matrix (73.8%
  CHM13 / 37.7% HG002 weight; rho 0.565/0.520 alone), which contact-free misplacement reproduces; the
  exact clean-flank signal is much weaker.
* **What explains the clean-flank signal:** not established. The contact-free model cannot account for
  its absolute counts or its diffuse component; the residual similarity association after scaling is
  consistent with zero in CHM13 and marginal in HG002; the planted margin calibration does not transfer
  quantitatively.

**What is established** (from independent recomputation):
1. `real_def` is the valid published-bin flank control matching the gate exactly; `real` is the
   discarded PHR-window/`--mad-max 0` attempt (and is not used for any conclusion).
2. The original 0.52–0.53 flank Mantel is the PHR-overhang component; exact-window values are
   0.2016/0.3415 (all arms) and 0.1005/0.1599 (clean arms) at 50 kb; the side shares and subset rho
   match `side_shares.tsv` and the claim "PHR-side pairs give 0.565 alone in CHM13".
3. Contact-free Hi-C simulations reproduce the published-bin rho but not the clean-arm absolute counts
   or similarity-class distribution; they also fail the exact all-arm HG002 correlation at matched count.
4. Per-seed clean-arm sim rho is inside the real thinning distribution in both genomes; the HG002
   "excess" is small (~0.02, ~0.6 thinning SD) once pair counts are matched.
5. The planted margin table is arithmetically correct (exact match to stored values) but its `other_a/b`
   denominator is the extra_edits≥3/searched subset, `NA_other` is a mixed exclusion, `other=9` is
   censored, CiFi uses a 25k subset, and its cost does not transfer to the easier-to-place real flanks.
6. Read-level Hi-C calibration is close for lengths/errors/zero-edit share/repeat composition; Pore-C
   psim121g remains mismatched in mean edits (4.7 vs 5.7), length (344 vs 297 mean) and CATG density
   (29% lower); CiFi is close.

**What is uncertain:**
1. Whether the real clean-arm excess over the contact-free model is genuine biological proximity or one
   or more unmodeled artifacts (random trans ligation/chimeric reads, residual divergent PHR-like
   sequence, coverage/repeat-dependent mapping errors, reference bias). The artifact model is missing
   the diffuse background; a residual on top of it cannot be called genuine.
2. The magnitude/direction of the residual similarity association on clean arms: CHM13 ~0 (p=0.40),
   HG002 +0.087 (p=0.11, raw-count residual +0.108); both CIs include zero; all-arm HG002 residual is
   strong (+0.265, p<1e-4) but still could reflect an uncalibrated artifact component (e.g. the excluded
   PHR-flank arms).
3. The true flank false-positive rate and margin distribution of flank artifacts: simulated flank
   reads have no `other_a/b` margin table; after the own-edit/overlap/copy filters, real `places` has no
   entry for 0/423 weighted CHM13 and 87/1,143 weighted HG002 clean-arm pairs (the larger ex_all-to-
   ex_margin0 drops in `tables/real_exact_series_50k.tsv` include pairs removed by own edits >10 or
   overlapping mates); no calibration directly measures flank artifact margin prevalence.
4. Whether the all-arm HG002 contact excess is genuine or caused by the excluded/PHR-flank arms and
   their residual similarity; Lane A/D distance/strata and arm-effect models will bear on this.
5. Whether the Pore-C psim121g residual mismatches matter for the contact-level margin analysis (it was
   not used for the Hi-C flank calibration; Pore-C has no flank-bridge series here).

**What would distinguish** (observations that would separate the competing explanations):
1. **Measure alternative placements/margins for the simulated flank reads** (run the `contact_genome_check`
   / `other_a/b` computation on the exact-window simulated pairs, as was done for planted contacts) and
   compare real vs simulated margin distributions at the same arm pairs. If simulated artifacts also have
   margin 0 and real's sim-zero pairs have margin≥3, the diffuse component is not explained by mapping
   ambiguity; if not, it is.
2. **Add a random-trans-ligation component to the null** (draw a fraction of read pairs between random
   genomic positions across chromosomes, ideally using real chimeric-read / ligation-junction evidence)
   and re-run the exact-window clean-arm comparison. If the low/third class counts and MAPQ distribution
   match real without similarity weighting, the residual association disappears; if a residual persists
   among high-MAPQ/unique flank pairs, genuine proximity is indicated.
3. **Sequence-context-matched simulation**: re-sample reads using the real reference-position coverage
   and real mismatch contexts (haplotype-resolved mapping; include duplicated/segmental sequence absent
   from the reference) and compare clean-arm arm-pair counts and rho, especially the 60–75% of weight on
   sim-zero arm pairs and the CHM13 MAPQ≥2 set (real 283 pairs vs sim 11).
4. **Orthogonal contact evidence at clean flanks**: long-read (Pore-C/CiFi/concatenated) or
   haplotype-phased contacts restricted to the exact 100-kb clean flanks, with uniquely mapped molecules
   and a calibrated false-positive rate, to test whether the real clean-arm arm-pair excess and its
   similarity slope survive independent placement.
5. **Directly test the planted-table transfer**: plant contacts into the exact flank windows (not only
   PHRs), or compute `other_a/b` for all own-edit≤10 true contacts so loss bounds collapse; compare the
   margin distribution of real clean-arm pairs (most have min(other)≥9 in HG002, 46% in CHM13) with
   flank-planted true contacts. This will show whether the 99–100% accuracy at margin≥2 applies at the
   real flank prevalence.
6. **Stratify by distance from the PHR edge and by arm** (Lane A/D): the clean-arm signal persists at
   100–600 kb in real data (stored `m6b.tsv`), while the contact-free PHR-deep simulation has no flank
   depth continuum; a fully calibrated null at 100–600 kb with realistic repeat context is needed to
   know whether that far-flank association is genuine.
