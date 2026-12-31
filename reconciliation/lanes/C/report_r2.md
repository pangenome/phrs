> **Note (2026-12-31, operator ruling L15/L16).** This verdict was written using the per-arm-effect model as the conditional control. The operator ruled the per-arm effect not a valid control (conditioning on an arm's total contact is conditioning on the outcome under the hypothesis). Marginal (no per-arm effect) estimates are primary: six-genome flank 1.551 / 1.740 (0–100 / 100–600 kb) and four-map PHR 3.110/2.746/2.210 … 2.226/1.479/1.001. Revised verdict: association established, attribution/localization open. See REPORT.md and LEDGER L15–L16.

# Lane C — round 2: can the neutral mixture predict the observed maps?

Date: 2026-12-31. Scope: Lane C round-2 order (`reconciliation/briefs/lane_C_r2.md`), reading
`reconciliation/lanes/C/report.md` and `reconciliation/dialectician_round1.md`. All new work is
inside `reconciliation/lanes/C/`; tables are in `r2_tables/`, scripts in `scripts/r2_*.py`, temporary
replay/SAM/edit outputs in `tmp/` (large temporary files removed after use; inputs and scripts are
read-only outside the lane). No git commands were run; `submission/` and `response/` were not touched.

## 0. Bottom line

1. **The cis-only simulation cannot produce the margin-filtered clean-arm map.** We replayed the
   documented `fb_sim_exact.sbatch` step2b simulations deterministically (seeds 301–303, both
   genomes; identical read-pair counts and read names as `sim.allValidPairs`), re-mapped the
   selected exact-window clean-arm contacts with the same bowtie2 options, and searched every
   monomer against the whole genome (`genome_edits`, `k = own edits + 8`). Of 521 CHM13 and 290
   HG002 clean-arm contacts with own edits ≤ 10, **0/521 CHM13 and 2/290 HG002 (0.7%) survive
   margin ≥ 3**; 9/521 and 9/290 survive margin ≥ 1. The real clean-arm maps retain **247/447
   (55.3%) CHM13 and 884/1064 (83.1%) HG002** at margin ≥ 3. Almost every cis-only artefact contact
   is margin 0 by construction: its mate was drawn from a locus on its true chromosome, which is
   an equally good alternative placement on another chromosome for the read. The earlier failure of
   the cis-only model on absolute counts was therefore *not* evidence for similarity-dependent
   proximity; the model is structurally empty after the same filter.
2. **The missing competitor is ordinary trans ligation with no similarity preference.** A Poisson
   model with only per-genome intercepts, per-arm effects and exposure (no similarity term), fitted
   to the six-genome clean-arm 0–100 kb maps, predicts the margin-3 class totals closely in five of
   six genomes and predicts a raw-count similarity correlation *at least as large as observed* in
   every genome (e.g. CHM13 0.155 predicted vs 0.122 observed; HG002 0.229 vs 0.168). At margin ≥ 3
   the neutral model's held-out (5-fold by arm pair, same folds across genomes) class ratios are
   0.97–1.03; adding a similarity term improves held-out log-likelihood only modestly
   (ΔLL = +11.2 over 3,010 pairs at margin 3, versus +187.9 at margin 0). A stricter neutral
   background estimated only from the low-similarity half still leaves a top-class excess of
   1.12–1.64× across the six genomes (absolute 15–135 contacts). A modest similarity preference is
   therefore not excluded, but it is small after the margin filter and the global correlation is
   already explained by arm propensities.
3. **Flank-planted true contacts survive the margin filter far better than PHR-planted contacts,
   and much better than the real top-similarity clean-arm contacts.** In a new flank-planted
   simulation (600 CHM13 + 400 HG002 true contacts in clean-arm flank windows, same read profiles
   and whole-genome search), 92.5% (CHM13) and 89.8% (HG002) of correctly placed own-edit ≤ 10
   contacts survive margin ≥ 3, including 93.9% / 98.1% in the top similarity class. PHR-planted
   Hi-C true contacts retain only 10.8–12.4% of all own-edit ≤ 10 true contacts at margin ≥ 3
   (14.3–16.4% of the searched subset). Real clean-arm top-class contacts retain only 34.9%
   (CHM13) / 74.3% (HG002). The planted PHR calibration does not transfer to flanks, and the real
   margin-0 top-class excess behaves like misplacement, not like true flank ligation.
4. **Target-pair audit.** `10q–4q` (similarity 0.586) and `1p–8p` (0.252) are almost entirely
   margin 0 (102/103 and 37/37 in CHM13 places; 46/50 and 12/14 in HG002), with MAPQ almost always
   ≤ 1; the simulation predicts large margin-0 counts on them and zero margin ≥ 3. The low-similarity
   pair `12q–4p` (similarity 7.7e-6) has 5/6 (CHM13) and 13/16 (HG002) exact contacts retained at
   margin ≥ 3 (places margins 3,5,9,9,9 in CHM13; 4 and 12×9 in HG002), while the cis-only
   simulation predicts exactly zero on that pair in all 13 seeds. It is the kind of uniquely placed
   ordinary-trans contact the cis-only null omits; in CHM13 its MAPQ is 17–39, in HG002 it is 0–1
   even though its margin is 9 (repeat context without a similar PHR arm).
5. **PHR ratio reconciliation.** The manuscript's 2.96/1.99/1.51 ratios are the joint
   `extra_edits ≥ 3` rule (`main.tsv`). Adding the per-mate own-arm uniqueness/margin rule gives
   1.76/1.22/0.97 (margin ≥ 1, `more.tsv UNIQUE=1`) and 1.61/0.97/0.67 (margin ≥ 3,
   `UNIQUE=3`). The attenuation is reproduced from the audit tables, but the two rules are not
   interchangeable: on planted Hi-C HG002 the joint rule retains 8,116 correct and 7,688 incorrect
   arm assignments (accuracy 0.514), while margin ≥ 3 retains 1,158 correct and 0 observed
   incorrect (accuracy 1.0). `inter.tsv` is an interior-only alternative-placement universe
   (giving 2.98/2.01/1.53 for `UNIQUE=1`), not a replication of `more.tsv`. Because PHR-planted
   true contacts lose 84–89% at margin ≥ 3, attenuation of the PHR ratio under margin ≥ 3 is
   expected under a positive model as well as under a neutral one; the ratio transition alone does
   not identify which.
6. **Corrections to round 1** (all in `r2_tables/report_corrections.tsv`): clean-arm simulation
   Mantel means are 0.0909 ± 0.0236 (CHM13) / 0.0644 ± 0.0310 (HG002), real-thinned 0.0760 / 0.0875;
   the raw simulation-zero shares on clean arms are 52.9% / 72.5% (the 47.1% / 27.4% were the
   simulation-positive shares; balanced-weight zero shares 60.6% / 74.9% were correct); the
   zero-whole-chromosome claim from end-only `.check` tables is unsupported (0 such values because
   the check never reports them); and the `false_*/true_*` columns in `sim_exact_series/*.tsv` do
   not vary across MAPQ rows (0/52 files/armsets vary) because they are unfiltered truth-class
   counts. Planted denominators now carry explicit pre-/post-genome-search labels; the hypothetical
   margin-1 loss bound if every unsearched own-edit ≤ 10 true contact survived is 33.6% (Hi-C HG002),
   not 44.6% (`planted_denominator_labels.tsv`).

## 1. Deterministic regeneration and whole-genome margins on simulated reads

### 1.1 Replay and remapping

`fb_sim_exact.sbatch` builds `depth.tsv` from `realdist/twin_{G}_11/calib_real.pairs.tsv` and runs
`sim_hic_null.py simulate --pairs-per-kb 60 --read-len 150/250 --profile profiles/{g}_hic_whole.tsv.gz
--seed SD --depth ... --dist realdist/dist_{G}.inner.tsv`. We copied that script into
`scripts/r2_sim_select.py` (only adding a `SEL_NAMES` filter in the write block) and replayed seeds
301, 302, 303 for CHM13 and HG002 with the same domains, extended FASTA, profile, depth and
distance inputs.

The replay reproduced the recorded simulation totals exactly: CHM13 1,076,103 read pairs per seed
(1,076,103 lines in `step2b/CHM13.301/sim.allValidPairs`), HG002 1,483,892 per seed; selected
clean-arm exact-window read names had identical counts (212/191/198 CHM13 and 126/125/136 HG002;
`sim_selected_contacts.tsv` contains 988 contacts, all `truth=false`). The selected read names were
re-mapped with the documented bowtie2 options in the HiC-Pro image
(`--very-sensitive-local -L 30 --score-min G,20,8 --local --reorder`). Read names were **not**
renamed: changing the read-name prefix changes bowtie2's tie-breaking and would break the
comparison (a trial with prefixed names put only 303/601 CHM13 contacts on the same arm pair; with
original names 591/601 CHM13 and 376/387 HG002 re-mapped to the same arm pair; the remaining 10/11
were boundary cases where the HiC-Pro 5′-end position and the bowtie2 alignment midpoint fall on
different sides of the window edge).

The own-edit ≤ 10 subset with both mates remapped to the same clean-arm exact pair gives the
simulated margin universe: **521 CHM13 contacts (1,034 unique monomer queries) and 290 HG002
contacts (580 unique queries)**. This matches the real `ex_margin0` universe construction (places
rows with own edits ≤ 10 and margin ≥ 0: 447 CHM13, 1,064 HG002).

### 1.2 Whole-genome alternatives

For every monomer we ran the same exhaustive whole-genome search used for the real `neighbours`
places tables (`genome_edits.exhaustive`; query sequence = aligned-part sequence; `k = own edits + 8`),
searching CHM13.fa.gz (3.05 Gbp) and HG002.fa.gz (5.999 Gbp, maternal+paternal merged to chromosome
base names). `other_a/b` is the minimum over chromosomes other than the monomer's own chromosome of
`max(min_edits(other chromosome) - own_edits, 0)`, default 9 when no other chromosome has a place
within own+8; `margin = min(other_a, other_b)`. This is the `neighbour_contacts.py table` /
`neighbours/places.tsv.gz` definition (another **chromosome** base, homologs merged).

Results (`r2_tables/sim_contact_margins.tsv`, `sim_margin_distribution.tsv`,
`real_vs_sim_margin.tsv`, `sim_margin_armpair.tsv`):

| genome, clean arms 0–100 kb | real places m0 | real m1 | real m2 | real m3 | real m9 | sim universe m0 | sim m1 | sim m2 | sim m3 | sim m9 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| CHM13 | 447 | 263 | 251 | 247 | 206 | 521 | 9 | 0 | 0 | 0 |
| HG002 | 1064 | 947 | 910 | 884 | 755 | 290 | 9 | 3 | 2 | 0 |

Real margin-3 retention is 55.3% / 83.1%; simulated retention is 0% / 0.7%. By similarity class
(`real_vs_sim_margin.tsv`, Lane C class cuts) the real top-class retention is 81/232 = 34.9%
(CHM13) and 225/303 = 74.3% (HG002); simulated top-class margin ≥ 3 is 0/435 and 2/249.

The reason is structural: in a cis-only simulation every cross-chromosome contact is a misplaced
read whose true locus lies on one of the two source ends' chromosome; the whole-genome search finds
that chromosome at equal or better edit distance, giving margin 0. (The 11 contacts with margin ≥ 1
are cases where the assigned arm matched the read slightly better than the true source after
profile mismatches.) **The margin ≥ 3 filter removes the cis-only artefact completely by
construction.** This is the single most important result for the neutral-mixture question.

### 1.3 Consequence for the additive cis-simulation + neutral mixture

The unfiltered additive mixture (`sim_neutral_mixture.tsv`, kept as a diagnostic) is not a valid
predictor at margin ≥ 3: the unfiltered simulation puts 166.9 of 200.3 contact pairs (83%) in the
top class in CHM13, while the real margin-3 map has only 81 of 247 top-class contacts; an additive
model cannot subtract the excess. After applying the measured whole-genome margin filter to the
simulation (`r2_tables/mixture_margin_summary.tsv`), the simulation contributes 0.0 (CHM13) and 0.7
(HG002) raw contacts per seed at margin ≥ 3. The margin-3 map is therefore a test of the **neutral
trans background alone**, not of a rescaled cis simulation. We did not fit a global rescaling of
the simulation.

## 2. Flank-planted true contacts

We generated true-contact positive controls inside the **flank** windows, not the PHRs. A copy of
`sim_hic_null.py` (`scripts/r2_flank_plant.py`) changes the `--trans` branch to draw both mates
uniformly inside the clean-arm 100 kb flank intervals (`TRANS_REGION=flank`), with the same real
read profiles and no cis background (`--pairs-per-kb 0`). We planted 600 CHM13 pairs (seed 777) and
400 HG002 pairs (seed 888) uniformly over clean-arm end pairs on different chromosomes; mapped with
the same bowtie2 options; and searched all monomer queries against the whole genome exactly as in
Section 1.

| flank-planted true contacts | CHM13 | HG002 |
|---|---:|---:|
| planted pairs | 600 | 400 |
| both mates mapped in clean exact flanks, different arm | 580 | 371 |
| of these, correctly assigned to the true arm pair | 564 (97.2%) | 304 (81.9%) |
| correct and own edits ≤ 10 | 505 (89.5% of correct; 87.1% of placed; 84.2% of planted) | 246 (80.9% of correct; 66.3% of placed; 61.5% of planted) |
| margin ≥ 1 / 2 / 3 / 9 (of correct, own ≤ 10) | 499 / 482 / 467 / 367 | 243 / 233 / 221 / 193 |
| margin ≥ 3 share | 92.5% | 89.8% |
| margin ≥ 3 share in low / third / top similarity | 91.7% / 92.8% / 93.9% | 85.6% / 90.8% / 98.1% |
| margin ≥ 3 as share of all planted pairs | 77.8% | 55.3% |

Comparison (`r2_tables/planting_calibration_transfer.tsv`):

* PHR-planted Hi-C true contacts (own edits ≤ 10) lose 84–89% at margin ≥ 3: kept true 1,158/10,769
  (10.8%) HG002 and 1,260/10,135 (12.4%) CHM13 (conditional on the searched `other_a/b` universe:
  14.3% and 16.4%).
* Real clean-arm exact places retain 247/447 (55.3%) CHM13 and 884/1064 (83.1%) HG002 at margin ≥ 3.
* Flank-planted true contacts retain 92.5% / 89.8%, and their top-class retention is 93.9% / 98.1%.

Thus (i) the planted-PHR margin calibration severely overstates the cost of margin ≥ 3 for real
flank contacts, and (ii) the real clean-arm top-class contacts, which lose 65% (CHM13) / 26% (HG002)
of their margin-0 counts by margin ≥ 3, do **not** behave like true flank contacts even between
similar arm pairs. This is consistent with the top-class margin-0 excess being mostly misplacement.
The HG002 flank planting also shows that correct-arm recovery before filtering is imperfect
(81.9%): among 371 placed contacts, 67 mapped to a wrong or same arm pair (one mate often maps to
the homolog or another similar arm, and 28 fell outside the exact flank at the boundary); the
end-to-end loss on all 400 planted pairs is larger than the conditional margin retention.

## 3. Similarity-neutral background and added similarity effect

### 3.1 Six-genome arm-pair count maps

`scripts/r2_01_armpair_counts.py` builds raw arm-pair contact counts for all six genomes from
`realdist/neighbours/{G}.places.tsv.gz` for 0–100, 100–600 and 600–1000 kb (both mates in the band)
and margins 0/1/2/3/9, for armsets 0 (all), 1 (no acrocentric p), 2 (no acrocentric p, no X/Y) and 3
(per-genome clean arms). The pair universe is the final33 distance matrix, different base
chromosomes, with X–Y homolog pairs flagged and excluded from model fits. Counts for clean arms
0–100 kb (`r2_tables/armpair_counts_summary.tsv`):

| genome | pairs | raw m0 | m1 | m3 | m9 | similarity q2 / q3 |
|---|---:|---:|---:|---:|---:|---|
| CHM13 | 486 | 447 | 263 | 247 | 206 | 0.0325 / 0.1279 |
| HG002 | 517 | 1064 | 947 | 884 | 755 | 0.0328 / 0.1353 |
| HG00658 | 517 | 2526 | 2284 | 2062 | 1695 | — |
| NA19036 | 456 | 1919 | 1797 | 1611 | 1322 | — |
| HG02148 | 517 | 2843 | 2600 | 2283 | 1802 | — |
| HG02559 | 517 | 3772 | 3367 | 2970 | 2355 | — |

CHM13 has the largest margin-0 top-class excess (232 raw top vs 81 at margin 3); HG002 loses only
303→225 in the top class. The high-sim CHM13 excess is the part that mimics the cis-only simulation.

### 3.2 Neutral model vs similarity model

`scripts/r2_02_neutral_models.py` fits Poisson log-linear models with offset
`log(n_ends_a * n_ends_b)`:
neutral = per-genome intercept + per-arm effects; similarity = neutral + `β·similarity` (or
third/top class dummies). No global rescaling of the simulation is used.

In-sample 0–100 kb clean-arm margin-3 fits (`r2_tables/neutral_model_summary.tsv`,
`neutral_model_fit.tsv`):

| genome | obs low/third/top | neutral pred | β ± SE | LR(β) | obs rho | neutral pred rho | dissimilar top pred / obs ratio |
|---|---:|---:|---:|---:|---:|---:|---:|
| CHM13 | 108 / 58 / 81 | 113 / 68 / 66 | 1.40 ± 0.43 | 9.5 | 0.122 | 0.155 | 49 vs 81 (1.64) |
| HG002 | 387 / 272 / 225 | 408 / 253 / 223 | 0.47 ± 0.24 | 3.5 | 0.168 | 0.229 | 170 vs 225 (1.32) |
| HG00658 | 904 / 599 / 559 | 908 / 602 / 552 | 0.33 ± 0.16 | 3.9 | 0.230 | 0.299 | 482 vs 559 (1.16) |
| NA19036 | 694 / 474 / 443 | 713 / 469 / 430 | 0.28 ± 0.18 | 2.4 | 0.177 | 0.231 | 353 vs 443 (1.25) |
| HG02148 | 984 / 712 / 587 | 1018 / 678 / 587 | 0.20 ± 0.15 | 1.6 | 0.201 | 0.226 | 526 vs 587 (1.12) |
| HG02559 | 1245 / 856 / 869 | 1272 / 883 / 815 | 0.52 ± 0.13 | 16.3 | 0.270 | 0.278 | 734 vs 869 (1.18) |

Key points:

* **The neutral arm-effect model predicts the class totals closely** (within 0–7% for top in five
  genomes; CHM13 top 81 observed vs 66 predicted, +23%) and **predicts a similarity rank
  correlation larger than observed** in all six genomes: arm contact propensities alone generate
  ≥ the observed similarity association in raw counts. No similarity preference is required to
  reproduce the sign and order of magnitude of the clean-arm correlation at margin 3.
* The continuous similarity term is positive in every genome but small after margin filtering
  (β 0.20–1.40; largest in CHM13). At margin 0 the CHM13 β is 4.43 ± 0.25 (LR 315) and the neutral
  model underpredicts top class (100 predicted vs 232 observed); margin ≥ 1 collapses β to
  1.70 ± 0.39 and margin ≥ 3 to 1.40 ± 0.43.
* Held-out 5-fold predictions by biological arm pair (same folds across genomes;
  `neutral_cv.tsv`): at margin 3 the neutral class ratios (obs/pred) are 0.965 low, 1.004 third,
  1.033 top; adding the linear similarity term changes held-out log-likelihood by **+11.2**
  (3,010 pairs; class dummies −9.4), and moves class ratios to 0.990/1.029/0.969. At margin 0 the
  gain is +187.9; margin 1 +21.8; margin 9 +4.2. Thus most of the similarity-term predictive value
  is in the margin-0 top-class excess that is removed by the margin filter.
* The **dissimilar fit** (neutral arm effects estimated on the low-similarity half only, then
  applied to third/top) leaves a top-class excess of 1.12–1.64× across the six genomes, i.e.
  +12% to +64% above a strictly similarity-naive background. This is the residual candidate for a
  similarity preference after the margin filter; it is modest in absolute terms (CHM13 +32
  contacts, HG002 +55) and larger in CHM13 than elsewhere.
* **Distance-band transfer** (`distance_band_transfer.tsv`): arm effects fitted on the independent
  100–600 kb band (arm-effect rank correlation with 0–100 kb = 0.76 CHM13 / 0.90 HG002) predict
  0–100 kb margin-3 class shares well (CHM13 top share 0.328 observed vs 0.276 predicted, ratio
  1.19; HG002 0.255 vs 0.270, ratio 0.94; low shares 0.437 vs 0.450 and 0.438 vs 0.447). At margin 0
  the same transfer massively underpredicts the CHM13 top share (0.519 observed vs 0.275
  predicted). So the clean-arm margin-3 class composition is compatible with arm propensities
  measured in an independent distance band; the margin-0 top excess is not.

### 3.3 Mixture summary

`r2_tables/mixture_margin_summary.tsv` places the measured margin-filtered simulation beside the
neutral trans prediction:

| genome, margin | obs total | obs low/third/top share | neutral pred low/third/top share | sim filtered total per seed | sim filtered low/third/top share |
|---|---:|---|---|---:|---|
| CHM13 m0 | 447 | 0.320 / 0.161 / 0.519 | 0.511 / 0.265 / 0.223 | 173.7 | 0.119 / 0.046 / 0.835 |
| CHM13 m3 | 247 | 0.437 / 0.235 / 0.328 | 0.456 / 0.276 / 0.267 | 0.0 | — |
| HG002 m0 | 1064 | 0.433 / 0.282 / 0.285 | 0.488 / 0.282 / 0.231 | 96.7 | 0.100 / 0.041 / 0.859 |
| HG002 m3 | 884 | 0.438 / 0.308 / 0.255 | 0.462 / 0.286 / 0.252 | 0.7 | — |

At margin 3, after the same margin filter, the cis-only simulation no longer contributes; the
neutral arm-propensity background predicts the observed class shares to within ~2–3 percentage
points (CHM13 top share +6 points observed relative to neutral; HG002 essentially exact). At
margin 0 the cis-only simulation has the wrong composition (83–86% top vs 52%/28% observed) and
still underproduces absolute contacts by 2.6× / 11×, which is why it cannot be a complete null.

## 4. Target-pair audit

`r2_tables/target_pair_audit.tsv` (raw exact-window HiC-Pro series from round 1; places exact
margin histograms; simulated 13-seed raw means and our 3-seed margin-filtered universe):

| genome | pair | similarity | real exact raw / margin3 | real weighted | sim 13-seed raw mean | sim universe 3-seed m0 / m3 | real places n: m0 / m1 / m2 / m≥3 / m9 | real places MAPQ ≤1 / ≥2 |
|---|---|---:|---:|---:|---:|---:|---|---:|
| CHM13 | chr10_q–chr4_q | 0.5862 | 121 / 0 | 6.18e-8 | 85.2 | 227 / 0 | 103: 102 / 1 / 0 / 0 / 0 | 101 / 2 |
| CHM13 | chr1_p–chr8_p | 0.2524 | 40 / 0 | 4.41e-8 | 57.8 | 151 / 0 | 37: 37 / 0 / 0 / 0 / 0 | 37 / 0 |
| CHM13 | chr12_q–chr4_p | 7.66e-6 | 6 / 5 | 6.46e-9 | 0.0 | 0 / 0 | 5: 0 / 0 / 0 / 5 / 3 | 0 / 5 |
| HG002 | chr10_q–chr4_q | 0.5862 | 70 / 4 | 8.13e-9 | 66.4 | 174 / 0 | 50: 46 / 0 / 0 / 4 / 1 | 50 / 0 |
| HG002 | chr1_p–chr8_p | 0.2524 | 18 / 1 | 3.04e-9 | 21.8 | 42 / 0 | 14: 12 / 1 / 0 / 1 / 0 | 14 / 0 |
| HG002 | chr12_q–chr4_p | 7.66e-6 | 16 / 13 | 2.77e-9 | 0.0 | 0 / 0 | 13: 0 / 0 / 0 / 13 / 12 | 13 / 0 |

* `10q–4q` and `1p–8p` carry the high-similarity misplacement structure: almost all their exact
  contacts are margin 0 and low MAPQ, the simulation predicts many margin-0 contacts on exactly
  these pairs (85/57 raw in CHM13; 66/22 in HG002), and our whole-genome filter sends their
  simulated contacts to margin 0 (0 at margin ≥ 3). The few HG002 survivors (4 and 1) are low-MAPQ
  (≤1) outliers.
* `12q–4p` has zero simulated contacts in every seed because cis-only misplacement does not
  generate ordinary trans ligations between dissimilar flanks. Its real contacts are uniquely
  placed (margin ≥ 3; in CHM13 margin 3,5,9,9,9 and MAPQ 17–39; in HG002 margin 4 and 12×9, MAPQ
  0–1), and 13/16 exact contacts survive margin 3 in HG002, 5/6 in CHM13. In HG002 the low MAPQ
  despite margin 9 shows MAPQ cannot be read as a simple ambiguity proxy when the flank is repeat-rich
  without a similar PHR partner. These are the ordinary-trans background contacts missing from the
  cis-only simulation; a neutral arm-propensity model predicts a nonzero expectation for them
  (e.g. CHM13 `12q–4p` predicted 0.62 raw at margin 3 vs 5 observed via full neutral fit —
  `neutral_target_pairs.tsv`), while the cis simulation predicts zero.

## 5. PHR ratio reconciliation

`r2_tables/phr_ratio_reconciliation.tsv` reproduces the fractions from the audit tables:

| selection rule | All | no acrocentric p | also no X/Y |
|---|---:|---:|---:|
| joint `extra_edits ≥ 3` (`main.tsv`) | 2.962 (1.651–5.313) | 1.990 (1.050–3.773) | 1.512 (0.961–2.377) |
| also each mate own-arm better, margin ≥ 1 (`more.tsv UNIQUE=1`) | 1.758 (0.970–3.189) | 1.223 (0.730–2.049) | 0.969 (0.672–1.399) |
| also each mate margin ≥ 3 (`more.tsv UNIQUE=3`) | 1.612 (0.377–6.889) | 0.965 (0.226–4.132) | 0.665 (0.176–2.509) |
| joint `extra_edits ≥ 9` (`main.tsv`) | 2.5 (1.15–5.65) | 1.9 (0.80–4.54) | 1.3 (0.64–2.54) |

`inter.tsv` uses interior-only alternative placements (only placements inside another chromosome
outside the chromosome ends; `certain/review/inter/job.sh` and `scripts/hic/contact_text_values.py`)
and gives 2.98/2.01/1.53 for `UNIQUE=1`; it is a different alternative-placement universe, not a
replication of `more.tsv`.

`r2_tables/planted_rule_contrast.tsv` shows why the rules are not interchangeable on the planted
Hi-C HG002 data: joint `extra_edits ≥ 3` retains 8,116 correct and 7,688 incorrect arm assignments
(accuracy 0.514); margin ≥ 1 retains 4,505 correct / 48 incorrect (0.989); margin ≥ 3 retains
1,158 correct / 0 observed incorrect (1.0). For CHM13: 7,671/5,575 (0.579) vs 1,260/0 (1.0). But
an incorrect arm assignment of a planted trans contact is not itself a false ligation (the
manuscript models reassignment), and we cannot equate the rules. At the same time, PHR-planted true
contacts lose 84–89% by margin ≥ 3, so the drop in the PHR ratio under margin ≥ 3 is expected even
for true contacts; the observed attenuation to 0.97/0.67 is compatible with severe information loss
under a positive model and with artifact removal under a neutral model. The flank-planted versus
PHR-planted contrast shows why the two contexts must be modelled separately; a PHR-only calibration
cannot settle the flank ratio.

## 6. Corrections to the round-1 report

All in `r2_tables/report_corrections.tsv`:

1. **Clean-arm simulation means:** 0.0909 ± 0.0236 CHM13 / 0.0644 ± 0.0310 HG002; real-thinned
   means 0.0760 / 0.0875 (`thin13_comparison.tsv`). The round-1 report quoted all-arm values
   (0.13–0.18) for clean arms. The HG002 ~0.6-SD difference is a descriptive single-draw comparison,
   not an equivalence test.
2. **Raw simulation-zero shares:** on clean arms the real raw pair share on simulation-zero pairs
   is 52.91% CHM13 / 72.54% HG002; the 47.1% / 27.4% quoted were simulation-positive shares. The
   balanced-weight shares 60.6% / 74.9% were correct.
3. **Whole-chromosome `one_end` in simulations:** `chm13sim31.check.tsv` (122,847 rows) and
   `hg002hicsim31.check.tsv` (423,340 rows) contain 0 whole-chromosome `one_end` values, but these
   are end-only check tables (`contact_read_check.py` searches the end sequences only); the category
   is unsupported by that check, not measured as zero. Real `.wgh` tables (genome+ends search) can
   report whole-chromosome `one_end`.
4. **Truth-class columns in `sim_exact_series/*.tsv`:** the `false_*`/`true_*` columns are
   accumulated outside the MAPQ loop and do not vary across MAPQ threshold rows (0/52
   files/armsets vary). They must not be read as MAPQ-filtered truth counts.
5. **Planted denominator labels:** `planted_denominator_labels.tsv` now labels total simulated,
   post-HiC-Pro contacts, own edits ≤ 10, post-genome-search extra-edits ≥ 3, the searched
   `other_a/b` C universe (`Ctrue` = 8,126 HG002 / 7,671 CHM13; `Cfalse` = 7,706 / 5,575), and
   unsearched own-edit ≤ 10 true contacts (2,643 / 2,464). The hypothetical margin-1 loss bound if
   every unsearched true contact survived is 33.6% (Hi-C HG002), 27.3% (CHM13), 33.1% (Pore-C),
   25.6% (CiFi); the stored conditional losses are 44.6%, 36.1%, 45.8%, 29.1%; worst-case all-ed10
   losses are 58.2%, 51.6%, 60.8%, 37.7%.

## Key tables (all relative to `reconciliation/lanes/C/`)

* `r2_tables/sim_selected_contacts.tsv`, `sim_remap_summary.tsv`, `sim_read_table.tsv`,
  `sim_contact_universe.tsv`, `sim_contact_margins.tsv`, `sim_margin_distribution.tsv`,
  `sim_margin_armpair.tsv`, `real_vs_sim_margin.tsv`, `mixture_margin_summary.tsv`.
* `r2_tables/flank_plant_contacts.tsv`, `flank_plant_margins.tsv`,
  `planting_calibration_transfer.tsv`.
* `r2_tables/armpair_counts_six.tsv`, `armpair_counts_summary.tsv`,
  `neutral_model_fit.tsv`, `neutral_cv.tsv`, `neutral_model_summary.tsv`,
  `neutral_target_pairs.tsv`, `distance_band_transfer.tsv`, `target_pair_audit.tsv`.
* `r2_tables/phr_ratio_reconciliation.tsv`, `planted_denominator_labels.tsv`,
  `planted_rule_contrast.tsv`, `report_corrections.tsv`.
* `r2_tables/sim_neutral_mixture.tsv` is the unfiltered additive diagnostic; it is not the
  margin-filtered mixture (see `mixture_margin_summary.tsv`).

## What this establishes

1. **The cis-only contact-free simulation is structurally empty after the whole-genome margin
   filter.** Applying the same alternative-placement filter to deterministically replayed step2b
   simulated reads leaves 0/521 CHM13 and 2/290 HG002 margin-3 contacts, versus 55%/83% of real
   clean-arm contacts. Its clean-arm contacts are almost all margin 0 because every simulated
   cross-chromosome contact has an equally good true-locus alternative on its source chromosome.
   Its absolute-count deficit at margin 0 is therefore not evidence for genuine similarity-driven
   proximity.
2. **A similarity-neutral arm-propensity background can predict the margin-filtered maps.** A
   Poisson model with per-genome intercepts and per-arm effects (no similarity term) predicts
   margin-3 class totals within 0–7% in five of six genomes, predicts raw-count similarity
   correlations at least as large as observed, and transfers across distance bands (arm-effect
   rank correlation 0.76–0.90; CHM13/HG002 margin-3 top-share ratios 1.19/0.94). Adding a
   similarity term improves held-out log-likelihood only modestly at margin 3 (ΔLL 11.2/3,010
   pairs), while it is large at margin 0 (+187.9).
3. **Flank-planted true contacts retain high margin-3 survival (92.5% CHM13 / 89.8% HG002),**
   including top-similarity pairs (93.9% / 98.1%), while PHR-planted true contacts retain only
   10.8–12.4% of all own-edit ≤ 10 true contacts. The planted PHR calibration does not transfer to
   flank windows. Real clean-arm top-class contacts (34.9% / 74.3% margin-3 retention) behave much
   more like misplacement than like true flank contacts.
4. **The target pairs distinguish ambiguity from ordinary trans background.** `10q–4q` and
   `1p–8p` are dominated by margin-0, low-MAPQ contacts that the cis-only simulation predicts and
   the margin filter removes; `12q–4p` has uniquely placed real contacts (margin 3–9) and zero
   simulated contacts in all seeds, exactly the ordinary-trans component absent from a cis-only
   null.
5. **The PHR ratio attenuation is a rule change, not a replication.** Joint `extra_edits ≥ 3`
   (2.96/1.99/1.51) and per-mate margin ≥ 1 (1.76/1.22/0.97) / ≥ 3 (1.61/0.97/0.67) are different
   rules; on planted Hi-C HG002 the latter retains 1,158 correct / 0 observed incorrect arm
   assignments at margin 3 versus 8,116 correct / 7,688 incorrect for the joint rule. `inter.tsv`
   is interior-only and is not a replication of `more.tsv`. Because true PHR contacts also lose
   84–89% at margin 3, the ratio attenuation alone cannot distinguish artifact removal from
   information loss under a positive model.

## What remains uncertain

1. **The magnitude and interpretation of the residual top-class excess after a strictly neutral
   background.** With arm effects fitted on all clean-arm pairs, the residual top excess is 0–23%
   (CHM13 largest) and the in-sample similarity term is small at margin 3; with arm effects fitted
   only on the low-similarity half, the excess is 12–64% across genomes. Arm effects can absorb
   similarity when high-similarity arms form tight communities, so neither estimate is a clean
   decomposition. A modest similarity preference is not excluded; a purely neutral ordinary-trans
   explanation is also compatible with the global correlation.
2. **What ordinary trans background really looks like.** Our neutral model uses per-arm contact
   propensities and exposure only; it cannot rule out sequence-dependent capture, mapping or
   ligation biases within the ordinary trans component that could generate part of the top-class
   excess. The 100–600 kb band transfer is encouraging but arm propensities there also partly
   reflect the same shared sequence/mappability structure.
3. **The exact relationship between our simulated whole-genome margin and the planted PHR margin.**
   The flank-places margin is the best alternative on another chromosome base with homologs merged
   (`neighbour_contacts.py`); the planted-PHR margin is the best other chromosome or chromosome end
   with arm-level p/q ends (`contact_genome_check.py`). They agree in spirit but not exactly; on
   simulated flank reads we followed the real flank definition. Our simulated margin sample covers
   3 of 13 seeds and clean-arm exact contacts only; 21 of 988 selected contacts fell outside the
   exact window after remapping.
4. **Weighted versus raw count models.** The six-genome neutral fits use raw contact counts; the
   original flank bridge statistic is balance-weighted. The round-1 weighted Mantel and class
   counts agree qualitatively with raw counts, but an explicit weighted Poisson/Gamma model with
   pair-specific balance weights was not run; pair-specific weights could alter the precise
   similarity-term β.
5. **The PHR ratio's true-model behaviour.** The planted margin tables quantify the cost of margin
   filters in PHRs, but the joint change in ratios under a positive versus neutral model across all
   four maps must be simulated jointly (Lane D's order); C's flank-planted/neutral results do not
   decide whether the 2.96→1.61 attenuation is expected under a true positive effect or reflects
   artifact removal.
