## Established

**Verdict: mixed evidence, with the biological association unresolved.** There is strong evidence that sequence-dependent misplacement produces substantial apparent contact structure. There is also evidence that the present contact-free model is incomplete. Neither observation establishes how much similarity-dependent *physical proximity* remains.

Human numbers below are in **CHM13 / HG002** order. Table paths are relative to `reconciliation/lanes/` unless otherwise specified.

- **A — The original result and its attenuation are real computational results.** The published 50-kb Mantel correlations are 0.533/0.524 on 688/803 interchromosomal arm pairs. Exact 100-kb windows reduce them to 0.202/0.342; excluding fully PHR-covered flanks gives 0.101/0.160; margin ≥3 gives 0.110/0.143. The original result is not a measurement restricted to adjacent non-PHR sequence. (`A/tables/original_stats.tsv`, `series_bridge_50kb_compact.tsv`.)
- **B — Random information loss does not explain the first two changes.** Count-matched random thinning predicts 0.443/0.482 at the exact-window step; random same-size arm subsets predict 0.200/0.339 at the exclusion step. Conversely, clean-arm margin-3 estimates are compatible with thinning means of 0.078/0.149. Structural selection matters; its biological versus technical origin is a separate question. (`B/tables/decomposition_of_drop.tsv:2–9`.)
- **C — Misplacement is sufficient to generate an association like the original one**, with published-bin simulated correlations 0.517–0.544/0.500–0.514. `real_def`, not `real`, is the matching control. But clean-window finite-weight contact counts are 489/1,435 real versus 199/127 simulated per seed. The current simulation does not reproduce the complete clean-window observation. (`C/tables/published_bin_sim_mantel.tsv`, `headline_summary.tsv`.)
- **D — A smaller human association recurs across genomes and estimands.** Six-genome margin-3 mean balanced Mantel correlations are 0.176 near the PHR and 0.199 at 100–600 kb. Full arm-adjusted count ratios are 1.110 and 1.138, versus 1.551 and 1.740 without arm effects. The association is not confined to one genome, but neither is it demonstrably PHR-local. (`A/report.md:302–334`; `D/tables/six_poisson_diagnostics.tsv:2–3`.)
- **E — Both mouse observations stand.** On the same 318 published arm pairs, masking raises 20-kb correlations from 0.335–0.621 to 0.790–0.807. Separately, 5,045,957/6,272,911 haploid-remap read pairs have both mates on minor satellite, and 99.8924% of these have opposite repeat-unit orientation. These are compelling but **different** measurements. (`E/tables/mouse_stage_reconciliation.tsv`, `orientation_confidence_summary.tsv`.)

These results should not be re-litigated through another reproduction of the same summary statistics.

## Weakest links / contradictions

### A — Coordinate correction does not establish placement accuracy

- The report's definition of “clean” is reversed in its opening summary. Fully PHR-covered arms are **excluded**. Xq remains; 5q still has 15% overlap in one end in each genome. Dropping 5q gives 0.100/0.189, so this particular residual overlap does not explain the association. (`A/report.md:11`; `A/tables/clean_arms_check.tsv:31,39,69,78`; `C/tables/cleanarm_sensitivity.tsv`.)
- The asserted fixed 25-kb overhang on each side is incorrect (`A/report.md:43`). Overhang depends on the edge modulo 50 kb: CHM13 11p begins its flank at 236,736, so the PHR-side overhang is 36,736 bp. This corrects the explanation, not the measured shares.
- The most revealing denominator contrast is HG002 margin 3: **882 finite-weight contacts on all arms give ρ=0.393; 877 on clean arms give 0.143**. Nonzero-only correlations are 0.126 and 0.119 respectively. Almost identical retained contacts give radically different full-matrix correlations because excluded arms contribute predominantly empty cells. (`B/tables/actual_steps_summary.tsv:68,96`.) This is not evidence that five additional contacts restore a strong physical association.
- A correctly identifies the HiC-Pro versus realigned-places discrepancy (0.1433 versus 0.1455), but its proposed rule that simulation overlap identifies artifact and exceeding simulation identifies genuine contact is too strong.

### B — The thinning conclusion needs one important exception tested

The clean-arm MAPQ ≥2 result in HG002 is nearly uninformative: 26/1,435 finite-weight contacts, **1.8%, not approximately 1/16** as in Ledger L1. However, MAPQ ≥1 retains **737** and gives **ρ=0.0558**. On the edits/overlap-filtered base, B itself finds 612 contacts and ρ=0.0510. At a nearby retained count of 749, B's random thinning mean is 0.1446, SD 0.0238. This makes ≥1 an important untested selection effect, not a result to dismiss for sparse sampling. (`C/tables/mapq_response_real_vs_sim.tsv:20–23`; `B/tables/accuracy_retention_tradeoff_real.tsv:32`; `thinning_vs_filter.tsv:100`.)

Other qualifications:

- Arm-pair-stratified thinning fixes the observed retained counts per pair, hence fixes most of the response being explained. It diagnoses within-pair weighting, not whether retention is unbiased.
- A/C's HG002 37.66% PHR-side **balance-weight** share and B's 42.2% **normalized matrix contribution** are compatible: B additionally normalizes haplotype combinations. Label both; do not average them.
- B's calibrated flank placement probabilities are sensitivity calculations using a PHR-planted population, not measured flank probabilities.

### C — The artifact null is neither calibrated nor the right complete null

The key missing competitor is **misplacement plus ordinary trans contacts with no similarity preference**. A cis-only simulation necessarily omits ordinary interchromosomal ligations. Its failure on absolute counts does not establish similarity-dependent proximity; thinning real data down to the simulation depth does not establish artifact sufficiency.

Concrete corrections:

- Ledger L5 assigns the all-arm simulation range to clean arms. Clean-arm means are **0.0909/0.0644**, not 0.13–0.18/0.13–0.16. Real-thinned means are 0.0760/0.0875. The reported ~0.6-SD HG002 difference is a descriptive comparison with single-draw thinning variation, not an equivalence test. (`C/tables/thin13_comparison.tsv`.)
- `C/report.md:196–199` reverses the raw simulated-zero share. The quoted 47.1%/27.4% are on simulation-*positive* pairs; the complements are **52.9%/72.6%**. The corresponding balanced-weight shares of 60.6%/74.9% on simulation-zero pairs are correct. Zero across 13 seeds is not proof of zero underlying probability.
- C compares real whole-genome `.wgh` checks with simulated end-only `.check` tables (`C/scripts/13_contact_check_summary.py:10–17`). Its explanation of zero whole-chromosome alternatives in simulations is therefore unsupported: the end-only check cannot report that category. Also, `02_sim_exact.py:125–151` repeats unfiltered truth-class counts at every MAPQ threshold; do not interpret those columns as filtered truth counts.
- The planted denominator needs explicit pre-/post-genome-search labels. HG002 has 15,832 searched versus 15,804 still passing joint extra-edits ≥3. The quoted conditional loss is not a lower bound on unconditional loss if every missing true contact survived: at margin 1 that hypothetical bound is `(8126−4505)/10769 = 33.6%`, not 44.6%. (`C/tables/planted_denominators.tsv:2`; `C/scripts/06_planted_contacts.py:125–140`.)

**Most importantly, the revised PHR ratio was not independently reconciled by the five lanes.** Joint extra-edits ≥3 and a per-mate alternative-placement margin ≥3 are different rules. On the planted HG002 data the former retains 8,116 correct and 7,688 incorrect arm assignments; the latter retains 1,158 correct and zero observed incorrect assignments. Incorrect assignment of a planted trans contact is not itself a false ligation, and the manuscript explicitly models reassignment. Neither dismiss that correction nor assume it works on real contacts.

The four-map ratios are reproducible from the audit tables:

| PHR selection | All | No acrocentric p | Also no X/Y |
|---|---:|---:|---:|
| Joint extra-edits ≥3 | 2.962 | 1.990 | 1.512 |
| Also each mate better on own arm, margin ≥1 | 1.758 | 1.223 | 0.969 |
| Also each mate margin ≥3 | 1.612 | 0.965 | 0.665 |

The ≥1 last-set interval is 0.672–1.399; ≥3 is 0.176–2.509. (`data/audit_sources/contact3d/ratio/main.tsv:1–3,190–192,371–373`; `more.tsv:1–3,1691–1693,3301–3303,3482–3484`.) The superficially conflicting `inter.tsv` uses **interior-only** alternatives, verified in `simhic_final33/certain/review/inter/job.sh:1–9` and `scripts/hic/contact_text_values.py:50–53`. It is not a replication of `more.tsv`.

### D — A material arm-universe error and a non-discriminating robustness test

- `D/report.md:156–164` attributes degree–top-partner correlations of 0.619/0.639 and degree–summed-similarity correlations of 0.680/0.679 to 33 included arms. Ranking the 33 nonmissing-effect rows in `six_arm_effect_props_{0-100kb,100-600kb}.tsv` instead gives approximately **0.301/0.342 and 0.390/0.388**. Eight excluded arms have zero degree and zero similarity exposure in these tables. Including them inflates the correlations. The fitted-effect versus degree correlation near 0.90 remains supported.
- `six_genome_poisson.py:96–118` constructs `U` before genome-specific exclusions. `leverage_and_resampling.py:220–269` then bootstraps 41 rather than 33 eligible labels and derives permutation kinds from CHM13 metadata alone; chr6p and the excluded Y arms have missing kinds. Recompute uncertainty on the actual eligible universe. This does not by itself invalidate the fitted point estimates.
- Random half-row cross-fitting permits the same biological arm pair in training and testing across genomes. Its 100 split quantiles are **not** confidence intervals. The smaller held-out estimates are informative, not proof of confounding.
- The distance-class check expands every arm pair to the same 15 classes with identical pair offsets and additive class effects (`distance_class_check.py:50–87`). Invariance of the similarity coefficient is expected by construction. Test a similarity-by-distance interaction instead.
- The matched-SD result is genuinely unresolved: 70/177 Hi-C and 183 Pore-C matched groups, paired intervals crossing zero, with no equivalent read-level filter ladder. Do not call this a negative specificity test.

### E — The decisive mouse comparison remains unmatched

- The published diploid 49-PHR analysis, haploid 27-end remap, and raw orientation comparison are not interchangeable. Even the haploid masked real and simulated correlations use **206 versus 120/187 arm pairs**, respectively. The near/far simulations are single controls repeated in the stage table, not four independent stage-matched simulations.
- `E/scripts/build_arm_reconciliation.py:203–214,227–237` assigns zero contact rate when masked exposure is zero. Five shared p arms have zero retained-bin exposure (`armpair_orientation.tsv:8,16,18,19,21`). Consequently the claimed masked raw-rate contrast over 319 pairs includes structurally undefined rates. Recalculate before interpreting the 0.28–0.34 residual or same-direction comparison.
- The 20-kb masked correlation is composition-sensitive: leptotene 0.804 pooled versus 0.486/0.470/0.549 within pp/pq/qq; requiring ≥5 bin pairs leaves 26 pairs and ρ=0.537. At 50 kb the masked values are 0.113–0.299 on only 77 pairs. These comparisons change support, so they demonstrate sensitivity, not a quantified inflation mechanism.
- The q–q observation is not refuted by Xq–Yq dominance in another reference. Two of the four positive-similarity published q–q pairs involve 17q, absent from the haploid PHR set (`armpair_orientation.tsv:36,234`). The shared q–q raw counts are **273–461**, not 325–461 (`qq_raw_mantel.tsv`).
- The simulation supports a roughly 50% direction expectation, not the absolute cut-site sensitivity of this library. “Not both satellite” is not “both nonsatellite.” The 67 selected contacts, 35 same-direction, are candidates under a rule, not an upper bound on genuine ligations.

## What would distinguish

Ranked by expected information gain:

1. **A calibrated human null with genuine but similarity-neutral trans background, tested against an additional similarity-dependent component.** Compare held-out absolute counts, occupied arm pairs, orientation, filter retention and conditional similarity contrasts simultaneously. If the neutral mixture reproduces them, a preferential-contact component is unnecessary at this resolution. A reproducible held-out excess specifically among confidently assigned contacts favors a biological component.
2. **Explain the PHR ratio's attenuation under per-mate uniqueness.** Under the fitted positive model, simulate the *joint change* in ratios and retained molecules across nested rules. If the observed attenuation to 0.969 is typical under a true positive effect, information loss remains plausible. If the calibrated positive model predicts persistence while the neutral model reproduces attenuation, the positive interpretation weakens materially.
3. **Resolve the HG002 MAPQ ≥1 discrepancy.** This is an inexpensive, adequately populated contrast. Of 877 margin-3 contacts, 478 also pass MAPQ ≥1 and 399 do not (`B/tables/mapq_margin_overlap.tsv:148`). Determine which group carries the association, including whether MAPQ zero reflects homolog ambiguity rather than ambiguity between chromosomes.
4. **Mouse: compare real and null on identical retained cells, then classify the actual supporting molecules.** This directly addresses whether masking reveals genuine ligation structure rather than a different mapping artifact. A high correlation confined to opposite-direction, poorly placed reads supports artifact; persistence among ligation-compatible, adequately exposed cells would favor a mixed result.
5. **Within-arm-pair near-versus-far specificity.** A stronger conditional association near PHRs than further inward supports localization; similar effects across distances favor broad chromosome-end organization or shared measurement structure rather than a specifically PHR-local mechanism. Absence of decay does not exclude broad biological proximity.

At present I rank **artifact-dominated original measurement with ordinary trans background** and **that same mixture plus a modest genuine association** as the leading, incompletely distinguished explanations. The literal cis-only model fails quantitative checks; a predominantly biological explanation of the original 0.52–0.53 is poorly supported.

## Next-round orders

1. **A — Where does the residual reside?** Use `realdist/neighbours/{G}.places.tsv.gz`, the 5-Mb exclusions and fixed final33 similarity. Produce the same eligible arm-pair rows for 0–100, 100–600 and 600–1,000 kb across six genomes, with counts, direction, MAPQ, margin, exposures and zeros. Separate Xq and partial-overlap sensitivity; reconcile HiC-Pro versus realigned boundary contacts by read ID. A near-specific excess among well-placed ligation-compatible contacts favors localization; distance-invariant or ambiguity-specific effects favor alternatives.

2. **B — Is selection at MAPQ ≥1 exceptional?** Run the existing thinning analysis at ≥1, within margin ≥3 and separately on its complement, with the same counts and weights. Report occupancy versus positive-cell correlation and the four joint MAPQ/margin strata. Repeat the main PHR selection change by thinning whole molecules within assay, not monomer pairs independently. Attenuation beyond matched loss establishes selective removal; C must determine whether it removes genuine or misplaced contacts.

3. **C — Can the neutral mixture predict the observed maps?** Reuse `flank_bridge/step2b` seeds and the documented `fb_sim_exact.sbatch` profiles/depth. Regenerate selected reads deterministically where sequence is missing; compute the same whole-genome alternatives and filters on simulated and real reads. Plant contacts in **flank**, not just PHR, intervals. Estimate a similarity-neutral trans background from independent or held-out arm/distance data, then compare it with an added similarity effect. Specifically audit 10q–4q and 1p–8p, almost eliminated by margin 3, versus low-similarity 12q–4p, retained 5/6 and 13/16 despite zero simulated contacts. (`C/tables/armpair_real_vs_sim.tsv:741,823,1040,2031,2116,2344`.) Require predictive agreement, not a fitted global rescaling.

4. **D — Does similarity predict beyond arm propensity and placement selection?** Correct eligible arms and kinds, group cross-validation by biological arm pair across genomes, and report arm/chromosome-resampled contrasts. Fit a distance interaction on A's common rows. Independently rebuild the four-map PHR fit from `certain/review/fin3/tab_genome/` and `scripts/hic/contact_certain_ratio.py`, including nested uniqueness filters, molecule weights and simulated reassignment. Compare observed attenuation with C's planted positive and neutral models. Report both marginal and conditional estimates; neither automatically identifies causation.

5. **E — Does the mouse artifact account for the original masked result?** First use the existing `b6remap/contact*` and `nocontact/contact_*` tables on identical positive-exposure intersections, retaining valid zero-contact cells. Then recover the original diploid supporting molecules from targeted `mouse_T2T/HiC/hicpro/hicpro_output_<run>/hic_results/data/001/001.allValidPairs` inputs, beginning with the four informative q–q pairs and the highest-contributing masked pp/pq cells. Compare directions, cut distances, placement alternatives and duplicates against matched ordinary high-confidence trans and short-cis pairs from the same libraries. Report replicate-specific effects and the 0.5/1/2-kb sensitivity. If the original masked cells have the same artifact signature, the reconciliation is strong; if adequately exposed ligation-compatible cells retain a contrast, preserve it.

## Wording cautions

- Say **“the overlapping-bin association can be generated by misplaced reads”**, not “the original correlation was entirely artifact” or “73.8% of the correlation was artifact.”
- Say **“the present cis-only simulation underpredicts clean-flank contacts”**, not “the excess is genuine similarity-driven contact.” Conversely, count-matched overlap does not validate that simulation.
- Say **“no observed incorrect placements in the searched planted subset”**, not “cannot come from a misplaced read” (`submission/paper.tex:1142`). Placement accuracy, physical ligation and preferential proximity are distinct.
- Preserve the positive model-dependent PHR ratios alongside their attenuation under stricter assignment. Do not treat the small permutation p-values as decisive: the manuscript's own heterogeneous-arm simulations give 24–42% rejection at nominal 5% under ratio 1 (`submission/paper.tex:1113–1119`).
- For mouse, replace **“only 67 contacts can be ligations”** with **“67 contacts met our combined placement, satellite and cut-site criteria; 35 had the same direction, too few for a reliable arm-level test.”**
- Overall: **“The maps exhibit sequence-dependent contact structure, much of which is susceptible to mapping artifacts. The available controls do not establish preferential physical proximity of similar non-acrocentric, non-sex chromosome ends, nor exclude a modest association.”**