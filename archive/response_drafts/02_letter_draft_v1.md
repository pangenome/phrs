# Response to reviewers — assembled letter

This is the single assembled document. Source material: `PEER_REVIEW.md` (authority for every
referee point), `REVIEWS.txt` (evidence record), `RESPONSE_Q1_Q2_DRAFT.md` (multi-mapping, RNA
proximity), `RESPONSE_Q3_DRAFT.md` (arm-type and module architecture),
`RESPONSE_STATS_AND_BIB.md` (statistical controls, bibliography), `PEDIGREE_NAMING.md` (naming),
`RESPONSE_CHANGELOG.md` (change log), and the per-point evidence notes under `response/notes/`.
Manuscript wording is corrected in the text, not phrased as replies.

**Revision of 2026-12-08.** Points 1-12 below were drafted against the pre-final PHR set. The
section *Remaining referee points* at the end of this document covers every referee point that
was still unanswered, and carries the numbers of the final set (`submission/paper.tex` at
`4dd7f1b`). **Where a number in Points 1-12 disagrees with that section, the section is
current.**

---

## Overview of what changed

Three things in this revision are substantive rather than stylistic, and three more were added on
2026-12-08 in response to points that were still open.

1. **We found and fixed a labelling error in our own pedigree analysis.** The PAN028 assemblies
   name their two copies `hap1`/`hap2`; parent of origin is chromosome-specific, and we had used
   `hap1` everywhere as "maternal". On chr1, 3, 4, 5, 7, 9, 12, 14, 15, 18, 21, 22 and X that is
   the **paternal** copy, from a father whose genome is not in the data. Re-running our own
   merge code with the correct copy per chromosome reduces the child-side call count by 73%
   (567 → 155 tracts). The reviewers who suspected these were artefacts were right.
2. **We retracted both pedigree exchange candidates.** The chr9q/chr3q candidate was an assembly error in one paternal
   haplotype, and the chr1p/chr5q candidate was an alignment artefact (Points 2-4). We corrected the assemblies of all four
   family members with each person's own reads (318 changes, Merqury QV up in all eight haplotypes) and redid the whole
   pedigree analysis on them. Offering every candidate at once to IMPG similarity puts the corrected homologue first
   (graph dice 1.0000) and the alleged donor second (0.9985), and the father's other chr9q haplotype does not carry the
   sequence at all. Across the three transmissions the only runs between non-homologous chromosome ends are PAR1 and
   acrocentric short arms, and 80 of the 82 runs join arms of the same Leiden community (null 0.929, p = 0.0003).
3. **We added an architectural result** that the first submission only implied: shared
   subtelomeric modules are orientation-consistent relative to the telomere (98.6% of 9.5 Gbp)
   while their order along the arm is not conserved, and community membership tracks repertoire
   rather than arrangement.
4. **We replaced an argument with a measurement for the multi-mapping objection.** Reads simulated
   so that every inter-PHR contact is a mapping error reproduce our correlations, so we no longer
   claim a rank statistic separates contact from placement. We instead bound the placement
   contribution, subtract it, and show the association survives in every assay, including Hi-C
   restricted to uniquely mapped reads (Point 1).
5. **We tested whether the association is specific to chromosome ends**, against 155 segmental
   duplications matched on identity, length and copy number. It is, for multi-way ligation assays;
   for Hi-C it is not resolvable. The manuscript states a gradient rather than an exclusive
   property (Point 10).
6. **We quantified the two things the referees said were unquantified**: how much of the PHR
   length distribution is censored (1,110 of 15,641 PHRs reach the flank end, and the manuscript
   says so at first mention), and per-arm detection power (the seven PHR-free arms are shown to be
   PHR-free by spike-in, not by absence of power).

---

## Point 1 (Q1) — is the Hi-C within-community signal inflated by MAPQ0 placement?

No, and we can now bound the effect rather than argue about it, because we ran the read-level
simulation three referees asked for.

**The simulation.** We simulated reads whose two ends come from the same chromosome end, so that
every apparent contact between two ends is a mapping error, and processed them through the same
pipelines at the same depth. In HG002 Hi-C the rate at which reads from one PHR were placed on
another followed the sequence similarity of the two PHRs (Spearman ρ = 0.775 over 2,830 pairs),
so the referee's mechanism is real. The simulated matrices alone gave an arm-level Mantel ρ of
0.746 to 0.811 in Hi-C and 0.660 in Pore-C at 50 kb — as high as the observed values — so **a rank
statistic cannot separate placement from contact**, and we say so in the text. Placement errors
explain up to 55.8% of the contacts between PHRs in HG002 Hi-C, up to 86.1% in CHM13 Hi-C, 8.6% to
78.8% in Pore-C and 3.0% to 7.5% in CiFi. **After subtracting the upper bound of the expected
errors from each matrix, the arm-level Mantel ρ stayed significant in every assay** (p < 1e-4,
10,000 permutations), 0.490 in HG002 Hi-C and 0.477 in HG002 Pore-C at 50 kb, and Hi-C restricted
to uniquely mapped reads (MAPQ ≥ 2 on both reads) gave 0.492 in HG002 and 0.503 in CHM13. We
attribute most of the original Hi-C-versus-Pore-C difference (0.655 against 0.485) to placement,
because the correction removes 92% of it.

**On the flanking control, the referee was right about the arithmetic and we had the direction
backwards.** The binary contrast B/W is 0.0267 in PHR windows and 0.0021 in the flanks at 50 kb,
and 0.0282 against 0.0013 at 20 kb, so on that statistic the unique-sequence flanks show the
stronger enrichment — B/W is a ratio of class means and is carried by whichever term moves, so it
tracks contact crossing a community boundary rather than the contact the partition adds. The
arm-level rank correlation over the whole matrix does the opposite at 50 kb: 0.655 against 0.522
in HG002 Hi-C and 0.655 against 0.525 in CHM13 (p < 1e-4), and the gap widens as bins get finer
(10 kb: 0.705 against 0.379 in HG002, 0.717 against 0.342 in CHM13). The two statistics order the
window types oppositely on the identical arm-pair set, and the manuscript now presents both and
explains the disagreement instead of quoting the one that favours us.

There is also an a-fortiori argument. A PHR contains many near-identical copies but only a few
can be physically engaged in any given contact; sparse participation can *dilute* a signal, it
cannot *manufacture* one, and only the latter would rescue the artefact hypothesis.

We do not think a MAPQ-strict re-derivation is a valid control for this question, and we would
rather say so than offer it. MAPQ measures how well sequence discriminates between copies, not
how reliable a read is: inside a paralogous region MAPQ is zero *because* the copies are
indistinguishable, so filtering on MAPQ does not clean those windows, it deletes them, leaving
an empty matrix over precisely the windows under test. The direction of the distortion is
moreover known and bounded. Placement among equally-scoring loci is uniform, so a contact
between two specific loci is attenuated by roughly $1/k$ per end ($1/k^2$ for PHR-PHR contacts);
the attenuation is symmetric across community classes, so misplacement predicts *weaker*
enrichment inside duplicated windows and makes PHR-window enrichment a lower bound on the true
within-community preference. That is the direction we observe: the between/within ratio is 0.027
in PHR windows and 0.002 in the flanking unique-sequence windows, so enrichment is strongest
where multi-mapping cannot occur at all. The artefact hypothesis predicts the reverse.

What we can add, and have specified, is the test that does bear on this: because placement is
random, the draw itself can be repeated. If within-community enrichment is invariant across
independent placement seeds, the arbitrary choice carries no information about community
membership. Orthogonal contact assays in the same individual (ChIA-PET or Micro-C) would close
the question without relying on placement at all.

## Referee #1, major point 1: a base-level conversion scan (letter only; merge into the answer on concerted evolution)

The 2 kb scan in Methods cannot see conversion tracts shorter than a bin. We therefore also ran the same test at base resolution, and we report it here rather than in the manuscript.

**The test.** At each position we compared the haplotype with the other haplotypes of its own arm and with the copies of every other arm, using at least 20 copies of each.
- A donor-type site is a position where at least 90% of the copies of another arm share the haplotype's base and at most 10% of the copies of its own arm do.
- A tract is a run of at least two donor-type sites with no own-arm-type site between them.

**Three controls before counting.**
- **Clustering beyond chance.** Independent errors or recurrent mutations would scatter donor-type sites among the own-arm sites.
  - For each haplotype window and donor arm we computed the exact expected number of runs if the two kinds of site were in random order.
  - We kept a run only when fewer than 0.05 runs at least as long are expected by chance in that window.
  - Of 69,720 runs, 31,663 pass, with at most 554 expected by chance (false discovery rate at most 1.7%).
- **Assembly quality.** Before removal, 2.8% of these events overlapped an HMM-Flagger call of the HPRC release, against 0.66% of scored 2 kb bins. We removed the 205 events that overlap a call and the 24 events of samples without Flagger calls.
- **Aligner independence.** We realigned the copies of a random sample of events with minimap2 instead of wfmash and recomputed the sites with the same thresholds. In that sample, 42 of 48 events found in one individual and 26 of 29 shared events reappear (68 of 77, 88%, 95% CI 79-94%).

**Result.**
- **What remains.** After these filters 7,085 events remain, with median length 396 bp and 4 donor-type sites.
- **Individual and shared.** 1,508 are found in a single individual, and 5,518 are shared between individuals.
- **New relative to the 2 kb scan.** 4,739 lie outside the 2 kb tracts.
- **Read support.** HiFi reads support all 30 events that we inspected in a sample drawn before filtering: no read column inside any of them disagrees with the assembly.

**Limits.**
- **Sensitivity.** With tracts of known size planted into real haplotypes, the base-level scan found 7 of 18. The scan sees a conversion only where the donor differs from the replaced sequence at two or more sites, so these counts are a lower bound.
- **No dating of shared events.** For events shared by several individuals we cannot tell an old conversion from an ancestral state retained on some haplotypes without an outgroup, so we do not date them.

## Referee #3, major point 1, and Referee #1, minor point 13: what is new, and the title

We agree that the paper must keep sharing, exchange and proximity apart, and we rewrote the opening of the Discussion and the aim at the end of the Introduction to do so. Earlier work described subtelomeres as mosaics of duplicated segments (Linardopoulou et al. 2005) and showed that the acrocentric short arms form one recombining community (Guarracino et al. 2023). What is new is that high-identity sharing extends to 41 of 48 arms in 465 assemblies and is organized into communities, that tests of homogenization now show repeated exchange rather than independent duplication (major point 1 of Referee #1), that a three-generation pedigree shows no exchange outside PAR1 and the acrocentric short arms, and that ends sharing more sequence are in more frequent contact, which we report as an association and not as a cause. We removed a sentence that extended a causal loop from the acrocentric short arms to other modules without a test.

We kept the title. Concerted evolution is now tested directly (Results, "Non-homologous ends are homogenized, most strongly near the telomere"), and the Abstract, Introduction and Discussion call the exchange between non-homologous ends ectopic.

## Points 2-4: the pedigree (Referee #1, major points 2 and 3 and minor point 8; Referee #3, major point 8)

The referees were right about the pedigree. We retract both exchange candidates. The corrected analysis finds no exchange between non-homologous chromosome ends outside PAR1 and the acrocentric short arms. The genome-wide result, inter-chromosomal subtelomeric sharing organised into communities across 232 individuals, does not depend on the pedigree.

**What we did.**

1. **Assembly correction.** We corrected the version 1.1 assemblies of all four family members, each with that person's own reads only.
   - We reassembled each flagged region with hifiasm from the person's reads.
   - We applied a replacement only when more of the person's HiFi reads and more of their ONT reads supported it, and only when it did not raise the number of assembly 21-mers absent from the person's Illumina reads (Merqury).
   - We polished the replaced pieces with the person's HiFi reads.
   - We fixed two chromosome ends. We replaced the terminal 150,287 bp of the father's chr9q haplotype 2 with a contig that we assembled from his HiFi reads alone. We removed a 10,434 bp tail without telomeric repeats from the daughter's maternal chr22q.

   We made 318 changes. The Merqury quality value rose in all eight haplotypes (56.83-60.78 before, 57.18-60.85 after), and the error k-mers fell from 773,971 to 712,344. One script rebuilds the corrected assemblies from the released ones, base for base. The list of changes, with coordinates and read support, is in the code repository (Data availability).
2. **Transmission scan.** We aligned each transmitted haplotype to both haplotypes of the transmitting parent, on the corrected assemblies.
   - We cut the query into 2 Mb pieces, because FastGA stopped short of some chromosome ends with whole-chromosome queries.
   - We filtered the alignments to 18:18 mappings and classified 2 kb windows.
   - We drew runs of at least 10 kb at identity at least 0.95.
3. **Result.**
   - **Father to daughter:** the only runs between non-homologous chromosomes are PAR1 (two runs, 138 kb) and 47 runs between acrocentric short arms (830 kb). There are also two thin runs from the interior of chr1 and chr3 to acrocentric short arms.
   - **Mother to daughter:** 9 runs, all between acrocentric short arms (182 kb).
   - **Daughter to granddaughter:** 22 runs, all between acrocentric short arms (396 kb).
   - **Leiden communities:** 80 of the 82 runs join arms of the same Leiden community (0.976, Wilson 95% CI 0.915-0.993). A null that permutes the donor arms and keeps the per-arm run counts expects 0.929 (95% interval 0.927-0.951, p = 0.0003).

### Referee #1, major point 2: a new exchange or an inherited haplotype

All three of the referee's concerns were correct.

- **All three calls fell on one paternal haplotype.** The chr9q/chr3q call came from a misassembly of that haplotype.
  - In both releases the terminal ~150 kb of the father's chr9q haplotype 2 disagree with his own long reads, and the release QC marks a misjoin at the start of the block.
  - The released terminus carries a reverse-complement copy of a segment of his own chr1p: 100% of its canonical 21-mers fall within chr1p, collinear over 60 kb.
  - His own chr9q sequence was therefore missing at that terminus, and his chr3q won by default.
- **chr5q/chr1p was called in two transmissions.** This was an alignment artefact.
  - At the seed-frequency cutoff of the original scan, the father's chr5q homologue never entered the alignment, so chr1p won by default.
  - At threshold 48 the chr5q homologue reaches the last base of its contig at identity 1.0000. It matches the daughter's tract at 48 diagnostic sites against 1 for chr1p.
  - No chr1p/chr5q run remains on the corrected assemblies.
- **The margin was 1% or less.** We agree that a margin of this size cannot identify a donor at subtelomeric ends, where the competing sequences are near-identical paralogues. We no longer use the margin as evidence (Methods, "Why a margin alone cannot identify a donor here").

On the four requests:

- **Comparison against both parental haplotypes.** Every scan now aligns the transmitted haplotype to both haplotypes of the transmitting parent. At the former candidate we went further, because a call can be created or lost by which candidates reach the aligner.
  - We offered every competing paternal end at once, in one all-against-all alignment, with a seed-frequency threshold high enough to filter nothing.
  - We scored each candidate with IMPG graph dice over the 20 kb tract (Extended Data Fig. 6c).

| candidate (corrected assemblies, plus the released chr9q) | graph dice to the daughter's paternal chr9q, across the tract |
|---|---|
| corrected chr9q haplotype 2 (father's own HiFi reads only, no data from the daughter) | **1.0000** |
| father's chr3q haplotype 2 | **0.9985** |
| released (misassembled) chr9q haplotype 2 | 0.9918 |
| father's chr9q haplotype 1 | no alignment (the 20 kb tract has no hit in the last 3 Mb of this haplotype) |

  The homologue wins. The difference between chr3q and the homologue is 0.15% in graph dice. That is inside the range we measure at chromosome ends generally, where the median end's closest non-homologous partner is 0.52% divergent (Extended Data Fig. 4).

  The father's chr3q matches his daughter's chr9q at 0.9985, while his other chr9q haplotype does not carry the sequence at all. A non-homologous end that carries a block missing from one of the homologous ends is the concerted-evolution signal itself, and we now present it as Extended Data Fig. 6c. The pedigree figure is Extended Data Fig. 6, a worked example of an assembly error that mimics an exchange.
- **A genome-wide distribution of identity margins.** We no longer call a donor from a margin, and no candidate remains to locate on such a distribution.
  - We show the window-level best matches across the former tract, on the released and on the corrected assemblies (Extended Data Fig. 6b).
  - We list every run of the final scan with its mean same-chromosome and non-homologous identity (supporting_material/Fig5_pedigree_runs.tsv).
- **A false-positive estimate from permuted parent-child pairs.** We ran the same scan, with the same parameters, on the two permuted pairs that this family allows: the daughter's paternal haplotype against her mother, and her maternal haplotype against her father. Neither parent transmitted these copies, so the target holds no identical-by-descent homolog.
  - **Runs between non-acrocentric chromosome ends:** 13 (226 kb) in the first pair and 9 (134 kb) in the second, against 0 in each of the three true transmissions.
  - **Runs between acrocentric short arms:** 197 and 206, against 47 and 9 in the true paternal and maternal transmissions.
  - **The withdrawn candidates come back:** the first pair calls the same pairs of ends, chr1p/chr5q (5 runs) and chr9q/chr3q (one run at 136.19-136.20 Mb, next to the former tract). In these runs the mother's own chr1p and chr9q did align, at identity 0.928-0.996 and 0.9975, but her chr5q and chr3q matched better (0.999 and 0.9995).

  The scan therefore calls such runs when the transmitted homolog is absent, and not when it is present. The misassembled chr9q and the seed-frequency loss of the father's chr5q removed the homolog in the same way from the original calls.
- **An unbroken contig for each tract.** No candidate tract remains. The corrected chr9q end is one contig assembled from the father's HiFi reads, joined to the assembly at the end of a 120,784 bp exact match.

  For the 82 runs of the final scan we also counted Merqury error k-mers (assembly 21-mers absent from the person's Illumina reads) on both sides of each run.
  - **The 80 runs outside PAR1:** 1 such k-mer on the transmitted side and 0 on the donor side, against 33.8 and 42.4 expected from each haplotype's genome-wide rate.
  - **The two PAR1 runs:** 26 on the transmitted side and 49 on the donor side, against 2.4 and 5.5 expected.

### Referee #1, major point 3: the exchange rate and Lemmers et al. (2010)

After the retraction the pedigree calls no exchange outside PAR1 and the acrocentric short arms. It therefore implies no rate that conflicts with the four discrete 4q/10q transfers that Lemmers et al. (2010) found across human populations.

On the request for a per-meiosis rate with its uncertainty: zero events in three transmissions give a Poisson 95% upper bound of 1.0 event per transmission (-ln 0.05 / 3). Three transmissions cannot constrain the rate more tightly than that.

The population data constrain exchange better, as a ratio of genealogical depths, R (Discussion and the Extended Data table on exchange regimes).
- In PAR1 a crossover is obligate in every male meiosis, yet two copies there still coalesce ~62,500 generations ago, because exchange makes the two loci a single pool.
- R is 1.00 where mixing is complete (acrocentric short arms, PAR1, PAR2). It is 1.68 at the telomeric end of the compartment (6-10 kb), 3.09 at mid compartment (20-100 kb), 5.93 for the average block (length-weighted), 6.91 in the far interior (200-500 kb) and 12.33 in the least cohesive community (C6).
- Mixing relative to complete mixing, 1/(R-1), therefore runs from 1.47 down to 0.088.

### Referee #1, minor point 8: the pedigree numbers

- **PAR1, 138 kb in the text against 92 kb in the figure.** PAR1 gives two runs: 92 kb (chrX 10,000-102,000) and 46 kb (chrX 106,000-152,000). The 138 kb is their sum, and the text, the Extended Data Fig. 6 legend and the run table now agree.
- **PAR1 against its ~2.7 Mb (major point 8).** We call a run only where the transmitted haplotype is closer to a non-homologous parental sequence than to the homologous one. In PAR1 the runs therefore mark where the daughter's paternal X matches her father's Yp better than his Xp, not the extent of PAR1.
- **The chr5q/chr1p lengths.** We withdrew the candidate and removed the panels that showed it.
- **The crossover-map argument and "the strongest non-acrocentric signal occurred in the paternal comparison".** We removed both.
- **The chr21p/chr4p run with a pericentromeric partner.** It disappeared with the old scan. The corrected scan has two runs of the same kind:
  - 18 kb from the chr3 centromere region to chr21p;
  - 10 kb from the chr1q pericentromeric region at 131 Mb to chr22p.

  We report them as interior runs, not as exchanges between chromosome ends. They are the satellite-type calls the referee anticipated: 2 of the 82 runs, 28 kb of 1,574 kb.

### Referee #3, major point 8: candidate exchanges

We agree, and the revision goes further. After the corrections no candidate remains. The section is now a direct test with a negative result ("Direct test for exchange between non-homologous ends"): this pedigree contains no evidence of exchange between non-homologous ends outside the acrocentric short arms and the pseudoautosomal regions. We no longer use the pedigree as evidence for recurrent genome-wide ectopic recombination. The evidence for exchange now comes from the population data (Results, "Non-homologous ends are homogenized, most strongly near the telomere").

## Point 5 — mouse ρ = 0.715 is a non-independent-pair Spearman

**Added 2026-12-08:** the satellite-excluded rerun that Referee #1 (major point 6) asked for now
exists in the manuscript, so the mouse objection is answered rather than deferred. Mouse p-arm
flanks are 95.9% satellite (36.95 of 38.54 Mb, mostly major and minor satellite, against 0.14% on
q-arms), because the centromere of a telocentric chromosome sits next to its p-arm telomere. When
we mask satellite before calling, **12 PHRs on 9 arms remain instead of 49 on 27**, and only three
arm pairs still share sequence; those three rank first, second and tenth in contact among 35 arm
pairs at leptotene and pachytene, and the arm-level association persists (ρ = 0.31 to 0.47,
p = 0.0003 to 0.037 over the four stages, 20 and 50 kb and three satellite thresholds). Removing
only the satellite-rich contact bins while keeping the original PHRs also leaves the association
positive (ρ = 0.40 to 0.81 at 20 kb, p ≤ 1e-4). We read the result as proximity between similar
non-satellite subtelomeres, which the bouquet or chromocenter clustering of these regions could
each produce; on three arm pairs it cannot resolve stages.

The pairs share chromosome ends, so they are not independent. We keep pair resolution and handle the dependence in the inference. Inference is at pair resolution (1,135 inter-chromosomal PHR pairs, 1 Mb flanks, 20 kb windows): Spearman ρ = 0.42, 0.61, 0.58 and 0.25 at leptotene, zygotene, pachytene and diplotene, with two-way clustered standard errors over the two arms of each pair (95% CI 0.37-0.47, 0.57-0.66, 0.53-0.62, 0.19-0.30) and a permutation null that shuffles similarity only among PHR pairs of the same arm pair (10,000 permutations; p = 1e-4 at leptotene, zygotene and pachytene, 1.5e-3 at diplotene). The association is elevated at zygotene and pachytene and lowest at diplotene. The paired zygotene-minus-pachytene contrast is -0.038 at pair resolution (95% CI -0.067 to -0.009, p = 0.017), but a bootstrap over the 27 chromosome ends does not separate the two stages (95% CI -0.131 to +0.043), so the manuscript does not say "strongest at zygotene". The arm-level Mantel test (344 arm pairs, 10,000 row-and-column permutations; ρ = 0.40, 0.58, 0.63, 0.33, all p <= 1e-4) is kept in Methods as a display only: it discards the variance within arm pairs and puts the peak at pachytene. At 50 kb windows the four stages do not separate.

## Point 6 — the "100% bootstrap" on the NJ tree

Replaced with a genuine character-level bootstrap: 1,000 replicates resampling the 15,089
signal-bearing PHRs with replacement, recomputing the arm-level Jaccard matrix and rebuilding NJ
and UPGMA trees per replicate.

| clade | monophyletic in full tree | NJ | UPGMA |
|---|---|---|---|
| Xp/Yp (PAR1) | yes | 100.0% | 100.0% |
| Xq/Yq (PAR2) | yes | 100.0% | 99.9% |
| 10p/18p | yes | 100.0% | 100.0% |
| acrocentric p-arms | yes | 54.4% | 87.8% |
| TIGHT_q, 4q/10q | **no** | 0% | 0% |

The last row is a correction to our own language: those two groups are not monophyletic in the
arm-level tree, so the earlier "100% support" measured recovery of a *partition*, not monophyly
of a *clade*. They are now described as Leiden community assignments, and the 4q/10q relationship
rests on its direct sequence evidence (100% same-orientation, 86 Mb of shared sequence).

## Point 7 — missing confidence intervals

Every headline statistic now carries one: pedigree within-community (Wilson interval and a permutation null), F_ST
(block jackknife over arms), Mantel ρ (bootstrap/permutation), mouse arm-level Mantel
(permutation p < 1e-4 against a ±0.11 null range). No pedigree or 3D point estimate is reported
without an interval.

## Point 8 (Q3) — p-arm/q-arm asymmetry, now quantified

Within-community arm pairs across 41 arms and 15 communities (58 pairs), against 20,000 arm-type
permutations with communities fixed: P–P 19 (expected 14.8), Q–Q 22 (13.5, **p = 0.019**),
P–Q 17 (29.7, **p = 0.005**, depleted to 0.57×). The asymmetry is structural: **C6 is entirely
Q–Q (15 pairs, zero P–Q, p = 0.021)** and **C7 entirely P–P (10 pairs, zero P–Q, p = 0.048)**,
with cross-type mixing confined to C3 and C11; the two-arm communities fall where the concern
anticipated (C1 4q/10q is Q–Q, C2 10p/18p is P–P).

Orientation, which the concern also raised: measured per alignment block on the HPRCv2
all-vs-all flank maps with homolog pairs excluded, **98.6% of 9.5 Gbp of inter-arm alignment is
in the same orientation relative to the telomere** (P–P 97.8%, Q–Q 100.0%, P–Q 98.4%; per-pair
median 100%, only 7 of 764 pairs below 90%). Most P–Q pairs therefore align in the same
telomere-relative direction, so "P–Q occurs at opposite orientation" is not a general property;
the few net-inverted pairs are repeat-family architecture built from thousands of small blocks
rather than single inverted segments.

## Point 9 (Q2) — RNA-mediated proximity

We are keeping this, as a Discussion hypothesis, because it now has direct experimental
precedent rather than being speculation: Alu elements in enhancers and promoters pair through
complementary Alu-derived RNA and thereby determine which enhancer contacts which promoter
(Liang et al., *Nature* 619:727–735, 2023, doi:10.1038/s41586-023-06323-x). Our observation is
the same class of phenomenon at a different scale — an aggregate tendency of similar-sequence
subtelomeric regions to sit closer. An aggregate signal is compatible with only a small fraction
of repeats being engaged at any moment: sparse participation dilutes an aggregate, it does not
create one. We state it as a hypothesis with cited precedent rather than removing a documented
repeat-RNA proximity mechanism from the discussion.

The associated architectural result is new in this revision: modules shared between arm ends are
orientation-consistent relative to the telomere (98.6%) and carry a community-specific repertoire
(Jaccard 0.83 within versus 0.57 between, p = 5e-10; shared blocks 13.3 versus 9.9 kb median),
but their order along the arm is not conserved, within or between communities. That is the
pattern expected from repeated duplication plus orientation-biased conversion — gene conversion
and NAHR favour direct repeats, whereas inverted-repeat exchange yields dicentrics — rather than
from a conserved ancestral arrangement.

## Point 10 (Q2b) — generality across all segmental duplications

**Measured, and the answer is a gradient rather than exclusivity.** We drew pairs of segmental
duplications from the same genome (SEDEF) with both loci at least 1 Mb from a chromosome end and
outside the acrocentric short arms — interstitial and pericentromeric — matched to the PHR pairs
by caliper matching on identity, alignment length and family copy number (caliper 0.25, up to
three controls per PHR pair, without replacement), and computed the same similarity–contact
correlation on the PHR pairs that found controls (100 of 357 in CHM13, 215 of 734 in HG002).
Standardized mean differences against those PHR pairs were 0.06 or less in HG002 and 0.11 or less
in CHM13, so the comparison is not confounded by the matching.

PHR sequence keeps a positive contrast after matching, and the size of the contrast is
dataset-dependent: in Pore-C +0.227 and +0.235 at 20 and 50 kb (bootstrap intervals excluding
zero), in CiFi +0.154 and +0.131 (also positive), and in Hi-C +0.022 and +0.049 and CHM13 Hi-C
+0.048 and -0.044, with intervals spanning zero. Matched non-telomeric duplications therefore do
not reproduce the association that multi-way ligation assays see at chromosome ends. The partial
Mantel values on the same final set are 0.748 to 0.685 (CHM13 Hi-C), 0.655 to 0.617 (HG002 Hi-C),
0.483 to 0.369 (HG002 Pore-C) and 0.302 to 0.262 (HG002 CiFi), all p < 1e-4.

**But we do not claim the property is exclusive to subtelomeres**, and the referee's objection is
the reason: the correct statement is a gradient — strongest for PHR sequence, weaker for matched
unique flanking sequence (arm-level Mantel 0.655 against 0.522 at 50 kb), and weaker again or
unresolvable for matched non-telomeric duplications. The same control duplications also serve as
the comparator for the gene-enrichment analysis (Referee #1, major point 9, below).

## Point 11 (M6) — F_ST matched-region control

Done, and it supports the reviewer's reading. Subtelomeric Hudson F_ST compared with matched
genome-wide continental values for the same five superpopulation labels and the same estimator
(Bhatia 2013 Table 1; Patterson 2012), block-jackknife intervals over ten arm/community blocks:

| pair | subtelomeric F_ST (95% jk) | matched genome-wide | ratio | verdict |
|---|---|---|---|---|
| AFR–AMR | +0.102 [+0.020, +0.184] | 0.071 | 1.44 | equivalent |
| AFR–EAS | +0.153 [+0.063, +0.242] | 0.144 | 1.06 | equivalent |
| AFR–EUR | +0.108 [-0.026, +0.242] | 0.150 | 0.72 | equivalent |
| AFR–SAS | +0.103 [-0.003, +0.210] | 0.110 | 0.94 | equivalent |

Subtelomeric differentiation is therefore not elevated above the genome-wide baseline, so there
is no subtelomere-specific population signature — the claim the reviewer objected to has been
removed from the manuscript and replaced by this comparison. The direction for AFR–EUR and
AFR–SAS is towards *less* differentiation than genome-wide (ratios 0.72 and 0.94), but the
jackknife intervals include the matched baseline, so we do not read that as a difference.

We also report the spread the aggregate conceals: per-block AFR-versus-non-African values run
from -0.08 (C11/chr6q, homogenised below genome-wide) to +0.35 (C3/chr16q, as differentiated as
any autosomal region; s.d. 0.12 over 100 block x pair estimates). Differentiation does not track
sequence sharing (r = +0.07 between block-mean within-community Jaccard distance and AFR F_ST),
so this is heterogeneity, not a gradient set by exchange intensity.

One methodological limit we state explicitly: local-ancestry inference is not validated in
duplicated subtelomeric sequence, so we deliberately do not build the argument on
ancestry-deconvolved genotypes. The comparison above uses continental superpopulation labels and
the standard Hudson estimator at arm resolution, which is the level these regions can support.

## Point 12 — bibliography

`Vollger2023` is not a duplicate: it is *Segmental duplications and their variation in a complete
human genome* (Science 376:eabj6965, 2023), distinct from `concerted_evolution_nahr_Vollger2023`
(*Increased mutation and gene conversion within human segmental duplications*, Nature 617:325,
2023). Smith 1976 (*Evolution of repeated DNA sequences by unequal crossover*) is present. Cech
2004 (*Beginning to understand the end of the chromosome*) was missing from the synthesis
bibliography and has been added; it was already present in the submission bibliography.

---

# Remaining referee points

Added 2026-12-08 and refreshed 2026-12-11 against `submission/paper.tex` at the merge of
`de0d005` (main figures renumbered to Fig. 1-4, Extended Data renumbered to ED 1-8). These are the
points that were not yet answered when Points 1-12 were drafted. Section headings follow the
referee's own numbering so that the referee's report and this letter can be read side by side.

*Figure numbering in this document is the post-renumbering one: the concerted-evolution figure is
Fig. 4, the pedigree is Extended Data Fig. 6 (with the competitive similarity test at 6c), the
paralog/allelic scope figure is Extended Data Fig. 4, and the duplicon copy trees are Extended Data
Fig. 7. Points 1-12 above were written against the earlier numbering (Fig. 5, ED 4-8) and have been
updated where they name a figure.*

## Referee #3, major point 2 — the positional profile, now tested

We did exactly the test the referee proposed. We aligned every chromosome end by distance from the
telomere, built the positional profile of partner count for each end, and compared it with the
profile of the acrocentric and pseudoautosomal positive controls using cross-correlation against
circular shifts, which is a null preserving each end's own profile while destroying its alignment
with the control.

**Result.** Of the **30** ends that share sequence with another chromosome within 5 Mb of the
telomere, **28 match the control profile (p < 0.05)**, sharing most in the windows next to the
telomere and falling inward. The two exceptions reach one (**6p**) and four (**3p**) partner
chromosomes. The other **9** ends share no sequence above this threshold, and the seven arms
without PHRs share none in their terminal 500 kb even at a single haplotype.

We also defined "pattern" where the referee asked. The manuscript now separates three claims:
where sharing is concentrated (partner count per 100 kb window, Fig. 1A), that the gradient inward
from the telomere is shared between ends (the profile test above), and that ends sharing more
sequence are in more frequent contact (the arm-level correlation). The sentence asserting that
sharing is *constrained by* arm context was replaced by a neutral statement about variance
explained.

## Referee #3, major point 6 — do the thresholds determine 41 of 48?

The gate reproduces the published call exactly, and the arm count is robust to every parameter the
referee listed. The final set is 15,641 PHRs from 18,794 retained flanks (83.2%), on 41 arms.

| parameter varied | PHRs called | arms |
|---|---|---|
| identity 95% (final) | 15,641 | 41 |
| identity 97% | 15,613 | 41 |
| identity 99% | 13,824 | 40 |
| consecutive-fail stop rule 1 / 2 / 3 / 4 | 15,624 / 15,664 / 15,668 / 15,641 | 41 |
| inward scan limited to 25-400 kb | 15,668 | 41 |
| chromosomes per window 2 / 3 | 15,638 / 15,654 | 41 |
| transposable elements masked as well | 13,946 | 40 |

Masking transposable elements is the only change that costs an arm, and we report that outcome
rather than defending the unmasked call: **the communities are unchanged**, with adjusted Rand
index 0.70 and 0.68 between the masked and unmasked partitions (mash k-mer communities of the
masked PHRs).

## Referee #1, major point 8 — censoring, detection power, repeat masking, benchmark

This is the correction the referee called the most important, and we took it first.

**Censoring, stated as a number.** We walk inward from each telomere until inter-chromosomal
similarity disappears. For **14,531 of the 15,641 PHRs** that happens inside the 500 kb flank. The
other **1,110 reach the end of the flank** — 718 on the acrocentric short arms, 388 on Xp and Yp,
and 4 on other ends — so for that set **the reported length is a lower bound**, and the manuscript
says so at first mention. We also re-extracted the saturated ends with 5 Mb flanks; the
3.51 Mb total of optimally oriented subtelomeric sequence excludes the acrocentric p-arms and the
X arms, and no constituent PHR exceeds 295 kb.

**Per-arm detection power.** We replaced, in every haplotype of each of the seven arms without
PHRs, the 5, 20 or 50 kb next to the telomere with sequence from the 16q telomere of the same
haplotype, carrying substitutions giving 95%, 97% or 99% identity, and repeated the alignment and
the call for 40 haplotypes per arm and condition, with 4p, 12p and 17p as controls: 90 conditions
in all. At 99% identity the call found the insert in 39 or 40 of 40 haplotypes on every arm from
5 kb, at 97% in 40 of 40 from 20 kb, and at 95% in 37 to 40 of 40 from 20 kb. **The seven
PHR-free arms are therefore PHR-free because there is nothing there to find, not because the
call lacks power.**

**Repeat masking.** Reported in the table above: with transposable elements masked, 13,946 PHRs on
40 arms and unchanged community structure. We did not mask TAR1, subterminal satellite or
interstitial telomeric sequence specifically, and we do not claim those families are
uninformative; the arms that drop out are the ones whose PHRs are mostly transposable elements
(7q, 12q, 13q).

**Benchmark against the Ambrosini duplicon annotation.** Across the 40 ends that annotation covers
outside the pseudoautosomal regions, at 95% identity, 30 carry both shared duplicons and PHRs, 6
carry neither (2p, 3p, 5p, 8q, 11q, 14q), **none carries shared duplicons without PHRs**, and 4
carry PHRs without shared duplicons (20p, whose assembly has an unsequenced gap next to the
telomere, and 7q, 12q, 13q, whose PHRs are mostly transposable elements). Across those ends the
extent of the shared duplicons from the telomere correlates with median PHR length (Spearman
ρ = 0.82). On the recovered fractions: PAR1 and PAR2 are recovered as complete arms, and the
recovered PAR1 tract in the pedigree scan is 138 kb against a true PAR1 of ~2.7 Mb, which we
explain — the scan marks where the transmitted haplotype is closer to a non-homologous parental
sequence than to the homologous one, not the extent of PAR1.

## Referee #1, major point 9 — gene enrichment against matched duplications

We agree with the referee's reading of the original analysis, and we repeated it three ways.

**Collapsed to families.** Copies are now collapsed to gene families, so one amplified family
carries one count.

**Against matched non-subtelomeric duplications.** We repeated the test with **155 segmental
duplications away from chromosome ends**, matched to the PHR duplications on identity, length and
copy number, as the target. Those control duplications carry 404 annotated copies and support 288
terms, and **only 21 of the 211 PHR terms are among them — 19 of the 21 through SEPTIN14 copies.**
The referee's specific concern was therefore correct in magnitude and we state it in the
manuscript, in both directions: the SEPTIN14 signal reflects the family more than its position at
chromosome ends (the control duplications carry spermatid development at fold 4.5, within-family
q = 0.023, not significant after the global Holm correction), whereas the DUX4 terms are absent
from the controls, which hold a single DUX4 copy.

**Copy number.** Because the referee and Referee #5 both asked whether the call depends on CHM13's
particular array content, we repeated the test with fewer DUX4 copies in PHRs: **zygotic genome
activation stays significant after the global Holm correction down to 6 copies**, and every one of
the 279 haplotypes with both ends assembled carries at least 15 copies at 4q and 10q together
(median 46). The result does not rest on an unusual array in the reference.

## Referee #1, minor point 11 — population-stratified descriptives

**This one is not yet in the manuscript, and we say so rather than let it pass.** We have run the
descriptive analysis the referee asks for — PHR length and community membership summarised by
superpopulation across the 232 individuals, with the superpopulation labels documented in Methods
(70 AFR, 44 AMR, 51 EAS, 31 EUR, 36 SAS, plus resolved labels for the 29 individuals absent from
the HPRC metadata) — and it is being inserted as a descriptive passage. No number is quoted here
until it is in the text. The population-genetic analyses that carry the argument were never
population-stratified, and the F_ST comparison reported at Point 11 uses the same five labels
against matched genome-wide baselines.

## Referee #3, minor points

- **Fig. 3 bounds.** Checked at high resolution; the panels were rebuilt as browser views and the
  figure is now exported to `.tif` for production (ED Figs 3-8 likewise).
- **"NOR".** Defined at first use as the nucleolar organiser region.

## Referee #5 — provenance and thresholds

**L86-90, window size.** We did not re-run the call at a 50 kb query window, and we would rather
say so than imply a test we did not do. What we can say about resolution is concrete: the call is
made on **5 kb windows** (a PHR runs from the telomere inward to the last 5 kb window with at least
five alignments from each of at least two chromosomes), and the 100 kb non-overlapping window is
the unit at which the implicit graph is queried, so it sets how alignments are dispatched, not the
resolution of the call. Halving it changes the number of jobs, not the 5 kb decision. What we did
test is resolution from the other side: we repeated the PHR call itself without alignments at the
same 5 kb windows, and on the pre-final set that k-mer call found the same bodies with 413
additional PHRs and none lost, with PHR ends exactly equal in 12,634 cases and within one window
in the remainder. Together with the parameter sweep above, the call is stable to the choices that
determine it. We agree a direct 50 kb run would be a cleaner answer to the question as posed.

**L152-154, does the enrichment depend on CHM13's array content?** Answered directly, and this is
one of the places where the referee's suggestion improved the paper: with fewer DUX4 copies the
zygotic-genome-activation enrichment survives the global Holm correction **down to 6 copies**,
while every haplotype with both ends assembled carries **at least 15** copies at 4q and 10q
(median 46) across 279 haplotypes. A per-individual enrichment analysis across the HPRC remains
impossible for the reason the referee anticipates — the assemblies are not uniformly complete
enough — but the copy-number range over which the result holds is now bounded and the observed
copy number sits well inside it.

**L189-191, which cells do the human contact data come from?** Stated explicitly in Methods: **all
human contact maps come from somatic cell lines, none from germ cells.** HG002 Hi-C, Pore-C and
CiFi are from the lymphoblastoid cell line **GM24385 (NA24385)**, the other HPRC samples from
lymphoblastoid cell lines, and CHM13 Hi-C from the **CHM13hTERT** cell line. We agree this matters:
it is why we report the human result as an association between sequence communities and contact
frequency in somatic cells, and do not carry it into meiosis, where the only evidence we have is
the mouse.

**L193-195, why only 2,830 pairs?** The pair set is the inter-chromosomal PHR arms that have contact
data: **2,830 = C(77,2) − 96**, over 77 PHR-bearing arms with usable contacts. It is a property of
the contact panels, not a filter on the PHRs, and the manuscript now states it in those terms.

**L229-230, the dark grey exchanges in the pedigree figure.** The reviewer's reading was right —
those were acrocentric-acrocentric transfers. The panel has since become Extended Data Fig. 6 and
the swatch is labelled **"9q/3q artefact"**, because the only non-acrocentric exchange in that
figure turned out to be an assembly error. The acrocentric and PAR1 runs are now named in the
legend.

**L348-351, why sample 11.6% of pairs?** 11.6% is of the 466² ordered pairs. Graph connectivity
exceeds 99.99% once about 3.5% of pairs are drawn; we sampled beyond that because we want queries
to need few transitive hops, not merely a connected network. Since alignment is symmetric, the
sample is over unordered pairs and the realised fraction of unordered pairs is higher than the
ordered figure suggests.

**Code availability.** We have added an index of question → script → input → output → note →
figure (`archive/response_drafts/MATERIALS.md`) and per-figure `sources.tsv` manifests. **A repository-level
README describing the directory structure as the referee asks is still outstanding** and will be
in the resubmission.

## Editorial requirements

- **Statistics.** Every headline statistic carries an interval or a null: Wilson and jackknife
  intervals, label permutations, circular-shift profile tests, caliper-matched controls with
  bootstrap intervals, and a simulation-based correction for mapping error. Where a statistic is a
  ratio of class means we report the rank statistic beside it, because the two can order window
  types oppositely (Point 1).
- **Data and code availability.** Both statements are present; the corrected assemblies, the
  per-run tables and the figure manifests are indexed.
- **Extended Data figures** are supplied as `.tif` alongside the PDFs, with a build script
  (`submission/scripts/figures/make_ed_tif.sh`).
- **Source Data** is being assembled as one workbook per figure (Fig. 4, ED 4, ED 6 in progress).
- **Still outstanding at the time of writing:** the ethics statement, the Zenodo DOI for the code
  and processed tables, the final word count, and the tracked-changes copy of the manuscript.



---

## Files and figures changed in this revision

- `submission/paper.tex`: pedigree section rewritten as a direct test with a negative result, both candidates retracted;
  Methods (assembly correction, transmission scan, competitive similarity test, runs and Leiden communities, Merqury
  counts in the runs, chromosome-copy assignment, statistical controls); Discussion (module architecture, exchange
  regimes as ratios of genealogical depths); mouse analysis with pair-level clustered inference.
- `submission/fig/MainFigures/`: Fig. 4 is now the concerted-evolution figure. The competitive similarity test is
  reported in the pedigree figure, Extended Data Fig. 6c. The pedigree is Extended Data Fig. 6 (A pedigree, B released and corrected windows across the former
  tract, C paternal scan on the corrected assemblies). Extended Data Fig. 4 shows the pairwise alignments at the former
  candidate locus, with the released and the corrected chr9q.
- `submission/supporting_material/Fig5_pedigree_runs.tsv` — the 82 runs of the final pedigree scan (arms, communities, identities, Merqury error k-mers).
- `scripts/pedigree/fig5_v131_check/` — assembly correction and its rebuild (`g1_rebuild.sh`), the corrected-release tables and README (`results/corrected_release/`), the pedigree scan (`fig5_align_chunk.sbatch`, `fig5_similarity_s.sbatch`), the former Fig. 5d competition, now Extended Data Fig. 6c (`fig5d_competition.sbatch`) and the run statistics (`pedigree_run_stats.py`).
- `scripts/pedigree/untangle_multimap_tracts.py` — `--kid-correct-copies` (per-chromosome maternal
  copy); `scripts/pedigree/recount/` — the 567 → 155 recount.
- `scripts/hic/mantel_mouse_d_m5.py`; `scripts/cladistics/{char_bootstrap_d_m9.R,d_m9/,peerq3_*,
  arm_module_*}`; `scripts/ci/results_d_m12.json`; `scripts/pedigree/monte_carlo_null_d_m4.py`.
- `PEDIGREE_NAMING.md` — canonical naming (SELF/MOM/DAD/KID/PARTNER; copy notation; per-chromosome
  maternal table) and `AGENTS.md`/`CLAUDE.md` point to it.
- `scripts/ci/` — the contact controls added for Referees #1 and #3: read-level mapping-error
  simulation and correction, partial Mantel with six covariates including contact propensity,
  caliper-matched non-telomeric duplication contrast, alignment-free mash check of PHR calling,
  and the per-arm detection-power grid.
- `submission/supporting_material/ED_community_tier_table.tsv` and
  `ED_exchange_regimes_table.tsv` — the community tiers and the R / 1/(R−1) ladder (Extended Data
  Tables 1 and 2).
- `archive/response_drafts/MATERIALS.md` — question → script → input → output → note → figure index.
- `RESPONSE_CHANGELOG.md` — item-by-item log with the numbers behind each change.
