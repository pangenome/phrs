# Point-by-point response tracker (real review)

Working document. One section per referee point, with the **verbatim ask**, our **current best
answer**, a **resolution level**, and inline `TODO:` notes describing the work needed. This is the
file to edit as work lands; the letter is assembled from it at the end.

Review: `PEER_REVIEW.md` (Nature editor + five referees). Refs #2 and #4 co-reviewed and submitted
no independent text.

## Resolution levels

| level | meaning |
|---|---|
| **L0** | unanswered |
| **L1** | answered by argument using existing evidence (no new computation) |
| **L2** | answered by re-analysing data already on disk |
| **L3** | answered by new analysis / new computation |
| **L4** | L3 plus manuscript text and/or figure changed, build verified |

Status flag: `OPEN` · `IN PROGRESS` · `DONE` · `DISPUTED` (we disagree, with reasoning).

---

# Master ranked list

Status checked against `submission/paper.tex` at `85c1840` on 2026-11-20, rows R1-M5, R1-m12 and R3 minors re-checked at `5ee0c90` on 2026-11-23 (line numbers are paper.tex lines). The per-point sections below keep their history. "Analysis" says whether the numbers exist. "Manuscript" says whether paper.tex states them.

| id | ask (short) | analysis | manuscript | next step |
|---|---|---|---|---|
| R1-M1 | concerted evolution is never tested | done, all three tests | new Results section "Non-homologous ends are homogenized, most strongly near the telomere": Fig. 5a-c (test 2), ED Fig. 8 trees of 24 pangenome families + acro (test 1), GENECONV + 2 kb scan, HG01884 and HG03239 inherited tracts (test 3); Methods "Tests of homogenization"; base-level scan in the letter only (7,085 events after clustering null, Flagger removal; minimap2 reproduces 68/77; e3c42ce) | title kept by the authors |
| R1-M2 | pedigree exchange vs inherited haplotype | done: both calls retracted (assembly error, FastGA seed loss). Final scan on the corrected v1.1 of all 4 people (G1 + DAD chr9q from his own HiFi + SELF.m chr22q trim, 2 Mb query pieces, 18:18): father to daughter PAR1 (138 kb), 47 acrocentric runs (830 kb) and 2 thin interior chr1/chr3 runs to acrocentric p arms; mother to daughter 9 acrocentric runs (182 kb); daughter to granddaughter 22 acrocentric runs (396 kb); no 9q/3q or 1p/5q run. Fig. 5d values hold on the final assemblies (tract sequence identical) | Results "Direct test", Methods (assembly correction, alignment), ED7C (c632451, 2a6c2b5) | - |
| R1-m8 | pedigree numbers disagree | done | paper.tex text, captions and Fig. 5d agree, now on the corrected assemblies (graph dice chr3q 0.9985, the father's other chr9q has no alignment in the tract). `paper_prep/figures/fig5_concerted/caption.md` now quotes the graph-dice values; `sources.tsv` marks `candidate_dice_9q.tsv` (sketch mode, 0.9915/0.9191) SUPERSEDED | - |
| R1-M3 | exchange rate vs Lemmers 2010 | moot: no exchange is called after the retraction (`exchange_rate_estimates.md`) | written (179bc78), pedigree conclusion | done |
| R1-M4 / R3-M3 / R3-M4 | multi-mapping, flank control, B/W direction | flank control logic | written (302-323, 906) | read-level simulation not done |
| R1-M5 | matched non-subtelomeric duplication control | not done: `M5_matched_sd_control.md` is a window-class control (PHR contact on both axes), not the referee's matched-SD test | not stated (window-class text removed, b8ff8ff) | match SDs from `PHR_III/annotations/chm13_sd/chm13v2.0_SD.bed` on identity, length, copy number; similarity and contact in CHM13 and HG002 |
| R1-M6 | mouse p-arm satellite confound | satellite fractions only (masked axis void) | written (349-352) | done as a stated limitation |
| R1-M7 | mouse dependency-preserving null; arm-type assortativity | done; arm type without C7, C6, C14, C15: 14 of 31 vs 157 of 325, p = 0.67 (`arm_type_asymmetry_r1m7.tsv`) | mouse written; arm-type Results, Discussion and Methods written (paper.tex:212-218, 493-497, 809-811) | letter: exclusions are the four communities the referee named; without C1 too, 13 of 30 vs 136 of 276, p = 0.83 |
| R1-M8 | 500 kb right-censoring, 2-5 Mb flanks | censored fraction done (`M8_flank_censoring.md`: 1,087 of 15,668). 5 Mb wfmash run 545 of 1,614 flanks (ends 2026-11-23) | not stated | PHR lengths at 5 Mb, check PHRs < 500 kb unchanged, then text |
| R1-M9 | enrichment rests on few families | done (`M9_enrichment_dependence.md`) | written: copy counting, SEPTIN14 loci, 0 of 209 after leave-largest-family-out (179bc78) | matched-SD comparator not run |
| R1-M10 | comparative frame | done | Discussion paragraph before the closing one: great apes (Ventura 2012: satellite caps with hyperexpanded SDs at 42/96 chimpanzee and 80/96 gorilla tips; Yoo 2025; Hirai 2019 post-bouquet associations of non-homologous termini in 32% of pachytene spermatocytes), common bean (Richard 2013 khipu; Chen 2018 repeat at most terminal knobs within 0.165 My), yeast (Brown 2010), Plasmodium var (Freitas-Junior 2000 peripheral clusters; Claessens 2014 mostly mitotic), Aqil 2026 (subtelomeric interchromosomal bias in birds and mammals); 9 references added | letter: point to the paragraph; Hirai 2019 and Freitas-Junior 2000 read as abstracts only (not in PMC) |
| R1-m2 | scope statement | done | end of the Introduction: which analyses compare the 465 assemblies with one another and where CHM13 is the coordinate system or annotation substrate | text |
| R1-m6 | ends vs segdup null | done | windows within 1 Mb of an end: 1.6% of 31,185 windows, 11.0% of 1,132 shared windows; SD-density null 6.1% (95% 5.1-7.1), 1.8x, p = 0.0001 (10,000 permutations); most shared windows are interstitial or pericentromeric (`scripts/ci/end_concentration_sd_null.py`, `.txt`) | Results Fig. 1A paragraph, Methods survey |
| R1-m4 / m5 / m7 | Fig. 1A vs 1B, acro PHR track, Fig. 4A floor | - | not stated | figure and text fixes |
| R1-m11 | superpopulation descriptives | done (`D1_superpopulation_descriptives.md`) | written (268-292) | done |
| R1-m12 | Xiao 2026, Karimian 2024 | done (A2 Xiao, B1+B2 Karimian) | assembled telomere next to all 18,827 windows (seqtk telo): 12p and 17p shortest (ranks 1 and 4 of 39) as in Karimian, 4q/12q/3p not longest (23-32); Spearman with closest-paralog/allelic ratio 0.34 (36 ends, p 0.04), 0.03 with acro/XY (`scripts/ci/telomere_length_by_end.*`); Discussion + Methods | Xiao: 21 arrays in 7 individuals vs read counts (their Tables S2, S6): within 1 unit 17, within 2 18, 3 larger (`scripts/cladistics/compare_d4z4_xiao2026.*`); C1 paragraph; Fig. 3 caption C1: unsourced "0-22" replaced by 2-82 (4q) and 1-77 (10q) DUX4/DUX4L copies, as in the text (eefb5d9) |
| R1-m13 | title | - | kept (user 2026-11-28); concerted evolution now tested (R1-M1) | letter: Referee #1 minor 13 |
| R3-M1 | novelty framing | done (efdae9e) | Discussion opening separates sharing, exchange (pedigree negative) and proximity (association only); Introduction aim; untested causal sentence removed | letter: Referee #3 major 1 |
| R3-M2 | Fig. 1A "pattern" untested | done | profile = partner chromosomes (>= 47 haplotypes) per 100 kb window over 5 Mb from the telomere; correlation with the acro + X PAR mean profile vs 49 circular shifts: 29 of 39 ends p < 0.05, 8 no sharing, 3p and 3q not significant (`scripts/ci/end_profile_crosscorr.py`, `.txt`) | Results Fig. 1A paragraph, Methods survey |
| R3-M5 | somatic vs meiotic | stage test done (R1-M7) | limitation at 543 | check wording |
| R3-M6 | thresholds behind 41 of 48 arms | done (Lane results: 41 arms at fail 1-4 and flank 25-400 kb) | written (179bc78), Methods PHR detection | done |
| R3-M7 / R3-M8 | order vs similarity, call candidates consistently | done | ED3, retraction | done |
| R3 minors | Fig. 3 crop, define NOR | done. NOR spelled out (bb79ed7). Fig. 3: UCSC cut the side label "SEDEF Segmental Dups" to "EDEF Segmental Dups" (20-character label column); we kept the May panels and completed the "S" from the "S" of "Scale" in the same image (fix_fig3_sedef_label.py); a new UCSC render (7e9a64d) drew all text heavier and was dropped | letter: the cut was a browser label, now fixed |
| R5-L86 | window-size sensitivity | done (text) | the PHR call already uses 5 kb windows in a complete all-against-all of the flanks (Methods); 100 kb windows are only the Fig. 1A survey; Results now says "5 kb" | response: no rerun needed, stopping-rule and scan-length sensitivity already in Methods |
| R5-L152 | GO stability across assemblies | done | DUX4/DUX4L copies per haplotype from the Liftoff annotation: 4q median 25 (2-82, 357), 10q 20 (1-77, 355), CHM13 34 and 34; cites Lucas 2026; the ZGA terms rest on DUX4 copies alone (`scripts/cladistics/dux4_copies_per_window.tsv`) | paper.tex C1 paragraph and enrichment paragraph |
| R5-L189 | Hi-C, Pore-C, CiFi cell types | done | Methods, first lines of "Hi-C, Pore-C and CiFi pipeline": HG002 Hi-C (BioSample SAMN03283347, B-lymphocyte, Coriell) and CiFi (SAMEA117757461, HG002 LCL) checked in the metadata, Pore-C taken as the same HG002 line; HPRC samples B-lymphocyte (230/234 in the HPRC sample table); CHM13hTERT; mouse spermatocytes | cell type per dataset |
| R5-L193 | why 2,830 pairs | done (C(77,2) - 96 same-chromosome pairs) | written (179bc78), Methods Hi-C | done |
| R5-L229 | Fig. 5 dark grey | done (Fig. 5 rebuilt) | ED7 legend: light grey same chromosome, dark grey acrocentric, pink PAR1 | - |
| R5-L348 | 11.6% vs 3.5% sampling | done | Methods now says why: above the 3.5% connectivity threshold so that queries need few hops (diameter two at 11.6%, any two sequences through at most one intermediate) | response: the PHR call does not use the sampled survey, it uses the complete flank all-against-all at 5 kb |
| R5 code | repository README | done | README.md at the repo root (39fcc58) | - |
| Editor | Data and Code availability, ethics, ED format, Source Data, word count, tracked changes, checklists, third-party rights | D2 drafted (`D2_editor_compliance.md`) | one combined "Data and code availability" (1081), no ethics, ED files are pdf/png | split sections, Zenodo DOI, ethics text (authors), ED as tif |

---

# Referee #1

### R1-M1 — "Concerted evolution is never tested" · L2 (partial) · OPEN

**Verbatim ask.** "It requires that paralogous copies at different ends be more similar than their
divergence times predict, i.e. actively homogenized; high identity alone does not show this, since
recent duplication gives the same signature. The data allow a direct test: duplicon phylogenies
(D4Z4/DUX4L, TUBB8/TUBB8B, OR4F, SEPTIN14) asking whether copies cluster by end or in…"

**What we already have (stronger than we have claimed).** The allele-versus-paralog comparison in
`end-to-end-report/report/04_heterogeneity.md` §"Allele vs paralog distance" is exactly the
homogenisation signature: for each individual with two haplotypes in a multi-arm community, the
allelic distance (maternal vs paternal copy of *the same* arm) is compared with the paralog
distance (to the closest copy on a *different* arm of the same community). If paralogs are closer
than alleles, cross-arm copies are being homogenised faster than alleles diverge — which
high-identity alone cannot produce. Result: alleles closer in 8 of 9 communities (overall
p < 1e-300), and **C7 is the exception with paralogs closer than alleles in 70.5% of individuals
(p = 2e-7)** — i.e. in the rDNA-bearing acrocentric arms, homogenisation has already overtaken
allelic variation. That inversions the reviewer's premise for the strongest community.

`TODO:` promote this from report §04 into the main text as the explicit concerted-evolution test.
`TODO:` per-family version for the four families the referee names (D4Z4/DUX4L, TUBB8/B, OR4F,
SEPTIN14): cross-arm paralog identity vs within-arm allelic identity across the 232 individuals.
Data: `gene_family_copy_counting_analysis.md`, PHR gene lists, `data/chm13.phrs*.bed`.
`TODO:` duplicon phylogeny per family (copies × individuals, NJ with character bootstrap) and
report whether copies cluster **by arm/end** (homogenisation) or **by individual** (drift/descent).
`TODO:` state the dating logic explicitly (see "Perspective" below).

**Perspective on "they look like they exchanged yesterday".** That appearance *is* the prediction of
concerted evolution, so it cannot be evidence against it. What we can deliver is bounds, not dates:
(i) if the homogenised state is shared across all 232 individuals, the last homogenisation predates
the sample's common ancestor, i.e. it is not a recent event in any one meiosis; (ii) the residual
site-level differences between paralogs give a lower bound on the number of homogenisation events
since duplication (each conversion erases differences); (iii) the clock that survives is in the
flanking single-copy sequence and at breakpoints — which is exactly why the pedigree work (R1-M2)
asks about junctions rather than identity. Our module-architecture result (repertoire shared,
orientation conserved at 98.6%, order scrambled) is the expected signature of repeated conversion
acting on a shared module set rather than of one recent duplication.

### R1-M2 — pedigree: exchange vs inherited haplotype · L3 · DONE (finish to L4)

**Verbatim ask.** "The pedigree evidence does not distinguish a new exchange from an inherited
haplotype… An exchange claim needs the tract shown absent from both paternal copies of the recipient
[and: (1) chr5q/chr1p called both father-to-daughter and daughter-to-granddaughter; (2) all three
Fig 5C calls on the same paternal haplotype; (3) identity margin ~1% with comparable dips outside
the called tract]. We ask for the comparison against both parental haplotypes, a genome-wide
distribution of identity margins locating the candidates, a false-positive estimate from permuted
parent-child pairs, and confirmation that each tract lies in an unbroken contig."

**What we did.** Both candidates retracted: chr9q/chr3q was a misassembly of the father's chr9q haplotype 2, chr1p/chr5q a
FastGA seed-frequency artefact. Read-based correction of all four assemblies (318 changes), scan of each transmitted
haplotype against both parental haplotypes (2 Mb query pieces, 18:18), competitive test with all candidates at once
(corrected chr9q h2 graph dice 1.0000, chr3q 0.9985, released chr9q h2 0.9918, chr9q h1 no alignment), Merqury error
k-mers in the 82 runs (outside PAR1: 1 transmitted side, 0 donor side, against 33.8 and 42.4 expected). Letter text:
`02_letter_draft_v1.md`, Points 2-4.

Margin distribution: answered by no longer using margins (Methods, "Why a margin alone cannot identify a donor here") plus
ED7B and the run table. Unbroken contig: moot, no candidate remains (corrected chr9q end is one HiFi contig).
Permuted pairs (perm_pair_scan.sbatch 2889949/2889950): SELF.p vs MOM 13 runs between non-acrocentric ends (226 kb), SELF.m vs DAD 9 (134 kb), true transmissions 0; chr1p/chr5q and chr9q/chr3q reappear. Letter text in 02_letter_draft_v1.md.

### R1-M7 — mouse null and the "zygotene bouquet" claim · L4 · DONE

Inference is at pair resolution (1,135 inter-chromosomal PHR pairs, 1 Mb flanks, 20 kb windows): Spearman ρ = 0.42, 0.61, 0.58 and 0.25 at leptotene, zygotene, pachytene and diplotene, with two-way clustered standard errors over the two arms of each pair (95% CI 0.37-0.47, 0.57-0.66, 0.53-0.62, 0.19-0.30) and a permutation null that shuffles similarity only among PHR pairs of the same arm pair (10,000 permutations; p = 1e-4 at leptotene, zygotene and pachytene, 1.5e-3 at diplotene). The association is elevated at zygotene and pachytene and lowest at diplotene. Zygotene minus pachytene is +0.038 at pair resolution (95% CI 0.009 to 0.067, p = 0.017), but a bootstrap over the 27 chromosome ends does not separate the two stages (95% CI -0.043 to +0.131), so the manuscript does not say "strongest at zygotene". The arm-level Mantel test (344 arm pairs, 10,000 row-and-column permutations; ρ = 0.40, 0.58, 0.63, 0.33, all p <= 1e-4) is kept in Methods as a display only: it discards the variance within arm pairs and puts the peak at pachytene. At 50 kb windows the four stages do not separate.
Source: `notes/M_mouse_stage_ordering.md` (STEP F); manuscript text since commit d9378b9 (abstract, Results, Discussion, Methods). This replaces the earlier entry (arm-level Mantel, peak at pachytene). `TODO:` none, except R1-M6 below.

### R1-M4 / R3-M3 / R3-M4 — random placement, flank-control logic, B/W paradox · L1 · OPEN

`TODO:` reinstate the flanking unique-sequence control in the manuscript **with both metrics**
(B/W 0.027 vs 0.002 at 50 kb; Mantel ρ 0.657→0.520) and state the dilution logic explicitly:
uniform placement attenuates a specific contact by ~1/k per end (~1/k² for PHR–PHR), symmetrically
across community classes, so PHR-window enrichment is a **lower bound** and the artefact hypothesis
predicts the reverse of what we observe.

### R1-M5 / R3-M3 — matched non-subtelomeric duplication control · L0 · OPEN

`TODO:` pericentromeric + interstitial duplications matched on identity, length and copy number,
through the identical pipeline; report whether subtelomeric ρ = 0.66 exceeds the all-SD value.

### R1-M8 — 500 kb right-censoring · L0 · OPEN

`TODO:` re-extract saturated ends with 2–5 Mb flanks; report the censored fraction; restate 3.51 Mb
as a lower bound.

### R1-M9 — gene enrichment on K=187 · L0 · OPEN

`TODO:` rework around the 215 unannotated copies; quantify the SEPTIN14 dependence of the 25-fold
spermatid term; report enrichment conditional on the largest family.

### R1-M6 — mouse p-arm satellite confound · L1 partial · OPEN

`TODO:` satellite-masked (minor/major) mouse flank re-analysis; sensitivity of ρ to masking.

### R1-M10 — comparative frame · DONE

Discussion paragraph "Exchange between non-homologous chromosome ends is not peculiar to humans" with great apes, common bean, yeast, Plasmodium and Aqil 2026; facts checked against the full texts (Hirai 2019 and Freitas-Junior 2000: abstracts). Note: Aqil's subtelomeric result is measured as intra- versus interchromosomal SD density (their Fig. 3c), which the paragraph states.

### R1-M3 — rate vs Lemmers 2010 · L1 partial · OPEN

`TODO:` explicit calculation showing our conclusion (one ancestral arrangement, transmitted) is
consistent with four 4q/10q transfers over human evolution.

### R1 minors

- **m2** scope statement: which analyses are pangenome-wide vs CHM13-anchored. `TODO:`
- **m4** Fig 1A vs 1B disagreement at chr3p/chr8q. `TODO:` reconcile or add a PHR track.
- **m5** distinguish rDNA-driven acrocentric PHRs; restore chrY/14/21 centromere tracks. `TODO:`
- **m6** quantify "concentrated at ends" against a segdup-density null. `TODO:`
- **m7** Fig 4A vertical-axis points; per-assay B/W labelling; pair-inclusion rule. `TODO:`
- **m8** Fig 5 number inconsistencies (PAR1 138 vs 92 kb; 28 kb vs other length). `TODO:` — panels
  were rebuilt; reconcile numbers rather than delete.
- **m11** population-stratified descriptives (length, community membership by superpopulation).
  `TODO:` cheap; our F_ST work already provides the analysis for the differentiation part.
- **m12** engage Xiao 2026 (D4Z4) and Karimian 2024 (telomere length). `TODO:`
- **m13** title: "unorthodox" → ectopic/non-allelic. `TODO:`

---

# Referee #3

- **M1** novelty framing vs Linardopoulou 2005 / Guarracino 2023. `TODO:` framing paragraph.
- **M2** Fig 1A positional-profile test. `TODO:` quantify profile similarity across ends.
- **M3** random assignment could create contacts — see R1-M4. `TODO:` same fix.
- **M4** B/W direction paradox — see R1-M4. `TODO:` same fix.
- **M5** somatic vs meiotic; human meiosis gap. `TODO:` consistent limitation statement. The formal stage comparison is done: see R1-M7 (paired stage contrasts; zygotene and pachytene both elevated, diplotene lowest).
- **M6** 41/48 arms depend on thresholds. `TODO:` threshold sweep for the PHR call (identity,
  window, alignment counts) — data exists.
- **M7** similarity vs order/colinearity. **DONE** — order concordance, orientation, ED3.
- **M8** call pedigree findings candidate exchanges consistently. **DONE** — one structurally
  supported event; recurrence withdrawn.
- **minors** Fig 3 crop at high resolution; define NOR. `TODO:`

---

# Referee #5

- **L86** window-size sensitivity of the 15,668 count. `TODO:` re-run calling at 50 kb.
- **L152** stability of copy-number-aware GO across assemblies. `TODO:`
- **L189** which Hi-C/Pore-C datasets and cell types. `TODO:` explicit Methods table.
- **L193** why 2,830 pairs from 15,668 PHRs. `TODO:` state the filter; 2 h.
- **L229** Fig 5 legend dark-grey exchanges undefined. `TODO:` moot after the panel rebuild —
  re-check the current legend.
- **L348** why 11.6% sampling rather than 3.5%. `TODO:` one paragraph.

---

# Editor's compliance list (not scientific, all mandatory)

`TODO:` Data availability statement; Code availability statement (DOI-minting repository, e.g.
Zenodo); ethics statement; Extended Data as `.jpg/.tif/.eps` (currently PDF) and ≤10 items;
Source Data per figure; final word count in the cover letter; tracked-changes version; updated
Reporting Summary and Code/software checklist.

---

# Flow — the order this actually happens in

**Step 0 (now).** Restore the as-submitted manuscript as the base (`cc7921d`), then re-apply our
seven change-groups as isolated hunks. Reason: referees quote text we deleted (flanking control,
Fig 5 numbers, pattern categories), so a splice must come before any further text editing.

**Step 1 (cheap, high impact — ~3 days total).** R5-L193 filter explanation; R1-m11 superpopulation
descriptives; R1-M2's three completions; R3-M6 threshold sweep; editor compliance statements;
reinstatement of the flank rationale (R1-M4).

**Step 2 (the two heavyweight intellectual asks — ~1 week).** R1-M1 concerted-evolution test
(allele-vs-paralog promoted to main text, per-family trees, dating bounds) and R1-M8 re-extraction
at 2–5 Mb.

**Step 3 (controls that referees treat as decisive — 2–3 weeks).** R1-M5/R3-M3 matched SD control;
R1-M6 satellite-masked mouse; R1-M9 gene-enrichment rework.

**Step 4 (text/figures and the letter).** All figure and minor fixes, then assemble the point-by-point
letter from this file, with tracked changes.

**Step 5 (verification).** `bash compile.sh` → exit 0, `grep -c undefined paper.log` = 0, and
`python3 scripts/ci/audit_response_numbers.py` for every quoted number.

---

# Lane results (2026-10-23) — five parallel lanes, all completed

Notes: `response/notes/{M1_concerted_evolution,M2_pedigree_completions,R5_pairs_filter_and_R3_thresholds,D1_superpopulation_descriptives,D2_editor_compliance,M6_mouse_satellite}.md`

## R1-M1 — concerted evolution · now **L3**, and the answer is negative for the named families

Substrate definitions pinned before any number: **P** = the telomere-anchored PHR window itself (carries the duplicons); **F** = the adjacent 100 kb of *unique* centromere-proximal sequence. Because F's "paralog" pair is two non-paralogous unique loci, F cannot test homogenisation at all — its 0.18 distance is a floor. **Only P is informative.**

Substrate P, alleles vs paralogs: D4Z4/DUX4L paralog-closer 36/85 (0.42, p=0.19); TUBB8/B **0/197** (p=9.96e-60); OR4F 272/1144 (0.24, p=1.08e-73); SEPTIN14 843/3127 (0.27, p=8.25e-152). On the referee's own formulation, within-individual cross-arm copies are **2.22× / 11.45× / 2.95× / 4.57×** farther apart than same-arm copies from *other* individuals. Sketch distances validated against FastGA alignments (Spearman +0.77, p=8e-25, n=120; ordering preserved, sign p=0.0026).

**Conclusion to write up:** no homogenisation signature for these four families at whole-window resolution. This does **not** contradict the paper: the aggregate's single homogenisation signal is community **C7** (paralog closer in 70.5%, p=2e-7), and **none of the four families has a copy on a C7 arm**. The M1 answer is therefore "homogenisation is demonstrated in the rDNA-bearing acrocentrics, and is not detectable in these gene families" — stated with the dating caveat (no exchange is dated; shared state bounds it as pre-dating the individuals' common ancestor).

## R1-M6 — mouse satellite confound · L3, but the stratified result is RETRACTED (void axis)

> The satellite-masked axis is broken (QLEN/QSTART swap at `mouse_satellite_sensitivity.py:706`; 4,228/4,228 records reversed, all derived Jaccard = 0). The "pachytene peak does not survive in satellite-poor windows" claim is withdrawn. What stands: the per-arm satellite FRACTIONS (p-end 0.26-0.99, mean 0.885; q-end 0.004) from annotation, and Corr(satellite, published Jaccard) = +0.790 on the real axis. Original (superseded) text follows.

- p-end flanks are **0.26–0.99 satellite** (38/39 ≥ 0.5, mean 0.885); q-end flanks **0.002–0.008**. The referee is right.
- Major satellite `GSAT_MM` is a real Dfam annotation; **minor satellite is a proxy** (no Mus family in the Dfam library) and the proxy recovers ~0, so "minor satellite does not contribute" is **unmeasured**.
- Stratified: the association **survives in satellite-poor windows** (rho +0.49 to +0.64 at 20 kb, p 0.005–0.025) but the **pachytene peak does not** — the low-satellite subset is flat across stages (0.536 / 0.539 / 0.486 / 0.486).

**MANUSCRIPT CONSEQUENCE (action):** the pachytene-peak framing we added to the Introduction, Results, Fig4c caption and Discussion is a satellite-rich-p-arm phenomenon. It must be qualified: report the whole-flank profile, state that it is dominated by satellite-rich p-arm windows, and report that the satellite-poor subset is flat across stages. This supersedes the "sequence similarity translates into ectopic proximity precisely during the window in which crossovers form" sentence.

## R1-M2 — pedigree completions · **L4-eligible**

Margin distribution: 177,998 windows; only 1.02% have margin > 0; the retained tract sits at the 99.0–99.7th percentile but **558 windows exceed its max margin**, and the withdrawn chr5q/chr1p call sits at 99.1–99.6th — margin does not discriminate (confirms the referee, supports our structure-based argument). Permutation FP: null A p<1e-4; null B genome-wide p<1e-4 but candidate-level p=0.09 (chr9) / 0.32 (chr5). Contig: 23/23 lengths identical, zero N-runs, tract 21,149 bp inside `PAN027.chr9.paternal`.

## R5-L193 + R3-M6 — **answered**

2,830 = C(77,2) − 96 same-chromosome pairs (object identity, not similarity filtering), verified two ways and matching `paper.tex`'s n and ρ. Threshold gate reproduced the published call exactly (15,668 PHRs, 41 arms, all 18,826 region sets identical): consecutive-fail 1–4 → 41 arms; flank 25–400 kb → 41 arms; chromosomes-per-window 2/3–5/6–12/15 → 41/40/38/37; no inter-chr rule → 48 arms (the seven the paper names).

## R1-m11 + editor compliance — **D1 done, D2 drafted**

D1: per-superpopulation PHR count, bp, median length + IQR, community shares, and the 500 kb right-censoring share; superpopulation mapping is repo-local (`slides/.../nearest_same_superpop_mds_distances.tsv`), reproduction gate md5-identical. D2: Data/Code availability, ethics split into attestable vs **AUTHOR TO SUPPLY**, format checklist (ED are 3 items but all `.pdf` → need `.tif/.eps`), and it flags a repo URL inconsistency (`ekg/phrs` vs `pangenome/phrs`).

---

# EVIDENCE INDEX — every claim traceable

Each referee item maps to: a **note** (analysis write-up), the **script(s)** that reproduce it, the
**data artefacts** it writes, and the **version pins** in `response/notes/tool_versions_and_pins.md`.
Nothing in the response or the manuscript should quote a number that is not reachable through this table.

## Referee #1

| item | level | note | script(s) | data artefacts | manuscript |
|---|---|---|---|---|---|
| M1 concerted evolution — topology | L4 | `M1c_duplicon_monophyly.md` (+ superseded `M1_concerted_evolution.md`) | `scripts/cladistics/duplicon_monophyly.py` | `duplicon_monophyly.{tsv,json}` | **to write**: TUBB8B monophyletic, D4Z4/ORF4/SEPTIN14/acrocentric intermixed |
| M1 corroboration — copy enumeration | L3 | `impg_transitivity_copy_enumeration.md` | `scripts/cladistics/impg_copy_enumeration.py` | `impg_copy_enumeration.tsv` | same passage as above |
| M2 pedigree — 3 completions | L4 | `M2_pedigree_completions.md` | `scripts/pedigree/identity_margin_distribution.py`, `permuted_parent_child_fp.py` | `identity_margin_distribution.tsv`, `permuted_parent_child_fp.json` | **to write**: margin distribution, permuted FP, contig check |
| M3 exchange rate vs Lemmers | L1 | — | — | — | **to write**: one sentence, uses the single-event conclusion |
| M4 / R3-M4 multi-mapping + flank control | L1 | `04_flanking_control` patch | — | — | **patch ready**: `response/patches/flanking_control.tex` |
| M5 / R3-M3 specificity | L3 | `M5_matched_sd_control.md` | `scripts/hic/matched_sd_control.py` | `matched_sd_control.{tsv,json}` | **to write**: TEL 0.50 vs INT 0.13, Δ+0.39 p=0.006 |
| M6 mouse satellite | L3 † | `M6_mouse_satellite.md` († stratified result retracted) + `M_mouse_stage_ordering.md` | `scripts/hic/mouse_satellite_sensitivity.py` (void axis), `mouse_stage_profile_disambiguation.py` | `mouse_satellite_sensitivity.json`, `mouse_stage_profile_disambiguation.json` | **to write**: satellite fractions + r=0.79 caveat |
| M7 mouse dependency-preserving null | L4 | `M_mouse_stage_ordering.md` | `mouse_stage_profile_disambiguation.py` | same JSON | written (d9378b9): zygotene and pachytene elevated, CIs, paired contrast, 27-end bootstrap |
| M8 flank censoring | L3 | `M8_flank_censoring.md` | `flank_censoring_sensitivity.py` | `flank_censoring_sensitivity.tsv` | **to write**: 15.8% saturation, lower bound |
| M9 gene enrichment | L3 | `M9_enrichment_dependence.md` | `enrichment_family_dependence.py` | `enrichment_family_dependence.tsv` | **to write**: family dependence, `LOC*`, 9 loci/10 chromosomes |
| M10 comparative frame | L0 | — | — | — | open (literature only) |
| M11 title "unorthodox" | L1 | — | — | — | **to write**: retitle |
| M12 confidence intervals | L4 | `scripts/ci/results_d_m12.json` | `bootstrap_ci_d_m12.py`, `matched_fst_from_blocks.py`, `monte_carlo_null_d_m4.py` | `results_d_m12.json`, `matched_fst_d_m6.tsv` | done in Methods |
| R1-m11 superpopulation descriptives | L2 | `D1_superpopulation_descriptives.md` | `scripts/cladistics/phr_by_superpopulation.py` | `phr_by_superpopulation.tsv` | **to write** |

## Referee #3

| item | level | note | script(s) | data artefacts | manuscript |
|---|---|---|---|---|---|
| M6 PHR-call threshold sensitivity | L3 | `R5_pairs_filter_and_R3_thresholds.md` | `scripts/cladistics/phr_call_threshold_sensitivity.py` | `phr_call_threshold_sensitivity.tsv` | **to write**: gate reproduces 15,668/41 exactly; arm count moves only with the chromosomes-per-window rule |
| M7 similarity vs order | L4 | `05_answers_arm_asymmetry_and_architecture.md` | `arm_module_{architecture,order,orientation}.py`, `peerq3_arm_type_asymmetry.py` | `arm_module_*.tsv`, `peerq3_*.tsv` | written (ED3 + Discussion) |

## Referee #5

| item | level | note | script(s) | data artefacts | manuscript |
|---|---|---|---|---|---|
| L193-195 the 2,830 pairs | L1 | `R5_pairs_filter_and_R3_thresholds.md` | — | — | **to write**: C(77,2) − 96 same-chromosome |
| L86 window-size sensitivity | L0 | — | — | — | open |
| L152 GO stability across assemblies | L0 | — | — | — | open |
| L189 cell types/datasets | L1 | — | — | — | **to write**: Methods table |

## Cross-cutting

| item | note | artefacts | manuscript |
|---|---|---|---|
| data integrity: `chr13_p` missing from vendored PHR BED | `L5_data_reconciliation.md` | `arm_inclusion_audit.tsv` | **patch ready** + recommendation to regenerate |
| pedigree pattern categories | — | — | **patch ready**: `pedigree_pattern_categories.tex` |
| editor compliance | `D2_editor_compliance.md` | — | AUTHOR TO SUPPLY items listed |

† `M6_mouse_satellite.md` carries a retraction header: its satellite-masked axis is void (QLEN/QSTART swap),
so only its satellite **fractions** may be cited.


## New analyses (2026-11) - not yet in the point-by-point table above

| item | note | artefact | status |
|---|---|---|---|
| allelic vs paralogous divergence, cohort scale | `notes/hprc_heterolog_divergence.md` | `scripts/ci/hprc_heterolog_divergence_pairs.tsv` | analysis complete; Methods/Results **to write** |
| community tiers (allelic-like / cohesive / residual) | `notes/community_tier_table.md` | `submission/supporting_material/ED_community_tier_table.tsv` | **patch ready**: `patches/ED_table_community_tiers.tex` |
| acrocentric + PAR treatment (answers the review's only methodological objection) | `notes/community_tier_table.md` | same table | **patch ready**: `patches/response_acrocentric_PAR.tex` |
| exchange rate + transfer size implied | `notes/exchange_rate_estimates.md` | - | analysis complete; Discussion **to write** |
| coalescence times and distributions | `notes/community_coalescence_times.md` | `scripts/cladistics/community_coalescence_communities.tsv` | analysis complete |
| distance-from-telomere profile | `notes/telomere_distance_profile.md`, `notes/telomere_gene_vs_intergenic.md` | `notes/telomere_profile.pdf`, `notes/telomere_end_curves.pdf` | tip zone **withdrawn as unmeasurable**; interior 4-8x stands |
| companion paper (Tan et al. 2026) | `notes/lit_Tan2026_methods_extract.md` | - | full text read; **Methods + references still unobtainable** |
| primate extension | `ROADMAP_analysis_integration.md` section D/F | - | **not started** |

## Retraction (2026-11-17) — supersedes every pedigree-exchange row above

| item | note | artefact | status |
|---|---|---|---|
| the retained chr9q<->chr3q event | `notes/fig5_retraction_and_concerted_evolution_story.md` | corrected DAD assembly + competitive IMPG test (`paper_prep/figures/fig5_concerted/`) | **RETRACTED**; assembly artefact (graph dice 0.994 inside the tract vs 1.0000 outside and 1.0000 corrected) |
| the chr1p/chr5q candidate | `notes/1p5q_resolution.md`, `notes/recent_upstream_updates_20261117.md` | `fastga_chr5_f.summary.tsv` | **RETRACTED**; FastGA `-f32` seed loss |
| no detectable heterolog exchange outside acrocentrics/PARs | `notes/community_tier_table.md` | `submission/supporting_material/ED_community_tier_table.tsv` | **current claim**; ratio 1.00 (C7) and 0.99/1.43 (PARs) vs 3.3-27 elsewhere |
| Fig. 5 | `paper_prep/figures/fig5_concerted/` | `submission/fig/MainFigures/Fig5_concerted_evolution.pdf` | now the concerted-evolution figure; pedigree moved to Extended Data Fig. 7 |
| Methods `-f` sensitivity + assembly check + competitive test | `submission/paper.tex` | BUILD_LOG entry | **applied and built** (exit 0, 0 undefined) |
