# Referee point tracker — verbatim tables

**Purpose.** These tables were presented in a working session on 2026-12-08 and referred
to **by name** in a call transcript. They are reproduced here **exactly as written**, table
cell for table cell, so that a reference in the transcript to "the Referee #1 table", the
"#3 table", the "R5 table" or the "Net outstanding from refs #2-5" list resolves to a
single document with unambiguous content.

**Do not silently reformat.** If a status changes, add a dated line underneath the table
(Style: `2026-12-09: R1-m13 -> DONE (title changed)`) rather than editing a cell. The
verbatim copy is the anchor for the call record; divergence between it and the live
tracker (`response/POINT_BY_POINT.md`) is itself information.

**Basis.** `PEER_REVIEW.md` (authority) read directly, cross-checked against
`submission/paper.tex` at commit `4dd7f1b`. Where a claim could not be confirmed in that
pass it is marked `verify`, not `done`.

---

## Referee #1 — the point-by-point

| point | ask | our answer | state |
|---|---|---|---|
| **M1** | concerted evolution never tested; three possible tests | **all three run**: paralog-vs-allelic divergence (Fig 5b), duplicon copy trees (ED Fig 8), gene-conversion scan; plus the exchange regimes (ED Table 2) | **done** |
| **M2** | pedigree can't separate new exchange from inherited haplotype; compare both parental haplotypes, margin distribution, permuted pairs, unbroken contig | **both candidates withdrawn as artefacts** — chr9q is a released rc-chr1p insertion (corrected rebuild wins at graph dice 1.0000), chr1p/chr5q is FastGA seed loss; competitive table in Fig 5d, pedigree → **ED Fig 7** | **done, and stronger than asked** |
| — M2.1 | chr5q/chr1p called twice, implausible | that double-call was **the artefact signature** | **done** |
| — M2.2 | all three calls on one paternal haplotype | likewise **the diagnostic**, now stated as such | **done** |
| — M2.3 | margin ≤1%, dips outside the tract | margin measured; the 0.1–0.5% margin is **1–5× human pairwise diversity** and cannot resolve genealogy | **done** |
| **M3** | rate conflicts with Lemmers 2010 | no exchange outside obligate regions, so **no population footprint to leave**; rate re-expressed as **R = T_paralog/T_allelic** and 1/(R−1) = 4N_e m (ED Table 2), which cancels μ | **done** |
| **M4** | multi-mapping inflates Fig 4A; flank-control logic; restrict to uniquely mappable | partial Mantel (contact propensity included), matched-duplication contrast, MAPQ≥2 row shown to be **degenerate not counter-evidence**, B/W 0.056 on the final set | **mostly** — the requested **read-level remap simulation** is the one sub-ask I can't confirm exists |
| **M5** | matched non-subtelomeric duplication control | **137 matched SDs**, 357 copies, 272 terms, identical pipeline | **done** |
| **M6** | mouse satellite confound; re-run with satellite excluded | stratified result **retracted** (masked axis void); satellite composition and the zygotene dyadic CI retained | **partial** — needs one sentence stating why the masked rerun is not reported |
| **M7** | dependency-preserving null, bootstrap intervals, explicit Fig 4C test, exclude acro/PAR/C6, neutral wording | D-M4 permutation (0.872 vs 0.677 null, p<10⁻⁴), D-M9 character bootstrap, D-M12 intervals, assortativity χ² p=0.019, causal phrasing removed | **done** |
| **M8** | 2–5 Mb flanks for saturated ends; state censored fraction; per-arm detection power; benchmark vs Ambrosini/PAR1/PAR2/4q-10q/10p-18p; repeat-masked calling | **14,531 of 15,641** terminate inside the flank, **1,110** reach the end (718 acro-p, 388 Xp/Yp, 4 other); 5 Mb rerun; **90-condition spike-in grid**; TE-masked calling **13,946 on 40 arms**, communities ARI 0.70/0.68 | **done — the best-answered point in the set** |
| **M9** | enrichment rests on SEPTIN14; collapse to families; matched comparator | family-level collapse, matched-SD control, **17 of 209 terms** overlap, **15 of 17 through SEPTIN14**, and the ZGA result survives down to **6 DUX4 copies** (every haplotype carries ≥15) | **done, with the weakness stated** |
| **M10** | comparative frame beyond humans | comparative paragraph added (R1-M10) | **done** |
| **m2** | say which analyses are pangenome-wide vs reference-free | 3 explicit statements | **done** |
| **m4** | Fig 1A/1B disagree at chr3p, chr8q | Fig 1a regenerated | **done** |
| **m6** | quantify "concentrated at ends" with a null | **16% of windows, 2.1×**, plus 28 of 29 ends matching the control profile | **done** |
| **m7** | Fig 4A vertical-axis floor, B/W labels per assay, pair inclusion, CiFi non-zero pairs | B/W values now assay-labelled; inclusion stated | **done** |
| **m8** | pedigree text/figure inconsistencies; n=3; chr21p/chr4p artefact | largely **moot** after the retraction, and its logic was vindicated | **done** |
| **m11** | superpopulation descriptives | 9 mentions in the manuscript | **verify** — may be Methods-only, not the descriptive summary asked for |
| **m12** | Xiao 2026 D4Z4, Karimian 2024 telomere length | both cited | **done** |
| **m13** | title: "unorthodox" → "ectopic"/"non-allelic" | **title unchanged** | **OPEN** |

---

## Referee #3 — the serious one: 8 major, 2 minor

Framing: *"its conceptual advance is not yet clear enough for a Nature paper"* — narrow the claims or show the fundamental insight.

| # | ask | our answer | state |
|---|---|---|---|
| **M1** | distinguish **sequence sharing** vs **evidence of ongoing exchange** vs **causal 3D model** | comparative paragraph added; the 3D result is now worded as association; exchange claims withdrawn outside obligate ends | **partial** — the three-way distinction is implicit, never stated as such in one place |
| **M2** | Fig 1A "the same pattern recurs" is untested; align ends by distance-to-telomere, cross-correlate against a null (circular shifts / within-arm permutations) | exactly that test: **28 of 29** ends share the control's positional profile against circular shifts, **p<0.05**; the exception **6p** reaches a single partner; 10 ends share nothing | **done — verbatim compliance** |
| **M3** | randomly assigned multi-mapping reads may create contacts; restrict to uniquely mappable/anchored; aggregate analysis or simulation; control arm type, telomere position, chromosome size, **contact propensity**; account for non-independence | partial Mantel with six covariates **including contact propensity** (0.748→0.684, 0.657→0.619, 0.485→0.370, 0.304→0.260, p<10⁻⁴); matched-duplication contrast; MAPQ≥2 row shown **degenerate not counter-evidence**; arm-type asymmetry tested (p=0.019) | **partial** — the **read-level remap simulation** is the one sub-ask I cannot confirm exists |
| **M4** | B/W: 0.0013 flanks vs 0.028 PHR is a **21-fold** discrepancy that inverts your interpretation | reconciled numerically: **0.0282 vs 0.0013 at 20 kb**, **0.0021** in flanks at 50 kb, **Pore-C 0.056**, Hi-C **0.0705 vs 0.0567**; direction restated as a gradient | **done** |
| **M5** | human maps are somatic, mouse is meiotic; the "zygotene bouquet" is descriptive — test it | formal stage comparison: **zygotene−pachytene −0.0381 [−0.067, −0.009], p=0.017** with dyadic two-way clustering | **done** |
| **M6** | 41-of-48 may be an artefact of five arbitrary thresholds | full grid: identity 95/97/99% → **15,641 / 15,613 / 13,824** (41/40 arms); stop rule 1–4; flank 25–400 kb; chromosomes 2/3/15; **TE-masked → 13,946 on 40 arms**, communities unchanged (ARI 0.70/0.68) | **done** |
| **M7** | Jaccard measures aggregate similarity, **not** whether shared regions occur in the same order/position | module architecture: **98.4%** of 9.6 Gbp in the same telomere-relative orientation, repertoire 0.83 vs 0.57, **order freely reassorted** | **done** |
| **M8** | call them **candidate** exchanges; don't use them as evidence of recurrent genome-wide ectopic recombination | stronger than requested — **withdrawn as artefacts**; ED Fig 7 titled "An assembly error in one paternal haplotype mimics an ectopic exchange" | **done** |
| m1 | Fig 3 margins/bounds at high resolution | Fig 3 UCSC panels added; **`.tif` exports** now built for the journal | **done** |
| m2 | define **NOR** at first use | defined (4 occurrences) | **done** |

---

## Referee #2 and Referee #4 — no substantive asks

Referees **#2 and #4 filed no asks** — both co-reviewed and seconded another report; both remarks-on-code are positive ("well documented"; "useful to the community for adapting definitions of PHR and generating pangenome graphs").

---

## Referee #5 — provenance and thresholds: 6 asks + 1 code ask

| lines | ask | our answer | state |
|---|---|---|---|
| **L86–90** | how sensitive is the PHR count to **window size**? what if 50 kb? | — | **OPEN** — the sensitivity grid covers identity, stop rule, flank length, chromosome count **but not window size**. No 50 kb run exists. |
| **L152–154** | is the copy-number-aware GO/EA an artefact of CHM13's particular duplicon content? how variable are D4Z4 arrays? would 10 copies still give ZGA? | answered concretely: ZGA **stays significant after global Holm down to 6 DUX4 copies**; every haplotype with both ends assembled carries **≥15 at 4q+10q (median 46)**; plus the matched-SD control and family-level collapse | **done — answered better than asked** |
| **L189–191** | source and **cell type** of the human Hi-C/Pore-C data — are they germ cells? | stated explicitly: "All human contact maps come from somatic cell lines, **none from germ cells**"; HG002 Hi-C/Pore-C/CiFi from **GM24385**, other HPRC from LCLs, CHM13 Hi-C from **CHM13hTERT** | **done** |
| **L193–195** | 15,000+ PHRs but only **2,830 pairs** — what was filtered? | **2,830 = C(77,2) − 96**, given in context of the 466² ordered-pair space | **done** |
| **L229–230** | Fig 5 legend: what are the dark grey inter-chromosomal exchanges? | panel moved to ED Fig 7 and the swatch renamed **"9q/3q artefact"** — the question is now moot in the best way | **done** |
| **L348–351** | why sample **11.6%** of pairs when 3.5% gives 99.99% connectivity? | answered: sampling beyond connectivity threshold so **queries need few transitive hops** | **done** |
| code | README describing **repo directory structure** and how to run the code | — | **verify** — I haven't confirmed a repo-root structural README exists |

---

## Net outstanding from refs #2–#5

**Real, and cheap to close**

1. **R5-L86: 50 kb window sensitivity.** Genuinely unanswered, and now the most conspicuous gap because everything around it *is* answered. With her reverse-scheme and `--queries` machinery in place, one 50 kb pass on a PHR-bearing subset gives the number.
2. **R3-M1: state the three-way distinction explicitly** — sequence sharing ≠ evidence of exchange ≠ causal 3D model. One paragraph, most naturally at the start of the Discussion. Right now a careful reader has to assemble it.
3. **R3-M3: read-level remap simulation.** Confirm whether Andrea's `final33_contact` work covers it; if not, it is a bounded job (remap the matched assembly, report mis-assignment against Jaccard).
4. **R5 code README** — verify or write.
5. **Fig 3 bounds / NOR** — done, no action.

**One number that still disagrees with itself**

The flanking control reads **0.655 / 0.525** in the manuscript (line 1289) but **0.475 / 0.448** in Andrea's `clean28_contact/flank/` rerun. Same quantity, two values. The gradient conclusion survives either way, but only one can be printed.

**Worth noting for the letter:** referee #3's M2 (circular-shift profile test) and #5's L152–L154 (DUX4 copy-number dependence) are the two places where we did exactly what was asked and can say so in one line each. R3-M8 is the place where we went further than asked and the letter should claim credit for it — a referee asked us to soften a claim and we found the claim was wrong in a second, independent way.

---

## Companion: where the repo stood at the same moment

- **`4dd7f1b`** (Andrea, 2026-12-08), `0 0` against `origin/main`, working tree clean.
- **Build: exit 0, 0 undefined**, `paper.pdf` 3.18 MB.
- 15,668 → **15,641** applied to the headline; residue remains (see Outstanding).
- Since our last push, Andrea has landed **~135 commits** across four workstreams: the final-PHR-set reruns (3D, ontology, Fig 4A/B, ED1), R1-M8 detection power, the pedigree v1.3.1-patch1 package, and ED `.tif` exports.

2026-12-12: the live tracker `response/POINT_BY_POINT.md` was removed (user); `response/RESPONSE_LETTER.md` holds every answer. Last version of the tracker at 4c9d5af.
