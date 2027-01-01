# Humanization (reader-mind) pass — manuscript clarity audit

**Branch:** `humanization-pass`  
**Base:** `907278b` (main, 2026-12-20)  
**Prompt:** `response/notes/readability_edit_prompt.md` — applied verbatim  
**Run:** 2026-12-20 · workflow `d26fd6bf-ae05-42d7-bcca-78b160e84d79` · 15 read-only `reviewer` children  
**Edits applied:** none. `submission/paper.tex` is untouched; this file is the only addition.

**Quote QA:** of the 372 `QUOTE` strings, 369 match `paper.tex` verbatim after whitespace
normalisation; 3 are near-verbatim paraphrases (L220-221 `marked by characteristic subtelomeric
duplicons...`, L511-513 `a 0.15\% difference in dice...`, L693-695 `The seven arms without PHRs in b
show no partner...`). Use the `LINE(S)` to find the sentence in those three cases.

## Method

One child per manuscript component, each given the stored readability prompt plus one slice of
`submission/paper.tex` (line ranges below; +/-60 lines of context allowed). Each returned, per flag:
`LINE(S)` / `QUOTE` / `READER-MIND` (the question the sentence raises) / `SEVERITY` / `FIX`
(suggested `OLD:` / `NEW:`). Flags are clarity gaps only — no claim, number, citation, label or
qualification is changed. Severity: **blocker** = a careful reader trips; **minor** = a beat of hesitation.

**Totals: 372 flags — 83 blockers, 289 minor.**

| slice | lines | words | flags | blockers | minor |
|---|---|---:|---:|---:|---:|
| `abstract_intro` — Abstract + Introduction | 60–124 | 766 | 20 | 7 | 13 |
| `survey_communities` — Results: whole-genome survey and community structure | 125–232 | 1264 | 28 | 6 | 22 |
| `enrichment_pop` — Results: functional enrichment and population structure | 233–329 | 1253 | 27 | 7 | 20 |
| `contact` — Results: subtelomere similarity and physical proximity | 330–406 | 1497 | 29 | 6 | 23 |
| `homogenization_terra` — Results: homogenization and TERRA promoter | 407–485 | 1474 | 27 | 6 | 21 |
| `pedigree` — Results: direct test for exchange in the pedigree | 486–532 | 692 | 19 | 5 | 14 |
| `discussion` — Discussion | 533–650 | 1778 | 31 | 6 | 25 |
| `main_legends` — Main figure legends | 677–787 | 1193 | 21 | 4 | 17 |
| `m_survey` — Methods: survey, exclusions, alignment and PHR detection | 788–926 | 2210 | 30 | 5 | 25 |
| `m_homog` — Methods: terminal CpG island, tests of homogenization, community detection, enrichment | 927–1100 | 2729 | 30 | 5 | 25 |
| `m_clustering` — Methods: clustering, contact controls, alignment-free check, Hi-C pipeline, simulation | 1101–1258 | 2816 | 31 | 14 | 17 |
| `m_popgen` — Methods: population differentiation, mouse pipeline, pedigree windows | 1259–1437 | 3101 | 30 | 3 | 27 |
| `data_code` — Methods: Data availability and Code availability | 1438–1473 | 262 | 10 | 1 | 9 |
| `ed_legends` — Extended Data figure legends | 1474–1663 | 1700 | 28 | 5 | 23 |
| `ed_tables` — Extended Data tables | 1664–1742 | 732 | 11 | 3 | 8 |

## What the pass exposes — overview

The manuscript is still readable; the pass did not find passages that are incomprehensible. What it
found is a consistent set of local failures that a copy-editing pass can fix without touching a claim:

1. **The load-bearing quantities are named before they are defined.** "the ratio" is used for the
   paralogous/allelic divergence ratio, for the within-/outside-community comparison ratio, and for
   the exchange-regime table's ratio — in one paragraph (`homogenization_terra` L415; `discussion`
   L578-580; `ed_tables`; Fig 4a legend). "three regimes" is named in no main-text sentence; the
   labels (complete mixing / cohesive / facultative) live only in Fig. 4a's caption.
2. **Antecedent and anaphora failures over long clauses**: "match it", "above this threshold",
   "the ordering", "the two counts", "that exchange", "These SEPTIN14-associated copies", "Their
   annotated gene copies". The reader scrolls back a sentence or two to resolve each one.
3. **Numbers without their unit or referent**: "contribute 143" (of what), "the 211" before the 211
   has been introduced, "21 of the 211 terms are among them" (them = the 288 control terms),
   2,830 "pairs of arm copies" vs 803 "pairs of arms" vs 820 "arm pairs" for the same statistics,
   "0.748" for CHM13 that was 0.673 in the previous paragraph, unlabelled numbers in legends.
4. **Stacked parentheses and run-on sentences**: the 80-word PHR-calling sentence; the ~120-word
   partial-Mantel sentence; the ~100-word B/W sentence; the Fig. 3b and ED legend parentheticals.
5. **Terms used before they exist for the reader**: "inter-community similarity" before communities;
   "C3 and C8" before any community other than C6; "arm type" before p/q; "high-identity",
   "DUX4L", "within-collection q", "community-restricted arms", "drawn families".
6. **Patch scars from the rapid editing sweeps**: fronted modifiers and dangling comparatives such
   as "With the divergence of an arm pair pooled over its alignment records, ... C5 is not either
   (1.365% inside against 1.31% outside)"; "With the median divergence of Extended Data Table 1,
   C5 is not either". These are the clearest single-silhouette locations for the copy-editor.
7. **Figure legends read standalone**: legends carry "the same X", "the line", "the PAR1 label",
   "in parentheses" with no antecedent inside the legend; two numbers arrive unlabelled; the Fig 4a
   legend forward-refers to regime labels without naming the regimes.
8. **Naming drift**: "heterologous" vs "non-homologous", "within-collection" vs "within-family",
   "neighbourhood" (British) in an otherwise American-spelling manuscript.

Many flags are the same sentence seen twice from two slices (e.g. the ratio paragraph, the 2,830/803
pair counts, the regime caption). The deduplicated set is smaller than the raw flag count.

## Blocker index

All `SEVERITY: blocker` items, by slice (line, quote). Full detail incl. reader-mind question and
suggested fix in the per-slice sections below.


### abstract_intro — Abstract + Introduction (lines 60–124)

- **L62** — but as similar as alleles in the acrocentric short arms and PAR1
- **L64–65** — the terminal 10\,kb are less divergent in 181 of 187 pairs of arms
- **L65** — Their annotated gene copies come mostly from a few gene families amplified
- **L109** — Two advances now make this view possible.
- **L73–75** — but finds no exchange between non-homologous ends outside the acrocentric short arms and
- **L118** — measure how that sharing is organized into sequence communities, and then ask whether ends that share sequence have exchanged it repeatedly
- **L75–77** — rather than detectable as individual events within a family.

### survey_communities — Results: whole-genome survey and community structure (lines 125–232)

- **L148** — sequence above this threshold, and the seven arms without PHRs (below) share none in their terminal
- **L145–146** — the telomere match it (correlation with the control profile against circular shifts, $p < 0.05$,
- **L154–158** — and called a PHR from the telomere inward to the last 5\,kb window that contained at least five alignments
- **L194–195** — (Fig.~\ref{fig:fig2}b, left), with exact agreement on 12 of the 15 communities.
- **L197** — We do not interpret the ordering as an evolutionary tree.
- **L211–213** — For 21 of these arrays, in seven individuals whose complete arrays were also counted on spanning nanopore reads, the two counts agree within one unit in 17,

### enrichment_pop — Results: functional enrichment and population structure (lines 233–329)

- **L306-308** — ratios 1.14--1.52, with AFR--EAS +0.172 versus +0.148 and AFR--EUR +0.140 versus +0.124
- **L256** — only 21 of the 211 PHR terms are among them
- **L278-280** — These SEPTIN14-associated copies also contribute septin and cytokinesis functions
- **L322-325** — Within non-Africa, all six values lie below their genome-wide values, the EAS--EUR and EAS--SAS intervals exclude them
- **L246-248** — and the eight that are the largest contributor to at least one enriched term (DUX4, SEPTIN14, WBP1L, RPL23A, DDX11, WASHC1, CIC and IL9R) contribute 143.
- **L304-306** — Hudson fixation index ($F_{ST}$) between African (AFR) and each non-African superpopulation
- **L317** — The aggregate conceals how uneven that is.

### contact — Results: subtelomere similarity and physical proximity (lines 330–406)

- **L342, 346** — `over the 2,830 pairs of arm copies on different chromosomes`
- **L362** — `over all 820 arm pairs at 50\,kb, the pair set of the corrected values`
- **L373–374** — `PHRs exceed the controls by $+0.227$ and $+0.235$ in Pore-C at 20 and 50\,kb`
- **L366–370** — `652 in CHM13 (37 arms, because 13q has no contact with any other arm in CHM13 Hi-C at 50\,kb`
- **L385–405** — `The same within-community enrichment holds in the HG002 CiFi contact map`
- **L387** — `We compared stage-resolved Hi-C from inbred C57BL/6 (B6) spermatocytes mapped to a combined B6`

### homogenization_terra — Results: homogenization and TERRA promoter (lines 407–485)

- **L415** — `and the ratio separates three regimes, which Fig.~\ref{fig:fig4}a labels complete mixing (ratio 1.0)`
- **L415** — `from arms outside the community (ratio 0.47 in C11 to 0.95 in C5)`
- **L415** — `With the median divergence of Extended Data Table~\ref{tab:community_tiers}, C5 is not either (1.365\% inside against 1.31\% outside).`
- **L452, 471--472** — `the CpG island at the exchange junction is the CpG-island class of TERRA promoter`
- **L417** — `In these pairs terminal sequence was copied between chromosomes after the interior was duplicated`
- **L464--466** — `and the element is bound in vivo by active RNA polymerase II \cite{Nergadze2009} and sits next to a CTCF/cohesin site`

### pedigree — Results: direct test for exchange in the pedigree (lines 486–532)

- **L498-499** — `From PAN010 (grandmother) to PAN027 (8 runs, 190\,kb) and from PAN027 to PAN028 (granddaughter)`
- **L495-497** — `non-homologous chromosomes are PAR1 (138\,kb) and acrocentric short arms (20 runs, 348\,kb), and`
- **L510-511** — `The chr3-like character of the terminus is real, but it`
- **L501** — `In both assembly releases the terminal 62\,kb of the chr9q haplotype 2 of PAN011`
- **L515-517** — `while one of his own chr9q copies lacks the sequence shows that a non-homologous end can carry a block`

### discussion — Discussion (lines 533–650)

- **L578, 580** — "With one value per pair of arms, paralogs are 1.8-fold more diverged than alleles within 10\,kb of the telomere, against 6.3-fold beyond."
- **L535–536** — "conversion tracts pass from parent to child. Within a single family the exchange is not visible, and three transmissions in one pedigree show none outside PAR1"
- **L575–576** — "That makes it a candidate participant in the exchange we quantify, although it does not demonstrate that exchange occurs within it."
- **L609** — "Our data do not test these functions. If they hold, PHRs provide both"
- **L618–620** — "reproduce two of the three shortest ends of that study, 12p and 17p ranking first and fourth of 39 ends without the acrocentric short arms and the sex chromosomes and 20q tenth, b
- **L621–622** — "Our telomeres come from lymphoblastoid cell lines, whose telomere lengths do not represent those of primary tissue"

### main_legends — Main figure legends (lines 677–787)

- **L750–753** — "(contacts between different sequences of the matrix balanced by iterative correction and eigenvector decomposition (ICE), normalized by PHR region length"
- **L745** — "at the PHRs' exact coordinates in the same HG002 Pore-C map at 20 kb"
- **L712–714** — "(same community palette as in b), and the communities occupy distinct regions of the layout."
- **L773** — "Ratios and regime labels as in the Results and Extended Data Table~\ref{tab:community_tiers}."

### m_survey — Methods: survey, exclusions, alignment and PHR detection (lines 788–926)

- **L848–850** — "and at each candidate join we counted the ONT and HiFi reads of the same individual"
- **L853–855** — "whose joins are correct: in 23 an internal telomeric array followed by TAR1"
- **L851–852** — "In 30, no ONT read crosses the join, 0 to 445 kb from the terminal telomere (median 57 kb)"
- **L832–833** — "the profile matches 31, 30 and 28 of the 39 ends, and 2 of the ends with sharing do not match it"
- **L884–885** — "on three other arms (1p, 4q and Xq), which stop by 615\,kb"

### m_homog — Methods: terminal CpG island, tests of homogenization, community detection, enrichment (lines 927–1100)

- **L963–966** — `spaced copies per window) in 20 haplotypes sampled across superpopulations`
- **L965** — `or, for the 11 drawn families and the acrocentric short-arm repeat in which fewer than 8 haplotypes`
- **L1044** — `with the copy-number-aware background described above`
- **L1096–1097** — `recovered 210 of the 211 PHR terms among their 212`
- **L1010–1012** — `the exponential of minus the distance divided by the median distance`

### m_clustering — Methods: clustering, contact controls, alignment-free check, Hi-C pipeline, simulation (lines 1101–1258)

- **L1134-1138** — "similarity-contact correlation on the PHR pairs that found controls (100 of 357 in CHM13, 215 of 734 in"
- **L1134-1138** — "For the duplication control we drew pairs of segmental duplications from the same genome"
- **L1135-1136** — "both loci at least 1 Mb from chromosome ends and outside acrocentric short arms (interstitial and"
- **L1119** — "19p) are recovered in 0.1\% and 5.6\% of replicates."
- **L1151** — "The most shared ends are chrYp (0.943), the acrocentric short arms (chr13p 0.916, chr22p 0.912, chr15p 0.904"
- **L1165-1166** — "The k-mer PHRs lay on the same 41 arms, plus 5--10\,kb next to the telomere on 371 chr8q"
- **L1218** — "As a comparison window of mostly unique sequence we repeated the calculation on"
- **L1212-1215** — "partition, and summarized the contrast as $B/W$, the mean contact of"
- **L1242** — "the bins that received at least 20 simulated reads, whose simulated reads return to their own chromosome in at least 95\% of cases"
- **L1237** — "length, base qualities and mismatch positions of a random real read of the same mate, with random bases over its 5$'$ soft clip"
- **L1249** — "is the sum of the lower or upper bounds over all pairs of ends on different chromosomes divided by the sum"
- **L1113** — "arm-level matrix as the mean pairwise Jaccard distance from the full matrix of all 15,641 PHRs against each other"
- **L1117-1118** — "The five acrocentric short arms are recovered in every replicate, and so is their grouping with 4p."
- **L1152-1153** — "seven arms on which the alignment caller found no sharing rank low on the same list: chr3p last of 48,"

### m_popgen — Methods: population differentiation, mouse pipeline, pedigree windows (lines 1259–1437)

- **L1336** — `haplotype the length that its other haplotype lacked`
- **L1292–1293** — `lie on the centromere-side ends of all 19 autosomes and chrX and on the q-arm ends of chr8, chr9,`
- **L1363** — `so an exchange and a shared family member can both produce a non-homologous`

### data_code — Methods: Data availability and Code availability (lines 1438–1473)

- **L1458–1459** — `The changes we made to`

### ed_legends — Extended Data figure legends (lines 1474–1663)

- **L1622** — At this locus it comes from an assembly
- **L1622** — his chr3q (haplotype 2 in 7 and haplotype 1 in 3 of the 10 tract windows
- **L1626** — Whole-genome comparison of that transmitted haplotype (middle track)
- **L1567–1568** — chromosome ends (3p, 11q, 14q and 18q have no such partner), sorted, the divergence of its closest partner on another chromosome (in parentheses).
- **L1568** — Solid line, per-end median (0.54\%).

### ed_tables — Extended Data tables (lines 1664–1742)

- **L1671–1679** — "The ratio column is internal paralogous divided by allelic, and 1.0 means"
- **L1713–1714** — "Its coalescence time equals that of two alleles at the same loci"
- **L1704–1705** — "C7 (acrocentric short arms), C15 (PAR1) and C14 (PAR2), in bold, are known exchange systems"


---

## Full findings by slice

Each block is the child's output, verbatim.


### abstract_intro — Abstract + Introduction (lines 60–124) — 20 flags (7 blocker, 13 minor)

- LINE(S): 62
- QUOTE: but as similar as alleles in the acrocentric short arms and PAR1
- READER-MIND: Which regions does "in the acrocentric short arms and PAR1" attach to — the copies we are measuring, or the alleles we are comparing them with? The reader has to re-parse to learn that the *copies* there are allele-like, not that the alleles there are special.
- SEVERITY: blocker
- FIX: OLD: "but as similar as alleles in the acrocentric short arms and PAR1" / NEW: "but in the acrocentric short arms and PAR1 they are as similar as alleles" (can be combined with the PAR1 gloss below)

- LINE(S): 64–65
- QUOTE: the terminal 10\,kb are less divergent in 181 of 187 pairs of arms
- READER-MIND: Less divergent than what? The comparison ("than the interior") is missing, so the reader must reconstruct the contrast from "in the interior" three clauses earlier. Also "pairs of arms" arrives when the sentence has been talking about copies.
- SEVERITY: blocker
- FIX: OLD: "the terminal 10\,kb are less divergent in 181 of 187 pairs of arms" / NEW: "the terminal 10\,kb are less divergent than the interior in 181 of 187 pairs of arms"

- LINE(S): 65
- QUOTE: Their annotated gene copies come mostly from a few gene families amplified
- READER-MIND: Whose genes? "Their" points back to "pairs of arms" / "the terminal 10 kb", while the enrichment is computed on the community regions, and the sentence jumps from divergence to gene content with no bridge.
- SEVERITY: blocker
- FIX: OLD: "Their annotated gene copies come mostly from a few gene families" / NEW: "The annotated gene copies in these regions come mostly from a few gene families"

- LINE(S): 109
- QUOTE: Two advances now make this view possible.
- READER-MIND: "This view" was last called "this picture" (the old, heterogeneous evidence) and only the tail of the previous sentence names what is wanted ("a uniform map of exchange across all chromosome ends"). The reader can easily take "this view" to mean the picture just criticized.
- SEVERITY: blocker
- FIX: OLD: "Two advances now make this view possible." / NEW: "Two advances now make such a uniform map possible."

- LINE(S): 73–75
- QUOTE: but finds no exchange between non-homologous ends outside the acrocentric short arms and
- READER-MIND: Does "no exchange … outside X and Y" mean "none outside X, and none outside Y"? The reader has to decide whether "outside" scopes over the union of the two exceptions, and the sentence then runs on into the assembly-error clause.
- SEVERITY: blocker
- FIX: OLD: "no exchange between non-homologous ends outside the acrocentric short arms and the pseudoautosomal regions, and an assembly error at one paternal chromosome end mimics such an exchange." / NEW: "no exchange between non-homologous ends except in the acrocentric short arms and the pseudoautosomal regions. An assembly error at one paternal chromosome end mimics such an exchange."

- LINE(S): 118
- QUOTE: measure how that sharing is organized into sequence communities, and then ask whether ends that share sequence have exchanged it repeatedly
- READER-MIND: One sentence carries three aims, two of them nested inside a second "whether" clause, mixing what was done with what was then asked. The reader loses the list structure before reaching "whether they also lie close together in the nucleus".
- SEVERITY: blocker
- FIX: OLD: "to map inter-chromosomal subtelomeric sharing without chromosomal partitioning, measure how that sharing is organized into sequence communities, and then ask whether ends that share sequence have exchanged it repeatedly rather than duplicated it independently, and whether they also lie close together in the nucleus." / NEW: "to map inter-chromosomal subtelomeric sharing without chromosomal partitioning and to measure how that sharing is organized into sequence communities. We then ask whether ends that share sequence have exchanged it repeatedly rather than duplicated it independently, and whether they also lie close together in the nucleus."

- LINE(S): 75–77
- QUOTE: rather than detectable as individual events within a family.
- READER-MIND: The "rather than" is bolted onto "whose maintenance is ancient and recurrent", so the reader cannot tell whether "detectable as individual events" contrasts with the maintenance, the architecture, or the results.
- SEVERITY: blocker
- FIX: OLD: "whose maintenance is ancient and recurrent, rather than detectable as individual events within a family." / NEW: "whose maintenance is ancient and recurrent rather than manifest as individual events within a family."

- LINE(S): 68–69
- QUOTE: with similar sequences, which remains after we subtract the contacts expected
- READER-MIND: "Which" sits immediately after "similar sequences", so the first reading is that the *sequences* remain after subtraction. Only the verb ("remains") redirects it to the proximity.
- SEVERITY: minor
- FIX: OLD: "with similar sequences, which remains after we subtract the contacts expected from misplaced reads" / NEW: "with similar sequences, a preference that remains after we subtract the contacts expected from misplaced reads"

- LINE(S): 61
- QUOTE: Copies on different chromosomes are six times more divergent than alleles
- READER-MIND: Copies of what? The previous sentence talked about chromosome ends and shared sequence; the noun "copies" has no stated source, and "alleles" is likewise unanchored.
- SEVERITY: minor
- FIX: OLD: "Copies on different chromosomes are six times more divergent than alleles" / NEW: "Shared copies on different chromosomes are six times more divergent than alleles"

- LINE(S): 62, 72–73
- QUOTE: the obligate X-Y crossover in PAR1, the pseudoautosomal region shared by the X and Y chromosomes
- READER-MIND: PAR1 is used at line 62 before this gloss, so the first appearance of the symbol in the abstract is undefined; the gloss then arrives mid-sentence, splitting "crossover … during male meiosis".
- SEVERITY: minor
- FIX: gloss at first use: OLD: "in the acrocentric short arms and PAR1" / NEW: "in the acrocentric short arms and in PAR1, the pseudoautosomal region of the X and Y chromosomes"; and at L72–73: OLD: "the obligate X-Y crossover in PAR1, the pseudoautosomal region shared by the X and Y chromosomes, during male meiosis" / NEW: "the obligate X-Y crossover in PAR1 during male meiosis"

- LINE(S): 100
- QUOTE: and the DUX4 gene it contains, normally
- READER-MIND: "It" follows immediately after "the 10q26 array", so the reader has to decide whether DUX4 sits in the 10q26 or the 4q35 array; the stacked appositive also interrupts the clause.
- SEVERITY: minor
- FIX: OLD: "and the DUX4 gene it contains, normally silenced, is reactivated in diverse cancers" / NEW: "and the normally silenced DUX4 gene within this array is reactivated in diverse cancers"

- LINE(S): 84
- QUOTE: These duplicated blocks harbour subtelomeric copies of gene families
- READER-MIND: The previous sentence named two domains — a chromosome-specific proximal region and a distal zone of shared repeats. Which set of blocks are "these duplicated blocks"?
- SEVERITY: minor
- FIX: OLD: "These duplicated blocks harbour subtelomeric copies of gene families" / NEW: "These shared repeats harbour subtelomeric copies of gene families"

- LINE(S): 70–71
- QUOTE: but there the shared sequence is mostly satellite DNA next to the centromere
- READER-MIND: Shared between which ends, and why does its being satellite DNA matter? A hint of the contrast ("unlike the human maps") would tell the reader why the mouse case is raised at all.
- SEVERITY: minor
- FIX: OLD: "but there the shared sequence is mostly satellite DNA next to the centromere" / NEW: "but there the sequence shared by proximal ends is mostly satellite DNA next to the centromere"

- LINE(S): 89
- QUOTE: We call such exchange between non-allelic copies, by crossing-over or gene conversion, unorthodox recombination
- READER-MIND: The preceding clause listed the mechanisms as "translocation and gene conversion"; the definition now lists "crossing-over or gene conversion". The reader cannot tell whether "such exchange" covers translocation.
- SEVERITY: minor
- FIX: OLD: "We call such exchange between non-allelic copies, by crossing-over or gene conversion, unorthodox recombination" / NEW: "We call such exchange between non-allelic copies, whether by crossing-over or gene conversion, unorthodox recombination"

- LINE(S): 103
- QUOTE: Unbalanced subtelomeric rearrangements are also a recurrent cause of
- READER-MIND: "Also" what — also a consequence of ectopic exchange, or also at particular chromosome ends (the paragraph's announced topic)? And "unbalanced" presupposes a balanced counterpart never introduced here.
- SEVERITY: minor
- FIX: OLD: "Unbalanced subtelomeric rearrangements are also a recurrent cause of intellectual disability" / NEW: "Such rearrangements are also a recurrent cause of intellectual disability when unbalanced"

- LINE(S): 106
- QUOTE: bacterial artificial chromosome (BAC) and half-yeast artificial chromosome (half-YAC) clones
- READER-MIND: A parenthesis inside a parenthesis, with the citation also inside it; the reader must track three levels of nested brackets across a 4-line sentence.
- SEVERITY: minor
- FIX: split the evidence list with semicolons and move the citation outside the parenthetical: OLD: "(fluorescence in situ hybridization [FISH], bacterial artificial chromosome (BAC) and half-yeast artificial chromosome (half-YAC) clones, monochromosomal hybrids, and complete-assembly studies" / NEW: "(fluorescence in situ hybridization; bacterial artificial chromosome and half-yeast artificial chromosome clones, monochromosomal hybrids; and complete-assembly studies"

- LINE(S): 115
- QUOTE: Our analyses of heterologous acrocentric chromosomes and complete assemblies
- READER-MIND: The paragraph announced "Two advances" and listed two assemblies; this sentence then opens with our own prior analyses, which reads like a third advance. "Heterologous" is also new jargon where the paper elsewhere says "non-homologous", and "their short arms" spans both chromosome types.
- SEVERITY: minor
- FIX: OLD: "Our analyses of heterologous acrocentric chromosomes and complete assemblies of human Robertsonian chromosomes established that their short arms recombine through shared pseudo-homolog regions (PHRs)" / NEW: "We had previously shown, from analyses of non-homologous acrocentric chromosomes and complete assemblies of human Robertsonian chromosomes, that their short arms recombine through shared pseudo-homolog regions (PHRs)"

- LINE(S): 119–120
- QUOTE: PHR calling, the sequence communities, population structure and the tests of homogenization compare
- READER-MIND: The reader lands on a list of analysis names with no statement of what the paragraph is doing (saying which analyses are reference-free and which use CHM13), and then meets "465 assemblies" after only "232 individuals" was given — 2 × 232 = 464, so the extra assembly is unexplained.
- SEVERITY: minor
- FIX: OLD: "compare the 465 assemblies with one another, without a reference." / NEW: "compare the 465 assemblies (the 464 HPRCv2 haplotypes and CHM13) with one another, without a reference."

- LINE(S): 122–123
- QUOTE: analyses use the assembly of the genome whose contacts were measured.
- READER-MIND: The singular "the genome" is odd when several contact maps (human somatic, mouse meiotic) are in play; the reader is unsure whether this names one genome or states a general rule for each dataset.
- SEVERITY: minor
- FIX: OLD: "The contact analyses use the assembly of the genome whose contacts were measured." / NEW: "Each contact analysis uses the assembly of the genome in which the contacts were measured."

- LINE(S): 118
- QUOTE: map inter-chromosomal subtelomeric sharing without chromosomal partitioning
- READER-MIND: "Partitioning" comes with no hint of what is being partitioned; a reader who has not reached the Methods cannot tell whether this means not splitting by chromosome class or not splitting the alignments.
- SEVERITY: minor
- FIX: OLD: "without chromosomal partitioning" / NEW: "without partitioning the ends by chromosome"


### survey_communities — Results: whole-genome survey and community structure (lines 125–232) — 28 flags (6 blocker, 22 minor)

## Diagnosis

The slice is dense and mostly well-connected, but three problems recur:

1. **Damaged anaphora across long clauses** — "match it", "above this threshold", "the ordering", "the two counts", "that exchange". Each forces the reader to scroll back over a full sentence (or into the introduction) to find the referent; two of them resolve to a *distance* or a *seed count* rather than the intended object.
2. **Compressed/stacked syntax** — the PHR-calling sentence (L154–158) is ~80 words with three stacked modifiers and an elliptical "that did not"; "seven 7q PHRs one component each"; "10 p--p pairs".
3. **Terms used before they exist for the reader** — "inter-community similarity" before Leiden defines communities, "C3 and C8" before any community label other than C6 has appeared, "arm type" before p/q is named, plus unexplained "high-identity", "the 31 PHRs", "DUX4L", "enriched neighbourhood".

## Flags

- LINE(S): 148
- QUOTE: sequence above this threshold, and the seven arms without PHRs (below) share none in their terminal
- READER-MIND: Which threshold? The nearest cited number is "within 5 Mb of the telomere", which is a distance; the actual thresholds (≥95% identity, the control profile, p<0.05) live in Methods.
- SEVERITY: blocker
- FIX: OLD: The other 9 ends share no sequence above this threshold, / NEW: The other 9 ends share no sequence with another chromosome within 5\,Mb of the telomere,

- LINE(S): 145–146
- QUOTE: the telomere match it (correlation with the control profile against circular shifts, $p < 0.05$,
- READER-MIND: What does "it" point at? The reader has to jump back over "with sharing highest in the windows next to the telomere and falling inward" to reach "the same positional profile".
- SEVERITY: blocker
- FIX: OLD: the telomere match it (correlation with the control profile / NEW: the telomere match that profile (correlation with the control profile

- LINE(S): 154–158
- QUOTE: and called a PHR from the telomere inward to the last 5\,kb window that contained at least five alignments
- READER-MIND: One 80-word sentence stacks a parenthetical, a "without" clause, a relative clause, an appositive and a trailing participle; the final "that did not" leaves the reader to reconstruct "did not contain five alignments from each of at least two chromosomes".
- SEVERITY: blocker
- FIX: OLD: chromosomes, and called a PHR from the telomere inward to the last 5\,kb window that contained at least five alignments from each of at least two chromosomes, which may include its own, at $\geq 95\%$ identity, bridging up to three windows that did not (Methods). / NEW: chromosomes. We then called a PHR from the telomere inward to the last 5\,kb window that contained at least five alignments from each of at least two chromosomes (which may include the flank's own) at $\geq 95\%$ identity, bridging up to three windows that did not meet these criteria (Methods).

- LINE(S): 194–195
- QUOTE: (Fig.~\ref{fig:fig2}b, left), with exact agreement on 12 of the 15 communities.
- READER-MIND: Agreement between UPGMA and what? Leiden is four sentences back and the sentence names no partner; the Methods version (L1105) says "exact agreement with 12 of the 15 Leiden communities".
- SEVERITY: blocker
- FIX: OLD: provides an alternative display and method comparison (Fig.~\ref{fig:fig2}b, left), with exact agreement on 12 of the 15 communities. / NEW: provides an alternative display and a method comparison (Fig.~\ref{fig:fig2}b, left), agreeing exactly with the Leiden partition on 12 of the 15 communities.

- LINE(S): 197
- QUOTE: We do not interpret the ordering as an evolutionary tree.
- READER-MIND: Which ordering — the UPGMA display ordering, or the ordering implied by the Leiden seed-stability sentence that just ended? The immediately preceding sentence is about Leiden seeds, so the natural attachment is wrong.
- SEVERITY: blocker
- FIX: OLD: We do not interpret the ordering as an evolutionary tree. / NEW: We do not interpret the UPGMA ordering as an evolutionary tree.

- LINE(S): 211–213
- QUOTE: For 21 of these arrays, in seven individuals whose complete arrays were also counted on spanning nanopore reads, the two counts agree within one unit in 17,
- READER-MIND: Two noun phrases are fronted (which arrays? which individuals?) before the reader learns there are two counts, and "the two counts" is never defined as annotation-based vs read-based.
- SEVERITY: blocker
- FIX: OLD: For 21 of these arrays, in seven individuals whose complete arrays were also counted on spanning nanopore reads, the two counts agree within one unit in 17, / NEW: In seven individuals whose complete arrays were also counted on spanning nanopore reads, the annotation-based and read-based counts agree within one unit for 17 of 21 arrays,

- LINE(S): 181–182
- QUOTE: embedded in a broader continuum of lower inter-community similarity
- READER-MIND: "Inter-community" is used before Leiden and before the word "community" appears in this subsection; the reader has not yet been told the matrix is being cut into communities.
- SEVERITY: minor
- FIX: OLD: embedded in a broader continuum of lower inter-community similarity / NEW: embedded in a broader continuum of lower similarity between the blocks

- LINE(S): 228–230
- QUOTE: where that exchange is concentrated
- READER-MIND: "That exchange" points back to the introduction's ectopic/unorthodox recombination; the preceding paragraph is about arm-type pair counts, so the reader arrives at "that exchange" with no recent referent.
- SEVERITY: minor
- FIX: OLD: where that exchange is concentrated / NEW: where that inter-chromosomal exchange is concentrated

- LINE(S): 178–179
- QUOTE: 27 acrocentric short-arm PHRs a third and seven 7q PHRs one component each.
- READER-MIND: The elliptical stack makes the reader supply "form" twice and then decode "one component each" as "seven separate components".
- SEVERITY: minor
- FIX: OLD: 27 acrocentric short-arm PHRs a third and seven 7q PHRs one component each. / NEW: 27 acrocentric short-arm PHRs form a third, and seven 7q PHRs form one component each.

- LINE(S): 151
- QUOTE: Applying this approach to 465 near-complete assemblies, we identified 15,641
- READER-MIND: The previous paragraph described a 466-sequence set; the reader wonders which sequence was dropped and why "this approach" now yields a PHR count.
- SEVERITY: minor
- FIX: OLD: Applying this approach to 465 near-complete assemblies / NEW: Applying this approach to the 465 near-complete assemblies (the 464 HPRCv2 haplotypes plus CHM13v2.0; Methods)

- LINE(S): 180
- QUOTE: We therefore measured pangenome similarity between chromosome ends as the Jaccard overlap of the graph nodes each traverses
- READER-MIND: "Therefore" points back four sentences to "too tangled to interpret node by node", and "each traverses" is ambiguous: paths, not chromosome ends, traverse nodes.
- SEVERITY: minor
- FIX: OLD: We therefore measured pangenome similarity between chromosome ends as the Jaccard overlap of the graph nodes each traverses / NEW: Because the main component cannot be interpreted node by node, we measured pangenome similarity between chromosome ends as the Jaccard overlap of the graph nodes each end's PHRs traverse

- LINE(S): 139–141
- QUOTE: the share expected from their density of inter-chromosomal segmental duplications
- READER-MIND: Whose density — the 1.6% of windows, or the genome-wide density? "Their" is two clauses away from "windows".
- SEVERITY: minor
- FIX: OLD: the share expected from their density of inter-chromosomal segmental duplications / NEW: the share expected from the density of inter-chromosomal segmental duplications within them

- LINE(S): 147–149
- QUOTE: share none in their terminal 500\,kb even at a single haplotype
- READER-MIND: Does "even at a single haplotype" mean the test was relaxed to one haplotype (so finding nothing is stronger), or that sharing was tested within a haplotype? The reader cannot tell.
- SEVERITY: minor
- FIX: OLD: share none in their terminal 500\,kb even at a single haplotype / NEW: share none in their terminal 500\,kb, even haplotype by haplotype

- LINE(S): 147
- QUOTE: the two exceptions reach one (6p) and four (3p) partner chromosomes
- READER-MIND: "Reach" is undefined, and the reader cannot see why the number of partners should explain why these two ends fail the profile match.
- SEVERITY: minor
- FIX: OLD: the two exceptions reach one (6p) and four (3p) partner chromosomes / NEW: the two exceptions share sequence with only one (6p) and four (3p) partner chromosomes

- LINE(S): 159–161
- QUOTE: Walking inward from each telomere until inter-chromosomal similarity disappears, which happens within the 500 kb flank for 14,531 of the 15,641 PHRs, we found that PHRs span tens to hundreds of kilobases
- READER-MIND: The reader is given a long fronted participle plus embedded relative clause before learning that this is the measurement of PHR length; the purpose of the sentence arrives late.
- SEVERITY: minor
- FIX: OLD: Walking inward from each telomere until inter-chromosomal similarity disappears, which happens within the 500 kb flank for 14,531 of the 15,641 PHRs, we found that PHRs span tens to hundreds of kilobases / NEW: To measure PHR length, we walked inward from each telomere until inter-chromosomal similarity disappeared (within the 500 kb flank for 14,531 of the 15,641 PHRs) and found that PHRs span tens to hundreds of kilobases

- LINE(S): 164
- QUOTE: the acrocentric short-arm PHRs reach a median of 4.2\,Mb, 480 of 718 up to the end of the flank, and
- READER-MIND: The bolted-on clause "480 of 718 up to the end of the flank" reads as a second independent claim about al the acrocentric PHRs rather than a qualification of the 4.2 Mb median.
- SEVERITY: minor
- FIX: OLD: the acrocentric short-arm PHRs reach a median of 4.2\,Mb, 480 of 718 up to the end of the flank, and / NEW: the acrocentric short-arm PHRs reach a median of 4.2\,Mb (480 of 718 up to the end of the flank), and

- LINE(S): 196
- QUOTE: a partition that differs only in C3 and C8 (Methods)
- READER-MIND: "C3" and "C8" are community labels the reader has never seen — the only label introduced so far in this subsection is C6, two sentences later.
- SEVERITY: minor
- FIX: OLD: a partition that differs only in C3 and C8 (Methods) / NEW: a partition that differs only in the memberships of communities C3 and C8 (Methods)

- LINE(S): 198
- QUOTE: into a broad enriched neighbourhood rather than a set of discrete pairwise relationships
- READER-MIND: Enriched in what? No enrichment statistic has been mentioned; the previous paragraphs speak only of similarity.
- SEVERITY: minor
- FIX: OLD: into a broad enriched neighbourhood rather than a set of discrete pairwise relationships / NEW: into a broad neighbourhood of elevated similarity rather than a set of discrete pairwise relationships

- LINE(S): 200–201
- QUOTE: At the sequence level, the representative communities shown here are
- READER-MIND: Which communities, and "shown here" where? The reader has not yet been told that three are coming, so the pointer dangles.
- SEVERITY: minor
- FIX: OLD: the representative communities shown here are / NEW: the three representative communities described here (C1, C2 and C11) are

- LINE(S): 205
- QUOTE: with homologous DUX4L arrays on both ends
- READER-MIND: DUX4 was just named as the retrogene inside D4Z4; "DUX4L" appears with no gloss, so the reader cannot tell whether it is a different gene or the arrayed copies.
- SEVERITY: minor
- FIX: OLD: with homologous DUX4L arrays on both ends / NEW: with homologous arrays of DUX4-like (DUX4L) copies on both ends

- LINE(S): 208
- QUOTE: gene annotation transferred to each assembly places a median of 25 DUX4/DUX4L copies
- READER-MIND: Transferred from which source assembly? The reader met CHM13 as the coordinate system and enrichment substrate, but nothing states the annotation was lifted from it.
- SEVERITY: minor
- FIX: OLD: gene annotation transferred to each assembly places a median of 25 DUX4/DUX4L copies / NEW: gene annotation transferred to each assembly (Methods) places a median of 25 DUX4/DUX4L copies

- LINE(S): 213
- QUOTE: resolves the 4qA, 4qB, 10qA and 10qB haplotypes
- READER-MIND: These four labels appear with no indication of what they name (variants of the D4Z4 array on the two arms).
- SEVERITY: minor
- FIX: —

- LINE(S): 216
- QUOTE: amid tandem tubulin-related copies
- READER-MIND: Does "amid tandem tubulin-related copies" describe both ends, or only the 18p TUBB8B copy? The participle attaches to the closest noun.
- SEVERITY: minor
- FIX: —

- LINE(S): 220–221
- QUOTE: marked by characteristic subtelomeric duplicons rather than by community-specific protein-coding genes
- READER-MIND: The three communities just described were each anchored by a named protein-coding family (DUX4, TUBB8, OR4F); the reader cannot see what the contrast "duplicons rather than community-specific protein-coding genes" is meant to exclude.
- SEVERITY: minor
- FIX: —

- LINE(S): 223
- QUOTE: two consist of a single arm type: the five acrocentric short arms of
- READER-MIND: "Arm type" is a defined term only in the Methods (same-type p--p or q--q vs mixed p--q); at first use the reader may read "type" as e.g. acrocentric vs non-acrocentric.
- SEVERITY: minor
- FIX: OLD: two consist of a single arm type: / NEW: two consist of arms of a single type (all p or all q):

- LINE(S): 223
- QUOTE: C7 (10 p--p pairs) and the six q-arms of C6 (15 q--q pairs)
- READER-MIND: The bare numbers 10 and 15 do not say what is being counted (all within-community pairs of that community).
- SEVERITY: minor
- FIX: OLD: C7 (10 p--p pairs) and the six q-arms of C6 (15 q--q pairs) / NEW: C7 (all 10 of its pairs p--p) and the six q-arms of C6 (all 15 of its pairs q--q)

- LINE(S): 165
- QUOTE: In CHM13, excluding the acrocentric short arms and the pseudoautosomal regions, the 31 PHRs
- READER-MIND: The reader who tracked 41 PHR-bearing arms and nine excluded control ends arrives at 32, not 31; the count looks like an arithmetic slip until Methods (L909) explains that the exclusion is by PAR1/PAR2 overlap.
- SEVERITY: minor
- FIX: OLD: In CHM13, excluding the acrocentric short arms and the pseudoautosomal regions, the 31 PHRs / NEW: In CHM13, the 31 PHRs outside the acrocentric short arms and not overlapping PAR1 or PAR2

- LINE(S): 137–138
- QUOTE: shows high-identity inter-chromosomal sharing enriched at
- READER-MIND: "High-identity" is undefined in the main text; the survey's estimated-identity cutoff (98%) is only in Methods.
- SEVERITY: minor
- FIX: —


### enrichment_pop — Results: functional enrichment and population structure (lines 233–329) — 27 flags (7 blocker, 20 minor)

**Diagnosis:** The population-structure subsection is the weakest stretch: the headline F_ST sentence buries its verb behind a 36-word subject, its parenthetical example numbers never say which value is subtelomeric and which is genome-wide, and several definite plurals ("the aggregate", "all four AFR values", "all six values", "them") point at quantities the reader has not yet been given. In the enrichment subsection the recurring fault is bolted-on qualifiers that obscure either the unit ("contribute 143") or the referent of a demonstrative ("These SEPTIN14-associated copies" after a sentence about control copies). All fixes below are wording only; no number, claim, citation, or label is altered.

- LINE(S): 306-308
- QUOTE: ratios 1.14--1.52, with AFR--EAS +0.172 versus +0.148 and AFR--EUR +0.140 versus +0.124
- READER-MIND: Which of each pair is the subtelomeric value and which is the genome-wide one? As printed, the reader must re-derive the mapping from the ordering of the two sentences above.
- SEVERITY: blocker
- FIX: OLD: ratios 1.14--1.52, with AFR--EAS +0.172 versus +0.148 and AFR--EUR +0.140 versus +0.124 / NEW: ratios 1.14--1.52; for example, subtelomeric versus genome-wide, AFR--EAS +0.172 versus +0.148 and AFR--EUR +0.140 versus +0.124

- LINE(S): 256
- QUOTE: only 21 of the 211 PHR terms are among them
- READER-MIND: Among what — the 155 control duplications, or the 288 terms they support? Only the second makes the comparison work.
- SEVERITY: blocker
- FIX: OLD: only 21 of the 211 PHR terms are among them / NEW: only 21 of the 211 PHR terms are among the 288

- LINE(S): 278-280
- QUOTE: These SEPTIN14-associated copies also contribute septin and cytokinesis functions
- READER-MIND: "These" could be the 19 PHR copies discussed two sentences back, or the SEPTIN14 copies in the control duplications named in the sentence immediately before. The community placements that follow only make sense for the PHR copies.
- SEVERITY: blocker
- FIX: OLD: These SEPTIN14-associated copies also contribute septin and cytokinesis functions / NEW: These 19 PHR SEPTIN14 copies also contribute septin and cytokinesis functions

- LINE(S): 322-325
- QUOTE: Within non-Africa, all six values lie below their genome-wide values, the EAS--EUR and EAS--SAS intervals exclude them
- READER-MIND: What are the six, and what does "them" exclude — the six values (which contradicts "lie below") or their genome-wide values? The four numbers in the trailing parenthesis are also unlabelled.
- SEVERITY: blocker
- FIX: OLD: Within non-Africa, all six values lie below their genome-wide values, the EAS--EUR and EAS--SAS intervals exclude them ($+0.006$, interval $-0.032$ to $+0.044$, against $+0.098$, and $+0.010$, interval $-0.037$ to $+0.057$, against $+0.061$), and no pair has an interval above its genome-wide value. / NEW: Within non-Africa, all six non-African pair values lie below their genome-wide values, and no pair has an interval above its genome-wide value; the EAS--EUR and EAS--SAS intervals exclude the genome-wide values (EAS--EUR $+0.006$, interval $-0.032$ to $+0.044$, against $+0.098$; EAS--SAS $+0.010$, interval $-0.037$ to $+0.057$, against $+0.061$).

- LINE(S): 246-248
- QUOTE: and the eight that are the largest contributor to at least one enriched term (DUX4, SEPTIN14, WBP1L, RPL23A, DDX11, WASHC1, CIC and IL9R) contribute 143.
- READER-MIND: 143 of what — copies, families, terms? And the clause is ungrammatical in number ("the eight that are the largest contributor"), which stalls the reader before the list.
- SEVERITY: blocker
- FIX: OLD: and the eight that are the largest contributor to at least one enriched term (DUX4, SEPTIN14, WBP1L, RPL23A, DDX11, WASHC1, CIC and IL9R) contribute 143. / NEW: and the eight largest contributors to at least one enriched term (DUX4, SEPTIN14, WBP1L, RPL23A, DDX11, WASHC1, CIC and IL9R) contribute 143 of the 189 copies.

- LINE(S): 304-306
- QUOTE: Hudson fixation index ($F_{ST}$) between African (AFR) and each non-African superpopulation
- READER-MIND: The reader meets a 40-word subject containing a five-item expansion, a Methods pointer and a divisor before reaching the verb "gives", and loses the result on the way.
- SEVERITY: blocker
- FIX: OLD: Hudson fixation index ($F_{ST}$) between African (AFR) and each non-African superpopulation, admixed American (AMR), East Asian (EAS), European (EUR) or South Asian (SAS), computed on the frequency of a cross-arm label of each PHR sequence (Methods) in the community-restricted arms gives 0.14--0.17 / NEW: We computed the Hudson fixation index ($F_{ST}$) on the frequency of a cross-arm label of each PHR sequence (Methods) between African (AFR) and each non-African superpopulation: admixed American (AMR), East Asian (EAS), European (EUR) and South Asian (SAS). In the community-restricted arms the index gives 0.14--0.17

- LINE(S): 317
- QUOTE: The aggregate conceals how uneven that is.
- READER-MIND: The previous two sentences were about PHR counts, lengths and community shares, not about F_ST, so "the aggregate" and "that" have no live referent.
- SEVERITY: blocker
- FIX: OLD: The aggregate conceals how uneven that is. / NEW: The aggregate $F_{ST}$ conceals how uneven the differentiation is.

- LINE(S): 245-246
- QUOTE: cannot enter the test at all, over half of them uncharacterized \texttt{LOC} loci
- READER-MIND: The comma joins two independent clauses, so the reader briefly reads "over half of them uncharacterized LOC loci" as a new main claim.
- SEVERITY: minor
- FIX: OLD: cannot enter the test at all, over half of them uncharacterized \texttt{LOC} loci / NEW: cannot enter the test at all; over half of them are uncharacterized \texttt{LOC} loci

- LINE(S): 240-241
- QUOTE: Two features of the input bound what the comparison can say.
- READER-MIND: The sentence promises two features; the first is given at once, but the reader is never told that the 40-family sentence three lines later is the second.
- SEVERITY: minor
- FIX: OLD: Those 189 copies derive from only 40 gene families / NEW: The second is that those 189 copies derive from only 40 gene families

- LINE(S): 247-248
- QUOTE: 124 of the 211 significantly enriched terms draw every one of their copies from a single family
- READER-MIND: Which 211 terms? The count of significant terms has not been introduced; the reader is asked to accept "the 211" as already known.
- SEVERITY: minor
- FIX: OLD: 124 of the 211 significantly enriched terms draw every one of their copies from a single family / NEW: The test yields 211 significantly enriched terms, and 124 of them draw every one of their copies from a single family

- LINE(S): 249
- QUOTE: smallest within-collection $q=0.25$
- READER-MIND: "Within-collection" is used nowhere else; the Methods call this correction within-family (Benjamini--Hochberg within each annotation family), so the reader cannot tell whether a different quantity is meant here.
- SEVERITY: minor
- FIX: OLD: smallest within-collection $q=0.25$ / NEW: smallest within-family $q=0.25$

- LINE(S): 248-251
- QUOTE: Counting each family once (40 families with a PHR copy among the 20,225 annotated families, a family counted for a term if one of its PHR copies carries it) also leaves none of the 211 significant
- READER-MIND: A run-on sentence whose main clause is enclosed in one 25-word parenthesis and whose result in a second; the reader cannot see that this is a separate family-level rerun of the test the previous clause removed families from.
- SEVERITY: minor
- FIX: OLD: Counting each family once (40 families with a PHR copy among the 20,225 annotated families, a family counted for a term if one of its PHR copies carries it) also leaves none of the 211 significant (smallest within-collection $q=0.25$). / NEW: Repeating the test with the family rather than the copy as the unit (40 of the 20,225 annotated families have a PHR copy, and a family counts for a term if one of its PHR copies carries it) also leaves none of the 211 significant (smallest within-family $q=0.25$).

- LINE(S): 251-252
- QUOTE: not a functional repertoire of the compartment
- READER-MIND: Which compartment? The term is first used here without a noun phrase to anchor it.
- SEVERITY: minor
- FIX: OLD: not a functional repertoire of the compartment / NEW: not a functional repertoire of the subtelomeric compartment

- LINE(S): 252-254
- QUOTE: we repeated the test with 155 segmental duplications away from chromosome ends, matched to the PHR duplications on identity, length and copy number, as the target (Methods)
- READER-MIND: "as the target" arrives five words after the thing it qualifies, and "the PHR duplications" is a third name for what the section has called gene copies and duplicon families.
- SEVERITY: minor
- FIX: OLD: we repeated the test with 155 segmental duplications away from chromosome ends, matched to the PHR duplications on identity, length and copy number, as the target (Methods) / NEW: we repeated the test with, as the target, 155 segmental duplications away from chromosome ends matched to the PHR duplications on identity, length and copy number (Methods)

- LINE(S): 268-270
- QUOTE: Recomputing the test with fewer DUX4 copies in PHRs, zygotic genome activation stays significant after the global Holm correction down to 6 copies
- READER-MIND: The fronted participle has no stated agent — the reader wonders who recomputes — and "6 copies" does not say of what or whether per arm or in total.
- SEVERITY: minor
- FIX: OLD: Recomputing the test with fewer DUX4 copies in PHRs, zygotic genome activation stays significant after the global Holm correction down to 6 copies / NEW: When we recompute the test with fewer DUX4 copies in PHRs, zygotic genome activation stays significant after the global Holm correction down to 6 copies in total

- LINE(S): 271-273
- QUOTE: is carried by 19 SEPTIN14-associated PHR copies from a single family
- READER-MIND: If the copies are only "SEPTIN14-associated", which family is the single one? The reader has to wait for the control-duplication sentence to infer it is the SEPTIN14 family.
- SEVERITY: minor
- FIX: -

- LINE(S): 280-282
- QUOTE: whereas the DUX4 terms are not enriched in the control duplications, which hold one DUX4 and three DUXA copies
- READER-MIND: The "which" clause attaches to "control duplications" only after a full clause of intervening text; the reader expects it to qualify the DUX4 terms.
- SEVERITY: minor
- FIX: OLD: whereas the DUX4 terms are not enriched in the control duplications, which hold one DUX4 and three DUXA copies / NEW: whereas the DUX4 terms are not enriched in the control duplications; these hold one DUX4 and three DUXA copies

- LINE(S): 296-297
- QUOTE: cannot be decided from presence alone
- READER-MIND: Presence of what — families in a PHR, or the presence/absence pattern the section has argued from? The reader has to reconstruct the inference.
- SEVERITY: minor
- FIX: OLD: cannot be decided from presence alone / NEW: cannot be decided from the presence of these families alone

- LINE(S): 305-306
- QUOTE: in the community-restricted arms
- READER-MIND: Which arms are "community-restricted"? The phrase appears nowhere else in the paper; the reader cannot map it onto the five arm/community blocks named in the parenthesis that follows.
- SEVERITY: minor
- FIX: -

- LINE(S): 313-314
- QUOTE: with the same median PHR length of 105\,kb
- READER-MIND: "The same" invites the reader to look for a comparison that the sentence does not supply — the same as the set of all PHRs, or the same across the five superpopulations?
- SEVERITY: minor
- FIX: OLD: with the same median PHR length of 105\,kb / NEW: with a median PHR length of 105\,kb in each

- LINE(S): 318
- QUOTE: s.d.\ 0.12 over 20 arm $\times$ pair estimates
- READER-MIND: Where does 20 come from? The reader has just been told there are five blocks, and "arm $\times$ pair" does not make explicit that the pairs are the four non-African ones.
- SEVERITY: minor
- FIX: OLD: (s.d.\ 0.12 over 20 arm $\times$ pair estimates) / NEW: (s.d.\ 0.12 over 20 arm $\times$ pair estimates, five blocks by four non-African pairs)

- LINE(S): 319-320
- QUOTE: some blocks are effectively undifferentiated (C6/chr22q $+0.03$, C6/chr19q $+0.04$)
- READER-MIND: One number is given per block, but each block has four AFR-versus-non-African pairs; the reader cannot tell whether $+0.03$ is one pair or an average over four.
- SEVERITY: minor
- FIX: -

- LINE(S): 320
- QUOTE: and others are as differentiated as any autosomal region
- READER-MIND: "As ... as any" can be read as a superlative claim (more differentiated than every autosomal region) or as a level claim (matching the top autosomal regions).
- SEVERITY: minor
- FIX: OLD: and others are as differentiated as any autosomal region / NEW: and others are as differentiated as the most differentiated autosomal regions

- LINE(S): 321-322
- QUOTE: All four AFR values lie above the genome-wide value, but every AFR jackknife interval includes the genome-wide value
- READER-MIND: Four of what, and which "genome-wide value" when the paragraph above quoted a range of 0.11--0.15? The next sentence says "their genome-wide values", which is the sharper phrasing.
- SEVERITY: minor
- FIX: OLD: All four AFR values lie above the genome-wide value, but every AFR jackknife interval includes the genome-wide value / NEW: All four AFR--non-African values lie above their genome-wide values, but every AFR jackknife interval includes its genome-wide value

- LINE(S): 325-327
- QUOTE: the cross-arm label at 1.0 does not separate them
- READER-MIND: "Them" could be the two PAR1 blocks, the arms Xp and Yp, or the superpopulations; and the explanation arrives after the failure it explains, in a colon clause compressed to one line.
- SEVERITY: minor
- FIX: -

- LINE(S): 327-329
- QUOTE: block means of within-community Jaccard distance against AFR-vs-non-African $F_{ST}$, $r = +0.75$
- READER-MIND: "Against" leaves the relation implicit — the reader must guess that $r$ is the correlation between those two per-block quantities.
- SEVERITY: minor
- FIX: OLD: block means of within-community Jaccard distance against AFR-vs-non-African $F_{ST}$, $r = +0.75$ / NEW: correlation between block means of within-community Jaccard distance and AFR-vs-non-African $F_{ST}$, $r = +0.75$

- LINE(S): 294-296
- QUOTE: a few amplified families are distributed among them in different combinations
- READER-MIND: "Them" most naturally reads as the families rather than the communities, which inverts the parallel being drawn.
- SEVERITY: minor
- FIX: OLD: a few amplified families are distributed among them in different combinations / NEW: a few amplified families are distributed among the communities in different combinations


### contact — Results: subtelomere similarity and physical proximity (lines 330–406) — 29 flags (6 blocker, 23 minor)

## Diagnosis

The slice has a sound argumentative arc (similarity–contact association → mappability confound → placement-error simulation → controls → mouse), but a reader repeatedly loses track of *which number belongs to which statistic*: "2,830 pairs of arm copies" vs "803 pairs of arms" for two statistics applied to the same arms (L342/L346), "820 arm pairs" later for the same ρ = 0.655 (L362), and an unintroduced 0.748 for CHM13 (L368) against 0.673 quoted earlier. Two paragraphs run 30–40 lines across distinct topics (placement errors; mouse meiosis), and the matched-duplication contrast never says what quantity exceeds what. Several front-loaded appositives/declaratives ("We compared …", "respectively…", "(81.1% in both …)") leave the referent or the object of comparison to be inferred. No claims, numbers, citations or labels need to change.

## Flags

- LINE(S): 342, 346
- QUOTE: `over the 2,830 pairs of arm copies on different chromosomes`
- READER-MIND: Two statistics are run on the same arms but one is over 2,830 pairs and the other over 803; is this the same data set? "Arm copies" is also new here and I cannot tell how it relates to the 2,830 PHR pairs just quoted.
- SEVERITY: blocker
- FIX: OLD: `over the 2,830 pairs of arm copies on different chromosomes` / NEW: `over the 2,830 pairs of arm copies on different chromosomes (each haplotype copy counted separately; 803 distinct arm pairs)`

- LINE(S): 362
- QUOTE: `over all 820 arm pairs at 50\,kb, the pair set of the corrected values`
- READER-MIND: The same ρ = 0.655 was quoted on 803 pairs four sentences earlier; why 820 now, and is the corrected 0.490 also on 820 pairs?
- SEVERITY: blocker
- FIX: -

- LINE(S): 373–374
- QUOTE: `PHRs exceed the controls by $+0.227$ and $+0.235$ in Pore-C at 20 and 50\,kb`
- READER-MIND: Exceed in *what*? The previous sentences were about a partial Mantel correlation; I cannot tell whether this difference is in that correlation or in contact.
- SEVERITY: blocker
- FIX: OLD: `PHRs exceed the controls by $+0.227$ and $+0.235$ in Pore-C` / NEW: `the similarity-contact correlation on the PHR pairs exceeds that on the controls by $+0.227$ and $+0.235$ in Pore-C`

- LINE(S): 366–370
- QUOTE: `652 in CHM13 (37 arms, because 13q has no contact with any other arm in CHM13 Hi-C at 50\,kb`
- READER-MIND: I am 30 words into the sentence, inside a long parenthetical, and the main verb ("controlling simultaneously for … the correlation falls") is still ahead; by the time I reach it I have lost the subject.
- SEVERITY: blocker
- FIX: OLD: `and 652 in CHM13 (37 arms, because 13q has no contact with any other arm in CHM13 Hi-C at 50\,kb and cannot enter the contact-propensity covariate, and with 13q, 688 pairs, the simple Mantel $\rho$ is 0.673), controlling simultaneously for` / NEW: `and 652 in CHM13, controlling simultaneously for` — and move the arm count to its own sentence after `(p<10^{-4}, Methods).`: `The CHM13 set has 37 arms, because 13q has no contact with any other arm in CHM13 Hi-C at 50\,kb and cannot enter the contact-propensity covariate; with 13q, 688 pairs, the simple Mantel $\rho$ is 0.673.`

- LINE(S): 385–405
- QUOTE: `The same within-community enrichment holds in the HG002 CiFi contact map`
- READER-MIND: Ten lines later I am reading mouse prophase stage data, still inside the paragraph that opened on the partial Mantel controls; where did the human controls end and the mouse analysis begin?
- SEVERITY: blocker
- FIX: OLD: `as a property exclusive to PHR sequence.` + `A Pore-C contact matrix` / NEW: same text with a paragraph break; and OLD: `\cite{hic3d_cifi2025}.` + `We compared stage-resolved Hi-C` / NEW: same text with a paragraph break

- LINE(S): 387
- QUOTE: `We compared stage-resolved Hi-C from inbred C57BL/6 (B6) spermatocytes mapped to a combined B6`
- READER-MIND: "Compared" with what? There is no second term, so I expect an object that never arrives; the next sentence is the actual result.
- SEVERITY: blocker
- FIX: OLD: `We compared stage-resolved Hi-C from inbred C57BL/6 (B6) spermatocytes mapped to a combined B6` / NEW: `We next asked whether the same association holds in mouse meiosis, using stage-resolved Hi-C from inbred C57BL/6 (B6) spermatocytes mapped to a combined B6`

- LINE(S): 368
- QUOTE: `the correlation falls from 0.748 to 0.685 in`
- READER-MIND: 0.748 has never appeared, and the CHM13 simple Mantel was 0.673 a few lines earlier; are these the same quantity?
- SEVERITY: minor
- FIX: OLD: `the correlation falls from 0.748 to 0.685 in` / NEW: `the correlation falls from 0.748 on these 652 pairs to 0.685 in`

- LINE(S): 367
- QUOTE: `(as pair sums and as absolute differences)`
- READER-MIND: Does this scope cover the A/B compartment, Alu and L1 content and chromosome size, or only Alu and L1? The list keeps running after the bracket.
- SEVERITY: minor
- FIX: OLD: `Alu and L1 content of each end (as pair sums and as absolute differences), arm type, median PHR length, chromosome size and each arm's general contact propensity` / NEW: `Alu and L1 content of each end and chromosome size (each as a pair sum and as an absolute difference), arm type, median PHR length and each arm's general contact propensity`

- LINE(S): 341
- QUOTE: `(81.1\% in both outside the acrocentric short arms and the sex chromosomes, none on the acrocentric short arms)`
- READER-MIND: "81.1% in both" — both what? And the bracket first excludes the acrocentric short arms, then reports on them, which I have to unpick.
- SEVERITY: minor
- FIX: OLD: `(81.1\% in both outside the acrocentric short arms and the sex chromosomes, none on the acrocentric short arms)` / NEW: `(81.1\% in both genomes once the acrocentric short arms and the sex chromosomes are excluded, and none of the acrocentric short arm sequence is uniquely mappable)`

- LINE(S): 341
- QUOTE: `against 4.5\% and 13.9\% of the PHR sequence`
- READER-MIND: Which of the two flank values does each PHR value pair with?
- SEVERITY: minor
- FIX: OLD: `against 4.5\% and 13.9\% of the PHR sequence` / NEW: `against 4.5\% and 13.9\% of the PHR sequence in the same two genomes`

- LINE(S): 334–365
- QUOTE: `Misplaced reads could create this pattern on their own`
- READER-MIND: This is roughly 800 words of single paragraph covering the association, the flank control, two statistics, the simulation, the corrections and the uniquely-mappable bins; I cannot see where the placement-error thread starts.
- SEVERITY: minor
- FIX: OLD: `(10\,kb: 0.709 against 0.383 in HG002, 0.737 against 0.319 in CHM13).` + `Misplaced reads could create` / NEW: same text with a paragraph break before `Misplaced reads`

- LINE(S): 332
- QUOTE: `three chromosome conformation capture assays sequenced with Illumina short reads, with Oxford Nanopore Technologies (ONT) long reads and with PacBio high-fidelity (HiFi) reads, respectively`
- READER-MIND: "Respectively" arrives ~25 words after the three assay names and inside an appositive, so I have to backtrack to bind each assay to each read type.
- SEVERITY: minor
- FIX: OLD: `in Hi-C, Pore-C and CiFi maps, three chromosome conformation capture assays sequenced with Illumina short reads, with Oxford Nanopore Technologies (ONT) long reads and with PacBio high-fidelity (HiFi) reads, respectively.` / NEW: `in three chromosome conformation capture assays: Hi-C, sequenced with Illumina short reads; Pore-C, with Oxford Nanopore Technologies (ONT) long reads; and CiFi, with PacBio high-fidelity (HiFi) reads.`

- LINE(S): 342
- QUOTE: `the binary contrast $B/W$ (between/within, the mean contact of between-community arm pairs divided by that of within-community arm pairs)`
- READER-MIND: Three bracketed elements stacked at once; "between/within" and the definition say the same thing twice.
- SEVERITY: minor
- FIX: OLD: `(between/within, the mean contact of between-community arm pairs divided by that of within-community arm pairs)` / NEW: `(between/within: the mean contact of between-community arm pairs divided by that of within-community arm pairs)`

- LINE(S): 348
- QUOTE: `is carried by whichever term moves`
- READER-MIND: Which "term" — numerator, denominator, class mean? I cannot tell why this makes $B/W$ track boundary-crossing contact.
- SEVERITY: minor
- FIX: OLD: `is carried by whichever term moves` / NEW: `is carried by whichever of the two class means moves`

- LINE(S): 351
- QUOTE: `On it the PHR windows exceed the flanks in`
- READER-MIND: "It" is the rank correlation two sentences back, not the $B/W$ just discussed.
- SEVERITY: minor
- FIX: OLD: `On it the PHR windows exceed the flanks in` / NEW: `On this statistic the PHR windows exceed the flanks in`

- LINE(S): 354
- QUOTE: `Misplaced reads could create this pattern on their own`
- READER-MIND: "This pattern" could be the similarity–contact association in general or specifically the PHR-over-flank excess just reported.
- SEVERITY: minor
- FIX: OLD: `Misplaced reads could create this pattern on their own` / NEW: `Misplaced reads could create this excess on their own`

- LINE(S): 355
- QUOTE: `To measure this, we simulated reads whose two ends come from the same chromosome end`
- READER-MIND: "This" points back to "this pattern", so I expect the simulation to measure the pattern, but the paragraph then reports misplacement rates and simulated matrices.
- SEVERITY: minor
- FIX: OLD: `To measure this, we simulated reads whose two ends come from the same chromosome end` / NEW: `To quantify such misplacement, we simulated reads whose two ends come from the same chromosome end`

- LINE(S): 357
- QUOTE: `arm-level Mantel $\rho$ of 0.746 to 0.811 in Hi-C and 0.660 in Pore-C at 50\,kb`
- READER-MIND: What spans 0.746–0.811 — two genomes, two error models, two resolutions? Pore-C gets a single value, so the asymmetry has to mean something I cannot identify.
- SEVERITY: minor
- FIX: -

- LINE(S): 358
- QUOTE: `Scaled to the depth of each dataset, placement errors explain up to 55.8\% of the contacts between PHRs in HG002 Hi-C, up to 86.1\% in CHM13 Hi-C, 8.6\% to 78.8\% in Pore-C and 3.0\% to 7.5\% in CiFi`
- READER-MIND: What is "the depth" scaling, and why do the two Hi-C datasets get "up to X" while Pore-C and CiFi get two numbers? I cannot tell whether the ranges are lower–upper bounds.
- SEVERITY: minor
- FIX: OLD: `up to 86.1\% in CHM13 Hi-C, 8.6\% to 78.8\% in Pore-C and 3.0\% to 7.5\% in CiFi.` / NEW: `up to 86.1\% in CHM13 Hi-C, and between 8.6\% and 78.8\% in Pore-C and between 3.0\% and 7.5\% in CiFi (lower and upper bounds of that scaling, Methods).`

- LINE(S): 359
- QUOTE: `0.477 and 0.471 in Pore-C, 0.542 and 0.658 in Pore-C with multi-mapping reads kept, and 0.423 and 0.500 in CiFi with multi-mapping reads kept`
- READER-MIND: Is the first "Pore-C" the assay's headline value or the uniquely mapped variant, and why does CiFi appear only in the multi-mapping form?
- SEVERITY: minor
- FIX: OLD: `0.477 and 0.471 in Pore-C, 0.542 and 0.658 in Pore-C with multi-mapping reads kept, and 0.423 and 0.500 in CiFi with multi-mapping reads kept` / NEW: `0.477 and 0.471 in Pore-C (uniquely mapped monomers), 0.542 and 0.658 in Pore-C with multi-mapping monomers kept, and 0.423 and 0.500 in CiFi with multi-mapping monomers kept`

- LINE(S): 383
- QUOTE: `of the matrix balanced by iterative correction and eigenvector decomposition (ICE) \cite{hic3d_imakaev2012} normalized by the length of the PHR`
- READER-MIND: The missing conjunction makes ICE itself read as the thing normalized by PHR length, rather than the balanced contacts.
- SEVERITY: minor
- FIX: OLD: `(ICE) \cite{hic3d_imakaev2012} normalized by the length` / NEW: `(ICE) \cite{hic3d_imakaev2012} and normalized by the length`

- LINE(S): 391
- QUOTE: `against a permutation null that keeps the between-arm-pair structure`
- READER-MIND: What is kept fixed and what is shuffled? "Between-arm-pair structure" does not tell me whether similarity is shuffled within arm pairs.
- SEVERITY: minor
- FIX: OLD: `against a permutation null that keeps the between-arm-pair structure` / NEW: `against a permutation null that shuffles similarity only within arm pairs`

- LINE(S): 398–399
- QUOTE: `With contact bins at least 25\% or 50\% satellite removed, these three pairs rank first, second and tenth in contact among`
- READER-MIND: Which pair ranks first? And the bracket then cites a 90% threshold that has not been introduced, while the later text refers to "three satellite thresholds".
- SEVERITY: minor
- FIX: OLD: `these three pairs rank first, second and tenth in contact among 35 arm pairs at 20\,kb at leptotene and pachytene (first, second and seventh at 90\%)` / NEW: `these three pairs, in the order listed, rank first, second and tenth in contact among 35 arm pairs at 20\,kb at leptotene and pachytene (first, second and seventh at the 90\% threshold)`

- LINE(S): 399
- QUOTE: `35 arm pairs at 20\,kb at leptotene and pachytene`
- READER-MIND: Where does 35 come from, given 9 arms remained after masking and their pairs would be 36?
- SEVERITY: minor
- FIX: -

- LINE(S): 379
- QUOTE: `which in Hi-C do not differ from the PHRs, rather than`
- READER-MIND: The relative clause sits between the graded claim and its "rather than" antithesis, so I hold "describe X as a gradient … rather than as a property exclusive" across two interruptions.
- SEVERITY: minor
- FIX: OLD: `We therefore describe sequence-contact concordance as a gradient in Pore-C and CiFi, strongest for PHR sequence and weaker for matched non-telomeric duplications, which in Hi-C do not differ from the PHRs, rather than as a property exclusive to PHR sequence.` / NEW: `We therefore describe sequence-contact concordance in Pore-C and CiFi as a gradient, strongest for PHR sequence and weaker for matched non-telomeric duplications, rather than as a property exclusive to PHR sequence; in Hi-C the matched controls do not differ from the PHRs.`

- LINE(S): 377
- QUOTE: `rather than this pairwise statistic`
- READER-MIND: The arm-level Mantel ρ is also computed pairwise; I cannot tell which "pairwise statistic" is meant.
- SEVERITY: minor
- FIX: OLD: `rather than this pairwise statistic` / NEW: `rather than this matched-control contrast`

- LINE(S): 344
- QUOTE: `the unique-sequence flanks above the PHR windows (lower $B/W$, stronger within-community contact)`
- READER-MIND: "Places … above" against a smaller number is doing odd work; I only recover the direction from the bracket.
- SEVERITY: minor
- FIX: OLD: `which places the unique-sequence flanks above the PHR windows` / NEW: `which ranks the unique-sequence flanks above the PHR windows`

- LINE(S): 333
- QUOTE: `We measured this per inter-chromosomal PHR pair within a single genome`
- READER-MIND: The paragraph opens on a bare "this" whose referent is the last sentence of the previous paragraph.
- SEVERITY: minor
- FIX: OLD: `We measured this per inter-chromosomal PHR pair within a single genome` / NEW: `We measured this association per inter-chromosomal PHR pair within a single genome`

- LINE(S): 368
- QUOTE: `each arm's general contact propensity`
- READER-MIND: What is a "contact propensity"? The next sentence calls it the strongest covariate but never says what it is.
- SEVERITY: minor
- FIX: OLD: `each arm's general contact propensity` / NEW: `each arm's general contact propensity (its total contact with all other arms)`


### homogenization_terra — Results: homogenization and TERRA promoter (lines 407–485) — 27 flags (6 blocker, 21 minor)

- LINE(S): 415
- QUOTE: `and the ratio separates three regimes, which Fig.~\ref{fig:fig4}a labels complete mixing (ratio 1.0)`
- READER-MIND: Which ratio? The clause before this gives two divergence medians (0.89% and 0.15%), not a ratio, and the quantity is only named six lines later as "the paralogous/allelic ratio". The reader has to guess what is being plotted.
- SEVERITY: blocker
- FIX: OLD: `and the ratio separates three regimes` / NEW: `and the paralogous/allelic ratio separates three regimes`

- LINE(S): 415
- QUOTE: `from arms outside the community (ratio 0.47 in C11 to 0.95 in C5)`
- READER-MIND: The word "ratio" has just been used for paralogous/allelic divergence; here 0.47–0.95 must be a different ratio (within-community against outside-community). Reader can mis-assign these as the tier ratios.
- SEVERITY: blocker
- FIX: OLD: `(ratio 0.47 in C11 to 0.95 in C5)` / NEW: `(within- to outside-community ratio 0.47 in C11 to 0.95 in C5)`

- LINE(S): 415
- QUOTE: `With the median divergence of Extended Data Table~\ref{tab:community_tiers}, C5 is not either (1.365\% inside against 1.31\% outside).`
- READER-MIND: "not either" — not what? The negation to carry over is three clauses back, and nothing flags that the statistic has just been swapped for another one (the table's median divergence instead of pooled arm-pair divergence). A reader who just saw "0.95 in C5" now sees C5 fail and cannot tell whether the two disagree.
- SEVERITY: blocker
- FIX: OLD: `With the median divergence of Extended Data Table~\ref{tab:community_tiers}, C5 is not either (1.365\% inside against 1.31\% outside).` / NEW: `With the median divergence of Extended Data Table~\ref{tab:community_tiers} instead, C5 is not less divergent inside than outside either (1.365\% inside against 1.31\% outside).`

- LINE(S): 452, 471--472
- QUOTE: `the CpG island at the exchange junction is the CpG-island class of TERRA promoter`
- READER-MIND: "The exchange junction" was used at 435–437 for the 18p/10p junction inside TUBB8B, 38 kb in. The reader arrives at this subsection carrying that antecedent, and the body never establishes that "the exchange junction" now means the telomere-proximal zone where the shared sequence begins.
- SEVERITY: blocker
- FIX: -

- LINE(S): 417
- QUOTE: `In these pairs terminal sequence was copied between chromosomes after the interior was duplicated`
- READER-MIND: Which pairs — the 187 at 2% or more, the 181 that fall, or all pairs on which the preceding sentences were based? The two candidate antecedents were named in the same sentence.
- SEVERITY: blocker
- FIX: OLD: `In these pairs terminal sequence was copied` / NEW: `In these 187 pairs terminal sequence was copied`

- LINE(S): 464--466
- QUOTE: `and the element is bound in vivo by active RNA polymerase II \cite{Nergadze2009} and sits next to a CTCF/cohesin site`
- READER-MIND: Which element — the 61 bp, the 29/37 bp pair, or the CpG island the same sentence introduced? And three independent pieces of evidence (reporter, start sites, polymerase/CTCF) are comma-spliced into one sentence, so the reader loses the subject.
- SEVERITY: blocker
- FIX: OLD: `reporter, TERRA start sites on XqYq lie 27\,nt downstream of the last 37\,bp repeat and about 250\,bp upstream of the telomeric tract \cite{Nergadze2009}, and the element is bound in vivo by active RNA polymerase II \cite{Nergadze2009} and sits next to a CTCF/cohesin site` / NEW: `reporter; TERRA start sites on XqYq lie 27\,nt downstream of the last 37\,bp repeat and about 250\,bp upstream of the telomeric tract \cite{Nergadze2009}; and the 29\,bp and 37\,bp elements are bound in vivo by active RNA polymerase II \cite{Nergadze2009} and sit next to a CTCF/cohesin site`

- LINE(S): 415
- QUOTE: `With the divergence of an arm pair pooled over its alignment records, in five of the six communities`
- READER-MIND: A fronted participial clause announces a changed unit of analysis with no "instead", so the reader reaches "member arms are also less divergent" not knowing whether this replaces the base-pair comparison or supplements it.
- SEVERITY: minor
- FIX: OLD: `With the divergence of an arm pair pooled over its alignment records,` / NEW: `When the divergence of an arm pair is pooled over its alignment records instead,`

- LINE(S): 415
- QUOTE: `member arms are also less divergent from each other than from arms outside the community`
- READER-MIND: "also" — as well as what? The preceding sentence said paralogous copies are more divergent overall, which is the opposite direction, so the reader pauses over what the second comparison adds to.
- SEVERITY: minor
- FIX: - (optionally drop "also", or write "in addition, member arms are less divergent")

- LINE(S): 424
- QUOTE: `Outside these compartments the families split.`
- READER-MIND: "compartments" was used earlier for the subtelomeric exchange compartment as a whole; here it must mean only the acrocentric short arms and the pseudoautosomal regions. Read with the earlier sense, the sentence would say the families split everywhere.
- SEVERITY: minor
- FIX: OLD: `Outside these compartments the families split.` / NEW: `Outside these two exchange systems the families split.`

- LINE(S): 419--421
- QUOTE: `(copies from 16 to 20 sampled haplotypes per family and 27 for the acrocentric short-arm repeat, Methods, Fig.~\ref{fig:fig4}d, Extended Data Fig.~\ref{fig:ed5})`
- READER-MIND: One parenthetical carries a sample-size statement, a Methods pointer and two figure references; the numbers are hard to attach to "copies". The count "16 to 20" also disagrees with Methods line 965, which says "16 to 18 haplotypes per family" — a reader who checks will not know which holds.
- SEVERITY: minor
- FIX: OLD: `(copies from 16 to 20 sampled haplotypes per family and 27 for the acrocentric short-arm repeat, Methods, Fig.~\ref{fig:fig4}d, Extended Data Fig.~\ref{fig:ed5})` / NEW: `(copies sampled from 16 to 20 haplotypes per family and from 27 for the acrocentric short-arm repeat; Methods; Fig.~\ref{fig:fig4}d; Extended Data Fig.~\ref{fig:ed5})`; reconcile the range with Methods line 965 as a separate correction.

- LINE(S): 417
- QUOTE: `in the 216 pairs below 1\% beyond 10\,kb it rises by a median of 0.54 percentage points, as allelic divergence does (0.59)`
- READER-MIND: "rises" in which direction — inward from 10 kb? And "(0.59)" has no unit, so the reader must carry "percentage points" across a clause. Same at `it falls by 1.88 points and is lower within 10\,kb in 181`.
- SEVERITY: minor
- FIX: OLD: `it rises by a median of 0.54 percentage points, as allelic divergence does (0.59)` / NEW: `it rises toward the telomere by a median of 0.54 percentage points, as allelic divergence does (0.59 percentage points)`; and OLD: `it falls by 1.88 points and is lower within 10\,kb in 181` / NEW: `it falls by 1.88 percentage points and is lower within 10\,kb in 181 of them`

- LINE(S): 417
- QUOTE: `Allelic divergence is higher within 10\,kb than beyond in 41 of 48 arms (median 0.52\% against 0.18\%).`
- READER-MIND: Why is this being reported? The previous sentence is about the paralogous/allelic ratio and the next returns to it, so this sentence's role (the denominator arm of that ratio also changes toward the telomere) is left for the reader to supply.
- SEVERITY: minor
- FIX: OLD: `Allelic divergence is higher within 10\,kb than beyond` / NEW: `Allelic divergence itself is higher within 10\,kb than beyond`

- LINE(S): 417
- QUOTE: `by repeated exchange or by one later copy for each pair of arms, which this profile does not separate`
- READER-MIND: What is "one later copy for each pair of arms"? A reader cannot tell whether this means a single copying event per pair; and "which" may be read as attaching to the pairs rather than to the two alternatives.
- SEVERITY: minor
- FIX: OLD: `by repeated exchange or by one later copy for each pair of arms, which this profile does not separate` / NEW: `by repeated exchange or by a single later copying event for each pair of arms, which this profile does not separate`

- LINE(S): 422--423
- QUOTE: `Where exchange is known to occur, in the acrocentric short arms and in all seven pseudoautosomal families`
- READER-MIND: Is this a claim that exchange occurs there, or a check that the tree test can see exchange where it is known? Without a signpost the reader reads the sentence as another result rather than the positive control it is.
- SEVERITY: minor
- FIX: OLD: `Where exchange is known to occur, in the acrocentric short arms` / NEW: `As a control, where exchange is known to occur, in the acrocentric short arms`

- LINE(S): 425--426
- QUOTE: `and in IL9R and WASIR2 apart from their pseudoautosomal copies, the pattern of an old duplication without later exchange`
- READER-MIND: The appositive "the pattern of an old duplication without later exchange" is set loose after a bolted-on "apart from their pseudoautosomal copies"; the reader must work out that it glosses the whole list, and that the pseudoautosomal copies are excluded from the claim.
- SEVERITY: minor
- FIX: OLD: `and in IL9R and WASIR2 apart from their pseudoautosomal copies, the pattern of an old duplication without later exchange` / NEW: `and in IL9R and WASIR2, apart from their pseudoautosomal copies; this is the pattern of an old duplication without later exchange`

- LINE(S): 434
- QUOTE: `fragments of 426 to 1,209\,bp, within 1.5\,kb, that two copies on 2q share`
- READER-MIND: "within 1.5 kb" of what — of the telomere, of each other, or all inside one 1.5 kb span? The reader preparing the conversion tract cannot place the fragments.
- SEVERITY: minor
- FIX: OLD: `fragments of 426 to 1,209\,bp, within 1.5\,kb, that two copies on 2q share` / NEW: `fragments of 426 to 1,209\,bp that lie within 1.5\,kb of each other and that two copies on 2q share`

- LINE(S): 435--436
- QUOTE: `to contig position 42,937 (38\,kb)`
- READER-MIND: 38 kb measured from what? The phrase before it is a contig coordinate, so the parenthetical reads as a rounding of the coordinate or a distance from the telomere, and the reader cannot tell which.
- SEVERITY: minor
- FIX: OLD: `to contig position 42,937 (38\,kb)` / NEW: `to contig position 42,937 (38\,kb from the telomere)`

- LINE(S): 439--440
- QUOTE: `106 of the 353 4q flanks and 100 of the 438 18p flanks that cover the block carry it`
- READER-MIND: Does "that cover the block" restrict only the 18p count, or are all three denominators (449, 353, 438) already the flanks that cover the block? The asymmetry in the sentence makes the comparison unreadable.
- SEVERITY: minor
- FIX: OLD: `whereas 437 of the 449 16q flanks, 106 of the 353 4q flanks and 100 of the 438 18p flanks that cover the block carry it` / NEW: `whereas among the flanks that cover the block, 437 of 449 16q flanks, 106 of 353 4q flanks and 100 of 438 18p flanks carry it`

- LINE(S): 440--441
- QUOTE: `In each individual all 23 HiFi reads across the segment carry it, ONT reads show the same pattern`
- READER-MIND: "it" points back to the last explicit noun, the 60 bp block of HG03239's 10p, which does not exist in HG01884; and "the same pattern" forces the reader to reconstruct which pattern the ONT reads are being compared on.
- SEVERITY: minor
- FIX: -

- LINE(S): 442--443
- QUOTE: `finds 36,637 tracts, at 1,681 distinct positions, in which a haplotype is closer to another end`
- READER-MIND: How do 36,637 tracts relate to 1,681 positions? "Position" is used in the sense defined only in Methods (tracts at the same distance from the telomere with the same donor arm merged across individuals), so the reader cannot see why the second number is smaller.
- SEVERITY: minor
- FIX: -

- LINE(S): 416--417
- QUOTE: `1.25 times more divergent in PAR2, 2.9 to 3.7 times in C1, C3, C11 and C8, 6.9 to 12.3 times in C12, C5, C2 and C6, and 27 times in C4`
- READER-MIND: The three regimes were quoted as ratio 1.0, 2.9–3.7 and 6.9–12.3; PAR2 (1.25) and C4 (27) fall in none of them, so the reader who is matching groups to regimes cannot tell whether these are inside the three-regime scheme or outside it.
- SEVERITY: minor
- FIX: -

- LINE(S): 448--449
- QUOTE: `The lower divergence of the terminal 10\,kb in the most divergent pairs of arms`
- READER-MIND: Which pairs? The reader met "the 187 pairs at 2% or more" forty words earlier and has to confirm this is the same set before the concluding claim can be read.
- SEVERITY: minor
- FIX: OLD: `in the most divergent pairs of arms` / NEW: `in the 187 most divergent pairs of arms`

- LINE(S): 456
- QUOTE: `The window is not telomere: it carries a median of 3.5`
- READER-MIND: "The window" has meant the 500 kb telomere-anchored window throughout; here it means the first 2 kb of that window. The reader briefly checks whether the whole 500 kb flank is being declared non-telomeric.
- SEVERITY: minor
- FIX: OLD: `The window is not telomere: it carries a median of 3.5` / NEW: `This 2\,kb region is not telomere: it carries a median of 3.5`

- LINE(S): 456--457
- QUOTE: `where a genuine repeat array runs 150--170.`
- READER-MIND: 150–170 of what? The unit "units per kb" belongs to the preceding clause and has to be carried over silently.
- SEVERITY: minor
- FIX: OLD: `where a genuine repeat array runs 150--170.` / NEW: `where a genuine repeat array runs 150--170 units per kb.`

- LINE(S): 458
- QUOTE: `at 77\% of windows on arms without an annotated tip gene and 94\% of windows on arms with one`
- READER-MIND: "tip gene" is used as a known term here but is only defined in Methods (an annotated start site within 5 kb of the end) and only explained two paragraphs later at 476.
- SEVERITY: minor
- FIX: OLD: `arms without an annotated tip gene and 94\% of windows on arms with one` / NEW: `arms without an annotated gene at the tip and 94\% of windows on arms with one`

- LINE(S): 478--479
- QUOTE: `The DDX11L family supplies 9 of the 15 genes, at 1.7--2.5\,kb`
- READER-MIND: 15 genes of what set? The previous sentence counted 7 and 14 *ends*, so the reader cannot reconcile the total; and 1.7–2.5 kb from the tract, the telomere, or each other?
- SEVERITY: minor
- FIX: OLD: `The DDX11L family supplies 9 of the 15 genes, at 1.7--2.5\,kb` / NEW: `The DDX11L family supplies 9 of the 15 genes at these ends, at 1.7--2.5\,kb from the tract`

- LINE(S): 479--480
- QUOTE: `the 11 tip-gene arms with a measurable ratio have a median paralogous/allelic divergence ratio of 5.02 against 6.06 for the 29 other arms`
- READER-MIND: 11 + 29 = 40 arms, but the next sentence refers to 42 arms with a ratio; the reader cannot tell who the missing arms are or whether the comparison is over all arms.
- SEVERITY: minor
- FIX: -


### pedigree — Results: direct test for exchange in the pedigree (lines 486–532) — 19 flags (5 blocker, 14 minor)

- LINE(S): 498-499
- QUOTE: `From PAN010 (grandmother) to PAN027 (8 runs, 190\,kb) and from PAN027 to PAN028 (granddaughter)`
- READER-MIND: Do the parenthetical counts describe the transmissions or the people? "to PAN027 (8 runs, 190\,kb)" and the doubled parenthetical "(granddaughter) (20 runs, 358\,kb)" leave the reader assembling the sentence's subject and verb from the last four words.
- SEVERITY: blocker
- FIX: OLD: `From PAN010 (grandmother) to PAN027 (8 runs, 190\,kb) and from PAN027 to PAN028 (granddaughter) (20 runs, 358\,kb) every run joins two acrocentric short arms.` / NEW: `In the other two transmissions, from PAN010 (grandmother) to PAN027 and from PAN027 to PAN028 (granddaughter), every run joins two acrocentric short arms: 8 runs (190\,kb) and 20 runs (358\,kb), respectively.`

- LINE(S): 495-497
- QUOTE: `non-homologous chromosomes are PAR1 (138\,kb) and acrocentric short arms (20 runs, 348\,kb), and`
- READER-MIND: "the only runs are A and B, and one run" — the third item arrives as an afterthought that looks like it contradicts "only", when it is in fact the exception the paper calls "the one exception". And "thin" is a picture attribute the reader has not yet seen a picture of.
- SEVERITY: blocker
- FIX: OLD: `are PAR1 (138\,kb) and acrocentric short arms (20 runs, 348\,kb), and one thin run of 10\,kb between an acrocentric short arm and the interior of chr1` / NEW: `are PAR1 (138\,kb), the acrocentric short arms (20 runs, 348\,kb) and one 10\,kb run between an acrocentric short arm and the interior of chr1` (the sentence also front-loads two prepositional phrases — "On the assemblies of all four individuals corrected with their own reads (Methods), from PAN011 (grandfather) to PAN027 (mother)" — before its subject; consider moving the "from PAN011 … to PAN027" clause after "runs".)

- LINE(S): 510-511
- QUOTE: `The chr3-like character of the terminus is real, but it`
- READER-MIND: "but it is similarity … rather than a donor relationship" — what is "it"? A character cannot be a relationship, so the reader has to rewrite the sentence to mean "the character reflects similarity". The connective is also bolted on: "is real, but …" promises a contrast the grammar then breaks.
- SEVERITY: blocker
- FIX: OLD: `but it is similarity between shared subtelomeric blocks rather than a donor relationship` / NEW: `but it reflects similarity between shared subtelomeric blocks rather than a donor relationship`

- LINE(S): 501
- QUOTE: `In both assembly releases the terminal 62\,kb of the chr9q haplotype 2 of PAN011`
- READER-MIND: Which two releases? The paper has mentioned an HPRC "second release" and release-version numbers, and never names these two in the Results; the paragraph then works by contrasting "the released assembly" with the rebuilt terminus without ever saying so.
- SEVERITY: blocker
- FIX: OLD: `In both assembly releases` / NEW: `In both releases of these pedigree assemblies`

- LINE(S): 515-517
- QUOTE: `while one of his own chr9q copies lacks the sequence shows that a non-homologous end can carry a block`
- READER-MIND: A 55-word sentence whose subject is itself a that-clause, and "a block that one homologous end lacks" never says homologous to which end — the reader must reconstruct that it means a chr9q copy. The closing clause states the point of the whole paragraph inside a trailing appositive.
- SEVERITY: blocker
- FIX: OLD: `shows that a non-homologous end can carry a block that one homologous end lacks, a pattern that standing paralogy with allelic variation also produces without any exchange in this pedigree.` / NEW: `shows that a non-homologous end can carry a block that a homologous chr9q copy lacks. Standing paralogy with allelic variation also produces that pattern, without any exchange in this pedigree.`

- LINE(S): 509
- QUOTE: `against 0.9918 for the released haplotype, and his chr3q is`
- READER-MIND: The reader is ranking candidates as values arrive: 1.0000, then 0.9918, then 0.9985 is called "second". The lower value is quoted first, so the reader must re-sort the list and work out that "second" ranks chr3q above the released haplotype.
- SEVERITY: minor
- FIX: OLD: `and his chr3q is second at 0.9985` / NEW: `and his chr3q ranks second at 0.9985`

- LINE(S): 509
- QUOTE: `at IMPG dice similarity (the fraction of the combined sequence of two paths that they share, Methods) 1.0000 across the 20\,kb tract`
- READER-MIND: A long gloss sits between the name of the measure and the value it takes, so "1.0000" arrives detached from the quantity it belongs to.
- SEVERITY: minor
- FIX: OLD: `at IMPG dice similarity (the fraction of the combined sequence of two paths that they share, Methods) 1.0000 across the 20\,kb tract` / NEW: `at IMPG dice similarity 1.0000 across the 20\,kb tract (the fraction of the combined sequence of two paths that they share, Methods)`

- LINE(S): 511-513
- QUOTE: `a 0.15\;\% difference in dice, well inside the range we measure at chromosome ends generally`
- READER-MIND: A difference between which two numbers — 1.0000 and 0.9985? And "the range we measure" is asserted, but only the median partner (0.54%) is given, so the reader has no range in hand to check "well inside" against.
- SEVERITY: minor
- FIX: OLD: `a 0.15\% difference in dice` / NEW: `a 0.15\% difference in dice (1.0000 against 0.9985)`

- LINE(S): 514
- QUOTE: `His other chr9q haplotype does not carry this sequence`
- READER-MIND: Two sentences back the subject was PAN027's paternal haplotype and PAN011's chr3q; "His" could still be either man.
- SEVERITY: minor
- FIX: OLD: `His other chr9q haplotype` / NEW: `PAN011's other chr9q haplotype`

- LINE(S): 515
- QUOTE: `the last 3\,Mb of that haplotype with the asm5 preset, and one of 495\,bp (442 matching bases) with asm20`
- READER-MIND: "one of 495 bp" carries over "gives no alignment" by ellipsis, so the reader briefly reads "one" as a haplotype; the parallel is also asymmetric ("the asm5 preset" vs bare "asm20").
- SEVERITY: minor
- FIX: OLD: `and one of 495\,bp (442 matching bases) with asm20` / NEW: `and one alignment of 495\,bp (442 matching bases) with the asm20 preset`

- LINE(S): 490-493
- QUOTE: `is a favourable setting, because recombination is biased toward chromosome ends in the male`
- READER-MIND: The "because" now governs two unrelated claims, so the reader takes the PAR1 recovery as part of why the transmission is a favourable setting rather than as the check on the method that it is.
- SEVERITY: minor
- FIX: OLD: `germline \cite{Bherer2017}, and the same procedure recovers PAR1 sharing between Xp and Yp` / NEW: `germline \cite{Bherer2017}. The same procedure recovers PAR1 sharing between Xp and Yp`

- LINE(S): 522
- QUOTE: `They are accordingly the only regions in which non-homologous copies`
- READER-MIND: The intervening sentence's subjects are PAR1 and the acrocentric short arms singly, so "They" makes the reader check whether it means the two compartments or the two named systems.
- SEVERITY: minor
- FIX: OLD: `They are accordingly the only regions` / NEW: `Those two compartments are accordingly the only regions`

- LINE(S): 522
- QUOTE: `(ratio 1.00 and 1.00, Extended Data Table~\ref{tab:community_tiers})`
- READER-MIND: Ratio of what? The paralogous/allelic ratio was named in the previous subsection, not this one, and two identical values joined by "and" cannot be attached to PAR and the acrocentrics in any order.
- SEVERITY: minor
- FIX: OLD: `(ratio 1.00 and 1.00, Extended Data Table~\ref{tab:community_tiers})` / NEW: `(paralogous/allelic ratio 1.00 in both, Extended Data Table~\ref{tab:community_tiers})`

- LINE(S): 523-524
- QUOTE: `appears in both germlines, consistent with the rDNA exchange system`
- READER-MIND: Which two germlines? The reader has to reconstruct male from the grandfather-to-mother transmission and female from the other two.
- SEVERITY: minor
- FIX: OLD: `in both germlines` / NEW: `in both the male and the female germline`

- LINE(S): 527-528
- QUOTE: `implies no rate of discrete exchange that would conflict with the four discrete 4q/10q transfers`
- READER-MIND: On first parse "implies no rate" reads as "implies the rate is zero", whereas the following sentence shows the point is that the bound is too loose to rule anything out.
- SEVERITY: minor
- FIX: OLD: `the pedigree implies no rate of discrete exchange that would conflict` / NEW: `the pedigree excludes no rate of discrete exchange that would conflict`

- LINE(S): 530
- QUOTE: `($-\ln 0.05/3$)`
- READER-MIND: Without parentheses on the logarithm it can be read as −ln(0.05/3), which would give a different bound.
- SEVERITY: minor
- FIX: OLD: `($-\ln 0.05/3$)` / NEW: `($-\ln(0.05)/3$)`

- LINE(S): 502-503
- QUOTE: `61,874 of them lie on one anti-diagonal, as for a collinear reverse-complement copy`
- READER-MIND: An anti-diagonal of what? No plot is on screen, so the geometric term has no referent until the trailing gloss.
- SEVERITY: minor
- FIX: OLD: `lie on one anti-diagonal` / NEW: `lie on one anti-diagonal of a dot plot`

- LINE(S): 504
- QUOTE: `the release quality control marks a misjoin at the start of the copied block`
- READER-MIND: "the release quality control" reads as a body or pipeline; the reader cannot tell whether it is a file shipped with the release or the release notes.
- SEVERITY: minor
- FIX: OLD: `the release quality control` / NEW: `the release's quality control`

- LINE(S): 505-506
- QUOTE: `while the match to his own chr9q falls away`
- READER-MIND: "his own chr9q" — the sentence's subject is PAN027's paternal terminus, so "his" needs a fresh anchor; it points back to PAN011.
- SEVERITY: minor
- FIX: OLD: `the match to his own chr9q falls away` / NEW: `the match to PAN011's own chr9q falls away`


### discussion — Discussion (lines 533–650) — 31 flags (6 blocker, 25 minor)

## Review

**Diagnosis.** The slice is a six-paragraph Discussion. Most paragraphs are well built, but several sentences stall the reader at a pronoun or an elided comparison: "such a ratio" at 580 has no named antecedent; "That makes it … although it does not demonstrate that exchange occurs within it" (575–576) runs three different referents through "it"; "Our data do not test these functions" (609) lands right after six *functional classes*; the appended "rather than from blood" (621) has lost the clause it contrasts with; and the telomere-rank sentence (618–620) jams a three-end list into a single parenthetical chain. Minor items are mainly stacked parentheticals, unresolved within/between ellipses, and one term used in two forms in the same paragraph (heterologous/non-homologous).

---

- LINE(S): 578, 580
- QUOTE: "With one value per pair of arms, paralogs are 1.8-fold more diverged than alleles within 10\,kb of the telomere, against 6.3-fold beyond."
- READER-MIND: "Paralogs/alleles" is jargon the reader must unpack here, and the standalone sentence never names the quantity it reports — so the next sentence, "what such a ratio is", asks the reader to recall a ratio that was never called a ratio.
- SEVERITY: blocker
- FIX: OLD: "With one value per pair of arms, paralogs are 1.8-fold more diverged than alleles within 10\,kb of the telomere, against 6.3-fold beyond." / NEW: "With one value per pair of arms, the paralogous/allelic ratio is 1.8 within 10\,kb of the telomere, against 6.3 beyond."

- LINE(S): 535–536
- QUOTE: "conversion tracts pass from parent to child. Within a single family the exchange is not visible, and three transmissions in one pedigree show none outside PAR1"
- READER-MIND: The previous sentence says tracts demonstrably pass from parent to child, and this one says exchange is not visible within a single family. Is this a contradiction or a distinct, narrower claim? The reader needs a turn signal.
- SEVERITY: blocker
- FIX: OLD: "Within a single family the exchange is not visible, and" / NEW: "Within a single family, however, the exchange is not visible, and"

- LINE(S): 575–576
- QUOTE: "That makes it a candidate participant in the exchange we quantify, although it does not demonstrate that exchange occurs within it."
- READER-MIND: Which "it" is the repeat, which is the inference, and which is the site of exchange? Three "it"s with three different referents in one sentence.
- SEVERITY: blocker
- FIX: OLD: "That makes it a candidate participant in the exchange we quantify, although it does not demonstrate that exchange occurs within it." / NEW: "That makes the repeat a candidate participant in the exchange we quantify, although it does not demonstrate that exchange occurs within the repeat."

- LINE(S): 609
- QUOTE: "Our data do not test these functions. If they hold, PHRs provide both"
- READER-MIND: "Functions" was just used for the six functional classes of Extended Data Fig. 2, two sentences above. Is the paper saying it does not test those classes, or the buffering/novel-variant role proposed by earlier work (the immediately preceding sentence)?
- SEVERITY: blocker
- FIX: OLD: "Our data do not test these functions. If they hold," / NEW: "Our data do not test these proposed roles. If they hold,"

- LINE(S): 618–620
- QUOTE: "reproduce two of the three shortest ends of that study, 12p and 17p ranking first and fourth of 39 ends without the acrocentric short arms and the sex chromosomes and 20q tenth, but not its longest"
- READER-MIND: Where does the subordinate clause end? The second "and" could attach "20q tenth" to the 39-end set, to the ranking clause, or start a new item. The contrast "but not its longest" arrives before the reader has finished parsing the list it contrasts with.
- SEVERITY: blocker
- FIX: OLD: "ends of that study, 12p and 17p ranking first and fourth of 39 ends without the acrocentric short arms and the sex chromosomes and 20q tenth, but not its longest" / NEW: "ends of that study --- 12p and 17p ranking first and fourth of 39 ends without the acrocentric short arms and the sex chromosomes, and 20q tenth --- but not its longest"

- LINE(S): 621–622
- QUOTE: "Our telomeres come from lymphoblastoid cell lines, whose telomere lengths do not represent those of primary tissue"
- READER-MIND: "rather than from blood" arrives four clauses later, so the reader has already attached "whose telomere lengths…" as the main point and must back up to find what is being contrasted with blood (the source used by the study just cited).
- SEVERITY: blocker
- FIX: OLD: "Our telomeres come from lymphoblastoid cell lines, whose telomere lengths do not represent those of primary tissue \cite{Lucas2026}, rather than from blood, and we did not test whether this explains the difference." / NEW: "Our telomeres come from lymphoblastoid cell lines rather than from blood, and their lengths do not represent those of primary tissue \cite{Lucas2026}; we did not test whether this explains the difference."

- LINE(S): 535
- QUOTE: "because the pairs of arms that differ most in the interior are less divergent in their terminal 10\,kb"
- READER-MIND: Less divergent than what, and comparing which pairs? The omitted comparison ("than in the interior") is the whole point of the clause.
- SEVERITY: minor
- FIX: OLD: "are less divergent in their terminal 10\,kb" / NEW: "are less divergent in their terminal 10\,kb than in the interior"

- LINE(S): 535
- QUOTE: "in mouse meiotic prophase, where most of the shared sequence is satellite, an association that leaves open whether proximity causes exchange"
- READER-MIND: "an association" sits directly after "satellite", so it reads as an apposition to the satellite content rather than to the sharing–contact correlation just stated.
- SEVERITY: minor
- FIX: OLD: "where most of the shared sequence is satellite, an association that leaves open whether proximity causes exchange" / NEW: "where most of the shared sequence is satellite; this association leaves open whether proximity causes exchange"

- LINE(S): 539–540
- QUOTE: "yet the order in which those modules lie along the arm is not conserved"
- READER-MIND: Which modules? "Modules" is the paper's term (Extended Data Fig. 8's caption) but this is its first appearance in the Discussion, with nothing to attach "those" to.
- SEVERITY: minor
- FIX: OLD: "the order in which those modules lie along the arm" / NEW: "the order in which those shared modules lie along the arm"

- LINE(S): 541
- QUOTE: "median Spearman $\rho$ 0.02 between communities and 0.21 within, one-sided Mann--Whitney $p = 0.02$, and $p = 0.04$ when we permute"
- READER-MIND: The parenthetical stacks a null value, two medians, a test, and a permutation control in one comma chain; the permutation clause reads as a third test in the same series rather than a control on the same comparison.
- SEVERITY: minor
- FIX: OLD: "0.21 within, one-sided Mann--Whitney $p = 0.02$, and $p = 0.04$ when we permute" / NEW: "0.21 within; one-sided Mann--Whitney $p = 0.02$, and $p = 0.04$ when we permute"

- LINE(S): 542–543
- QUOTE: "and the length of the shared blocks (median 13.9 versus 9.9 kb)"
- READER-MIND: "13.9 versus 9.9" of what grouping? The within/between labels were given for the Jaccard value one parenthesis earlier and silently dropped here.
- SEVERITY: minor
- FIX: OLD: "the length of the shared blocks (median 13.9 versus 9.9 kb)" / NEW: "the length of the shared blocks (median 13.9 kb within versus 9.9 kb between communities)"

- LINE(S): 552
- QUOTE: "This compartment is also internally organized."
- READER-MIND: The whole previous paragraph was about the compartment's internal architecture, so "also internally organized" points at nothing new; the reader cannot tell that this paragraph is about arm type (p versus q) composition of communities.
- SEVERITY: minor
- FIX: OLD: "This compartment is also internally organized." / NEW: "The compartment is also organized by arm type."

- LINE(S): 557–559
- QUOTE: "where proximity favours ectopic recombination that keeps those sequences homogenized, and that shared sequence and shared function in turn promote co-localization"
- READER-MIND: Is "and that shared sequence and shared function…" a second clause of the model, a consequence of the first, or a separate claim? As written it reads as a fifth item in a long "is that…" chain.
- SEVERITY: minor
- FIX: OLD: "that keeps those sequences homogenized, and that shared sequence and shared function in turn promote co-localization" / NEW: "that keeps those sequences homogenized; on this model, shared sequence and shared function in turn promote co-localization"

- LINE(S): 565–566
- QUOTE: "Population-scale recombination maps built from haplotype-resolved assemblies point the same way:"
- READER-MIND: The same way as the acrocentric nucleolus example immediately before, or as the co-localization model two sentences before? Both are live antecedents.
- SEVERITY: minor
- FIX: OLD: "point the same way: the recombination rates" / NEW: "point the same way as the acrocentric case: the recombination rates"

- LINE(S): 581–583
- QUOTE: "copies on different acrocentric short arms about 504,000 generations ago (1.21\%)"
- READER-MIND: The first parenthetical labels its number ("allelic divergence 0.48\%"); the second gives a bare percentage with no label, so the reader has to guess whether 1.21\% is paralogous or allelic divergence.
- SEVERITY: minor
- FIX: OLD: "about 504,000 generations ago (1.21\%)" / NEW: "about 504,000 generations ago (allelic divergence 1.21\%)"

- LINE(S): 583–584
- QUOTE: "because exchange does not make a genealogy shallow, it makes both loci a single pool"
- READER-MIND: Two independent clauses joined by a comma after "because"; the reader briefly reads "it" as the main clause of "because" and loses the antithesis.
- SEVERITY: minor
- FIX: OLD: "does not make a genealogy shallow, it makes both loci" / NEW: "does not make a genealogy shallow: it makes both loci"

- LINE(S): 585–588
- QUOTE: "the average block's common ancestor is 5.9 times older than that of two alleles, the sequence beyond 10\,kb of the telomere 6.3 times, the terminal 10\,kb 1.8 times"
- READER-MIND: The sentence introduces $R$ as a ratio of genealogical depths and then gives three "times older" values without ever saying these are values of $R$, so the later "where mixing is complete $R = 1$" changes vocabulary mid-list. "The average block" is also a table row the reader cannot see here.
- SEVERITY: minor
- FIX: OLD: "the average block's common ancestor is 5.9 times older than that of two alleles, the sequence beyond 10\,kb of the telomere 6.3 times, the terminal 10\,kb 1.8 times, and where mixing is complete $R = 1$" / NEW: "$R$ is 5.9 for the average block, 6.3 for the sequence beyond 10\,kb of the telomere and 1.8 for the terminal 10\,kb, and $R = 1$ where mixing is complete"

- LINE(S): 588–589
- QUOTE: "to 0.09 in the least cohesive community (C6, whereas C4 is a residual pairing, Extended Data Table"
- READER-MIND: Why does C4 appear inside a parenthetical about C6? The aside is bolted into the middle of a three-part parenthesis and the reader must decide whether it qualifies the mixed number, the community, or the table.
- SEVERITY: minor
- FIX: OLD: "(C6, whereas C4 is a residual pairing, Extended Data Table~\ref{tab:community_tiers})" / NEW: "(C6, whereas C4 is a residual pairing; Extended Data Table~\ref{tab:community_tiers})"

- LINE(S): 590–592
- QUOTE: "whereas the absolute times inherit the uncertainty from GC-biased gene conversion"
- READER-MIND: Which absolute times? The 200,000- and 504,000-generation figures were two sentences back, separated by the $R$ values; the reader needs the noun repeated.
- SEVERITY: minor
- FIX: OLD: "the absolute times inherit the uncertainty" / NEW: "the absolute coalescence times inherit the uncertainty"

- LINE(S): 602–603
- QUOTE: "The copy-number-aware enrichment pattern reflects this block-scale organization. Three of the six functional classes"
- READER-MIND: The reader asks "in what way does it reflect that?" and the answer is the list that follows, but the full stop breaks the link so the next sentence reads as a new topic.
- SEVERITY: minor
- FIX: OLD: "reflects this block-scale organization. Three of the six functional classes" / NEW: "reflects this block-scale organization: three of the six functional classes"

- LINE(S): 614–615
- QUOTE: "starting within 5\,kb of its telomere-proximal end in CHM13"
- READER-MIND: "its" could be the gene or the arm, and an arm has no telomere-proximal end; the reader cannot tell what is being measured from.
- SEVERITY: minor
- FIX: OLD: "starting within 5\,kb of its telomere-proximal end in CHM13" / NEW: "starting within 5\,kb of the telomere-proximal end of the tract in CHM13"

- LINE(S): 616
- QUOTE: "alongside the shared repeat architecture shapes its homogenization"
- READER-MIND: The nearest singular noun is "the shared repeat architecture", so "its homogenization" momentarily reads as the architecture's rather than the arm's.
- SEVERITY: minor
- FIX: OLD: "shapes its homogenization" / NEW: "shapes the arm's homogenization"

- LINE(S): 618
- QUOTE: "The telomere tracts assembled next to our 18,794 windows"
- READER-MIND: "Windows" has not been introduced in the Discussion; the reader cannot tell what the 18,794 items are.
- SEVERITY: minor
- FIX: OLD: "next to our 18,794 windows" / NEW: "next to our 18,794 telomere-anchored windows"

- LINE(S): 623–625
- QUOTE: "$\rho = 0.34$ over 35 such ends, permutation $p = 0.04$, longer telomeres at less homogenized ends, and $\rho = 0.01$"
- READER-MIND: Four items of different kinds (value, test, direction, second value) are comma-chained, and "35 such ends" is left for the reader to identify; the direction of the correlation arrives after the p-value, which makes it look like a fifth statistic.
- SEVERITY: minor
- FIX: OLD: "over 35 such ends, permutation $p = 0.04$, longer telomeres at less homogenized ends, and $\rho = 0.01$" / NEW: "over 35 such ends, with longer telomeres at less homogenized ends, permutation $p = 0.04$; and $\rho = 0.01$"

- LINE(S): 632–633
- QUOTE: "in 32\% of pachytene cells, which has been proposed as the setting for ectopic pairing"
- READER-MIND: What has been proposed as the setting — the 32\% of cells, the bouquet-stage association, or the pachytene stage?
- SEVERITY: minor
- FIX: OLD: "pachytene cells, which has been proposed as the setting for ectopic pairing" / NEW: "pachytene cells, an association proposed as the setting for ectopic pairing"

- LINE(S): 639
- QUOTE: "subtelomeres of heterologous chromosomes that cluster at the nuclear periphery"
- READER-MIND: The paragraph's stated topic is exchange between non-homologous ends and uses "non-homologous" four times; "heterologous" here makes the reader check whether a different class of chromosomes is meant.
- SEVERITY: minor
- FIX: OLD: "subtelomeres of heterologous chromosomes" / NEW: "subtelomeres of non-homologous chromosomes"

- LINE(S): 641–642
- QUOTE: "are biased toward copies on other chromosomes, the reverse of the genome-wide pattern"
- READER-MIND: The genome-wide pattern is never stated in this paper, so the comparison is undefined; the reader must supply from outside knowledge that genome-wide duplications mostly sit on the same chromosome.
- SEVERITY: minor
- FIX: OLD: "the reverse of the genome-wide pattern \cite{Aqil2026}" / NEW: "the reverse of the genome-wide pattern, in which duplicated copies mostly lie on the same chromosome \cite{Aqil2026}"

- LINE(S): 643
- QUOTE: "These systems differ in what they exchange, satellites or gene families, and in when, at meiosis or at mitosis."
- READER-MIND: "differ … in when" is missing its verb, so the reader has to supply "they exchange" and momentarily reads the meiosis/mitosis pair as the second thing exchanged.
- SEVERITY: minor
- FIX: OLD: "and in when, at meiosis or at mitosis" / NEW: "and in when they exchange, at meiosis or at mitosis"

- LINE(S): 644–645
- QUOTE: "Where nuclear organization has been examined, the ends that share sequence also meet,"
- READER-MIND: "also" could mean "as well as sharing sequence" or "as in humans"; but the point being made is that the *same* ends that share sequence are the ones in contact.
- SEVERITY: minor
- FIX: OLD: "the ends that share sequence also meet," / NEW: "the ends that share sequence are the ones that meet,"

- LINE(S): 651–652
- QUOTE: "Three kinds of data would address these questions: germline-stage contact maps and larger multigenerational pedigrees"
- READER-MIND: The sentence promises three kinds of data but the list is punctuated as two items joined by "together with", so the reader counts two and re-reads.
- SEVERITY: minor
- FIX: OLD: "germline-stage contact maps and larger multigenerational pedigrees with complete, haplotype-resolved telomere-to-telomere assemblies \cite{Cechova2025}, together with orthogonal assays such as FISH \cite{Trask1991}." / NEW: "germline-stage contact maps, larger multigenerational pedigrees with complete, haplotype-resolved telomere-to-telomere assemblies \cite{Cechova2025}, and orthogonal assays such as FISH \cite{Trask1991}."

- LINE(S): 606
- QUOTE: "The other three, WASH endosomal actin, WBP1L/CXCL12 signalling and RPL23A ribosomal and nucleolar functions, do not."
- READER-MIND: The other two items in the series are noun phrases for processes ("sister-chromatid cohesion and chromosome organization"); "WASH endosomal actin" is a bare fragment, so the reader cannot tell whether it names a complex, a class, or a process.
- SEVERITY: minor
- FIX: - (label taken from Extended Data Fig. 2; worth confirming it is the intended printed label)


### main_legends — Main figure legends (lines 677–787) — 21 flags (4 blocker, 17 minor)

Diagnosis: this slice is four figure legends (Fig 1–4), which are read standalone, so terseness is doing real damage in a few places: (1) the Fig 3b parenthetical packs the matrix normalization (Methods) and three separate readings into one ~80-word "(…, Methods, and …, and …)" string; (2) several "the same X" / "the line" / "the PAR1 label" pointers have no antecedent inside the legend; (3) Fig 4a forward-refers to "regime labels" without naming the three regimes the reader must map onto the plot; (4) two elliptical constructions fail (Fig 4c's third colon item; Fig 4d's "(0 of 5, 3 of 15 and 0 of 6 ends form their own clade)") and two numbers arrive unlabelled (C4's 27.2, "2,830 pairs" reused from panel a with a different referent). Everything below is wording/attachment only — no claim, number, citation, label or qualification is touched.

- LINE(S): 750–753
- QUOTE: "(contacts between different sequences of the matrix balanced by iterative correction and eigenvector decomposition (ICE), normalized by PHR region length"
- READER-MIND: Where does the method note stop and the reading of the panel begin? The reader hits "Methods, and the cells joining the maternal and paternal copies … are shown, and the two copies of one arm give the largest value" inside a single parenthesis and cannot tell which items are normalization and which are features to look at.
- SEVERITY: blocker
- FIX: OLD: "(contacts between different sequences of the matrix balanced by iterative correction and eigenvector decomposition (ICE), normalized by PHR region length and scaled to the largest value, Methods, and the cells joining the maternal and paternal copies of one chromosome are shown, and the two copies of one arm give the largest value and 14 of the 20 largest cells)" / NEW: "Contacts between different sequences of the matrix are balanced by iterative correction and eigenvector decomposition (ICE), normalized by PHR region length and scaled to the largest value (Methods). The cells joining the maternal and paternal copies of one chromosome are shown; the two copies of one arm give both the largest value and 14 of the 20 largest cells."

- LINE(S): 745
- QUOTE: "at the PHRs' exact coordinates in the same HG002 Pore-C map at 20 kb"
- READER-MIND: "The same" as what? Nothing earlier in this legend has mentioned a Pore-C map; the reader cannot resolve the comparison.
- SEVERITY: blocker
- FIX: OLD: "in the same HG002 Pore-C map at 20 kb" / NEW: "in the HG002 Pore-C map at 20 kb (the map of \textbf{b})"

- LINE(S): 712–714
- QUOTE: "(same community palette as in b), and the communities occupy distinct regions of the layout."
- READER-MIND: The "and" makes the figure's takeaway ("the communities occupy distinct regions") read as a third descriptive modifier of how the layout was drawn, so the reader skims past the claim.
- SEVERITY: blocker
- FIX: OLD: "(same community palette as in b), and the communities occupy distinct regions of the layout." / NEW: "(same community palette as in b); the communities occupy distinct regions of the layout."

- LINE(S): 773
- QUOTE: "Ratios and regime labels as in the Results and Extended Data Table~\ref{tab:community_tiers}."
- READER-MIND: Which labels are the "regime labels"? The word "regime" appears nowhere else in this legend, so the reader does not know what to look for on the panel.
- SEVERITY: blocker
- FIX: OLD: "Ratios and regime labels as in the Results and Extended Data Table~\ref{tab:community_tiers}." / NEW: "Ratios and the regime labels (complete mixing, cohesive and facultative) as in the Results and Extended Data Table~\ref{tab:community_tiers}."

- LINE(S): 712–713
- QUOTE: "each node coloured by the arm-level community of the PHR paths crossing it"
- READER-MIND: A node can be crossed by PHR paths from more than one community (the Methods specify the dominant one); "the community" leaves the reader unsure which community is meant when paths from several cross.
- SEVERITY: minor
- FIX: OLD: "each node coloured by the arm-level community of the PHR paths crossing it" / NEW: "each node coloured by the dominant arm-level community of the PHR paths crossing it"

- LINE(S): 714
- QUOTE: "C9, C10 and C13 (2,468, 2,911 and 4,691 of 364,706 nodes) lie under larger communities."
- READER-MIND: "Lie under" in a plot — are these communities occluded by the ones drawn over them? Without that, the node counts read as a size note with no consequence.
- SEVERITY: minor
- FIX: OLD: "lie under larger communities" / NEW: "are occluded by larger communities in the layout"

- LINE(S): 714
- QUOTE: "so the PAR1 label marks a C15 node of the main component"
- READER-MIND: Which element of the panel is "the PAR1 label" — a label on the SHOX node, on a community, on a region? The reader has not been told the panel carries region labels.
- SEVERITY: minor
- FIX: OLD: "so the PAR1 label marks a C15 node of the main component" / NEW: "so the PAR1 label in the layout marks a C15 node of the main component"

- LINE(S): 748–749
- QUOTE: "(log scale, zero-contact pairs at the axis floor, and the line is a linear fit)"
- READER-MIND: "The line"? No line has been introduced for panel a, and the three items are glued with "and" so the scale, the floor rule and the fit arrive as one run-on.
- SEVERITY: minor
- FIX: OLD: "(log scale, zero-contact pairs at the axis floor, and the line is a linear fit)" / NEW: "(log scale, with zero-contact pairs at the axis floor; line, linear fit)"

- LINE(S): 773
- QUOTE: "C4 (27.2) is a residual pairing, not a cohesive group."
- READER-MIND: 27.2 of what — arms, pairs, a ratio? The reader cannot attach the number to the quantity just defined (the paralogous/allelic ratio).
- SEVERITY: minor
- FIX: OLD: "C4 (27.2) is a residual pairing, not a cohesive group." / NEW: "C4 (ratio 27.2) is a residual pairing, not a cohesive group."

- LINE(S): 700
- QUOTE: "reach the edge of the 500 kb input flank, whose length is a lower bound."
- READER-MIND: "Whose" sits next to "flank", so the clause can attach to the flank rather than to the 1,110 PHRs whose length is the lower bound.
- SEVERITY: minor
- FIX: OLD: "reach the edge of the 500 kb input flank, whose length is a lower bound." / NEW: "reach the edge of the 500 kb input flank, so their length is a lower bound."

- LINE(S): 696–697
- QUOTE: "coloured by the number of PHRs per 10 kb length bin (pseudo-log scale)"
- READER-MIND: Is the pseudo-log scale on the length axis or on the colouring? The length axis is linear to 500 kb, so the reader needs to know the parenthetical belongs to the colour.
- SEVERITY: minor
- FIX: OLD: "coloured by the number of PHRs per 10 kb length bin (pseudo-log scale)" / NEW: "coloured by the number of PHRs per 10 kb length bin (colour on a pseudo-log scale)"

- LINE(S): 698–699
- QUOTE: "The last column (500+) holds the 1,145 PHRs of 490 kb or more"
- READER-MIND: The label says 500+, the threshold says 490 kb; the reader briefly suspects a typo rather than reading "(500+)" as the column's name.
- SEVERITY: minor
- FIX: OLD: "The last column (500+) holds the 1,145 PHRs of 490 kb or more" / NEW: "The last column, labelled 500+, holds the 1,145 PHRs of 490 kb or more"

- LINE(S): 716–717
- QUOTE: "(p-arms red, q-arms blue)"
- READER-MIND: Red and blue where — the dendrogram branches, the heatmap cells, or the arm labels? The heatmap cells already carry a similarity colour scale.
- SEVERITY: minor
- FIX: OLD: "(p-arms red, q-arms blue)" / NEW: "(p-arm labels red, q-arm labels blue)"

- LINE(S): 753–754
- QUOTE: "are enriched (HG002 Pore-C at 20 kb, $B/W = 0.093$, between/within, 2,830 pairs)"
- READER-MIND: Enriched compared with what, and 2,830 pairs of what? The same 2,830 was the dot count in panel a, so the reader needs to know this one is the arm-pair set used for the test, and that the comparison is within- against between-community.
- SEVERITY: minor
- FIX: OLD: "are enriched (HG002 Pore-C at 20 kb, $B/W = 0.093$, between/within, 2,830 pairs)" / NEW: "exceed between-community contacts (HG002 Pore-C at 20 kb, $B/W = 0.093$, between/within, over the 2,830 pairs)"

- LINE(S): 755–756
- QUOTE: "PHRs established de novo from B6 and CAST telomere-to-telomere (T2T) assemblies"
- READER-MIND: B6 and CAST are mouse strain abbreviations expanded only in the Results; a legend read on its own leaves them undefined.
- SEVERITY: minor
- FIX: OLD: "from B6 and CAST telomere-to-telomere (T2T) assemblies" / NEW: "from C57BL/6 (B6) and CAST/EiJ (CAST) telomere-to-telomere (T2T) assemblies"

- LINE(S): 757–758
- QUOTE: "with zygotene contact (per-bin-pair length-normalized as in a, log) versus PHR Jaccard similarity (line, linear fit)"
- READER-MIND: Which quantity is on x and which on y? Panel a declared them; here the reader must guess from word order.
- SEVERITY: minor
- FIX: OLD: "with zygotene contact (per-bin-pair length-normalized as in a, log) versus PHR Jaccard similarity (line, linear fit)" / NEW: "with zygotene contact on \emph{y} (per-bin-pair length-normalized as in a, log) against PHR Jaccard similarity on \emph{x} (line, linear fit)"

- LINE(S): 777–779
- QUOTE: "(black, 552 to 51 pairs per bin), and for seven communities the median over the pairs of arms inside the community"
- READER-MIND: The colon promised three parallel items ("one curve for each…, the median…, and…"), but the third item drops the leading "one curve for each" and reads as a leftover clause; the reader loses the parallelism.
- SEVERITY: minor
- FIX: OLD: "(black, 552 to 51 pairs per bin), and for seven communities the median over the pairs of arms inside the community" / NEW: "(black, 552 to 51 pairs per bin), and, for seven communities, the median over the pairs of arms inside the community"

- LINE(S): 780–784
- QUOTE: "copies from different ends interleave (0 of 5, 3 of 15 and 0 of 6 ends form their own clade)"
- READER-MIND: How do the three counts relate to "interleave"? The parenthetical is the operational test, but as written it reads as an unrelated appended count, and "3 of 15" looks like a contradiction until the reader works out that it is a test of clading-out.
- SEVERITY: minor
- FIX: OLD: "(0 of 5, 3 of 15 and 0 of 6 ends form their own clade)" / NEW: "(that is, 0 of 5, 3 of 15 and 0 of 6 ends form their own clade)"

- LINE(S): 693–695
- QUOTE: "The seven arms without PHRs in b show no partner in their terminal 500 kb in a."
- READER-MIND: Why is this fact here, and which seven? The sentence follows the two call rules and lands as a new subject without signalling that it is the consequence the reader should draw from them.
- SEVERITY: minor
- FIX: OLD: "The seven arms without PHRs in b show no partner in their terminal 500 kb in a." / NEW: "The seven arms that have no PHR in b show no partner in their terminal 500 kb in a."

- LINE(S): 688–690
- QUOTE: "together with a region track (centromere, PAR [pseudoautosomal region], PHR [pseudo-homolog region] of this study,"
- READER-MIND: The parenthesis after "region track" looks like a definition of a term, when it is the list of classes drawn in that track; the reader takes a beat to work out that it enumerates what is marked.
- SEVERITY: minor
- FIX: OLD: "together with a region track (centromere, PAR" / NEW: "together with a region track marking these regions: centromere, PAR"

- LINE(S): 758–760
- QUOTE: "Most of the shared mouse sequence is satellite DNA next to the centromere (Results)."
- READER-MIND: Why is this in the legend of a mouse contact figure? It arrives with no link to the panel just described, so the reader cannot tell whether it qualifies the left or right sub-panel.
- SEVERITY: minor
- FIX: OLD: "Most of the shared mouse sequence is satellite DNA next to the centromere (Results)." / NEW: "In mouse, most of the shared sequence behind both sub-panels is satellite DNA next to the centromere (Results)."


### m_survey — Methods: survey, exclusions, alignment and PHR detection (lines 788–926) — 30 flags (5 blocker, 25 minor)

- LINE(S): 848–850
- QUOTE: "and at each candidate join we counted the ONT and HiFi reads of the same individual"
- READER-MIND: Nothing in the paragraph has yet been called a "join". The reader cannot tell whether a "candidate join" is the run of Ns, the internal telomeric array, or some other mark.
- SEVERITY: blocker
- FIX: OLD: "at least 2 kb from the flank end), and at each candidate join we counted" / NEW: "at least 2 kb from the flank end) as candidate joins, and at each we counted"

- LINE(S): 853–855
- QUOTE: "whose joins are correct: in 23 an internal telomeric array followed by TAR1"
- READER-MIND: The colon list follows the clause about the eight control flanks, but 23 + 4 + 3 = 30, so it must describe the 30 excluded flanks. The reader has to do the arithmetic to notice the list belongs to the other group.
- SEVERITY: blocker
- FIX: OLD: "whose joins are correct: in 23 an internal telomeric array followed by TAR1 (telomere-associated repeat 1) lies next to a run of Ns, in 4 only a run of Ns marks the join, and in 3 a piece shorter than 10 kb ending in telomeric repeat follows the join." / NEW: "whose joins are correct. Of the 30 excluded flanks, 23 have an internal telomeric array followed by TAR1 (telomere-associated repeat 1) next to a run of Ns, 4 have only a run of Ns at the join, and 3 have a piece shorter than 10 kb ending in telomeric repeat after the join."

- LINE(S): 851–852
- QUOTE: "In 30, no ONT read crosses the join, 0 to 445 kb from the terminal telomere (median 57 kb)"
- READER-MIND: Is the 0–445 kb span where the reads lie or where the join lies? The dangling measurement leaves the reader unsure which object is being localised.
- SEVERITY: blocker
- FIX: OLD: "no ONT read crosses the join, 0 to 445 kb from the terminal telomere (median 57 kb)" / NEW: "no ONT read crosses the join, which lies 0 to 445 kb from the terminal telomere (median 57 kb)"

- LINE(S): 832–833
- QUOTE: "the profile matches 31, 30 and 28 of the 39 ends, and 2 of the ends with sharing do not match it"
- READER-MIND: Which profile is "the profile" (the reference mean profile, or the end's own profile used in the previous sentence)? What does "matches" mean (correlated above the null, correlated at all)? And why 39 ends rather than 41 arms or 48 ends?
- SEVERITY: blocker
- FIX: OLD: "the profile matches 31, 30 and 28 of the 39 ends" / NEW: "the reference profile matches 31, 30 and 28 of the 39 ends"

- LINE(S): 884–885
- QUOTE: "on three other arms (1p, 4q and Xq), which stop by 615\,kb"
- READER-MIND: "which" sits nearest to "(1p, 4q and Xq)", but the 615 kb limit presumably applies to all the listed arms, acrocentric and Xp/Yp included. The reader cannot tell the scope of the number.
- SEVERITY: blocker
- FIX: OLD: "which stop by 615\,kb" / NEW: "where those PHRs stop by 615\,kb"

- LINE(S): 816
- QUOTE: "was reached by at least 47 haplotypes (10\%),"
- READER-MIND: 10% of what population? The denominator (the 465 haplotypes) was never restated in this subsection's threshold.
- SEVERITY: minor
- FIX: OLD: "at least 47 haplotypes (10\%)" / NEW: "at least 47 haplotypes (10\% of the 465)"

- LINE(S): 816–817
- QUOTE: "502 of 31,183 windows, 1.6\%)"
- READER-MIND: What is 31,183, and what is 502 a count of? The elliptical "against" clause asks the reader to reconstruct the baseline comparison.
- SEVERITY: minor
- FIX: OLD: "against 502 of 31,183 windows, 1.6\%)" / NEW: "against 1.6\% of all 31,183 windows, 502)"

- LINE(S): 822–823
- QUOTE: "and with classes of any duplication it is 5.0\%."
- READER-MIND: "classes of any duplication" is compressed to four words; the reader must guess that this is a second permutation with density classes built from duplications of any kind, not only inter-chromosomal ones.
- SEVERITY: minor
- FIX: OLD: "and with classes of any duplication it is 5.0\%" / NEW: "and when the classes are built from any duplication rather than inter-chromosomal ones, it is 5.0\%"

- LINE(S): 827–828
- QUOTE: "and correlated it with the mean profile of the acrocentric short arms"
- READER-MIND: "it" points back to a noun ("profile") that appeared only in the fronted purpose clause, separated by the query description. The reader pauses to find the object of "correlated".
- SEVERITY: minor
- FIX: OLD: "and correlated it with the mean profile" / NEW: "and correlated this profile with the mean profile"

- LINE(S): 808–813
- QUOTE: "following at most five transitive alignment hops at a minimum estimated identity of 98\%, continuing a transitive hop only from an alignment of at least 10\,kb"
- READER-MIND: One sentence stacks three procedural qualifications and a summary clause; by the end the reader has lost which verb ("queried", "continued", "kept", "summarized") governs which condition.
- SEVERITY: minor
- FIX: OLD: "at a minimum estimated identity of 98\%, continuing a transitive hop only from an alignment of at least 10\,kb and keeping sequences reached over at least 3\,kb, and summarized for each" / NEW: "at a minimum estimated identity of 98\%. We continued a hop only from an alignment of at least 10\,kb and kept sequences reached over at least 3\,kb, and summarized for each"

- LINE(S): 808
- QUOTE: "the square root of the ratio of twice the natural logarithm of 466 to 466, about 16\%"
- READER-MIND: "the ratio of twice the natural logarithm of 466 to 466" can be read as 2 ln 466 : 466 or as (2 ln 466)/466; the reader must test both against "about 16\%".
- SEVERITY: minor
- FIX: OLD: "(the square root of the ratio of twice the natural logarithm of 466 to 466, about 16\%)" / NEW: "(the square root of twice the natural logarithm of 466 divided by 466, about 16\%)"

- LINE(S): 808
- QUOTE: "exceeds the model's diameter-two threshold for this graph"
- READER-MIND: "diameter two" is used as a term before it is glossed; only the following sentence ("linked through at most one intermediate") tells the reader what diameter two means.
- SEVERITY: minor
- FIX: "-"

- LINE(S): 814
- QUOTE: "To test whether this sharing is concentrated at chromosome ends"
- READER-MIND: "this sharing" has no earlier named antecedent in the Methods; the previous paragraph speaks only of "sequences reached" and "distinct chromosome origins".
- SEVERITY: minor
- FIX: OLD: "To test whether this sharing is concentrated" / NEW: "To test whether the sharing these queries reach is concentrated"

- LINE(S): 866–867
- QUOTE: "minimizers that make up more than 1\% of the total"
- READER-MIND: 1% of what total? The reader needs "of all minimizers" to understand what the filter acts on.
- SEVERITY: minor
- FIX: OLD: "make up more than 1\% of the total" / NEW: "make up more than 1\% of all minimizers"

- LINE(S): 872–873
- QUOTE: "stopping after four consecutive windows failed the detection criteria"
- READER-MIND: "the detection criteria" points forward; the reader meets a definite reference before the criteria are stated in the next sentence.
- SEVERITY: minor
- FIX: OLD: "windows failed the detection criteria" / NEW: "windows failed the criteria below"

- LINE(S): 874–876
- QUOTE: "which may include its own (so pseudoautosomal Xp/Yp and Xq/Yq, aligned only by chrX and chrY, are also detected)"
- READER-MIND: "its own" — its own what? The reader needs "the window's own chromosome", and then must unpack the parenthetical to see how that makes PAR windows detectable.
- SEVERITY: minor
- FIX: OLD: "which may include its own" / NEW: "which may include the window's own chromosome"

- LINE(S): 882
- QUOTE: "The arm-level result does not depend on the stopping rule or on the scan length."
- READER-MIND: Which result is "the arm-level result"? The reader has just been given a PHR count, not an arm-level quantity.
- SEVERITY: minor
- FIX: OLD: "The arm-level result does not depend" / NEW: "The set of arms with PHRs does not depend"

- LINE(S): 883–884
- QUOTE: "limiting the inward scan to 25--400\,kb gives 15,641"
- READER-MIND: Is the scan limited to the span 25–400 kb, or tried at lengths across that range? "gives 15,641" (one number) implies the latter, but the phrase reads like the former.
- SEVERITY: minor
- FIX: OLD: "limiting the inward scan to 25--400\,kb gives 15,641" / NEW: "limiting the inward scan to any length from 25 to 400\,kb gives 15,641"

- LINE(S): 884
- QUOTE: "unchanged for 18,161 of the 18,794 flanks (96.6\%), on the same 41 arms, and carries"
- READER-MIND: "on the same 41 arms" sits between two claims; the reader cannot tell whether it qualifies the 18,161 unchanged flanks or the repeated scan as a whole.
- SEVERITY: minor
- FIX: "-"

- LINE(S): 878–880
- QUOTE: "A PHR reaches the end of its flank when it covers the whole 500\,kb flank"
- READER-MIND: This sentence arrives between the 5 Mb repeat result and the Yq length changes with no stated link, so the reader cannot see why the lower-bound rule is being told now.
- SEVERITY: minor
- FIX: "-"

- LINE(S): 884
- QUOTE: "because the satellite next to PAR2 (beta satellite, human satellite 3 (HSat3) and a composite satellite in the CHM13 annotation \cite{Nurk2022}) matches sequence"
- READER-MIND: A three-item parenthetical with an internal nested label and citation sits inside a "because" clause; the reader loses the main thread of the explanation.
- SEVERITY: minor
- FIX: OLD: "because the satellite next to PAR2 (beta satellite, human satellite 3 (HSat3) and a composite satellite in the CHM13 annotation \cite{Nurk2022}) matches sequence" / NEW: "because the satellite next to PAR2, which is beta satellite, human satellite 3 (HSat3) and a composite satellite in the CHM13 annotation \cite{Nurk2022}, matches sequence"

- LINE(S): 896–897
- QUOTE: "so the masked call has almost nothing left to test on these ends."
- READER-MIND: "these ends" — the four arms just named (12q, 13q, 7q, 1q), or the 1,270 PHRs? The reader cannot resolve the plural referent.
- SEVERITY: minor
- FIX: OLD: "to test on these ends" / NEW: "to test on these four arms"

- LINE(S): 904–906
- QUOTE: "98.2\% and 99.4\% of the duplications that 4q and 10q share with each other"
- READER-MIND: Which value belongs to 4q and which to 10q? The pairing is only guessable from order, and "Inside the flank" leaves the reader asking which flank.
- SEVERITY: minor
- FIX: OLD: "98.2\% and 99.4\% of the duplications that 4q and 10q share with each other" / NEW: "98.2\% (4q) and 99.4\% (10q) of the duplications that 4q and 10q share with each other" (if that is the mapping)

- LINE(S): 909
- QUOTE: "For the total in CHM13 we took the CHM13 PHRs without those on the acrocentric short arms"
- READER-MIND: The reader meets "the total" with no earlier named total; the purpose of the sentence (what quantity is being defined) is not visible until "summed their lengths".
- SEVERITY: minor
- FIX: OLD: "For the total in CHM13 we took" / NEW: "For the total PHR length in CHM13 we took"

- LINE(S): 914–915
- QUOTE: "20p, whose assembly has an unsequenced gap next to the telomere \cite{Ambrosini2007}"
- READER-MIND: Whose assembly — 20p's, or the Ambrosini et al. assembly the citation points to? The last paragraph listed the HPRC assemblies.
- SEVERITY: minor
- FIX: OLD: "20p, whose assembly has an unsequenced gap" / NEW: "20p, whose assembly in that annotation has an unsequenced gap"

- LINE(S): 919–920
- QUOTE: "carrying the substitutions that give 95\%, 97\% or 99\% identity to it"
- READER-MIND: "it" could be the telomere, the replaced flank sequence, or the 16q sequence. The reader must work out that the insert is a mutated copy of the 16q tip.
- SEVERITY: minor
- FIX: OLD: "the substitutions that give 95\%, 97\% or 99\% identity to it" / NEW: "the substitutions that give 95\%, 97\% or 99\% identity to the 16q sequence"

- LINE(S): 921–922
- QUOTE: "The spiked calls use only the alignments of the 40 spiked flanks as targets, a lower bound of the full call."
- READER-MIND: "spiked flanks" appears here for the first time and is never defined; the trailing appositive "a lower bound of the full call" also lacks a verb tying it to the claim.
- SEVERITY: minor
- FIX: OLD: "The spiked calls use only the alignments of the 40 spiked flanks as targets, a lower bound of the full call." / NEW: "The spiked calls use only the alignments of the 40 flanks carrying the insert as targets, so they are a lower bound on the full call."

- LINE(S): 859
- QUOTE: "The release labels 26 of the 33 as telomere-to-telomere scaffolds"
- READER-MIND: Which release? Several were named earlier in the section, and the reader also cannot tell why the scaffold-versus-contig distinction matters here.
- SEVERITY: minor
- FIX: OLD: "The release labels 26 of the 33" / NEW: "The HPRC release labels 26 of the 33"

- LINE(S): 858
- QUOTE: "which continue across a 100 bp gap of Ns, after 7 and 10 kb of telomeric repeat, into acrocentric short-arm sequence"
- READER-MIND: The events are given out of order; the reader must re-order "after 7 and 10 kb of telomeric repeat" before "across a 100 bp gap of Ns" to see the contig structure.
- SEVERITY: minor
- FIX: OLD: "which continue across a 100 bp gap of Ns, after 7 and 10 kb of telomeric repeat, into acrocentric short-arm sequence" / NEW: "which continue, after 7 and 10 kb of telomeric repeat, across a 100 bp gap of Ns into acrocentric short-arm sequence"

- LINE(S): 797
- QUOTE: "and, for the 29 individuals without one there,"
- READER-MIND: "one" and "there" are both implicit (a superpopulation label; in the HPRC sample metadata). The reader has to backtrack to the start of the clause to recover them.
- SEVERITY: minor
- FIX: OLD: "for the 29 individuals without one there," / NEW: "for the 29 individuals with no superpopulation label in that metadata,"


### m_homog — Methods: terminal CpG island, tests of homogenization, community detection, enrichment (lines 927–1100) — 30 flags (5 blocker, 25 minor)

Diagnosis: the slice is mostly readable, but two passages lose the reader (the duplicon-tree sentence, and the GO-universe paragraph that forward-references its own background as "described above"), plus one elliptical numeric claim ("among their 212") and several undefined/ambiguous tokens (=/X, "drawn families", "donor arm", "closest arm"). Flagged items only; no claim, number or citation changes.

- LINE(S): 963–966
- QUOTE: `spaced copies per window) in 20 haplotypes sampled across superpopulations`
- READER-MIND: One sentence runs from "For each family" through finding, keeping, projecting and tree-building, with three parentheticals and an "or, for…, in…" branch; by "projected them" the reader has lost the subject and the main verb chain.
- SEVERITY: blocker
- FIX: OLD: `in 20 haplotypes sampled across superpopulations among those with a window on every arm of the family, or, for the 11 drawn families and the acrocentric short-arm repeat in which fewer than 8 haplotypes have a window on every arm, in up to 8 haplotypes per arm (16 to 18 haplotypes per family, 27 for the acrocentric short-arm repeat), projected them onto the reference columns, and built neighbour-joining trees from p-distances with gaps treated as missing.` / NEW: `in 20 haplotypes sampled across superpopulations among those with a window on every arm of the family. For the 11 drawn families and the acrocentric short-arm repeat, in which fewer than 8 haplotypes have a window on every arm, we used up to 8 haplotypes per arm (16 to 18 haplotypes per family, 27 for the acrocentric short-arm repeat). We projected the copies onto the reference columns and built neighbour-joining trees from p-distances with gaps treated as missing.`

- LINE(S): 965
- QUOTE: `or, for the 11 drawn families and the acrocentric short-arm repeat in which fewer than 8 haplotypes`
- READER-MIND: "drawn" has not been introduced: the reader does not yet know that trees were drawn for only some families (that arrives at line 968, "were not drawn").
- SEVERITY: blocker
- FIX: OLD: `for the 11 drawn families and the acrocentric short-arm repeat in which fewer than 8 haplotypes have a window on every arm` / NEW: `for the 11 families whose trees are drawn and the acrocentric short-arm repeat, in which fewer than 8 haplotypes have a window on every arm`

- LINE(S): 1044
- QUOTE: `with the copy-number-aware background described above`
- READER-MIND: The background and universe are not described above; they are defined 20 lines later ("A copy entered the analysis…", "The rest of the genome was the background"). The reader searches upward for a definition that is below.
- SEVERITY: blocker
- FIX: OLD: `with the copy-number-aware background described above` / NEW: `with the copy-number-aware background set out below`

- LINE(S): 1096–1097
- QUOTE: `recovered 210 of the 211 PHR terms among their 212`
- READER-MIND: "their 212" has no noun: 212 what — terms called, tests, terms passing? As written the reader cannot tell whether 210 of 211 were recovered out of 212 total terms or whether 212 is a separate count.
- SEVERITY: blocker
- FIX: OLD: `recovered 210 of the 211 PHR terms among their 212` / NEW: `recovered 210 of the 211 PHR terms among the 212 terms it called`

- LINE(S): 1010–1012
- QUOTE: `the exponential of minus the distance divided by the median distance`
- READER-MIND: Ambiguous parse: exp(−d)/median, or exp(−d/median)? The weight actually used is the latter, so a reader can implement the wrong weight.
- SEVERITY: blocker
- FIX: OLD: `(the exponential of minus the distance divided by the median distance)` / NEW: `(the exponential of minus the ratio of the distance to the median distance)`

- LINE(S): 951
- QUOTE: `with =/X operations in the CIGAR string, the compact description of an alignment`
- READER-MIND: The sentence calls the CIGAR string "the compact description of an alignment" but never says what the two symbols `=` and `X` mean, which is exactly what the divergence definition rests on.
- SEVERITY: minor
- FIX: OLD: `with =/X operations in the CIGAR string, the compact description of an alignment` / NEW: `with =/X matching and mismatching operations in the CIGAR string, the compact description of an alignment`

- LINE(S): 953–955
- QUOTE: `For each arm pair we took the median, weighted by aligned base pairs, over records with at least 2\,kb aligned`
- READER-MIND: The median of what, and what does "weights every aligned base pair" contrast with? The reader has to supply "divergence" and "instead of the ≥2 kb filter" themselves.
- SEVERITY: minor
- FIX: OLD: `For each arm pair we took the median, weighted by aligned base pairs, over records with at least 2\,kb aligned (Extended Data Table~\ref{tab:community_tiers}), and Fig.~\ref{fig:fig4}b weights every aligned base pair.` / NEW: `For each arm pair we took the median divergence, weighted by aligned base pairs, over records with at least 2\,kb aligned (Extended Data Table~\ref{tab:community_tiers}); Fig.~\ref{fig:fig4}b instead weights every aligned base pair.`

- LINE(S): 937–940
- QUOTE: `and the island prevalence over all windows of arms other than chrY`
- READER-MIND: The clause has no verb after "Statistics were taken over 30 or 40 windows"; the reader has to import a second "statistics were taken" and may briefly think island prevalence was also taken over the 30/40 windows.
- SEVERITY: minor
- FIX: OLD: `and the island prevalence over all windows of arms other than chrY` / NEW: `and island prevalence was computed over all windows of arms other than chrY`

- LINE(S): 1040
- QUOTE: `The test universe is therefore smaller than the number of copies: 404 gene copies`
- READER-MIND: Smaller than which number? The number of gene records is 61,312 (line 1030) and the universe size (31,966) only arrives at line 1064, so the comparison has no second term yet.
- SEVERITY: minor
- FIX: OLD: `The test universe is therefore smaller than the number of copies:` / NEW: `The test universe is therefore smaller than the 61{,}312 gene records:`

- LINE(S): 1045–1046
- QUOTE: `which is reported alongside each term so that family-driven results`
- READER-MIND: "which" could be the 124 count, the single-family property, or the preceding sentence; the reader cannot tell what is reported alongside each term.
- SEVERITY: minor
- FIX: OLD: `which is reported alongside each term so that family-driven results` / NEW: `a property reported alongside each term so that family-driven results`

- LINE(S): 1047–1051
- QUOTE: `a family counted for a term if one of its PHR copies (in the background, one of its copies)`
- READER-MIND: This universe definition is a single comma-chained sentence, and the parenthetical "(in the background, one of its copies)" is elliptical enough that the reader stalls over which counting rule applies to background families.
- SEVERITY: minor
- FIX: OLD: `the complement as background, a family counted for a term if one of its PHR copies (in the background, one of its copies) carries the term, with the same` / NEW: `the complement as background, and a family counted for a term if one of its PHR copies carries the term (in the background, one of its copies), with the same`

- LINE(S): 977–978
- QUOTE: `only with 18p copies, and we looked for the arms that carry a converted block`
- READER-MIND: Why does the pairing limitation lead to a minimap2 scan of all flanks? The link is a consequence, and "block" is a new term for the fragments just described.
- SEVERITY: minor
- FIX: OLD: `only with 18p copies, and we looked for the arms that carry a converted block` / NEW: `only with 18p copies, so we looked for the arms that carry a converted block`

- LINE(S): 983–984
- QUOTE: `the median divergence to the copies of some other arm, with at least 20 copies, is lower than the median allelic`
- READER-MIND: Does "with at least 20 copies" attach to "some other arm" or to "the copies"? It reads as a possible condition on the copies rather than on the arm.
- SEVERITY: minor
- FIX: OLD: `the median divergence to the copies of some other arm, with at least 20 copies, is lower than the median allelic` / NEW: `the median divergence to the copies of some other arm that has at least 20 copies is lower than the median allelic`

- LINE(S): 982–983
- QUOTE: `and for every other haplotype we kept the record covering most of`
- READER-MIND: Every other haplotype than which? The reader has to recall that the window's own haplotype is the reference point.
- SEVERITY: minor
- FIX: OLD: `and for every other haplotype we kept the record covering most of` / NEW: `and for every haplotype other than the window's own we kept the record covering most of`

- LINE(S): 985–987
- QUOTE: `the principle that sites at which a copy carries the allele of another locus rather than its own, clustered along the sequence, mark converted tracts`
- READER-MIND: The participial insertion "clustered along the sequence" sits late enough that the reader may attach it to "its own" or "another locus" before reaching "mark".
- SEVERITY: minor
- FIX: OLD: `the principle that sites at which a copy carries the allele of another locus rather than its own, clustered along the sequence, mark converted tracts` / NEW: `the principle that clusters of sites at which a copy carries the allele of another locus rather than its own mark converted tracts`

- LINE(S): 989–990
- QUOTE: `the same donor arm in different individuals were merged into positions`
- READER-MIND: Nowhere were the arms labelled donor or recipient; the test compares divergence to "some other arm", so the reader cannot check that "donor arm" means that other arm.
- SEVERITY: minor
- FIX: OLD: `with the same donor arm in different individuals were merged into positions` / NEW: `with the same other arm in different individuals were merged into positions`

- LINE(S): 994–995
- QUOTE: `and per chromosome end the median over haplotypes`
- READER-MIND: The clause is verbless ("and … the median over haplotypes"), so the reader pauses to reconstruct "we took".
- SEVERITY: minor
- FIX: OLD: `and per chromosome end the median over haplotypes` / NEW: `and took the median over haplotypes for each chromosome end`

- LINE(S): 997–998
- QUOTE: `We correlated the median with the ratio between the divergence to the closest arm on another chromosome`
- READER-MIND: Two gaps: "the median" (of telomere length) is a few sentences back, and "closest arm" could mean closest in sequence, in distance from the telomere, or lowest divergence.
- SEVERITY: minor
- FIX: OLD: `We correlated the median with the ratio between the divergence to the closest arm on another chromosome` / NEW: `We correlated that median length with the ratio between the divergence to the least-divergent arm on another chromosome`

- LINE(S): 1012
- QUOTE: `(resolution 1.17 or 1.18 for the reported partition)`
- READER-MIND: Two resolutions are offered for one reported partition with no indication why there are two values or which applies when.
- SEVERITY: minor
- FIX: -

- LINE(S): 1014
- QUOTE: `They gave four distinct partitions`
- READER-MIND: "They" most plausibly means the 1,000 seeds, but the sentence's subject was "we" in the previous sentence, so the reader checks the antecedent.
- SEVERITY: minor
- FIX: OLD: `They gave four distinct partitions` / NEW: `The 1,000 runs gave four distinct partitions`

- LINE(S): 1018–1021
- QUOTE: `compared the within-community counts with the corresponding counts across all`
- READER-MIND: Counts of what? The reader must guess that these are counts of same-type pairs (as opposed to mixed pairs, or pairs at all).
- SEVERITY: minor
- FIX: OLD: `and compared the within-community counts with the corresponding counts across all 820 possible pairs` / NEW: `and compared the number of same-type pairs within communities with the corresponding number across all 820 possible pairs`

- LINE(S): 967–968
- QUOTE: `Six families had copies on one arm only and were not drawn.`
- READER-MIND: Six of which set — the 130 families considered or the 30 tested? The reader needs the scope to follow the tree count.
- SEVERITY: minor
- FIX: OLD: `Six families had copies on one arm only and were not drawn.` / NEW: `Six of the 30 tested families had copies on one arm only and were not drawn.`

- LINE(S): 968–969
- QUOTE: `the same procedure on the adjacent 100\,kb of unique`
- READER-MIND: Adjacent to what — the telomere, the window, the PHR? The control only makes sense with the referent named.
- SEVERITY: minor
- FIX: OLD: `the same procedure on the adjacent 100\,kb of unique sequence` / NEW: `the same procedure on the 100\,kb of unique sequence adjacent to each window`

- LINE(S): 969
- QUOTE: `whose flank is itself pseudoautosomal`
- READER-MIND: "whose" attaches to the four families, but families do not have flanks; the reader has to redirect it to the arms.
- SEVERITY: minor
- FIX: OLD: `whose flank is itself pseudoautosomal.` / NEW: `whose flanks are themselves pseudoautosomal.`

- LINE(S): 972–973
- QUOTE: `removing copies with less than 90\% of columns`
- READER-MIND: 90% of which columns? The reader cannot tell that this is the fraction of the alignment's columns the copy occupies (its coverage).
- SEVERITY: minor
- FIX: OLD: `removing copies with less than 90\% of columns` / NEW: `removing copies with less than 90\% of alignment columns`

- LINE(S): 974–975
- QUOTE: `in at least three fragments between arms with simulated $p < 0.05$ divided by the number of batches`
- READER-MIND: Three requirements are stacked without separators — fragment count, being between arms, and the threshold — and "divided by" dangles off "arms with simulated p".
- SEVERITY: minor
- FIX: OLD: `in at least three fragments between arms with simulated $p < 0.05$ divided by the number of batches` / NEW: `in at least three inter-arm fragments with simulated $p < 0.05$ divided by the number of batches`

- LINE(S): 942
- QUOTE: `measured from the telomere-proximal end of each of the 46 CHM13 windows`
- READER-MIND: 46 is unexplained here; the reader must recall from elsewhere that CHM13 has 46 arm ends (no chrY).
- SEVERITY: minor
- FIX: OLD: `of each of the 46 CHM13 windows` / NEW: `of each of the 46 CHM13 windows (one per arm end)`

- LINE(S): 1086
- QUOTE: `We used an any-overlap definition of a PHR gene only to check`
- READER-MIND: "any-overlap" — of what with what? The reader must infer gene-annotation-overlapping-PHR, in contrast to the midpoint rule used above.
- SEVERITY: minor
- FIX: OLD: `We used an any-overlap definition of a PHR gene only to check` / NEW: `We used a definition in which any gene annotation overlapping a PHR counts as a PHR gene, only to check`

- LINE(S): 1091–1094
- QUOTE: `the CHM13 control set of the contact analysis (Contact`
- READER-MIND: "the contact analysis" is named here for the first time; the reader cannot tell whether it means the 3D-contact section or the alignment-based analysis.
- SEVERITY: minor
- FIX: OLD: `the CHM13 control set of the contact analysis (Contact` / NEW: `the CHM13 control set of the 3D contact analysis (Contact`

- LINE(S): 1099
- QUOTE: `in place of the 65 of CHM13`
- READER-MIND: "the 65 of CHM13" — 65 of what? The reader has to supply "DUX4 copies in the CHM13 PHR target".
- SEVERITY: minor
- FIX: OLD: `in place of the 65 of CHM13` / NEW: `in place of the 65 CHM13 copies`


### m_clustering — Methods: clustering, contact controls, alignment-free check, Hi-C pipeline, simulation (lines 1101–1258) — 31 flags (14 blocker, 17 minor)

## Diagnosis

The slice is dense, procedure-heavy text and reads well where each step is one short sentence. It breaks down in five recurring ways: (1) a few giant sentences that pack a whole procedure plus a long parenthetical into one breath (duplication control; community-level $B/W$; the arm-level matrix build); (2) numbers given without saying what they measure (the "most shared ends" values, the 0.1%/5.6% pair); (3) one failed coordination and one failed fronted modifier ("plus … chr8q flanks … and … chr5p flank"; "As a comparison window of mostly unique sequence…"); (4) criteria and descriptions run together as relative clauses (the uniquely-mappable bins); and (5) small antecedent slips ("its own counting as one", "rebuilt both", "the flanks" meaning the 100 kb windows where "flanks" elsewhere means the 500 kb windows).

- LINE(S): 1134-1138
- QUOTE: "similarity-contact correlation on the PHR pairs that found controls (100 of 357 in CHM13, 215 of 734 in"
- READER-MIND: Pairs cannot find controls; and are 100/215 the PHR pairs that kept a control or the number of controls?
- SEVERITY: blocker
- FIX: OLD: "the PHR pairs that found controls" / NEW: "the PHR pairs for which controls were found"

- LINE(S): 1134-1138
- QUOTE: "For the duplication control we drew pairs of segmental duplications from the same genome"
- READER-MIND: One ~85-word sentence chains the SD source, the locus filters, the caliper match and the correlation; the reader loses the thread before the result.
- SEVERITY: blocker
- FIX: OLD: "(caliper 0.25, up to three controls per PHR pair, without replacement), and computed the same" / NEW: "(caliper 0.25, up to three controls per PHR pair, without replacement). We then computed the same"

- LINE(S): 1135-1136
- QUOTE: "both loci at least 1 Mb from chromosome ends and outside acrocentric short arms (interstitial and"
- READER-MIND: The parenthetical sits after "acrocentric short arms", so it reads as a description of those arms, not of the control loci.
- SEVERITY: blocker
- FIX: OLD: "with both loci at least 1 Mb from chromosome ends and outside acrocentric short arms (interstitial and pericentromeric), matched" / NEW: "with both loci interstitial or pericentromeric, at least 1 Mb from chromosome ends and outside acrocentric short arms, matched"

- LINE(S): 1119
- QUOTE: "19p) are recovered in 0.1\% and 5.6\% of replicates."
- READER-MIND: Which of the two rates is neighbour-joining and which is UPGMA? The C12 sentence names them; this one leaves the order to be guessed.
- SEVERITY: blocker
- FIX: "-" (label the two rates with their methods as in the C12 sentence)

- LINE(S): 1151
- QUOTE: "The most shared ends are chrYp (0.943), the acrocentric short arms (chr13p 0.916, chr22p 0.912, chr15p 0.904"
- READER-MIND: 0.943 of what? The preceding sentence gave two per-flank numbers (own chromosome 0.972, best other chromosome 0.206), so the reader cannot tell which quantity these arm-level values are.
- SEVERITY: blocker
- FIX: "-" (name the quantity, and whether it is a per-arm median)

- LINE(S): 1165-1166
- QUOTE: "The k-mer PHRs lay on the same 41 arms, plus 5--10\,kb next to the telomere on 371 chr8q"
- READER-MIND: "plus … and 10 kb on one chr5p flank" has no head noun: the reader cannot see that these are extra PHRs on two arms that have no alignment PHR.
- SEVERITY: blocker
- FIX: OLD: "The k-mer PHRs lay on the same 41 arms, plus 5--10\,kb next to the telomere on 371 chr8q" / NEW: "The k-mer PHRs lay on the same 41 arms, plus, on two arms without an alignment PHR, 5--10\,kb next to the telomere on 371 chr8q"

- LINE(S): 1218
- QUOTE: "As a comparison window of mostly unique sequence we repeated the calculation on"
- READER-MIND: A fronted modifier with no noun yet attached; the reader only learns 30 words later that the "comparison window" is the 100 kb flank.
- SEVERITY: blocker
- FIX: OLD: "As a comparison window of mostly unique sequence we repeated the calculation on the 100\,kb immediately centromere-ward of each PHR, outside the called PHR and" / NEW: "As a comparison we repeated the calculation on the 100\,kb immediately centromere-ward of each PHR, a window of mostly unique sequence outside the called PHR and"

- LINE(S): 1212-1215
- QUOTE: "partition, and summarized the contrast as $B/W$, the mean contact of"
- READER-MIND: The whole $B/W$ definition sits in one sentence with a 40-word parenthetical about pair counts wedged between the subject and the verb.
- SEVERITY: blocker
- FIX: OLD: "partition, and summarized the contrast as $B/W$, the mean contact of" / NEW: "partition. We summarized the contrast as $B/W$, the mean contact of" (and consider promoting the haplotype-copy parenthetical to its own sentence)

- LINE(S): 1242
- QUOTE: "the bins that received at least 20 simulated reads, whose simulated reads return to their own chromosome in at least 95\% of cases"
- READER-MIND: Are the relative clauses selection criteria or a description of the bins already marked? The reader cannot tell what rule produced the 4.5%/13.9%.
- SEVERITY: blocker
- FIX: OLD: "the bins that received at least 20 simulated reads, whose simulated reads return to their own chromosome in at least 95\% of cases and that receive at most 5\% of their reads from another chromosome." / NEW: "the bins that met three criteria: at least 20 simulated reads, at least 95\% of those simulated reads placed on their own chromosome, and at most 5\% of their reads coming from another chromosome."

- LINE(S): 1237
- QUOTE: "length, base qualities and mismatch positions of a random real read of the same mate, with random bases over its 5$'$ soft clip"
- READER-MIND: "the same mate" as what, and whose soft clip is "its" — the simulated read's or the real read's?
- SEVERITY: blocker
- FIX: OLD: "a random real read of the same mate, with random bases over its 5$'$ soft clip and the sequence of the partner locus over its 3$'$ soft clip" / NEW: "a random real read of the same mate (read 1 or read 2) as the simulated read, with random bases over the simulated read's 5$'$ soft clip and the sequence of the partner locus over its 3$'$ soft clip"

- LINE(S): 1249
- QUOTE: "is the sum of the lower or upper bounds over all pairs of ends on different chromosomes divided by the sum"
- READER-MIND: "or" leaves the reader unable to tell whether this is one share or two (a lower and an upper).
- SEVERITY: blocker
- FIX: OLD: "is the sum of the lower or upper bounds over all pairs" / NEW: "is the sum of the lower bounds, or of the upper bounds, over all pairs"

- LINE(S): 1113
- QUOTE: "arm-level matrix as the mean pairwise Jaccard distance from the full matrix of all 15,641 PHRs against each other"
- READER-MIND: Does resampling change the underlying distances, or are they read from the fixed all-pairs matrix? "the full matrix" contrasts with nothing the reader can name here.
- SEVERITY: blocker
- FIX: OLD: "as the mean pairwise Jaccard distance from the full matrix of all 15,641 PHRs against each other" / NEW: "as the mean pairwise Jaccard distance among the resampled PHRs, taken from the all-against-all matrix of all 15,641 PHRs" (confirm this is the intended reading)

- LINE(S): 1117-1118
- QUOTE: "The five acrocentric short arms are recovered in every replicate, and so is their grouping with 4p."
- READER-MIND: 4p appears from nowhere; the reader just met C7 as the five acrocentric arms, so a grouping with 4p needs to be set against our own partition (where 4p stands alone).
- SEVERITY: blocker
- FIX: OLD: "and so is their grouping with 4p." / NEW: "and so is their grouping with 4p, which is a single-arm community in our partition."

- LINE(S): 1152-1153
- QUOTE: "seven arms on which the alignment caller found no sharing rank low on the same list: chr3p last of 48,"
- READER-MIND: "ranks 41 to 47" spans seven ranks but only five arms are named after chr3p (last of 48), so the reader cannot place them.
- SEVERITY: blocker
- FIX: "-" (check and reconcile the arithmetic; the list must account for every rank named)

- LINE(S): 1103-1106
- QUOTE: "and cutting the dendrogram into 14 clusters gave"
- READER-MIND: The sentence runs UPGMA setup, silhouette, agreement with Leiden and the purpose disclaimer into one 70-word chain; the purpose arrives before the reader has finished the result.
- SEVERITY: minor
- FIX: OLD: "communities, and we use this dendrogram as a heatmap ordering, not as a" / NEW: "communities. We use this dendrogram as a heatmap ordering, not as a"

- LINE(S): 1110-1111
- QUOTE: "trees were assessed with a bootstrap of the arm-level matrix. In each of 1,000 replicates we"
- READER-MIND: The bootstrap was introduced two lines above; this paragraph restarts as if the reader had not read it.
- SEVERITY: minor
- FIX: OLD: "trees were assessed with a bootstrap of the arm-level matrix. In each of 1,000 replicates we" / NEW: "In each of 1,000 replicates we"

- LINE(S): 1112
- QUOTE: "resampled the PHRs of every arm with replacement (15,641 PHRs, arm sizes kept)"
- READER-MIND: Is 15,641 the resampled total or the original count, and what exactly is "kept"?
- SEVERITY: minor
- FIX: OLD: "(15,641 PHRs, arm sizes kept)" / NEW: "(15,641 PHRs in total, with every arm keeping its own count)"

- LINE(S): 1114-1115
- QUOTE: "are recovered in at least 94\% of replicates by both methods, C6 in all of them."
- READER-MIND: "recovered" has not been cashed out (recovered as a clade?), and "C6 in all of them" is an ellipsis for "in all replicates under both methods".
- SEVERITY: minor
- FIX: OLD: "are recovered in at least 94\% of replicates by both methods, C6 in all of them." / NEW: "are recovered as a clade in at least 94\% of replicates by both methods, C6 in every replicate under both."

- LINE(S): 1120-1121
- QUOTE: "$F_{ST}$ carries a block-jackknife 95\% interval, per-pair Spearman $\rho$ values carry intervals from a"
- READER-MIND: This list of reporting conventions arrives with no frame at the end of a paragraph about the clustering bootstrap; the reader cannot see why it is here.
- SEVERITY: minor
- FIX: OLD: "$F_{ST}$ carries a block-jackknife 95\% interval" / NEW: "For the statistics reported in the Results, $F_{ST}$ carries a block-jackknife 95\% interval"

- LINE(S): 1127-1129
- QUOTE: "enter as the pair sum and as the absolute difference between the"
- READER-MIND: "enter" what — the reader only learns two sentences later that these are the regression covariates; also "the terminal 500 kb" is not anchored to an arm or a flank.
- SEVERITY: minor
- FIX: OLD: "enter as the pair sum and as the absolute difference between the" / NEW: "enter the regression as the pair sum and as the absolute difference between the"

- LINE(S): 1132
- QUOTE: "of 41 arms in each HG002 dataset and 652 pairs of 37 arms in CHM13 Hi-C (arms with contacts)."
- READER-MIND: Does "(arms with contacts)" restrict the CHM13 count only or both datasets?
- SEVERITY: minor
- FIX: OLD: "and 652 pairs of 37 arms in CHM13 Hi-C (arms with contacts)." / NEW: "and, in CHM13 Hi-C, 652 pairs of the 37 arms that have contacts."

- LINE(S): 1139
- QUOTE: "Standardized mean differences against these PHR pairs"
- READER-MIND: Standardized mean differences of what variable? The reader has to infer the three matching variables.
- SEVERITY: minor
- FIX: OLD: "Standardized mean differences against these PHR pairs" / NEW: "For the three matching variables, standardized mean differences against these PHR pairs"

- LINE(S): 1140
- QUOTE: "the target of the enrichment control above. The contrast between PHR pairs and matched control pairs is"
- READER-MIND: "the enrichment control" is not the subsection title ("Copy-number-aware gene ontology enrichment"), so the back-reference is hard to place; and "the contrast" has no named quantity.
- SEVERITY: minor
- FIX: OLD: "the target of the enrichment control above" / NEW: "the target of the gene-ontology enrichment control above"

- LINE(S): 1155
- QUOTE: "It keeps 1q, 19q, 21q and 22q of C6 together but places 13q and 17q elsewhere"
- READER-MIND: "It" could be the mash distance or the new 16-community clustering.
- SEVERITY: minor
- FIX: OLD: "It keeps 1q, 19q, 21q and 22q of C6 together" / NEW: "This clustering keeps 1q, 19q, 21q and 22q of C6 together"

- LINE(S): 1160
- QUOTE: "A window passed when at least two chromosomes, its own counting as one,"
- READER-MIND: "its own" — the window's or the flank's? The sentence never names the owner.
- SEVERITY: minor
- FIX: OLD: "its own counting as one" / NEW: "the flank's own chromosome counting as one"

- LINE(S): 1166-1167
- QUOTE: "k-mer-only PHRs were 5--15\,kb long."
- READER-MIND: "the other" k-mer-only PHRs — the reader must work out which of the 413 are excluded (the chr8q and chr5p ones) and where the rest lie.
- SEVERITY: minor
- FIX: "-" (say which k-mer-only PHRs "the other" excludes, and which arms they lie on)

- LINE(S): 1178
- QUOTE: "we also rebuilt both with multi-mapping monomers kept"
- READER-MIND: "both" — the two datasets or the two matrix builds?
- SEVERITY: minor
- FIX: OLD: "we also rebuilt both with" / NEW: "we also rebuilt both matrices with"

- LINE(S): 1204-1206
- QUOTE: "divided the average by the summed length of the regions of the two arms, set the diagonal to zero"
- READER-MIND: One sentence carries five successive operations; the reader reaches the last two still holding the first three.
- SEVERITY: minor
- FIX: OLD: "the two arms, set the diagonal to zero and divided every value by the largest one." / NEW: "the two arms. We then set the diagonal to zero and divided every value by the largest one."

- LINE(S): 1226, 1228
- QUOTE: "0.0173 for the flanks (2,830 haplotype-copy pairs)"
- READER-MIND: Earlier in this same subsection "flanks" means the 18,794 telomere-anchored 500 kb flanks; here it means the 100 kb centromere-ward windows.
- SEVERITY: minor
- FIX: OLD: "for the flanks (2,830 haplotype-copy pairs)" / NEW: "for the 100\,kb flanks (2,830 haplotype-copy pairs)" (and likewise "for the flanks in HG002 Hi-C" at line 1228)

- LINE(S): 1236
- QUOTE: "and CiFi reads one tenth of these rates."
- READER-MIND: "these rates" could take in the Hi-C substitution rate just named as well as the three Pore-C rates.
- SEVERITY: minor
- FIX: OLD: "and CiFi reads one tenth of these rates" / NEW: "and CiFi reads one tenth of the Pore-C rates" (confirm the antecedent)

- LINE(S): 1239
- QUOTE: "Mapped with the same options, the second model matched the real reads in mismatches"
- READER-MIND: A dangling modifier: "the second model" is not what was mapped, and "the same options" as what is left implicit.
- SEVERITY: minor
- FIX: OLD: "Mapped with the same options, the second model matched the real reads" / NEW: "When mapped with the same options, the reads of the second model matched the real reads"


### m_popgen — Methods: population differentiation, mouse pipeline, pedigree windows (lines 1259–1437) — 30 flags (3 blocker, 27 minor)

## Diagnosis
The section headings and per-paragraph topics are clear, and numbers, citations and labels are consistent with the rest of the manuscript. The recurring snags are local: two places where a referent cannot be resolved from the sentence (chrX listed in both mouse end sets; "its other haplotype"), one where a phrase reads as a pedigree relative inside a pedigree section ("shared family member"), a mixed jackknife description ("delete-one-block … over arms"), a few unnamed referents and comparisons ("the other 39 arms", "aligned better to it", "ratios 0.94–1.28", "donor genome", "18:18 mapping classes", "best-scoring pair"), and two numbers the reader must back-compute (the 0.980 fraction, the 75 HiFi-supported intervals). All fixes below are wording-only.

---

- LINE(S): 1336
- QUOTE: `haplotype the length that its other haplotype lacked`
- READER-MIND: A haplotype cannot have "another haplotype"; the reader stalls asking whether "its" means the individual's or the homolog's copy.
- SEVERITY: blocker
- FIX: OLD: `the length that its other haplotype lacked` / NEW: `the length that the individual's other haplotype lacked`

- LINE(S): 1292–1293
- QUOTE: `lie on the centromere-side ends of all 19 autosomes and chrX and on the q-arm ends of chr8, chr9,`
- READER-MIND: chrX is named in both the centromere-side list and the q-arm list, so the sentence reads as self-contradictory rather than as chrX having PHRs on both ends.
- SEVERITY: blocker
- FIX: OLD: `on the centromere-side ends of all 19 autosomes and chrX and on the q-arm ends` / NEW: `on the centromere-side ends of all 19 autosomes and of chrX, and also on the q-arm ends`

- LINE(S): 1363
- QUOTE: `so an exchange and a shared family member can both produce a non-homologous`
- READER-MIND: Inside a pedigree section "family member" reads as a relative, which makes the alternative to an exchange look like a second person rather than a second paralogous copy.
- SEVERITY: blocker
- FIX: OLD: `a shared family member` / NEW: `a shared member of the same repeat family`

- LINE(S): 1326
- QUOTE: `more HiFi reads and more ONT reads aligned better to it`
- READER-MIND: "better" than what? The comparison target (the sequence the reassembly would replace) is never named.
- SEVERITY: minor
- FIX: OLD: `aligned better to it` / NEW: `aligned better to it than to the sequence it replaced`

- LINE(S): 1262
- QUOTE: `with a delete-one-block jackknife over arms giving a`
- READER-MIND: Which unit is deleted, a block or an arm? The two words describe different resampling schemes, and the five blocks here are five arms.
- SEVERITY: minor
- FIX: OLD: `a delete-one-block jackknife over arms` / NEW: `a delete-one-block jackknife over the five arms`

- LINE(S): 1275
- QUOTE: `On the other 39 arms they cover a median of 89\% of the 500\,kb flank`
- READER-MIND: "Other" than which arms? The chromosomes just excluded live two sentences earlier.
- SEVERITY: minor
- FIX: OLD: `On the other 39 arms` / NEW: `On the remaining 39 arms`

- LINE(S): 1301
- QUOTE: `We also resampled the 27 chromosome ends`
- READER-MIND: Ten lines earlier the unit was "27 arms"; the reader has to decide whether "chromosome ends" is the same 27 units or a different set.
- SEVERITY: minor
- FIX: OLD: `We also resampled the 27 chromosome ends` / NEW: `We also resampled the same 27 arms as chromosome ends`

- LINE(S): 1352
- QUOTE: `We filtered to 18:18 mapping classes`
- READER-MIND: "18:18 mapping class" is never defined anywhere in the manuscript, so the reader cannot tell what is being kept or dropped.
- SEVERITY: minor
- FIX: -

- LINE(S): 1262
- QUOTE: `We summarized each pair as the ratio of the sums of the numerators and denominators over the five blocks`
- READER-MIND: "Each pair" could be an arm pair (the block is a community/arm block) or a superpopulation pair, the unit introduced at the start of the paragraph.
- SEVERITY: minor
- FIX: OLD: `We summarized each pair as the ratio` / NEW: `We summarized each superpopulation pair as the ratio`

- LINE(S): 1262
- QUOTE: `(ratio of averages, as for the genome-wide baseline)`
- READER-MIND: Which baseline? The genome-wide baseline is only introduced two sentences later.
- SEVERITY: minor
- FIX: OLD: `as for the genome-wide baseline)` / NEW: `as for the genome-wide baseline described below)`

- LINE(S): 1272
- QUOTE: `the interval of every AFR pair includes the genome-wide value (ratios 0.94--1.28)`
- READER-MIND: Ratios of what to what? The reader cannot place the 0.94–1.28 range on any quantity stated so far.
- SEVERITY: minor
- FIX: OLD: `(ratios 0.94--1.28)` / NEW: `(pair-to-genome-wide ratios 0.94--1.28)`

- LINE(S): 1308
- QUOTE: `all $p \leq 10^{-4}$), which the satellite tests below repeat.`
- READER-MIND: The relative clause is bolted on with no visible noun; the reader guesses whether the Mantel test, its ρ values or its permutation scheme is repeated.
- SEVERITY: minor
- FIX: OLD: `which the satellite tests below repeat.` / NEW: `a test the satellite analyses below repeat.`

- LINE(S): 1373–1374
- QUOTE: `For each window and candidate we kept the best-scoring pair`
- READER-MIND: Window and candidate are already given, so "pair" of what is unclear until the next clause.
- SEVERITY: minor
- FIX: OLD: `we kept the best-scoring pair` / NEW: `we kept the best-scoring alignment pair`

- LINE(S): 1404
- QUOTE: `presented only where the donor genome is complete`
- READER-MIND: Earlier "donor" names the parental sequence a window matched; here it names the parent who transmitted, and the reader must work out which sense applies.
- SEVERITY: minor
- FIX: OLD: `where the donor genome is complete` / NEW: `where the transmitting parent's genome is complete`

- LINE(S): 1410
- QUOTE: `the same community (0.980, Wilson 95\% CI 0.897--0.997)`
- READER-MIND: 0.980 arrives without a label; the reader has to compute 50/51 from the previous clause to recognize it as the fraction.
- SEVERITY: minor
- FIX: OLD: `(0.980, Wilson 95\% CI` / NEW: `(fraction 0.980, Wilson 95\% CI`

- LINE(S): 1421
- QUOTE: `10 of the 10,000 permutations reach the observed fraction`
- READER-MIND: "Reach" could mean equal or exceed; for a one-sided empirical p value the reader needs the direction of the comparison.
- SEVERITY: minor
- FIX: OLD: `permutations reach the observed fraction` / NEW: `permutations match or exceed the observed fraction`

- LINE(S): 1423
- QUOTE: `(identity 0.928--0.996 to her chr1p and 0.999 to her chr5q)`
- READER-MIND: The nearest female antecedent is PAN027, whose copy is the query, yet these identities are to the target PAN010.
- SEVERITY: minor
- FIX: OLD: `to her chr1p and 0.999 to her chr5q` / NEW: `to PAN010's chr1p and 0.999 to PAN010's chr5q` (same for `0.9894 to her chr9q and 0.9922 to her chr3q` → `0.9894 to PAN010's chr9q and 0.9922 to PAN010's chr3q`)

- LINE(S): 1423
- QUOTE: `and the second 9 (134\,kb), against none outside PAR1 in the three true transmissions`
- READER-MIND: The true transmissions do have one run outside PAR1 (chr1q–chr22p), so the reader must back-fill the elliptical "between non-acrocentric chromosomes" to see why "none" is consistent.
- SEVERITY: minor
- FIX: OLD: `against none outside PAR1 in the three true transmissions` / NEW: `against none between non-acrocentric chromosomes outside PAR1 in the three true transmissions`

- LINE(S): 1429
- QUOTE: `(75 also by single HiFi reads, 45 of them with 5\,kb on each side)`
- READER-MIND: 75 of what? The reader must carry "intervals" forward from the start of a clause that has since passed two other numbers.
- SEVERITY: minor
- FIX: OLD: `(75 also by single HiFi reads` / NEW: `(75 of the intervals also by single HiFi reads`

- LINE(S): 1428
- QUOTE: `against 19.0 and 23.4 expected from each haplotype's genome-wide rate`
- READER-MIND: Two expectations for two haplotypes, with no statement of which belongs to the transmitted side and which to the donor side.
- SEVERITY: minor
- FIX: OLD: `against 19.0 and 23.4 expected from each haplotype's genome-wide rate` / NEW: `against 19.0 and 23.4 expected from the genome-wide rate of the transmitted and the donor haplotype`

- LINE(S): 1309
- QUOTE: `we annotated the 78 mouse flanks with RepeatMasker 4.2.4`
- READER-MIND: 78 does not reconcile with the 27 arms and 344 arm pairs given a few sentences earlier, and nothing says what 78 counts.
- SEVERITY: minor
- FIX: -

- LINE(S): 1285
- QUOTE: `using the B6 and CAST T2T`
- READER-MIND: B6 is used here and in the next two sentences before the strain it abbreviates is given.
- SEVERITY: minor
- FIX: OLD: `using the B6 and CAST T2T assemblies` / NEW: `using the C57BL/6 (B6) and CAST T2T assemblies`; then OLD: `from inbred C57BL/6 (B6) spermatocytes` / NEW: `from inbred B6 spermatocytes`

- LINE(S): 1391–1392
- QUOTE: `as the PAR1 (pink), acrocentric (dark grey) and same-chromosome (light grey) runs`
- READER-MIND: Up to this point runs have only been classed non-homologous or same-chromosome; PAR1 and acrocentric runs appear as display categories with no statement of how a run gets them.
- SEVERITY: minor
- FIX: -

- LINE(S): 1387
- QUOTE: `We joined two`
- READER-MIND: A new paragraph opens on "We" with no signal of what it is now doing; the reader only learns at the end of the paragraph that runs are being defined.
- SEVERITY: minor
- FIX: OLD: `We joined two` / NEW: `We next joined two`

- LINE(S): 1347
- QUOTE: `aligned the pieces in eight groups of whole chromosomes (four for the transmission from PAN010 (grandmother))`
- READER-MIND: Nested parentheses plus a compressed phrase leave unclear how pieces cut from chromosomes form "groups of whole chromosomes".
- SEVERITY: minor
- FIX: OLD: `aligned the pieces in eight groups of whole chromosomes (four for the transmission from PAN010 (grandmother))` / NEW: `aligned the pieces in eight chromosome groups, four for the transmission from PAN010 (grandmother)`

- LINE(S): 1379
- QUOTE: `the dice coefficient, twice the shared content divided by the sum of the two lengths,`
- READER-MIND: "twice the shared content divided by the sum" can be read as twice a quotient rather than (twice content)/(sum).
- SEVERITY: minor
- FIX: OLD: `twice the shared content divided by the sum of the two lengths,` / NEW: `twice the shared content, divided by the sum of the two lengths,`

- LINE(S): 1383–1384
- QUOTE: `And it is the same overlap measure that defines the communities elsewhere in the paper, which`
- READER-MIND: "which" can attach to the overlap measure or to the communities; the reader stumbles over a clause that only makes sense for the measure.
- SEVERITY: minor
- FIX: OLD: `elsewhere in the paper, which` / NEW: `elsewhere in the paper, where it`

- LINE(S): 1262
- QUOTE: `(one minus the graph similarity, 1 for pairs without one)`
- READER-MIND: "one" appears twice with two different meanings in seven words.
- SEVERITY: minor
- FIX: OLD: `1 for pairs without one` / NEW: `1 for pairs that have none`

- LINE(S): 1294
- QUOTE: `The pairs share chromosome ends, so we kept pair resolution`
- READER-MIND: Read literally, the two PHRs of a pair would share an end; the intended sense is that different pairs reuse the same ends.
- SEVERITY: minor
- FIX: OLD: `The pairs share chromosome ends` / NEW: `Different pairs share chromosome ends`

- LINE(S): 1274–1275
- QUOTE: `which have no PCLAI release, do not enter`
- READER-MIND: "Do not enter" what? The sentence names no analysis to which these 127 flanks fail to contribute.
- SEVERITY: minor
- FIX: OLD: `do not enter` / NEW: `do not enter the comparison`


### data_code — Methods: Data availability and Code availability (lines 1438–1473) — 10 flags (1 blocker, 9 minor)

## Review

- LINE(S): 1458–1459
- QUOTE: `The changes we made to`
- READER-MIND: The preceding sentence lists two unrelated sets of assemblies, B6/CAST and the WashU pedigree. "Them" could mean both, and the reader does not yet know that the corrections were made only to the pedigree assemblies.
- SEVERITY: blocker
- FIX: OLD: `The changes we made to` / NEW: `The changes we made to the WashU pedigree assemblies`

- LINE(S): 1460–1461
- QUOTE: `assemblies from the released ones and the reads`
- READER-MIND: Which reads? The only reads named in this paragraph are the 18 HG002 Hi-C FASTQ files two sentences earlier, so a reader may take those as the input to rebuilding the corrected pedigree assemblies.
- SEVERITY: minor
- FIX: OLD: `from the released ones and the reads` / NEW: `from the released ones and the pedigree reads`

- LINE(S): 1458–1463
- QUOTE: `and the scripts that make the corrected`
- READER-MIND: One sentence now carries the location of the VCF, a nested parenthetical of counts, and the location and roles of two scripts, joined by ", and". By the end the reader has lost which directory belongs to which artifact.
- SEVERITY: minor
- FIX: OLD: `shared with the authors of the pedigree assemblies), and the scripts that make the corrected` / NEW: `shared with the authors of the pedigree assemblies). The scripts that make the corrected`

- LINE(S): 1460
- QUOTE: `changes in 71,393 records, shared with the authors of the pedigree assemblies)`
- READER-MIND: What was shared with the authors? The participle attaches grammatically to "records", which is not what was shared.
- SEVERITY: minor
- FIX: OLD: `changes in 71,393 records, shared with the authors of the pedigree assemblies)` / NEW: `changes in 71,393 records; we shared the package with the authors of the pedigree assemblies)`

- LINE(S): 1459
- QUOTE: `of the code repository (release v1.3.2, 63,394`
- READER-MIND: "release v1.3.2" sits directly after both the code repository and the `pedigree_v1.3.2` directory, and the Methods use v1.3.1/v1.3.2 for the assemblies themselves. The reader cannot tell which release this is.
- SEVERITY: minor
- FIX: OLD: `of the code repository (release v1.3.2, 63,394` / NEW: `of the code repository (repository release v1.3.2, 63,394`

- LINE(S): 1460
- QUOTE: `63,394 changes in 71,393 records`
- READER-MIND: The Methods state 63,394 changes in total, so a reader meeting 71,393 here wants to know what a "record" is and why it exceeds the change count.
- SEVERITY: minor
- FIX: OLD: `63,394 changes in 71,393 records` / NEW: `63,394 changes in 71,393 VCF records`

- LINE(S): 1446
- QUOTE: `The chromosome-contact and annotation datasets we reanalysed are public.`
- READER-MIND: This sentence sets the scope of the paragraph, but the paragraph then also lists B6/CAST and WashU assemblies, so the reader keeps expecting the list to return to contact and annotation data.
- SEVERITY: minor
- FIX: OLD: `The chromosome-contact and annotation datasets we reanalysed are public.` / NEW: `The chromosome-contact and annotation datasets we reanalysed, and the assemblies we used, are public.`

- LINE(S): 1453–1454
- QUOTE: `HG002 CiFi is European Nucleotide Archive (ENA) run ERR14656265`
- READER-MIND: Missing article; the same applies to `Mouse meiotic Hi-C is Gene Expression Omnibus (GEO) GSE155638` on the next line, which reads as though the dataset were the archive rather than an entry in it.
- SEVERITY: minor
- FIX: OLD: `is European Nucleotide Archive (ENA) run` / NEW: `is an European Nucleotide Archive (ENA) run` — better: OLD: `is European Nucleotide Archive (ENA) run` / NEW: `is an ENA run` (see note below: simplest is to insert "the" as `is the European Nucleotide Archive (ENA) run` and `is the Gene Expression Omnibus (GEO) GSE155638`)

- LINE(S): 1461
- QUOTE: `write the VCF, chain and`
- READER-MIND: With no serial comma, "chain and change tables" can be read as one compound, so the reader cannot tell whether the script writes three kinds of file or two.
- SEVERITY: minor
- FIX: OLD: `write the VCF, chain and change tables` / NEW: `write the VCF, the chain and the change tables`

- LINE(S): 1444
- QUOTE: `the \texttt{data} directory of the code repository below`
- READER-MIND: "The code repository below" is a forward reference; the repository is only named in the following subsection, so the reader has to jump ahead to resolve it.
- SEVERITY: minor
- FIX: OLD: `of the code repository below` / NEW: `of the code repository given under Code availability`


### ed_legends — Extended Data figure legends (lines 1474–1663) — 28 flags (5 blocker, 23 minor)

**Diagnosis.** The ED legends are mostly readable, but several panels (ED7 b, ED4 d, ED8) pack statistics into stacked parentheses and then rely on an unstated referent — a legible but unanchored "it", "that haplotype", "in parentheses", "per-end median", "more strongly" — so the reader cannot tell which quantity or comparison is meant. ED3/ED4/ED5/ED8 also carry run-on or comma-chained sentences where a subject or verb goes missing. Everything below preserves claims, numbers, citations and labels; no em dashes added (the paper uses none).

- LINE(S): 1622
- QUOTE: At this locus it comes from an assembly
- READER-MIND: "It" — the near-identical non-homologous match, the exchange signature, or the chr9q match to PAN011? The reader has just been offered three candidate subjects.
- SEVERITY: blocker
- FIX: OLD: At this locus it comes from an assembly / NEW: At this locus the match comes from an assembly

- LINE(S): 1622
- QUOTE: his chr3q (haplotype 2 in 7 and haplotype 1 in 3 of the 10 tract windows
- READER-MIND: The clause has no verb, so the reader does not know whether chr3q is the orange "other chr." track itself or a separate observation; and "the same on both assemblies" two clauses earlier has no noun to attach to.
- SEVERITY: blocker
- FIX: OLD: near-identical, his chr3q (haplotype 2 in 7 and haplotype 1 in 3 of the 10 tract windows, chr19 in 7 windows outside the tract), the signature an exchange would leave. / NEW: near-identical (that best match is his chr3q, haplotype 2 in 7 and haplotype 1 in 3 of the 10 tract windows, and chr19 in 7 windows outside the tract), the signature an exchange would leave.

- LINE(S): 1626
- QUOTE: Whole-genome comparison of that transmitted haplotype (middle track)
- READER-MIND: Which haplotype? "Transmitted" appears nowhere earlier in this caption, and panel b only discussed a chr9q subtelomere, so the reader cannot resolve "that" inside the legend.
- SEVERITY: blocker
- FIX: OLD: Whole-genome comparison of that transmitted haplotype (middle track) / NEW: Whole-genome comparison of the transmitted PAN027 paternal haplotype (middle track)

- LINE(S): 1567–1568
- QUOTE: chromosome ends (3p, 11q, 14q and 18q have no such partner), sorted, the divergence of its closest partner on another chromosome (in parentheses).
- READER-MIND: "No such partner" refers forward to something not yet named, "sorted" by what is unstated, and "(in parentheses)" most naturally reads as the divergence value being printed in parentheses when it is the partner arm that is.
- SEVERITY: blocker
- FIX: OLD: For each of 44 chromosome ends (3p, 11q, 14q and 18q have no such partner), sorted, the divergence of its closest partner on another chromosome (in parentheses). / NEW: For each of 44 chromosome ends that have a partner on another chromosome (3p, 11q, 14q and 18q do not), sorted, the divergence of its closest partner, whose arm is named in parentheses.

- LINE(S): 1568
- QUOTE: Solid line, per-end median (0.54\%).
- READER-MIND: The points are already per-end values, so "per-end median" cannot be distinguished from the points themselves; the reader needs to know the line is the median across the 44 ends.
- SEVERITY: blocker
- FIX: OLD: Solid line, per-end median (0.54\%). / NEW: Solid line, median over the 44 ends (0.54\%).

- LINE(S): 1510–1511
- QUOTE: summary functional classes whose midpoints fall within PHRs.
- READER-MIND: Grammatically "whose" attaches to "classes", but a class has no midpoint; the reader has to guess that gene copies are being filtered by midpoint.
- SEVERITY: minor
- FIX: OLD: Heatmap showing the number of CHM13 gene copies in each of six summary functional classes whose midpoints fall within PHRs. / NEW: Heatmap showing, for each of six summary functional classes, the number of CHM13 gene copies whose midpoints fall within PHRs.

- LINE(S): 1512
- QUOTE: Columns are chromosome ends. The 41 PHR-bearing arms are grouped by
- READER-MIND: The caption switches from "chromosome ends" to "arms" without saying they are the same axis, so the reader wonders whether the 41 arms are the columns or something else.
- SEVERITY: minor
- FIX: OLD: Columns are chromosome ends. / NEW: Columns are chromosome ends (arms).

- LINE(S): 1541–1543
- QUOTE: sparsest assay, $\sim$90\% of pairs zero-contact, consistent with the weakest
- READER-MIND: Six clauses sit inside one parenthesis, and "the weakest effect size" leaves the reader to work out that the comparison is against panels a and b.
- SEVERITY: minor
- FIX: OLD: $n = 2{,}757$, CiFi is the sparsest assay, $\sim$90\% of pairs zero-contact, consistent with the weakest effect size, 264 of the 2,757 pairs have non-zero contact). / NEW: $n = 2{,}757$). CiFi is the sparsest assay, $\sim$90\% of pairs zero-contact, consistent with the weakest of the three effect sizes, and only 264 of the 2,757 pairs have non-zero contact.

- LINE(S): 1544
- QUOTE: Pairs are formed as in Fig.~\ref{fig:fig3}a within one genome, all pairs of its PHR
- READER-MIND: The comma makes the second half look like a new clause; the reader needs it flagged as the definition of "pairs".
- SEVERITY: minor
- FIX: OLD: within one genome, all pairs of its PHR / NEW: within one genome: all pairs of its PHR

- LINE(S): 1545–1546
- QUOTE: CiFi lacks one PHR sequence of chr13p, and CHM13
- READER-MIND: Why are sequence counts being reported here? The reader cannot see that these two facts are the reason the three $n$ values differ.
- SEVERITY: minor
- FIX: OLD: CiFi lacks one PHR sequence of chr13p, and CHM13 has 38 PHR sequences. / NEW: The pair counts differ because CiFi lacks one PHR sequence of chr13p and CHM13 has 38 PHR sequences.

- LINE(S): 1559
- QUOTE: Each class median as fold-change over the allelic
- READER-MIND: Panel b has six bars, two of which are not class medians (the tightest pair and the ancient-family reference), so "each class median" does not match what the reader sees.
- SEVERITY: minor
- FIX: OLD: Each class median as fold-change over the allelic median. / NEW: Each bar's median as fold-change over the allelic median.

- LINE(S): 1560
- QUOTE: Allelic, the median over all alignment records between homologous copies of the same arm, the baseline.
- READER-MIND: The trailing "the baseline" hangs off the comma chain; the reader cannot tell whether it names the value just defined or adds a second entity.
- SEVERITY: minor
- FIX: OLD: same arm, the baseline. / NEW: same arm and the baseline.

- LINE(S): 1560
- QUOTE: Paralogous, all records, the median over all alignment records between copies on different chromosomes.
- READER-MIND: "All records" reads as stray repetition until the reader realises it contrasts with the per-pair medians used in the next two bars.
- SEVERITY: minor
- FIX: OLD: Paralogous, all records, the median over all alignment records between copies on different chromosomes. / NEW: Paralogous (all records), the median over all alignment records between copies on different chromosomes, not over per-pair medians.

- LINE(S): 1560
- QUOTE: the median over pairs of different arms in the same community or in two different communities of each pair's median record divergence
- READER-MIND: The "of ... of ..." chain delays the quantity being averaged until the reader has lost the "median over pairs" frame.
- SEVERITY: minor
- FIX: OLD: the median over pairs of different arms in the same community or in two different communities of each pair's median record divergence / NEW: the median over pairs of different arms, in the same community or in two different communities, of each pair's median record divergence

- LINE(S): 1560–1561
- QUOTE: as a grey band, not measured here and shown for
- READER-MIND: The dangling clause could attach to the band, the bar or the ancient families; the reader wants to know what exactly is a reference rather than a measurement.
- SEVERITY: minor
- FIX: OLD: as a grey band, not measured here and shown for scale. / NEW: as a grey band; these reference ranges are not measured here and are shown for scale.

- LINE(S): 1577–1578
- QUOTE: topology only with an arbitrary root, with,
- READER-MIND: "with, below it," is a comma scar; the reader stalls between the second "with" and the phrase that resumes the sentence.
- SEVERITY: minor
- FIX: OLD: Methods), topology only with an arbitrary root, with, below it, the chromosome arm of each copy in tree order. / NEW: Methods), topology only, with an arbitrary root. Below each tree is the chromosome arm of each copy, in tree order.

- LINE(S): 1592–1593
- QUOTE: in both classes and both zones, grouped by community.
- READER-MIND: "Classes" has not been named; the reader has only the slash form "paralogous/allelic" to connect it to.
- SEVERITY: minor
- FIX: OLD: in both classes and both zones / NEW: in both the paralogous and allelic classes and in both zones

- LINE(S): 1596
- QUOTE: Arms of the other communities, and one arm without a community, are pooled as other.
- READER-MIND: "Other" than what? The caption never says which communities are drawn separately, so the reader cannot tell what has been pooled.
- SEVERITY: minor
- FIX: OLD: Arms of the other communities / NEW: Arms of the communities not drawn apart

- LINE(S): 1623
- QUOTE: alignment graph, Methods, 0.9918 to the PAN027 sequence in
- READER-MIND: A definition, a Methods pointer and a statistic are strung together with commas; the reader can attach 0.9918 to "Methods" on a first pass.
- SEVERITY: minor
- FIX: OLD: alignment graph, Methods, 0.9918 to the PAN027 sequence in the tract) / NEW: alignment graph, Methods; 0.9918 to the PAN027 sequence in the tract)

- LINE(S): 1628–1629
- QUOTE: The corrected PAN011 chr9q terminus comes from his own
- READER-MIND: The sentence lands between two descriptive sentences with no sign of what it is for; the reader cannot see that it establishes where the corrected terminus came from.
- SEVERITY: minor
- FIX: OLD: The corrected PAN011 chr9q terminus comes from his own high-fidelity reads alone. / NEW: The corrected PAN011 chr9q terminus, in particular, comes from his own high-fidelity reads alone.

- LINE(S): 1631
- QUOTE: the pink ribbon marks PAR1 (138\,kb in two runs), which is obligate.
- READER-MIND: "Obligate" stands as a bare predicate; the reader needs the noun it refers back to (the obligate crossover, as in the legend key).
- SEVERITY: minor
- FIX: OLD: which is obligate. / NEW: which is an obligate exchange.

- LINE(S): 1636
- QUOTE: PAN011 chr22p. It does not lie at a chromosome end.}
- READER-MIND: "It" could be the chr1 segment or the run; the point of the sentence is that the run is not a subtelomeric exchange, so the subject matters.
- SEVERITY: minor
- FIX: OLD: It does not lie at a chromosome end. / NEW: That run does not lie at a chromosome end.

- LINE(S): 1649
- QUOTE: with their own community in parentheses (p arms in red, q arms in blue)
- READER-MIND: Red and blue on what element? The reader has no way to know that the colour applies to the row label text.
- SEVERITY: minor
- FIX: OLD: with their own community in parentheses (p arms in red, q arms in blue) / NEW: with their own community in parentheses, the row label coloured red for p arms and blue for q arms

- LINE(S): 1652–1653
- QUOTE: modules are reassorted in
- READER-MIND: "Reassorted in order" reads as self-contradictory until the reader reaches the statistics two sentences later; the contrast intended is order reshuffled, orientation preserved.
- SEVERITY: minor
- FIX: OLD: modules are reassorted in order but consistent in orientation. / NEW: modules change order but keep a consistent orientation.

- LINE(S): 1656
- QUOTE: 7 of 757 pairs below 90\%), whereas order concordance across shared partners
- READER-MIND: One sentence carries an orientation parenthetical, a definition parenthetical and two p-values; the reader loses the contrast between orientation and order.
- SEVERITY: minor
- FIX: OLD: below 90\%), whereas order concordance across shared partners / NEW: below 90\%). Order concordance across shared partners

- LINE(S): 1657–1658
- QUOTE: Community membership tracks the module
- READER-MIND: "More strongly" than what? The comparison is with the order concordance of the previous sentence, and the second object ("shared block length") arrives without its own verb.
- SEVERITY: minor
- FIX: OLD: Community membership tracks the module repertoire more strongly (Jaccard / NEW: Community membership tracks the module repertoire more strongly than order concordance does (Jaccard

- LINE(S): 1659
- QUOTE: shared block length (median 13.9 versus 9.9 kb)
- READER-MIND: Which side of "versus" is within and which is between? That contrast was stated three sentences earlier and has to be carried over.
- SEVERITY: minor
- FIX: OLD: and shared block length (median 13.9 versus 9.9 kb). / NEW: and shared block length (median 13.9 within versus 9.9 kb between communities).

- LINE(S): 1496
- QUOTE: with 2--82 (4q) and 1--77 (10q) DUX4/DUX4L copies per haplotype
- READER-MIND: A range needs a population; the reader cannot tell over what the range runs (haplotypes, individuals, assemblies).
- SEVERITY: minor
- FIX: -


### ed_tables — Extended Data tables (lines 1664–1742) — 11 flags (3 blocker, 8 minor)

- LINE(S): 1671–1679
- QUOTE: "The ratio column is internal paralogous divided by allelic, and 1.0 means"
- READER-MIND: The bold title promises "Three regimes", but the caption then lists three *divergence measures* (allelic, internal paralogous, outside paralogous), which are the columns. Which three things are the regimes — these comparisons, or the complete-mixing / cohesive / facultative classes the Results describe (line 415, Fig. 4a)?
- SEVERITY: blocker
- FIX: OLD: The ratio column is internal paralogous divided by allelic, and 1.0 means non-homologous copies are as similar as alleles. / NEW: The ratio column is internal paralogous divided by allelic, and 1.0 means non-homologous copies are as similar as alleles; this ratio separates the three regimes, complete mixing (1.0), cohesive (2.9 to 3.7) and facultative (6.9 to 12.3), as labelled in Fig.~\ref{fig:fig4}a.

- LINE(S): 1713–1714
- QUOTE: "Its coalescence time equals that of two alleles at the same loci"
- READER-MIND: "Its" follows three candidate nouns (mixing, the two loci, a single pool). Whose coalescence time is meant — the pair in the single pool, or the alleles'?
- SEVERITY: blocker
- FIX: OLD: Its coalescence time equals that of two alleles at the same loci / NEW: The coalescence time of two copies drawn from that pool equals that of two alleles at the same loci

- LINE(S): 1704–1705
- QUOTE: "C7 (acrocentric short arms), C15 (PAR1) and C14 (PAR2), in bold, are known exchange systems"
- READER-MIND: Nothing named in this clause is bold: the community labels are plain, and only the Ratio cells (1.00, 1.00, 1.25) are. The reader has to hunt for what "in bold" points at and guess it marks these three rows.
- SEVERITY: blocker
- FIX: OLD: C7 (acrocentric short arms), C15 (PAR1) and C14 (PAR2), in bold, are known exchange systems / NEW: C7 (acrocentric short arms), C15 (PAR1) and C14 (PAR2) have their ratios in bold: they are known exchange systems

- LINE(S): 1675–1678
- QUOTE: "divergence is the median, weighted by aligned base pairs, of substitutions per aligned position"
- READER-MIND: "mismatches divided by matches plus mismatches" can be grouped either way, and the definition stacks three qualifiers around one parenthetical — the reader must re-read to recover what is the median over what.
- SEVERITY: minor
- FIX: OLD: For each arm pair, divergence is the median, weighted by aligned base pairs, of substitutions per aligned position (mismatches divided by matches plus mismatches) over alignment records with at least 2\,kb of aligned positions, / NEW: For each arm pair, divergence is the median, over alignment records with at least 2\,kb of aligned positions, of substitutions per aligned position (mismatches divided by the sum of matches and mismatches), weighted by aligned base pairs,

- LINE(S): 1718
- QUOTE: "The other times are $R$ times 62,500 generations,"
- READER-MIND: "Other" than what? And the table has a $T$ column that the caption has so far never named — the reader must infer that these are its values.
- SEVERITY: minor
- FIX: OLD: The other times are $R$ times 62,500 generations, / NEW: The $T$ column gives each remaining time as $R$ times 62,500 generations,

- LINE(S): 1724–1725
- QUOTE: "The average-block row is the length-weighted cohort value and is not on the same axis."
- READER-MIND: Which axis? No axis is named in the caption or table, so the reader cannot see what the average-block row is not comparable with.
- SEVERITY: minor
- FIX: OLD: The average-block row is the length-weighted cohort value and is not on the same axis. / NEW: The average-block row is the length-weighted cohort value and, unlike the rows above and below it, is not defined by distance from the telomere.

- LINE(S): 1737
- QUOTE: "Least cohesive community (C6)"
- READER-MIND: In Extended Data Table 1 the largest ratio in the table is C4 at 27.20, above C6's 12.33, so the reader asks why C6 is the "least cohesive" one.
- SEVERITY: minor
- FIX: OLD: Least cohesive community (C6) / NEW: Least cohesive community (C6; C4 is a residual pairing)

- LINE(S): 1717–1718
- QUOTE: "$1/(R-1)=4N_e m$, under coalescence with migration."
- READER-MIND: $N_e$ and $m$ appear once and are never named; the reader outside population genetics cannot tell what $4N_e m$ is meant to measure.
- SEVERITY: minor
- FIX: OLD: $1/(R-1)=4N_e m$, under coalescence with migration. / NEW: $1/(R-1)=4N_e m$ (effective population size $N_e$, migration rate $m$), under coalescence with migration.

- LINE(S): 1711
- QUOTE: "For each regime, $R$ is the"
- READER-MIND: "Regime" was just defined three lines earlier in Extended Data Table 1 as the complete-mixing / cohesive / facultative classes; here it means the five row categories, so the reader has to reset the word.
- SEVERITY: minor
- FIX: OLD: For each regime, $R$ is the / NEW: For each row, $R$ is the

- LINE(S): 1716
- QUOTE: "rather than by the exchange rate, which is why exchanges cannot be counted as events separated by an interval."
- READER-MIND: The "which" has to be read back over a thirteen-word comma clause to find what it explains; the reader momentarily asks what "which" stands for.
- SEVERITY: minor
- FIX: OLD: rather than by the exchange rate, which is why exchanges cannot be counted as events separated by an interval. / NEW: rather than by the exchange rate. That is why exchanges cannot be counted as events separated by an interval.

- LINE(S): 1720–1721
- QUOTE: "GC-biased gene conversion in this GC-rich compartment, and the elevated paternal-germline rate, both raise the effective substitution rate"
- READER-MIND: The commas make the two subjects look like a parenthetical aside, so the reader briefly expects a different main subject before reaching "both raise".
- SEVERITY: minor
- FIX: OLD: GC-biased gene conversion in this GC-rich compartment, and the elevated paternal-germline rate, both raise the effective substitution rate / NEW: GC-biased gene conversion in this GC-rich compartment and the elevated paternal-germline rate both raise the effective substitution rate

