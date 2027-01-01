# Humanization resolution pass — log

**Branch:** `humanization-pass`  
**Base:** `907278b` + `a6e1972` (the flag report)  
**Pass:** 45 read-only `reviewer` children, one per ~400-word unit; each got the overview, the verbatim readability prompt, its unit's flags, and returned `@@EDIT <id> OLD/NEW` blocks or `@@REJECT <id>`. Parent applied all edits.

**Result: 372 flags → 364 accepted edits applied, 8 rejected.**

## Applied

All 364 accepted `OLD`/`NEW` blocks were applied to `submission/paper.tex` (whitespace-tolerant, unique-match, one at a time).

- Four overlapping pairs were applied in the order that keeps both edits (`6` before `20`; `86` before `91`; `83` before `104`; `80` before `81`).
- Flag `67` had an OLD that did not match the pre-edit file; the earlier edit `54` restructured the sentence, after which the OLD existed verbatim — applied. Its second `five arm/community blocks` repetition in the parenthesis was changed to `those blocks`.
- No numeric token changed except clarifications that restate numbers already in the same sentence or the Methods (e.g. `143 of the 189 copies`, `803 distinct arm pairs`, `the 464 HPRCv2 haplotypes plus CHM13v2.0`).

**Build after edits:** exit 0, 0 undefined, 70 pages (was 68); word count 25,800 → 26,806.


## Rebase onto origin/main (2026-12-20)

Upstream had moved 5 commits ahead (`317ad06`) and rewrote the F_ST subsection, the B/W paragraph
and a MAPQ sentence. Rebasing the branch produced **7 conflict hunks**; each was resolved to
upstream's (newer) text. **24 of the 364 accepted clarity edits** fell inside those rewritten
passages and were not re-applied (flags 6, 49, 52, 54, 55, 67, 68, 69, 70, 71, 72, 74, 80, 89, 90,
94, 95, 291, 294, 298, 302, 303, 304, 321). **340 clarity edits remain applied**; build exit 0,
0 undefined, 69 pages.


## Second re-cut onto origin/main `b8373470` (2026-12-28)

Upstream moved **70 commits** ahead (Andrea, 2026-12-21 to 2026-12-28): a major scientific
revision that rewrote the contact analysis into seven new sections, tightened or dropped
untested claims, and changed about **49%** of the text by words (14,369 of 29,340 words
inserted or replaced; main text 9,212 → 8,751 words).

Consequence for this pass: of the 364 accepted clarity edits, **220 re-apply cleanly** to the
new text and are applied in this commit; **144 no longer apply** because their passage was
rewritten; **12** of our edits were already present in upstream's text. 54 of the 83 audit
blockers remain verbatim in the new text, so the clarity problems the rewrite did not
target are still there.

Readability measures did not move: median sentence 30 → 31 words; sentences ≥60 words
25 → 28 in the main text; parentheses per 1,000 words 24.4 → 26.6.

A second audit is needed for the new text: the seven rewritten contact sections and the
other rewritten subsections never went through the humanization pass.

## Rejected flags

| flag | reason |
|---|---|
| 15 | "also" reads as one more item in the paragraph's list of consequences of ectopic exchange, and "unbalanced" is standard clinical-cytogenetics usage; the suggested rewrite instead introduces a dangling "Such rearrangements" with no antecedent in this paragraph. |
| 42 | the labels are self-describing haplotypes (4qA, 4qB, 10qA, 10qB name 4q and 10q haplotypes) and their definition lives in the cited read-level analysis, so any gloss would add content rather than clarify. |
| 93 | which dimension spans 0.746--0.811 (error models vs the two Hi-C datasets) is not recorded in the repo (the only simulation Mantel table, similarity_contact_numbers.md, lists 0.755/0.815 and 0.781/0.783), so naming it would assert unverified content; author must confirm before rewording. |
| 99 | folded into the 98 edit, which now attributes the 35 arm pairs to the nine arms that remain after masking (verified in scripts/mouse/satmask/sharing_pair_ranks.tsv, n_arm_pairs = 35 on the masked distance matrix). |
| 200 | suggested rewording ("without PHRs" to "that have no PHR") is cosmetic; the seven arms are identified in panel b, so no clarity gap is closed. |
| 214 | the following sentence ("Any two sequences are therefore expected to be linked through at most one intermediate") gives the operational meaning of diameter two in place, so no edit is needed. |
| 234 | folded into the accepted 233 block, whose NEW text already adopts "the 11 families whose trees are drawn and the acrocentric short-arm repeat, in which fewer than 8 haplotypes have a window on every arm". |
| 316 | "PAR1", "acrocentric" and "same-chromosome" are self-describing run categories, and the following paragraph states the PAR1 and acrocentric-short-arm exceptions; adding a labelling rule here would duplicate that and add content. |

Rejected means the flag was judged not a clarity gap (or the suggested wording would add unverified content); no edit was made for these. All other flags (364) are in the diff of `submission/paper.tex`.
