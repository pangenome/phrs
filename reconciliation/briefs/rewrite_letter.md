# Writer brief — rewrite the contact answers in `response/RESPONSE_LETTER.md`

Read first: `/home/erikg/phrs/reconciliation/briefs/REVISED_VERDICT_FACTS.md`, then
`reconciliation/REPORT.md` (top: operator ruling + revised verdict; §5; §6), and
`reconciliation/dialectician_round1.md` + `dialectician_round2.md` (what was tried).
Then edit `/home/erikg/phrs/response/RESPONSE_LETTER.md` ONLY where the contact analysis is
answered.

## What must change

The letter currently reports the per-arm-adjusted ratios and says the submitted claim "does
not hold in its general form", "we cannot demonstrate", "next to the PHRs we do not demonstrate
an excess". The reconciliation concluded: **association established (marginal, no per-arm
effect); whether it is preferential proximity localised to the PHRs remains open**. Write that.

The letter must also **explain what was tried and the pitfall of the per-arm effect**: a free
intercept per chromosome arm fitted to the arm's total contact from the same contact matrix is
not a valid control — under the hypothesis that similarity produces contact, the arm's total
contact is partly produced by similarity (per-arm effect ↔ degree ρ≈0.90; degree ↔ similarity
exposure 0.30–0.39; a propensity from a different matrix attenuates much less: 1.11/1.49).
The per-arm-adjusted ratios (1.110 / 1.138; 2.962 / 1.990 / 1.512) are internal sensitivity
only. The marginal estimates are primary.

## Places to edit (grep the file; there may be others)

- **Opening summary** line ~13 ("We rebuilt the contact analyses … because most contacts …
  are misplaced reads, and we reduced the contact claims to what these reads support") and
  the "Summary of the main changes" bullets lines ~36–37 (update: no "one effect per
  chromosome arm", no 3.0/2.0/1.5 ladder; use the marginal numbers and the new conclusion).
- **Referee #1, major point 3** (~lines 322–375): the long contact answer. Rewrite the
  density-ratio part and the conclusion to the marginal numbers; add a short paragraph
  "What we tried and the per-arm caveat" (see below). Fix "So the claim of the submitted paper
  does not hold in its general form…" (~350) and "All three intervals include 1, so next to
  the PHRs we do not demonstrate an excess…" (~365).
- **Referee #1, major point 4 / 5 / 6** wherever they quote the old conclusion (e.g. ~392,
  ~942, ~961 "we state that outside the acrocentric short arms and the sex chromosomes the
  contacts do not demonstrate…"). Align with the new verdict.
- **Referee #3, major point 3** (~lines 900–945): the 3.0 / 1.5 numbers (~914) and the
  conclusion.
- Any other sentence with "cannot demonstrate", "do not demonstrate", "does not hold",
  "3.0 times", "1.5 times", "1.65 to 5.31", "0.96 to 2.38", "effect per chromosome arm".

## "What we tried" paragraph (add to the Referee #1 major point 3 answer)

Summarise, in the letter's style: we built a sequence of analyses between the original flank
Mantel and the revised read-level one — exact 100 kb window instead of overlapping 50 kb bins
(PHR-side weight 73.8 %/37.7 %), clean arms, read-level placement filters (MAPQ, own edits,
overlap, copies, margin 0/1/2/3/9), a similarity-neutral model that predicts the clean maps
(adding similarity improves held-out log-likelihood only modestly), a cis-only contact-free
simulation that is empty after the margin filter, flank-planted controls (92.5 %/89.8 % vs
10.8–12.4 %). Then: **we also fitted an effect per chromosome arm (contact propensity) and it
is not a valid control**: ... (see above). We report the marginal (no per-arm effect) estimates
as primary.

## Rules

- Change ONLY the contact answers. Do not touch other referee answers, numbers, or the letter
  header/signature.
- Use the marginal numbers from the facts file; do not invent intervals (say "no interval"
  only if unavoidable; prefer quoting the six-genome flank numbers which do have intervals).
- Do not run git. Do not edit any other file.
- Report back: the exact edits made (old → new) and any missing number you could not fill.
