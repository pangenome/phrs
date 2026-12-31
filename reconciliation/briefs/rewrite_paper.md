# Writer brief — rewrite the contact claims in `submission/paper.tex`

Read first: `/home/erikg/phrs/reconciliation/briefs/REVISED_VERDICT_FACTS.md`, then
`reconciliation/REPORT.md` (top: operator ruling + revised verdict; §5; §6 proposed wording).
Then edit `/home/erikg/phrs/submission/paper.tex` ONLY where the contact analysis is stated.

## What must change (goal)

The manuscript currently reports the **per-arm-adjusted** density ratios and concludes "we
cannot demonstrate an excess / do not demonstrate that similar ends … meet more often". The
reconciliation concluded: **association established (marginal estimates, no per-arm effects);
whether it is preferential proximity localised to the PHRs remains open.**

Write that conclusion. Use the **marginal (no per-arm effect, covariates retained) numbers**
from the facts file. Do NOT mention the per-arm effect in the main manuscript text (operator:
"without maybe bringing it into the main manuscript"). Do not describe a model with "one effect
per arm".

## Places to edit (use grep; there may be others)

1. **Abstract**, the two contact sentences (around line 68–69), currently:
   "In human chromosome-contact maps, most contacts between these regions on different
   chromosome arms are misplaced reads, because similar ends cannot be told apart. Contacts
   whose two pieces do not fit together on any one chromosome are 3.0 times denser … but
   without the acrocentric short arms and the sex chromosomes we cannot demonstrate an excess
   (1.5 times, 0.96 to 2.38)."
   Replace with the revised conclusion, using the six-genome flank numbers with interval
   (1.55, 95% 1.02–2.54; no decay with distance) and the "established / localization open"
   framing (see REPORT.md §6 abstract for a model sentence).
2. **Results, "Contacts between similar subtelomeres"** (starts ~line 304, through ~line 331):
   - remove "one effect per arm" from the model description (~line 321);
   - replace the 3.0 / 2.0 / 1.5 ladder and the "unambiguous arm" 1.8 / 1.2 / 1.0 numbers with
     the marginal four-map numbers (2.811 / 2.400 / 2.014; 2.110 / 1.759 / 1.527;
     1.613 / 1.209 / 0.900) or with the six-genome flank numbers for the distance statement;
   - the "Next to the PHRs … 1.1 (0.82 to 1.55) … intervals include 1, so next to the PHRs we
     do not demonstrate an excess" sentence (~line 327–328) becomes the six-genome clean-arm
     flank ladder: 1.551 (0–100 kb; 1.02–2.54), 1.740 (100–600; 1.13–2.85), 1.484 (600–1000;
     0.88–2.47), positive in all six genomes, no distance decay;
   - the sentences "So these maps do not demonstrate that similar ends other than the
     acrocentric short arms and the sex chromosomes meet more often" (~line 330) and the
     "community / matched duplications" ones must match the new verdict (association
     established, localization open); keep the community (1.8, 0.91–3.75) and matched
     duplication caveats unless they contradict the new verdict.
3. **Discussion**: check for any sentence drawing the old conclusion; align with the new
   verdict (association established, not localised, mechanism open). Do not reopen
   unrelated material.
4. **Methods, "Density of contacts between similar arms"** (~line 1094–1125): the model is
   described as "one effect per arm, plus covariates … plus a class of similarity" (line
   1099), "ridge penalty on the arm effects and covariates" (1103), and "arm effects,
   covariates and similarity class as above" in "Contacts next to the pseudo-homolog
   regions" (~1144). Re-describe the model actually reported (covariates + distance classes +
   similarity class, no per-arm term). If you keep a statement about model variants, do not
   name the per-arm effect.
5. **Figure 3 legend** (~line 630–641) and any ED legend that quotes these ratios: keep text
   consistent with the new numbers (no per-arm wording).
6. Search for any other occurrence of "3.0", "1.5 (0.96", "1.65", "per arm", "effect per arm",
   "cannot demonstrate", "do not demonstrate", "hold in its general form", "0.96 to 2.38",
   "1.05 to 3.77" in the contact context and fix.

## Rules

- Change ONLY the contact analysis wording/numbers. Do not touch other sections, citations,
  labels, or unrelated numbers.
- Keep LaTeX valid (the paper must compile with `cd submission && bash compile.sh`; escape
  `%` as `\%`). Keep the manuscript's existing style (British/American spelling as is).
- Do not run git. Do not edit any other file.
- Report back: the exact edits made (old → new), and any place where numbers were missing
  (e.g. no interval available for a marginal number) — say so rather than invent a number.
