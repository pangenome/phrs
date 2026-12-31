# Harmonization pass — check that paper and letter match the revised verdict

You are the harmonization checker. Two writers (GLM-5.3) have just rewritten the contact
claims in `/home/erikg/phrs/submission/paper.tex` and `/home/erikg/phrs/response/RESPONSE_LETTER.md`
to the revised verdict. Your job: verify that the two documents are **harmonised with each other
and with the reconciliation conclusion**, and fix any inconsistency.

Read:
- `/home/erikg/phrs/reconciliation/briefs/REVISED_VERDICT_FACTS.md` (the facts)
- `/home/erikg/phrs/reconciliation/REPORT.md` (top: revised verdict; §5; §6) and `LEDGER.md` L15–L16
- the rewritten contact passages in `submission/paper.tex` and `response/RESPONSE_LETTER.md`
  (grep for: contact, density, "cannot demonstrate", "do not demonstrate", "3.0", "1.5",
  "1.65", "2.38", "per arm", "effect per arm", "arm effect", "localis", "remains open")

## Checks (report each PASS/FAIL, then fix)

1. **Primary numbers** are the marginal (no per-arm effect, covariates kept) values from the
   facts file: six-genome flank 1.551 / 1.740 / 1.484 (intervals 1.023–2.538 / 1.134–2.849 /
   0.883–2.467); four-map PHR 2.811/2.400/2.014; 2.110/1.759/1.527; 1.613/1.209/0.900.
   No leftover per-arm-adjusted numbers quoted as the main result: 3.0 (1.65–5.31), 2.0
   (1.05–3.77), 1.5 (0.96–2.38), 1.8/1.2/1.0, 1.110, 1.138, 2.962, 1.990, 1.512, 1.758,
   1.223, 0.969, 1.612, 0.965, 0.665.
2. **Conclusion language**: both documents say the association is established and the
   attribution / localization to the PHR remains open. No leftover "we cannot demonstrate an
   excess", "do not demonstrate that similar ends … meet more often", "does not hold in its
   general form", "not established".
3. **Per-arm effect**: the manuscript does NOT mention per-arm effects (operator: do not bring
   it into the main manuscript); the response letter DOES explain the per-arm caveat (mediator;
   per-arm ↔ degree ρ≈0.90; degree ↔ similarity exposure 0.30–0.39; attenuated less with a
   donor matrix 1.11/1.49; per-arm-adjusted numbers internal sensitivity only).
4. **Cross-document agreement**: every number quoted in both places is the same; the wording of
   the verdict is consistent. Check intervals, the six-genome vs four-map distinction, the
   distance-window labels, the "no distance decay" statement.
5. **No unrelated edits**: diff against the pre-write state (git diff will show only the
   touched paragraphs; you may run `git diff` read-only to inspect — do not commit).
6. **Manuscript LaTeX**: run `cd /home/erikg/phrs/submission && bash compile.sh` and check exit 0,
   `grep -ci undefined paper.log` = 0, no errors. Report the page count change.
7. Anything missing (no interval quoted, a number rounded, a claim not supported) — flag it.

## Then fix what fails

Edit only the failing sentences in `submission/paper.tex` and/or `response/RESPONSE_LETTER.md`
(you may edit both). If a problem is large, report it rather than guessing.
Return: PASS/FAIL table, the fixes made (old → new), build result, and what remains.
Do not run git commit; do not edit other files.
