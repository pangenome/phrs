# Revised verdict — facts for the rewrite (2026-12-31)

Source of truth: `reconciliation/REPORT.md` (top: Operator ruling + revised verdict; §5; §6),
`reconciliation/LEDGER.md` L15–L16.

## The conclusion to write

- **A substantial positive association between PHR sequence similarity and contact density is
  ESTABLISHED** (marginal estimates, no per-arm effects; positive in all six genomes).
- **Whether it is preferential physical proximity localised to the PHRs, as opposed to broader
  chromosome-end structure or shared measurement structure, REMAINS OPEN.**
- **The per-arm effect (one free intercept per arm, fitted to the arm's total contact from the
  same contact matrix) is NOT a valid control** — it is a mediator of the similarity→contact
  hypothesis (per-arm effect ↔ degree ρ≈0.90; degree ↔ similarity exposure 0.30–0.39). The
  per-arm-adjusted ratios (1.110 / 1.138 six-genome flank; 2.962 / 1.990 / 1.512 four-map) are
  internal sensitivity only and must NOT be quoted as the primary result in the manuscript.
  The response letter should explain this pitfall (what was tried and why it is not a control).

## Primary numbers — NO per-arm effect, covariates retained

**Six-genome clean-arm flank, edit margin ≥3** (95% arm bootstrap; chromosome block in parens):

| window | ratio | 95% |
|---|---:|---|
| 0–100 kb | **1.551** | 1.023–2.538 (0.972–2.689) |
| 100–600 kb | **1.740** | 1.134–2.849 (1.032–2.998) |
| 600–1000 kb | **1.484** | 0.883–2.467 |

Positive in all six genomes; **no distance decay** (middle band highest).

**Four-map PHR density ratio, no per-arm effect, covariates kept** (all arms / no acrocentric
short arms / also no X and Y):

| selection | all arms | no acro-p | no X/Y |
|---|---:|---:|---:|
| joint extra edits ≥3 | 2.811 | 2.400 | 2.014 |
| + each mate margin ≥1 | 2.110 | 1.759 | 1.527 |
| + each mate margin ≥3 | 1.613 | 1.209 | 0.900 |

Unadjusted intercept-only marginal (reference only): 3.110/2.746/2.210; 2.496/1.963/1.569;
2.226/1.479/1.001.

## What else stands

- original 50 kb flank Mantel **0.533 CHM13 / 0.524 HG002** (688/803 inter-chromosomal arm
  pairs; bootstrap 0.346–0.656 / 0.330–0.650); exact 100 kb window 0.202 / 0.342; clean arms
  0.101 / 0.160; clean margin ≥3 0.110 / 0.143.
- 50 kb bins carry 73.8 % (CHM13) / 37.7 % (HG002) PHR-side weight; PHR-side pairs alone
  0.565 / 0.520.
- contact-free simulations reproduce the original overlapping-bin correlation (0.52–0.54); the
  cis-only simulation is empty after the margin filter (0/521 CHM13, 2/290 HG002 vs 55 %/83 %
  of real clean-arm contacts).
- flank-planted true contacts survive margin 3 at 92.5 %/89.8 % vs 10.8–12.4 % PHR-planted.
- six-genome clean-arm mean balanced Mantel (margin 3): 0.176 / 0.199 / 0.117.
- 63 %, 44 %, 68 %, 49 % of contacts a single chromosome explains are uncut pieces; true
  contacts at most 27 %, 38 %, 37 %, 42 %.
- HG002 MAPQ≥1 exception: 737 contacts, ρ 0.056 vs thinning 0.144; MAPQ 0 carries 0.217.

## Do NOT keep using as the primary result

- the per-arm-adjusted ladder: 3.0 (1.65–5.31) → 2.0 (1.05–3.77) → 1.5 (0.96–2.38); the
  "unambiguous arm" 1.8 / 1.2 / 1.0; "next to the PHRs 1.1 (0.82–1.55) … intervals include 1".
- the sentences "we cannot demonstrate an excess" / "do not demonstrate that similar ends …
  meet more often" / "the claim of the submitted paper does not hold in its general form".
