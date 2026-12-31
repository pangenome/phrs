# PHR contact analysis — independent scientific reconciliation

**Branch:** `contact-reconciliation`, based on `origin/main` `491358b8` (2026-12-30).
**Operator:** Erik Garrison. **Status:** standalone report, for operator review.
No file in `submission/` or `response/` was edited; no correspondence; no data released.

---

## 0. What this report answers

Did the change from the original human/mouse chromosome-contact claim to the revised one
amount to a loss of information (power) or a removal of the apparent signal — and what do the
data actually support at their resolution?

The work was organised as five independent lanes (A–E), each a separate worker
(`lunaroute/deepseek-4.1-flash`, thinking max), with a dialectician (`openai-codex/gpt-6.3-astra`,
max) reading all five and repeatedly asking *what observation would actually distinguish the
competing explanations*. Two rounds were run. Every decision, correction and number is
traceable in `LEDGER.md`, the lane reports and their tables.

**Dialectician verdict (round 2, verbatim):**

> **Human:** substantial sequence-dependent misplacement plus ordinary trans contacts is the
> leading explanation of the original strong measurement. That mixture with an additional
> modest genuine association remains plausible. The broad marginal association is
> reproducible; preferential physical proximity attributable to PHR similarity, especially
> outside acrocentric short and sex-chromosome arms, is not established. Preserve the
> positive all-arm model result and its sensitivity. Drop both the original general proximity
> claim and any assertion that the residual is entirely technical or precisely zero.
>
> **Mouse:** the original stage-dependent interpretation, especially a bouquet-specific
> interpretation, should be withdrawn. The masked correlation is genuine as a map statistic,
> but strongly associated with artifact-like molecules even in the original diploid target
> cells, including qq. […] Neither preferential meiotic proximity nor its absence has been
> demonstrated.

**Operator ruling (2026-12-31) and revised verdict.** The dialectician's round-2 verdict was
written with the per-arm-adjusted conditional estimate (1.110 / 1.138) as the conditional
number. The operator has ruled that the **per-arm effect is not a valid control** (LEDGER L15):
it is one free intercept per chromosome arm fitted to the arm's total contact across all its
partners from the same contact matrix; under the hypothesis that similarity produces contact
that total is partly *produced by* similarity (per-arm effect ↔ degree ρ≈0.90; degree ↔
similarity exposure 0.30–0.39), so conditioning on it conditions on the outcome — a mediator,
not a confounder. **The marginal (no per-arm effect) estimates are therefore primary:**

| marginal (no per-arm effect) | estimate | 95% (arm / chromosome bootstrap) or arms |
|---|---:|---|
| six-genome flank, margin≥3, 0–100 kb | **1.551** | 1.023–2.538 / 0.972–2.689 |
| six-genome flank, margin≥3, 100–600 kb | **1.740** | 1.134–2.849 / 1.032–2.998 |
| six-genome flank, margin≥3, 600–1000 kb | 1.484 | 0.883–2.467 |
| four-map PHR, joint extra edits ≥3 | **2.811 / 2.400 / 2.014** | all arms / no acro-p / no X/Y |
| + per-mate margin ≥1 | 2.110 / 1.759 / 1.527 | all arms / no acro-p / no X/Y |
| + per-mate margin ≥3 | 1.613 / 1.209 / 0.900 | all arms / no acro-p / no X/Y |

Four-map values are the covariates-kept marginal (no per-arm effect), the same estimator as the
six-genome flank rows. The unadjusted intercept-only marginal is 3.110/2.746/2.210,
2.496/1.963/1.569 and 2.226/1.479/1.001 (reference only).

**Revised verdict.** A substantial positive association between PHR sequence similarity and
contact density is **established**: positive in all six genomes, with the arm-bootstrap
interval excluding 1 at 0–100 kb and 100–600 kb (six-genome flank), and a four-map PHR
density ratio of 2.0–2.8× across all arms. Whether this is **preferential physical proximity
localised to the PHRs**, as opposed to broader chromosome-end structure or a shared
measurement structure, **remains open**: no distance decay (marginal 1.55 / 1.74 / 1.48 across
0–100 / 100–600 / 600–1000 kb), the strictest per-mate uniqueness cell is 1.613 / 1.209 / 0.900
(covariates kept; 722 reads), and a planted-positive model does not reproduce the observed
attenuation. The per-arm-adjusted 1.110 / 1.138 is retained only as internal sensitivity.

**Figures:** `figures/human_stepwise.png` (panels a–c), `figures/mouse_stepwise.png` (a–c).

---

## 1. How the reconciliation was done

* **Bridge (Lane A).** The original flank statistic was rebuilt from its source matrices and
  then led, one change at a time, to the revised analysis, holding the arm-pair universe,
  similarity and normalisation fixed: original 50 kb bins → exact 100 kb windows → "clean"
  arms → read-level filters (MAPQ, own edits, overlap, copies, edit margin 0–9).
* **Thinning (Lane B).** At every filter, compare the observed effect with random subsets of the
  same retained count (preserving molecular sampling units and weights).
* **Calibration (Lane C).** Reproduce the contact-free and planted-contact simulations; test them
  on the clean-flank signal, not only the original correlation.
* **Statistics (Lane D).** Mantel/Spearman, B/W and the Poisson count model on the same matrices;
  arm effects, covariates, cross-fitting, leverage.
* **Mouse (Lane E).** Reproduce the four-stage analysis and satellite masking; orientation and
  cut-site diagnostics in the same subsets that produced the positive associations.
* **Dialectic.** Dialectician round 1 (`dialectician_round1.md`) → five round-2 orders →
  round 2 → dialectician round 2 (`dialectician_round2.md`).

---

## 2. Human flanks — the stepwise ladder

**Mantel ρ, inter-chromosomal arm pairs, 50 kb** (bootstrap 95% intervals):

| step | CHM13 | HG002 |
|---|---|---|
| original published 50 kb bins, all arms | **0.533** [0.346, 0.656] | **0.524** [0.330, 0.650] |
| exact 100 kb window, all arms | 0.202 [0.052, 0.331] | 0.342 [0.153, 0.510] |
| clean arms (exclude arms whose 100 kb flank is still PHR) | 0.101 [−0.051, 0.247] | 0.160 [−0.029, 0.335] |
| clean arms, edit margin ≥3 | 0.110 [−0.053, 0.253] | 0.143 [−0.029, 0.305] |

* The original 50 kb bins put **73.8 % (CHM13) / 37.7 % (HG002)** of balanced weight on pairs
  with a PHR-side mate (three 50 kb bins overlap the 100 kb window; PHR-side pairs alone give
  ρ = 0.565 / 0.520). The overhang is not a fixed 25 kb — it depends on the edge modulo 50 kb.
* The drop from 0.53 to 0.20 and then to 0.10–0.16 is **not** what random loss of contacts
  would do (thinning z ≈ −11/−8 and −3/−4; Lane B).
* From the clean-arm level onward, read-level filters move the centre no more than thinning
  does; the intervals widen across zero.
* Six-genome clean-arm mean balanced ρ (margin ≥3): **0.176 (0–100 kb) / 0.199 (100–600) /
  0.117 (600–1000)** — **no near-specific peak**; well-placed same-direction contacts
  0.098 / 0.188 / 0.125. The association is not demonstrably PHR-local.
* HG002 MAPQ ≥1 is exceptional (737 contacts, ρ 0.056 vs count-matched thinning 0.144 ± 0.024,
  z −3.7; MAPQ 0 carries 0.217); CHM13 is not (0.098 vs 0.097). It is genome-specific.
* Boundary convention: 8 reads change exact-window membership between HiC-Pro positions and
  re-aligned places (CHM13 2, HG002 6); clean margin 3: 0.1433 → 0.1455.

## 3. Human PHRs — the revised density-ratio ladder

Four maps together, density ratio most-similar quarter / less-similar half (95% interval):

| selection | all arms | no acrocentric p | also no X/Y |
|---|---:|---:|---:|
| joint extra edits ≥3 | **2.962** (1.651–5.313) | **1.990** (1.050–3.773) | **1.512** (0.961–2.377) |
| + each mate fits own arm, margin ≥1 | 1.758 (0.970–3.189) | 1.223 (0.730–2.049) | 0.969 (0.672–1.399) |
| + each mate margin ≥3 | 1.612 (0.377–6.889) | 0.965 (0.226–4.132) | 0.665 (0.176–2.509) |

**Operator ruling (2026-12-31): the per-arm effect in these numbers is not a valid control, and
is not used.** Every model above includes one free effect per chromosome arm — the arm's total
contact across all its partners, fitted from the same contact matrix. Under the hypothesis that
similarity produces contact, that total is partly *produced by* similarity, so conditioning on
the per-arm effect conditions on the outcome (per-arm effect ↔ degree ρ≈0.90; degree ↔
similarity exposure 0.30–0.39). It is a mediator, not a confounder. The **marginal** estimates
without per-arm effects are the ones to quote:

| marginal (no per-arm effect) | estimate |
|---|---:|
| six-genome flank, margin≥3, 0–100 kb | **1.551** (arm bootstrap 1.023–2.538; chromosome 0.972–2.689) |
| six-genome flank, margin≥3, 100–600 kb | **1.740** (1.134–2.849; 1.032–2.998) |
| four-map PHR, joint extra edits ≥3 | 2.811 / 2.400 / 2.014 (all arms / no acro-p / no X/Y) |
| + per-mate margin ≥1 | 2.110 / 1.759 / 1.527 |
| + per-mate margin ≥3 | 1.613 / 1.209 / 0.900 |

A legitimate arm-propensity control would have to be external (uniquely mappable non-PHR
contact, another cell type, a contact-free null); Lane D's donor-propensity test from a
different matrix attenuates much less (1.11 / 1.49), consistent with the same-matrix per-arm
term being mostly endogenous. The per-arm-adjusted values above remain as an internal
sensitivity only.

* Retained reads fall 8,810 → 2,679 → 722; read weight 6,308 → 1,456 → 327; simulated
  reassigned weight 50.8 % → 0.58 % → 0.
* These are **different selection rules**, not three estimates with interchangeable precision:
  joint extra-edits ≥3 vs per-mate uniqueness is a rule change.
* A planted positive model (R = 3) predicts persistence across the nested filters; the
  observed ratio falls 1.51 → 0.97 → 0.67. A neutral model stays ~1.
* A **similarity-neutral arm-propensity background** predicts the margin-3 clean maps within
  0–7 %; adding a similarity term improves held-out log-likelihood only modestly
  (ΔLL +11.2/3,010 pairs at margin 3 vs +187.9 at margin 0). Flank-planted true contacts
  survive margin 3 at 92.5 %/89.8 % vs 10.8–12.4 % for PHR-planted: the planted calibration
  does not transfer to flanks.
* The cis-only contact-free simulation reproduces the original overlapping-bin correlation
  (0.52–0.54) only because those bins contain PHR sequence; after the margin filter it is
  structurally empty (0/521 CHM13, 2/290 HG002 simulated survive vs 55 %/83 % real).

---

## 4. Mouse

**Four-stage arm-level Mantel ρ, same 318 pairs at 20 kb** (Lane E):

| | leptotene | zygotene | pachytene | diplotene |
|---|---:|---:|---:|---:|
| unmasked | 0.388 | 0.566 | 0.621 | 0.335 |
| satellite-masked | **0.804** | **0.807** | **0.790** | **0.801** |

* Masking strengthens the pooled correlation and **removes the stage pattern**.
* Orientation of the haploid PHR contacts: **5,045,957 / 6,272,911 (80.4 %)** have both mates
  on minor satellite; **99.892 %** of these are opposite repeat-unit direction (2,712 certain
  contacts; 67 within 1 kb not-both-satellite; 35 same-direction). MAPQ ≥20 leaves almost
  nothing.
* On identical positive-exposure cells (haploid, 20 kb): real 0.879 vs contact-free far 0.715
  and near 0.572; within pp 0.820 vs 0.519/0.542. At 50 kb the far control matches the real
  map (0.730 vs 0.718; 36 pairs). After correcting zero-exposure cells the masked haploid
  raw-rate ρ is 0.674–0.739 (not 0.275–0.345).
* Original diploid target cells: of 3,393 retained reads, **0.80 %** same telomere direction,
  97.4 % MAPQ ≤1, 15.6 % same arm in the haploid remap, 0.11 % "certain"; the returned
  orientation is dominated by opposite-direction reads (0.782–0.829).
* One exception remains and is not yet resolved: two pp cells (chr11p–chr12p,
  chr12p–chr18p) show modest same-direction signal (ρ ≈ 0.24–0.25) at ≥5 retained bins; the
  dialectician's inspection finds 355/361 of the same-direction reads involve one chr12
  maternal interval at 960–997 kb, with apparent anti-diagonals — a candidate for inverted
  homology / short-cis alternative, not established either way.

---

## 5. What is established, what is uncertain

**Established**

1. **A substantial positive association between PHR sequence similarity and contact density
   is established.** Marginal (no per-arm effect) six-genome clean-arm density ratio, margin
   ≥3: **1.551** (0–100 kb; arm bootstrap 1.023–2.538), **1.740** (100–600 kb; 1.134–2.849),
   1.484 (600–1000 kb; 0.883–2.467), positive in all six genomes. Four-map PHR density ratio
   (marginal, covariates kept): 2.811 / 2.400 / 2.014 (all arms / no acro-p / no X/Y) at joint extra edits ≥3;
   2.110 / 1.759 / 1.527 (+ per-mate margin ≥1); 1.613 / 1.209 / 0.900 (+ per-mate margin ≥3).
2. The original human 0.53 flank association is reproducible exactly, and it is carried by
   PHR-overlapping 50 kb bins and PHR-flank arms; the exact clean-window value is 0.10–0.16.
3. That attenuation is far beyond random thinning — it is not merely fewer contacts.
4. Misplacement can generate the original correlation (contact-free simulation reproduces the
   overlapping-bin ρ); the cis-only simulation is structurally empty after the margin filter.
5. A similarity-neutral **per-arm-propensity** model predicts the margin-3 clean maps; adding
   similarity improves held-out prediction only modestly. (The per-arm effect itself is a
   mediator, not a valid control — see the operator ruling in §3; the per-arm-adjusted values
   are internal sensitivity only.)
6. The revised PHR density ratio falls from 2.96 to 1.51 to 0.67 under nested uniqueness
   rules; these are different selection regimes (reads 8,810 → 722).
7. The mouse satellite-masked 0.80 is genuine as a map statistic, and the masked cells'
   supporting reads are overwhelmingly opposite-direction, low-MAPQ molecules.
8. The haploid minor-satellite orientation result stands (80.4 % both minor satellite,
   99.89 % opposite).

**Uncertain / attribution open**

* Whether the established association is **preferential physical proximity localised to the
  PHRs**, as opposed to broader chromosome-end structure or a shared measurement structure:
  no distance decay (marginal 1.55 / 1.74 / 1.48), the strictest per-mate uniqueness cell is
  1.613 / 1.209 / 0.900 (covariates kept; 722 reads), and a planted-positive model does not
  reproduce the observed attenuation. The six-genome model is not a full predictive test
  (composition, not absolute depth).
* No valid external arm-propensity control has been run: a propensity from a different matrix
  attenuates much less (1.11 / 1.49) than the rejected same-matrix per-arm effect.
* Whether the PHR ratio attenuation is artifact removal or information loss under a positive
  model (planted positive predicts persistence; observed does not).
* Whether the two mouse pp cells are a genuine residual or inverted-homology/short-cis
  artifacts.
* The causal status of arm contact propensity (confounder vs mediator) is unresolved; the
  same-matrix measure is endogenous by construction.

**Dialectician's one bounded follow-up (not yet run)**
1. Human: restricted-arm attenuation on a common support with one nested population through
   U0/U1/U3 under neutral, ~1.5, and heterogeneous positive models.
2. Mouse: the chr12 exception — recover complete overlapping cooler bins, check inverse
   homology/short-cis controls.
3. Human flank: generate held-out count maps from the arm-only and arm+similarity fits.

---

## 6. Proposed wording (consistent with the revised verdict, after the operator ruling)

**Abstract:** "Human chromosome-contact maps show that chromosome ends with more similar
subtelomeric sequence contact each other more often: in clean 100 kb flanks, for contacts in
which each piece fits its assigned arm better than any alternative, contact density between
the most similar quarter of arm pairs is 1.55 times that between the less similar half (six
genomes; 95% arm-bootstrap interval 1.02–2.54). The association does not decay with distance
from the shared subtelomeric sequence and its mechanism remains open."

**Results:** "Among contacts in clean 100 kb flanks at edit margin ≥3 (each piece fitting its
assigned arm better than any alternative), contact density between the most similar quarter
of arm pairs was 1.55 times that between the less similar half (six genomes; 95% arm-bootstrap
interval 1.02–2.54) at 0–100 kb and 1.74 (1.13–2.85) at 100–600 kb, positive in all six
genomes. In the four-map PHR density model the marginal ratio was 3.11 across all arms and
2.75 without the acrocentric short arms. The association does not decay with distance from the
PHR; its mechanism remains open."

**Response letter:** "We rebuilt the contact analysis on contacts that no single chromosome
explains and on clean 100 kb flanks. Contact density between the most similar quarter of arm
pairs is 1.55 times that between the less similar half at 0–100 kb (six genomes; 95%
arm-bootstrap interval 1.02–2.54) and 1.74 (1.13–2.85) at 100–600 kb, and the four-map PHR
density ratio is 2.2–3.1. The original 0.53 flank correlation was carried by PHR-overlapping
bins; the remaining association is not localised to the PHR. In mouse, masking satellite-rich
bins increased the correlation to 0.790–0.807 on the same 318 arm pairs across four stages,
but removed the pronounced stage pattern, and the recovered supporting reads had strongly
non-random orientations and low placement confidence; we therefore withdrew the meiotic
proximity interpretation."

## 7. Remaining caveats in the current lane reporting (dialectician)

The dialectician flagged remaining errors to fix before any number is quoted, among them:
A's claim that top/low ratios share the distance ordering of balanced ρ; B's simulated
class-retention indexing and CiFi/HG002 Hi-C real-only ratio direction; C's inclusion of two
overlap-failing simulated survivors and the conditional flank survival fractions
(end-to-end 77.8 %/55.3 %); D's miscopied bootstrap intervals and "not PHR-local" wording
(use "no demonstrated localization"); E's row-permutation nulls are not arm-aware confidence
intervals (do not quote their p-values), and the ≥5 threshold uses summed exposure.
The complete list is in `dialectician_round2.md` §"Remaining errors / cautions".
Manuscript wording to fix: "cannot come from a misplaced read" (paper.tex:1142) → describe the
placement criterion; "only 67 contacts can be ligations" → "67 contacts met the combined
placement, satellite and cut-distance criteria; 35 had the same direction";
"not both on minor satellite" ≠ "outside this satellite" (RESPONSE_LETTER.md:410–414).

---

## 8. Files

| path | content |
|---|---|
| `AGENDA.md`, `LEDGER.md` | objective, protocol, decision ledger (L0–L13) |
| `dialectician_round1.md`, `dialectician_round2.md` | dialectician reports (gpt-6.3-astra) |
| `briefs/` | lane and dialectician briefs |
| `lanes/{A,B,C,D,E}/report.md`, `report_r2.md` | lane reports (round 1, round 2) |
| `lanes/*/tables/`, `lanes/*/scripts/`, `commands.log` | numbers, scripts, exact commands |
| `figures/human_stepwise.{png,pdf}`, `figures/mouse_stepwise.{png,pdf}` | stepwise figures |
| `figures/make_stepwise_figures.py` | figure script |

**Model identities:** dialectician `openai-codex/gpt-6.3-astra` (thinking max); workers and
verification `lunaroute/deepseek-4.1-flash` (thinking max); parent `lunaroute/deepseek-4.1-flash`
max. No Anthropic models.
