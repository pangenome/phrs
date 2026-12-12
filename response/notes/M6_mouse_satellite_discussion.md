# Mouse result and satellite DNA (referee #1, major point 6), for discussion

Date: 2026-12-10.
Detailed record: `response/notes/M6_mouse_satmask.md`.
Scripts: `scripts/mouse/satmask/`.
Outputs: `/moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T/satmask/`.

## The question

The paper reports that in mouse meiosis, chromosome ends with similar subtelomeric sequence touch each other more often in 3D.
Referee #1 suspects this is an artifact of satellite DNA.
Satellite is a short sequence repeated thousands of times, nearly identical on every mouse chromosome.
Mouse chromosomes are telocentric, so the centromere and its satellite sit right next to the telomere of the p arm.
The referee's worry is that satellite makes p-arm ends look similar in sequence and also look in contact, because reads from satellite map everywhere.

## What we did

We annotated the 78 mouse flanks (1 Mb from each telomere, B6 and CAST T2T assemblies) with RepeatMasker 4.2.4 and the public Dfam 4.0 library, without RepBase.
We then ran three tests.

1. We masked satellite in the sequence and called the shared regions (PHRs) again.
2. We kept the original PHRs and dropped from the contact maps every 20 kb or 50 kb bin that is at least 25%, 50% or 90% satellite.
3. We repeated the arm-level Mantel test (correlation between sequence similarity and contact over arm pairs, average ranks, 10,000 permutations) on each version.

Before any masked run we reproduced the published distance matrix and the eight published contact tables exactly, and the published Mantel values to the fourth decimal.

## Results

Satellite covers 95.9% of the p-arm flank sequence (36.95 of 38.54 Mb, mostly major satellite GSAT_MM and minor satellite SYNREP_MM) and 0.14% of the q-arm flank sequence.

With satellite masked in the sequence, 12 PHRs on 9 arms remain, against 49 PHRs on 27 arms.
Only three arm pairs still share sequence: chr7p with chrXq (Jaccard 0.63), chr11q with chrXq (0.08) and chr11q with chr7p (0.06).
Among 35 arm pairs, these three rank first, second and tenth in contact at 20 kb, at leptotene and at pachytene.
The Mantel correlation stays positive, 0.31 to 0.47 with p from 0.0003 to 0.037, over the four stages, 20 and 50 kb and the three bin thresholds.

With the original PHRs and the satellite bins dropped from the contact maps, the correlation at 20 kb is:

| Bins dropped | Arm pairs | Leptotene | Zygotene | Pachytene | Diplotene |
|---|---|---|---|---|---|
| none (published) | 344 | 0.40 | 0.58 | 0.63 | 0.33 |
| at least 90% satellite | 344 | 0.74 | 0.69 | 0.72 | 0.73 |
| at least 50% satellite | 318 | 0.80 | 0.81 | 0.79 | 0.80 |
| at least 25% satellite | 167 | 0.43 | 0.41 | 0.40 | 0.41 |

All p values in this table are 0.0001.
On the same 318 arm pairs, the correlation is 0.39, 0.57, 0.62 and 0.34 with all bins and 0.80, 0.81, 0.79 and 0.80 without the bins at least half satellite.
The rise therefore comes from the contact values of the same arm pairs, not from dropping arm pairs.
Contacts measured on satellite weaken the association.
We have not tested why.

## What this means

The good part: the link between similar sequence and 3D contact is not created by satellite.
Without satellite in the contact maps it gets stronger, and the few arm pairs that share non-satellite sequence are among the most contacting.

The bad part: almost all mouse shared sequence is satellite.
Without it only three arm pairs remain, too few to compare meiotic stages.
The stage pattern in the paper (higher at zygotene and pachytene, lowest at diplotene) rests on the satellite-rich p-arm ends.

## What we changed

- Results, mouse paragraph: the satellite composition from Dfam 4.0, the masked call and the contact tests (commit e7dbdb3).
  The old numbers, 88% satellite and r = 0.79 between satellite content and similarity, came from an earlier annotation whose source we could not recheck, so we replaced them.
- Methods, mouse pipeline: annotation, masking, bin thresholds and the regression check (e7dbdb3).
- Letter, referee #1 major point 6: the same results, plus the same-318-pairs comparison.
- Abstract: the stage pattern is now described as carried by the satellite-rich centromere-side ends.

## Two bugs found and fixed during the rerun

- octopus02 has no GNU `time`, which pggb needs, so the first control call died inside pggb. We added GNU time from the guix store.
- Our script wrote the B6 and the CAST wfmash runs to one file with `>>`, and the second run replaced the first, so pggb received 6,269 of 20,690 alignments. We now write one file per strain and join them, as the original pipeline did.
  The outputs of the buggy runs (`control_v3`, `masked_v2`, `contact_sat_maskedphr`, `contact_sat025_maskedphr_v2`, `contact_sat090_maskedphr_v2`) are kept on moosefs and marked invalid.
  The PHR calls were not affected, because they run before pggb.

## To discuss

1. Is the abstract wording enough, or should the mouse sentence drop the stage pattern?
2. Fig. 3C still shows the zygotene scatter and the per-stage statistic without the satellite caveat in its caption. Add the caveat, or replace the panel with the masked result?
3. Is a per-bin check of why satellite contacts weaken the association worth a few hours before resubmission, or only if a referee asks?
4. The rebuilt control graph is not byte-identical to the published one (distance matrix differs by at most 0.0074, Mantel by at most 0.0002). We have not tested why.

## Decision (2026-12-11)

Erik: say that the mouse signal is satellite and that completing this analysis will require Pore-C for mice. We removed the stage comparison from the abstract, Results, Discussion, Methods and Fig. 3C (now the zygotene scatter only), and wrote both points in the paper and the letter (major points 6 and 7, Referee #3 point 5). This answers questions 1 and 2 above.

Later the same day the user asked to put the stage panel and the meiosis scheme back in Fig. 3C; its legend says that the stages are not compared because the shared sequence is satellite.
