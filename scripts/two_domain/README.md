# Two-domain subtelomeric model: block-level tests

Tests for the three claims of Flint et al. (1997) and Mefford & Trask (2002)
that the per-window test in `end-to-end-report/report/04_heterogeneity.md`
(§ *Two-domain subtelomeric model test*) does **not** cover, plus the two
follow-up claims about the f7501 block and the 16p allele-size polymorphism.

Status of each claim in this repo:

| claim | status |
| --- | --- |
| sharing falls with distance from the telomere, with a discrete boundary | **done**: 39/48 arms (Spearman), 39/41 arms (piecewise), 99.7% of haplotypes. Report 04 |
| internal (TTAGGG)n tracts separate the two domains | **partial**: within 25 kb on 11/19 arms, within 50 kb on 16/19; 22/41 arms have no internal tract. Report 04 |
| distal = SHORT blocks at MANY ends, proximal = LONG blocks at FEW ends | **not tested**: the merged-PHR table cannot separate the two polarities (see below) |
| f7501 low-copy block: fixed at 3q/15q/19p, variable on >=11 other ends, 7-11 copies | **partial**: UPGMA puts C3 + chr15_q + chr20_p in one 8-arm cluster, inside the 7-11 range. Node-level test not run |
| f7501 single copy in non-human primates | **plannable**: diploid T2T ape assemblies on moosefs (see below) |
| 16p alleles differ by 260 kb; long form ~30% of alleles | **done**, direct measure (telomere to POLR3K, 436 haplotypes): two classes, 27.3% long, Hardy-Weinberg p = 0.11; class medians 183 kb apart, extremes 401 kb; PHR length gives the same class in 436/436. Report 04 |

## Why the existing table cannot test the block-length polarity

`data/all-vs-all.1Mb.p95.id95.len.tsv` has one row per flank: a single merged
telomere-anchored interval plus `arms_involved`. That breadth is a **union over
the whole interval**, so a longer interval collects more arms by construction.
Measured: per-arm Spearman(length, breadth) = **+0.48**, positive on 39/41 arms,
i.e. the opposite of the model. The unit of the test must be a **graph segment**
or a **run of segments with an identical arm set**.

## Scripts

| script | runs where | needs |
| --- | --- | --- |
| `graph_block_sharing.py` | moosefs (graph) | the pggb GFA of the 1 Mb telo-trimmed flanks, Python stdlib only |
| `test_two_domain_block_length.py` | anywhere | `.nodes.tsv` + `.blocks.tsv`, numpy/scipy/pandas |
| `f7501_sharing.py` | anywhere | `.nodes.tsv` (+ optional `.nodearms.tsv`) |
| `extract_block_sequence.sh` | moosefs (graph + odgi) | `.f7501.core_nodes.tsv`, the graph; outputs the query FASTA for the primate search |
| `16p_allele_polymorphism.py` | anywhere | `data/all-vs-all.1Mb.p95.id95.len.tsv` only |
| `p16_anchor_map.sbatch` | moosefs | the 5 Mb flanks and CHM13 (telomere-to-POLR3K and LUC7L hits) |
| `p16_allele_size.py` | anywhere | the anchor PAF, the 16p flank list, the 33 removed ends, the final PHR calls; writes `data/hprcv2.16p_alleles.tsv` |

Graph location: `/moosefs/guarracino/HPRCv2/PHR_III/pggb_clean28/pggb/`
(`*.smooth.final.gfa.gz`; `code.md`, "pggb graph rebuilt without the 28 flanks").
An odgi `.og` graph is also accepted (converted with `odgi view -g`).

Orientation convention: the PHR FASTA puts the telomere at the path **start** for
`_parm` flanks and at the path **end** for `_qarm` flanks (same convention as
`region_start`/`region_end`, where every block is anchored at offset 0 on p arms
and at 500000 on q arms). All distances below are from the telomere.

## 1. Block-length polarity

```shell
D=/moosefs/guarracino/HPRCv2/PHR_III/pggb_clean28/pggb
O=/moosefs/guarracino/HPRCv2/PHR_III/plots/two_domain_block
python3 scripts/two_domain/graph_block_sharing.py \
    --gfa $D/*.smooth.final.gfa.gz --out-prefix $O --bridge 0 \
    --node-arms chr3_q,chr15_q,chr19_p
python3 scripts/two_domain/test_two_domain_block_length.py \
    --blocks $O.blocks.tsv --nodes $O.nodes.tsv --out-prefix $O.stats
```

Questions and decision rule:

- **Q1 polarity** `Spearman(block_len, n_arms)` over blocks. The model predicts
  **negative**. Reported overall, per arm, and **inside distance strata** (the
  stratum control removes the position confound, since both variables correlate
  with distance). Also reported as a fraction of the flank's own arm set, to
  cancel per-arm differences in breadth.
- **Q2 gradient** `Spearman(dist, n_arms)` should be **negative**, replicating
  report 04 at node resolution; `Spearman(dist, block_len)` should be
  **positive** (proximal blocks longer).
- **Q3 contrast** distal (<150 kb) vs proximal blocks: median length and breadth,
  Cliff's delta and a rank-sum p-value.

Smoke test: a synthetic graph that encodes the model gives rho = −0.95; a null
graph with the same topology gives rho = −0.15. Both verified locally.

Notes: nodes are smoothxg pieces, so `node_len` is a weak length proxy on its
own; the **block** table (runs with an identical arm set) is the primary
instrument, the node table is the independent check. Use `--bridge 0` first; a
bridge of a few hundred bp merges blocks broken by one divergent segment.

## 2. f7501 block

```shell
python3 scripts/two_domain/f7501_sharing.py --nodes $O.nodes.tsv \
    --nodearms $O.nodearms.tsv --out-prefix $O.f7501
```

- Core block = graph nodes covered by **chr3_q, chr15_q and chr19_p**; the
  low-copy subset (`n_arms <= 12`, the claimed upper bound) is the f7501
  candidate.
- Copy number = chromosome ends covering >= 50% of its base pairs. Claim: 7-11
  copies in total, i.e. ~3 fixed + a handful of variable ones. Partial carriers
  (5-50%) are the "recent recipient or unfixed old allele" candidates.
- Control: broad telomeric nodes (<=10 kb from the telomere) give the opposite
  polarity (short, on almost every end).

Preliminary check in this repo, on the **whole-PHR union** table: intersecting
`arms_involved` for chr3q/15q/19p returns **31 arms**, so the union cannot see
the block. Arm-level Leiden k=15 assigns `chr3_q` and `chr19_p` to **C3**
(3q, 7p, 9q, 11p, 16q, 19p) but `chr15_q` to **C8, a singleton** — consistent
with a low-copy block that does not build a community by itself, and a specific
thing to look at in the node-level output.

Better preliminary evidence already in the report: UPGMA (k=14) merges Leiden
**C3 + chr15_q (C8) + chr20_p** into a single **8-arm** community and isolates
chr2_q (the other half of C12) as a singleton, and report 01 calls C3 the
**f7501 cluster** (`end-to-end-report/report/01_pipeline.md`). Eight arms is
inside the claimed 7-11 copies. The node-level test decides whether that
8-arm group shares one coherent block or several overlapping ones.

### Primate single copy (now possible)

Diploid T2T ape assemblies are available (see `archive/response_drafts/PROVENANCE.md` P18):

```
/moosefs/guarracino/chr14-del/assemblies/primates/
  mPanTro3, mPanPan1, mGorGor1, mPonAbe1, mPonPyg2, mHooLeu1/2, mCalJac1  (#1/#2 each)
```

Chromosome-scale, and PanSN names carry the **human homolog**
(`chr1_hap1_hsa1`), so the ortholog assignment needed for a copy-number
comparison is already in the headers.

Design (from `archive/response_drafts/ROADMAP_analysis_integration.md` section D, which applies
to the whole primate extension):

**Step 1, build the query.** The query is the human f7501 copy, cut out of the
graph as one contiguous sequence:

```shell
scripts/two_domain/extract_block_sequence.sh \
    --graph       $D/*.smooth.final.og \
    --core-nodes  $O.f7501.core_nodes.tsv \
    --outdir      $O.f7501.seq \
    --prefer chr3_q --min-len 5000
```

It writes `f7501.nodes.txt`, extracts the subgraph (`odgi extract -l`), unchops
it (`odgi unchop`, so lengths are maximal non-branching units rather than smoothxg
pieces), then keeps the longest contiguous fragment per arm. Outputs:

- `f7501.copies.fa` — one fragment per carrier arm (the multi-copy set, in FASTA)
- `f7501.copies.tsv` — arm, fragment, bp, source path
- `f7501.longest.fa` / `query.fa` — the single query (`--prefer` picks the arm;
  without a match it falls back to the longest copy with a warning)

The length of the longest copy is the sequence-level block length to quote for
f7501 (compare with Flint's few-kb clone and with the 7-11 copy number).

**Step 2, search the apes.**

```shell
for sp in mPanTro3 mGorGor1 mPonAbe1 mPonPyg2 mCalJac1 mPanPan1; do
  for hap in 1 2; do
    sweepga $O.f7501.seq/query.fa $P/${sp}.hap${hap}.fa \
        -o $O.f7501.seq/${sp}.hap${hap}.paf --fastga \
        --num-mappings many:many -f 512 -t 48
  done
done
```

**Step 3, count.** Filter `qacc / tacc / block length / identity` downstream,
never upstream: hits >= 5 kb and >= the **species-pair** identity floor
(75-80% for orangutan/marmoset; higher for chimp/bonobo), merged into distinct
loci (merge hits within 50 kb on the target). Count loci per haploid assembly.
Pick the aligner deliberately: **FastGA through sweepGA, not wfmash**, because
wfmash's Mash prefilter and identity floor prune cross-species subtelomeric
matches.

- **Controls**: (1) a broad telomeric block (nodes <= 10 kb from the telomere,
  breadth >= 20) must be multi-copy in **every** species; (2) a chr16p-private
  block must be single copy in every species; (3) human-vs-human with the same
  FastGA settings, to separate aligner offset from biology (roadmap section D
  makes this control mandatory before any human-vs-ape comparison).
- **Decision**: the claim is supported when the f7501 query has 1 locus per
  haploid ape genome and 7-11 in human, while both controls behave as stated.
  A count of 2+ loci in apes refutes "single copy"; a count below 7 in human
  weakens the human copy-number estimate instead.

## 3. 16p allele-size polymorphism

Direct measure: distance from the 16p telomere to POLR3K (and to the first 5 kb of LUC7L as a check) on the 5 Mb flanks.

```shell
sbatch -o flank5mb/check/logs/p16anchor.%j.log scripts/two_domain/p16_anchor_map.sbatch flank5mb/check/p16   # on octopus, paths under /moosefs/guarracino/HPRCv2/PHR_III
python3 scripts/two_domain/p16_allele_size.py p16/anchor_hits.paf p16/flanks16p.tsv pggb_final33/remove33.txt \
    flank5mb/check/out/w500final33.f773342.calls.tsv data/hprcv2.16p_alleles
```

Result (2026-12-04):

```
16p flanks 442, removed (33 wrong ends) 3, kept 439; POLR3K placed in 436
POLR3K distance (kb): min 19.0, max 420.0; widest gap 64.6 kb between 108.9 and 173.4
short n 317 median 37.2 kb (19.0-108.9); long n 119 median 220.0 kb (173.4-420.0)
long-allele fraction 0.273; class medians differ by 182.8 kb; largest minus smallest 401.0 kb
LUC7L5p minus POLR3K: median 143.0 kb (CHM13 142.8 kb); same class in 434 of 434
203 individuals: short/short 112, short/long 71, long/long 20; heterozygosity 0.350 observed, 0.397 expected; HWE exact p 0.11
PHR length (final set) gives the same class in 436 of 436: short alleles PHR 10-95 kb (median 25), long 160-410 kb (median 210)
```

`16p_allele_polymorphism.py` is the earlier proxy (16p PHR length of the submitted PHR set as the allele size); the direct measure gives the same classes and frequency.
## Verification done locally

- `odgi` round-trip: identical node table from a GFA and from the same graph as
  `.og` (`odgi view -g`).
- Model graph (short+broad distal, long+narrow proximal): Q1 rho = −0.945,
  Q2 rho(dist, n_arms) = −0.945.
- Null graph (sharing independent of length): Q1 rho = −0.148, p = 0.6.
- f7501 toy graph: 3 fixed + 2 variable copies + 5 partial carriers recovered.
