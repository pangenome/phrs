# Response to the referees

Manuscript "Concerted evolution and unorthodox recombination of human subtelomeres"

Dear Dr Trenkmann,

We thank you and the five referees for their review.
The referees found real defects, and we corrected each of them.
We retracted both pedigree exchange candidates, because one came from an assembly error and the other from an alignment artefact.
We added the tests of concerted evolution that Referee #1 asked for, and they now form a Results section of their own.
We tested the contact analyses against simulated placement errors, uniquely mapped reads, covariates and matched segmental duplications, and we reduced the contact claims to what these controls support.
We also redid the PHR call on a final flank set, and we mark every number that will change with it.
Below we answer each point, quote the referee's comment verbatim, and name the sections and figures we changed.
We submit a tracked-changes PDF against the submitted version (`submission/paper_tracked_changes.pdf`, made by `submission/make_tracked_changes.sh`), and we will give the final word count of the main text in the covering letter [TODO].

Yours sincerely,

Andrea Guarracino and Erik Garrison, on behalf of the authors

## Notes on the tags in this letter

We are redoing the PHR call on a final flank set (see Referee #1, major point 8).
We excluded 33 chromosome ends with assembly errors at the telomere join, where no ONT read crosses the join.
We also reran wfmash with `-F 0.01` on all targets, because the default minimizer frequency filter dropped the DXYS20 array on Xp.
Every number that depends on the PHR set carries the tag [FINAL SET], and we will update it before submission.
Items we have not yet written into the manuscript carry [TODO].
Figure numbers in our responses refer to the revised manuscript, and the quoted comments keep the submitted numbers: submitted Fig. 3 (browser views) is now Extended Data Fig. 8, Fig. 4 (contacts) is Fig. 3, Fig. 5 (pedigree) is Extended Data Fig. 6, and the new Fig. 4 shows concerted evolution.

## Summary of the main changes

- We tested concerted evolution directly, with the three tests Referee #1 proposed (allelic against paralogous divergence along the chromosome end, duplicon copy trees, and gene conversion), in a new Results section and in Fig. 4a-d.
- We retracted both pedigree exchange candidates.
  We corrected the assemblies of all four pedigree members with each person's own long and short reads (63,393 changes, release v1.3.2) and repeated the scan, which finds no exchange between non-homologous ends outside PAR1 and the acrocentric short arms.
- We simulated read placement errors from the matched assemblies, rebuilt Hi-C with uniquely mapped reads, controlled the contact association for six covariates in a partial Mantel test, and compared PHR pairs with matched non-telomeric segmental duplications.
  We now describe sequence-contact concordance as a gradient and not as a property exclusive to PHR sequence.
- We tested the mouse stages with pair-level inference, clustered standard errors and a permutation null that keeps the arm-pair structure.
  The shared mouse sequence is mostly satellite, so we removed the stage comparison from the paper and state that completing this analysis will require Pore-C contact maps of mouse meiosis.
- We showed that the gene-copy enrichment rests on a few amplified families, ran it against matched non-telomeric segmental duplications, and rewrote the abstract and Results to describe copy abundance of these families and not a functional repertoire.
- We redid the PHR call on a final flank set, repeated it on 5 Mb flanks, varied the stopping rule, the scan length and the number of chromosomes per window, and repeated it without alignments using k-mers.
- We quantified the two claims that rested on Fig. 1A by eye, the concentration of sharing at chromosome ends against a segmental-duplication density null and the shared positional profile against circular shifts.
- We separated sequence sharing, exchange and proximity in the Introduction and Discussion, added the comparative frame (great apes, common bean, yeasts, Plasmodium, vertebrates), and related the communities to the D4Z4 characterization of Xiao et al. 2026 and the end-specific telomere lengths of Karimian et al. 2024.
- We added a population comparison (Hudson F_ST against genome-wide values from the same individuals), the cell type of every contact dataset, and the repository README the referees asked for.

## Referee #1

### General comments

> The compartment itself is not new.
> Linardopoulou et al. and Riethman and Ambrosini established the phenomenon, and the PHR concept and proximity-driven model come from the authors' own work on acrocentrics and Robertsonian chromosomes.
> What is new is the scope and integration, and we regard that as a genuine advance.
> The compartment is now sequence-resolved across a population panel rather than inferred locus by locus, and much more convincing for it.
> Where we are not convinced is the mechanistic view.
> The title commits to concerted evolution and to recombination but neither is tested.
> Addressing major points 1–3 would elevate this from an important resource to the advance in understanding the phenomena.

**Response.**
We agree that the submitted manuscript did not test concerted evolution or recombination.
We now test concerted evolution with three analyses (major point 1).
We also tested recombination within the pedigree, and the test is negative outside PAR1 and the acrocentric short arms (major points 2 and 3).
We therefore present exchange as an inference from population data and not as an event observed within a family.

**Changes.**
Introduction, last paragraph.
New Results section "Non-homologous ends are homogenized, most strongly near the telomere".
Results "Direct test for exchange between non-homologous ends".
Discussion, first paragraph.

### Major point 1

> 1. Concerted evolution is never tested.
> It requires that paralogous copies at different ends be more similar than their divergence times predict, i.e. actively homogenized; high identity alone does not show this, since recent duplication gives the same signature.
> The data allow a direct test: duplicon phylogenies (D4Z4/DUX4L, TUBB8/TUBB8B, OR4F, SEPTIN14) asking whether copies cluster by end or interdigitate across ends within a haplotype; a per-family comparison of within-individual divergence between non-homologous copies against between-individual divergence at the same end; or gene-conversion detection on the PHR alignments.
> Without one of these, "concerted" should be dropped from the title.

**Response.**
The referee is right that the submitted manuscript did not test concerted evolution, and that high identity alone does not show it.
We ran all three tests the referee proposed.

*Allelic against paralogous divergence along the chromosome end.*
Over every aligned base pair of the all-against-all alignment of the 18,794 telomere-anchored windows, we compared the divergence between copies of the same arm in different haplotypes (allelic) with the divergence between copies on different chromosomes (paralogous).
Paralogous copies are 0.89% divergent against 0.15% for allelic copies (medians).
The ratio of the two is 1.0 in the acrocentric short arms and PAR1, 2.9 to 3.7 in communities C1, C11, C3 and C8, and 7 to 27 in the other communities.
Along the chromosome end the median ratio is 1.2 to 2.1 within the first 16 kb and 6.9 at 200 to 500 kb.
A single duplication followed by independent divergence would leave the same divergence along the whole duplicated block.
We observe a ratio that falls toward the telomere, which is what we expect if exchange is most frequent at the chromosome tip.

*Duplicon copy trees.*
We built neighbour-joining trees of the copies of 24 gene families that have copies at two or more ends, together with the acrocentric short-arm repeat, from 20 sampled haplotypes (9 to 20 carry copies of a family, 24 for the repeat).
As a control, the same procedure on the adjacent 100 kb of unique sequence recovers each individual's two haplotypes as sister copies for all 124 arms we tested.
Where exchange is known to occur, in the acrocentric short arms and in all seven pseudoautosomal families, copies from different arms interleave, so the test detects exchange where it is known.
For the families the referee named, the D4Z4 copies interleave across ends, the TUBB8 copies form one clade per end, and in SEPTIN14 and OR4F only some ends form their own clade.
Copies of each end also form their own clade in FAM87 and FRG2, and in IL9R and WASIR2 apart from their pseudoautosomal copies, which is the pattern of an old duplication without later exchange.
No end forms its own clade in D4Z4, CIC, FAM138, OR4G, AGGF1, CLUH and WASHC1.
A tree cannot date an exchange, but interleaved copies show that some copies at different ends share a more recent ancestor than copies at the same end.

*Gene conversion.*
On the copy alignments of the duplicon families, GENECONV detects two events among TUBB8 copies, one in SEPTIN14 (inside an Alu element shared with 1p and 7p) and none in OR4F.
HiFi and ONT reads support both TUBB8 events, and the children inherited them.
The maternal 18p of HG01884 ends in 38 kb of 10p-type sequence with the junction inside TUBB8B, and the maternal 10p of HG03239 carries a 180 bp tract of 18p-type sequence.
In both families the 1000 Genomes reads place the segment in the mother.
A scan of all windows in 2 kb bins finds 36,637 tracts at 1,681 distinct positions in which a haplotype is closer to another end than to its own arm, and 97% of them are shared between individuals.
They cover 6.9% of the scored sequence in C3, 5.2% in C8, 3.4% in C11, 0.07% in C2 and 12.2% in the acrocentric short arms.
HiFi reads support all 30 tracts we sampled (20 in one individual and 10 shared, final PHR set), and 98.5% of tracts avoid regions that assembly quality control flags.

*A base-level scan (letter only).*
The 2 kb scan cannot see conversion tracts shorter than a bin, so we also ran the same test at base resolution, and we report it here rather than in the manuscript.
At each position we compared the haplotype with the other haplotypes of its own arm and with the copies of every other arm, using at least 20 copies of each.
We called a donor-type site where at least 90% of the copies of another arm share the haplotype's base and at most 10% of the copies of its own arm do, and a tract where at least two donor-type sites run with no own-arm-type site between them.
We applied three controls before counting.
First, independent errors or recurrent mutations would scatter donor-type sites among own-arm sites, so for each haplotype window and donor arm we computed the exact expected number of runs if the two kinds of site were in random order, and we kept a run only when fewer than 0.05 runs at least as long are expected by chance in that window.
Of 69,974 runs, 31,998 pass, with at most 561 expected by chance (false discovery rate at most 1.8%).
Second, 2.9% of these events overlapped an HMM-Flagger call of the HPRC release against 0.68% of scored 2 kb bins, so we removed the 211 events that overlap a call and the 25 events of samples without Flagger calls.
Third, we realigned the copies of a random sample of events with minimap2 instead of wfmash and recomputed the sites with the same thresholds, and 46 of 49 events found in one individual and 22 of 30 shared events reappear (68 of 79, 86%, 95% CI 77-92%).
After these filters 7,184 events remain, with median length 456.5 bp and 4 donor-type sites.
We find 1,507 of them in a single individual, 5,619 shared between individuals and 58 without an individual count at their locus, and 4,743 lie outside the 2 kb tracts.
In a random sample of 30 significant events drawn before the Flagger filter (20 in one individual and 10 shared), HiFi reads support all 28 events outside Flagger calls, with no read column inside any of them disagreeing with the assembly.
Of the two events inside Flagger calls, one has 51 disagreeing columns and no read spanning it, and the Flagger filter removes both.
With tracts of known size planted into real haplotypes, the base-level scan found 7 of 18, because it sees a conversion only where the donor differs from the replaced sequence at two or more sites, so these counts are a lower bound.
For events shared by several individuals we cannot tell an old conversion from an ancestral state retained on some haplotypes without an outgroup, so we do not date them.

*What the tests do not show.*
The three tests show repeated exchange between non-homologous ends, but they do not give a rate of events or date them.
They also show that exchange is not uniform, because TUBB8, FAM87 and FRG2 copies keep to their own ends.
We kept "concerted" in the title because we now test it (minor point 13).

**Changes.**
New Results section "Non-homologous ends are homogenized, most strongly near the telomere".
New Fig. 4a-d, Extended Data Fig. 4 (allelic, paralogous and community-level divergence), Extended Data Fig. 5 (ratio against distance from the telomere), Extended Data Fig. 7 (copy trees), Extended Data Tables 1 and 2.
New Methods section "Tests of homogenization" (allelic and paralogous divergence, duplicon trees, gene conversion).
Discussion, paragraph on the ratio of genealogical depths R.

### Major point 2

> 2. The pedigree evidence does not distinguish a new exchange from an inherited haplotype.
> The scan is satisfied whenever a transmitted allele resembles the paralogous end more than the father's other allele at the same end, i.e. standing paralogy plus allelic variation, with no recombination in that meiosis.
> An exchange claim needs the tract shown absent from both paternal copies of the recipient chromosome and present on the donor.
> Fig. 5B, the only sequence-resolution view, plots only PAN011 h2.
> Other concerns are:
> 1- chr5q/chr1p is called both father-to-daughter (Fig. 5C) and daughter-to-granddaughter (Fig. 5E), implausible for two independent de novo events in one family
> 2- all three Fig. 5C calls fall on the same paternal haplotype, as an assembly artefact would
> 3- the identity margin is ~1% or less (Fig. 5B spans 0.97–1.00), with comparable dips outside the called tract.
> We ask for the comparison against both parental haplotypes, a genome-wide distribution of identity margins locating the candidates, a false-positive estimate from permuted parent-child pairs, and confirmation that each tract lies in an unbroken contig.

**Response.**
The referees were right about the pedigree.
We retract both exchange candidates.
The corrected analysis finds no exchange between non-homologous chromosome ends outside PAR1 and the acrocentric short arms.
The genome-wide result, inter-chromosomal subtelomeric sharing organised into communities across 232 individuals, does not depend on the pedigree.
In this letter we name the four family members PAN011 (grandfather), PAN010 (grandmother), PAN027 (mother, their daughter) and PAN028 (granddaughter, the daughter of PAN027).

*What we did.*
1. Assembly correction.
   We corrected the version 1.3.1 assemblies of all four family members, each with that person's own reads only.
   - We reassembled each flagged region with hifiasm from the person's reads.
   - We applied a replacement only when more of the person's HiFi reads and more of their ONT reads supported it, and only when it did not raise the number of assembly 21-mers absent from the person's Illumina reads (Merqury).
   - We polished the replaced pieces with the person's HiFi reads.
   - We fixed two chromosome ends.
     We replaced the last 63,011 bp of the chr9q haplotype 2 of PAN011 (grandfather) with 60,307 bp of a contig that we assembled from his HiFi reads alone.
     We removed a 10,434 bp tail without telomeric repeats from the maternal chr22q of PAN027 (mother).

   - We searched every difference in the released assemblies of the relatives and put the released sequence back at 110 differences that only the released version of the relatives carried and that raised the person's Merqury error k-mers.

   This first round made 311 changes.
   - We then corrected the assemblies a second time with all the short and long reads of each person (Illumina and Element from the cell line, Illumina from blood, HiFi and ONT duplex), with DeepVariant calls, local reassembly of four regions and rounds of new calls until no correctable candidate was left.
   - Only 7,328 repeat-length changes (1-2 bp) used data of relatives: in the two children the length of the copy inherited from a parent, and lengths that the low-depth blood reads did not confirm, taken from relatives whose own assembly and Element reads carry them.
     None of the 63,082 changes of this second round lies within 2 kb of a run of either scan.

   With both rounds we made 63,393 changes (release v1.3.2, shared with the authors of the pedigree assemblies).
   The Merqury quality value rose in all eight haplotypes (56.82-60.82 in v1.3.1, 57.22-60.93 in v1.3.2), and the error k-mers fell from 752,530 to 640,519.
   One script rebuilds the corrected assemblies from the released ones, base for base.
   The list of changes, with coordinates and read support, is in the code repository (Data availability).
2. Transmission scan.
   We aligned each transmitted haplotype to both haplotypes of the transmitting parent, on the corrected assemblies.
   - We cut the query into 2 Mb pieces, because FastGA stopped short of some chromosome ends with whole-chromosome queries.
   - We filtered the alignments to 18:18 mappings and classified 2 kb windows.
   - We drew runs of at least 10 kb at identity at least 0.95.
3. Result.
   - From PAN011 (grandfather) to PAN027 (mother), the only runs between non-homologous chromosomes are PAR1 (two runs, 138 kb) and 20 runs between acrocentric short arms (348 kb).
     There is also one thin run of 10 kb between chr22p and the interior of chr1.
   - From PAN010 (grandmother) to PAN027 (mother), 8 runs (190 kb), all between acrocentric short arms.
   - From PAN027 (mother) to PAN028 (granddaughter), 20 runs, all between acrocentric short arms (358 kb).
   - 50 of the 51 runs join arms of the same Leiden community (0.980, Wilson 95% CI 0.897-0.997).
     A null that permutes the donor arms and keeps the per-arm run counts expects 0.906 (95% interval 0.902-0.941, p = 0.0011).
   - On the first-round assemblies the same scan called 58 runs, 54 of them within one community (0.931, null 0.868).
     Its 12 runs absent from the second-round scan join two acrocentric short arms (9) or a short arm and a chr3 centromere region (3), and 3 runs between short arms are new.
   - The number of runs between acrocentric short arms depends on which alignments FastGA returns among these near-identical arms, and the Methods give one example on chr21p.

*The three concerns.*
All three of the referee's concerns were correct.
- All three calls fell on one paternal haplotype.
  The chr9q/chr3q call came from a misassembly of that haplotype.
  - In both releases the terminal ~150 kb of the chr9q haplotype 2 of PAN011 (grandfather) disagree with his own long reads, and the release QC marks a misjoin at the start of the block.
  - The released terminus carries a reverse-complement copy of a segment of his own chr1p, with 100% of its canonical 21-mers within chr1p, collinear over 60 kb.
  - His own chr9q sequence was therefore missing at that terminus, and his chr3q won by default.
- chr5q/chr1p was called in two transmissions.
  This was an alignment artefact.
  - At the seed-frequency cutoff of the original scan, the chr5q homologue of PAN011 (grandfather) never entered the alignment, so chr1p won by default.
  - At threshold 48 the chr5q homologue reaches the last base of its contig at identity 1.0000.
    It matches the tract of PAN027 (mother) at 48 diagnostic sites against 1 for chr1p.
  - No chr1p/chr5q run remains on the corrected assemblies.
- The margin was 1% or less.
  We agree that a margin of this size cannot identify a donor at subtelomeric ends, where the competing sequences are near-identical paralogues.
  We no longer use the margin as evidence (Methods, "Why a margin alone cannot identify a donor here").

*The four requests.*
- Comparison against both parental haplotypes.
  Every scan now aligns the transmitted haplotype to both haplotypes of the transmitting parent.
  At the former candidate we went further, because the set of candidates that reaches the aligner can create or remove a call.
  - We offered every competing paternal end at once, in one all-against-all alignment, with a seed-frequency threshold high enough to filter nothing.
  - We scored each candidate with IMPG graph dice over the 20 kb tract (Methods).

| candidate (corrected assemblies, plus the released chr9q) | graph dice to the paternal chr9q of PAN027 (mother), across the tract |
|---|---|
| corrected chr9q haplotype 2 of PAN011 (grandfather), from his own HiFi reads only, no data from PAN027 | 1.0000 |
| chr3q haplotype 2 of PAN011 | 0.9985 |
| released (misassembled) chr9q haplotype 2 of PAN011 | 0.9918 |
| chr9q haplotype 1 of PAN011 | no alignment (the 20 kb tract has no hit in the last 3 Mb of this haplotype) |

  The homologue wins.
  The difference between chr3q and the homologue is 0.15% in graph dice.
  That is inside the range we measure at chromosome ends generally, where the median end's closest non-homologous partner is 0.54% divergent (Extended Data Fig. 4d).

  The chr3q of PAN011 matches the chr9q of PAN027 at 0.9985, while his other chr9q haplotype does not carry the sequence at all.
  A non-homologous end that carries a block missing from one of the homologous ends is the concerted-evolution signal itself. Fig. 4d now shows copy trees of four duplicon families, where copies of different ends interleave in three and stay apart in TUBB8.
  The pedigree figure moved to Extended Data Fig. 6, as a worked example of an assembly error that mimics an exchange.
- A genome-wide distribution of identity margins.
  We no longer call a donor from a margin, and no candidate remains to locate on such a distribution.
  - We show the window-level best matches across the former tract, on the released and on the corrected assemblies (Extended Data Fig. 6B).
  - We list every run of the final scan with its mean same-chromosome and non-homologous identity (`supporting_material/Fig5_pedigree_runs.tsv`).
- A false-positive estimate from permuted parent-child pairs.
  We ran the same scan, with the same parameters, on the two permuted pairs that this family allows, the paternal haplotype of PAN027 (mother) against PAN010 (grandmother), and her maternal haplotype against PAN011 (grandfather).
  Neither parent transmitted these copies, so the target holds no identical-by-descent homolog.
  - Runs between non-acrocentric chromosome ends number 13 (226 kb) in the first pair and 9 (134 kb) in the second, against 0 in each of the three true transmissions.
  - Runs between acrocentric short arms number 189 and 198, against 20 and 8 in the true paternal and maternal transmissions.
  - The withdrawn candidates come back.
    The first pair calls the same pairs of ends, chr1p/chr5q (5 runs) and chr9q/chr3q (one run at 136.198-136.214 Mb of the v1.3.2 assembly, next to the former tract).
    In these runs the own chr1p and chr9q of PAN010 (grandmother) did align, at identity 0.928-0.996 and 0.9894, but her chr5q and chr3q matched better (0.999 and 0.9922).

  The scan therefore calls such runs when the transmitted homolog is absent, and not when it is present.
  The misassembled chr9q and the seed-frequency loss of the chr5q of PAN011 removed the homolog in the same way from the original calls.
- An unbroken contig for each tract.
  No candidate tract remains.
  The corrected chr9q end is one contig assembled from the HiFi reads of PAN011 (grandfather), joined to the assembly 1,000 bp before its first difference from the released sequence, over a 20 kb anchor identical to the assembly.

  For the 51 runs of the final scan we also counted Merqury error k-mers (assembly 21-mers absent from the person's Illumina reads) on both sides of each run.
  - The 49 runs outside PAR1 carry 0 such k-mers on either side, against 19.0 and 23.4 expected from each haplotype's genome-wide rate.
  - The two PAR1 runs carry 26 on the transmitted side and 91 on the donor side, against 2.3 and 4.3 expected.

**Changes.**
Results "Direct test for exchange between non-homologous ends", rewritten as a direct test with a negative result.
Abstract, last sentences.
Extended Data Fig. 6 (pedigree, released and corrected windows across the former tract, paternal scan on the corrected assemblies).
Methods "Pedigree direct-alignment windows" (assembly correction, transmission scan, "Why a margin alone cannot identify a donor here", competitive similarity test, chromosome-copy assignment, runs and Leiden communities, assembly quality of the runs).
Data availability (list of corrections and the rebuild script).

### Major point 3

> 3. The implied exchange rate conflicts with Lemmers et al. (2010) who found only four discrete 4q/10q transfers across worldwide populations in the whole of human evolution.
> Two to three candidates in three transmissions implies a rate order of magnitude higher.
> Either these are a much more frequent, shorter class, in which case please explain why they leave no population-level footprint in the same subtelomeres, or many calls are artefacts.
> An estimated per-meiosis rate with its uncertainty should be presented in ther manuscript.

**Response.**
The referee's second alternative was correct.
The calls were artefacts.
After the retraction the pedigree calls no exchange outside PAR1 and the acrocentric short arms.
It therefore implies no rate that conflicts with the four discrete 4q/10q transfers that Lemmers et al. (2010) found across human populations.
On the request for a per-meiosis rate with its uncertainty, zero events in three transmissions give a Poisson 95% upper bound of 1.0 event per transmission (-ln 0.05 / 3).
Three transmissions cannot constrain the rate more tightly than that.
The population data constrain exchange better, as a ratio of genealogical depths R (Discussion and Extended Data Table 2).
- In PAR1 a crossover is obligate in every male meiosis, yet two copies there still coalesce ~62,500 generations ago, because exchange makes the two loci a single pool.
- R is 1.00 where mixing is complete (acrocentric short arms, PAR1, PAR2).
  It is 1.68 at the telomeric end of the compartment, 5.93 for the average block and 12.3 in the least cohesive community (C6; C4 at 27.2 is a residual pairing of two arms, not a cohesive group).
- Mixing relative to complete mixing, 1/(R-1), therefore runs from 1.47 down to 0.088.

**Changes.**
Results "Direct test for exchange between non-homologous ends", last paragraph (no conflict with Lemmers et al. 2010).
Discussion, paragraph on R, and Extended Data Table 2.
Results "Direct test for exchange between non-homologous ends", last paragraph: the Poisson 95% upper bound of 1.0 event per transmission.

### Major point 4

> 4. Multi-mapping reads are retained and placed at random among paralogous ends, so expected spurious cross-assignment rises with exactly the quantity on the x-axis of Fig. 4A.
> The flank control is a good idea but its logic needs stating.
> Is the flank unique sequence free of multi-mapping, or a null B/W ratio for pairs lacking shared sequence?
> As it stands the flanks show stronger within-community enrichment than the PHRs (0.0013 versus 0.028, HG002 Hi-C, page 5), the opposite of what shared PHR sequence drawing ends together predicts, which we read as inflated background in PHR windows.
> Please add a read-level simulation from the matched assembly, remapped identically, reporting mis-assignment against Jaccard similarity.
> The analysis should be restricted to uniquely mappable bins and for Pore-C and CiFi, contacts anchored on a uniquely mappable monomer.

**Response.**
We agree with the referee's reading of the flank control and we added the simulation.

*The flank control.*
The 100 kb immediately centromere-ward of each PHR carries no shared paralogous sequence and is uniquely mappable, so it is the first of the two options the referee lists.
We now report two statistics on the identical arm-pair set.
The binary contrast B/W is 0.0263 in PHR windows and 0.0020 in the flanks at 50 kb, and 0.0284 against 0.0012 at 20 kb (HG002 Hi-C).
B/W therefore places the flanks above the PHR windows, as the referee read.
The arm-level Mantel ρ between sequence similarity and contact orders the two window types the other way, 0.655 against 0.522 in HG002 and 0.655 against 0.525 in CHM13.
B/W is a ratio of two class means, so it follows contact that crosses a community boundary, whereas the Mantel ρ is a rank correlation over the whole arm matrix.
We agree that the flank comparison by itself does not exclude placement errors, and we no longer use it as that test.

*Read-level simulation.*
For each chromosome end we simulated reads whose two ends come from the same end, so that every contact between two ends is a mapping error, and we processed them with the same pipelines as the real data, on the assembly of the same genome.
The error profiles come from the real reads, sampled along every input file, and the mapped simulated reads match the real ones (HG002 Hi-C read 1 mismatches per aligned base 1.17% simulated against 1.15% real, pairs passing MAPQ ≥ 1 58.5% against 54.7%, MAPQ ≥ 2 7.2% against 7.48%).
In HG002 Hi-C the rate at which reads from one PHR were placed on another follows the sequence similarity of the two PHRs, with Spearman ρ = 0.775 over 2,830 pairs.
This is the mis-assignment against Jaccard similarity the referee asked for, and it confirms the concern.
The simulated matrices alone give an arm-level Mantel ρ of 0.746 to 0.811 in Hi-C and 0.660 in Pore-C at 50 kb, as high as the observed values, so a rank statistic cannot separate placement errors from proximity.
Scaled to the depth of each dataset, placement errors explain up to 55.8% of the contacts between PHRs in HG002 Hi-C, up to 86.1% in CHM13 Hi-C, 8.6% to 78.8% in Pore-C and 3.0% to 7.5% in CiFi.
After we subtracted the upper bound of the expected errors from each matrix, the arm-level Mantel ρ stays significant in every assay (p < 10^-4, 10,000 permutations).
At 50 and 20 kb it is 0.490 and 0.569 in HG002 Hi-C, 0.467 and 0.657 in CHM13 Hi-C, 0.477 and 0.471 in Pore-C, 0.542 and 0.658 in Pore-C with multi-mapping reads kept, and 0.423 and 0.500 in CiFi with multi-mapping reads kept.

*Uniquely mapped reads and monomers.*
We rebuilt the Hi-C matrices with pairs that have MAPQ ≥ 2 on both reads, which in this Bowtie2 setup keeps uniquely mapped reads, and the arm-level Mantel ρ is 0.492 in HG002 and 0.503 in CHM13 at 50 kb (p < 10^-4).
For Pore-C and CiFi our main matrices already keep only uniquely mapped monomers (`pairtools parse2` default `--min-mapq 1`), and we rebuilt both with multi-mapping monomers kept as a comparison.
We restricted reads and monomers by mapping quality, and we did not build a bin-level mappability mask.
*Uniquely mappable bins.*
We also ran the restricted analysis the referee asks for.
From the realistic read simulation we know, for every simulated read, where it comes from and where the pipeline placed it.
We called a 50 kb bin uniquely mappable when at least 95% of the reads simulated from it return to its own chromosome (maternal or paternal) and at most 5% of the reads placed in it come from another chromosome.
These bins cover 4.5% of the PHR sequence in HG002 (0.62 of 13.90 Mb, 16 arms) and 13.9% in CHM13 (0.95 of 6.84 Mb, 14 arms), and no acrocentric short arm keeps any.
With a 1% limit instead of 5%, 3 arms keep a bin in CHM13 and none in HG002, too few for a test.
We rebuilt the arm-level contact matrices from these bins only, with the published procedure, after checking that the same code on all bins reproduces the arm-level matrices of the final PHR set exactly (maximum difference 0) and their Mantel values over pairs of arms on different chromosomes (0.748, 0.655, 0.483 and 0.302).
On the arms that keep unique bins, the arm-level Mantel ρ is 0.294 in HG002 Hi-C (16 arms, 117 pairs, p = 0.0003) against 0.786 with all bins of the same arms, 0.082 in CHM13 Hi-C (14 arms, 88 pairs, p = 0.16) against 0.810, and 0.073 in Pore-C (10 arms with contacts, 43 pairs, p = 0.33) against 0.458, and CiFi keeps contacts on only 4 arms.
So restricting to uniquely mappable bins removes 86 to 96% of the PHR sequence, which by construction is the sequence shared between chromosomes, and on the small remainder the association persists only in HG002 Hi-C.
We read this as the limit of what proximity ligation can resolve inside shared sequence, and we rely on the simulation-based subtraction of expected placement errors (above) as the test of whether misplacement explains the association.
We state the restricted analysis in Methods ("Read-level simulation of placement errors").
The simulation code is in the repository: scripts/hic/sim_hic_null.py (Hi-C), scripts/hic/sim_porec_null.py (Pore-C and CiFi), scripts/hic/sim_hic_rates.py (placement rates by mapping quality) and scripts/hic/simrerun/run_simchain.sh, which runs the whole chain. Methods give these paths.

**Changes.**
Results "Subtelomere similarity mirrors physical proximity", first two paragraphs rewritten.
Methods "Hi-C, Pore-C and CiFi pipeline" (multi-mapping treatment per assay, flank control with both statistics).
New Methods sections "Read-level simulation of placement errors", "Depth calibration and subtraction of expected errors" and "Hi-C with uniquely mapped reads".
Simulation code paths in Methods.

### Major point 5

> 5. A control is needed to make the relationship specific to chromosome ends.
> As presented the result is compatible with a generic property of high-identity segmental duplications.
> The decisive control is non-subtelomeric duplications, pericentromeric and interstitial, matched on identity, length and copy number and run through the identical pipeline.
> The authors already cite the resource that makes this straightforward (Jeong et al.).
> If subtelomeric pairs show a steeper relationship the compartment claim is supported, but if not, the result concerns duplication and mappability rather than chromosome ends.

**Response.**
We ran this control, and the answer depends on the assay.
We drew pairs of segmental duplications from the same genome (SEDEF), with both loci at least 1 Mb from chromosome ends and outside acrocentric short arms, so interstitial and pericentromeric.
We matched them to the PHR pairs by caliper matching on identity, alignment length and family copy number (caliper 0.25, up to three controls per PHR pair, without replacement).
The PHR pairs that found controls are 100 of 357 in CHM13 and 215 of 734 in HG002, and the standardized mean differences are 0.06 or less in HG002 and 0.11 or less in CHM13.
In CHM13 the control set has 155 loci (84 interstitial, 71 pericentromeric), and we used the same set as the target of the enrichment control (major point 9).
We computed the same similarity-contact correlation on the same contact matrices.
PHR pairs exceed the matched controls by +0.227 and +0.235 in Pore-C at 20 and 50 kb and by +0.154 and +0.131 in CiFi, with bootstrap intervals that exclude zero.
In HG002 Hi-C the differences are +0.022 and +0.049 and in CHM13 Hi-C +0.048 and -0.044, with intervals that span zero.
By the referee's criterion, the subtelomeric relationship is steeper in the two multi-way long-read assays and not in Hi-C, where we cannot separate it from a generic property of high-identity duplications.
We also controlled the association for covariates in a partial Mantel test (Referee #3, major point 3).
We therefore describe sequence-contact concordance as a gradient, strongest for PHR sequence, weaker but present for matched unique flanking sequence, and weaker again, or not resolvable by proximity ligation, for matched non-telomeric duplications.
We no longer describe it as a property exclusive to PHR sequence.

**Changes.**
Results "Subtelomere similarity mirrors physical proximity", third paragraph.
New Methods section "Contact controls: partial Mantel and matched duplications".

### Major point 6

> 6. Mouse chromosomes are acro/telocentric with essentially no short arm, so a 1 Mb telomere-anchored "p-arm" flank is largely composed of minor and major satellite, which are near-identical between chromosomes, placing these windows at once at the top of the Jaccard axis and at the maximum of the multi-mapping problem.
> The zygotene peak is a p-arm feature while q-arms peak at diplotene.
> Pericentromeric heterochromatin in spermatocytes clusters into chromocenters with its own stage dependence, characterized in the source dataset itself (Zuo et al.), so a zygotene maximum over satellite-rich centromeric ends is as consistent with chromocenter clustering as with the bouquet.
> Since the human maps are somatic, this is the paper's only meiotic evidence.
> Please report mouse PHR repeat composition, re-run the stage analysis with satellite excluded, and state which mouse ends are centromeric.

**Response.**
The referee is right on the composition, and we now state it and re-ran the analysis with satellite excluded.
We annotated the 78 mouse flanks with RepeatMasker 4.2.4 and the Dfam 4.0 library: satellite covers 95.9% of the p-arm flank sequence (36.95 of 38.54 Mb, mostly major satellite GSAT_MM and minor satellite SYNREP_MM) and 0.14% of the q-arm flank sequence.
Before any masked run we reproduced the published distance matrix and all eight contact tables exactly, and the published arm-level Mantel values to the fourth decimal.
Satellite carries most of the shared sequence: with satellite masked before calling, 12 PHRs on 9 arms remain instead of 49 on 27, and only three arm pairs still share sequence (chr7p-chrXq, Jaccard 0.63; chr11q-chrXq, 0.08; chr11q-chr7p, 0.06).
These three pairs rank first, second and tenth in contact among 35 arm pairs at 20 kb at leptotene and pachytene, and the arm-level Mantel association persists (rho 0.31 to 0.47, p 0.0003 to 0.037 over the four stages, 20 and 50 kb, and contact bins dropped at 25%, 50% or 90% satellite).
Dropping only the satellite-rich contact bins and keeping the original PHRs also leaves the association positive (rho 0.40 to 0.81 at 20 kb, all p <= 1e-4).
On the same 318 arm pairs, the association is 0.39, 0.57, 0.62 and 0.34 (leptotene to diplotene) with all contact bins and 0.80, 0.81, 0.79 and 0.80 without the bins that are at least half satellite, so contacts measured on satellite weaken the association rather than create it.
Similar non-satellite subtelomeres are therefore among the most contacting mouse ends, but three arm pairs cannot resolve stages, so the stage comparison rests on the satellite-rich p-arm ends.
The split by arm type shows the same, because the q-arm flanks are nearly satellite-free.
Over pairs of two p-arm PHRs the correlation is 0.285, 0.508, 0.323 and 0.023 from leptotene to diplotene (n = 722), with its maximum at zygotene.
Over pairs of two q-arm PHRs it is 0.352, 0.338, 0.406 and 0.420 (n = 42), with its maximum at diplotene.
The zygotene maximum is therefore a feature of the satellite-rich p-arm ends, as the referee says, and we cannot exclude chromocenter clustering as its cause.
We therefore removed the stage comparison from the abstract, the Results and the Discussion, Fig. 3C keeps the per-stage values with a legend that says we do not compare them, and we state that the human contact maps are somatic (Discussion).
Of the 27 mouse arms with PHRs, 20 are p-arm ends and 7 are q-arm ends.
As the referee notes, mouse chromosomes are telocentric, so the 20 p-arm flanks are the centromere-side ends.
They are the ends of all 19 autosomes and chrX, and the 7 q-arm ends are those of chr8, chr9, chr10, chr11, chr17, chr19 and chrX (Methods, mouse pipeline).
We now state that the shared mouse sequence is mostly satellite next to the centromere and that completing this analysis will require Pore-C contact maps of mouse meiosis (Results, mouse paragraph).

**Changes.**
Results "Subtelomere similarity mirrors physical proximity", mouse paragraph (satellite fraction from Dfam 4.0, satellite-masked call and contact tests, stage comparison removed, Pore-C sentence).
Methods "Mouse pipeline", satellite annotation, masking and regression check (scripts/mouse/satmask/), stage contrasts removed.
Abstract (mouse sentence).
Fig. 3C legend (the per-stage values are not compared).
Discussion, model paragraph (mouse shared sequence is satellite, somatic human maps).
Methods "Mouse pipeline", list of centromere-side ends.

### Major point 7

> 7. We agree nominal p-values would be inappropriate given that the same subtelomere recurs in many pairs, but the remedy is a null preserving that dependency: a permutation shuffling PHR labels while holding distance-to-telomere and arm identity, with bootstrap intervals from resampling chromosome ends.
> Fig. 4C needs an explicit test, since "strongest at the zygotene bouquet" appears in the abstract but rests on the ordering of four point estimates.
> The arm-type assortativity (71% versus 49%) is untested and largely built in of 58 within-community pairs, the acrocentric short arms give 10 p–p and C6 six q-arms 15 q–q by construction (~43%), and C6 is itself unstable under resampling.
> Please recompute excluding the acrocentric, pseudoautosomal and C6 communities under a null conditioning on community size.
> Relatedly, "PHR sharing is therefore constrained by chromosome-arm context" (page 4) asserts causality, but a neutral statement about variation explained would be better.

**Response.**
We made all four changes.

*A dependency-preserving null for the mouse stages.*
We keep pair resolution (1,135 inter-chromosomal PHR pairs) and handle the dependence in the inference.
We estimate the correlation as the slope of a regression of rank-standardized contact on rank-standardized similarity, with two-way cluster-robust variance over the two arms of each pair (27 arms, 344 arm pairs).
The permutation null shuffles the similarity of each PHR pair only among PHR pairs of the same arm pair (10,000 permutations), so arm identity, distance to the telomere, the number of pairs per arm pair and every contact value stay fixed.
We also bootstrap over the 27 chromosome ends (10,000 replicates).
The Spearman ρ is 0.42, 0.61, 0.58 and 0.25 at leptotene, zygotene, pachytene and diplotene, with 95% intervals of 0.37-0.47, 0.57-0.66, 0.53-0.62 and 0.19-0.30, and p = 10^-4 at the first three stages and 1.5 × 10^-3 at diplotene.

*The same treatment of the human per-pair correlations.*
We now give each human per-pair Spearman ρ an interval from a bootstrap over chromosome ends, with the same arm resampling and 10,000 replicates: HG002 Pore-C 0.376 (95% interval 0.25-0.50, 2,830 pairs), HG002 Hi-C 0.618 (0.46-0.76), CHM13 Hi-C 0.738 (0.59-0.85, 688 pairs) and HG002 CiFi 0.198 (0.10-0.30), all above zero.
The two-way cluster-robust slope gives narrower intervals (for HG002 Pore-C 0.34-0.41), so we report the bootstrap.
The within-arm-pair permutation does not apply to a single human genome, because an arm pair holds at most four PHR pairs (the two haplotypes of each end) and one in CHM13, so the permutation leaves almost all similarity in place (null mean 0.370 against the observed 0.376 in HG002 Pore-C).
The variation in similarity is between arm pairs, and the arm-level Mantel test, which permutes whole arms, is the test of that association.

*An explicit test for Fig. 3C.*
A paired test of the stage contrasts with clustered variance and a bootstrap over the 27 chromosome ends does not separate zygotene from pachytene, and because the shared mouse sequence is mostly satellite (major point 6) we no longer compare stages in the paper, and the Fig. 3C legend says so.

*Arm-type assortativity.*
We now test it with arm type permuted across arms and community sizes fixed (20,000 permutations).
Across all communities, 38 of 52 within-community pairs (73%) join two arms of the same type, against 400 of 820 (49%) among all pairs of the 41 PHR-bearing arms (p = 0.003).
Without C7, C6 and the two pseudoautosomal communities, 11 of 25 within-community pairs (44%) join arms of the same type, against 157 of 325 (48%) among all pairs of the remaining 26 arms (p = 0.71).
The referee is right that the excess comes from these communities, and the other communities show no arm-type excess.

*Stability of C6.*
We agree that C6 is softly bounded, and we write so in Results and Methods, where we report that the exact six-arm grouping is unstable under bootstrap resampling of the PHRs.
In an alignment-free check that replaces the graph distance by a k-mer (mash) distance, Leiden gives 16 arm-level communities against our 15 (adjusted Rand index 0.81), and the differences fall in C6, the 2q/20p pair and the placement of 4p.
In Methods we now report community stability across 1,000 Leiden seeds on the final set. We now report the partition that comes out most often, in 754 seeds, in which 3q, 11p, 15q and 19p form C3 and 7p, 9q and 16q form C8. The second partition, in 213 seeds (mean silhouette 0.336 against 0.351), joins these seven arms except 15q in one community, and all other communities are identical. We state in Methods that community assignment summarises the strongest relationships between arms and that the boundary between C3 and C8 is not fixed by the data.

*The causal sentence.*
We removed "PHR sharing is therefore constrained by chromosome-arm context".
The Results now report the counts and the permutation p-values above without a causal statement.

**Changes.**
Abstract (mouse sentence).
Results "Community structure of subtelomeric sharing", last paragraph (arm-type test).
Results "Subtelomere similarity mirrors physical proximity", first paragraph (human intervals) and mouse paragraph.
Fig. 3C legend.
Methods "Hi-C, Pore-C and CiFi pipeline" (bootstrap over chromosome ends), "Mouse pipeline" and "Pangenome graph, similarity and community detection" (arm-type permutation).
Methods "Hierarchical clustering and resampling controls" (C6).

### Major point 8

> 8. The 500 kb flank right-censors the length distribution, so the 500 kb maximum in Fig. 1B is by construction, "walking inward until inter-chromosomal similarity disappears" (page 3) does not hold for saturated ends, and 3.51 Mb is a lower bound.
> Please re-extract with 2–5 Mb flanks for saturated ends, state the censored fraction and justify the parameters.
> As the definition propagates downstream, we regard this as the most important correction.
> Sensitivity is also unestimated as seven arms are reported PHR-free, and we would want per-arm detection power plus benchmarking against the Ambrosini duplicon annotation and the recovered fractions of PAR1, PAR2, 4q/10q and 10p/18p, the PAR1 tract in the pedigree scan is 138 kb against a true PAR1 of ~2.7 Mb.
> Finally, we found no repeat masking beyond trimming the terminal telomeric repeat.
> TAR1, subterminal satellite, interstitial telomeric sequence and shared TE families are near-identical between ends independently of exchange, and with 465 haplotypes five alignments from one other chromosome is a low bar.
> Please report how many PHRs and communities survive repeat-masked calling.

**Response.**
We agree that the PHR definition propagates downstream, and we revisited it in four ways.

*A final flank set.*
While we checked the flanks for this point, we found 33 chromosome ends with an assembly error near the telomere, and we excluded them (Methods, Exclusions and flank extraction).
They fall in four groups, an internal telomere and TAR1 next to an N run (23 ends), an N run that no read crosses (4), a short outer piece ending in telomeric repeat (3), and scaffolding chimeras, including the NA18982 18q flank that the submitted version already excluded (3).
In 30 of them no ONT read crosses the join, 0 to 445 kb from the terminal telomere, whereas 10 to 22 ONT reads cross the N runs of 8 control ends whose joins are correct.
The release labels 26 of the 33 as telomere-to-telomere scaffolds and none as gapless telomere-to-telomere contigs.
We also found that the default wfmash minimizer frequency filter dropped the DXYS20 minisatellite array on Xp, so that no mapping started there.
When we reran wfmash with `-F 0.01` on the 419 X and Y p-arm targets, Xp PHRs shorter than 50 kb went from 22 to 1, and only Xp and Yp PHRs changed.
Response Figure 1 shows one Xp flank, HG03139#2, where the array spans 18 to 80 kb from the telomere: with the default filter 0 to 16 X and Y p flanks align in each 5 kb window from 20 to 65 kb and the PHR stops at 20 kb, against 215 to 317 flanks and a PHR of 500 kb with `-F 0.01` (response/figures/Response_Fig1_xp_filter.pdf). Across the 419 targets 26 PHRs change, 25 longer and 1 shorter (65 to 60 kb).
We excluded the 33 ends and reran wfmash with `-F 0.01` on all targets, and we redid the PHR call and the analyses downstream of it on this final set of 18,794 flanks and 15,641 PHRs.

*Right-censoring and 5 Mb flanks.*
We repeated the alignment and the PHR call on 5 Mb flanks with the same caller and parameters, on the final set of 18,794 flanks.
Of the 1,110 PHRs that reached 500 kb (of 15,641), 718 are on the acrocentric short arms (median 3.56 to 5.0 Mb per arm, 480 reach the end of the flank) and 388 on Xp and Yp (median 2.44 Mb, the PAR1 boundary).
The other four end between 500 and 615 kb.
Within 500 kb the PHR length is identical in 96.6% of flanks (18,161 of 18,794), the 41 arms with PHRs do not change, and outside the acrocentric short arms and Xp/Yp the median stays at 100 kb.
The 101 Yq PHRs grow from 330-335 kb (PAR2) to 425-440 kb, because the satellite next to PAR2 (beta satellite, HSat3 and a composite satellite in the CHM13 annotation) matches sequence that the acrocentric short arms carry 2-5 Mb from their telomere, outside their 500 kb flanks, so all 2,012 added 5 kb windows are shared with acrocentric short arms and none with chrX.
The censoring is therefore confined to the two compartments that we already treat separately, and the 500 kb flank does not change the result elsewhere.
The 3.51 Mb total excludes the acrocentric short arms and the pseudoautosomal regions, and the longest of the 31 CHM13 PHRs that make it up is 295 kb, so the flank does not censor it.
We relabelled the last length column of Fig. 1B as 500+, and its legend now states that PHRs in that column reach the edge of the 500 kb flank, so their length is a lower bound. We added the 5 Mb result as a sentence after the PHR length distribution and in Methods.
We restricted "walking inward from each telomere until inter-chromosomal similarity disappears" to the 14,531 of 15,641 PHRs that end inside the flank, and we give the 1,110 that reach its edge, 718 on the acrocentric short arms, 388 on Xp and Yp and 4 on other ends, as lower bounds.

*Parameters and their sensitivity.*
Stopping after one, two or three failed windows instead of four gives 15,600, 15,638 and 15,641 PHRs, and limiting the inward scan to 25 to 400 kb gives 15,641, all on the same 41 arms.
The 95% identity, the five-alignment minimum and the 5 kb window are fixed in the stored alignment index, and we did not vary them.
We therefore also repeated the PHR call without alignments, which uses none of these parameters.
We sketched every 5 kb window of every flank with mash and counted another flank as sharing the window when one of its windows lay within a mash distance of 0.05, with the same window and stopping rules.
Of the 18,794 flanks, both calls find a PHR in 15,641, the k-mer call alone in 413 and the alignment call alone in none.
The k-mer PHRs lie on the same 41 arms, plus 5 to 10 kb next to the telomere on 371 chr8q flanks, whose telomeric windows match flanks of chr9, chr16 and chr3, and 10 kb on one chr5p flank.
In a mash screen of the 18,794 flanks against each CHM13 chromosome, chr3p ranks last of 48 arms in sharing with another chromosome, chr14q, chr11q, chr2p, chr18q and chr5p rank 41 to 47, and chr8q ranks 31.
We compared the PHRs with the Ambrosini duplicon annotation (Additional data file 3 of Ambrosini et al. 2007, 1,151 modules and 2,045 aligned duplicons, BLAST at 90% identity or more on repeat-masked 500 kb subtelomere assemblies).
For each of the 40 ends that the annotation covers outside the pseudoautosomal regions, we measured the sequence that has a duplicon on another subtelomere and the extent of that sequence from the telomere.
At 95% identity, the identity of our call, 30 ends carry both shared duplicons (3 kb or more) and PHRs, 6 carry neither (2p, 3p, 5p, 8q, 11q and 14q, all PHR-free in our call), no end carries shared duplicons without PHRs, and 4 carry PHRs without shared duplicons (7q, 12q, 13q and 20p).
Across the 40 ends, the extent of the shared duplicons from the telomere correlates with our median PHR length (Spearman ρ = 0.82).
Of the four PHR-only ends, Ambrosini et al. report an unsequenced gap next to the telomere of 20p, with a subtelomeric repeat region that hybridization shows to be extensive and to contain large duplicons, and on 7q, 12q and 13q the PHRs that transposable-element masking removes (423 of 445, 449 of 449 and 446 of 449) are 61 to 71% transposable elements (medians), which their repeat-masked search does not align.
At their own 90% threshold, 2p and 5p also carry 36 and 49 kb of shared duplicons, which fall below 95% identity except for 1.7 kb on 5p.
We measured per-arm detection power by spiking shared sequence into the flanks and repeating the alignment and the call with the paper's parameters.
In every haplotype of each of the seven PHR-free arms we replaced the L bp next to the telomere with the L bp next to the 16q telomere of the same haplotype (sequence that 16q shares with other ends), carrying exactly the substitutions that give identity D to the donor, for L = 5, 20 and 50 kb and D = 95, 97 and 99%, and called 40 haplotypes per arm and condition.
As controls we placed the same inserts right after the natural PHR of 4p, 12p and 17p.
At 99% identity the call finds the insert in 39 or 40 of 40 haplotypes on every PHR-free arm already at 5 kb, and in 40 of 40 at 20 and 50 kb; at 97% in 36 to 39 of 40 at 5 kb and 40 of 40 at 20 and 50 kb; at 95%, the call's identity threshold, in 1 to 11 of 40 at 5 kb and 37 to 40 of 40 at 20 and 50 kb.
The controls behave the same way: at 97 and 99% the 4p and 12p PHRs extend over 20 and 50 kb inserts in 40 of 40 haplotypes.
On 17p the PHR extends in at most 35 of 40, because in the other 5 haplotypes the call from the 40 spiked flanks alone truncates the natural PHR (from 50 to 80 kb to 5 to 25 kb in the same call on the unmodified flanks), so the insert lies out of reach.
The spiked calls use the alignments of the 40 spiked flanks only, without the records in which these flanks are queries of other ends, so they are a lower bound of the full call.
The seven arms without PHRs therefore do not lack sharing for want of power: on each of them the call would detect sharing of 20 kb or more at 97% identity, and of 5 kb or more at 99%.

*Recovered fractions of the known systems.*
At 5 Mb the Xp and Yp PHRs end at a median of 2.44 Mb, the PAR1 boundary, so the call recovers PAR1 once the flank is long enough.
We measured the recovered fractions in CHM13, where the truth is annotated, as the share of the truth inside the 500 kb flank that the CHM13 PHR covers on the final set.
For PAR2 we used the T2T PAR annotation (chm13v2.0_PAR.bed), and for 4q/10q and 10p/18p the T2T segmental-duplication calls (SEDEF, chm13v2.0_SD.full.bed) on one end whose partner lies in the flank of the other end.
The CHM13 PHR recovers 99.7% of PAR2 (330 of 331 kb inside the flank), 98.2% of the 4q segmental duplications shared with 10q (180 of 183 kb), 99.4% of the 10q duplications shared with 4q (180 of 181 kb), 100% of the 18p duplications shared with 10p (241 of 241 kb) and 88.6% of the 10p duplications shared with 18p (70 of 79 kb).
Restricting the duplications to 95% identity or more changes only 4q, to 99.2%.
Across all haplotypes the Xq and Yq PHRs have a median length of 330 kb (329 of 329 Xq flanks and 101 of 101 Yq flanks carry a PHR), against 333.7 kb for PAR2 on CHM13 chrX.
The 138 kb PAR1 tract of the pedigree scan measures something else.
We call a pedigree run only where the transmitted haplotype is closer to a non-homologous parental sequence than to the homologous one.
In PAR1 the runs therefore mark where the paternal X of PAN027 (mother) matches the Yp of PAN011 (grandfather) better than his Xp, not the extent of PAR1.

*Repeat masking and the five-alignment rule.*
The referee reads the rule correctly.
As coded, a window passes with at least five alignments from each of at least two chromosomes, and the flank's own chromosome may count but is not required, so five alignments from one other chromosome plus the own chromosome can pass a window.
We corrected the Methods and Results to state the rule as coded.
Requiring 3, 6 or 15 chromosomes per window instead of 2 leaves 40, 38 and 37 arms (14,343, 13,372 and 10,010 PHRs).
We characterize the terminal sequence in a new Results section, where we show that the first 2 kb inside the telomere is the CpG-island TERRA promoter, a copy-variable repeat family shared between ends.
We repeated the call with repeats masked after the alignment, using the RepeatMasker annotation of each assembly: only alignments that keep 3 kb of unmasked sequence count, and windows with less than 3 kb of unmasked sequence are skipped, so the scan walks through repeat-dense stretches.
Masking satellites (including TAR1) and interstitial telomeric repeats gives 15,620 PHRs (15,641 unmasked) on the same 41 arms, with a median length of 100 kb (105 kb unmasked).
Masking transposable elements as well gives 13,946 PHRs on 40 arms, with a median length of 115 kb, and the median PHR keeps 95.8% of its unmasked length.
Of the 1,696 PHRs lost, 1,628 lie on four ends, 12q (449, all of its PHRs), 13q (446), 7q (423) and 1q (310). Transposable elements cover a median of 61 to 74% of these PHRs (49% of the PHRs that remain), 1,270 of the 1,696 lost PHRs keep no 5 kb window with 3 kb of unmasked sequence, and the other 426 keep a median of one such window, which does not pass. On these ends the masked call therefore has almost nothing left to test.
With mash distances, the arm-level communities of the masked PHRs agree with the 15 communities of the paper as well as those of the unmasked PHRs do: the adjusted Rand index is 0.81 unmasked, 0.81 with satellites and interstitial telomeric repeats masked and 0.79 with transposable elements also masked (40 arms, 12q has no PHR left), and the arm-level distances correlate with those of the paper at Spearman 0.89, 0.87 and 0.91.
We rebuilt the pggb graph and the communities on both masked PHR sets. With satellites and interstitial telomeric repeats masked, UPGMA gives the same 14 clusters, and arm-level Leiden gives our 15 communities exactly (adjusted Rand index 1.00). With transposable elements also masked, Leiden gives 17 communities on 40 arms (adjusted Rand index 0.84): C1, C3, C7, C8, C11, C12, C14, C15 and the single-arm communities of 16p, 17p and 4p are unchanged, 13q joins 10p and 18p, 17q separates from the other C6 arms, 9p separates from C5, and 7q stands alone because 12q has no PHR left.

**Changes.**
Results "A whole-genome survey reveals subtelomeric sharing", second paragraph (PHR rule as coded, 5 Mb sentence).
Methods "Alignment, implicit pangenome graph and PHR detection" (identity 97% and 99%, 3 and 10 alignments, repeat-masked calls and their graph communities, recovered fractions of PAR2, 4q/10q and 10p/18p, comparison with the Ambrosini duplicon annotation, per-arm detection power).
Fig. 1B legend (saturation at 500 kb).
Methods "Exclusions and flank extraction" (final flank set, 18,794 flanks).
Methods "Alignment, implicit pangenome graph and PHR detection" (rule as coded, failed windows bridged inside a PHR, stopping-rule, scan-length and chromosome-count sensitivity).
New Methods section "Alignment-free check of PHR calling".
New Results section "The exchange junction is a copy-variable TERRA promoter".

### Major point 9

> 9. Of 402 gene copies with midpoints in CHM13 PHRs, 215 are unannotated and excluded, leaving K = 187 across 31,235 term combinations, so over half the PHR gene content is invisible.
> The rest are near-identical members of a few amplified families, so one family drives a term.
> Thus, the 25-fold "spermatid development" enrichment rests on 19 copies of a single SEPTIN14-associated duplicon.
> The whole genome is also the wrong comparator, since segmental duplications are generally enriched for particular families.
> Please repeat against identity- and length-matched non-subtelomeric duplications and with copies collapsed to families, reporting how many of the 209 terms survive.
> Otherwise, the abstract should follow the discussion, which describes this more accurately as annotation burden across physical copies.

**Response.**
The referee's arithmetic is correct and we made all three changes.
We report the counts on the final PHR set, whose CHM13 PHR on 8p grows from 10 to 30 kb and on 17p from 15 to 45 kb and takes in two more annotated copies (RPL23AP53 on 8p and SCGB1C2 on 17p), so 402, 187 and 209 become 404, 189 and 211.
Of the 404 gene copies whose midpoints fall in a PHR, 215 carry no GO or Reactome term and cannot enter the test, and over half of these are uncharacterised `LOC` loci.
The 189 annotated copies derive from only 40 gene families, and eight families contribute 143 of them.
124 of the 211 enriched terms draw every one of their copies from a single family.
The 19 SEPTIN14-associated copies behind the 25-fold spermatid development term lie at 9 loci on 10 chromosomes, so they are one family, as the referee says.

*Copies collapsed to families.*
When we remove each term's largest contributing family, none of the 211 terms stays significant.

*Matched non-subtelomeric duplications as target.*
We repeated the test, with the same fixed hypotheses, universe and thresholds, on 155 CHM13 segmental-duplication loci away from chromosome ends (84 interstitial, 71 pericentromeric, 25.4 Mb), the same set as the CHM13 contact control of major point 5.
These control duplications carry 404 annotated copies from 146 families and support 288 terms, and only 21 of the 211 PHR terms are among them, 19 of the 21 through SEPTIN14 copies.
SEPTIN14 copies in the control duplications carry spermatid development too (fold 4.5, within-family q = 0.023, not significant after the global Holm correction), so this signal reflects the SEPTIN14 family more than its position at chromosome ends.
The DUX4 terms are absent from the control duplications, which hold one DUX4 copy.
As a check, the 53 segmental-duplication loci that overlap PHRs, run as a target in the same way, recover 210 of the 211 PHR terms among their 212.

*The abstract.*
The abstract now says that copy-number enrichment is concentrated in a few amplified gene families, and the Results end the enrichment paragraph with "The analysis therefore describes the abundance of a small number of amplified duplicon families, not a functional repertoire of the compartment".

**Changes.**
Abstract.
Results "Functional enrichment within subtelomeric PHRs", rewritten.
Methods "Copy-number-aware gene ontology enrichment", new paragraph on the duplication control.
Extended Data Fig. 2.

### Major point 10

> 10. Subtelomeric heterologous recombination is described well beyond humans, in great apes, yeast, Phaseolus and Plasmodium, where rapid subtelomeric diversification of VAR genes is thought to underpin immune evasion.
> The paper would be stronger for placing its compartment in that comparative frame rather than treating it as a human peculiarity with a mouse companion.
> Aqil et al. (2026, GBE) find across 117 vertebrate genomes that the general bias toward tandem duplication reverses toward interspersed duplication specifically in avian and mammalian subtelomeres, implying this compartment may be more pervasive still in other clades.

**Response.**
We agree and added a Discussion paragraph with this comparative frame.
In chimpanzee and gorilla, subterminal caps of a 32-bp satellite interspersed with hyperexpanded segmental duplications sit at 42 and 80 of 96 chromosome tips (Ventura et al. 2012), and complete ape assemblies resolve them as multi-megabase structures that evolved independently in each species (Yoo et al. 2025).
In chimpanzee spermatocytes, non-homologous chromosome termini remain associated after the bouquet stage in 32% of pachytene cells (Hirai et al. 2019).
In common bean, related units of the subtelomeric khipu satellite are spread across many non-homologous ends (Richard et al. 2013), and a subtelomeric repeat specific to one gene pool reached most terminal knobs within 0.165 million years (Chen et al. 2018).
In yeasts, gene families with subtelomeric members expand faster than other families (Brown et al. 2010).
In Plasmodium falciparum, var genes recombine between subtelomeres of heterologous chromosomes that cluster at the nuclear periphery (Freitas-Junior et al. 2000), and most of this recombination happens during mitosis (Claessens et al. 2014).
Across 117 vertebrate genomes, segmental duplications near the chromosome ends of birds and mammals are biased toward copies on other chromosomes (Aqil et al. 2026).
We describe the human compartment as one instance of this arrangement, resolved across complete haplotypes from a population.

**Changes.**
Discussion, new paragraph "Exchange between non-homologous chromosome ends is not peculiar to humans", with nine added references.

### Minor point 2

> 2. The manuscript is framed as reference-free, yet Fig. 1A, Fig. 3, the GO enrichment and Fig. ED2 are anchored on CHM13 alone; please say which analyses are pangenome-wide and which are reference-free.

**Response.**
We added a scope statement at the end of the Introduction.
PHR calling, the sequence communities, population structure and the tests of homogenization compare the 465 assemblies with one another, without a reference.
CHM13 is the coordinate system of the genome-wide survey (Fig. 1A) and of the browser views (Extended Data Fig. 8), and its gene annotation is the substrate of the gene-copy enrichment (Extended Data Fig. 2).
The contact analyses use the assembly of the genome whose contacts we measured.

**Changes.**
Introduction, last paragraph.

### Minor point 4

> 4. Fig. 1A and 1B disagree: chr3p and chr8q appear PHR-free in 1B while 1A shows high-partner-count signal at those ends.
> We assume these are telomeric or subtelomeric repeats rather than PHRs, but the reader would be better served if the panels agreed, or if called PHRs had their own track in 1A.

**Response.**
The signal at chr3p and chr8q in the submitted Fig. 1A came from short sequences, 87 bp to 2.5 kb, reached through transitive alignment hops.
We redrew Fig. 1A keeping only sequences reached over at least 3 kb.
In the new panel none of the seven arms without PHRs (chr2p, chr3p, chr5p, chr8q, chr11q, chr14q, chr18q) shows a partner chromosome in its terminal 500 kb, even at a single haplotype, so the two panels agree.
The legend states the rule of each panel, and the region track of Fig. 1A marks the called PHRs.
The referee's reading of chr8q agrees with our alignment-free call, which finds sharing only in the first 5 to 10 kb of 371 chr8q flanks, in telomeric windows that match chr9, chr16 and chr3.

**Changes.**
Fig. 1A legend.
Fig. 1A redrawn with a 3 kb minimum length and a 10 kb minimum transitive length, legend, and Methods "Genome-wide survey".

### Minor point 5

> 5. Fig. 1A: please distinguish rDNA-driven acrocentric PHRs from the general PHRs that are the paper's subject, restore the omitted centromere tracks for chrY, chr14 and chr21 (chr15 shows a centromere plotted over a PHR) and give the insets a color scale distinct from Fig. 1B, since the two encode different quantities.

**Response.**
We drew the centromeres of all 24 chromosomes from the CHM13 cytoband annotation on their own row, so chrY, chr14 and chr21 have their centromere and no centromere lies over a PHR.
We gave the insets a green scale, distinct from Fig. 1B.
Both changes are in the redrawn panel.
The region track now marks the PHRs of this study and, as a separate class, the acrocentric PHRs on the short arms proximal to the rDNA arrays, from our earlier study.

**Changes.**
Fig. 1A (centromere row, inset colour scale), redrawn.
Fig. 1A region track (PHRs of this study, acrocentric short-arm PHRs as a separate class) and legend.

### Minor point 6

> 6. "Concentrated at chromosome ends" is asserted from Fig. 1A rather than quantified, and prominent interstitial and pericentromeric blocks are visible on chr1, chr9, chr16 and chr20.
> Please give the fraction of high-identity inter-chromosomal windows within ~1 Mb of a telomere against a null accounting for segmental-duplication density.

**Response.**
We quantified it as the referee proposed.
We call a 100 kb window shared when at least one chromosome other than its own is reached by at least 47 haplotypes (10%).
The 1.6% of windows that lie within 1 Mb of a chromosome end (502 of 31,183 measured windows) hold 14.9% of the shared windows (120 of 808).
We permuted the shared label 10,000 times among windows of the same inter-chromosomal segmental-duplication density class, and the expected share at the ends is 7.5% (95% interval 6.2-8.8%), so the observed share is 2.0 times the expected (p = 0.0001).
With density classes of any duplication the expected share is 5.0%.
We also state that most shared windows lie elsewhere, in interstitial and pericentromeric duplications, as the referee saw.

**Changes.**
Results "A whole-genome survey reveals subtelomeric sharing", first paragraph.
Methods "Whole-genome implicit pangenome survey".

### Minor point 7

> 7. Fig. 4A: the zero-contact floor is explained, but the points forming a flat line along the vertical axis are not; please explain their origin.
> Please also label each B/W value with its assay (Fig. 4B gives 0.054 for Pore-C; page 5 gives 0.028 and 0.0013 for Hi-C), explain what determines pair inclusion given the differing n across panels (2,830; 2,413; 2,757; 688), and give the number of non-zero pairs for CiFi, whose ρ = 0.196 is dominated by ties at the floor.
> It is striking that short-read Hi-C yields the strongest correlation despite comparable pair counts.
> We would be happy if the authors could comment on that.

**Response.**
We redrew Fig. 3A and Fig. 3B on the final PHR set and made the following changes.

*Points on the vertical axis.*
These are PHR pairs with Jaccard similarity 0, which share no graph node, 630 of 2,830 pairs in HG002 Pore-C.
We do not filter pairs on similarity, so these pairs stay in the panel, and the legend now says so.

*B/W labelled per assay.*
In the legend and text we will give each B/W value with its assay, genome, resolution and normalization.
The B/W of Fig. 3B is HG002 Pore-C at 20 kb, 0.054 in the submitted figure and 0.052 on the final PHR set.
The 0.0284 and 0.0012 of the Results are HG002 Hi-C at 20 kb for PHR windows and flanks, and at 50 kb the values are 0.0263 and 0.0020.
In CHM13 Hi-C at 50 kb they are 0.0671 and 0.0529.
All B/W values, Hi-C and Pore-C alike, come from the same arm-level matrices: ICE-balanced contacts between the PHR regions of two arms on different chromosomes, divided by the summed length of the regions and scaled to the largest value.
The submitted text called this an observed/expected normalization, which was wrong, and we corrected the Results, the Fig. 3B legend and the Methods.

*Pair inclusion.*
Each point is one unordered pair of the PHR sequences of one genome, because a contact map holds only its own sample.
In HG002 the 77 PHR sequences on 41 arms give 2,926 pairs, and removing the 96 pairs on the same chromosome leaves the 2,830 pairs of Fig. 3A.
The other panels differ for three reasons.
HG002 Hi-C now has all 2,830 pairs (the submitted table had 2,413, because the earlier run of the per-pair script dropped 417 pairs that have valid bins in the balanced matrix, and rerunning the same script on the same matrix keeps them), CiFi (2,757) lacks one PHR sequence of chr13p, and CHM13 Hi-C (688) comes from a different genome with 38 PHR sequences.
We put this rule in the legends of Fig. 3A and Extended Data Fig. 1.

*Non-zero CiFi pairs.*
At 50 kb, 2,468 of the 2,757 CiFi pairs have zero contact, which leaves 289 non-zero pairs.
At 20 kb, the resolution of Extended Data Fig. 1, 264 of the 2,757 pairs have non-zero contact, and the legend gives this number.

*Hi-C against Pore-C.*
We think that read placement explains most of the difference.
Our Hi-C matrices keep multi-mapping reads and place them at random among equally good positions, whereas our Pore-C matrices keep only uniquely mapped monomers.
In the simulation the misplaced Hi-C reads follow sequence similarity (ρ = 0.775), and placement errors alone give an arm-level Mantel ρ of 0.746 to 0.811 in Hi-C against 0.660 in Pore-C.
In the simple Mantel test HG002 Hi-C exceeds HG002 Pore-C (0.655 against 0.485), a difference of 0.170.
After we subtract the expected errors, the arm-level Mantel ρ at 50 kb is 0.490 in HG002 Hi-C and 0.477 in Pore-C, a difference of 0.013, so the correction removes 92% of the gap.
We added this comment to the Results.

**Changes.**
Fig. 3A and Fig. 3B redrawn on the final PHR set, Fig. 3A, Fig. 3B and Extended Data Fig. 1 legends.
Methods "Hi-C, Pore-C and CiFi pipeline", paragraph on pair formation.
Results "Subtelomere similarity mirrors physical proximity", paragraph on placement errors (Hi-C against Pore-C).

### Minor point 8

> 8. Pedigree text and figures: the PAR1 tract is 138 kb on page 6 but 92 kb in Fig. 5C, and chr5q/chr1p is 28 kb in Fig. 5C but a different length in Fig. 5E.
> The argument that the crossover map shows no chr3 crossover does not hold, since a SNP-based map has little power inside high-identity duplications.
> "The strongest non-acrocentric signal occurred in the paternal comparison" rests on n=3 and should be framed as consistent with expectation, not as evidence.
> The chr21p/chr4p run has a pericentromeric chr4 partner, exactly what a satellite-driven artefact would look like.
> Perhaps they could discuss its implication for the scan's false-positive rate.

**Response.**
- PAR1, 138 kb in the text against 92 kb in the figure.
  PAR1 gives two runs, 92 kb (chrX 10,000-102,000) and 46 kb (chrX 106,000-152,000).
  The 138 kb is their sum, and the text, the Extended Data Fig. 6 legend and the run table now agree.
- PAR1 against its ~2.7 Mb (major point 8).
  We call a run only where the transmitted haplotype is closer to a non-homologous parental sequence than to the homologous one.
  In PAR1 the runs therefore mark where the paternal X of PAN027 (mother) matches the Yp of PAN011 (grandfather) better than his Xp, not the extent of PAR1.
- The chr5q/chr1p lengths.
  We withdrew the candidate and removed the panels that showed it.
- The crossover-map argument and "the strongest non-acrocentric signal occurred in the paternal comparison".
  We removed both.
- The chr21p/chr4p run with a pericentromeric partner.
  It disappeared with the old scan.
  The corrected scan has one run of the same kind, 10 kb from the chr1q pericentromeric region at 131 Mb to chr22p.
  We report it as an interior run, not as an exchange between chromosome ends.
  It is the satellite-type call the referee anticipated, 1 of the 51 runs and 10 kb of 1,044 kb.
  The scan on the first-round assemblies had three more such runs (18 kb from the chr3 centromere region to chr21p, 10 kb from chr15p and 10 kb from chr14p to a chr3 centromere region), and they are absent on the assemblies corrected with all reads.
  The permuted parent-child pairs (major point 2) give the false-positive estimate of the scan.

**Changes.**
Results "Direct test for exchange between non-homologous ends".
Extended Data Fig. 6 legend.
Methods "Pedigree direct-alignment windows" (pedigree runs and Leiden communities).

### Minor point 11

> 11. The 232 individuals span five HPRC superpopulations, yet no population-stratified analysis was performed.
> Given the "population-scale" framing, and that subtelomeric duplicon copy number varies between populations, even a descriptive summary of PHR length and community membership by superpopulation would strengthen the claim.

**Response.**
We added a population-stratified analysis and a descriptive summary.
The referee's premise is supported: duplications are more often stratified between human populations than deletions (Sudmant et al. 2015, Science 349:aab3761), so we tested whether subtelomeric sharing differs between superpopulations more than the rest of the genome does.
Hudson F_ST between AFR and each non-African superpopulation, computed on the community-restricted arms, is 0.10 to 0.13 (block-jackknife 95% CI -0.03 to +0.28 across five arm/community blocks), against genome-wide values of 0.11 to 0.15 that we computed with the same estimator from 35.4 million biallelic autosomal SNVs of the same 231 individuals in the HPRC v2 Minigraph-Cactus VCF (ratios 0.90 to 1.15; every AFR interval includes the genome-wide value).
Within non-Africa the subtelomeric values are -0.004 to +0.04, against 0.03 to 0.10 genome-wide, and no pair is more differentiated than the genome (AMR-EAS and EAS-SAS are less differentiated).
Both sides use the same 231 individuals: HG00272 is not in the HPRC v2 graph, so we excluded it and CHM13 from the subtelomeric analysis at input.
Subtelomeric sharing therefore carries the continental structure expected for these populations, without a subtelomere-specific signature.
Across the five blocks the AFR-versus-non-African values span +0.03 to +0.23, with a weak trend towards more differentiation on arms more distant from the rest of their community (r = +0.86 between block-mean within-community Jaccard distance and F_ST, five blocks, P = 0.06), which we do not interpret on five blocks. The two PAR1 blocks (Xp and Yp) do not enter the test, because Xp and Yp carry the same sequence and the cross-arm label cannot separate them.
In the descriptive summary of the final PHR set, all five superpopulations carry PHRs on the same 41 arms, with the same median PHR length of 105 kb and 82.9 to 83.5% of flanks carrying a PHR (Supplementary Table 2).
Each community holds the same share of the PHRs of every superpopulation, within 1.2 percentage points (largest range in C7, the acrocentric short arms, 4.4% of AMR PHRs to 5.6% of EUR PHRs; Supplementary Table 3).

**Changes.**
New Results section "Communities carry ordinary continental population structure".
Methods "Population differentiation" (genome-wide baseline computed on the same 231 individuals, scripts/popgen/genomewide_fst_hprcv2.py) and label sources cited (1000 Genomes Project Consortium 2015; Lewis et al. 2022).
Results, same section: one sentence with these descriptives, citing Supplementary Table 2 (descriptives per superpopulation) and Supplementary Table 3 (community shares per superpopulation).

### Minor point 12

> 12. The 4q/10q community would benefit from being related to the recent complete characterization of D4Z4 (Xiao et al. 2026 Genome Research), and arm-specific behaviour of ends could be connected to telomere length being chromosome-end-specific and conserved across individuals (Karimian et al. 2024 Science).

**Response.**
*Xiao et al. 2026.*
Gene annotation transferred to each assembly places a median of 25 DUX4/DUX4L copies on 4q (range 2 to 82, 354 haplotypes) and 20 on 10q (range 1 to 77, 351 haplotypes), in line with D4Z4 array sizes on complete chromosome 4 assemblies.
For 21 arrays in seven individuals whose complete arrays Xiao et al. also counted on spanning nanopore reads, the two counts agree within one unit in 17.
The read-level analysis of Xiao et al. further resolves the 4qA, 4qB, 10qA and 10qB haplotypes and in-cis duplications of the distal subtelomere on both arms, which we cite.

*Karimian et al. 2024.*
The telomere tracts assembled next to our 18,794 windows reproduce the shortest ends of that study, with 12p and 17p ranking first and fourth of 39 ends without the acrocentric short arms and the sex chromosomes, but not its longest, with 4q, 12q and 3p ranking 23rd to 32nd.
Our telomeres come from lymphoblastoid cell lines, whose telomeres lengthen after immortalization, rather than from blood, which may explain the difference.
Median telomere length per end correlates weakly with how homogenized the end is (Spearman ρ = 0.34 over 35 ends, permutation p = 0.04, and ρ = 0.01 when we include the acrocentric short arms and the sex chromosomes).

**Changes.**
Results "Community structure of subtelomeric sharing", C1 paragraph, and Extended Data Fig. 8 legend (DUX4/DUX4L copies per haplotype).
Discussion, telomere-length paragraph.
Methods "Tests of homogenization" (telomere length).

### Minor point 13

> 13. "Unorthodox recombination" in the title is imprecise; "ectopic" or "non-allelic inter-chromosomal" recombination would be accurate, and we would prefer a title that does not assert concerted evolution unless major point 1 is addressed.

**Response.**
We kept the title.
We kept "unorthodox" because the exchange we describe is of two kinds that "ectopic" or "non-allelic" would each cover only in part: recombination between non-homologous ends, and exchange among copies that are alleles and paralogs at once, such as the acrocentric short arms and PAR1, where non-homologous copies are as similar as alleles (Results, Extended Data Table 1).
We now test concerted evolution directly (major point 1, Results "Non-homologous ends are homogenized, most strongly near the telomere", Fig. 4).
The Abstract, Introduction and Discussion now call the exchange between non-homologous ends ectopic.

**Changes.**
Abstract, Introduction and Discussion wording.

### Remarks on code availability

> We checked the code repository and they used Claude code, so it is quite well documented and each step seems to be well explained.
> However, we did not try to run anything ourselves though.

**Response.**
We thank the referee.
We added a README at the repository root with the directory layout and the steps to run the analyses (Referee #5), and we will deposit the release used for the paper in Zenodo with a DOI [TODO].

## Referee #2

> I co-reviewed this manuscript with one of the reviewers who provided the listed reports.

**Response.**
We thank Referee #2 for co-reviewing the manuscript.

### Remarks on code availability

> I checked the code repository on github and it seems to be well documented and detailed, thanks in some part to the LLM assisted era we find ourselves in.
> I did not run anything myself, though I suspect it would be largely clear how things are sequenced and inferences would be reproducible.
> Indeed the code will be useful to the community for adapting definitions of PHR and also generating pangenome graphs of such PHR regions.

**Response.**
We thank the referee.
The repository README now gives the order of the steps, and the Methods give the commit of IMPG used for the PHR call (f773342) and the versions of every tool in the graph construction.

## Referee #3

### General comments

> The dataset and map may be valuable, but the central observations build substantially on prior work.
> Linardopoulou et al. (Nature 2005) established the mosaic structure and exchange-prone nature of human subtelomeres.
> Guarracino et al. (Nature 2023) showed that the five acrocentric short arms form a pseudo-homologous sequence community and provided population-based evidence consistent with ongoing recombination, while noting that recombination was not directly observed.
> The present study extends this framework to additional chromosome ends and adds 3D-genome analyses, but its conceptual advance is not yet clear enough for a Nature paper.
> The authors should either narrow their claims or demonstrate more clearly what fundamental new biological insight distinguishes this work from the existing literature.

**Response.**
We did both, and we answer in detail under major point 1.

### Major point 1

> 1. The authors should clarify what is fundamentally new beyond prior work.
> Linardopoulou et al. (Nature, 2005) established the mosaic, exchange-prone structure of human subtelomeres.
> Guarracino et al. (Nature, 2023) showed that the five acrocentric short arms form a pseudo-homologous sequence community and provided evidence consistent with ongoing recombination, although recombination was not directly observed.
> The present study extends this analysis to additional chromosome ends and adds 3D-genome data, but it does not yet establish a new genome-wide mechanism.
> The authors should distinguish clearly between sequence sharing, evidence for ongoing exchange, and evidence for a causal 3D-genome model.

**Response.**
We agree that the paper must keep sharing, exchange and proximity apart, and we rewrote the opening of the Discussion and the aim at the end of the Introduction to do so.
Earlier work described subtelomeres as mosaics of duplicated segments (Linardopoulou et al. 2005) and showed that the acrocentric short arms form one recombining community (Guarracino et al. 2023).
What is new is that high-identity sharing extends to 41 of 48 arms in 465 assemblies and is organized into communities, that tests of homogenization now show repeated exchange rather than independent duplication (Referee #1, major point 1), that a three-generation pedigree shows no exchange outside PAR1 and the acrocentric short arms, and that ends sharing more sequence are in more frequent contact, which we report as an association and not as a cause.
We removed a sentence that extended a causal loop from the acrocentric short arms to other modules without a test.
The Discussion now states that it remains open whether proximity causes exchange.

**Changes.**
Introduction, last paragraph.
Discussion, first paragraph and the paragraph on what initiates the loop.

### Major point 2

> 2. Figure 1A and the undefined ‘pattern’ (page 3, first paragraph; Fig. 1A).
> The statement that ‘the same pattern recurs at most other chromosome ends’ is not quantitatively supported.
> Figure 1A reports the number of partner chromosomes reached in each 100-kb window, but does not test whether chromosome ends have similar positional profiles.
> Several chromosome ends also look qualitatively different from the acrocentric short arms and pseudoautosomal regions.
> Please define ‘pattern’ more precisely and either test the claim or revise the wording.
> A useful analysis would align chromosome ends by distance from the telomere and compare profiles using cross-correlation or a related measure against a matched null model, such as within-arm permutations or circular shifts.

**Response.**
We defined the pattern and tested it as the referee proposed.
For each chromosome end we took the number of other chromosomes reached by at least 47 haplotypes in each 100 kb window over the 5 Mb next to the telomere, and we correlated it with the mean profile of the acrocentric short arms and the two X pseudoautosomal ends.
For each end the null is the correlation after circularly shifting its own profile by 1 to 49 windows, which keeps its autocorrelation and breaks its alignment to the telomere.
Of the 30 other chromosome ends that share sequence with another chromosome within 5 Mb of the telomere, 28 match the control profile, with sharing highest in the windows next to the telomere and falling inward (p < 0.05), and the two exceptions reach one (6p) and four (3p) partner chromosomes.
The other 9 ends share no sequence above this threshold.
Counting a partner at 1, 5 or 24 haplotypes instead of 47, 31, 30 and 28 of the 39 ends match the profile.
The Results now state the profile and these counts instead of "the same pattern recurs at most other chromosome ends".

**Changes.**
Results "A whole-genome survey reveals subtelomeric sharing", first paragraph.
Methods "Whole-genome implicit pangenome survey".

### Major point 3

> 3. Pages 5–6; Methods pages 17–18.
> This is potentially the manuscript’s most important new analysis, but near-identical PHRs make many contact reads impossible to assign to a specific chromosome end.
> The authors randomly assign such reads and then calculate pair-specific contact correlations, which could create or redistribute apparent contacts.
> Please either restrict pairwise analyses to uniquely mappable or anchored reads, analyze the signal at an aggregate level, or use simulations to validate the approach.
> The analysis should also control for arm type, telomere position, chromosome size, and general chromosome-end contact propensity.
> Because the same chromosome ends occur in many PHR pairs, the statistical analysis should account for this non-independence.

**Response.**
We did all three of the options the referee lists, and added the covariates.

*Simulation, unique reads and aggregate interpretation.*
We simulated reads with no contact between ends and processed them with the same pipelines (Referee #1, major point 4).
Misplaced Hi-C reads follow the sequence similarity of the two PHRs (ρ = 0.775 over 2,830 pairs), and placement errors explain up to 55.8% of the contacts between PHRs in HG002 Hi-C.
After we subtract the upper bound of the expected errors, the arm-level Mantel ρ stays significant in every assay (p < 10^-4), and with uniquely mapped Hi-C reads (MAPQ ≥ 2 on both reads) it is 0.492 in HG002 and 0.503 in CHM13 at 50 kb.
Pore-C and CiFi keep only uniquely mapped monomers in our main matrices.
We now interpret contact at a PHR window as an aggregate over its near-identical copies rather than as reads uniquely assigned to a single PHR.

*Covariates.*
In one partial Mantel test, over the 803 pairs of arms on different chromosomes in each HG002 dataset and 652 in CHM13 Hi-C, we controlled simultaneously for A/B compartment, Alu and L1 content of each end, arm type, median PHR length, chromosome size and each arm's general contact propensity, each entered as the pair sum and the absolute difference.
The correlation falls from 0.748 to 0.685 in CHM13 Hi-C, from 0.655 to 0.617 in HG002 Hi-C, from 0.483 to 0.369 in HG002 Pore-C and from 0.302 to 0.262 in HG002 CiFi, and it stays significant throughout (p < 10^-4).
Contact propensity is the strongest of these covariates (rank correlation with contact +0.27 to +0.52) and the largest single reason the controlled value is lower.
Every PHR starts at the telomere, so telomere position is fixed by design, and median PHR length enters as a covariate.
We also compared PHR pairs with matched non-telomeric segmental duplications, and PHR pairs exceed the controls in Pore-C and CiFi but not in Hi-C (Referee #1, major point 5).

*Non-independence.*
For the arm-level statistics we permute arm labels, rows and columns together (10,000 permutations), which keeps the dependence between pairs that share an end.
We report the pointwise Spearman correlations of Fig. 3A and Extended Data Fig. 1 as descriptive measures without a p-value.
For mouse we use two-way clustered standard errors over both arms and a permutation null within arm pairs (Referee #1, major point 7).

**Changes.**
Results "Subtelomere similarity mirrors physical proximity", rewritten.
New Methods sections "Contact controls: partial Mantel and matched duplications", "Read-level simulation of placement errors", "Depth calibration and subtraction of expected errors" and "Hi-C with uniquely mapped reads".

### Major point 4

> 4. Page 5, second paragraph under “Subtelomere similarity mirrors physical proximity”; Fig. 4B.
> The authors define B/W as between-community contact divided by within-community contact and state that lower values indicate stronger within-community enrichment.
> They report B/W values of 0.0013 for non-PHR flanks and 0.028 for PHR windows, but describe the latter as showing stronger enrichment.
> Under their definition, the lower value indicates stronger enrichment in the flanks; the PHR value is approximately 21-fold higher.
> Figure 4B reports a separate value of 0.054 from the HG002 Pore-C analysis.
> Please clarify the datasets and normalizations used, reconcile these values, and recheck the interpretation.

**Response.**
The referee is right, and the submitted interpretation was wrong.
Under our definition the lower B/W value means stronger within-community enrichment, so the flanks (0.0012) show stronger enrichment than the PHR windows (0.0284) at 20 kb in HG002 Hi-C.
We now report this, together with the arm-level Mantel ρ, which orders the two window types the other way (0.655 for PHR windows against 0.522 for flanks in HG002, 0.655 against 0.525 in CHM13).
We explain the difference between the two statistics in the Results and Methods, and we no longer use the flank comparison to exclude placement errors (Referee #1, major point 4).
The B/W of Fig. 3B (0.054 submitted, 0.052 on the final PHR set) comes from a different assay, HG002 Pore-C at 20 kb, with the same normalization, which we now state in Methods.
We labelled each B/W value with its assay, genome and resolution in the text and legends.

**Changes.**
Results "Subtelomere similarity mirrors physical proximity", first paragraph.
Methods "Hi-C, Pore-C and CiFi pipeline", B/W paragraph.
Fig. 3B legend.

### Major point 5

> 5. Pages 5–6; Methods page 18, first paragraph.
> The human contact maps are from somatic or cultured-cell datasets, whereas the meiotic-stage evidence comes from mouse.
> These data can support an association between subtelomeric sequence communities and contact frequency, but they do not directly establish the proposed mechanism in human meiosis.
> The claim that the effect is strongest at the zygotene bouquet is also descriptive because stage differences were not statistically tested.
> Please either provide a formal stage-comparison analysis or present this conclusion more cautiously.

**Response.**
We did both.
We added a formal stage comparison at pair resolution, and a bootstrap over the 27 chromosome ends does not separate zygotene from pachytene (Referee #1, major point 7).
Because the shared mouse sequence is mostly satellite next to the centromere (Referee #1, major point 6), we removed the stage comparison from the paper, including "strongest at the zygotene bouquet", and we state that completing this analysis will require Pore-C contact maps of mouse meiosis.
We state in Methods that all human contact maps come from somatic cell lines, and in the Discussion that the human maps are somatic rather than meiotic and that the meiotic-stage data come only from mouse.
We present the link between proximity and exchange as an association and leave open whether proximity causes exchange.
In the Discussion we removed "most strongly in meiotic prophase" and the "self-reinforcing" loop, and we now present telomere clustering, ectopic recombination and co-localization as one model consistent with the pattern that our data do not test, adding that our human contact maps are somatic so we cannot place the association in human meiosis.

**Changes.**
Abstract.
Results "Subtelomere similarity mirrors physical proximity", mouse paragraphs.
Discussion, first paragraph, the model paragraph and the last paragraph.
Methods "Hi-C, Pore-C and CiFi pipeline" (cell types) and "Mouse pipeline".

### Major point 6

> 6. Page 3, second paragraph; Methods pages 14–15.
> The conclusion that PHRs occur on 41 of 48 arms may depend on the selected thresholds: 95% identity, at least five alignments from at least two chromosomes, 5-kb windows, a 500-kb flank, and four consecutive failed windows.

**Response.**
We tested each threshold that the stored alignments let us vary, and we repeated the call without alignments.
- Four consecutive failed windows.
  Stopping after one, two or three failed windows gives 15,600, 15,638 and 15,641 PHRs, all on the same 41 arms.
- The 500 kb flank.
  Limiting the inward scan to 25 to 400 kb gives 15,641 PHRs on the same 41 arms, and extending the flank to 5 Mb carries PHRs past 500 kb only on the acrocentric short arms, on Xp and Yp and on four other ends that stop by 615 kb, with the same 41 arms (Referee #1, major point 8).
- At least two chromosomes.
  Requiring 3, 6 or 15 chromosomes per window leaves 40, 38 and 37 arms (14,343, 13,372 and 10,010 PHRs).
- The 95% identity.
  On the 18,794 flanks of the final set, raising the identity to 97% or 99% gives 15,613 and 13,824 PHRs (15,641 at 95%), on 41 and 40 arms.
  The 99% call loses the 445 PHRs of 7q and shortens or removes PHRs on 12q (448 removed), 13q (447) and 17p (325), so these ends share sequence at 95 to 99% identity.
  The alignments hold no record below 95% identity, so we cannot lower it.
- Five alignments per chromosome.
  Requiring 10 alignments instead of 5 gives 15,638 PHRs on the same 41 arms, and requiring 3 gives 15,654, the 13 additional PHRs being 10 kb on 5p, shared with 11p.
- The 5 kb window is fixed in the stored alignment index, and we did not vary it.
  We repeated the call with mash distances on 5 kb windows, without alignments, and both calls find a PHR in 15,641 flanks, the k-mer call alone in 413 and the alignment call alone in none, on the same 41 arms plus 5 to 10 kb next to the telomere on 371 chr8q flanks.

The arm count therefore stays at 41 under every threshold we varied except two, the number of chromosomes required per window (37 to 40 arms) and a 99% identity (40 arms, 7q lost).

**Changes.**
Methods "Alignment, implicit pangenome graph and PHR detection" (sensitivity).
New Methods section "Alignment-free check of PHR calling".

### Major point 7

> 7. Page 3, third paragraph; Methods page 15, second paragraph; Fig. 2B.
> The Jaccard analysis measures overlap in graph nodes across complete PHR sequences and then averages the result at the arm level.
> It captures aggregate sequence similarity, but not whether shared regions occur in the same order or at similar positions along chromosome ends.
> The authors should distinguish ‘shared sequence’ or ‘similarity’ from ‘shared pattern’ unless they add a positional/profile-based analysis.

**Response.**
We now call the Jaccard measure "pangenome similarity" and "shared sequence", and we added two positional analyses.
The first is the positional profile test of Fig. 1A (major point 2).
The second measures order and orientation of the shared modules along the chromosome ends (Extended Data Fig. 3).
Across 757 arm pairs and 9.5 Gbp of inter-arm alignment, 98.6% of matched base pairs lie in the same orientation relative to the telomere, whereas order concordance across shared partners is negligible and does not improve within communities.
Community membership tracks the module repertoire (Jaccard 0.81 within against 0.58 between communities, one-sided Mann-Whitney p = 3 × 10^-8) and the length of the shared blocks (median 13.9 against 9.9 kb), rather than their arrangement.
The referee's distinction therefore holds in the data, and the communities share sequence content in a consistent orientation, not a conserved order.
We replaced "similar subtelomeric PHR profiles" in the Fig. 2B legend by "similar PHR sequence content".

**Changes.**
Discussion, first paragraph (module architecture).
New Extended Data Fig. 3.
Fig. 2B legend wording.

### Major point 8

> 8. Pages 6–7, section ‘Ectopic subtelomeric recombination within a pedigree’; Fig. 5.
> The pedigree analysis identifies only a few candidate exchanges in one pedigree.
> These events are not confirmed by independently resolved breakpoints or an orthogonal assay.
> The authors should consistently call them candidate exchanges and avoid using them as strong evidence for recurrent genome-wide ectopic recombination.

**Response.**
We agree, and the revision goes further.
After the corrections no candidate remains (Referee #1, major point 2).
The section is now a direct test with a negative result ("Direct test for exchange between non-homologous ends"), and it concludes that this pedigree contains no evidence of exchange between non-homologous ends outside the acrocentric short arms and the pseudoautosomal regions.
We no longer use the pedigree as evidence for recurrent genome-wide ectopic recombination.
The evidence for exchange now comes from the population data (Results, "Non-homologous ends are homogenized, most strongly near the telomere").

**Changes.**
Results "Direct test for exchange between non-homologous ends", rewritten.
Abstract.
Extended Data Fig. 6.

### Minor point 1

> 1. Figure 3 (page 11): Please check the left margin and figure bounds at high resolution to ensure that no part of the panel is cropped in the final version.

**Response.**
We checked the panels at high resolution.
The genome browser had cut the track label "SEDEF Segmental Dups" to "EDEF Segmental Dups", and we restored the label.
We found no other cut element.

**Changes.**
Extended Data Fig. 8 panels (submitted Fig. 3).

### Minor point 2

> 2. Define ‘NOR’ at first use for readers outside the immediate field

**Response.**
We spelled out nucleolus organizer regions at its single use.
In the later rewrite of the Discussion we removed the sentence that used the term, so it no longer appears in the manuscript.

**Changes.**
Discussion.

## Referee #4

> I co-reviewed this manuscript with one of the reviewers who provided the listed reports.

**Response.**
We thank Referee #4 for co-reviewing the manuscript.

## Referee #5

### General comments

> The authors of this manuscript leverage near-complete assemblies of human genomes to identify "pseudo-homolog regions," communities of sub-telomeric sequences with extremely high inter-chromosome identity.
> Overall, I believe this study adds a fascinating new wrinkle to our understanding of genome evolution and chromosome structure.
> The manuscript is also clearly written.
> I have a few minor questions and comments, primarily related to data provenance and the impact of thresholds in some of the analyses.

**Response.**
We thank the referee and answer each point below.

### L86-90

> L86-90: In the authors' search for PHRs, they query the "implicit" pangenome graph in non-overlapping windows of 100kbp and identify 15,668 putative PHRs.
> How sensitive is the detected number of candidate PHRs as a function of window size?
> If the authors performed a more granular search (using windows of, say, 50 kbp), would this recover a greater number of candidate PHRs?
> Or would decreasing the window size become computationally intractable?
> This isn't an essential experiment, but it would be helpful to give readers a sense of whether the results are robust to the choice of parameters.

**Response.**
The submitted text did not separate two steps, and we rewrote it.
We use the 100 kb windows only for the genome-wide survey of Fig. 1A.
We call PHRs in a separate, complete all-against-all alignment of the 500 kb telomere-anchored flanks, in 5 kb windows walked inward from each telomere, so the PHR call is already ten times finer than the 50 kb windows the referee suggests.
The stopping rule, the scan length and the number of chromosomes per window change the number of PHRs as follows.
Stopping after one, two or three failed windows gives 15,600, 15,638 and 15,641 PHRs, limiting the scan to 25 to 400 kb gives 15,641, and requiring 3, 6 or 15 chromosomes per window gives 14,343, 13,372 and 10,010 PHRs.
An alignment-free call with the same 5 kb windows finds a PHR in all 15,641 flanks of the alignment call and in 413 more (Referee #3, major point 6).

**Changes.**
Results "A whole-genome survey reveals subtelomeric sharing", second paragraph (5 kb windows, separate all-against-all of the flanks).
Methods "Alignment, implicit pangenome graph and PHR detection".

### L152-154

> L152-154: The authors perform a copy-number aware GO/Reactome enrichment analysis (EA) using the CHM13 assembly.
> While the ability to perform a copy-number-aware EA is an obvious advantage of having a complete, haplotype-resolved genome assembly, I assume the results are influenced by the structure of the particular assembly used.
> To what extent are these GO/Reactome results driven by the specific duplicon/repeat content of the CHM13 assembly?
> For example, across the HPRC, how variable are the copy numbers of the D4Z4/DUX4 repeat arrays?
> If you were to run the GO/Reactome analysis on an individual HPRC assembly with, say, 10 copies of DUX4, would the analysis still return a significant enrichment of zygotic genome activation in PHR communities vs non-PHR communities?
> I understand that the HPRC assemblies are not as complete as the CHM13 assembly, so a per-individual EA may not be possible.
> But could the authors speculate about the potential variability of these EA results if they were to be run on each of the HPRC genomes?

**Response.**
The referee is right that the result depends on the assembly.
Across the HPRC haplotypes, gene annotation transferred to each assembly places a median of 25 DUX4/DUX4L copies on 4q (range 2 to 82, 354 haplotypes) and 20 on 10q (range 1 to 77, 351 haplotypes).
CHM13 carries 34 copies on each of 4q and 10q (33 and 32 inside the PHRs), above both medians.
The zygotic genome activation terms rest on DUX4 copies alone, so their strength follows the array length of the reference, and an assembly with short arrays would carry the same terms on fewer copies.
In CHM13, 65 of the 189 annotated PHR copies carry zygotic genome activation.
We now state this dependence in the Results.
We did not run the enrichment per HPRC assembly, for the reason the referee gives.
We recomputed the exact test of zygotic genome activation with fewer DUX4 copies in the PHR target and changed nothing else.
The term stays significant after the global Holm correction down to 6 copies (fold 29.3, Holm 0.003) and fails at 5 (Holm 0.092).
All 279 haplotypes with both 4q and 10q assembled carry at least 15 DUX4 copies at the two ends together (median 46, maximum 122), so in every one of them the term would remain significant, with a fold enrichment that follows the array length (68.6 at 15 copies, 169.2 at 45, 218.6 for CHM13's 65 PHR copies).
The other families also vary, and the matched-duplication control shows that the enrichment as a whole describes which families are amplified at chromosome ends (Referee #1, major point 9).

**Changes.**
Results "Community structure of subtelomeric sharing", C1 paragraph.
Results "Functional enrichment within subtelomeric PHRs", DUX4 paragraph.

### L189-191

> L189-191: As far as I can tell, the authors do not specify the source of the Hi-C/Pore-C datasets used in the HPRC analyses.
> From what cell type(s) are these data derived?
> The mouse Hi-C data are from spermatocytes, which seems like a very relevant cell type in which to examine chromosome-chromosome contact maps as they relate to meiotic exchanges.
> But it's not clear whether the human Hi-C data also derive from germ cells or germ cell progenitors.
> Perhaps this information is somewhere in the text, but I may have missed it.

**Response.**
We now state the source and cell type of every dataset in the first lines of the Methods section on the contact pipeline.
All human contact maps come from somatic cell lines, none from germ cells.
The HG002 Hi-C, Pore-C and CiFi data come from the lymphoblastoid cell line GM24385 (NA24385), the other HPRC samples from lymphoblastoid cell lines, and CHM13 Hi-C from the CHM13hTERT cell line, derived from a complete hydatidiform mole.
The mouse contact maps come from spermatocytes at successive meiotic stages.
The Data availability section gives the accession of each dataset.
We also state the somatic origin of the human maps as a limitation in the Discussion.

**Changes.**
Methods "Hi-C, Pore-C and CiFi pipeline", first paragraph.
Data availability.
Discussion, last paragraph.

### L193-195

> L193-195: The authors measure Jaccard similarity and contact strength at 2,830 pairs of inter-chromosomal PHRs.
> If the authors identified over 15,000 candidate PHRs, shouldn't there be far more than 2,830 possible pairs?
> Or was this collection of 2,830 pairs filtered in some way (that I may have missed)?

**Response.**
We did not filter on similarity or contact.
The 15,641 PHRs are called across 465 assemblies, whereas a contact map holds only its own sample, so we form pairs within one genome.
In HG002 the 77 PHR sequences on 41 arms give 2,926 pairs, and removing the 96 pairs on the same chromosome leaves the 2,830 pairs of Fig. 3A.
We now state this in Methods.

**Changes.**
Methods "Hi-C, Pore-C and CiFi pipeline", paragraph on pair formation.

### L229-230

> L229-230: In the legend of Figure 5, it's not clear what the dark grey inter-chromosomal exchanges represent.
> Based on the manuscript text, I assume that these represent acrocentric-acrocentric rDNA exchanges.
> As far as I can tell, neither the manuscript text nor the figure legend explicitly describes these exchanges.
> For the sake of clarity, it would be helpful to call them out.

**Response.**
The referee's reading is correct.
The pedigree figure is now Extended Data Fig. 6, and its legend and colour key state that grey ribbons are same-chromosome chains, dark grey ribbons join acrocentric short arms, and the pink ribbon marks PAR1.
The Results give the runs between acrocentric short arms for each transmission (20 runs and 348 kb from PAN011 (grandfather) to PAN027 (mother), 8 runs and 190 kb from PAN010 (grandmother) to PAN027, 20 runs and 358 kb from PAN027 to PAN028 (granddaughter)) and state that this sharing is expected from the rDNA exchange system.

**Changes.**
Extended Data Fig. 6 legend and colour key.
Results "Direct test for exchange between non-homologous ends".

### L348-351

> L348-351. A non-essential comment, but I am curious as to the choice of sampling 11.6% of all possible unordered pairs of HPRC assemblies.
> The authors mention that graph connectivity exceeds 99.99% by sampling only 3.5% of possible pairs — was there a particular reason to sample many more pairs than that?
> Related to a previous comment, I wonder if sampling fewer pairs (and decreasing the size of non-overlapping windows in the implicit graph query) would enable the authors to perform a more granular search for PHRs.

**Response.**
We sampled more than the connectivity threshold so that queries need few transitive hops, not only a connected network.
Because alignment is symmetric, sampling 11.6% of the ordered pairs connects about 22% of the unordered sequence pairs, which exceeds the diameter-two threshold of the random-graph model for 466 sequences (about 16%), so any two sequences are expected to be linked through at most one intermediate.
We added this reasoning to Methods.
The sampled survey serves only Fig. 1A.
The PHR call does not use it, because we call PHRs on a complete all-against-all alignment of the flanks in 5 kb windows (L86-90).

**Changes.**
Methods "Whole-genome implicit pangenome survey".

### Remarks on code availability

> I have not reviewed the authors' code in detail, but it would be helpful to provide a README with a more detailed overview of the repo's directory structure, as well as simple instructions for running the code/notebooks within.

**Response.**
We added a README at the repository root with the directory layout and the steps to run the analyses and rebuild the figures and the manuscript.

**Changes.**
Repository README.

## Editorial requirements

| requirement | status |
|---|---|
| Word count of the main text (excluding abstract, Methods, references) in the covering letter | open, we will cut the main text at the end and give the number [TODO] |
| Data availability and Code availability as two sections | done in the manuscript, the Code availability section still needs the Zenodo DOI |
| Code deposited in a DOI-minting repository and cited | open, Zenodo DOI to be supplied by the authors [TODO] |
| Ethics statement in Methods | open, to be supplied by the authors [TODO] |
| Extended Data as .jpg, .tif or .eps | done, 8 figures as .tif in `submission/fig/ExtendedDataFigures/tif/` |
| At most 10 Extended Data items | 8 figures and 2 tables, 10 items; the 33 excluded ends are described in Methods only, with no figure |
| Source Data, one file per figure | done for Fig. 1, 3, 4 and ED1-ED8 (`submission/source_data/`, one sheet per panel, scripts in `submission/scripts/source_data/`); `Source_Data_Fig2.xlsx` (27.6 MB) goes to the journal and Zenodo but not into git (user 2026-12-11), and `make_source_data_fig2.py` rebuilds it in 75 s |
| Third-party rights table | open [TODO] |
| Reporting Summary and Code and software checklist, updated | open [TODO] |
| Tracked-changes PDF | done, latexdiff 1.4.0 against the submitted version (commit cc7921d), `submission/paper_tracked_changes.pdf` (65 pages, 0 undefined references, rebuilt 2026-12-16); rebuild with `submission/make_tracked_changes.sh` after the last text change |

## Sources of numbers (for checking)

Paths are relative to `/home/guarracino/git/phrs/`.
Line numbers refer to the files as of 2026-12-11.

| number | point | file | quote or line range |
|---|---|---|---|
| 311 changes (first round), 63,393 (v1.3.2), 7,328 from relatives, 63,082 second round | Summary, R1-M2 | submission/paper.tex | Methods "Assembly correction"; release_v1.3.2/README.md "Numbers" and changes/changes.tsv (washu_v131 on moosefs) |
| 33 ends, groups 23/4/3/3, 8 controls | Tags, R1-M8 | user facts 2026-12-03, paper_prep/_brainstorming/wrong_ends/groups.tsv | 33 rows in four error groups, 8 rows "Controls: correct joins, N run crossed by reads" |
| 419 targets, 22 to 1 | R1-M8 | response/notes/mash_vs_alignment_phrs_communities.md | 27 "reran wfmash with `-F 0.01` for the 419 X and Y p-arm targets ... Xp PHRs within 50 kb go from 22 to 1" |
| 18,794 windows | R1-M1, R1-m12 | submission/paper.tex | 441 "the 18,794 telomere-anchored windows" |
| 0.89% vs 0.15% | R1-M1 | submission/paper.tex | 443-444 "median 0.89\%" |
| ratio 1.0, 3.3-3.7, 7-27 | R1-M1 | response/notes/community_freq754_impact.md (freq754 partition) | 2026-12-09 |
| 1.2-2.1 within 16 kb, 6.9 at 200-500 kb | R1-M1 | submission/paper.tex; final33_reruns/report/numbers.final.tsv (moosefs, 2985195, 2026-12-11) | 448 |
| 24 families, 20 sampled haplotypes (9-20 carry copies, 24 for the repeat; Source_Data_ED7.xlsx), seven PAR families | R1-M1 | submission/paper.tex | 454-455 |
| 124 arms control | R1-M1 | submission/paper.tex | 1033 "for all 124 arms tested" |
| GENECONV 2 TUBB8, 1 SEPTIN14, 0 OR4F | R1-M1 | submission/paper.tex | 466-468 |
| 38 kb, 180 bp | R1-M1 | submission/paper.tex | 470-471 |
| 36,637 tracts, 1,681 positions, 97% | R1-M1 | submission/paper.tex; final33_reruns/report/numbers.final.tsv (moosefs, 2985195, 2026-12-11) | 472-474 |
| 6.9%, 5.2%, 3.4%, 0.07%, 12.2% | R1-M1 | final33_reruns/report/numbers.final.tsv (moosefs, 2985195, 2026-12-11), conv.fraction (freq754) | 2026-12-11 |
| 30 tracts, 98.5% | R1-M1 | submission/paper.tex; final33_reruns/report/numbers.final.tsv (moosefs, 2985195, 2026-12-11) | 476 |
| 90%, 10%, 20 copies, two sites | R1-M1 base-level | response/02_letter_draft_v1.md | 73-75 |
| 69,974, 31,998, 561, 1.8% | R1-M1 base-level | final33_reruns/report/numbers.final.tsv (moosefs, 2985195, 2026-12-11), sites.runs | 2026-12-11 |
| 2.9% vs 0.68%, 211, 25 | R1-M1 base-level | final33_reruns/report/numbers.final.tsv (moosefs, 2985195, 2026-12-11), sites.flagger | 2026-12-11 |
| 42 of 48, 26 of 29, 68 of 77, 88%, 79-94% | R1-M1 base-level | response/02_letter_draft_v1.md | 83 |
| 7,184, 456.5 bp, 4 sites | R1-M1 base-level | final33_reruns/report/numbers.final.tsv (moosefs, 2985195, 2026-12-11), sites.flagger events | 2026-12-11 |
| 1,507, 5,619, 58, 4,743 | R1-M1 base-level | final33_reruns/report/numbers.final.tsv (moosefs, 2985195, 2026-12-11), sites.flagger events | 2026-12-11 |
| 30 events | R1-M1 base-level | response/02_letter_draft_v1.md | 89 |
| 7 of 18 | R1-M1 base-level | response/02_letter_draft_v1.md | 92 |
| 63,011 bp, 60,307 bp, 10,434 bp | R1-M2 | submission/paper.tex | Methods "Assembly correction" |
| QV 56.82-60.82, 57.22-60.93, 752,530 to 640,519 | R1-M2 | submission/paper.tex | Methods "Assembly correction"; release_v1.3.2/tables/qv.tsv |
| 2 Mb pieces, 18:18, 2 kb windows | R1-M2 | submission/paper.tex | 1402-1409, 1438 |
| 10 kb, 0.95 runs | R1-M2 | submission/paper.tex | 1459 "runs of at least 10 kb with mean identity at least 0.95" |
| PAR1 138 kb, 20 runs 348 kb | R1-M2, R5-L229 | submission/paper.tex | Results "Direct test"; washu_v131/v132/stats/paper_numbers.tsv |
| 8 runs 190 kb, 20 runs 358 kb | R1-M2, R5-L229 | submission/paper.tex | Results "Direct test"; washu_v131/v132/stats/paper_numbers.tsv |
| 50 of 51, 0.980, 0.897-0.997, 0.906, 0.902-0.941, p = 0.0011; first round 58, 54, 0.931, 0.868 | R1-M2 | submission/paper.tex | Methods "Pedigree runs and Leiden communities"; washu_v131/{v132,p1}/stats/pedigree_runs.summary.tsv |
| ~150 kb, 100% 21-mers, 60 kb | R1-M2 | submission/paper.tex | 539-545 |
| threshold 48, 1.0000, 48 vs 1 sites | R1-M2 | submission/paper.tex | 567 |
| dice 1.0000, 0.9985, 0.9918, no alignment, last 3 Mb | R1-M2 | submission/paper.tex | 1678-1688 |
| 0.15% (graph dice) | R1-M2 | submission/paper.tex | 556 |
| 20 kb tract | R1-M2 | submission/paper.tex | 525 |
| permuted pairs 13 (226 kb), 9 (134 kb), 0; 189 and 198 acrocentric; chr9q 0.9894, chr3q 0.9922 | R1-M2 | washu_v131/v132/perm/<pair>/runs/*.whole_genome_ribbon_runs.tsv | other_nonacro + chr9_chr3_candidate (v132_perm_post) |
| 197, 206, 47, 9 acrocentric runs | R1-M2 | response/02_letter_draft_v1.md | 159 |
| 5 runs, 136.19-136.20 Mb, 0.928-0.996, 0.9975, 0.999, 0.9995 | R1-M2 | response/02_letter_draft_v1.md | 160 |
| 1,000 bp, 20 kb anchor | R1-M2 | release_v1.3.1-patch1/corrections/corrections.tsv | row fix:end_replace |
| four 4q/10q transfers | R1-M3 | submission/paper.tex | 587 |
| Poisson bound 1.0 per transmission | R1-M3 | response/02_letter_draft_v1.md | 173 "-ln 0.05 / 3" |
| 62,500 generations | R1-M3 | submission/paper.tex | 649 |
| R 1.00, 1.68, 5.93, 12.33 (C6), 1/(R-1) 1.47 to 0.088 | R1-M3 | submission/paper.tex (Extended Data Table 2); final33_reruns/report/numbers.final.tsv, tiers.final.tsv (moosefs, 2985195, 2026-12-11) | 1800-1809 |
| 100 kb flank | R1-M4 | submission/paper.tex | 352 |
| B/W 0.0263/0.0020 (50 kb), 0.0284/0.0012 (20 kb) | R1-M4, R1-m7, R3-M4 | paper_prep/_brainstorming/community_freq754/bw_freq754.tsv | 2026-12-09 |
| Mantel 0.655/0.522, 0.655/0.525 | R1-M4, R3-M4 | submission/paper.tex | 389 |
| 1.17% vs 1.15%, 58.5% vs 54.7%, 7.2% vs 7.48% | R1-M4 | submission/paper.tex | 1289 |
| ρ = 0.775 over 2,830 pairs | R1-M4, R1-m7, R3-M3 | submission/paper.tex | 369 |
| simulated Mantel 0.746-0.811, 0.660 | R1-M4, R1-m7 | submission/paper.tex | 370 "0.746 to 0.811 in Hi-C and 0.660 in Pore-C" |
| 55.8%, 86.1%, 8.6-78.8%, 3.0-7.5% | R1-M4, R3-M3 | submission/paper.tex | 371 |
| p < 10^-4, 10,000 permutations, corrected Mantel 0.490/0.569, 0.467/0.657, 0.477/0.471, 0.542/0.658, 0.423/0.500 | R1-M4, R1-m7 | submission/paper.tex | 372 |
| MAPQ ≥ 2 0.492, 0.503 | R1-M4, R3-M3 | submission/paper.tex | 373 |
| `--min-mapq 1` | R1-M4 | submission/paper.tex | 1163 |
| 1 Mb from ends, caliper 0.25, three controls | R1-M5 | submission/paper.tex | 1185 |
| 100 of 357, 215 of 734, SMD 0.06 and 0.11 | R1-M5 | submission/paper.tex | 1186-1187 |
| 155 loci, 84, 71 | R1-M5, R1-M9 | submission/paper.tex | 1149 "155 CHM13 segmental-duplication loci away from chromosome ends (84" |
| +0.227, +0.235, +0.154, +0.131, +0.022, +0.049, +0.048, -0.044 | R1-M5 | submission/paper.tex | 386-388 |
| 95.9%, 0.14%, 12 PHRs on 9 arms, 3 arm pairs, ranks 1/2/10 of 35, rho 0.31-0.47, p 0.0003-0.037, rho 0.40-0.81 | R1-M6 | /moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T/satmask/{mask/sat.flank.bed,masked_v3,contact_sat0*_maskedphr_v3,mantel} (Mantel rerun by me) | 2026-12-09 |
| p-p 0.285, 0.508, 0.323, 0.023, n = 722 | R1-M6 | submission/paper.tex at b66254f (before the stage text was removed) | 431 |
| q-q 0.352, 0.338, 0.406, 0.420, n = 42 | R1-M6 | submission/paper.tex at b66254f (before the stage text was removed) | 432-433 |
| 27 arms, 20 p-arm, 7 q-arm | R1-M6 | response/notes/M6_mouse_satellite.md | 54-55, 192 "(20 p arms, 7 q arms)" |
| 1,135 pairs, 27 arms, 344 arm pairs, 10,000 permutations | R1-M7 | submission/paper.tex | 1342-1351 |
| ρ 0.42, 0.61, 0.58, 0.25, CIs 0.37-0.47, 0.57-0.66, 0.53-0.62, 0.19-0.30, p = 10^-4 and 1.5 × 10^-3 | R1-M7 | submission/paper.tex | 400-406 |
| arm-level 0.40, 0.58, 0.63, 0.33 | R1-M7 | submission/paper.tex | 1359 |
| 38 of 52 (73%), 400 of 820 (49%), p = 0.003; 11 of 25, p = 0.71 | R1-M7 | scripts/cladistics/peerq3_arm_type_asymmetry.py --assign (freq754) | 2026-12-09 |
| 11 of 25 (44%), 157 of 325 (48%) | R1-M7 | submission/paper.tex | 240 "11 of 25 within-community pairs" |
| 20,000 permutations | R1-M7 | submission/paper.tex | 1085 |
| mash: 16 communities, ARI 0.81 vs the 754-seed partition (0.70 vs the 213-seed one), differences in C6, 2q/20p, 4p | R1-M7 | flank5mb/kmer/comm_final33*/arm.arm-leiden.communities.tsv (moosefs) | 2026-12-09 |
| 212 of 1,000 seeds, 783 | R1-M7 | response/notes/mash_vs_alignment_phrs_communities.md | 16 |
| 1,110 of 15,641 | R1-M8 | /moosefs/guarracino/HPRCv2/PHR_III/flank5mb/sat5mb/sat5mb.targets.txt (1,110 flanks at the 500 kb edge, final set) | 2026-12-09 |
| 718, 3.56-5.0 Mb, 480, 388, 2.44 Mb | R1-M8 | /moosefs/guarracino/HPRCv2/PHR_III/flank5mb/sat5mb/F001fixed.f773342.sat1110.calls.tsv (identical to F001fixed.2c123bf), counted with scripts/phr_flank5mb/sat5mb/m8_numbers.py: per-arm medians, region end within 5 kb of the flank end | 2026-12-09 |
| 500-615 kb | R1-M8 | /moosefs/guarracino/HPRCv2/PHR_III/flank5mb/sat5mb/full5mb48/m8_numbers.txt (scripts/phr_flank5mb/sat5mb/m8_numbers.py on F001full.f773342.all18794.calls.tsv) | 2026-12-11 |
| 96.6% (18,161 of 18,794), 41 arms, 100 kb median | R1-M8 | /moosefs/guarracino/HPRCv2/PHR_III/flank5mb/sat5mb/full5mb48/full5mb.vs_w500final33.tsv (scripts/phr_flank5mb/flank5mb_compare.py derive vs w500final33.f773342) | 2026-12-11 |
| Yq 330-335 -> 425-440 kb, 2,012 of 2,012 added windows shared with acrocentric short arms, partners 2-5 Mb from their telomere | R1-M8 | full5mb48/full5mb.vs_w500final33.tsv, F001full.f773342.all18794.per_window.tsv, paf_rev_F001_fixed/HG002_1_chrY_57430687_62430686_chrY_qarm.paf.gz, chm13v2.0_censat_v2.1.bed | 2026-12-12 |
| 18,794 flanks at 5 Mb | R1-M8 | /moosefs/guarracino/HPRCv2/PHR_III/flank5mb/sat5mb/full5mb48/F001full.f773342.all18794.calls.tsv (scripts/final33_reruns/full5mb/merge.sh: one call per flank, the 1,110 saturated calls and 765,776 windows identical to F001fixed.f773342.sat1110) | 2026-12-11 |
| 3.51 Mb | R1-M8 | submission/paper.tex | 181 |
| 31 CHM13 PHRs, 295 kb | R1-M8 | response/notes/M8_flank_censoring.md | 38-41 "none of those 31 reaches even 295 kb" |
| 15,600, 15,638, 15,641, 25-400 kb | R1-M8, R3-M6, R5-L86 | scripts/cladistics/phr_call_threshold_sensitivity.final33.tsv | 2026-12-09 |
| 3, 6, 15 chromosomes, 40, 38, 37 arms, 14,343, 13,372, 10,010 | R1-M8, R3-M6, R5-L86 | scripts/cladistics/phr_call_threshold_sensitivity.final33.tsv | 2026-12-09 |
| mash distance 0.05, 18,794 flanks, 15,641, 413, none | R1-M8, R3-M6, R5-L86 | submission/paper.tex; flank5mb/kmer/kfinal33/run/call.tsv (moosefs, 2978589, 2026-12-11) | 1209-1211 |
| 371 chr8q flanks, chr9, chr16, chr3, one chr5p flank | R1-M8, R1-m4, R3-M6 | submission/paper.tex | 1215 |
| 18,794 flanks, chr3p last of 48 | R1-M8 | final33_reruns/mash_screen (scripts/final33_reruns/mash_screen_chm13.sbatch, mash_screen_summary.py) | submission/paper.tex 1193-1200 |
| 404, 215, 189 | R1-M9 | submission/paper.tex | 254-256, 1101-1104 |
| 40 families, 143 copies from eight | R1-M9 | submission/paper.tex | 257 |
| 124 of 211, none of 211 | R1-M9 | submission/paper.tex | 258 |
| 19 copies, 9 loci, 10 chromosomes, 25-fold | R1-M9 | submission/paper.tex | 286-287 |
| 155 loci, 25.4 Mb, 404 copies, 146 families | R1-M9 | submission/paper.tex | 1149-1152 |
| 288 terms, 21 of 211, 19 of 21 | R1-M9 | submission/paper.tex | 266-267 |
| fold 4.5, q = 0.023 | R1-M9 | submission/paper.tex | 291 |
| one DUX4 copy in control | R1-M9 | submission/paper.tex | 293 |
| 53 loci, 210 of 211, 212 | R1-M9 | submission/paper.tex | 1153-1154 |
| 42 and 80 of 96 tips, 32%, 0.165 My, 117 genomes | R1-M10 | submission/paper.tex | 696-707 |
| nine references | R1-M10 | response/POINT_BY_POINT.md at 4c9d5af (file removed 2026-12-12) | 40 "9 references added" |
| 465 assemblies | R1-m2, R3-M1 | submission/paper.tex | 136 |
| 232 individuals | R1-M2 | submission/paper.tex | 129 |
| version 1.3.1 assemblies, v1.3.2 | R1-M2 | submission/paper.tex | Methods "Assembly correction" |
| `-F 0.01` rerun on all targets | Tags, R1-M8 | user facts 2026-12-03 | wfmash rerun with `-F 0.01` on all targets |
| ~2.7 Mb PAR1 | R1-m8 | PEER_REVIEW.md | 87 (referee's number) |
| five alignments, two chromosomes | R1-m4, R1-M8 | submission/paper.tex | 169-170, 909-913 |
| 47 haplotypes (10%), 502 of 31,183, 120 of 808 | R1-m6, R3-M2 | submission/paper.tex | Methods "Genome-wide survey"; scripts/ci/end_concentration_sd_null.txt |
| centromeres of all 24 chromosomes, green insets | R1-m5 | git commit b667b00 | "centromeres of all 24 chromosomes from cytoband acen on their own row (chrY added, none drawn over a PHR)" and "insets in green" |
| Fig. 3 label 'SEDEF Segmental Dups' cut to 'EDEF' | R3-minor 1 | response/POINT_BY_POINT.md at 4c9d5af (file removed 2026-12-12) | 52 |
| NOR spelled out at single use | R3-minor 2 | git commit bb79ed7 | "spell out nucleolus organizer regions (NOR was undefined, single use)" |
| repository README | R1 code, R5 code | git commit 39fcc58 | "R5 code remark: root README with repository layout and run steps" |
| 1.6%, 14.9%, 502 of 31,183, 120 of 808, 2.0 times, p = 0.0001 | R1-m6 | submission/paper.tex | 155 "2.0 times the" |
| 7.5% (6.2-8.8%), 5.0%, 2.0x | R1-m6 | scripts/ci/end_concentration_sd_null.txt | inter-chromosomal and any-SD null lines |
| 630 of 2,830 with Jaccard 0 | R1-m7 | response/notes/R5_pairs_filter_and_R3_thresholds.md | 98-99 "Zero Jaccard is kept (626 of the 2,830 Pore-C 50 kb rows", table row 185 |
| 0.052 Pore-C 20 kb | R1-m7, R3-M4 | paper_prep/_brainstorming/community_freq754/bw_freq754.tsv | 2026-12-09 |
| CHM13 B/W 0.0671, 0.0529 | R1-m7 | paper_prep/_brainstorming/community_freq754/bw_freq754.tsv | 2026-12-09 |
| 77 sequences, 2,926, 96, 2,830 | R1-m7, R5-L193 | submission/paper.tex | 1238-1239 |
| 2,830 (2,413 in the submitted table), 2,757, 688 (38 sequences) | R1-m7 | response/notes/R5_pairs_filter_and_R3_thresholds.md | 140-145 |
| CiFi 2,468 of 2,757 zero, 289 non-zero | R1-m7 | response/notes/R5_pairs_filter_and_R3_thresholds.md | 186, 192-193 (289 = 2,757 - 2,468) |
| corrected Mantel 0.490 HG002 Hi-C, 0.477 Pore-C | R1-m7 | submission/paper.tex | 372 |
| simple Mantel 0.655 HG002 Hi-C, 0.483 Pore-C | R1-m7 | submission/paper.tex | 381 (partial Mantel, values before control) |
| 92 kb (chrX 10,000-102,000), 46 kb (106,000-152,000) | R1-m8 | response/02_letter_draft_v1.md | 182 |
| 18 kb, 10 kb interior runs, 131.0 Mb | R1-m8 | submission/paper.tex | 1479-1482 |
| 1 of 51, 10 kb of 1,044 kb | R1-m8 | submission/paper.tex | Methods "Pedigree runs and Leiden communities" ("The one exception"); washu_v131/v132/stats/pedigree_runs.log |
| F_ST 0.10-0.13, -0.03 to +0.28, 0.11-0.15, 0.90-1.15, -0.004 to +0.04, 0.03-0.10, five blocks, 231 individuals, 35.4 M SNVs | R1-m11 | popgen_final33/fst/freq754_231x.matched_hprcv2.tsv + genomewide_hprcv2.tsv (moosefs) | 2026-12-09 |
| +0.03 to +0.23, r = +0.86, P = 0.06, PAR1 0.90-1.12 | R1-m11 | popgen_final33/fst/freq754_231x.blocks.tsv + freq754_231x.log (moosefs), response/notes/popgen_final_set_chrXp.md | 2026-12-09 |
| 41 arms, 105 kb median per superpopulation | R1-m11 | response/notes/D1_superpopulation_descriptives.md | 77-78 |
| 25 (2-82, 354), 20 (1-77, 351) | R1-m12, R5-L152 | scripts/cladistics/dux4_copies_per_window.tsv without the 33 ends of pggb_final33/remove33.txt (moosefs), CHM13 included | 2026-12-10 |
| 21 arrays, seven individuals, 17 | R1-m12 | submission/paper.tex | 211 |
| 12p and 17p first and fourth of 39, 23rd to 32nd | R1-m12 | submission/paper.tex | 686-687 |
| ρ = 0.34, 35 ends, p = 0.04, ρ = 0.01 | R1-m12 | submission/paper.tex | 689-692 |
| IMPG commit f773342 | R2 code | submission/paper.tex | 924 |
| 41 of 48 arms | R3-M1 | submission/paper.tex | 594 |
| 100 kb windows, 5 Mb, 1 to 49 windows | R3-M2 | submission/paper.tex | 885-890 |
| 28 of 30 ends with sharing, 9 without, 6p one partner, 3p four; 31, 30, 28 at 1, 5, 24 haplotypes | R3-M2 | scripts/ci/end_profile_crosscorr.txt | SUMMARY line and per-end rows |
| 803 arm pairs, 652 in CHM13 | R3-M3 | submission/paper.tex | 378, 1179-1180 |
| partial Mantel 0.748/0.685, 0.655/0.617, 0.483/0.369, 0.302/0.262 | R3-M3 | submission/paper.tex | 380-382 |
| +0.27 to +0.52 | R3-M3 | submission/paper.tex | 383 |
| 757 arm pairs, 9.5 Gbp, 98.6% | R3-M7 | scripts/cladistics/arm_module_orientation.final33.tsv | 2026-12-09 |
| Jaccard 0.81 vs 0.58, p = 3 × 10^-8, 13.9 vs 9.9 kb | R3-M7 | scripts/cladistics/arm_module_order.final33.freq754.tsv, arm_module_blocks.final33.freq754.tsv | 2026-12-09 |
| 5 kb windows, 500 kb flanks | R5-L86 | submission/paper.tex | 165-180, 1206 |
| CHM13 34 copies on 4q and 10q | R5-L152 | submission/paper.tex | 275 |
| 65 of 189 copies carry ZGA | R5-L152 | paper_prep/_brainstorming/chm13_copy_enrichment/ontology_final/m9/M9_SD_COMPARISON.tsv | R-HSA-9819196 PHR_a 65, PHR_K 189 |
| GM24385, CHM13hTERT, spermatocytes | R5-L189 | submission/paper.tex | 1221-1222 |
| 11.6%, 3.5%, 22%, 16%, 466 sequences | R5-L348 | submission/paper.tex | 867-868 |
| 25,272 pairs | (Methods context) | submission/paper.tex | 143, 863 |
| 8 ED figures as .tif | Editorial | submission/fig/ExtendedDataFigures/tif/ | 8 files listed on 2026-12-03 |
| 8 ED figures and 2 ED tables | Editorial | submission/paper.tex | ED legends 1555-1735, ED tables 1743-1812 |
| commit cc7921d | Editorial | user facts 2026-12-03 | submitted version |

## Disagreements found

1. Partial Mantel pair counts.
   The Results of `submission/paper.tex` (361) say "In one partial Mantel test over 803 arm pairs" and then list CHM13 Hi-C, while the Methods (1114-1115) say 803 pairs in each HG002 dataset and 652 pairs of 37 arms in CHM13 Hi-C. In the letter we wrote 803 in HG002 and 652 in CHM13.
   The Results sentence should name both.
   Resolved 2026-12-03: the Results now say 803 arm pairs in HG002 and 652 in CHM13.
2. Mash screen ranks of the PHR-free arms.
   `submission/paper.tex` (1136-1137) says "the seven arms on which the alignment caller found no sharing rank at the bottom of the same list" and names six.
   `response/notes/kmer_alignment_free_validation.md` gives chr8q rank 31 of 48, and chr5p and chr2p ranks 41 and 44, so the seven are not the bottom seven.
   In the letter we quote only the six names in order.
   Resolved 2026-12-03: paper.tex now gives ranks 41 to 47 for the five and rank 31 for chr8q, and the letter says the same.
3. CiFi pointwise ρ.
   The Extended Data Fig. 1 legend in `submission/paper.tex` (1566) gave ρ = 0.196 (n = 2,757) before the final PHR set and now gives 0.198, and `response/notes/R5_pairs_filter_and_R3_thresholds.md` (193) gives ρ = 0.191 for the same n.
   The note uses the 50 kb table and the figure uses 20 kb.
   The 289 non-zero CiFi pairs in the letter come from the 50 kb table, and the 20 kb table of the final PHR set has 264 (2,493 of 2,757 zero).
4. The "points on the vertical axis" of Fig. 3A.
   `response/notes/R5_pairs_filter_and_R3_thresholds.md` (190-191) calls the vertical-axis pile the 1,585 zero-contact pairs, but the referee separates the zero-contact floor from the points on the vertical axis.
   In the letter we read the vertical-axis points as the pairs with Jaccard 0 (626 of 2,830 in the same note, lines 98-99).
   On the final PHR set the HG002 Pore-C 20 kb table has 630 pairs with Jaccard 0 among 2,830, and these are the points on the vertical axis of the redrawn panel.
5. Matched-duplication contact contrasts.
   `response/notes/matched_sd_specificity_result.md` gives the caliper 0.5 set (Pore-C +0.227 and +0.219, CiFi +0.145 and +0.120, HG002 Hi-C -0.010 and -0.004, CHM13 Hi-C -0.012 and -0.070, SMD up to -0.63).
   `submission/paper.tex` (368-371, 1120-1123) gives the caliper 0.25 set (Pore-C +0.227 and +0.235, CiFi +0.154 and +0.131, Hi-C +0.022 and +0.049, CHM13 +0.048 and -0.044, SMD 0.11 or less; CHM13 rerun on the final PHR set, matched_sd/final33).
   We used paper.tex.
6. Enrichment control.
   The later sections of `response/notes/M9_matched_sd_enrichment.md` (from line 22) describe the caliper 0.5 run (192 loci, 430 copies, 305 terms, 24 of 209 shared).
   Its first section describes the caliper 0.25 run on the 37-interval PHR BED (137 loci, 357 copies, 272 terms, 17 of 209), and `submission/paper.tex` (264-265, 1161-1166) gives the rerun on the final PHR set (155 loci, 404 copies, 288 terms, 21 of 211, job 2973591).
   We used paper.tex.
7. Competitive pedigree test values.
   `response/notes/fig5_retraction_and_concerted_evolution_story.md` gives graph dice 0.9990 for chr3q, 0.9940 for the released chr9q and 0.9930 for chr9q haplotype 1, on earlier assemblies.
   `submission/paper.tex` (519-538) gives 0.9985, 0.9918 and no alignment.
   We used paper.tex.
8. Mouse stage contrast sign.
   `response/02_letter_draft_v1.md` (198) gives "Zygotene minus pachytene is +0.038 (95% CI 0.009 to 0.067)" and a bootstrap interval of -0.043 to +0.131, while `submission/paper.tex` (392-394) gives "paired contrast -0.038, 95% CI -0.067 to -0.009" and -0.131 to +0.043.
   The magnitudes agree and the sign convention differs.
   We used paper.tex.
9. Multi-mapping argument of the old letter.
   `response/02_letter_draft_v1.md` (35-67) argues that misplacement is symmetric, that MAPQ filtering is not a valid control and that the flank B/W shows a "13.5-fold strengthening".
   `submission/paper.tex` (352-358) now reports that misplaced reads follow similarity (ρ = 0.775), that a rank statistic cannot separate errors from proximity, and a MAPQ ≥ 2 rebuild.
   We did not reuse the old argument.
10. Base-level conversion counts.
    In `response/02_letter_draft_v1.md` (87), 1,508 single-individual events plus 5,518 shared events make 7,026, not the 7,085 events of line 86.
    We quoted the draft as it stands, and the 59-event gap needs a check against the scan output.
    Resolved 2026-12-03: the 59 events have n_individuals_locus NA, so sites_flagger_events.py counts them in neither class (one individual is '1', shared excludes '1' and 'NA'). The letter now states them.
11. Censored PHR counts in two notes.
    `response/notes/M8_flank_censoring.md` gives 1,087 of 15,668 PHRs at 500 kb on the full set, and `response/notes/M8_5mb_recall.md` gives 1,084 on the set without 28 ends.
    `M8_5mb_recall.md` (14) says 387 acrocentric PHRs still reach 5 Mb, and `response/notes/mash_vs_alignment_phrs_communities.md` (40) says 389.
    We used `M8_5mb_recall.md`, as the user instructed.
12. Mash-only PHRs.
    `submission/paper.tex` (1146) gives 413 k-mer-only PHRs on 18,826 flanks, and `response/notes/mash_vs_alignment_phrs_communities.md` (49) gives 414 on 18,827 flanks, the extra one being the NA18982 18q flank.
    Consistent once the flank set is stated, and we used paper.tex.
    Updated 2026-12-11: on the final set `submission/paper.tex` gives 413 k-mer-only PHRs on 18,794 flanks.
13. Editor status in `response/POINT_BY_POINT.md` (60, at 4c9d5af, file removed 2026-12-12 because the letter replaces it).
    It says "one combined Data and code availability" and ED files as pdf/png, whereas `submission/paper.tex` (1415, 1438) has two separate sections and the .tif files exist.
    The table rows R1-M4, R1-M5 and R1-M8 are also stale against paper.tex (simulation, matched control and alignment-free call now in the paper).
14. Mouse bouquet wording.
    `submission/paper.tex` (401-403) still reads the mouse result "as proximity between similar subtelomeres in the bouquet", which conflicts with the concession in this letter that chromocenter clustering cannot be excluded for p-arm ends.
    We marked the change.
    Resolved 2026-12-03: paper.tex now gives the bouquet or chromocenter clustering.
15. "Walking inward until similarity disappears".
    `submission/paper.tex` (171) still uses this phrase for all PHRs, although the 5 Mb run (`response/notes/M8_5mb_recall.md`) shows that 1,084 PHRs were cut at the flank edge.
    We marked the change.
    Resolved 2026-12-05: paper.tex now restricts the phrase to the 14,531 PHRs that end inside the flank and gives the 1,110 at the edge as lower bounds.
