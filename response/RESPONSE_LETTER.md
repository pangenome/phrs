# Response to the referees

Manuscript "Concerted evolution and unorthodox recombination of human subtelomeres"

Dear Dr. Trenkmann,

We thank you and the five referees for their review.
You asked us to bring out the novelty and the advance over the literature and to give more mechanistic insight.
We answer the first in the response to Referee #3, major point 1. For the second, we added tests that separate repeated exchange from independent duplication (Referee #1, major point 1), and we state that whether 3D proximity causes exchange remains open.
The referees found real defects. We corrected them, and where we did not change an analysis as asked we say why.
We retracted both pedigree exchange candidates, because one came from an assembly error and the other from an alignment artefact in the transmission to PAN027 (mother) and from a comparison with the paternal copy of PAN028 (granddaughter) in the transmission to her.
We added the tests of concerted evolution that Referee #1 asked for, and they now form a Results section of their own.
We rebuilt the contact analyses on the reads that no single chromosome explains, because most contacts between pseudo-homolog regions of different chromosome arms are misplaced reads; what these reads support is a substantial positive association between sequence similarity and contact, and we now separate this established association from the open question of whether it is preferential proximity localised to the PHRs.
We also redid the call of pseudo-homolog regions (PHRs) on a final flank set, and every number in the paper and in this letter comes from it.
Below we answer each point, quote the referee's comment verbatim, and name the sections and figures we changed.
We submit a tracked-changes PDF against the submitted version (`submission/paper_tracked_changes.pdf`, made by `submission/make_tracked_changes.sh`), and we will give the final word count of the main text in the covering letter [TODO].

Yours sincerely,

Andrea Guarracino and Erik Garrison, on behalf of the authors

## Notes on the tags in this letter

We redid the PHR call on a final flank set (see Referee #1, major point 8).
We excluded 33 chromosome ends with assembly errors at the telomere join (in 30 of them no Oxford Nanopore Technologies, ONT, read crosses the join).
We also reran wfmash with `-F 0.01` on all targets, because the default minimizer frequency filter dropped the DXYS20 array on Xp.
Items that the authors still have to supply carry [TODO].
Figure numbers in our responses refer to the revised manuscript, and the quoted comments keep the submitted numbers: submitted Fig. 3 (browser views) is now Extended Data Fig. 1, Fig. 4 (contacts) is Fig. 3, Fig. 5 (pedigree) is Extended Data Fig. 7, and the new Fig. 4 shows concerted evolution.

## Summary of the main changes

- We tested concerted evolution directly, with versions of the three tests Referee #1 proposed (allelic against paralogous divergence along the chromosome end, duplicon copy trees, and gene conversion), in a new Results section and in Fig. 4a-d.
- We retracted both pedigree exchange candidates.
  We corrected the assemblies of all four pedigree members with each person's own long and short reads (63,394 changes, release v1.3.2) and repeated the scan, which finds no exchange between non-homologous chromosomes outside the first pseudoautosomal region (PAR1).
- We showed that at least 44 to 68% of the contacts between pseudo-homolog regions of two arms that one chromosome can explain are uncut pieces of DNA with their two sides on two similar ends, and that reads simulated without any contact between chromosomes give a correlation with similarity as high as the real Hi-C and Pore-C maps.
  We rebuilt the analysis on the contacts that no single chromosome explains, with the distance from the telomere and the covariates that the referees asked for, and with no effect per chromosome arm.
  Contacts are 2.8 times denser between the quarter of the pairs of arms with the most similar PHRs than between the less similar half (four maps together), 2.4 times without the acrocentric short arms and 2.0 times also without the sex chromosomes, and next to the PHRs, in six genomes, 1.55 times at 0 to 100 kb from the PHR (95% interval 1.02 to 2.54) and 1.74 times at 100 to 600 kb (1.13 to 2.85), positive in all six genomes.
  The association does not decay with the distance from the PHR, so whether it is preferential proximity localised to the PHRs remains open, and the effect per chromosome arm that we first tried as a control turned out to be a mediator of the association and not a control, so we keep its ratios as internal sensitivity only.
- We removed the mouse contact analysis, because 80.4% of its read pairs between chromosome ends lie on a satellite that the restriction enzyme does not cut.
- We showed that the gene-copy enrichment rests on a few amplified families, ran it against matched non-telomeric segmental duplications, and rewrote the abstract and Results to describe copy abundance of these families and not a functional repertoire.
- We redid the PHR call on a final flank set, repeated it on 5 Mb flanks, varied the stopping rule and the number of chromosomes per window, and repeated it without alignments using k-mers.
- We quantified the two claims that rested on Fig. 1a by eye, the concentration of sharing at chromosome ends against a segmental-duplication density null and the shared positional profile against circular shifts.
- We separated sequence sharing, exchange and proximity in the Introduction and Discussion, added the comparative frame (great apes, common bean, yeasts, Plasmodium, vertebrates), and related the communities to the D4Z4 characterization of Xiao et al. 2026 and the end-specific telomere lengths of Karimian et al. 2024.
- We added a population comparison (Hudson fixation index, F_ST, against genome-wide values from the same individuals), the cell type of the contact datasets (the Pore-C release does not name its cells), and the repository README the referees asked for.

## Referee #1

### General comments

> The manuscript carries no line numbers, which made the review process not so straightforward, so we refer to locations by page and figure when appropriate.

**Response.**
We apologize. The revised manuscript carries continuous line numbers.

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
We also tested recombination within the pedigree, and the test is negative outside PAR1 (major points 2 and 3).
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
We ran a version of each of the three tests the referee proposed.
The divergence test pools all alignment records and compares copies on different chromosomes across all haplotypes with copies of the same arm in different haplotypes, so it is not the per-family comparison within one individual that the referee describes, and none of the three tests compares the similarity of copies with their divergence times.

*Allelic against paralogous divergence along the chromosome end.*
Over every aligned base pair of the all-against-all alignment of the 18,794 telomere-anchored windows, we compared the divergence between copies of the same arm in different haplotypes (allelic) with the divergence between copies on different chromosomes (paralogous).
Paralogous copies are 0.89% divergent against 0.15% for allelic copies (medians).
The ratio of the two is 1.0 in the acrocentric short arms and PAR1, 2.9 to 3.7 in communities C1, C3, C11 and C8, 1.25 in PAR2, 6.9 to 12.3 in C12, C5, C2 and C6, and 27 in C4, a residual pairing of two arms.
With one value per pair of arms, the median ratio is 1.8 within 10 kb of the telomere and 6.3 beyond, and it is lower within 10 kb in 506 of the 531 pairs of arms with at least 100 kb aligned in both zones.
In the 187 pairs of arms that differ by 2% or more beyond 10 kb, the terminal 10 kb are less divergent in 181, so terminal sequence was copied between chromosomes after the interior was duplicated.
In simulations of a single duplication followed by independent substitution, paralogous divergence is lower within 10 kb by 1 percentage point or more in 9 of 12,080 pairs of arms that differ by 2% or more beyond 10 kb, against 147 of the 187 in the data.

*Duplicon copy trees.*
We built neighbour-joining trees of the copies of 24 gene families that have copies at two or more ends, together with the acrocentric short-arm repeat, from 16 to 20 sampled haplotypes per family (9 to 20 of them carry copies) and 27 for the repeat (24 carry copies).
As a control, the same procedure on the adjacent 100 kb of unique sequence finds one copy per haplotype in each of the 124 family and arm combinations we could test (27 arms), and no copy on another arm except between the X and Y short arms of four pseudoautosomal families, whose flank is itself pseudoautosomal.
Where exchange is known to occur, in the acrocentric short arms and in all seven pseudoautosomal families, copies from different arms interleave, so the test detects exchange where it is known.
For the families the referee named, the D4Z4 copies interleave across ends, the TUBB8 copies form one clade per end, and in SEPTIN14 and OR4F only some ends form their own clade.
Copies of each end also form their own clade in FAM87 and FRG2 (FRG2 in 56% of bootstrap trees), and in IL9R and WASIR2 apart from their pseudoautosomal copies.
No end forms its own clade in D4Z4, CIC, FAM138, OR4G, AGGF1, CLUH and WASHC1.
A tree cannot date an exchange, but interleaved copies show that some copies at different ends share a more recent ancestor than copies at the same end.

*Gene conversion.*
On the copy alignments of TUBB8, OR4F, SEPTIN14, D4Z4 and the acrocentric short-arm repeat, GENECONV detects two events among TUBB8 copies, one in SEPTIN14 and none in OR4F, and we discard its calls in the other two (Methods).
The SEPTIN14 event comprises fragments of 426 to 1,209 bp, within 1.5 kb, that two copies on 2q share with copies on 1p, 3q, 7p and 9q, and each fragment contains an AluSz or AluSq2 element.
In HG01884 the maternal 18p carries 10p-type sequence from its telomere to contig position 42,937 (38 kb) and 18p-type sequence from position 43,069, so the junction lies in the last coding exon of TUBB8B.
In HG03239 the maternal 10p carries, in the first exon of TUBB8, a 60 bp block of eight variants that none of the other 441 10p flanks carries, whereas 437 of the 449 16q flanks, 106 of the 353 4q flanks and 100 of the 438 18p flanks that cover the block carry it, so we cannot name the donor arm.
In each individual all 23 PacBio high-fidelity (HiFi) reads across the segment carry it (with mapping quality of at least 20 for all 23 in HG01884 and for four in HG03239), as do, at the majority of its sites, 19 of 20 ONT reads in HG01884 and 35 of 36 in HG03239.
In both families the 1000 Genomes reads of the mother carry sequence specific to the segment and those of the father do not (HG01884: 48 of 48 specific 31-mers in the mother, 0 in the father, HG03239: 28 read pairs joining the block to its flank in the mother, 0 in the father).
A scan of all windows in 2 kb bins finds 37,127 tracts at 1,662 distinct positions in which a haplotype is closer to another end than to its own arm, and 97% of the tracts are shared between individuals.
A single copy per arm, founded by one haplotype, can also make haplotypes closer to another arm.
In neutral simulations of such copies, with the divergence measured at each position, the rule of the scan calls up to 9.3% of the bins that have a paralogous arm converted, against 11.5% in the data, outside the acrocentric short arms and the pseudoautosomal regions.
By community, each against its own maximum from the same simulations, the converted share is 18 to 75% higher in C1, C3, C5, C8, C9 and C11 (18.7% against 15.4% in C3), 3% higher in C12 and C13, and lower in the other seven (0.39% against 0.41% in C2, 12.7% against 55.9% in the acrocentric short arms).
A single copy, however, does this in one of the two arms only (in both in none of 183,710 simulated bins).
In the data, outside the same arms, haplotypes of at least one arm are closer to the other arm in 4,709 pairs of matched 2 kb bins, and haplotypes of both arms are in 945 of them, from 146 pairs of arms.
The copy tree of WASH agrees: it needs at least 22 transfers between arms, against 12 with one copy per arm.
In 24 of the 30 tracts we sampled (20 in one individual and 10 shared, final PHR set), at least three HiFi reads with mapping quality of at least 20 cover the tract and at no position do they disagree with the assembly, and 98.5% of tracts avoid regions that assembly quality control flags.

*A base-level scan (letter only).*
The 2 kb scan cannot see conversion tracts shorter than a bin, so we also ran the same test at base resolution, and we report it here rather than in the manuscript.
The program is `scripts/conversion/conversion_sites.py` in the code repository, and the tables behind these counts are in `data/audit_sources/homogenization/` (events in `sites.sig.flagger_events.tsv.xz`), those of the realignment in `paper_prep/_brainstorming/final33_realign/` and those of the HiFi reads in `paper_prep/_brainstorming/final33_hifi/`.
At each position we compared the haplotype with the other haplotypes of its own arm and with the copies of every other arm, using at least 20 copies of each.
We called a donor-type site where at least 90% of the copies of another arm share the haplotype's base and at most 10% of the copies of its own arm do, and a tract where at least two donor-type sites run with no own-arm-type site between them.
We applied three controls before counting.
First, independent errors or recurrent mutations would scatter donor-type sites among own-arm sites, so for each haplotype window and donor arm we computed the exact expected number of runs if the two kinds of site were in random order, and we kept a run only when fewer than 0.05 runs at least as long are expected by chance in that window.
Of 69,974 runs, 31,998 pass, and at most 561 would be expected to pass with the sites in random order, 1.8% of the runs that pass. We merged the runs of different donor arms that overlap in the same haplotype window into one event, and 7,420 events contain a passing run.
Second, 2.9% of these events overlapped an HMM-Flagger call of the HPRC release against 0.68% of scored 2 kb bins, so we removed the 211 events that overlap a call and the 25 events of samples without Flagger calls.
Third, we realigned the copies of a random sample of events with minimap2 instead of wfmash and recomputed the sites with the same thresholds, and 46 of 49 events found in one individual and 22 of 30 shared events reappear (68 of 79, 86%, 95% confidence interval, CI, 77-92%).
After these filters 7,184 events remain, with median length 456.5 bp and 4 donor-type sites.
We find 1,507 of them in a single individual, 5,619 shared between individuals and 58 without an individual count at their locus, and 4,720 lie outside the 2 kb tracts.
In a random sample of 30 significant events drawn before the Flagger filter (20 in one individual and 10 shared), at least three HiFi reads with mapping quality of at least 20 cover 27 of the 28 events outside Flagger calls, and in 26 of them no position disagrees with the assembly (2 positions in the other).
Of the two events inside Flagger calls, one has 51 disagreeing columns and no read spanning it, and the Flagger filter removes both.
We ran the base-level scan, before the three controls above, on the 200 flanks with 488 planted segments of another arm (Methods). Outside C7 and C15 it finds a tract at 191 of the 261 segments planted where it found none before planting (39 of 65 of 2 kb, 62 of 90 of 10 kb and 90 of 106 of 25 kb), 120 of them with the planted donor arm. In C7 and C15 it finds none of 204, because in these flanks no position separates the copies of the two arms by the rule of the scan.
A single copy per arm can also leave runs of donor-type sites, so these counts are not a rate of exchange.
For events shared by several individuals we cannot tell an old conversion from an ancestral state retained on some haplotypes without an outgroup, so we do not date them.

*What the tests do not show.*
The copy trees and the conversion scan point to repeated exchange between non-homologous ends.
The divergence profile shows that terminal sequence was copied after the interior was duplicated in the most divergent pairs of arms, but it does not separate repeated exchange from one later copy.
None of the three tests gives a rate of events or dates them.
They also show that exchange is not uniform, because in the trees the TUBB8 and FAM87 copies of each end form their own clade.
We kept "concerted" in the title because we now test it (minor point 13).

**Changes.**
New Results section "Non-homologous ends are homogenized, most strongly near the telomere".
New Fig. 4a-d, Extended Data Fig. 4 (allelic, paralogous and community-level divergence), Extended Data Fig. 5 (copy trees), Extended Data Fig. 6 (ratio of each arm within and beyond 10 kb of the telomere), Extended Data Tables 1 and 2.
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
The corrected analysis finds no exchange between non-homologous chromosomes outside PAR1.
The genome-wide result, inter-chromosomal subtelomeric sharing organized into communities across 232 individuals, does not depend on the pedigree.
In this letter we name the four family members PAN011 (grandfather), PAN010 (grandmother), PAN027 (mother, their daughter) and PAN028 (granddaughter, the daughter of PAN027).

*What we did.*
1. Assembly correction.
   We corrected the version 1.3.1 assemblies of all four family members with each person's own reads, which gave version 1.3.2.
   We aligned all reads of each person (Illumina and Element short reads from the cell line, Illumina short reads from blood, PacBio HiFi long reads from blood and ONT duplex long reads from the cell line) to that person's version 1.3.1 assembly.
   Where the long reads showed a local assembly problem, we reassembled the region from the person's HiFi and ONT reads and kept the new sequence only when more HiFi and more ONT reads aligned better to it and the Illumina error k-mers (Merqury) did not rise.
   We also fixed two chromosome ends. We replaced the last 63 kb of the chr9q haplotype 2 of PAN011 (grandfather), which contained a 62 kb copy of his chr1p end, with a contig assembled from his HiFi reads, and we removed a 10 kb tail without telomeric repeats from the maternal chr22q of PAN027 (mother).
   Elsewhere we called variants with DeepVariant and changed the assembly where both cell-line short-read sets called the same homozygous allele and the blood Illumina reads confirmed it, or where HiFi and ONT both called it. Where fewer than 90% of the short-read bases at a site had mapping quality 20 or more, as in duplicated sequence, we accepted a short-read change only when the HiFi or ONT reads supported it, because short reads misplaced between copies can make the copies falsely identical.
   At repeats where the Element reads showed two lengths and the assembly carried neither, we gave each haplotype the length that its other haplotype lacked.
   In the two children we took repeat lengths at heterozygous sites from the copy inherited from a parent.
   We repeated the calls on the corrected sequence until no correctable site was left.
   We made 63,394 changes (release v1.3.2, shared with the authors of the pedigree assemblies).
   We used data of relatives to decide 7,328 of them, all 1-2 bp repeat lengths, and to leave 133 further sites unchanged.
   The Merqury quality value rose in all eight haplotypes (56.82-60.82 in v1.3.1, 57.22-60.93 in v1.3.2), and the error k-mers fell from 752,530 to 640,519.
   One script rebuilds the corrected assemblies from the released ones, base for base.
   The list of changes, with coordinates and read support, is in the code repository (Data availability).
2. Transmission scan.
   We aligned each transmitted haplotype to both haplotypes of the transmitting parent, on the corrected assemblies.
   - We aligned whole chromosomes, filtered the alignments to 10:10 mappings, as in the submission, and classified 2 kb windows.
   - We kept runs of at least 10 kb at identity at least 0.95.
   - We compared the sequence of every run with both parental copies of its own chromosome.
     On the near-identical acrocentric short arms the alignments of the scan can miss the inherited copy, and another chromosome then wins.
   - We repeated the scan with another aligner and without a mapping filter.
3. Result.
   - From PAN011 (grandfather) to PAN027 (mother), the only exchange between non-homologous chromosomes is PAR1 (two runs, 138 kb).
   - From PAN010 (grandmother) to PAN027 (mother) and from PAN027 (mother) to PAN028 (granddaughter) we find none.
   - The first scan calls 137 runs, 135 of them outside PAR1.
     Of these, 121 are identical to the parent's own chromosome over their whole length, and 11 differ from it at one or two bases and from the other chromosome at 24 to 368.
     Of the last three, two differ from the inherited copy at one place each, where 335 and 128 bp are missing in the child.
     The third (18 kb, from PAN011 (grandfather) to PAN027 (mother)) lies in the ribosomal DNA array of chr21 and is closer to his chr14 (30 differences against 107).
     The arrays of both copies of his chr21 contain an assembly gap, so the inherited copy can be missing from the assembly, and we leave this run undecided.
     With the 2 kb windows shifted by 0.5, 1 and 1.5 kb the first scan calls 131, 137 and 133 runs, and outside PAR1 the own chromosome is closer in all of them, except at the same three places.
   - The second scan finds only PAR1.
     It finds 82% of 20 kb and 92% of 40 kb exchanges that we placed at random on the acrocentric short arms, and 15% of 10 kb exchanges.
     It cannot see into the assembly gaps that interrupt 30 of the 35 ribosomal DNA arrays compared.
     At least one of the two scans finds 40%, 86% and 96% of the exchanges of 10, 20 and 40 kb that we placed on the acrocentric short arms.

*The three concerns.*
All three of the referee's concerns were correct.
- All three calls fell on one paternal haplotype.
  The chr9q/chr3q call came from a misassembly of that haplotype.
  - In both releases the terminal 62 kb of the chr9q haplotype 2 of PAN011 (grandfather) is a copy of his own chr1p end and disagrees with his own long reads, and the release quality control (QC) marks a misjoin at the start of the block.
  - The released terminus carries a reverse-complement copy of a segment of his own chr1p, with all 61,899 canonical 21-mers of the last 62 kb within chr1p and 61,874 of them on one anti-diagonal, as for a collinear reverse-complement copy.
  - His own chr9q sequence was therefore missing at that terminus, and his chr3q won by default.
- chr5q/chr1p was called in two transmissions.
  In the transmission to PAN028 (granddaughter) the original scan compared the wrong copy: it took haplotype 1 of every chromosome as her maternal copy, and on chr5 haplotype 1 is the copy from her father, so the chr5q of PAN027 (mother) could not match it (same-chromosome identity 0.891).
  In the transmission to PAN027 (mother) it was an alignment artefact.
  - At the seed-frequency cutoff of the original scan, the chr5q homolog of PAN011 (grandfather) never entered the alignment, so chr1p won by default.
  - At threshold 48 the chr5q homolog reaches the last base of its contig at identity 1.0000.
    It matches the tract of PAN027 (mother) at 48 diagnostic sites against 1 for chr1p.
  - No chr1p/chr5q run remains on the corrected assemblies.
- The margin was 1% or less.
  We agree that a margin of this size cannot identify a donor at subtelomeric ends, where the competing sequences are near-identical paralogs.
  We no longer use the margin as evidence (Methods, "Why a margin alone cannot identify a donor here").

*The four requests.*
- Comparison against both parental haplotypes.
  Every scan now aligns the transmitted haplotype to both haplotypes of the transmitting parent.
  At the former candidate we went further, because the set of candidates that reaches the aligner can create or remove a call.
  - We offered six ends of the grandfather and the released chr9q at once, in one all-against-all alignment, with a seed-frequency threshold high enough to filter nothing.
    We also aligned the paternal chr9q with each of his 92 chromosome ends separately: the corrected chr9q haplotype 2 (1.0000) and his two copies of chr3q (0.9985 and 0.9984) rank first, 17 others reach at most 0.9921, and 72 do not align over the tract.
  - We scored each candidate with the graph dice similarity of IMPG (implicit pangenome graph) over the 20 kb tract (Methods).

| candidate (corrected assemblies, plus the released chr9q) | graph dice to the paternal chr9q of PAN027 (mother), across the tract |
|---|---|
| corrected chr9q haplotype 2 of PAN011 (grandfather), from his own HiFi reads only, no data from PAN027 | 1.0000 |
| chr3q haplotype 2 of PAN011 | 0.9985 |
| released (misassembled) chr9q haplotype 2 of PAN011 | 0.9918 |
| chr9q haplotype 1 of PAN011 | no dice value (minimap2 gives no alignment of the 20 kb tract in the last 3 Mb of this haplotype with the asm5 preset, and one of 495 bp, 442 matching bases, with asm20) |

  The homolog wins.
  The two chr3q copies of PAN011 differ from the tract at 0.09% and 0.125% of aligned bases, and his corrected chr9q haplotype 2 at none.

  The chr3q of PAN011 matches the chr9q of PAN027 at 0.9985, while his other chr9q haplotype does not carry the sequence.
  As the referee says, standing paralogy with allelic variation produces this pattern without any exchange in the pedigree, and we now measured how common it is.
  The whole tract is present in 138 of 450 chr9q ends and in 428 of 435 chr3q ends of the 465 assemblies, and also in 420 of 433 chr19p, 398 of 449 chr15q and 272 of 447 chr11p ends.
  Of the 217 individuals with both chr9q ends, 93 have one copy with the whole tract and one without it, as PAN011 has.
  Fig. 4d now shows copy trees of four duplicon families, where copies of different ends interleave in three and stay apart in TUBB8.
  The pedigree figure moved to Extended Data Fig. 7, as a worked example of an assembly error that mimics an exchange.
- A genome-wide distribution of identity margins.
  We computed it for every 2 kb window of the three transmitted haplotypes that aligned to any non-homologous chromosome of the transmitting parent (182,124, 174,975 and 174,694 windows from PAN011 (grandfather) to PAN027 (mother), from PAN010 (grandmother) to PAN027, and from PAN027 to PAN028 (granddaughter), of which 179,216, 173,333 and 172,441 have a match on both sides).
  The margin is the identity to the best window of the same chromosome in the parent minus the identity to the best window on any other parental chromosome.

| transmission (corrected assemblies) | windows with both matches | 0.1% quantile | 1% quantile | 5% quantile | median | windows with a negative margin | of these in the 500 kb chromosome ends |
|---|---|---|---|---|---|---|---|
| PAN011 to PAN027 | 179,216 | -0.193 | 0.000 | 0.004 | 0.332 | 1,448 (0.81%) | 238 (5.9% of 4,027 end windows) |
| PAN010 to PAN027 | 173,333 | -0.182 | 0.000 | 0.004 | 0.339 | 1,152 (0.66%) | 138 (3.3% of 4,221) |
| PAN027 to PAN028 | 172,441 | -0.215 | -0.001 | 0.004 | 0.345 | 2,011 (1.17%) | 171 (4.3% of 3,996) |

  - Negative margins are 3.7 to 7.3 times more frequent in the 500 kb chromosome ends than genome-wide, and a further 710 to 830 windows per transmission tie at a margin of exactly 0.
  - The initial candidates sat in this tail, not beyond it. In the original scan the chr9q tract of PAN027 had a margin of -0.0068 (811 windows of 174,942 as low or lower, 0.46th percentile) and the two chr5q tracts -0.0063 and -0.0032 (0.48th and 0.59th percentiles). The chr5q tract of PAN028 (granddaughter), compared with her paternal copy, had -0.107 (674 windows of 167,355, 0.40th percentile). On the released v1.3.1 assemblies the chr9q tract had -0.0072 (0.40th percentile).
  - On the corrected assemblies the same tracts have positive margins, because the homolog now matches at identity 1.0000. The chr9q tract has +0.0012 (2.3rd percentile) and the chr5q tracts of PAN027 +0.0013 and +0.0017 (2.3rd and 2.7th percentiles).
  - The 137 runs of the final scan have run margins from -0.287 to -0.0006 and lie at or below the 1.03rd percentile of their transmission, although 132 of them are the inherited copy.
  - A margin of this size does not separate an exchange from the hundreds of windows where a paralogous end matches as well as or better than the homolog. We therefore no longer call a donor from a margin.
  - Response Figure 2 (`response/figures/Response_Fig2_identity_margins.pdf`) shows the three distributions with the candidates and the runs marked, with the margin axis cut at -0.35 (124, 101 and 108 windows lie below it). We also show the window-level best matches across the former tract, on the released and on the corrected assemblies (Extended Data Fig. 7b), and we list every run of the final scan with its identities and its comparison with the inherited copy (`submission/supporting_material/Fig5_pedigree_runs.tsv`).
- A false-positive estimate from permuted parent-child pairs.
  We ran the same scan, with the same parameters, on the two permuted pairs that this family allows, the paternal haplotype of PAN027 (mother) against PAN010 (grandmother), and her maternal haplotype against PAN011 (grandfather).
  Methods now describe this control and its counts (pedigree section, "Permuted parent-child pairs").
  Neither parent transmitted these copies, so the target holds no identical-by-descent homolog.
  - Runs between non-acrocentric chromosomes number 15 (256 kb) in the first pair and 13 (178 kb) in the second, against one (10 kb, an inherited copy) in the three true transmissions. The second pair also joins the PAR1 of PAN027 to the chrY of PAN011 (25 runs, 432 kb).
  - Runs between acrocentric short arms number 136 and 136, against 36 and 26 in the true paternal and maternal transmissions.
  - The comparison with the own chromosome separates the two situations. Outside PAR1 the other chromosome is closer in 129 of 153 runs of the first pair and 129 of 155 of the second, against 3 of 135 in the true transmissions.
  - The withdrawn candidates come back.
    The first pair calls the same pairs of ends, chr1p/chr5q (5 runs) and chr9q/chr3q (one run at 136.198-136.214 Mb of the v1.3.2 assembly, next to the former tract).
    In these runs the own chr1p and chr9q of PAN010 (grandmother) did align, at identity 0.906-0.997 and 0.9911, but her chr5q and chr3q matched better (0.999 and 0.9932).

  The scan therefore calls such runs when the transmitted homolog is absent.
  The misassembled chr9q and the seed-frequency loss of the chr5q of PAN011 removed the homolog in the same way from the original calls.
- An unbroken contig for each tract.
  No candidate tract remains.
  The corrected chr9q end is one contig assembled from the HiFi reads of PAN011 (grandfather), joined to the assembly 1,000 bp before its first difference from the released sequence, over a 20 kb anchor identical to the assembly.
  The two PAR1 runs, on the transmitted and on the donor side, lie in sequence without any N within 50 kb.
  Each of these four intervals is spanned end to end, with 5 kb on each side, by at least 5 single ONT reads of the person who carries it at mapping quality 20 or more. We checked this on the read alignments to version 1.3.1, after lifting each interval with the release chain, and no interval differs between versions 1.3.1 and 1.3.2.
  We also counted Merqury error k-mers (assembly 21-mers absent from the person's Illumina reads) on both sides of the PAR1 runs.
  They carry 26 on the transmitted side and 91 on the donor side, against 2.3 and 4.3 expected from each haplotype's genome-wide rate.

**Changes.**
Results "Direct test for exchange between non-homologous ends", rewritten as a direct test with a negative result.
Abstract, last sentences.
Extended Data Fig. 7 (pedigree, released and corrected windows across the former tract, paternal scan on the corrected assemblies).
Methods "Pedigree direct-alignment windows" (assembly correction, transmission scan with each assembly's own centromere, "Why a margin alone cannot identify a donor here" with the genome-wide margin distribution, "Permuted parent-child pairs", competitive similarity test, chromosome-copy assignment, comparison of every run with the inherited copy, second scan without a mapping filter, PAR1 runs).
Data availability (list of corrections and the rebuild script).

### Major point 3

> 3. The implied exchange rate conflicts with Lemmers et al. (2010) who found only four discrete 4q/10q transfers across worldwide populations in the whole of human evolution.
> Two to three candidates in three transmissions implies a rate order of magnitude higher.
> Either these are a much more frequent, shorter class, in which case please explain why they leave no population-level footprint in the same subtelomeres, or many calls are artefacts.
> An estimated per-meiosis rate with its uncertainty should be presented in ther manuscript.

**Response.**
The referee's second alternative was correct.
The calls were artefacts.
After the retraction we detect no exchange outside PAR1 in the pedigree.
It therefore implies no rate that conflicts with the four discrete 4q/10q transfers that Lemmers et al. (2010) found across human populations.
On the request for a per-meiosis rate with its uncertainty, zero events in three transmissions give a Poisson 95% upper bound of 1.0 detectable event per transmission (-ln 0.05 / 3).
Three transmissions cannot constrain the rate more tightly than that.
The population data constrain exchange better, as a ratio of genealogical depths R (Discussion and Extended Data Table 2).
- In PAR1 a crossover is obligate in every male meiosis, yet copies on X and Y still coalesce about 200,000 generations ago, as deep as two alleles there (allelic divergence 0.48%), because exchange makes the two loci a single pool.
- R is 1.00 where mixing is complete (acrocentric short arms, PAR1).
  It is 1.80 within 10 kb of the telomere, 5.93 for the average block and 12.3 in the least cohesive community (C6), and C4 at 27.2 is a residual pairing of two arms, not a cohesive group.

**Changes.**
Results "Direct test for exchange between non-homologous ends", last paragraph (no conflict with Lemmers et al. 2010).
Discussion, paragraph on R, and Extended Data Table 2.
Results "Direct test for exchange between non-homologous ends", last paragraph: the Poisson 95% upper bound of 1.0 detectable event per transmission.

### Major point 4

> 4. Multi-mapping reads are retained and placed at random among paralogous ends, so expected spurious cross-assignment rises with exactly the quantity on the x-axis of Fig. 4A.
> The flank control is a good idea but its logic needs stating.
> Is the flank unique sequence free of multi-mapping, or a null B/W ratio for pairs lacking shared sequence?
> As it stands the flanks show stronger within-community enrichment than the PHRs (0.0013 versus 0.028, HG002 Hi-C, page 5), the opposite of what shared PHR sequence drawing ends together predicts, which we read as inflated background in PHR windows.
> Please add a read-level simulation from the matched assembly, remapped identically, reporting mis-assignment against Jaccard similarity.
> The analysis should be restricted to uniquely mappable bins and for Pore-C and CiFi, contacts anchored on a uniquely mappable monomer.

**Response.**
The referee is right, and we rebuilt the contact analysis on reads that one chromosome cannot explain.

*How many contacts are misplaced.*
The real reads answer this without a simulation.
The two pieces of DNA that a ligation joins have the same direction relative to their telomeres in half of the cases, the two mates of one uncut piece never, and the monomers of one uncut piece of a Pore-C or CiFi read always.
Of the contacts between PHRs of two arms that a single chromosome explains, 18.2% in HG002 Hi-C, 27.7% in CHM13 Hi-C, 84.2% in Pore-C and 74.9% in CiFi have the same direction, so at least 63%, 44%, 68% and 49% of them are uncut pieces of DNA with their two sides on two similar ends.
Even if all contacts whose two pieces lie more than 50 kb apart on the chromosome end that explains both were true, true contacts would make at most 27% (HG002 Hi-C), 38% (CHM13 Hi-C), 37% (Pore-C) and 42% (CiFi) of all contacts between PHRs of two arms (Methods).

*Read-level simulation.*
We simulated reads from the assembly of the same genome without any contact between chromosomes, with the distances, lengths, base qualities and errors of the real reads, and mapped them in the same way.
With mapping quality (MAPQ) ≥ 1 on both sides these reads alone give an arm-level Mantel ρ between similarity and contact of 0.77 to 0.78 against 0.73 and 0.74 in the real Hi-C maps of CHM13 and HG002, 0.59 to 0.62 against 0.48 in Pore-C and 0.18 to 0.21 against 0.31 in CiFi.
In Hi-C and Pore-C no MAPQ threshold from 1 to 30 lifts the real map clearly above the simulated ones (new Extended Data Fig. 3).
In CiFi the real map stays above them, but this does not show how much of its correlation is proximity.
We therefore removed the rank correlations and B/W values of the submitted paper as evidence for proximity.
The rate at which simulated reads of one PHR are placed on another follows the Jaccard similarity of the two PHRs, as the referee expected: Spearman ρ = 0.81 and 0.82 in two simulations of HG002 Hi-C (2,830 pairs) and 0.83 and 0.84 in two of CHM13 Hi-C (688 pairs).
For pairs of PHRs with a Jaccard similarity of 0, up to 0.05, up to 0.2, up to 0.5 and above 0.5 the mean rate is below 0.001, 0.02, 0.6, 1.3 and 5.5% in HG002 and below 0.001, 0.05, 1.5, 3.6 and 8.2% in CHM13.

*Contacts that no single chromosome explains.*
We kept reads at any mapping quality, and only the contacts for which no chromosome of the genome holds both pieces with fewer than three edits more than the two ends where they were aligned (Methods).
These are 0.7% of the contacts in HG002 Hi-C, 0.4% in CHM13 Hi-C, 2.2% in Pore-C and 4.1% in CiFi, and 46.8 to 51.7% of them have the same direction, as ligations do.
The rule recognizes fewer true contacts between similar ends, so we compare the observed contacts with simulated true contacts that we mapped and searched like the real reads.
With no effect per chromosome arm, contacts between the quarter of the pairs of arms with the most similar PHRs are 2.8 times denser than between the less similar half (four maps together), 2.4 times without the acrocentric short arms and 2.0 times also without X and Y.
When we also ask that each mate need at least one more edit on every other chromosome than at its own place, the values are 2.1, 1.8 and 1.5, and with at least three more edits 1.6, 1.2 and 0.9, the strictest rule keeping 722 reads in the four maps.
Across all arms the ratio stays between 1.6 and 2.8 under every rule, and in the six-genome flank test below the estimate is positive in all six genomes, so a substantial positive association between PHR similarity and contact density is established.
Whether it is preferential physical proximity localised to the PHRs, as opposed to broader chromosome-end structure or a shared measurement structure, remains open, and the abstract, the Results and the Discussion now say so.

*What we tried and the per-arm caveat.*
Between the original flank statistic and the revised one we built a sequence of analyses: the exact 100 kb window in place of the overlapping 50 kb bins, which carry 73.8% of the PHR-side weight in CHM13 and 37.7% in HG002; the exclusion of the arms whose 100 kb next to the PHR is still PHR sequence; read-level placement filters (mapping quality, the edits at a piece's own place, overlap between the mates, copy number and the edit margin, from 0 to 9 extra edits); a similarity-neutral model that predicts the clean maps from the arms' contact propensities alone, to which adding similarity improves the held-out log-likelihood only modestly; a cis-only contact-free simulation, which is empty after the margin filter (0 of 521 contacts in CHM13 and 2 of 290 in HG002 survive, against 55% and 83% of the real clean-arm contacts); and contacts planted in the flanks, which survive the margin filter at 92.5% and 89.8%, against 10.8 to 12.4% of contacts planted in PHRs.
We also fitted an effect per chromosome arm, the general contact propensity of each end, and it is not a valid control.
The effect is the arm's total contact across all its partners, fitted from the same contact matrix, and under the hypothesis that similarity produces contact that total is partly produced by similarity: the fitted per-arm effect tracks the arm's degree at Spearman ρ of about 0.90, the degree tracks the arm's similarity exposure at 0.30 to 0.39, and so conditioning on the per-arm effect conditions on the outcome.
A propensity measured from a different contact matrix, which cannot hold this outcome, attenuates the ratio much less (1.11 and 1.49 at 0 to 100 and 100 to 600 kb from the PHR, against 1.110 and 1.138 for the same-matrix per-arm effect), which is what a legitimate propensity control would look like.
The per-arm-adjusted ratios (1.110 and 1.138 in the six-genome flank; 2.962, 1.990 and 1.512 in the four-map test) are internal sensitivity only, and the marginal estimates, with no per-arm effect, are the primary result.

*Unique sequence.*
We agree that the submitted values showed the stronger enrichment in the flanks (Referee #3, major point 4).
The submitted flank was the 100 kb next to each PHR, so mostly but not only unique sequence: in the simulation 6.7% of its reads in HG002 and 4.3 to 4.4% in CHM13 are placed on another chromosome, against 41.4% and 32.0 to 32.2% of the reads of the PHRs.
We ran the restriction to uniquely mappable bins, the 50-kb bins in which at least 95% of the simulated reads return to their own chromosome and at most 5% of the placed reads come from another (4.5% of the PHR sequence of HG002, 13.9% of that of CHM13).
There the arm-level Mantel ρ is 0.29 in HG002 Hi-C and 0.08 in CHM13 Hi-C, but reads simulated without any contact between chromosomes give 0.21 and 0.27 in HG002 and 0.33 and 0.38 in CHM13, so this restriction does not separate proximity from misplaced reads.
Pore-C and CiFi have 36 and 5 contacts between these bins, too few for a test.
We did not ask for one uniquely mapped monomer, because it anchors only one side of a contact.
We ask instead that no chromosome holds both pieces, and in the strictest version that each piece fits its own arm better than every other arm and chromosome.
We replaced the B/W comparison, whose logic the referee questions, with the same test next to the PHRs, on the Hi-C pairs of six genomes in which each mate needs at least three more edits on every other chromosome than at its own place.
We took the sequence from the inner edge of each PHR to 1 Mb from it, searched both mates of every pair in the whole genome, and excluded the arms whose 100 kb next to the PHR is still PHR sequence.
With no effect per chromosome arm, the ratio of contact density between the most similar quarter of pairs of arms and the less similar half is 1.55 at 0 to 100 kb from the PHR (95% interval 1.02 to 2.54 from a bootstrap over arms, 0.97 to 2.69 over chromosomes), 1.74 at 100 to 600 kb (1.13 to 2.85, 1.03 to 3.00) and 1.48 at 600 to 1,000 kb (0.88 to 2.47), positive in all six genomes.
The arm-bootstrap interval excludes 1 in the first two bands, so the association stands next to the PHRs, but the middle band is the highest, so it does not decay with the distance from the PHR, and whether it is preferential proximity localised to the PHRs, as opposed to broader chromosome-end structure, remains open.

The submitted flank matrices themselves do not test the sequence next to the PHRs: they summed whole 50 kb bins that overlap the 100 kb window, so up to 50 kb of PHR entered on the PHR side (73.8% of the weight in CHM13, 37.7% in HG002 at 50 kb), and the 100 kb flanks of the acrocentric short arms, Xp and Yp (and Yq in two genomes) are still PHR in the 5 Mb call.
On the same 50 kb bins, reads simulated without any contact between chromosomes give a Mantel correlation of 0.52 to 0.54 in CHM13 (real 0.53) and 0.50 to 0.51 in HG002 (real 0.52).
On the exact 100 kb windows (both mates inside), the correlation is 0.202 in CHM13 and 0.342 in HG002 at 50 kb, and without the arms above 0.101 and 0.160.
In simulated contacts with known places, planted in PHRs, two extra edits leave 99.95 to 100% of the kept contacts on the right arm while 56 to 76% of the correct contacts are lost, and at two or more extra edits at most 1 planted contact of 2,220 is on the wrong arm; the filters change the correlation no more than thinning the same number of contacts at random (0.110 against 0.080, 0.023 to 0.135, in CHM13; 0.143 against 0.146, 0.105 to 0.189, in HG002 at margin 3).

**Changes.**
Results "Contacts between similar subtelomeres", new text.
Fig. 3 and Extended Data Fig. 3 are new.
New Methods sections "Contacts that no single chromosome explains", "Density of contacts between similar arms", "Contacts next to the pseudo-homolog regions" and "Read-level simulation".

### Major point 5

> 5. A control is needed to make the relationship specific to chromosome ends.
> As presented the result is compatible with a generic property of high-identity segmental duplications.
> The decisive control is non-subtelomeric duplications, pericentromeric and interstitial, matched on identity, length and copy number and run through the identical pipeline.
> The authors already cite the resource that makes this straightforward (Jeong et al.).
> If subtelomeric pairs show a steeper relationship the compartment claim is supported, but if not, the result concerns duplication and mappability rather than chromosome ends.

**Response.**
We ran this control on the contacts that no single chromosome explains (major point 4), because the rank correlations of all reads follow the misplaced reads.
We drew pairs of segmental duplications from the same genome (SEDEF calls for CHM13, the HG002 v1.1 release calls for HG002), with both loci at least 1 Mb from chromosome ends and outside acrocentric short arms, so interstitial and pericentromeric.
We matched them to the PHR pairs by caliper matching on identity, alignment length and family copy number (caliper 0.25, up to three controls per PHR pair, without replacement).
The PHR pairs that found controls are 100 of 357 in CHM13 and 215 of 734 in HG002, and the standardized mean differences are 0.06 or less in HG002 and 0.10 or less in CHM13.
For each set we computed the ratio between the contact density of the pairs of loci with a Jaccard similarity above 0.05 and that of the other pairs, with one effect per locus.
In HG002 Hi-C it is 1.1 (95% interval 0.83 to 1.47) for the PHR loci and 1.1 (0.94 to 1.23) for the control loci, in CHM13 Hi-C 1.9 (0.83 to 3.79) and 1.1 (0.91 to 1.42), in Pore-C 1.2 (0.99 to 1.40) and 1.1 (1.03 to 1.15), and in CiFi 1.4 (0.96 to 1.97) and 1.1 (0.84 to 1.32).
The PHR ratio divided by the control ratio is 1.0 (0.74 to 1.41), 1.7 (0.72 to 3.43), 1.1 (0.90 to 1.30) and 1.3 (0.85 to 2.00).
This test conditions on one effect per locus, the same construction as the effect per chromosome arm (major point 4), which is a mediator of the similarity-contact link and not a control, so we read its ratios as internal sensitivity only; it also has no covariates or classes of distance from the telomere.
We agree with the referee that a matched non-subtelomeric duplication control is the decisive test of whether the relationship is specific to chromosome ends, and we thank the referee for the suggestion.
The claim of the paper is confined to the subtelomeric compartment that we map: within it, ends with more similar sequence contact each other more often.
Whether high-identity segmental duplications throughout the genome also contact each other more when they are more similar is a question we do not answer: it needs a survey of all duplicated sequence across the pangenome, the whole HPRC panel and perhaps HPRC v3, run through the same pipeline, which is a study of its own rather than something we can do properly in a matched subsample; we report the matched comparison as an underpowered first attempt and not as evidence that subtelomeres are not different.

**Changes.**
Results "Contacts between similar subtelomeres", second paragraph.
Methods "Matched duplications".

### Major point 6

> 6. Mouse chromosomes are acro/telocentric with essentially no short arm, so a 1 Mb telomere-anchored "p-arm" flank is largely composed of minor and major satellite, which are near-identical between chromosomes, placing these windows at once at the top of the Jaccard axis and at the maximum of the multi-mapping problem.
> The zygotene peak is a p-arm feature while q-arms peak at diplotene.
> Pericentromeric heterochromatin in spermatocytes clusters into chromocenters with its own stage dependence, characterized in the source dataset itself (Zuo et al.), so a zygotene maximum over satellite-rich centromeric ends is as consistent with chromocenter clustering as with the bouquet.
> Since the human maps are somatic, this is the paper's only meiotic evidence.
> Please report mouse PHR repeat composition, re-run the stage analysis with satellite excluded, and state which mouse ends are centromeric.

**Response.**
The referee is right, and the problem goes further than the composition: these reads cannot test contact between mouse chromosome ends.
We repeated the mouse analysis from the reads on a haploid reference of the strain of the experiment and tested the direction of every read pair, as for the human maps (major point 4).
Of 6,272,911 read pairs between PHRs of two chromosomes in the four stages, 80.4% have both mates on minor satellite.
Its 120-bp unit has no site of the restriction enzyme (GATC), and 99.9% of these pairs have their mates on opposite strands, as the two sides of one uncut piece do, where ligations give half.
Among the pairs that are not both on this satellite, 67 contacts have the length of a ligation product and no single chromosome explains them (three or more extra edits, 27 with nine), in four stages with two replicates each, too few for any test of similarity or of stages.
We therefore removed the mouse contact panel, the stage values and the mouse results of the abstract and of the Discussion, and we state in the Results and in the Discussion why the question stays open in meiosis.
Part of what convinced us in the first place may be a real signal, though not the one we took it for: the unmasked mouse map correlates more strongly at zygotene and pachytene than at leptotene and diplotene (0.40, 0.58, 0.63, 0.33 at 20 kb), and that order follows the share of read pairs with both mates on minor satellite (74.7%, 82.4%, 83.5%, 79.2%). It disappears at 50 kb (0.34, 0.32, 0.36, 0.34) and when satellite bins are masked (0.804, 0.807, 0.790, 0.801), and the satellite-free q–q subset is flat across stages (0.55, 0.52, 0.54, 0.54). A stage-dependent change in how much of this chromatin is available for capture, as the referee's chromocenter point would give, could therefore be a real biological signal of meiosis; it is not contact between similar sequences, and these maps cannot separate the two. Mouse short-read maps do not have the resolution to test whether similar ends meet in meiosis.
The ends without satellite do not rescue the test: between two q-arm ends each stage has 26,804 to 33,798 read pairs, only 1.6 to 4.2% of them have the same direction, so nearly all are uncut pieces too, and 4 to 28 per stage are contacts that no single chromosome explains.
Mouse chromosomes are telocentric, so their p-arm ends are the centromere-side ends, and RepeatMasker with Dfam 4.0 finds satellite in 94.4% of the PHR sequence of the p arms (15.61 of 16.53 Mb, GSAT_MM and SYNREP_MM) and in 1.6% of that of the q arms (0.03 of 2.10 Mb).

**Changes.**
Abstract, Results "Contacts between similar subtelomeres", last paragraph, Discussion.
We removed the mouse panel (submitted Fig. 4C).
Methods "Mouse".

### Major point 7

> 7. We agree nominal p-values would be inappropriate given that the same subtelomere recurs in many pairs, but the remedy is a null preserving that dependency: a permutation shuffling PHR labels while holding distance-to-telomere and arm identity, with bootstrap intervals from resampling chromosome ends.
> Fig. 4C needs an explicit test, since "strongest at the zygotene bouquet" appears in the abstract but rests on the ordering of four point estimates.
> The arm-type assortativity (71% versus 49%) is untested and largely built in of 58 within-community pairs, the acrocentric short arms give 10 p–p and C6 six q-arms 15 q–q by construction (~43%), and C6 is itself unstable under resampling.
> Please recompute excluding the acrocentric, pseudoautosomal and C6 communities under a null conditioning on community size.
> Relatedly, "PHR sharing is therefore constrained by chromosome-arm context" (page 4) asserts causality, but a neutral statement about variation explained would be better.

**Response.**
We made these changes in a different form (next to the PHRs, a bootstrap over chromosome arms; in the internal sensitivity form, a jackknife over chromosome arms and a permutation of whole arms), and we removed the stage comparison.

*A null that keeps the dependence.*
The new contact statistic works on pairs of arms, and in its internal sensitivity form it holds one effect per arm, in which an arm that touches all other arms more often does not create a link with similarity; the primary estimates drop that effect, because it is a mediator of the similarity-contact link and not a control (major point 4).
The distance from the telomere enters as 21 classes of the two distances of a contact.
The primary four-map ratios are point estimates of the fitted model; next to the PHRs, in six genomes, the 95% intervals come from a bootstrap over the chromosome arms, which resamples the ends and keeps the pairs that share an end together (Methods, "Contacts next to the pseudo-homolog regions").
In the internal sensitivity form of the test (major point 4) we also computed a jackknife that leaves out one chromosome arm at a time, with all its pairs, and permuted whole arms within the acrocentric short arms, within the arms of X and Y and within the other arms.
These permutations give p = 0.0008 for all ends, 0.0003 without the acrocentric short arms and 0.0046 also without X and Y, and they test whether contact is unrelated to similarity among the arms of one kind (acrocentric short arms, arms of X and Y, other arms) and not the size of the ratio.

*Submitted Fig. 4C.*
We removed the panel and the statement on the zygotene bouquet, because the mouse reads cannot test contact between chromosome ends (major point 6).

*Arm-type assortativity.*
We now test it with arm type permuted across arms and community sizes fixed (20,000 permutations).
Across all communities, 38 of 52 within-community pairs (73%) join two arms of the same type, against 400 of 820 (49%) among all pairs of the 41 PHR-bearing arms (p = 0.003).
Without C7, C6 and the two pseudoautosomal communities, 11 of 25 within-community pairs (44%) join arms of the same type, against 157 of 325 (48%) among all pairs of the remaining 26 arms (p = 0.71).
The referee is right that the excess comes from these communities, and the other communities show no arm-type excess.

*Stability of C6.*
We tested C6 with a bootstrap that resamples the PHRs of every arm 1,000 times and rebuilds the arm-level matrix and trees: C6 is recovered in every replicate by neighbour-joining and by UPGMA, and 11 of the 12 communities with two or more arms are recovered in at least 94% of replicates (Methods, "Statistical controls for the clustering statistics"). When we resample blocks of the graph instead of PHRs, C6 is recovered in 90 to 92% of the trees with 10 kb blocks and in 79% with 100 kb blocks. In the Leiden runs of this test the other five arms of C6 stay together in 98.5% and 98.4% of the runs, and 17q leaves them in 33% and 49%, so 17q is the unstable arm. C6 is softer under other distances.
In an alignment-free check that replaces the graph distance by a k-mer (mash) distance, Leiden gives 16 arm-level communities against our 15 (adjusted Rand index 0.81), and the differences fall in C6, the 2q/20p pair and the placement of 4p.
In Methods we now report community stability across 1,000 Leiden seeds on the final set. We now report the partition that comes out most often, in 754 seeds, in which 3q, 11p, 15q and 19p form C3 and 7p, 9q and 16q form C8. The second partition, in 213 seeds (mean silhouette 0.336 against 0.351), joins these seven arms except 15q in one community, and all other communities are identical. We state in Results and Methods that community assignment summarizes the strongest relationships between arms and that the boundary between C3 and C8 is not fixed by the data.

*The causal sentence.*
We removed "PHR sharing is therefore constrained by chromosome-arm context".
The Results now report the counts and the permutation p-values above without a causal statement.

**Changes.**
Abstract.
Results "Community structure of subtelomeric sharing", last paragraph (arm-type test).
Results "Contacts between similar subtelomeres".
We removed the mouse panel (submitted Fig. 4C).
Methods "Density of contacts between similar arms" and "Pangenome graph, similarity and community detection" (arm-type permutation).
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
We agree that the PHR definition propagates downstream, and we revisited it in five ways.

*A final flank set.*
While we checked the flanks for this point, we found 33 chromosome ends with an assembly error near the telomere, and we excluded them (Methods, Exclusions and flank extraction).
They fall in four groups, an internal telomere and TAR1 (telomere-associated repeat 1) next to an N run (23 ends), an N run that no read crosses (4), a short outer piece ending in telomeric repeat (3), and scaffolding chimeras, including the NA18982 18q flank that the submitted version already excluded (3).
In 30 of them no ONT read crosses the join, 0 to 445 kb from the terminal telomere, whereas 10 to 22 ONT reads cross the N runs of 8 control ends whose joins are correct.
The release labels 26 of the 33 as telomere-to-telomere scaffolds and none as gapless telomere-to-telomere contigs.
We also found that the default wfmash minimizer frequency filter dropped the DXYS20 minisatellite array on Xp, so that no mapping started there.
When we reran wfmash with `-F 0.01` on the 419 X and Y p-arm targets, Xp PHRs shorter than 50 kb went from 22 to 1, and only Xp and Yp PHRs changed.
Response Figure 1 shows one Xp flank, HG03139#2, where the array spans 18 to 80 kb from the telomere: with the default filter 0 to 16 X and Y p flanks align in each 5 kb window from 20 to 65 kb and the PHR stops at 20 kb, against 215 to 317 flanks and a PHR of 500 kb with `-F 0.01` (response/figures/Response_Fig1_xp_filter.pdf). Across the 419 targets 26 PHRs change, 25 longer and 1 shorter (65 to 60 kb).
We excluded the 33 ends and reran wfmash with `-F 0.01` on all targets, and we redid the PHR call and the analyses downstream of it on this final set of 18,794 flanks and 15,641 PHRs.
With this setting on all targets, 400 PHRs on 22 other arms also change length (229 shorter and 171 longer, median change 5 kb shorter, 142 of them on 7q), and the number of PHRs on each arm stays the same.
In the 231 individuals whose ONT reads are aligned to their own assemblies (all but HG002), 130 of the retained flanks hold a place that no ONT read spans with 5 kb on each side, 73 of them at a run of Ns. Without these 130 flanks the call gives 15,547 PHRs on the same 41 arms, and three other PHRs change, by 5 kb.
We also searched the whole contigs of the 465 assemblies for telomeric arrays of at least 1 kb next to a run of Ns.
In 11 retained flanks such an array lies 0.57 to 10.6 Mb from the contig end and no read crosses the join, so these flanks can belong to another arm than the one we assign.
Ten are on acrocentric short arms and one on 14q.
Without these 11 flanks the call gives 15,631 PHRs, no other PHR changes, and the arm-level communities, recomputed from the similarities of the same graph without these flanks, are the same.

*Right-censoring and 5 Mb flanks.*
We repeated the alignment and the PHR call on 5 Mb flanks with the same caller and parameters, on the final set of 18,794 flanks.
Of the 1,110 PHRs that reached 500 kb (of 15,641), 718 are on the acrocentric short arms (median 3.56 to 5.0 Mb per arm, 480 reach the end of the flank) and 388 on Xp and Yp (median 2.44 Mb, the PAR1 boundary).
The other four end between 500 and 615 kb.
In the 231 individuals whose ONT reads are aligned to their own assemblies (all but HG002), 203 of the 703 PHRs that reach 500 kb on the acrocentric short arms and 23 of the 386 on Xp and Yp cross a place beyond 500 kb that no ONT read spans with 5 kb on each side. Without them the median is 4.4 instead of 4.2 Mb on the acrocentric short arms and stays at 2.44 Mb on Xp and Yp.
Within 500 kb the PHR length is identical in 96.6% of flanks (18,161 of 18,794), the 41 arms with PHRs do not change, and outside the acrocentric short arms and Xp/Yp the median stays at 100 kb.
The 101 Yq PHRs grow from 330-335 kb (PAR2) to 425-440 kb, because the satellite next to PAR2 (beta satellite, HSat3 and a composite satellite in the CHM13 annotation) matches sequence that the acrocentric short arms carry 2-5 Mb from their telomere, outside their 500 kb flanks, so all 2,012 added 5 kb windows are shared with acrocentric short arms and none with chrX.
The other 633 change length, 370 of the 443 on 5q (10 or 15 kb longer), all 101 on Yq and 49 of the 354 on 4q (45 of them 10 kb longer) among them.
The censoring is therefore confined to the two compartments that we already treat separately and to those four PHRs, and elsewhere the 500 kb flank moves the inner boundary of some PHRs, most often on 5q, without changing the arms or the median length.
The 3.51 Mb total excludes the acrocentric short arms and the pseudoautosomal regions, and the longest of the 31 CHM13 PHRs that make it up is 295 kb, so the flank does not censor it.
We relabelled the last length column of Fig. 1b as 500+, and its legend now states that this column holds the 1,145 PHRs of 490 kb or more, among them the 1,110 that reach the edge of the 500 kb flank, whose length is a lower bound. We added the 5 Mb result as a sentence after the PHR length distribution and in Methods.
We restricted "walking inward from each telomere until inter-chromosomal similarity disappears" to the 14,531 of 15,641 PHRs that end inside the flank, and we give the 1,110 that reach its edge, 718 on the acrocentric short arms, 388 on Xp and Yp and 4 on other ends, as lower bounds.

*Parameters and their sensitivity.*
We justify each parameter of the call by measuring how much the result depends on it.
Stopping after one, two or three failed windows instead of four gives 15,600, 15,638 and 15,641 PHRs, all on the same 41 arms.
Raising the identity from 95% to 97% or 99% gives 15,613 and 13,824 PHRs, and requiring 10 or 3 alignments per chromosome instead of 5 gives 15,638 and 15,654 PHRs (Methods). Lowering the identity to 90% in the call, on the same alignments, which start from mappings of at least 95% estimated identity, gives 15,919 PHRs on 43 arms: no PHR is lost, 2,442 become longer (by 5 kb in the median) and the 278 gained are 5 to 25 kb long, on 5p (212), 2p (64), 1p and 7q. Windows of 10, 20 and 50 kb give 15,645, 15,645 and 15,646 PHRs, and windows of 2.5 kb, run with a minimum output length of 1.5 kb because 3 kb is longer than the window, give 15,801, the scan always stopping after four failed windows (10 kb with the smallest windows, 200 kb with the largest). The median PHR length goes from 102.5 kb with the smallest windows to 150 kb with the largest (105 kb in the final call). All four sizes add one arm, 5p, on three flanks (first window, shared with 8p) or, at 2.5 kb, on 159 flanks (first 7.5 kb in 158 of them, shared with 19q in 157).
We also repeated the PHR call without alignments. This call replaces the aligner with k-mer distances and keeps the window, the numbers of chromosomes and flanks, the identity level (mash distance 0.05) and the stopping rule.
We sketched every 5 kb window of every flank with mash and counted another flank as sharing the window when one of its windows lay within a mash distance of 0.05.
Of the 18,794 flanks, both calls find a PHR in 15,641, the k-mer call alone in 413 and the alignment call alone in none.
The k-mer PHRs lie on the same 41 arms, plus 5 to 10 kb next to the telomere on 371 chr8q flanks, whose telomeric windows match flanks of chr9, chr16 and chr3, and 10 kb on one chr5p flank.
In a mash screen of the 18,794 flanks against each CHM13 chromosome, chr3p ranks last of 48 arms in sharing with another chromosome, chr14q, chr11q, chr2p, chr18q and chr5p rank 41 to 47, and chr8q ranks 31.
We compared the PHRs with the Ambrosini duplicon annotation (Additional data file 3 of Ambrosini et al. 2007, 1,151 modules and 2,045 aligned duplicons, BLAST at 90% identity or more on repeat-masked 500 kb subtelomere assemblies).
For each of the 40 ends that the annotation covers outside PAR1 (including Xq and Yq, which carry PAR2), we measured the sequence that has a duplicon on another subtelomere and the extent of that sequence from the telomere.
At 95% identity, the identity of our call, 30 ends carry both shared duplicons (3 kb or more) and PHRs, 6 carry neither (2p, 3p, 5p, 8q, 11q and 14q, all PHR-free in our call), no end carries shared duplicons without PHRs, and 4 carry PHRs without shared duplicons (7q, 12q, 13q and 20p).
Across the 40 ends, the extent of the shared duplicons from the telomere correlates with our median PHR length (Spearman ρ = 0.82).
Of the four PHR-only ends, Ambrosini et al. report an unsequenced gap next to the telomere of 20p, with a subtelomeric repeat region that hybridization shows to be extensive and to contain large duplicons, and on 7q, 12q and 13q the PHRs that transposable-element masking removes (423 of 445, 449 of 449 and 446 of 449) are 61 to 71% transposable elements (medians), which their repeat-masked search does not align.
At their own 90% threshold, 2p and 5p also carry 36 and 49 kb of shared duplicons, which fall below 95% identity except for 1.7 kb on 5p.
We measured per-arm detection power by spiking shared sequence into the flanks and repeating the alignment and the call with the paper's parameters.
In every haplotype of each of the seven PHR-free arms we replaced the L bp next to the telomere with the L bp next to the 16q telomere of the same haplotype (sequence that 16q shares with other ends), carrying exactly the substitutions that give identity D to the donor, for L = 5, 20 and 50 kb and D = 95, 97 and 99%, and called 40 haplotypes per arm and condition.
As controls we placed the same inserts right after the natural PHR of 4p, 12p and 17p.
At 99% identity the call finds the insert in 39 or 40 of 40 haplotypes on every PHR-free arm already at 5 kb, and in 40 of 40 at 20 and 50 kb. At 97% it finds it in 36 to 39 of 40 at 5 kb and 40 of 40 at 20 and 50 kb. At 95%, the call's identity threshold, it finds it in 1 to 11 of 40 at 5 kb and 37 to 40 of 40 at 20 and 50 kb.
The controls behave the same way: at 97 and 99% the 4p and 12p PHRs extend over 20 and 50 kb inserts in 40 of 40 haplotypes.
On 17p the PHR extends in at most 35 of 40, because in the other 5 haplotypes the call from the 40 spiked flanks alone truncates the natural PHR (from 50 to 80 kb to 5 to 25 kb in the same call on the unmodified flanks), so the insert lies out of reach.
The spiked calls use the alignments of the 40 spiked flanks only, without the records in which these flanks are queries of other ends, so they are a lower bound of the full call.
On each of the seven arms without PHRs the call therefore detects inserts of 16q sequence of 20 kb or more at 97% identity, and of 5 kb or more at 99% (Supplementary Table 3). Of the seven, only 5p gains PHRs when we change the window size or the number of alignments per chromosome (Methods).

*Recovered fractions of the known systems.*
At 5 Mb the Xp and Yp PHRs end at a median of 2.44 Mb, the PAR1 boundary, so the call recovers PAR1 once the flank is long enough.
In CHM13 the 5 Mb Xp PHR covers all of PAR1 inside the flank (2,393 of 2,393 kb) and ends 2 kb past its boundary, within one 5 kb window, whereas the 500 kb flank lies entirely inside PAR1.
We measured the recovered fractions in CHM13, where the truth is annotated, as the share of the truth inside the 500 kb flank that the CHM13 PHR covers on the final set.
For PAR2 we used the telomere-to-telomere (T2T) PAR annotation (chm13v2.0_PAR.bed), and for 4q/10q and 10p/18p the T2T segmental-duplication calls (SEDEF, chm13v2.0_SD.full.bed) on one end whose partner lies in the flank of the other end.
The CHM13 PHR recovers 99.7% of PAR2 (330 of 331 kb inside the flank), 98.2% of the 4q segmental duplications shared with 10q (180.0 of 183.4 kb), 99.4% of the 10q duplications shared with 4q (180 of 181 kb), 100% of the 18p duplications shared with 10p (241 of 241 kb) and 88.6% of the 10p duplications shared with 18p (70 of 79 kb).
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
Of the 1,696 PHRs lost (one chr14p flank also gains a PHR, so 15,641 - 1,696 + 1 = 13,946), 1,628 lie on four ends, 12q (449, all of its PHRs), 13q (446), 7q (423) and 1q (310). Transposable elements cover a median of 61 to 74% of these PHRs (49% of the PHRs that remain), 1,270 of the 1,696 lost PHRs keep no 5 kb window with 3 kb of unmasked sequence, and the other 426 keep a median of one such window, which does not pass. On these ends the masked call therefore has almost nothing left to test.
When windows with less than 3 kb of unmasked sequence count as failed instead of being skipped, the two masks give 15,604 PHRs on 41 arms and 11,002 on 39 (none on 7q and 12q), with median lengths of 100 and 20 kb.
With mash distances, the arm-level communities of the masked PHRs obtained by skipping windows agree with the 15 communities of the paper as well as those of the unmasked PHRs do: the adjusted Rand index is 0.81 unmasked, 0.81 with satellites and interstitial telomeric repeats masked and 0.79 with transposable elements also masked (40 arms, 12q has no PHR left), and the arm-level distances correlate with those of the paper at Spearman 0.89, 0.87 and 0.91.
We rebuilt the pggb graph and the communities on the same two masked PHR sets. With satellites and interstitial telomeric repeats masked, UPGMA gives the same 14 clusters, and arm-level Leiden gives our 15 communities exactly (adjusted Rand index 1.00). With transposable elements also masked, Leiden gives 17 communities on 40 arms (adjusted Rand index 0.84): C1, C3, C7, C8, C11, C12, C14, C15 and the single-arm communities of 16p, 17p and 4p are unchanged, 13q joins 10p and 18p, 17q separates from the other C6 arms, 9p separates from C5, and 7q stands alone because 12q has no PHR left.

**Changes.**
Results "A whole-genome survey reveals subtelomeric sharing", second paragraph (PHR rule as coded, 5 Mb sentence).
Methods "Alignment, implicit pangenome graph and PHR detection" (identity 97% and 99%, 3 and 10 alignments, repeat-masked calls and their graph communities, recovered fractions of PAR2, 4q/10q and 10p/18p, comparison with the Ambrosini duplicon annotation, per-arm detection power).
Fig. 1b legend (saturation at 500 kb).
Methods "Exclusions and flank extraction" (final flank set, 18,794 flanks).
Methods "Alignment, implicit pangenome graph and PHR detection" (rule as coded, failed windows bridged inside a PHR, stopping-rule and chromosome-count sensitivity).
New Methods section "Alignment-free check of PHR calling".
New Results section "The first two kilobases inside the telomere carry a copy-variable promoter of telomeric repeat-containing RNA".

### Major point 9

> 9. Of 402 gene copies with midpoints in CHM13 PHRs, 215 are unannotated and excluded, leaving K = 187 across 31,235 term combinations, so over half the PHR gene content is invisible.
> The rest are near-identical members of a few amplified families, so one family drives a term.
> Thus, the 25-fold "spermatid development" enrichment rests on 19 copies of a single SEPTIN14-associated duplicon.
> The whole genome is also the wrong comparator, since segmental duplications are generally enriched for particular families.
> Please repeat against identity- and length-matched non-subtelomeric duplications and with copies collapsed to families, reporting how many of the 209 terms survive.
> Otherwise, the abstract should follow the discussion, which describes this more accurately as annotation burden across physical copies.

**Response.**
The referee's arithmetic is correct and we made all three changes.
We report the counts on the final PHR set, whose CHM13 PHR on 8p grows from 10 to 30 kb and on 17p from 15 to 45 kb and takes in two more annotated copies (RPL23AP53 on 8p and SCGB1C2 on 17p), and we now count once the genes that the annotation places twice on the same DNA (73 records in the genome, 16 of them in PHRs), so 402, 187 and 209 become 388, 173 and 189.
Of the 388 gene copies whose midpoints fall in a PHR, 215 carry no Gene Ontology (GO) or Reactome term and cannot enter the test, and over half of these are uncharacterized `LOC` loci.
The 173 annotated copies derive from only 40 gene families, and eight families contribute 127 of them.
117 of the 189 enriched terms draw every one of their copies from a single family.
For 152 of the 173 annotated copies (151 pseudogenes and one long non-coding RNA) the terms are those of the functional gene that NCBI Gene relates to the copy, so they describe its family and not what the copy does.
The 19 SEPTIN14-associated records behind the spermatid development term lie at 10 loci, one subtelomere on each of 10 chromosomes, because the annotation places two records on the same DNA at nine of them.
Counted once they are 10 copies of one family, as the referee says, and the enrichment is 15-fold.

*Copies collapsed to families.*
We repeated the test with one unit per gene family, the gene that supplies each copy's annotation, with the same hypergeometric test, Benjamini-Hochberg correction within each collection, Holm correction across the 31,235 tests and thresholds.
The 173 annotated PHR copies collapse to 40 of 20,225 families, and a family counts for a term if one of its PHR copies carries it (in the background, one of its copies).
None of the 189 terms survives (smallest within-collection q = 0.25, regulation of binding, 4 of the 40 PHR families), 70 keep a nominal p ≤ 0.05, and spermatid development drops to one family (p = 0.15).
The result is the same when a PHR family counts a term carried by any of its copies in the genome, and with copies assigned by any overlap 1 of 189 terms survives (regulation of binding, 5 of 44 families, q = 0.020).
When we instead remove only each term's largest contributing family from the PHR copies, one of the 189 terms stays significant (GO:0045893, positive regulation of DNA-templated transcription, led by DUX4), and the same one does when we remove that family from the background as well.

*Matched non-subtelomeric duplications as target.*
We repeated the test, with the same fixed hypotheses, universe and thresholds, on 155 CHM13 segmental-duplication loci away from chromosome ends (84 interstitial, 71 pericentromeric, 25.4 Mb), the control loci that we matched to 100 of the 357 PHR duplication pairs.
The contact control of major point 5 uses the 111 of these loci that hold 5 kb or more.
These control duplications carry 397 annotated copies from 146 families and support 284 terms, and only 4 of the 189 PHR terms are among them (endosomal transport, recycling endosome membrane, cell division and cytokinesis), each with a different leading family in the two sets.
SEPTIN14 copies alone carry the direct term spermatid development in both sets, 10 of the 173 annotated copies in PHRs and 4 of 397 in the control duplications (fold 2.5, within-family q = 1).
The DUX4 terms are not enriched in the control duplications either, which hold one DUX4 and three DUXA copies.
As a check, the 53 segmental-duplication loci that overlap PHRs, run as a target in the same way, recover all 189 PHR terms among their 192.
We also compared the two sets of copies directly.
Each of the 189 terms is carried by a larger share of the annotated copies in PHRs than in the control duplications, and for 154 of them the difference is significant (one-sided Fisher exact test, Holm correction over the 189 terms, `scripts/ci/m9_phr_vs_control_direct.py`).
Five families (DUX4, DDX11, WASHC1, WBP1L and RPL23A) are the largest contributors to these 154 terms, the copies of one family are not independent, and we had chosen the 189 terms for their excess in PHRs, so this comparison too describes the abundance of a few amplified families.
We report it here rather than in the manuscript.

*The abstract.*
The abstract now says that the gene copies come mostly from a few amplified gene families and that counting each family once leaves no gene-ontology term significantly enriched, and the Results state in the enrichment paragraph "The analysis therefore describes the abundance of a small number of amplified duplicon families, not a functional repertoire of the compartment".

**Changes.**
Abstract.
Results "Functional enrichment within subtelomeric PHRs", rewritten.
Methods "Copy-number-aware gene ontology enrichment", new paragraph on the duplication control and new sentences on the family-level test.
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
We describe the human compartment as one instance of this widespread exchange, resolved across complete haplotypes from a population.

**Changes.**
Discussion, new paragraph "Exchange between non-homologous chromosome ends is not peculiar to humans", with nine added references.

*The report we received numbers the minor points 2, 4 to 8 and 11 to 13, and we answer each of them below under its number.*

### Minor point 2

> 2. The manuscript is framed as reference-free, yet Fig. 1A, Fig. 3, the GO enrichment and Fig. ED2 are anchored on CHM13 alone; please say which analyses are pangenome-wide and which are reference-free.

**Response.**
We added a scope statement at the end of the Introduction.
PHR calling, the sequence communities and the comparison of divergence between and within arms compare the 465 assemblies with one another, without a reference.
CHM13 is the coordinate system of the genome-wide survey (Fig. 1a), of the browser views (Extended Data Fig. 1), of the module maps (Extended Data Fig. 8) and of the genome-wide variants that serve as the baseline of population differentiation.
Its gene annotation is the substrate of the gene-copy enrichment (Extended Data Fig. 2), and its gene copies are the sequences with which we find the copies of the duplicon trees (Fig. 4d, Extended Data Fig. 5).
The contact analyses use the assembly of the genome whose contacts we measured.

**Changes.**
Introduction, last paragraph.

### Minor point 4

> 4. Fig. 1A and 1B disagree: chr3p and chr8q appear PHR-free in 1B while 1A shows high-partner-count signal at those ends.
> We assume these are telomeric or subtelomeric repeats rather than PHRs, but the reader would be better served if the panels agreed, or if called PHRs had their own track in 1A.

**Response.**
The signal at chr3p and chr8q in the submitted Fig. 1a came from short sequences, 72 bp to 2.5 kb, reached through transitive alignment hops.
We redrew Fig. 1a keeping only sequences reached over at least 3 kb.
In the new panel none of the seven arms without PHRs (chr2p, chr3p, chr5p, chr8q, chr11q, chr14q, chr18q) shows a partner chromosome in its terminal 500 kb, even at a single haplotype, so the two panels agree.
The legend states the rule of each panel, and the region track of Fig. 1a marks the called PHRs.
The referee's reading of chr8q agrees with our alignment-free call, which finds sharing only in the first 5 to 10 kb of 371 chr8q flanks, in telomeric windows that match chr9, chr16 and chr3.

**Changes.**
Fig. 1a legend.
Fig. 1a redrawn with a 3 kb minimum length and a 10 kb minimum transitive length, legend, and Methods "Whole-genome implicit pangenome survey".

### Minor point 5

> 5. Fig. 1A: please distinguish rDNA-driven acrocentric PHRs from the general PHRs that are the paper's subject, restore the omitted centromere tracks for chrY, chr14 and chr21 (chr15 shows a centromere plotted over a PHR) and give the insets a color scale distinct from Fig. 1B, since the two encode different quantities.

**Response.**
We drew the centromeres of all 24 chromosomes from the CHM13 cytoband annotation on their own row, so chrY, chr14 and chr21 have their centromere and no centromere lies over a PHR.
We gave the insets a green scale, distinct from Fig. 1b.
Both changes are in the redrawn panel.
The region track now marks the PHRs of this study and, as a separate class, the acrocentric PHRs on the short arms proximal to the ribosomal DNA (rDNA) arrays, from our earlier study.

**Changes.**
Fig. 1a (centromere row, inset colour scale), redrawn.
Fig. 1a region track (PHRs of this study, acrocentric short-arm PHRs as a separate class) and legend.

### Minor point 6

> 6. "Concentrated at chromosome ends" is asserted from Fig. 1A rather than quantified, and prominent interstitial and pericentromeric blocks are visible on chr1, chr9, chr16 and chr20.
> Please give the fraction of high-identity inter-chromosomal windows within ~1 Mb of a telomere against a null accounting for segmental-duplication density.

**Response.**
We quantified it as the referee proposed.
We call a 100 kb window shared when at least one chromosome other than its own is reached by at least 47 haplotypes (10%).
The 1.6% of windows that lie within 1 Mb of a chromosome end (502 of 31,183 measured windows) hold 14.9% of the shared windows (120 of 808).
We permuted the shared label 10,000 times among windows of the same inter-chromosomal segmental-duplication density class, and the expected share at the ends is 7.5%, so the observed share is 2.0 times the expected (95% interval 1.5-2.9 from a bootstrap over chromosomes).
With density classes of any duplication the expected share is 5.0%.
As the referee saw, most shared windows lie elsewhere: of the 688 beyond 1 Mb of a chromosome end, 353 lie on the acrocentric short arms outside the centromere (cytogenetic bands), another 173 in or within 2 Mb of a centromere, and 162 in the rest of the genome, 88 of them in regions that chromosomes X and Y share (74 in the X-transposed region and 14 in PAR1). Inter-chromosomal segmental duplications cover at least half of 516 of the 688.

**Changes.**
Results "A whole-genome survey reveals subtelomeric sharing", first paragraph.
Methods "Whole-genome implicit pangenome survey".

### Minor point 7

> 7. Fig. 4A: the zero-contact floor is explained, but the points forming a flat line along the vertical axis are not; please explain their origin.
> Please also label each B/W value with its assay (Fig. 4B gives 0.054 for Pore-C; page 5 gives 0.028 and 0.0013 for Hi-C), explain what determines pair inclusion given the differing n across panels (2,830; 2,413; 2,757; 688), and give the number of non-zero pairs for CiFi, whose ρ = 0.196 is dominated by ties at the floor.
> It is striking that short-read Hi-C yields the strongest correlation despite comparable pair counts.
> We would be happy if the authors could comment on that.

**Response.**
We replaced the three panels of this figure, and we answer the questions here.
The rank correlations follow the misplaced reads (Referee #1, major point 4), the community matrix also counted the maternal and paternal copies of each arm (Referee #3, major point 4), and the mouse reads cannot test contact between chromosome ends (Referee #1, major point 6).

*Points on the vertical axis.*
These were PHR pairs with Jaccard similarity 0, which share no graph node (630 of 2,830 pairs in HG002 Pore-C on the final PHR set).

*B/W and pair inclusion.*
The B/W of the submitted Fig. 4B was HG002 Pore-C at 20 kb and the values of page 5 HG002 Hi-C at 20 kb (Referee #3, major point 4).
The paper no longer uses B/W.
Each point was one pair of the PHR sequences of one genome, because a contact map holds only its own sample: 2,830 pairs on different chromosomes for the 77 PHR sequences of HG002, 2,757 in CiFi, which lacks one PHR sequence of chr13p, and 688 for the 38 of CHM13.
The 2,413 pairs of the HG002 Hi-C panel came from an earlier run whose pair filter we could not reconstruct.
At 20 kb, 264 of the 2,757 CiFi pairs had non-zero contact.

*Hi-C against Pore-C.*
Most contacts between PHRs of two arms are false in every map: true contacts make at most 27% (HG002) and 38% (CHM13) of them in Hi-C, 37% in Pore-C and 42% in CiFi (Methods).
With MAPQ thresholds from 1 to 10, reads simulated without any contact between chromosomes give a higher correlation in Hi-C than in Pore-C and CiFi (Extended Data Fig. 3).

**Changes.**
Fig. 3 and Extended Data Fig. 3 replaced.

### Minor point 8

> 8. Pedigree text and figures: the PAR1 tract is 138 kb on page 6 but 92 kb in Fig. 5C, and chr5q/chr1p is 28 kb in Fig. 5C but a different length in Fig. 5E.
> The argument that the crossover map shows no chr3 crossover does not hold, since a SNP-based map has little power inside high-identity duplications.
> "The strongest non-acrocentric signal occurred in the paternal comparison" rests on n=3 and should be framed as consistent with expectation, not as evidence.
> The chr21p/chr4p run has a pericentromeric chr4 partner, exactly what a satellite-driven artefact would look like.
> Perhaps they could discuss its implication for the scan's false-positive rate.

**Response.**
- PAR1, 138 kb in the text against 92 kb in the figure.
  PAR1 gives two runs, 92 kb (chrX 10,000-102,000) and 46 kb (chrX 106,000-152,000).
  The 138 kb is their sum, and the text, the Extended Data Fig. 7 legend and the run table now agree.
- PAR1 against its ~2.7 Mb (major point 8).
  We call a run only where the transmitted haplotype is closer to a non-homologous parental sequence than to the homologous one.
  In PAR1 the runs therefore mark where the paternal X of PAN027 (mother) matches the Yp of PAN011 (grandfather) better than his Xp, not the extent of PAR1.
- The chr5q/chr1p lengths.
  We withdrew the candidate and removed the panels that showed it.
- The crossover-map argument and "the strongest non-acrocentric signal occurred in the paternal comparison".
  We removed both.
- The chr21p/chr4p run with a pericentromeric partner.
  It came from the original scan and is absent from the corrected scan.
  The corrected scan still calls three runs between an acrocentric short arm and another chromosome, and in all three the sequence is identical to the parent's own chromosome over the whole run (Methods, "Comparison of every run with the inherited copy").
  Two of them lie in satellite arrays on both sides (beta satellite between chr1q and chr22p, human satellite 3 between chr1q and chr13p) and the third, between chr13p and chr4p, lies in centromeric transition sequence, as the referee anticipated.
  The permuted parent-child pairs (major point 2) show what the scan calls when the inherited copy is absent.
  In the true transmissions, where it is present, 132 of the 135 runs outside PAR1 are the inherited copy.

**Changes.**
Results "Direct test for exchange between non-homologous ends".
Extended Data Fig. 7 legend.
Methods "Pedigree direct-alignment windows" (comparison of every run with the inherited copy, second scan without a mapping filter).

### Minor point 11

> 11. The 232 individuals span five HPRC superpopulations, yet no population-stratified analysis was performed.
> Given the "population-scale" framing, and that subtelomeric duplicon copy number varies between populations, even a descriptive summary of PHR length and community membership by superpopulation would strengthen the claim.

**Response.**
We added a population-stratified analysis and a descriptive summary.
The referee's premise is supported: duplications are more often stratified between human populations than deletions (Sudmant et al. 2015, Science 349:aab3761), so we tested whether subtelomeric sharing differs between superpopulations more than the rest of the genome does.
Hudson F_ST between Africans (AFR) and each non-African superpopulation, computed on a cross-arm label of each PHR sequence over the 16 arm/community blocks in which the label can be tested, is 0.08 to 0.09 (block-jackknife 95% CI -0.02 to +0.20), against genome-wide values of 0.11 to 0.15 that we computed with the same estimator from 35.4 million biallelic autosomal single-nucleotide variants (SNVs) of the same 231 individuals in the HPRC v2 Minigraph-Cactus variant call format (VCF) file.
Within non-Africa the subtelomeric values are 0.00 to 0.01, against 0.03 to 0.10 genome-wide.
Both sides use the same 231 individuals: HG00272 is not in the HPRC v2 graph, so we excluded it and CHM13 from the subtelomeric analysis at input.
Every AFR interval includes both zero and the genome-wide value, and over 15 combinations of label threshold and minimum number of sequences per label the AFR estimates run from 0.05 to 0.22, so for the AFR pairs this statistic cannot tell whether subtelomeric sharing is differentiated like the rest of the genome.
For the non-African pairs the interval lies below the genome-wide value in three of six pairs, and in 30 of the 90 comparisons over the same combinations.
Across the 16 blocks the AFR-versus-non-African values span -0.01 to +0.31, and the cross-arm label differs between superpopulations in five of them (Fisher test, adjusted P < 0.05, Methods). The two PAR1 blocks (Xp and Yp) do not pass that test (adjusted P 0.64 and 0.26), and because Xp and Yp carry the same sequence the cross-arm label cannot separate them.
In the descriptive summary of the final PHR set, all five superpopulations carry PHRs on the same 41 arms, with the same median PHR length of 105 kb and 82.9 to 83.5% of flanks carrying a PHR (Supplementary Table 1).
Each community holds the same share of the PHRs of every superpopulation, within 1.2 percentage points (largest range in C7, the acrocentric short arms, 4.4% of AMR PHRs to 5.6% of EUR PHRs, Supplementary Table 2).

**Changes.**
New Results section "Population differentiation of cross-arm sharing".
Methods "Population differentiation" (genome-wide baseline computed on the same 231 individuals, scripts/popgen/genomewide_fst_hprcv2.py). Methods "Whole-genome implicit pangenome survey" cites the label sources (1000 Genomes Project Consortium 2015, Lewis et al. 2022).
Results, same section: one sentence with these descriptives, citing Supplementary Table 1 (descriptives per superpopulation) and Supplementary Table 2 (community shares per superpopulation).

### Minor point 12

> 12. The 4q/10q community would benefit from being related to the recent complete characterization of D4Z4 (Xiao et al. 2026 Genome Research), and arm-specific behaviour of ends could be connected to telomere length being chromosome-end-specific and conserved across individuals (Karimian et al. 2024 Science).

**Response.**
*Xiao et al. 2026.*
Gene annotation transferred to each assembly places a median of 25 DUX4/DUX4L copies on 4q (range 2 to 82, 354 haplotypes) and 20 on 10q (range 1 to 77, 351 haplotypes), in line with D4Z4 array sizes on complete chromosome 4 assemblies.
For 21 arrays in seven individuals whose complete arrays Xiao et al. also counted on spanning nanopore reads, the two counts agree within one unit in 17.
The read-level analysis of Xiao et al. further resolves the 4qA, 4qB, 10qA and 10qB haplotypes and in-cis duplications of the distal subtelomere on both arms, which we cite.

*Karimian et al. 2024.*
The telomere tracts assembled next to our 18,794 windows reproduce two of the three shortest ends of that study, with 12p and 17p ranking first and fourth of 39 ends without the acrocentric short arms and the sex chromosomes and 20q tenth, but not its longest, with 4q, 12q and 3p ranking 23rd to 32nd.
Our telomeres come from lymphoblastoid cell lines, whose telomere lengths do not represent those of primary tissue (Lucas et al. 2026), rather than from blood, and we did not test whether this explains the difference.
Median telomere length per end shows no significant correlation with how homogenized the end is (Spearman ρ = 0.34 over 35 ends, 95% interval -0.03 to 0.62 from a bootstrap over communities, and ρ = 0.01 when we include the acrocentric short arms and the sex chromosomes).

**Changes.**
Results "Community structure of subtelomeric sharing", C1 paragraph, and Extended Data Fig. 1 legend (DUX4/DUX4L copies per haplotype).
Discussion, telomere-length paragraph.
Methods "Tests of homogenization" (telomere length).

### Minor point 13

> 13. "Unorthodox recombination" in the title is imprecise; "ectopic" or "non-allelic inter-chromosomal" recombination would be accurate, and we would prefer a title that does not assert concerted evolution unless major point 1 is addressed.

**Response.**
We kept the title.
The Introduction defines "unorthodox recombination" as exchange between non-allelic copies, by crossing-over or gene conversion, as opposed to orthodox recombination between homologous chromosomes at the same position.
The word therefore names the non-allelic exchange that the referee describes, and we use it in the title in this sense only.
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
What is new is that high-identity sharing extends to 41 of 48 arms in 465 assemblies and is organized into communities, that tests of homogenization now point to repeated exchange rather than independent duplication (Referee #1, major point 1), that a three-generation pedigree shows no exchange outside PAR1, and that in the human maps contacts are denser between ends that share more sequence, an association that we now establish, while whether it is preferential physical proximity localised to the PHRs remains open.
We removed a sentence that extended a causal loop from the acrocentric short arms to other modules without a test.
The Discussion now states that it remains open whether proximity causes exchange.

**Changes.**
Introduction, last paragraph.
Discussion, first paragraph, the paragraph on the model and the last paragraph.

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
Of the 30 other chromosome ends that share sequence with another chromosome within 5 Mb of the telomere, 28 match the control profile, with sharing in the windows next to the telomere (p < 0.05), and the two exceptions reach one (6p) and four (3p) partner chromosomes.
Twelve of the 28 (4p, 10p, 12p, 16p, 17p, 20p, 1q, 2q, 17q, 19q, 21q and 22q) share sequence only in the first 100 kb, so for these ends the match shows where the sharing lies and not how it falls inward.
The remaining 9 ends share no sequence above this threshold.
With a partner counted at 1, 5 or 24 haplotypes instead of 47, the profile matches 31, 30 and 28 of the 39 ends.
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
The referee is right that the pairwise correlations of the submitted paper cannot show proximity, and we replaced them with an analysis of the contacts that no single chromosome explains, checked with simulations.

*Contacts that no single chromosome explains.*
At least 44 to 68% of the contacts between PHRs of two arms that one chromosome can explain are uncut pieces of DNA with their two sides on two similar ends, and reads simulated without any contact between chromosomes give a correlation as high as the real Hi-C and Pore-C maps (Referee #1, major point 4).
We therefore use only contacts that no chromosome of the genome explains with fewer than three extra edits.
The two pieces have the same direction in 46.8 to 51.7% of them, as in ligations.
We correct for the true contacts that this rule loses between similar ends with simulated true contacts that we mapped and searched like the real reads.

*Covariates.*
The model holds arm type, chromosome size, A/B compartment, Alu and L1 content, and classes of the distance of the two pieces from the telomere.
With them, and with no effect per arm, contacts between the quarter of the pairs of arms with the most similar PHRs are 2.8 times denser than between the less similar half, 2.4 times without the acrocentric short arms and 2.0 times also without the arms of X and Y, and when we also ask that each mate need at least one more edit on every other chromosome than at its own place, 2.1, 1.8 and 1.5, and with at least three more edits, 1.6, 1.2 and 0.9.
The general contact propensity of each chromosome end, which the referee asks us to control for, we did fit as one free effect per arm, and it is not a valid control: the effect is the arm's total contact across all its partners, fitted from the same contact matrix, and under the hypothesis that similarity produces contact that total is partly produced by similarity (the fitted effect tracks the arm's degree at Spearman ρ of about 0.90, and the degree tracks the arm's similarity exposure at 0.30 to 0.39), so conditioning on it conditions on the outcome.
A propensity measured from a different contact matrix, which cannot hold this outcome, attenuates the ratio much less (1.11 and 1.49, against 1.110 and 1.138 for the same-matrix effect), which is what a legitimate propensity control would look like.
The per-arm-adjusted ratios (2.962, 1.990 and 1.512 at the base rule; 1.110 and 1.138 next to the PHRs) are therefore internal sensitivity only, and we report the marginal estimates as the primary result (Referee #1, major point 4).

*Non-independence.*
Next to the PHRs the primary ratios carry 95% intervals from a bootstrap over the chromosome arms, which resamples the ends and keeps the pairs that share an end together, so pairs that share an end are never treated as independent (Methods, "Contacts next to the pseudo-homolog regions").
The four-map ratios we report as point estimates of the fitted model.
In the internal sensitivity form of the test (one effect per arm; Referee #1, major point 4) we also computed a jackknife that leaves out one chromosome arm at a time, with all its pairs, and judged those ratios by these intervals and not by permutations of the arms: without the acrocentric short arms and X and Y, on maps drawn without an excess but with arms that differ (standard deviation 0.3 and 0.5 of the log ratio, which give standard errors of 0.20 and 0.25 against 0.22 in the real maps), the permutations gave p ≤ 0.05 in 24 and 42% of the draws, and the interval left out 1 in 4 and 11%.

**Changes.**
Results "Contacts between similar subtelomeres", Fig. 3, Extended Data Fig. 3.
New Methods sections (Referee #1, major point 4).

### Major point 4

> 4. Page 5, second paragraph under “Subtelomere similarity mirrors physical proximity”; Fig. 4B.
> The authors define B/W as between-community contact divided by within-community contact and state that lower values indicate stronger within-community enrichment.
> They report B/W values of 0.0013 for non-PHR flanks and 0.028 for PHR windows, but describe the latter as showing stronger enrichment.
> Under their definition, the lower value indicates stronger enrichment in the flanks; the PHR value is approximately 21-fold higher.
> Figure 4B reports a separate value of 0.054 from the HG002 Pore-C analysis.
> Please clarify the datasets and normalizations used, reconcile these values, and recheck the interpretation.

**Response.**
The referee is right, and the submitted interpretation was wrong.
The submitted values, 0.0013 for flanks and 0.028 for PHR windows, are HG002 Hi-C at 20 kb, and the 0.054 of the submitted Fig. 4B is HG002 Pore-C at 20 kb.
All three come from balanced contacts, summed over the two windows of a pair and divided by their summed length, without the observed/expected correction that the legend of the submitted Fig. 4B named by mistake.
Under our definition the lower value means stronger within-community enrichment, so the flanks showed the stronger enrichment.
All three values also counted the maternal and paternal copies of each arm, which share a community and have the highest contacts, and most of the other contacts in the PHR windows are misplaced reads (Referee #1, major point 4).
We removed B/W and the community matrix from the paper and test the contacts that no single chromosome explains.
Among these, contacts between arms of one community are not demonstrably denser than the others in the internal sensitivity form of the test (one effect per arm; Referee #1, major point 4): 1.8 times, 95% interval 0.91 to 3.75, and 1.3 times, 0.69 to 2.39, without the acrocentric short arms, intervals that include 1.

**Changes.**
Results "Contacts between similar subtelomeres".
Fig. 3b replaced.

### Major point 5

> 5. Pages 5–6; Methods page 18, first paragraph.
> The human contact maps are from somatic or cultured-cell datasets, whereas the meiotic-stage evidence comes from mouse.
> These data can support an association between subtelomeric sequence communities and contact frequency, but they do not directly establish the proposed mechanism in human meiosis.
> The claim that the effect is strongest at the zygotene bouquet is also descriptive because stage differences were not statistically tested.
> Please either provide a formal stage-comparison analysis or present this conclusion more cautiously.

**Response.**
We removed the mouse contact analysis and with it the comparison of stages, because the mouse reads cannot test contact between chromosome ends (Referee #1, major point 6).
We state in Methods that the human contact maps come from somatic cells, which for Pore-C we infer from the reads, and in the Discussion that the human maps are somatic rather than meiotic and that the meiotic maps of mouse cannot resolve the satellite sequence at the centromere side of its chromosomes.
We leave open whether proximity causes exchange: the maps show that contacts are denser between more similar ends, and whether that association is preferential physical proximity localised to the PHRs, as opposed to broader chromosome-end structure, remains open.
In the Discussion we removed "self-reinforcing", and we now present telomere clustering, ectopic recombination and co-localization as one model consistent with the pattern that our data do not test.

**Changes.**
Abstract.
Results "Contacts between similar subtelomeres", last paragraph.
Discussion, first paragraph, the paragraph on the model and the last paragraph.
Methods "Hi-C, Pore-C and CiFi pipeline" (cell types) and "Mouse".

### Major point 6

> 6. Page 3, second paragraph; Methods pages 14–15.
> The conclusion that PHRs occur on 41 of 48 arms may depend on the selected thresholds: 95% identity, at least five alignments from at least two chromosomes, 5-kb windows, a 500-kb flank, and four consecutive failed windows.

**Response.**
We tested each threshold that the stored alignments let us vary, and we repeated the call without alignments.
- Four consecutive failed windows.
  Stopping after one, two or three failed windows gives 15,600, 15,638 and 15,641 PHRs, all on the same 41 arms.
- The 500 kb flank.
  Extending the flank to 5 Mb carries PHRs past 500 kb only on the acrocentric short arms, on Xp and Yp and on three other arms (1p, 4q and Xq) that stop by 615 kb, with the same 41 arms (Referee #1, major point 8).
- At least two chromosomes.
  Requiring 3, 6 or 15 chromosomes per window leaves 40, 38 and 37 arms (14,343, 13,372 and 10,010 PHRs).
  Requiring one chromosome, which the flank's own chromosome satisfies, gives a PHR on 18,793 flanks and on all 48 arms (letter only, not in the paper).
- The 95% identity.
  On the 18,794 flanks of the final set, raising the identity to 97% or 99% gives 15,613 and 13,824 PHRs (15,641 at 95%), on 41 and 40 arms.
  The 99% call loses the 445 PHRs of 7q and shortens or removes PHRs on 12q (448 removed), 13q (447) and 17p (325), so these ends share sequence at 95 to 99% identity.
  Lowering the identity to 90% in the call, on the same alignments, which start from mappings of at least 95% estimated identity, gives 15,919 PHRs on 43 arms: no PHR is lost, 2,442 become longer (by 5 kb in the median) and the 278 gained are 5 to 25 kb long, on 5p (212), 2p (64), 1p and 7q.
- Five alignments per chromosome.
  Requiring 10 alignments instead of 5 gives 15,638 PHRs on the same 41 arms, and requiring 3 gives 15,654, the 13 additional PHRs being 10 kb on 5p, shared with 11p.
- Window of 5 kb.
  Windows of 10, 20 and 50 kb give 15,645, 15,645 and 15,646 PHRs, and windows of 2.5 kb, run with a minimum output length of 1.5 kb because 3 kb is longer than the window, give 15,801, the scan always stopping after four failed windows (10 kb with the smallest windows, 200 kb with the largest). The median PHR length goes from 102.5 kb with the smallest windows to 150 kb with the largest (105 kb in the final call). All four sizes add one arm, 5p, on three flanks (first window, shared with 8p) or, at 2.5 kb, on 159 flanks (first 7.5 kb in 158 of them, shared with 19q in 157).
  We repeated the call with mash distances on 5 kb windows, without alignments, and both calls find a PHR in 15,641 flanks, the k-mer call alone in 413 and the alignment call alone in none, on the same 41 arms plus 5 to 10 kb next to the telomere on 371 chr8q flanks and 10 kb on one chr5p flank.

The arm count therefore stays at 41 under every threshold we varied except four, the number of chromosomes required per window (37 to 40 arms when we require three or more, 48 when we require one), the identity (40 arms at 99%, 7q lost, and 43 at 90%, 2p and 5p added), three alignments per chromosome (42 arms, 13 PHRs of 10 kb on 5p) and the window size (42 arms with each of the four other sizes, 5p added).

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
The first is the positional profile test of Fig. 1a (major point 2).
The second measures order and orientation of the shared modules along the chromosome ends (Extended Data Fig. 8).
Across 490 pairs of arms (756 combinations of a CHM13 end and a partner arm) and 9.7 Gb of inter-arm alignment, 98.7% of matched base pairs lie in the same orientation relative to the telomere, and order concordance across shared partners is higher within communities than between them (median Spearman ρ 0.77 within and 0.29 between communities, two-sided p = 1 × 10^-5 when we permute the communities over the arms, and p = 1 × 10^-5 when we compare only pairs that share as many partner arms).
Community membership also tracks the module repertoire (Jaccard 0.75 within against 0.57 between communities, same permutation, p = 4 × 10^-5) and the length of the shared blocks (median 14.6 against 10.0 kb).
These differences describe communities defined from the similarity of the arms (of the 42 pairs of arms with a similarity of at least 0.35, 40 lie within a community) and are not an independent test of them.
Arms of one community share sequence content in a consistent orientation and mostly in a similar order, which we cannot assess in C6 (median ρ 0.14), where the median PHR of an arm is only 10 to 45 kb long.
We replaced "similar subtelomeric PHR profiles" in the Fig. 2b legend by "similar PHR sequence content".

**Changes.**
Discussion, first paragraph (module architecture).
New Extended Data Fig. 8.
Fig. 2b legend wording.

### Major point 8

> 8. Pages 6–7, section ‘Ectopic subtelomeric recombination within a pedigree’; Fig. 5.
> The pedigree analysis identifies only a few candidate exchanges in one pedigree.
> These events are not confirmed by independently resolved breakpoints or an orthogonal assay.
> The authors should consistently call them candidate exchanges and avoid using them as strong evidence for recurrent genome-wide ectopic recombination.

**Response.**
We agree, and the revision goes further.
After the corrections no candidate remains (Referee #1, major point 2).
The section is now a direct test with a negative result ("Direct test for exchange between non-homologous ends"), and it concludes that PAR1 is the only exchange between non-homologous chromosomes that we detect in this pedigree.
We no longer use the pedigree as evidence for recurrent genome-wide ectopic recombination.
The evidence for exchange now comes from the population data (Results, "Non-homologous ends are homogenized, most strongly near the telomere").

**Changes.**
Results "Direct test for exchange between non-homologous ends", rewritten.
Abstract.
Extended Data Fig. 7.

### Minor point 1

> 1. Figure 3 (page 11): Please check the left margin and figure bounds at high resolution to ensure that no part of the panel is cropped in the final version.

**Response.**
We checked the panels at high resolution.
The genome browser had cut the track label "SEDEF Segmental Dups" to "EDEF Segmental Dups", and we restored the label.
We found no other cut element.

**Changes.**
Extended Data Fig. 1 panels (submitted Fig. 3).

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
We use the 100 kb windows only for the genome-wide survey of Fig. 1a.
We call PHRs in a separate, complete all-against-all alignment of the 500 kb telomere-anchored flanks, in 5 kb windows walked inward from each telomere, so the PHR call is already ten times finer than the 50 kb windows the referee suggests.
Windows of 10, 20 and 50 kb give 15,645, 15,645 and 15,646 PHRs, against 15,641 with 5 kb, and windows of 2.5 kb, run with a minimum output length of 1.5 kb because 3 kb is longer than the window, give 15,801.
The stopping rule and the number of chromosomes per window change the number of PHRs as follows.
Stopping after one, two or three failed windows gives 15,600, 15,638 and 15,641 PHRs, and requiring 3, 6 or 15 chromosomes per window gives 14,343, 13,372 and 10,010 PHRs.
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
In CHM13, 65 of the 173 annotated PHR copies carry zygotic genome activation.
We now state this dependence in the Results.
We did not run the enrichment per HPRC assembly, for the reason the referee gives.
We recomputed the exact test of zygotic genome activation with fewer DUX4 copies in the PHR target and changed nothing else.
The term stays significant after the global Holm correction down to 5 copies (fold 28.1, Holm 0.049) and fails at 4 (Holm 1).
All 274 haplotypes with both 4q and 10q assembled carry at least 15 DUX4 copies at the two ends together (median 46, maximum 122).
We counted these copies over the 4q and 10q ends, not inside the PHRs. In CHM13, 65 of the 68 copies at these two ends lie inside the PHRs, and if most copies lie inside the PHRs in other haplotypes too, the term stays significant in each of them, with a fold enrichment that follows the array length (77.4 at 15 copies, 186.6 at 45, 238.4 for CHM13's 65 PHR copies).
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
We now state the source of every contact dataset, and its cell type where the release or the BioSample record names it, in the first lines of the Methods section on the contact pipeline.
The human contact maps come from somatic cells where the source is documented, and for HG002 Pore-C, whose release does not name the cells, the Epstein–Barr virus in the reads points to a lymphoblastoid cell line.
The HG002 Hi-C and CiFi data come from the lymphoblastoid cell line GM24385 (NA24385), the HG002 Pore-C data from HG002 (the release does not name the cell source, but 3.6 and 3.9 per thousand of the reads in its two files map to the Epstein–Barr virus with a mapping quality of at least 20, against 1.0 in the CiFi reads and 0.0003 in the CHM13 Hi-C reads, and the virus lacks the same 11.8 kb in Pore-C and CiFi), and CHM13 Hi-C from the CHM13hTERT cell line, derived from a complete hydatidiform mole.
The Hi-C reads of HG00658, NA19036, HG02148 and HG02559, which we added for the test next to the PHRs, come from B lymphocytes.
The mouse reads come from spermatocytes at successive meiotic stages, and we now show that they cannot test contact between chromosome ends (Referee #1, major point 6).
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
The 2,830 pairs were those of the 77 PHR sequences of HG002 on different chromosomes.
The new analysis works on pairs of arms, 801 in HG002 and 688 in CHM13, all pairs of arms with a PHR on different chromosomes except Xp with Yp and Xq with Yq, which are homologs in the pseudoautosomal regions.

**Changes.**
Methods "Density of contacts between similar arms".

### L229-230

> L229-230: In the legend of Figure 5, it's not clear what the dark grey inter-chromosomal exchanges represent.
> Based on the manuscript text, I assume that these represent acrocentric-acrocentric rDNA exchanges.
> As far as I can tell, neither the manuscript text nor the figure legend explicitly describes these exchanges.
> For the sake of clarity, it would be helpful to call them out.

**Response.**
The referee's reading is correct, the dark grey ribbons joined acrocentric short arms.
The revised figure, now Extended Data Fig. 7, no longer has them.
The final scan still calls 131 such runs in the three transmissions, but in all but three the transmitted sequence is identical or closer to the parent's own chromosome, and the second scan calls none (Referee #1, major point 2).
The legend and the colour key state that grey ribbons are same-chromosome chains and the pink ribbon marks PAR1.

**Changes.**
Extended Data Fig. 7 legend and colour key.
Results "Direct test for exchange between non-homologous ends".

### L348-351

> L348-351. A non-essential comment, but I am curious as to the choice of sampling 11.6% of all possible unordered pairs of HPRC assemblies.
> The authors mention that graph connectivity exceeds 99.99% by sampling only 3.5% of possible pairs — was there a particular reason to sample many more pairs than that?
> Related to a previous comment, I wonder if sampling fewer pairs (and decreasing the size of non-overlapping windows in the implicit graph query) would enable the authors to perform a more granular search for PHRs.

**Response.**
We sampled more than the connectivity threshold so that queries need few transitive hops, not only a connected network.
The model reaches a connection probability of 99.99% at 3.2% of the possible pairs, not at the 3.5% we wrote, and we corrected Methods.
Because alignment is symmetric, sampling 11.6% of the ordered pairs connects about 22% of the unordered sequence pairs, which exceeds the diameter-two threshold of the random-graph model for 466 sequences (about 16%), so any two sequences are expected to be linked through at most one intermediate.
We added this reasoning to Methods.
In the pairs we sampled this holds for all 108,345 pairs of sequences: 23,738 are aligned directly and the other 84,607 share at least one sequence aligned to both.
The sampled survey serves only Fig. 1a.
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
| Minimum dataset in a public repository (Zenodo, Figshare, Dryad) | open, the tables behind the figures are in the `data` directory of the GitHub repository and go to Zenodo with the code release [TODO] |
| Statistics conform to Nature's guidelines | done, the paper gives each test with its n and its P value or interval, and a Statistics and reproducibility paragraph in Methods states which tests are one-sided or two-sided |
| Code deposited in a DOI-minting repository and cited | open, Zenodo DOI to be supplied by the authors [TODO] |
| Ethics statement in Methods | open, to be supplied by the authors [TODO] |
| Extended Data as .jpg, .tif or .eps | done, 8 figures and 2 tables as .tif in `submission/fig/ExtendedDataFigures/tif/` (the tables made by `submission/scripts/figures/make_ed_tables_tif.sh`) |
| At most 10 Extended Data items | 8 figures and 2 tables, 10 items. The 33 excluded ends are described in Methods only, with no figure |
| Source Data, one file per figure | done for Fig. 1, 3, 4 and ED1-ED8 (`submission/source_data/`, one sheet per panel, scripts in `submission/scripts/source_data/`). `Source_Data_Fig2.xlsx` (25.2 MB) goes to the journal and Zenodo but not into git, and `make_source_data_fig2.py` rebuilds it |
| Third-party rights table | open [TODO] |
| Reporting Summary and Code and software checklist, updated | open [TODO] |
| Tracked-changes PDF | done, latexdiff 1.4.0 against the submitted version (commit cc7921d), `submission/paper_tracked_changes.pdf` (69 pages, 0 undefined references, rebuilt 2026-12-18). Rebuild with `submission/make_tracked_changes.sh` after the last text change |
