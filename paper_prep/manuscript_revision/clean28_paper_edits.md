# Modifiche proposte a submission/paper.tex dopo l'esclusione delle 28 estremità

Superseded 2026-12-18: the paper excludes 33 ends (18,794 flanks, 15,641 PHRs, call w500final33.f773342), not the 28 of these edits.

Stato al 2026-11-25 21:30 MST. paper.tex non è stato modificato. Numeri delle righe riferiti a paper.tex di oggi.

Fonte dei numeri: chiamata nuova `w500clean.f773342` (stesso programma del paper con la correzione del conteggio dei contig con "chr" nel nome; 28 estremità tolte come bersagli e come partner), `/moosefs/guarracino/HPRCv2/PHR_III/flank5mb/check/out/`. Le 28 estremità sono in `remove28.txt` (22 giunzioni sbagliate e 3 sbagliate per meno di 10 kb da `scripts/phr-detection/flank_joins_read_check.tsv`, più HG03521#2 3q, HG02922#1 Xq e NA18982#1 18q).

## Numeri già ricalcolati

| riga | ora | dopo | come |
| --- | --- | --- | --- |
| 163 | 15,668 PHRs | 15,646 | w500clean.calls.tsv |
| 173 | median 105 kb, mean 144 kb | uguale (105 kb; media 143.8 → 143.7 kb) | w500clean.calls.tsv |
| 841, 845, 856 | 18,826 flanks | 18,799 | 18,827 meno le 28 |
| 856 | 15,668 PHRs (83.2%) | 15,646 (83.2%) | |
| 857-858 | stop after 1, 2, 3 failed windows: 15,624, 15,664, 15,668 | 15,605, 15,643, 15,646 | `scripts/phr-detection/phr_sensitivity.py`: sui dati del paper riproduce esattamente 15,624 / 15,664 / 15,668, 15,668 e 40 / 38 / 37 bracci con 14,369 / 13,422 / 10,030 |
| 858-859 | 25-400 kb gives 15,668 | 15,646 | come sopra |
| 859-860 | 3, 6, 15 chromosomes: 40, 38, 37 arms (14,369, 13,422, 10,030 PHRs) | 40, 38, 37 arms (14,348, 13,358, 10,015 PHRs) | come sopra |
| 859 | 41 arms | 41 | |

Le 5 PHR che cambiano lunghezza per la correzione del programma (+5 kb ciascuna): HG00673#2, HG04199#1, HG04228#2, NA20799#1 chr9q e NA20827#2 chr14p. Le altre 15,641 PHR sono identiche al paper (nome e sequenza).

## Testo da riscrivere

- **Righe 837-841 (esclusione delle estremità).** Oggi descrive solo NA18982 18q, esclusa "prima dell'allineamento" (in realtà la pipeline l'aveva tolta dopo la chiamata). Proposta: descrivere la ricerca di buchi di N e di array telomerici interni in tutte le 18,827 estremità (112 segnalate), il controllo con le read ONT e HiFi di HPRC (read che attraversano la giunzione; read che finiscono nel telomero alla giunzione; lato verso il telomero senza read), e l'esclusione di 28 estremità come bersagli e come partner prima della chiamata delle PHR.
- **Riga 845.** L'allineamento tutti contro tutti è stato fatto su 18,827 estremità; le righe che coinvolgono le 28 escluse sono state tolte prima della chiamata. Il testo dovrebbe dirlo così.
- **Righe 951-953 (Leiden dei bracci).** "we selected the maximum-silhouette partition, 15 communities at resolution 1.16": la divisione usata nel paper ha silhouette 0.332, mentre la divisione più frequente alla stessa risoluzione ha 0.347 (studio con 1,000 semi sulla matrice del paper). Da decidere con i risultati sul grafo nuovo.

## Grafo pggb nuovo senza le 28 estremità (job 2881715, finito il 2026-11-27 alle 22:18 MST; comunità job 2893503, 2026-11-28)

Stessi programmi e parametri del paper (`pggb -p 95`, `odgi similarity --all`), stessi comandi per le comunità (`detect_communities.R --similarity`). Tabelle e log in `paper_prep/_brainstorming/clean28_communities/`, script in `scripts/community_rerun/graph_communities.sbatch` e `scripts/community_rerun/community_matching.py`. La tabella di somiglianza ha 244,797,317 righe, cioè 15,646 × 15,646 coppie più l'intestazione.

- **Comunità dei bracci (Leiden): identiche al paper.** 15 comunità, stessa divisione (ARI 1.0000, 0 bracci spostati), alla risoluzione 1.16, e 15 comunità tra 1.13 e 1.18 come nel testo (righe 986-987). Il testo resta com'è.
- **UPGMA dei bracci: identico al paper.** 14 gruppi, stessa divisione. La silhouette diventa 0.341 (paper 0.342, riga 1060). L'accordo con Leiden resta 12 su 15.
- **Studio con 1,000 semi.** 783 semi danno una divisione con silhouette 0.3475 (15q passa con 11p, 19p, 3q, e 16q, 7p, 9q formano un gruppo a parte), 212 semi danno la divisione del paper (0.3325), 4 semi una con 13 comunità (0.3382), 1 seme un'altra (0.3301). Sulla matrice del paper erano 794, 196 e 10. Resta aperto il punto delle righe 986-987 ("maximum-silhouette partition") descritto sopra.
- **Comunità delle sequenze (k-NN 75, risoluzione 0.8, come nel paper): 50 comunità, ARI 0.9855 con il paper.** Su 50, 42 sono identiche e 46 hanno Jaccard >= 0.9 con la comunità corrispondente del paper. Cambiano due gruppi: le PHR di 1p (361 nel paper in C2 con 10 di 6q) si dividono in due comunità (229 solo 1p, e 206 di 1p con 11 di 6q), e 111 delle 280 PHR di 16q (C12 del paper) passano nella comunità di 20p e 19p (C48). Il paper non nomina comunità di sequenze singole, quindi il testo cambia solo se citiamo il numero 50 (invariato).
- **Comunità delle sequenze: nessuna modifica al paper (verificato 2026-11-29).** In `submission/paper.tex` nessuna frase, tabella o figura usa le 50 comunità di sequenza: `grep` di "sequence-level", "k-NN" e "50 communities" non trova nulla, e la Fig. 1 ha solo i pannelli A e B. Le assegnazioni di sequenza sono lette solo dagli script `paper_prep/figures/{fig1,ed2,ed8}/` (pannello 1d di fig1 e matrice di confusione 2d di ed2 non sono nel paper; la didascalia della ED8 non cita comunità). Se un giorno quegli script si rigenerano, si leggono le assegnazioni di `clean28_communities/seq-k75-r0.8.seq-leiden.communities.tsv`. Solo registro delle modifiche, nessun cambio al testo.
- **Grafo (riga 977).** Con lo stesso comando (`odgi stats -S`, `scripts/community_rerun/odgi_stats.sbatch`) il grafo del paper ha 477,726 nodi e 786,318 archi (come il testo) e 15,668 cammini, quello nuovo 472,268 nodi, 806,660 archi e 15,646 cammini. Nel testo: 477,726 diventa 472,268 e 786,318 diventa 806,660.
- **Fig. 2a.** Rifatta sul grafo nuovo con lo stesso script (`submission/scripts/figures/make_fig2a_pggb_layout.R`; con i dati vecchi riproduce il PNG del paper byte per byte) in `paper_prep/_brainstorming/clean28_figures/Fig2a_pggb_layout.png`. Il layout del grafo nuovo è diverso, quindi due opzioni nuove: `--rotate 152` (l'angolo che riempie di più il riquadro, scala 1.16 volte quella senza rotazione) e `--anchor-nodes` (`fig2a_anchor_nodes.tsv`). Le etichette del paper erano su coordinate scelte a mano. Ora DUX4, OR4F, TUBB8B e PAR2 stanno sul nodo del gene (odgi position all'inizio del gene sul cammino CHM13, `scripts/community_rerun/fig2a_label_nodes.sbatch`). Per SHOX e chr13p i nodi del gene non sono nella componente principale disegnata (anche nel grafo del paper), quindi PAR1 (SHOX) e rDNA (acro) stanno sul punto della comunità più vicino alla mediana della comunità. Da guardare prima di sostituire la figura.
- **Fig. 2b/2c.** Rifatta con la matrice nuova in `paper_prep/_brainstorming/clean28_figures/Fig2bc_jaccard.{pdf,png}` (con i dati vecchi lo script riproduce il PNG del paper pixel per pixel). Unica differenza di ordine: 9p e 20q si scambiano nell'albero e nel blocco C5. Distanze tra bracci: differenza massima 0.0135 (1q-21q), Spearman con la matrice vecchia 0.99908.
- **Statistiche di contatto sul grafo nuovo** (`scripts/community_rerun/graph_contact_stats.sbatch`, `graph_flank_stats.sbatch`, tabelle in `paper_prep/_brainstorming/clean28_contact/`, numeri stampati in `similarity_contact_numbers.md`). Prima di ogni run, con gli input del paper, lo script ha riprodotto una tabella del paper identica (Pore-C a 20 kb per coppia, fianco HG002 a 50 kb). Il B/W non cambia (stesso valore a 4 cifre in tutti i saggi). Il Mantel cambia di 0.004 al massimo. Righe di paper.tex di oggi:
  - Righe 335-336 e 1119-1120: Mantel delle PHR 0.657 diventa 0.653 in HG002 (CHM13 resta 0.656). Fianchi 0.520 diventa 0.519 in HG002 e 0.522 diventa 0.523 in CHM13.
  - Righe 342-343 (10 kb): 0.705 contro 0.379 in HG002 diventa 0.702 contro 0.380, 0.717 contro 0.342 in CHM13 diventa 0.716 contro 0.341.
  - Riga 324 (Fig. 4A, Pore-C): 0.376 e n = 2,830, invariati.
  - Didascalia ED1 (righe 1361-1363): CHM13 0.742 diventa 0.740, CiFi 0.196 invariato, Hi-C HG002 0.616 diventa 0.617 con n = 2,830 invece di 2,413. La tabella del paper ha 2,413 coppie, la riesecuzione con gli stessi input ne dà 2,830 (job 2894189, tabella diversa dalla committata). Le 2,413 coppie in comune hanno lo stesso contatto. Non sappiamo perché il paper ne avesse meno. Decisione (2026-11-28): usiamo tutte le 2,830 coppie. Dove scriverlo, tre punti (lettera ai revisori esclusa):
    1. Didascalia ED1 (riga 1363): `$\rho = 0.617$, $n = 2{,}830$`, e dopo "different assay" aggiungere "all pairs of Fig.~\ref{fig:fig4}A".
    2. Methods, riga 1095-1096, dopo la frase delle 2,830 coppie: "HG002 Hi-C and Pore-C use the same 2,830 pairs." È l'unico punto dove il paper spiega come si formano le coppie.
    3. Solo registro interno delle modifiche (sezione 11 del file per Erik), come correzione: l'ED1 consegnato aveva 2,413 coppie per Hi-C HG002 (un sottoinsieme senza ragione documentata), ora sono tutte le 2,830, e ρ passa da 0.616 a 0.617. Decisione dell'utente (2026-11-28): non va scritto nella lettera ai revisori.
  - Fig. 4a ed ED1 rifatte con le tabelle nuove in `paper_prep/_brainstorming/clean28_figures/` (con i dati vecchi gli script riproducono i PNG del paper pixel per pixel). Copiate in `submission/fig` il 2026-11-28 (paper.tex non modificato).
- Righe 182, 976, 977-978 (matrice $15{,}668$) e 1067 di paper.tex di oggi: "15,668" diventa 15,646 (le righe 163, 890, 892-893 sono nella tabella "Numeri già ricalcolati" con i numeri vecchi di riga).

## Da chiarire

- **Riga 176, "3.51 Mb".** Riprodotto: è la somma delle lunghezze delle PHR di CHM13 fuori dagli acrocentrici p e da X/Y (3.510 Mb; la somma sui bracci della lunghezza media per braccio, contando 0 le estremità senza PHR, dà 3.511 Mb). Con o senza le 28 estremità resta 3.51 Mb (CHM13 non è tra le 28). Il BED data/chm13.phrs.no_acro.bed è un'altra cosa (4.075 Mb).
- **Righe 397, 624, 935 ("18,827 windows").** Le analisi di divergenza e dei telomeri includevano le 28 estremità. Vanno rifatte senza, oppure il testo deve dire che le includono.

## Altre correzioni trovate durante la revisione

- **Righe 1086-1095 (Methods, read multiple; erano 1062-1069 prima degli ultimi commit di paper.tex).** Il testo dice che per Hi-C, Pore-C e CiFi teniamo le read che mappano in più punti e le mettiamo a caso su una delle estremità. Vale solo per Hi-C (HiC-Pro con `MIN_MAPQ = 0` e `RM_MULTI = 0`). Per Pore-C e CiFi, `pairtools parse2` 1.1.3 ha `--min-mapq` 1 per default (non passato nei comandi), mette `!` come cromosoma ai lati con MAPQ 0, e `cooler cload` scarta queste coppie. Conteggi: Pore-C UU 303,703,855 (141,267,621 + 162,436,234) contro una somma di 286,293,292 contatti nel `.mcool` a 5 kb; CiFi UU 39,983,047 contro 35,560,326; le coppie con lati multipli sono 1,359,086,401 MM e circa 360 milioni MU e UM (Pore-C, flow cell 1). Proposta: dire che Pore-C e CiFi usano solo coppie di monomeri con MAPQ >= 1 su entrambi i lati, e che solo Hi-C tiene le read multiple. Questo risponde anche a R1-M4 (contatti ancorati a un monomero mappabile in modo unico) per Pore-C e CiFi, e la Fig. 4A (HG002 Pore-C) usa già solo contatti unici.

## Somiglianza e contatto 3D: modifiche dalle prove per R1-M4, R1-M5, R3-M3 (2026-11-27)

Numeri e prove in `paper_prep/manuscript_revision/similarity_contact_evidence.md` (sezioni indicate). Righe del paper.tex attuale.

- **Righe 344-353 (Results) e 1130-1133 (Methods): togliere l'argomento del "limite inferiore".** Il testo dice che le read multiple, messe a caso, attenuano i contatti in modo simmetrico, spingono rho e B/W verso il nullo, e che un artefatto metterebbe le PHR sotto i fianchi. Le simulazioni nulle dicono il contrario: senza nessun contatto vero tra estremità, i soli errori di mappatura danno un Mantel di 0,755-0,815 in Hi-C e 0,643 in Pore-C, perché una read finisce sulle PHR più simili (sezioni 6-7). Anche l'ordinamento PHR 0,657 sopra fianchi 0,520 non esclude più l'artefatto.
- **Dopo la riga 343 (Results): nuovo paragrafo.** Simulazioni nulle a livello di read con profili di errore presi dalle read vere; calibrazione sulla profondità (gli errori spiegano fino al 56% dei contatti tra PHR in Hi-C HG002, fino all'86% in CHM13, dal 9,0% all'82,0% in Pore-C); Mantel del paper sulle matrici senza i contatti falsi attesi (0,40-0,66 in Hi-C, 0,47-0,48 in Pore-C, p < 0,0001) (sezioni 6-8). Aggiungere (sezione 9): con le read multiple Pore-C dà Mantel 0,567 e 0,691 (50 e 20 kb) e 0,546 e 0,684 dopo la sottrazione degli errori (simulazione realistica), sopra il valore con sole read uniche del paper (0,486 e 0,476), come per CiFi (0,440 e 0,427 a 50 kb).
- **Results: una frase sul controllo con duplicazioni segmentali appaiate.** In Pore-C e CiFi le PHR stanno sopra i controlli (0,420 contro 0,202; 0,191 contro 0,071), in Hi-C no (0,488 contro 0,492), per gli errori di mappatura (sezione 4).
  - Aggiornamento (2026-11-28): le frasi di Pore-C e CiFi si basano su caliper 0.25 e sulle sole PHR appaiate, che bilancia HG002 (differenze standardizzate sotto 0.1 con 215 coppie PHR e 551 controlli): Pore-C 0.434 contro 0.200 (differenza 0.235, intervallo 0.119-0.340, 50 kb), CiFi 0.202 contro 0.072 (0.131, 0.032-0.232). Hi-C HG002 resta nullo (0.533 contro 0.484, differenza 0.049, -0.084 a 0.177). In Methods dire che per CHM13 nessun caliper bilancia le copie con abbastanza coppie, quindi CHM13 Hi-C è riportato con il caliper 0.5.
- **Results o Extended Data: Hi-C con sole read uniche.** Mantel 0,487 in HG002 (MAPQ >= 2) e 0,503 in CHM13 con il bilanciamento che non scarta i bin delle PHR (`cooler balance --mad-max 0`); con il bilanciamento di default CHM13 dà -0,023 perché scarta 19 delle 38 PHR (sezione 3).
- **Methods: nuove sottosezioni.** Simulazioni nulle (Hi-C con HiC-Pro, Pore-C e CiFi con la catena del paper; profili di errore campionati lungo tutti i file), calibrazione, sottrazione degli artefatti alla risoluzione di ogni statistica; controllo con duplicazioni (SEDEF, appaiamento su identità, lunghezza e copie, nuovo grafo pggb, rho per coppia con bootstrap); bilanciamento delle matrici con sole read uniche.
- **Extended Data: tabelle** delle sezioni 4, 7 e 8 del file di prove.
- **Discussion: una frase.** Il contatto Hi-C tra PHR è gonfiato dagli errori di mappatura; la conclusione poggia sulle statistiche corrette e sui saggi con sole read uniche.
- **Fig. 4A: dati invariati.** Nella legenda o nel testo si può dire quale quota dei contatti Pore-C tra PHR può venire dagli errori (9,0-82,0%).


## Somiglianza e contatto 3D: testo proposto (bozza del 2026-11-27, 21:18 MST)

Testo in inglese pronto per paper.tex. Ogni numero viene da `paper_prep/manuscript_revision/similarity_contact_numbers.md` (stampato da `scripts/hic/similarity_contact_numbers.py`). I valori di Pore-C con le read multiple (job 2890449) arriveranno sabato 28/11 e andranno aggiunti alla frase sulla sottrazione. Righe del paper.tex attuale.

### Results: sostituisce le righe 344-353 (da "Both statistics are biased" a "which is not observed.")

```latex
Misplaced reads could create this pattern on their own, because a read from one PHR is most likely to be placed on the PHRs most similar to it.
To measure this, we simulated reads whose two ends come from the same chromosome end, so that every contact between two ends is a mapping error, and we processed them with the same pipelines and with error profiles sampled from the real reads (Methods).
In HG002 Hi-C, the rate at which reads from one PHR were placed on another followed the sequence similarity of the two PHRs (Spearman $\rho=0.774$ over 2,830 pairs).
The simulated matrices alone gave an arm-level Mantel $\rho$ of 0.755 to 0.815 in Hi-C and 0.643 in Pore-C at 50\,kb, as high as the observed values, so a rank statistic cannot separate placement errors from proximity and the flank comparison above does not exclude them.
Scaled to the depth of each dataset, placement errors explain up to 55.7\% of the contacts between PHRs in HG002 Hi-C, up to 85.9\% in CHM13 Hi-C, 9.0\% to 82.0\% in Pore-C and 2.8\% to 7.9\% in CiFi.
After we subtracted the upper bound of the expected errors from each matrix, the arm-level Mantel $\rho$ stayed significant in every assay ($p<10^{-4}$, 10,000 permutations): 0.404 at 50\,kb and 0.574 at 20\,kb in HG002 Hi-C, 0.468 and 0.661 in CHM13 Hi-C, 0.479 and 0.473 in Pore-C, and 0.427 and 0.502 in CiFi with multi-mapping reads kept (Extended Data Table~\ref{tab:ed_simcorr}).
Hi-C restricted to uniquely mapped reads (MAPQ $\geq2$ on both reads) gave $\rho=0.487$ in HG002 and 0.503 in CHM13 at 50\,kb ($p<10^{-4}$).
```

### Results: subito dopo, controllo con duplicazioni segmentali appaiate

```latex
To ask whether subtelomeric PHRs differ from other interchromosomal duplications, we compared each PHR pair with up to three segmental duplications at least 1\,Mb from any chromosome end, matched on identity, length and copy number (Methods).
In HG002 Pore-C, similarity tracked contact more strongly for PHR pairs than for the matched duplications (Spearman $\rho=0.420$ against 0.202, difference 0.218, 95\% bootstrap interval 0.119 to 0.311), and likewise in CiFi (0.191 against 0.071, difference 0.120, 0.032 to 0.213).
In HG002 Hi-C with all reads, PHRs and matched duplications did not differ (0.488 against 0.492, difference $-0.004$, $-0.119$ to 0.118), as expected if placement errors inflate contact between any two similar loci in short reads.
With uniquely mapped Hi-C reads, PHRs lay above the matched duplications in HG002 (0.362 against 0.232 at 20\,kb, difference 0.130, 0.003 to 0.247).
```

### Methods: sostituisce le righe 1086-1095 (da "We reprocessed Hi-C" a "not reads confidently assigned to a single end.")

```latex
We reprocessed Hi-C, Pore-C and CiFi from raw reads against the corresponding T2T reference (CHM13v2.0 or the matched HPRC v2 haplotype).
We processed Pore-C (NlaIII) and CiFi (DpnII) with pore-c-py 2.1.5, minimap2 2.30 and pairtools 1.1.3, and Hi-C with HiC-Pro 3.0.0 and Bowtie2 2.5.3, binning contacts with cooler 0.10.4 and samtools 1.23 under Python 3.12.12 (numpy 1.26.4, pandas 3.0.0, scipy 1.17.0).
For Hi-C we kept multi-mapping reads (HiC-Pro \texttt{MIN\_MAPQ} 0, \texttt{RM\_MULTI} 0, Bowtie2 local mode), so a read that maps equally well to several paralogous ends is placed at one of them at random, and contact inside PHRs is an aggregate over these near-identical ends.
For Pore-C and CiFi, \texttt{pairtools parse2} kept only uniquely mapped monomers (its default \texttt{--min-mapq 1}).
```

### Methods: togliere le righe 1130-1133

Da "Because uniform placement of a multi-mapping read" a "is a lower bound." senza sostituzione.

### Methods: nuova sottosezione dopo "Hi-C, Pore-C and CiFi pipeline"

```latex
\subsection*{Read-level simulation of placement errors}

For each chromosome end we defined an end domain (the PHR window plus its 100\,kb centromere-ward flank) and simulated reads with no contact between ends.
For Hi-C, the first read of each pair started uniformly in the end domain and the second lay at a distance $s$ with $P(s)\propto1/s$ on [1\,kb, 500\,kb], towards the telomere or the centromere at random, at 40 read pairs per kb of end domain (863,400 pairs over 77 HG002 ends, 425,600 over 38 CHM13 ends).
For Pore-C and CiFi, each read held $K\geq2$ monomers ($K-2$ Poisson with mean 2, at most 20), each the NlaIII or DpnII restriction fragment at a position drawn in the same way, joined by the restriction site, at 20 reads per kb of end domain.
We ran two error models.
In the first, Hi-C reads (250\,bp in HG002, 150\,bp in CHM13, as the real reads) carried 0.2\% substitutions, Pore-C reads 0.5\% substitutions, 0.25\% insertions and 0.25\% deletions, and CiFi reads one tenth of these rates.
In the second, each simulated Hi-C read took the length, base qualities and mismatch positions of a random real read of the same mate, with random bases over its 5$'$ soft clip and the sequence of the partner locus over its 3$'$ soft clip, and each Pore-C read took the substitution, insertion and deletion rates of a random real read and each monomer the soft-clipped fractions of a random real monomer.
We sampled the real reads at regular intervals along every input file (every 3,000th Hi-C read in HG002, every 1,500th in CHM13, every 2,000th Pore-C read), because the first reads of a file carry more errors than the rest.
Mapped with the same options, the second model matched the real reads in mismatches per aligned base (HG002 Hi-C read 1: 1.17\% simulated, 1.15\% real) and in the fraction of pairs passing MAPQ $\geq1$ and $\geq2$ (58.5\% and 7.2\% simulated, 54.7\% and 7.48\% real).
We processed the simulated reads with the pipelines above and counted the contacts placed in the PHR of another end.

\subsection*{Depth calibration and subtraction of expected errors}

For each end we computed a scale factor, the ratio of real to simulated raw cis contacts inside its PHR window at 5\,kb.
For a pair of ends, the expected false contacts are the simulated contacts multiplied by a scale factor, and we took the smaller and the larger of the two ends' factors as lower and upper bounds.
We subtracted the upper bound from each raw matrix pixel by pixel at the resolution of each statistic (50 and 20\,kb), set negative pixels to zero, balanced the matrix as for the original one and recomputed the arm-level Mantel test.
As controls, the subtraction applied to a simulated matrix in place of a real one left no contact between ends, and without subtraction the procedure reproduced the original tables exactly.

\subsection*{Hi-C with uniquely mapped reads}

From the HiC-Pro valid pairs we kept the pairs with MAPQ $\geq1$ or $\geq2$ on both reads and built the matrices as above.
In this setup Bowtie2 gives multi-mapping reads MAPQ 0 or 1, so MAPQ $\geq2$ keeps uniquely mapped reads.
Because the default \texttt{cooler balance} filter masks low-coverage bins, which in CHM13 at MAPQ $\geq2$ removed the bins of 19 of 38 PHR windows, we balanced the CHM13 matrices with \texttt{--mad-max 0}, which kept all 38.

\subsection*{Matched segmental duplication control}

We took the SEDEF segmental duplications of CHM13 and HG002 whose two copies lie on different chromosomes, merged the copies on each chromosome into loci, and described each pair of loci by identity (weighted by aligned length), total aligned length and copy number (the mean number of other chromosomes the two loci share duplications with).
A PHR pair has both loci overlapping a PHR, and a control candidate has both loci at least 1\,Mb from either chromosome end.
For each PHR pair we chose up to three candidates nearest in identity, log length and log copy number within 0.5 standard deviations, each used once (HG002: 380 of 734 PHR pairs matched, 1,069 controls).
We built one pggb graph per genome from all PHR and control loci with the parameters used for the PHRs, computed Jaccard similarity with \texttt{odgi similarity}, computed contact per pair as above, and compared Spearman $\rho$ between similarity and contact for PHR and control pairs, with 95\% intervals from 1,000 bootstrap resamples of loci.
```

### Extended Data: una tabella (`tab:ed_simcorr`)

Colonne: saggio, Mantel del paper, Mantel nulla (simulazione realistica), contatti tra PHR spiegati dagli errori (min-max), Mantel dopo la sottrazione a 50 e 20 kb. Righe: Hi-C HG002, Hi-C CHM13, Pore-C, CiFi con read multiple, Hi-C MAPQ >= 2 HG002 e CHM13. Una seconda tabella con il controllo SD (righe della sezione 4 di `similarity_contact_numbers.md`).

### Discussion: una frase

```latex
In short-read Hi-C, placement errors explain up to 55.7\% of the contact between PHRs in HG002 and up to 85.9\% in CHM13, and they follow sequence similarity. The association between similarity and contact holds after we remove the expected errors and in long-read Pore-C and CiFi, where PHRs exceed matched segmental duplications.
```

### Methods e Results: un solo Mantel parziale (decisione del 2026-11-29: un test generale, non due)

Un solo test, su Hi-C di HG002 e CHM13, Pore-C e CiFi, con tutti i controlli. Numeri in `similarity_contact_numbers.md` (sezione "Partial Mantel with A/B compartment and Alu/L1"). La nota di Erik non va citata come secondo test.

```latex
To test whether repeat content or nuclear compartment explains the association, we repeated the arm-level Mantel test controlling for arm type, acrocentric and X/Y arms, PHR length, chromosome size, the general contact propensity of each end, the A/B compartment of each end (first Hi-C eigenvector at 100\,kb) and its Alu and L1 content (median fraction of the terminal 500\,kb windows of 12 individuals), each as pair sum and absolute difference.
The partial correlation stayed significant in every matrix ($p<10^{-4}$, 10,000 permutations of arms): 0.619 in HG002 Hi-C, 0.684 in CHM13 Hi-C, 0.370 in Pore-C and 0.260 in CiFi, against 0.624, 0.676, 0.393 and 0.281 without the compartment and repeat covariates.
```

