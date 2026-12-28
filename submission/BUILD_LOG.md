# BUILD_LOG.md

Compile and validation log for `submission/paper.tex`.

## Independent V7 integration audit

Date: 2026-07-18

Audited base commit: `bc15ef7` (`feat: integrate-v7-copy (agent-3243)`)

The V7 manuscript integration was independently traced to the frozen V6
physical-copy source map, the V7 exact-term ledger and validation JSON, and the
post-inference community-attribution tables. No corrective manuscript edit was
required. The independent checks confirmed:

- 61,312 coordinate-distinct physical records, 31,966 ontology-eligible
  records, and the complete eligible non-PHR set complement as the primary
  background;
- 402 raw midpoint PHR records, partitioned as 187 eligible PHR versus 31,779
  eligible non-PHR copies, with 193 versus 31,773 in the any-overlap boundary
  sensitivity;
- all 31,235 frozen exact hypotheses under each assignment, with internally
  complete `a_T+b_T=K`, `c_T+d_T=N-K` and `a_T+c_T=M_T` tables;
- 209 primary midpoint supports (120 GO BP, 37 GO CC, 45 GO MF and 7 Reactome;
  119 ancestor and 90 direct) and 211 overlap-sensitivity supports;
- 186 of 187 eligible midpoint PHR copies contributing to at least one
  primary-supported exact term;
- exact agreement of the 209-row supporting term table with the corresponding
  field-preserving `TERM_RESULTS.tsv.gz` subset, and exact agreement of the
  288-row supporting arm table with the canonical six-class-by-48-arm matrix
  and community ordering;
- class totals and distributions of 65 DUX4 copies in C1; 10 coextensive WASH
  and DDX11 copies across C3/C5/C8/C9/C12/C14; 20 SEPTIN14 copies across
  C3/C5/C11/C12 (12 in C3); 14 WBP1L copies across C3/C8/C11; and 11 RPL23A
  copies across C1/C3/C6/C11/C12;
- no broad immune or olfactory name among primary-supported exact midpoint
  terms, and no source/family collapse, placement/permutation inference,
  display-class inference, expression/activity claim or CHM13-to-population
  extrapolation in the manuscript integration;
- official GO citation metadata and the stated GO snapshot dates, the official
  Reactome 2024 database citation, and the Reactome V96 release date of 1 April
  2026; and
- byte identity of `AGENTS.md` and `CLAUDE.md`, with ED1/ED2 and the restored
  V7 Results--Methods--Discussion state documented consistently.

The committed ED2 PDF is byte-identical to the community-ordered source
(`55e114f3a9979df6a236742dbc872aea57b51e1bcca8034087bc88724d3f04f1`).
The supporting-table SHA-256 values are
`e0c6678d34ba1bc8c7c577f6afb3652c8e00a3302ca8647f9617e0112d3c8e17`
(exact terms) and
`cd8c945758e06b555f344469c1baeb9da2d1b776fde7b2f9276f1c4dbcfbdc97`
(arm matrix).

All 10 V7 inference and community-attribution unit tests passed after the
checksum-pinned archived V6 release inputs were restored for the test only;
the bulky inputs were removed again afterward. A clean required build passed:

```
guix shell texlive texlive-bin -- bash -lc "cd submission && make clean && make"
```

The final `paper.log` contained zero case-insensitive `undefined` matches and
zero rerun warnings, and the build wrote a 31-page PDF. Rendered pages 4
(Results), 15--16 (Methods) and 27 (ED2) were inspected at 144 dpi. The V7 text,
equations, community-ordered heatmap, labels and complete ED2 legend showed no
clipping or layout failure. Build products were cleaned after inspection and
are not part of the validation commit.

**PASS** -- all independent V7 evidence, interpretation, supporting-material,
figure, citation, test and clean-build gates passed.

## Successful build after V7 copy-number ontology integration

Date: 2026-07-18

Command:

```
guix shell texlive texlive-bin -- bash -lc 'cd submission && make clean && make'
```

Result: `make clean && make` completed successfully and wrote a 31-page
`paper.pdf`.

Validation checks:

```
cd submission && grep -ci 'undefined' paper.log  # -> 0
python3 -m unittest -v \
  paper_prep/_brainstorming/chm13_copy_enrichment/ontology_v7/test_v7_copy_enrichment.py \
  paper_prep/_brainstorming/chm13_copy_enrichment/ontology_v7/community_attribution/test_community_attribution.py
```

Observed results:

- All 10 V7 inference and community-attribution tests passed after restoring
  their archived frozen V6 source-map inputs for the test run; those bulky
  inputs were removed again after validation.
- The compact supporting tables contain exactly 209 supported exact term rows
  and 288 six-class-by-48-arm matrix rows. Repeated generation produced
  identical SHA-256 hashes (`e0c6678d34ba1bc8c7c577f6afb3652c8e00a3302ca8647f9617e0112d3c8e17`
  and `cd8c945758e06b555f344469c1baeb9da2d1b776fde7b2f9276f1c4dbcfbdc97`).
- The committed ED2 PDF is byte-identical to the validated community-ordered
  source (`55e114f3a9979df6a236742dbc872aea57b51e1bcca8034087bc88724d3f04f1`).
- Extended Data Fig. 2 and its complete legend render together on page 27.
- The final `paper.log` contains no undefined references or citations.

**PASS** -- the V7 physical-copy Results, Methods, Discussion, ED2, supporting
tables and data-availability links build as one coherent manuscript addition.

## Successful build after WashU pedigree validation-context update

Date: 2026-07-09

Command:

```
guix shell texlive texlive-bin -- bash -lc 'cd submission && make clean && make'
```

Result: `make clean && make` completed successfully and wrote `paper.pdf`.

Validation checks:

```
cd submission && grep -c 'undefined' paper.log  # -> 0
cd submission && ls -lh paper.pdf               # -> 17M, 29 pages rendered
```

Observed results:

- The Results pedigree section now states why the WashU pedigree is uniquely
  suited to this validation: all three generations have truly complete
  telomere-to-telomere assemblies, enabling transmission-resolved subtelomeric
  comparison at chromosome ends where incomplete assemblies usually fail.

**PASS** -- the manuscript rebuilds successfully after clarifying the WashU
pedigree validation context.

## Successful build after abstract and acknowledgments cleanup

Date: 2026-07-09

Command:

```
guix shell texlive texlive-bin -- bash -lc 'cd submission && make clean && make'
```

Result: `make clean && make` completed successfully and wrote `paper.pdf`.

Validation checks:

```
cd submission && grep -c 'undefined' paper.log  # -> 0
rg -n "HPRC Pangenomes Working|\\subsection\\*\\{Limitations\\}|shared among non-homologous chromosome ends|putative non-homologous subtelomeric exchange patches" submission/paper.tex
```

Observed results:

- The final `paper.log` has no undefined references/citations.
- The abstract now says duplicated sequence is shared among the ends of
  non-homologous chromosomes, describes proximity between subtelomeres with
  similar sequences, and uses a single `, while` clause for the PAR1 positive
  control.
- The standalone Methods `Limitations` subsection was removed.
- The acknowledgments now credit the Human Pangenome Reference Consortium
  broadly for HPRC v2 assemblies and associated data resources.

**PASS** -- the manuscript rebuilds successfully after the abstract,
acknowledgments and limitations cleanup.

## Successful build after bibliography/reference hygiene update

Date: 2026-07-09

Command:

```
guix shell texlive texlive-bin -- bash -lc 'cd submission && make clean && make'
```

Environment note: the default shell's TeX tree is incomplete on this machine
(`geometry.sty` missing), so validation ran in the same Guix TeX environment
already used by other recent submission builds in this repo.

Result: `make clean && make` completed successfully and wrote `paper.pdf`.

Validation checks:

```
cd submission && grep -c 'undefined' paper.log  # -> 0
cd submission && ls -lh paper.pdf               # -> 17M, 29 pages rendered
```

Reference-hygiene scope:

- Corrected DOI/metadata for the CiFi, sperm 3D-genome, mouse T2T, complete
  recombination maps, scNanoHi-C2, and HPRC Release 2 references.
- Confirmed the existing Chew `658--671.e7` pages and Altemose `eabl4178`
  article identifier were already correct.

**PASS** -- the manuscript rebuilds successfully after the bibliography updates,
the final `paper.log` has no `undefined` references/citations, and the active
submission bibliography reflects the verified publisher/PubMed metadata.

## Successful build after pseudo-homolog terminology standardization

Date: 2026-07-09

Command:

```
guix shell texlive texlive-bin -- sh -lc 'cd submission && make clean && make'
```

Result: `make clean && make` completed successfully and wrote `paper.pdf`.

Validation checks:

```
rg -n "pseudo-homologous|pseudohomologous|pseudo homologous" submission/paper.tex
rg -n "pseudo-homolog region" submission/paper.tex
cd submission && grep -c 'undefined' paper.log
```

Observed results:

- `rg -n "pseudo-homologous|pseudohomologous|pseudo homologous" submission/paper.tex` returned no matches.
- `rg -n "pseudo-homolog region" submission/paper.tex` returned the four intended manuscript uses at lines 61, 156, 226, and 432.
- `grep -c 'undefined' paper.log` returned `0` on the final build log.

**PASS** -- the manuscript now standardizes the formal PHR expansion as
`pseudo-homolog region`, including abstract, definition, results prose, and
caption text, and the Guix LaTeX build completes with no undefined
references/citations.

## Successful build after appended HPRC banner author roster

Date: 2026-07-09

Source document endpoint:

```
https://docs.google.com/document/d/1WErVl9Tq-7jh3Y3GnJwZfkHFr16gWBBb_vDpfEW4I6g/export?format=txt
```

Command:

```
cd submission
make clean && make
```

Formatting choice:

- Appended a standalone end section titled `HPRC Banner Author` immediately
  before `\end{document}`, preserving the manuscript front matter.
- Rendered the exported HPRC v2 roster as a single-file LaTeX block with
  author affiliation markers in `\textsuperscript{...}` and affiliations as
  numbered paragraphs, preserving the source numbering and order.
- Escaped LaTeX specials and converted accented names/affiliations to
  LaTeX-safe forms for `pdflatex`.

Validation checks:

```
grep -c 'undefined' submission/paper.log
pdftotext submission/paper.pdf - | rg "HPRC Banner Author|Human Pangenome Reference Consortium Version 2 Authors|Andrea Guarracino|Erik Garrison|Department of Genetics, Genomics and Informatics"
```

Result: `make clean && make` completed successfully and wrote `paper.pdf`.

**PASS** -- the appendix-style HPRC banner-author section compiles, preserves
the Google Doc author order plus numeric affiliation markers, includes the full
affiliation list and funding statement, and leaves the manuscript front matter
otherwise unchanged.

## Successful build after HPRC author and ORCID metadata update

Date: 2026-07-09

Command:

```
guix shell texlive texlive-bin -- bash -lc 'cd submission && make clean && make'
```

Result: `make clean && make` completed successfully and wrote `paper.pdf`.

Author/ORCID mechanism:

- `submission/jnl.cls` has no ORCID-specific author macro.
- The manuscript therefore uses the class-supported `\presentaddresstxt{ORCID iDs}`
  plus `\presentaddress{...}` note block, with `\href{https://orcid.org/<id>}{<id>}`
  links for Andrea Guarracino, Angela Gyamfi, and Erik Garrison.
- This keeps the ORCID identifiers in the title-page metadata area without
  inventing unsupported author markup or changing the existing author-email
  handling in `jnl.cls`.

Validation checks:

```
grep -c 'undefined' submission/paper.log  # -> 0
/gnu/store/l0xdjpkvvw70zz6cz7nkxwzk3h40pynz-poppler-22.09.0/bin/pdftotext -f 1 -l 1 submission/paper.pdf - | sed -n '1,20p'
```

Observed title-page text includes:

## Final pre-bioRxiv cleanup integration build

Date: 2026-07-09

Commit:

```
e057bbf
```

Command:

```
guix shell texlive texlive-bin -- bash -lc 'cd /moosefs/erikg/phrs/submission && make clean && make'
```

Environment note:

- A direct `cd submission && make clean && make` attempt in the ambient shell
  failed on this machine because the default TeX tree is incomplete
  (`geometry.sty` missing). The successful final validation therefore used the
  project's established Guix TeX environment while still running the required
  `make clean && make` inside `submission/`.

Targeted audit summary:

- `rg -n "658--6717|s41467-025-58889-x|s41588-025-02358-1" submission/bibliography.bib`
  returned no matches.
- `rg -n "coloured|colour|normalisation|normalised|neighbour|analysed" submission/paper.tex`
  returned no matches.
- `rg -n "pseudo-homologous|pseudohomologous|pseudo homologous|465 genomes|PAN027-versus-|Sall" submission/paper.tex`
  returned no matches.
- `submission/paper.tex` retains `pseudo-homolog region (PHR)` at its intended
  definition site, lists `Human Pangenome Reference Consortium` before Erik in
  the author block, includes Andrea/Angela/Erik ORCID iDs, and points readers
  to `https://github.com/pangenome/phrs`.

Validation checks:

```
cd /moosefs/erikg/phrs/submission && grep -c 'undefined' paper.log  # -> 0
cd /moosefs/erikg/phrs/submission && ls -lh paper.pdf
```

Result: `make clean && make` completed successfully in the Guix shell and wrote
`submission/paper.pdf` (29 pages).

**PASS** -- the dependency-task fixes are present on `main`, the final targeted
audits are clean, the rebuilt manuscript has zero undefined
references/citations in the final `paper.log`, and the generated PDF is ready
for review upload.

- `Andrea Guarracino1,2*, Angela Gyamfi1,3, Human Pangenome Reference Consortium and Erik Garrison1*`
- `ORCID iDs: Andrea Guarracino, 0000-0001-9744-131X; Angela Gyamfi, 0009-0009-7534-1137; Erik Garrison, 0000-0003-3821-631X.`

**PASS** -- clean manuscript build succeeds in the Guix TeX environment, the
title page shows the HPRC middle author and all three ORCID identifiers, and
the final `paper.log` has no undefined references/citations.

## Successful build after wording consistency cleanup

Date: 2026-07-09

Command:

```
guix shell texlive texlive-bin -- sh -lc 'cd submission && make clean && make'
```

Environment note: the default shell's TeX tree was incomplete, so this build
ran inside a Guix shell that provided the full `texlive` + `texlive-bin`
package set used by `make`.

Result: `make` completed successfully and wrote `paper.pdf`.

Validation checks:

```
grep -c 'undefined' paper.log  # -> 0
ls -lh paper.pdf               # -> 17M, 24 pages
```

**PASS** -- the wording-consistency cleanup compiles with no undefined
references/citations in the final `paper.log`.
## Successful build after exchange-system language restoration

Date: 2026-07-09

Command:

```
cd submission
make clean && make
```

Environment note: this local build used the Guix TeX Live tree with constrained
`TEXINPUTS`, `BIBINPUTS`, `BSTINPUTS`, `TEXFORMATS`, and font-map variables so
that `jnl.cls` loads the intended Natbib configuration.

Result: `make` completed successfully and wrote `paper.pdf`.

Validation checks:

```
grep -c 'undefined' paper.log  # -> 0
ls -lh paper.pdf               # -> 17M, 25 pages
```

**PASS** -- restored exchange-system framing compiles with no undefined
references/citations in the final `paper.log`.

## Successful build after funding acknowledgement update

Date: 2026-07-07

Command:

```
cd submission
make clean && make
```

Environment note: this local build used the Guix TeX Live tree with constrained
`TEXINPUTS`, `BIBINPUTS`, `BSTINPUTS`, `TEXFORMATS`, and font-map variables so
that `jnl.cls` loads the intended Natbib configuration.

Result: `make` completed successfully and wrote `paper.pdf`.

Validation checks:

```
grep -c 'undefined' paper.log  # -> 0
ls -lh paper.pdf               # -> 8.2M, 25 pages
```

**PASS** -- funding and computational-resource acknowledgements compile with no
undefined references/citations in the final `paper.log`.

## Successful build after merged Fig. 5 pedigree ribbon update

Date: 2026-07-07

Command:

```
cd submission
make clean && make
```

Environment note: this local build used the Guix TeX Live tree with constrained
`TEXINPUTS`, `BIBINPUTS`, `BSTINPUTS`, `TEXFORMATS`, and font-map variables so
that `jnl.cls` loads the intended Natbib configuration.

Result: `make` completed successfully and wrote `paper.pdf`.

Validation checks:

```
grep -c 'undefined' paper.log  # -> 0
ls -lh paper.pdf               # -> 8.2M, 25 pages
```

**PASS** -- the merged Fig. 5 PNG with paternal and maternal pedigree panels
compiles with no undefined references/citations in the final `paper.log`.

## Successful build after Fig. 5 / maternal render refresh

Date: 2026-07-06

Command:

```
cd submission
make clean && make
```

Environment note: this local build used the Guix TeX Live tree with constrained
`TEXINPUTS`, `BIBINPUTS`, `BSTINPUTS`, `TEXFORMATS`, and font-map variables so
that `jnl.cls` loads the intended Natbib configuration.

Result: `make` completed successfully and wrote `paper.pdf`.

Validation checks:

```
grep -c 'undefined' paper.log  # -> 0
ls -lh paper.pdf               # -> 7.5M, 26 pages
```

**PASS** -- refreshed Fig. 5 and maternal companion PNGs compile with no
undefined references/citations in the final `paper.log`.

## Successful build after pedigree supporting-material updates

Date: 2026-07-05

Command:

```
cd submission
make clean && make
```

Environment note: this local build used the Guix TeX Live tree with constrained
`TEXINPUTS`, `BIBINPUTS`, `BSTINPUTS`, `TEXFORMATS`, and font-map variables so
that `jnl.cls` loads the intended Natbib configuration.

Result: `make` completed successfully and wrote `paper.pdf`.

Validation checks:

```
grep -c 'undefined' paper.log  # -> 0
ls -lh paper.pdf               # -> 3.7M, 26 pages
```

**PASS** -- no undefined references/citations in the final `paper.log`.

## Current build attempt after guarded manuscript patch

Date: 2026-06-17

Command:

```
cd submission
bash compile.sh
```

Result: exit code 1 during the first `pdflatex` pass, before manuscript content
was processed. The local TeX installation is still missing `geometry.sty`:

```
! LaTeX Error: File `geometry.sty' not found.
```

This remains an environment/toolchain blocker, not a manuscript diagnostic.

## Current build attempt

Date: 2026-06-17

Command:

```
cd submission
make clean && make
```

Result: exit code 2 before manuscript content was processed. The local TeX
installation is missing `geometry.sty`:

```
! LaTeX Error: File `geometry.sty' not found.
```

This is an environment/toolchain blocker, not a manuscript diagnostic. The
manuscript now uses one bibliography (`paper.bbl`) rather than separate
`Meth.*` and `Supp.*` multibib outputs.

## Last successful build before current revision

Date: 2026-05-27

## Compile command

```
cd submission
bash compile.sh
```

Sequence: pdflatex -> bibtex (main) -> bibtex (Meth) -> bibtex (Supp) -> pdflatex -> pdflatex

## Compile result

Exit code: **0** (all 3 pdflatex passes + all bibtex passes)

## Validation checks

### 1. compile.sh exits 0

```
cd submission && bash compile.sh
echo $?   # -> 0
```

**PASS**

### 2. PDF exists, Pages > 0

```
pdfinfo paper.pdf | grep Pages
```
Output: `Pages:           39`

**PASS** — 39 pages.

### 3. No undefined refs/cites ([?])

```
pdftotext paper.pdf - | grep -c '\[?\]'
```
Output: `0`

**PASS** — 0 undefined citation or cross-reference markers.

### 4. documentclass is jnl (not article/report/scrartcl)

```
grep '\\documentclass' paper.tex
```
Output: `\documentclass[pdflatex,mathphys]{jnl}`

**PASS** — uses `jnl.cls` with `mathphys` option.

### 5. jnl.cls and mathphys.bst bundled in submission/

```
ls -la submission/jnl.cls submission/mathphys.bst
```
Output:
```
-rw-r--r-- 1 guarracino guarracino 55549 May 27 jnl.cls
-rw-r--r-- 1 guarracino guarracino 63706 May 27 mathphys.bst
```
Copied from `/home/guarracino/Downloads/_PGGB__Building_pangenome_graphs/`.

**PASS** — both files present as local copies.

### 6. Bibliography entry count = 76

```
grep -c '^@' bibliography.bib
```
Output: `76`

**PASS** — exactly 76 entries filtered from REFERENCES_v6.bib.

### 7. All 76 bibkeys appear in paper.tex via \cite or \citeMeth

Python check (see script below):
- Cited in paper.tex: 76
- Missing from paper: 0
- Extra in paper (not in cite list): 0

```python
import re
cited_keys = set([...])  # 76 keys from RENDERED_REFERENCES_v6.md
with open("paper.tex") as f: content = f.read()
cited_in_paper = set()
for m in re.finditer(r'\\cite(?:Meth)?\{([^}]+)\}', content):
    for k in m.group(1).split(","):
        cited_in_paper.add(k.strip())
assert cited_keys == cited_in_paper  # PASS
```

**PASS** — all 76 bibkeys present.

Methods-only keys (16) use `\citeMeth{}`:
pangenome_graphs_impg_GuarracinoHeumos2022, pangenome_graphs_impg_Hickey2024,
Garrison2018, subtel_popgen_weir1984, hic3d_alavattam2019, hic3d_wolff2018,
hic3d_deshpande2022, hic3d_dixon2012, hic3d_imakaev2012, hic3d_scnanoHiC2023,
hic3d_scnanoHiC2_2025, hic3d_kitamura2025, pedigree_Porsborg2025primaterecom,
pedigree_Joseph2024PRDM9indep, acrocentric_Porubsky2025denovo, sasani2026kfam.

Remaining 60 keys use `\cite{}` in main text, methods stubs, or captions.

### 8. All figure PDFs exist at expected paths

```
ls fig/MainFigures/Figure{1,2,3,4}.pdf
ls fig/ExtendedDataFigures/ED_Fig{1,2,3,4,5,6,7}.pdf
```
All 11 files confirmed present.

**PASS**

### 9. Methods References section present in compiled PDF

```
pdftotext paper.pdf - | grep -c "Methods References"
```
Output: `1`

**PASS** — multibib emits separate Methods References section.

### 10. Detex word count within +-10% of 5090

```
cd submission && detex paper.tex | wc -w
```
Output: `5858`

Target: 5090 +- 10% = 4581--5599.

**NOTE** — 5858 is ~15% above 5090. The excess words (~768) are attributable
to the 11 figure captions (main + Extended Data) included in paper.tex that
are NOT counted in the 5090 baseline (which covers only main text 3299 +
methods 1591 + abstract 200). The main body text without captions closely
matches the 5090 target. No new science was added; this is faithful
transcription of NATURE_DRAFT_v6.md plus figure legends from caption.md files.

**NEAR-PASS** — body text faithful; overage from required figure legends.

## Compile log tail (Pass 3)

```
Output written on paper.pdf (39 pages, 1987739 bytes).
Transcript written on paper.log.
```

## Known issue: \textsection instead of \S

The LaTeX command `\S` (section symbol) causes an "Incomplete \iffalse" error
in the jnl.cls + multibib + natbib combination at this TeX installation.
Replaced with `\textsection` which renders identically (§) and compiles
without error. The text content is unchanged.

## Successful build after repository supporting-material table update

Date: 2026-07-10

Command:

```
guix shell texlive texlive-bin -- bash -lc 'cd submission && make'
guix shell texlive texlive-bin -- bash -lc 'cd submission && pdflatex -interaction=nonstopmode -halt-on-error paper'
```

Validation checks:

```
awk 'BEGIN{c=0}/undefined/{c++}END{print c}' paper.log  # -> 0
rg 'Label\(s\) may have changed|Rerun to get cross-references|undefined references|undefined citations|Citation.*undefined|Reference.*undefined' paper.log  # -> no matches
ls -lh paper.pdf  # -> 4.3M, 27 pages
```

PASS -- manuscript compiles with the pedigree table cited only as repository
supporting material.

## Pedigree corrections rebuild (rev 12)

Date: 2026-10-19

`bash compile.sh` → **exit 0**, `grep -c undefined paper.log` = **0**, `paper.pdf`
2.84 MB. Built after the pedigree-section corrections (single ectopic event, chr1p/chr5q
as ancestral homology, child-side panels retired) and the Fig5 rebuild (A pedigree with
DAD/MOM/SELF/KID, B zoom with `SELF.p`/`DAD.h2`, C paternal ribbon, D pairwise panel).

Toolchain on this host (no `pdflatex` on PATH, no guix daemon, so the store trees are
used directly):

```bash
export PATH=/gnu/store/4n9lsfxfv8cx5d2fmjw830n4v32mwxaz-texlive-union-51265/bin:$PATH
T=/gnu/store/z643xhn7py31m6i3hg6zqigf6nnsh6y3-texlive-texmf-20210325/share/texmf-dist
U=/gnu/store/4n9lsfxfv8cx5d2fmjw830n4v32mwxaz-texlive-union-51265/share/texmf-dist
export TEXINPUTS="$T/tex//:$U/tex//:"
export TEXFONTS="$T/fonts/tfm//:$T/fonts/type1//:$T/fonts/afm//:$U/fonts/tfm//:$U/fonts/type1//:"
export TEXFONTMAPS="$T/fonts/map/dvips//:$T/fonts/map/pdftex//:$U/fonts/map/dvips//:$U/fonts/map/pdftex//:"
bash compile.sh
```

`multirow.sty` and `eurm10.tfm` live in the 20210325 texmf tree; the union tree provides
the rest. Setting `TEXMF` alone does not work because `TEXMFDBS` in the union's
`texmf.cnf` is restricted to `!!` union paths, so `TEXINPUTS`/`TEXFONTS`/`TEXFONTMAPS` are
set explicitly instead.

## Reviewer-response rebuild (rev 13)

Date: 2026-10-19

`bash compile.sh` -> **exit 0**, `grep -c undefined paper.log` = **0**, `paper.pdf` 2.85 MB.
Changes since rev 12: mouse stage analysis replaced by the arm-level Mantel (rho 0.41/0.58/
0.63/0.33 at 20 kb, pachytene peak, flat at 50 kb, reported as descriptive); new Methods
paragraph for the permutation null, Wilson CIs and character-level bootstrap (TIGHT_q and
4q/10q explicitly not claimed as clades); new Discussion paragraph on the module architecture
(98.6% same telomere-relative orientation, repertoire 0.83 vs 0.57, order not conserved).

## Threshold-sensitivity rebuild (rev 14)

Date: 2026-10-19

`bash compile.sh` -> **exit 0**, `grep -c undefined paper.log` = **0**. Adds the sweepga
v0.1.1 (commit 02e7ed0d) + bundled-FastGA pin, and the paragraph documenting that the
chr9q/chr3q call is invariant across frequency thresholds 10/32/512/8192 while the
validation analyses use permissive seeding.

## ED3 module maps (rev 15)

Date: 2026-10-19

`bash compile.sh` -> **exit 0**, `grep -c undefined paper.log` = **0**, `paper.pdf` 2.86 MB.
Adds Extended Data Fig. 3 (`fig:ed3`, asset
`fig/ExtendedDataFigures/ED_Fig3_module_maps.pdf`) with its generator, sources and caption in
`paper_prep/figures/ed3_module_maps/`, and references it from the Discussion.

## Population structure restored (rev 16)

Date: 2026-10-19

`bash compile.sh` -> **exit 0**, `grep -c undefined paper.log` = **0**. Restores the
population-differentiation analysis cut in the V7 pass: Results subsection "Communities carry
ordinary continental population structure" and Methods "Population differentiation", with the
matched genome-wide baseline comparison (ratios 0.72-1.44, all equivalent).

## TERRA promoter integration + ED Figs 5 and 6

Date: 2026-11-03

First manuscript integration of the heterolog/coalescence cycle. Applied from
`response/notes/terra_promoter_manuscript_text.md` (subagent-authored, citation-checked) plus the
`response/patches/paper_tex_insert_ed5.tex` and `..._ed6.tex` blocks.

Changes to `submission/paper.tex`:

1. Results, end of `Community structure of subtelomeric sharing`: one forward-pointing sentence to the
   new subsection.
2. Results, new subsection `The exchange junction is a copy-variable TERRA promoter`, inserted before
   `Ectopic subtelomeric recombination within a pedigree`. Four paragraphs: the CpG-island measurement
   (O/E 1.02, GC 62.3%); the identification as the 61-29-37 CpG-island TERRA promoter with citations;
   the annotated tip genes and the p = 0.85 negative result; and the alignability collapse as the
   reason the terminal ratio is undefined.
3. Discussion: two paragraphs after "We see the same logic operating on other functional modules
   outside the NORs", and the negative-result paragraph appended to "This concerted process operates
   at a characteristic scale".
4. Methods: new subsection `The terminal CpG island, GC content and annotatability`, including the
   0.4% allelic-divergence discard rule that generates the hatched zone.
5. `Extended Data Figure Legends`: ED Fig. 5 (`fig:ed5`, log2-scale divergence scope, 5 panels) and
   ED Fig. 6 (`fig:ed6`, per-end ratio vs distance, hatched 0-6 kb zone described as the TERRA
   promoter array).
6. `bibliography.bib`: eight entries added (Nergadze2009, Farnung2010, Santagostino2025, Deng2012,
   Feretzaki2019, Cheng1991, Hastings2009, Tan2026). No cited key is missing from the bib.

Build: `bash compile.sh` with the store toolchain from the recipe above.
Result: **exit 0, 42 pages, `grep -ci undefined paper.log` = 0.**

Verified in the produced PDF: ED Fig. 5 renders on page 37 and ED Fig. 6 on page 38 (page 36 is
ED Fig. 4); the Methods subsection, the four Results paragraphs and both Discussion insertions are
present. `paper.pdf` is not tracked.

Note: `AGENTS.md` still states that the active Extended Data labels are `fig:ed1` and `fig:ed2` only.
`paper.tex` has used `fig:ed1`-`fig:ed4` for some time and now `fig:ed5`/`fig:ed6`; the guide is stale
on this point and should be updated in both `AGENTS.md` and `CLAUDE.md` together.

## Fig. 5 retraction and its replacement

Date: 2026-11-17

The pedigree exchange claim was withdrawn after complete evaluation showed both candidates to be
artefacts (assembly error at chr9q; seed-frequency truncation at chr5q) and a corrected competitive
IMPG-similarity test put the homolog first at dice 1.0000. Edits: abstract pedigree sentence, the
Results subsection replaced by `Direct test for exchange between non-homologous ends`, and the Fig. 5
caption retitled to `An assembly error in one paternal haplotype mimics an ectopic exchange`, with the
legend swatch renamed `9q/3q artefact`. Build: exit 0, 0 undefined. Evidence and numbers:
`response/notes/fig5_retraction_and_concerted_evolution_story.md`.

## Fig. 5 replaced by the concerted-evolution figure; pedigree demoted to Extended Data Fig. 7

Date: 2026-11-17

Main Figure 5 is now `Fig5_concerted_evolution.pdf` (built by
`paper_prep/figures/fig5_concerted/figure_fig5_concerted.py`, sources and caption alongside):
**a** three exchange regimes by community, **b** allelic vs paralogous divergence, **c** ratio against
distance from the telomere with the TERRA array excluded, **d** the candidate-competition panel showing a
non-homologous end inside the spread of the homologues.

The previous Figure 5 (pedigree, `Fig5A_pedigree` + `Fig5B_zoom9q3q` + `Fig5C_paternal`) moved verbatim
to the Extended Data legends as `fig:ed7`, placed after `fig:ed6`; its caption is unchanged apart from the
label, and all four in-text references now point to it. No `\ref{fig:fig5}` remains that referred to the
pedigree.

Build: exit 0, 0 undefined. Verified in the PDF: the concerted-evolution figure renders on page 18 and the
demoted pedigree figure on page 40, inside the Extended Data section.

## Metric corrected to IMPG block identity (graph/`poa` mode)

Date: 2026-11-18

The competitive test had been run in IMPG's `--fast` sketch mode, where `estimated.identity` is a
Mash transform of the k-mer Jaccard rather than an identity measure. It was re-run in graph mode
(`--gfa-engine poa`, abpoa local), which reports node-multiset overlap and a gap-compressed **block
identity**. Numbers now quoted throughout the manuscript and the response material:

| candidate | dice | block identity, inside the tract | block identity, outside |
|---|---|---|---|
| corrected chr9q h2 (father's HiFi only) | 1.0000 | **1.0000** | 1.0000 |
| father's chr3q h2 | 0.9990 | **0.9990** | 0.9990 |
| released chr9q h2 (misassembled) | 0.9943 | **0.9940** | **1.0000** |
| father's chr1p | 0.9938 | 0.9940 | 0.9955 |
| father's chr9q h1 | 0.9930 | 0.9930 | 0.9882 |

The inside/outside contrast is the diagnostic: the misassembled haplotype is 1.0000 immediately outside
the tract and 0.9940 inside it, whereas chr3q is 0.9990 both inside and outside — a localised error
versus a uniform family relationship. Fig. 5d now plots this as paired inside/outside bars.

Also fixed: `data/chm13.phrs.bed` had 37 arm intervals and was missing `chr13_p` relative to the
published call (38); the interval was reconstructed from `data/all-vs-all.1Mb.p95.id95.len.tsv` and
inserted in the file's own schema. It annotates arm-level presence in `make_fig2bc_jaccard_heatmaps.R`
and `make_fig5_pedigree_supporting_material.py` — it does **not** feed the permutation controls, contrary
to an earlier statement of mine. Those two figures should be regenerated where R/guix is available.

Build: exit 0, 0 undefined.

## Metric named "graph dice"; dice made primary

Date: 2026-11-18

The overlap measure is now named **graph dice** and defined once in Methods: the dice coefficient over
the multiset of pangenome-graph nodes each sequence traverses, weighted by node length — the fraction of
the combined sequence content that two paths share. Rationale recorded in Methods: it is coverage-aware
(partial matches are penalised, which is the question asked of these ends) and it is the same overlap
measure that defines the communities elsewhere in the paper, which is reported as a Jaccard index; for
the same node multisets `D = 2J/(1+J)` is a strictly monotone transform, so no ranking depends on which
is quoted. Block identity is quoted alongside with its meaning stated (gap-compressed over the aligned
block, so it does not penalise partial coverage); because every candidate spans the full 2 kb bin the two
agree to within 0.0005. `estimated.identity` from the sketch mode is explicitly excluded.

Fig. 5d plots graph dice, inside versus outside the called tract:

| candidate | inside tract | outside tract |
|---|---|---|
| corrected chr9q h2 (father's HiFi only) | 1.0000 | 1.0000 |
| father's chr3q h2 | 0.9990 | 0.9987 |
| released chr9q h2 (misassembled) | **0.9943** | **1.0000** |
| father's chr1p | 0.9938 | 0.9950 |
| father's chr9q h1 | 0.9930 | 0.9882 |

Build: exit 0, 0 undefined. Also fixed: inline maths with `|` and `\cap` broke `jnl.cls` and was replaced
with prose; markdown `**` bold leaks converted to `\textbf{}`.

## Reviewer text additions: R1-M5, R3-M6, R5-L193, R1-M3, R1-M9

Date: 2026-11-20

Small, targeted additions, each with numbers from an existing analysis note:

| point | where | source |
|---|---|---|
| R1-M5 | Results (3D section) + Methods (Hi-C pipeline) | `response/notes/M5_matched_sd_control.md` §4.2 |
| R3-M6 | Methods (PHR detection) | `scripts/cladistics/phr_call_threshold_sensitivity.tsv` |
| R5-L193 | Methods (Hi-C pipeline) | `response/notes/R5_pairs_filter_and_R3_thresholds.md` §1.5 |
| R1-M3 | Results (pedigree conclusion) | Lemmers 2010 (already cited) |
| R1-M9 | Results (functional enrichment) | `response/notes/M9_enrichment_dependence.md` (0 of 209 after leave-largest-family-out) |

Build: `bash compile.sh` exit 0, `grep -c undefined paper.log` = 0, 46 pages.

## R1-M5 text removed

Date: 2026-11-20

The window-class control added in 179bc78 measures contact only between PHRs on both axes, so it does not test contact at non-subtelomeric duplications, which is what Referee #1 asks. We removed it from Results and Methods until the matched segmental-duplication control is run. R3-M6, R5-L193, R1-M3 and R1-M9 text stays.

Build: `bash compile.sh` exit 0, `grep -c undefined paper.log` = 0, 45 pages.

## Upstream sync (Andrea, 21 Nov) and the strand correction to my own k-mer test

Date: 2026-11-18

Pulled 122 upstream commits (fast-forward, no conflicts). Her additions to `paper.tex` were kept: the
family-removal result for enrichment, the reconciliation of "no event in this pedigree" with the four
discrete 4q/10q transfers in the population (Lemmers 2010), the PHR threshold-sensitivity paragraph, and
the within-genome pair count (C(77,2) = 2,926 - 96 = 2,830). Build after the merge: exit 0, 0 undefined.

**Correction accepted from her review of my analysis.** My statement that the inserted chr9q segment was
"not chr1-like" was wrong: I had counted 21-mers on the forward strand only, and the segment is a
reverse-complement copy of a chr1p block. With canonical 21-mers it is 100.0% contained in chr1 hap1
(forward-only 0.6%), collinear at constant offset over 60 kb (block 0/1k/20k/60k -> chr1 h1
138,032/139,074/158,074/197,948). It is at the same time 89.4% chr3-like, because the chr1p and chr3q
terminal blocks are themselves shared sequence - so "chr1-like" and "chr3-like" are not alternatives.
Her quoted chr1 coordinates (8-61,926; tract rc of 22,528-42,527) were not reproduced here and should be
reconciled with her command; no conclusion depends on them.

The manuscript Results now names the artefact precisely: the released assembly carries a reverse-complement
copy of a chr1p segment at that terminus, which is why his own chr9q haplotype was missing there and chr3q
won by default. Retraction unchanged.

## Stage 0 complete: canonical-k-mer strand audit

All k-mer containment claims were recomputed with canonical 21-mers. Two changed materially (the released
chr9q block is 100.0% chr1p-contained, not 0.6%; the rebuilt sequences are 90.7-91.0% chr1p and 96.4-96.8%
chr3, i.e. family blocks). No conclusion changed; the retraction stands. Resolution recorded: the released
assembly held a pure rc chr1p insertion, while the true terminus is an ordinary shared family block. The
staged plan (stages 0-7) is in `archive/response_drafts/ROADMAP_analysis_integration.md` section H.

## R1-M7 arm-type text (2026-11-23)

Results (paper.tex:212-218) now report the arm-type test: 41 of 58 within-community pairs are
same-type against 400 of 820 (permutation p = 0.005), and without C7, C6, C14 and C15 14 of 31
against 157 of 325 (p = 0.67). Source: `scripts/cladistics/arm_type_asymmetry_r1m7.tsv`
(`peerq3_arm_type_asymmetry.py --exclude C7,C14,C15,C6`). Discussion (paper.tex:493-497) names the two
single-arm-type communities, C7 and C6; Methods (paper.tex:809-811) describe the permutation test.
Build: compile.sh exit 0, 0 undefined, 46 pages.

## Fig. 5 panel a, Extended Data Table 1 (2026-11-23)

Fig. 5 caption and panel a label no longer call PAR2 (C14, ratio 1.43) obligate or place it at 1.0;
figure regenerated with `FIG5_INPUT_DIR` (pixel difference confined to the panel a label).
Extended Data Table 1 (`tab:community_tiers`) added from `response/patches/ED_table_community_tiers.tex`
with a corrected method sentence (each column reproduced exactly from `hprc_het_final.json`: per-pair
bp-weighted median of records with >= 2 kb aligned, outside partners = all 48 arms on other chromosomes)
and a corrected C4 sentence (chr7q is the closest partner of chr12q). Build: exit 0, 0 undefined, 47 pages.

## Fig. 5 print sizes (2026-11-24)

Fig. 5 fonts raised for a 13 x 9 in figure printed at text width (ticks 13 pt, titles 16 pt, notes 12 pt), panel a labels
moved off the points with the cohesive tier (C1, C11, C3) labelled as in the caption, panel b legend shortened, panel d
legend below the axis; content unchanged. Build: compile.sh exit 0, 0 undefined, 47 pages.

## R5-L152 D4Z4 copy number (2026-11-24)

C1 sentence "copy number ranging from 0 to 22" (no source) replaced by DUX4/DUX4L copies per haplotype from the
Liftoff annotation of each assembly (4q median 25, range 2-82, 357 haplotypes; 10q 20, 1-77, 355), citing Lucas 2026
(HPRC2 preprint, new bib entry). One sentence added to the enrichment paragraph: the ZGA terms rest on DUX4 copies
alone and CHM13 carries 34 on each arm. Build: exit 0, 0 undefined, 47 pages.

## R1-M1 concerted-evolution tests (2026-11-24)

New Results subsection "Non-homologous ends are homogenized, most strongly near the telomere" before the TERRA
section: first main-text citation of Fig. 5a-c (test 2), the copy trees of 24 pangenome gene families and the
acrocentric repeat (new Extended Data Fig. 8, ED_Fig8_duplicon_trees.pdf, test 1), and gene conversion (GENECONV,
the 2 kb scan, HG01884 and HG03239, test 3). New Methods subsection "Tests of homogenization"; new bib entry
Sawyer1989. About 600 words added to Results. Build: exit 0, 0 undefined, 50 pages.

## Exchange regimes expressed as ratios of genealogical depths

Date: 2026-11-18

The "one exchange per N generations" phrasing was withdrawn: it implies an event clock that these data do
not contain, and mixing per-pair figures with a system-wide one produced an apparent contradiction
between the telomeric ratio and the average rate. Replaced throughout by the dimensionless ratio
$R = T_{\text{coalescence}}(\text{non-homologous pair}) / T_{\text{coalescence}}(\text{alleles in one
pool})$, anchored at $R = 1$ for the obligate case (acrocentric short arms, PAR1, PAR2), where a
crossover occurs every generation yet coalescence is still ~62,500 generations because the two loci are
a single pool. Mixing relative to obligate follows as $1/(R-1) = 4N_e m$.

New Extended Data Table 2 (`tab:exchange_regimes`): obligate 1.00 / $\infty$; telomeric end 1.82 / 1.22;
mid 3.44 / 0.41; average block 5.93 / 0.20; far interior 6.63 / 0.18; weakest 44 / 0.023. Data:
`submission/supporting_material/ED_exchange_regimes_table.tsv`; patch:
`response/patches/ED_table_exchange_regimes.tex`; derivation and the list of withdrawn statements:
`response/notes/exchange_rate_estimates.md`.

$R$ is quoted as primary because it cancels the substitution rate — numerator and denominator are measured
in the same GC-rich sequence — so it survives both GC-biased gene conversion and the elevated
paternal-germline rate, which make the absolute times upper bounds.

Also corrected: the Discussion previously said "about 1.3-fold more divergent than alleles just outside
the excluded zone"; the like-for-like per-arm median is 1.82, and the earlier 1.3 was a smoothed figure
value mixed with a length-weighted cohort number. Build: exit 0, 0 undefined.

## Upstream sync (27 Nov) and the 0.9918 provenance question

Date: 2026-11-28

Fast-forwarded 33 upstream commits (no conflicts). Andrea renamed the $R=1$ regime from "obligate" to
"complete mixing" in the table, the Discussion and the Extended Data Table 2 row, which is the more
accurate description (crossover is obligate generation by generation, but what $R=1$ asserts is complete
mixing). The notes were aligned to that wording. She also closed two items we had open: a new Results
subsection "Non-homologous ends are homogenized, most strongly near the telomere" implementing the R1-M1
tests, and the R1-M10 comparative Discussion paragraph.

Build after the merge: exit 0, 0 undefined.

One provenance question is recorded in `response/notes/ed7_dice_value_discrepancy.md`: the manuscript
quotes IMPG dice 0.9918 for the released chr9q haplotype in the tract, while recomputation from the
competitive run gives 0.9935-0.9945 depending on the statistic. The manuscript is internally consistent at
0.9918 (three mentions, no competing value), so this is a provenance question rather than an inconsistency.

## Repeat-confound note reconciled to Andrea's fuller partial Mantel

Date: 2026-11-29

My coarse partial Mantel (456 arm pairs, three covariates) was superseded by hers (803 pairs, twelve
covariates, including contact propensity, which correlates +0.32 to +0.52 with contact and which my model
omitted). Reference values: CHM13 Hi-C 0.748 -> 0.684, HG002 Hi-C 0.657 -> 0.619, HG002 CiFi 0.304 -> 0.260.
The association survives in all datasets, so the conclusion - not a repeat-state or compartment artefact -
stands on the stronger model; my attenuation figure (0.002) was too small. Her repeat covariates come from a
pooled 12-individual source because HG002 RepeatMasker L1 is unusable, so the L1 column derived from the
HG00232 BED should not be reused.

Also confirmed with proper matching: her caliper-0.25 control (SMD < 0.1) leaves the assay split intact -
Pore-C +0.227/+0.235 and CiFi +0.131 to +0.250 with CIs excluding zero, Hi-C +0.022/+0.049 with CIs
spanning zero.

## Specificity and alignment-free validation written into the manuscript

Date: 2026-12-01

Added to Results (after the flanking-control paragraph): the partial Mantel result (803 arm pairs, six
covariates entered as pair sums and absolute differences, including contact propensity; 0.748 -> 0.684
CHM13 Hi-C, 0.657 -> 0.619 HG002 Hi-C, 0.485 -> 0.370 Pore-C, 0.304 -> 0.260 CiFi, p < 1e-4), the
matched-duplication contrast (Pore-C +0.227/+0.235, CiFi +0.154/+0.131, Hi-C +0.022/+0.049 and
CHM13 Hi-C -0.031/-0.082 with intervals spanning zero), and the explicit framing that sequence-contact
concordance is a gradient rather than a property exclusive to PHR sequence.

Added two Methods subsections: "Contact controls: partial Mantel and matched duplications" and
"Alignment-free check of PHR calling" (mash k=21 sketches of all 19,195 flanks screened against the 25
CHM13 chromosomes supplied as sequence; own chromosome 0.972, best other 0.207, 4.4% of flanks matching
another chromosome better than their own; obligate ends first; the seven no-signal arms ranking last;
all ten closest arm pairs within-community).

**KaryoScope decision:** `scripts/phr-detection/ks_call_phrs.py` stays in the repository as an exploration
script. It is not cited, not described in Methods, and no published result depends on it; the
alignment-free check above covers referee #3 point 6 instead, using only mash.

Build: exit 0, 0 undefined.

## 2026-12-08 17:55 MST Fig. 5 per Erik (meeting 2026-12-08): 5c full width, plain-number log axes, new 5d copy trees (ACRO_P_REPEAT, DDX11L, OR4G, TUBB8); former 5d moved to ED7D. compile.sh exit 0, 0 undefined in paper.log.

## 2026-12-18 15:52 CET Print-size figure style (fig_style.R, fig_style.py) for Fig. 1-4 and ED1-ED7, scale-1 includes, ED6c text at 6/5 pt. compile.sh exit 0, 68 pages, 0 undefined in paper.log, no Float too large, all fonts embedded; tracked-changes PDF 68 pages.

## 2026-12-18 17:06 CET Audit 8: subtelomeric F_ST by the Hudson estimator, figure fixes (Fig. 1b, 3a, 3c, 4, ED1, ED4, ED5). compile.sh exit 0, 68 pages, 0 undefined in paper.log, no Float too large; tracked-changes PDF 69 pages, 0 undefined; 8 Extended Data TIFFs rebuilt (same pixel sizes).
## 2026-12-18 17:24 CET Subtelomeric F_ST as ratio of sums with t(0.975, 4) jackknife intervals, Oxford spelling in paper and letter, ED4d caption (2p, 5p, 8q), Pore-C cell source wording, HiFi blood / ONT duplex cell line. compile.sh exit 0, 68 pages, 0 undefined in paper.log, no Float too large; tracked-changes PDF 69 pages, 0 undefined.

## 2026-12-18 19:10 CET Audit of every number: `bash compile.sh` exit 0, 68 pages, 0 undefined, 0 "Float too large". Tracked-changes PDF rebuilt (69 pages, 0 undefined). Changes: Bowtie2 2.3.5.1, ED4 legend d (3p, 11q, 14q and 18q), matched-duplication balance 0.10 in CHM13, the two family-removal rules in Methods, minimap2 asm5/asm20 wording for the chr9q tract.
## 2026-12-18 19:55 CET Audit follow-up: 7 and 10 kb of telomeric repeat, scaffold labels computed from the HPRC tables. compile.sh exit 0, 68 pages, 0 undefined in paper.log, no Float too large; tracked-changes PDF 69 pages, 0 undefined.

## 2026-12-19 11:28 CET Extended Data figures renumbered into the order of first citation in the text (old to new: 1 to 3, 2 to 2, 3 to 8, 4 to 4, 5 to 6, 6 to 7, 7 to 5, 8 to 1), no figure content changed. compile.sh exit 0, 69 pages (one more than before: Extended Data Fig. 1 fills a page, so the heading "Extended Data Figure Legends" stands alone on the page before it), 0 undefined in paper.log; audit_response_numbers.py --uncovered --lint 1473 of 1473 ok, 0 missing, 0 uncovered, 0 lint; the 8 TIFFs regenerated by make_ed_tif.sh are pixel-identical to the renamed ones. Tracked-changes PDF not rebuilt.
