# ED3 - subtelomeric module maps

Manuscript label `fig:ed3`; asset `submission/fig/ExtendedDataFigures/ED_Fig3_module_maps.pdf`.

This figure lives in `ed3_module_maps/` rather than `ed3/` because the legacy
`paper_prep/figures/ed3/` directory holds an unrelated, superseded figure
(TAR1 prevalence / internal TTAGGG islands / telomere length) that is no longer referenced by
`paper.tex`. Do not merge the two directories: the numbering here refers to the manuscript's
Extended Data ordering, not to the legacy directory names.

Regenerate: `Rscript paper_prep/figures/ed3_module_maps/figure_ed3_module_maps.R`
(input `module_tiling.tsv`, produced by `scripts/cladistics/arm_module_architecture.py`; current file = final PHR set + 754-seed partition: `python3 scripts/cladistics/filter_paf_final33.py /moosefs/guarracino/HPRCv2/PHR_III/pggb_final33/remove33.txt /moosefs/guarracino/HPRCv2/PHR_III/flank5mb/xpF/pafset_allF001 <filtered dir>` (2,109 of 855,517 records dropped, only the 46 files of the CHM13 ends are needed), then `MODULE_PAF_DIR=<filtered dir> MODULE_ASSIGN=data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv MODULE_SUFFIX=.final33.freq754` for arm_module_architecture.py and arm_module_order.py, and `MODULE_PAF_DIR=<filtered dir> MODULE_SUFFIX=.final33` for arm_module_orientation.py; output `arm_module_tiling.final33.freq754.tsv`).
