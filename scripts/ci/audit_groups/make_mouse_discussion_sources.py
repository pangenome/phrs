#!/usr/bin/env python3
"""Derive the two compact divergence tables of the audit group mouse_discussion from the final-set divergence outputs (README step 8).
hprc_het.json            -> divergence_summary.final33.tsv: per divergence class the record count, median and quartiles of the substitution divergence, plus n_files and mu
telomere_end_curves.json -> telomere_end_curves.final33.compact.tsv.xz: per arm and 2 kb distance bin the paralogous/allelic ratio (the 'ratio' field, empty when undefined)
usage: make_mouse_discussion_sources.py HPRC_HET.json TELOMERE_END_CURVES.json OUTDIR
Origin on octopus01: /moosefs/guarracino/HPRCv2/PHR_III/final33_reruns/final/divergence/{hprc_het.json,telomere_end_curves.json}
The audit loads every scripts/ci/audit_groups/*.py as a group file, so this file defines run(A) (nothing to check) and does its work only when executed."""
import hashlib, json, lzma, sys, time
log = lambda *a: print(time.strftime("%F %T %Z"), *a, flush=True)


def run(A):
    log("make_mouse_discussion_sources.py: derives the source tables of the group mouse_discussion when executed, no check here")


def main(het, curves, out):
    for p in (het, curves): log(f"input {p} md5 {hashlib.md5(open(p, 'rb').read()).hexdigest()}")
    s = json.load(open(het))["summary"]
    rows = [("n_files", s["n_files"]), ("mu", s["mu"])] + [(f"{c}.{k}", v[k]) for c, v in s["classes"].items() for k in ("n_records", "d_sub_median_record", "d_q25", "d_q75")]
    with open(f"{out}/divergence_summary.final33.tsv", "w") as f:
        f.write("key\tvalue\n" + "".join(f"{k}\t{v}\n" for k, v in rows))
    log(f"divergence_summary.final33.tsv: {len(rows)} rows, n_files {s['n_files']}, classes {list(s['classes'])}")
    arms = json.load(open(curves))["arms"]; n = 0
    with lzma.open(f"{out}/telomere_end_curves.final33.compact.tsv.xz", "wt", preset=9 | lzma.PRESET_EXTREME) as f:
        f.write("arm\tfrom_kb\tto_kb\tratio\n")
        for a, bins in arms.items():
            for b in bins: f.write(f"{a}\t{b['from_kb']}\t{b['to_kb']}\t{'' if b.get('ratio') is None else b['ratio']}\n"); n += 1
    log(f"telomere_end_curves.final33.compact.tsv.xz: {len(arms)} arms, {n} bins")


if __name__ == "__main__":
    main(*sys.argv[1:4])
