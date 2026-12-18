#!/usr/bin/env python3
"""Flank control of the duplicon trees, scored per individual: are an individual's two haplotypes sister copies?

duplicon_monophyly.py labels each flank copy by haplotype (sample#hap). Every haplotype contributes one copy to a flank
tree, so that label is monophyletic by construction and its allelic_monophyly_frac is 1.0 whatever the tree. This wrapper
runs the published duplicon_monophyly.py unchanged (same arguments as final33_reruns/scripts/dup.sbatch) and, for every
flank tree, also scores the label "sample" (both haplotypes of one individual): an individual with both haplotypes in the
tree passes when its two copies form a clade, that is, are sisters. Individuals with one haplotype in the tree (CHM13, or one
haplotype sampled) are counted separately and not scored.

usage: flank_sister_control.py MODULE_PATH OUT_PREFIX -- <duplicon_monophyly.py arguments>
writes OUT_PREFIX.tsv (one row per family x regime x arm flank tree) and OUT_PREFIX.json (rows + newick of each tree)
"""
import importlib.util, json, sys, time

def log(msg):
    print("[%s] %s" % (time.strftime("%F %T %Z"), msg), file=sys.stderr, flush=True)

mod_path, out_prefix = sys.argv[1], sys.argv[2]
if sys.argv[3] != "--":
    sys.exit("usage: flank_sister_control.py MODULE_PATH OUT_PREFIX -- <duplicon_monophyly.py arguments>")
log("module %s, out %s, arguments %s" % (mod_path, out_prefix, " ".join(sys.argv[4:])))
spec = importlib.util.spec_from_file_location("duplicon_monophyly", mod_path)
dm = importlib.util.module_from_spec(spec); spec.loader.exec_module(dm)
orig = dm.analyse_tree_set
rows = []

def patched(M, units, level_key, *a, tag="", **k):
    res = orig(M, units, level_key, *a, tag=tag, **k)
    if "|flank_" not in tag:
        return res
    fam, regime, arm = tag.split("|")[0], tag.split("|")[1], tag.split("|")[2][len("flank_"):]
    hap_ok = sum(1 for v in res.get("labels", {}).values() if v["mono_point"] == 1)
    ind = orig(M, units, lambda u: u["sample"], *a, tag=tag + "|ind", **k)
    if "error" in ind:
        raise SystemExit("ERROR individual-level tree failed for %s: %s" % (tag, ind["error"]))
    two = {s: v for s, v in ind["labels"].items() if v["n_copies"] == 2}
    more = [s for s, v in ind["labels"].items() if v["n_copies"] > 2]
    if more:
        raise SystemExit("ERROR %s: individuals with more than two flank copies %s" % (tag, more))
    sis = sorted(s for s, v in two.items() if v["mono_point"] == 1)
    row = dict(family=fam, regime=regime, arm=arm, n_copies=len(units), n_haplotype_labels=len(res.get("labels", {})),
               haplotype_labels_monophyletic=hap_ok, n_individuals=len(ind["labels"]), n_individuals_two_haplotypes=len(two),
               n_sister_pairs=len(sis), not_sister=sorted(set(two) - set(sis)),
               boot_sister_median=(sorted(v["boot_monophyly_frac"] for v in two.values())[len(two) // 2] if two else None),
               newick=ind["point_newick"])
    rows.append(row)
    log("flank %s %s %s: %d copies, %d individuals with both haplotypes, %d sister pairs, not sister %s"
        % (fam, regime, arm, len(units), len(two), len(sis), row["not_sister"]))
    return res

dm.analyse_tree_set = patched
sys.argv = [mod_path] + sys.argv[4:]
dm.main()
json.dump(rows, open(out_prefix + ".json", "w"), indent=1)
cols = ["family", "regime", "arm", "n_copies", "n_haplotype_labels", "haplotype_labels_monophyletic", "n_individuals",
        "n_individuals_two_haplotypes", "n_sister_pairs", "boot_sister_median", "not_sister"]
with open(out_prefix + ".tsv", "w") as o:
    o.write("\t".join(cols) + "\n")
    for r in rows:
        o.write("\t".join(",".join(r[c]) if isinstance(r[c], list) else str(r[c]) for c in cols) + "\n")
for reg in sorted({r["regime"] for r in rows}):
    rr = [r for r in rows if r["regime"] == reg]
    log("regime %s: %d flank trees on %d arms; individuals with both haplotypes %d, sister pairs %d; trees with every pair sister %d"
        % (reg, len(rr), len({r["arm"] for r in rr}), sum(r["n_individuals_two_haplotypes"] for r in rr),
           sum(r["n_sister_pairs"] for r in rr), sum(r["n_sister_pairs"] == r["n_individuals_two_haplotypes"] for r in rr)))
log("wrote %s.tsv and %s.json (%d flank trees)" % (out_prefix, out_prefix, len(rows)))
