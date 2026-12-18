#!/usr/bin/env python3
"""Source Data for Extended Data Fig. 7 (duplicon copy trees): sheets ED7 (tip order and arm of every copy as drawn)
and ED7_trees (one row per family: panel position, counts, drawn topology as Newick).

Repeats the selection and drawing order of scripts/cladistics/plot_duplicon_trees.py with its default options
(regime_f8192, all_blocks, arm labels, families on >= 2 arms, default control list) on the same inputs:
  --json  final duplicon run (/moosefs/guarracino/HPRCv2/PHR_III/final33_reruns/dup_scipy/final/duplicon_monophyly_pangenome.json)
  scripts/cladistics/duplicon_monophyly.json, family ACRO_P_REPEAT
Usage: python3 make_source_data_ed7.py [--json J] [--out XLSX]
"""
import argparse, json, os, re, datetime, openpyxl

R = os.path.abspath(os.path.join(os.path.dirname(__file__), "../../.."))
ap = argparse.ArgumentParser()
ap.add_argument("--json", default="/moosefs/guarracino/HPRCv2/PHR_III/final33_reruns/dup_scipy/final/duplicon_monophyly_pangenome.json")
ap.add_argument("--out", default=f"{R}/submission/source_data/Source_Data_ED7.xlsx")
a = ap.parse_args()
log = lambda m: print(f"[{datetime.datetime.now().isoformat(timespec='seconds')}] {m}", flush=True)
SRC = [(a.json, None), (f"{R}/scripts/cladistics/duplicon_monophyly.json", {"ACRO_P_REPEAT"})]
CTRL = set("ACRO_P_REPEAT,AMD1,GTPB,PLCXD1,PPP2R3,SHOX,SPRY3,VAM,WASIR1".split(","))
SYMBOL = {"GTPB": "GTPBP6", "VAM": "VAMP7", "PPP2R3": "PPP2R3B", "ACRO_P_REPEAT": "Acrocentric short-arm repeat"}  # full gene symbols of keys cut short in the duplicon run, as in the figure
TOK = re.compile(r"\(|\)|,|:[-0-9.eE]+|;|[^(),:;]+")
log(f"inputs: {[s[0] for s in SRC]}; output {a.out}")


def parse(s):
    toks, i = [t for t in TOK.findall(s.strip()) if not t.startswith(":")], 0

    def node():
        nonlocal i
        if toks[i] == "(":
            i += 1; kids = [node()]
            while toks[i] == ",":
                i += 1; kids.append(node())
            if toks[i] != ")":
                raise SystemExit(f"FATAL: newick parse error at token {i}: {toks[i]!r}")
            i += 1
            if i < len(toks) and toks[i] not in "(),;":
                i += 1
            return kids
        i += 1
        return toks[i - 1]
    return node()


ntip = lambda t: 1 if isinstance(t, str) else sum(ntip(k) for k in t)
tips = lambda t: [t] if isinstance(t, str) else [x for k in t for x in tips(k)]   # left-to-right = drawing order
nwk = lambda t: t if isinstance(t, str) else "(" + ",".join(nwk(k) for k in t) + ")"
fams = []
for path, keep in SRC:
    d = json.load(open(path))
    for fam, v in d["families"].items():
        if keep and fam not in keep:
            continue
        if "error" in v:
            log(f"{fam}: dropped, run error {v['error'][:80]}"); continue
        rec = v["regimes"]["regime_f8192"]["strata"]["all_blocks"]["arm"]
        t = parse(rec["point_newick"])
        if ntip(t) == 2 * rec["n_taxa"] and ntip(t[0]) == rec["n_taxa"]:
            t = t[0]; log(f"{fam}: Newick stored twice, kept the first copy (as the plot script)")
        if len(rec["labels"]) < 2:
            log(f"{fam}: dropped, copies on {len(rec['labels'])} arm"); continue
        mono = sum(x["mono_point"] == 1 for x in rec["labels"].values())
        fams.append((mono / len(rec["labels"]), fam, t, rec["n_taxa"], mono, len(rec["labels"])))
fams.sort(key=lambda f: (f[1] in CTRL, -f[0], f[1]))
nrow = -(-len(fams) // 2)
log(f"kept {len(fams)} families, drawn in 2 columns of {nrow}")
wb = openpyxl.Workbook(); ws = wb.active; ws.title = "ED7"; wt = wb.create_sheet("ED7_trees")
ws.append(["family", "draw order", "tip order (left to right, 0-based)", "copy (haplotype|window|copy)", "chromosome arm (strip colour)"])
wt.append(["draw order", "panel column (1 left, 2 right)", "panel row (top to bottom)", "family", "control (acrocentric or pseudoautosomal)",
           "copies", "arms", "arms whose copies form one clade", "share of arms in one clade", "drawn topology (Newick, no branch lengths, arbitrary root)"])
n = 0
for k, (share, fam, t, nt, mono, narm) in enumerate(fams):
    tp = tips(t)
    if len(tp) != nt or len(set(tp)) != nt:
        raise SystemExit(f"FATAL: {fam}: {len(tp)} tips ({len(set(tp))} distinct) vs n_taxa {nt}")
    for i, x in enumerate(tp):
        ws.append([SYMBOL.get(fam, fam), k + 1, i, x, x.split("|")[1].split("_", 1)[1]]); n += 1
    s = nwk(t) + ";"
    if len(s) > 32767:
        raise SystemExit(f"FATAL: {fam} Newick {len(s)} characters, over the Excel cell limit")
    wt.append([k + 1, k // nrow + 1, k % nrow + 1, SYMBOL.get(fam, fam), fam in CTRL, nt, narm, mono, share, s])
wb.save(a.out)
log(f"wrote {a.out}: ED7 {n} tips, ED7_trees {len(fams)} families")
own = [f[1] for f in fams if f[4] == f[5]]; none = [f[1] for f in fams if f[4] == 0 and f[1] not in CTRL]
ctl = [f[1] for f in fams if f[1] in CTRL]
log(f"VERIFY families: {len(fams) - 1} gene families + ACRO_P_REPEAT (text: 24 families plus the acrocentric repeat); "
    f"controls drawn last {ctl} ({len(ctl) - 1} pseudoautosomal, caption seven), all interleave: {all(f[4] == 0 for f in fams if f[1] in CTRL)}")
log(f"VERIFY every arm in one clade: {own} (text: FAM87, FRG2, TUBB8); no arm in one clade, non-control: {none} "
    f"(text: D4Z4, CIC, FAM138, OR4G, AGGF1, CLUH ...); IL9R {[(f[4], f[5]) for f in fams if f[1] == 'IL9R']}, WASIR2 {[(f[4], f[5]) for f in fams if f[1] == 'WASIR2']}")
