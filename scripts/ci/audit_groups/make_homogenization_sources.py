#!/usr/bin/env python3
"""Compact source files of the audit group "homogenization" (scripts/ci/audit_groups/homogenization.py).

The final-set outputs sit on octopus01 (/moosefs/guarracino/HPRCv2/PHR_III/...). We copy them with scp into one stage directory
(file names below, the origin of each is in ORIGIN) and this script writes the compact versions the audit reads into
/home/guarracino/git/phrs/data/audit_sources/homogenization/ and lists every file, its origin, the md5 of the origin and how we
made it in MANIFEST.tsv. Small files are copied (xz -9e when larger than 100 kB), the 36.8 MB curve table is cut to the per-arm
curves and the per-end count of usable bins, and the 130-family count is recounted on the 18,794 final windows from the Liftoff
gene tables. The GENECONV runs are kept as their batch tables and their cross-arm fragments. The four HG03239 windows of the
TUBB8 case (hg03239_windows.fa, read with make_homogenization_fetch_windows.py) are aligned here with minimap2 and written as the
table of sites where the paternal 10p differs from the maternal 10p.
usage: make_homogenization_sources.py STAGE_DIR"""
import csv, glob, hashlib, json, lzma, re, statistics as st, subprocess, sys, tempfile, time
from collections import defaultdict
from pathlib import Path

log = lambda *a: print(time.strftime("%Y-%m-%d %H:%M:%S %Z"), *a, flush=True)
ROOT = Path(__file__).resolve().parents[3]; OUT = ROOT / "data/audit_sources/homogenization"
R, P, H = "/moosefs/guarracino/HPRCv2/PHR_III/final33_reruns", "/moosefs/guarracino/HPRCv2/PHR_III", "octopus01:"
ORIGIN = {  # stage file -> origin path
    "hprc_het.json": f"{R}/final/divergence/hprc_het.json", "telomere_end_curves.json": f"{R}/final/divergence/telomere_end_curves.json",
    "duplicon_monophyly_pangenome.json": f"{R}/dup_scipy/final/duplicon_monophyly_pangenome.json", "tiers.final.tsv": f"{R}/report/tiers.final.tsv",
    "telomere_length_by_end.log": f"{R}/final/telo/telomere_length_by_end.log", "telomere_length_by_end.txt": f"{R}/final/telo/telomere_length_by_end.txt",
    "remove33.txt": f"{P}/pggb_final33/remove33.txt", "keep18794.txt": f"{P}/pggb_final33/keep18794.txt", "families.stem.tsv": f"{P}/conversion/pgfam/families.stem.tsv"}
for g in ("tubb8", "rest", "acro"):
    ORIGIN[f"gc_{g}.fragments.tsv"], ORIGIN[f"gc_{g}.summary.tsv"] = f"{R}/gcall/final/gc_{g}/fragments.tsv", f"{R}/gcall/final/gc_{g}/summary.tsv"
ORIGIN["geneconv.summary.txt"] = f"{R}/gcall/final/summary.txt"
ORIGIN["hg03239_windows.fa"] = f"{P}/hprcv2.1Mb.telo_500kb_trimmed.fa.gz"  # md5 of the four windows read from it
for f in ("all.log", "all.flagger.tsv", "all.tracts.tsv", "partition_conv.tsv", "null.log", "sites.sig.flagger.tsv", "sites.sig.flagger_events.log", "sites.sig.flagger_events.tsv"):
    ORIGIN[f] = f"{R}/conv_threshold_check/agg/{f}"
stage = Path(sys.argv[1]); OUT.mkdir(parents=True, exist_ok=True); rows = []
md5 = lambda p: hashlib.md5(Path(p).read_bytes()).hexdigest()
def put(name, data, origin, how):  # write bytes (xz when name ends in .xz), record in the manifest
    p = OUT / name; p.write_bytes(lzma.compress(data, preset=9 | lzma.PRESET_EXTREME) if name.endswith(".xz") else data)
    log(f"wrote {p} ({p.stat().st_size} bytes) from {origin}: {how}"); rows.append((f"data/audit_sources/homogenization/{name}", origin, how))
def copy(f, how="copied", xz=True):
    s = stage / f; big = s.stat().st_size > 100_000 and xz; put(f + (".xz" if big else ""), s.read_bytes(), H + ORIGIN[f], how + (", xz -9e" if big else ""))
    return H + ORIGIN[f]
omd5 = {}
for f in ORIGIN:
    if (stage / f).exists(): omd5[H + ORIGIN[f]] = md5(stage / f)
log(f"stage {stage}: {len(omd5)} of {len(ORIGIN)} origin files present")
for f in ("hprc_het.json", "duplicon_monophyly_pangenome.json", "tiers.final.tsv", "telomere_length_by_end.log", "telomere_length_by_end.txt", "all.log", "all.flagger.tsv", "all.tracts.tsv",
          "partition_conv.tsv", "null.log", "sites.sig.flagger.tsv", "sites.sig.flagger_events.log", "sites.sig.flagger_events.tsv", "remove33.txt", "keep18794.txt", "families.stem.tsv"): copy(f)
# curves: per-arm table and per-end count of bins with a ratio at 6 kb or more (MASK of the Fig. 4 script)
MASK = float(re.search(r"^MASK = ([\d.]+)", (ROOT / "paper_prep/figures/fig5_concerted/figure_fig5_concerted.py").read_text(), re.M).group(1))
log(f"curves: MASK {MASK} kb from figure_fig5_concerted.py, reading telomere_end_curves.json"); c = json.load(open(stage / "telomere_end_curves.json"))
arms = "arm\tfrom_kb\tto_kb\tratio\n" + "".join(f"{a}\t{x['from_kb']}\t{x['to_kb']}\t{x['ratio'] if x.get('ratio') else 'NA'}\n" for a, rr in sorted(c["arms"].items()) for x in rr)
ends = "end\tn_bins_with_ratio_from_mask\n" + "".join(f"{k}\t{sum(1 for r in v if r.get('ratio') and r['from_kb'] >= MASK)}\n" for k, v in sorted(c["ends"].items()))
meta = f"key\tvalue\nn_files\t{c['n_files']}\nedges_kb\t{' '.join(str(e) for e in c['edges_kb'])}\nn_arms\t{len(c['arms'])}\nn_ends\t{len(c['ends'])}\nmask_kb\t{MASK}\n"
o = H + ORIGIN["telomere_end_curves.json"]
put("telomere_end_curves.arms.tsv.xz", arms.encode(), o, f"per-arm curve rows (arm, from_kb, to_kb, ratio) of the 'arms' table, {len(c['arms'])} arms")
put("telomere_end_curves.ends.tsv.xz", ends.encode(), o, f"per end (individual|arm) count of bins with a ratio at {MASK:g} kb or more, {len(c['ends'])} ends")
put("telomere_end_curves.meta.tsv", meta.encode(), o, "n_files, edges_kb and sizes of the JSON"); del c
# gene families on two or more arms (130 on the submission windows): recount of pangenome_gene_families.py summarize --stem --min-frac 0.10
def stem(n):  # as pangenome_gene_families.py
    for rx, rep in ((r"^(OR\d+[A-Z]+)\d+[A-Z]*P?$", r"\1"), (r"P\d+$", ""), (r"(?<=[A-Z])\d+[A-Z]?P$", ""), (r"(?<=L)\d+$", ""), (r"(?<=\d)[A-F]$", "")):
        if re.search(rx, n): return re.sub(rx, rep, n)
    return n
keep = set((stage / "keep18794.txt").read_text().split()); tabs = sorted(glob.glob(str(stage / "pgfam/chunk_*.tsv")))
data = [r for t in tabs for r in csv.DictReader(open(t), delimiter="\t")]; log(f"pgfam: {len(tabs)} tables, {len(data)} gene-window rows, {len(keep)} final windows")
def summ(rs):
    hap_arm, fam, ln = defaultdict(set), defaultdict(lambda: defaultdict(set)), defaultdict(list)
    for r in rs: k = stem(r["gene_name"]); h = (r["sample"], r["hap"]); hap_arm[r["arm"]].add(h); fam[k][r["arm"]].add(h); ln[k].append(int(r["length"]))
    return {k: sum(len(v) >= 0.10 * len(hap_arm[x]) for x, v in a.items()) for k, a in fam.items()}, {k: int(st.median(v)) for k, v in ln.items()}
(a, _), (b, mlen) = summ(data), summ([r for r in data if r["window"] in keep]); old = {l.split("\t")[0] for l in (stage / "families.stem.tsv").read_text().splitlines()[1:]}
assert {k for k, n in a.items() if n >= 2} == old, "recount on all windows does not reproduce families.stem.tsv"
log(f"pgfam: {len(old)} families on 2+ arms on all windows (= families.stem.tsv), {sum(n >= 2 for n in b.values())} on the final windows ({len({r['window'] for r in data if r['window'] in keep})} of {len(keep)} final windows have a gene row)")
t = "family\tarms_all_windows\tarms_final_windows\tmedian_length_final_windows\n" + "".join(f"{k}\t{a[k]}\t{b.get(k, 0)}\t{mlen.get(k, 0)}\n" for k in sorted(a) if a[k] >= 2 or b.get(k, 0) >= 2)
put("pgfam_families.tsv", t.encode(), f"{H}{P}/conversion/pgfam/out/chunk_*.tsv + {H}{ORIGIN['keep18794.txt']}",
    "families (stem of gene_name) with copies on 2+ arms in at least 10% of the haplotypes of the arm, all 18,827 windows and the 18,794 final windows (our recount of pangenome_gene_families.py summarize --stem)")
omd5[f"{H}{P}/conversion/pgfam/out/chunk_*.tsv"] = hashlib.md5("".join(f"{md5(t)}  {Path(t).name}\n" for t in tabs).encode()).hexdigest() + " (md5 of the output of: md5sum chunk_*.tsv | LC_ALL=C sort -k2, run in that directory)"
omd5[H + ORIGIN["keep18794.txt"]] = md5(stage / "keep18794.txt")
# GENECONV (input of scripts/conversion/geneconv_summary.py): the batch table of each run and its cross-arm fragments (all columns)
for g in ("tubb8", "rest", "acro"):
    copy(f"gc_{g}.summary.tsv"); fl = (stage / f"gc_{g}.fragments.tsv").read_text().splitlines(); c = fl[0].split("\t").index("pair_class")
    kf = [fl[0]] + [l for l in fl[1:] if l.split("\t")[c] == "cross_arm"]
    put(f"gc_{g}.fragments.cross_arm.tsv", ("\n".join(kf) + "\n").encode(), H + ORIGIN[f"gc_{g}.fragments.tsv"], f"header and the {len(kf) - 1} of {len(fl) - 1} rows with pair_class cross_arm, all columns")
copy("geneconv.summary.txt")
# HG03239 (TUBB8 case): the maternal and paternal 10p and 18p windows, each of the other three aligned to the maternal 10p window with minimap2
WIN = {"M10": "HG03239#2#CM088765.1:12821-512820_chr10_parm", "P10": "HG03239#1#CM088751.1:6659-506658_chr10_parm", "P18": "HG03239#1#JBHIHS010000045.1:8277-508276_chr18_parm", "M18": "HG03239#2#JBHIHT010000046.1:9822-509821_chr18_parm"}
fa, cur = {}, None
for l in (stage / "hg03239_windows.fa").read_text().splitlines():
    if l[0] == ">": cur = l[1:]; fa[cur] = ""
    else: fa[cur] += l
assert sorted(fa) == sorted(WIN.values()), sorted(fa)
mm = subprocess.run(["minimap2", "--version"], capture_output=True, text=True, check=True).stdout.strip(); WS = int(re.search(r":(\d+)-", WIN["M10"]).group(1))
def bases(role):  # offset in the maternal 10p window -> (base of the other window, '=' or 'X'), plus-strand alignments, longest first
    with tempfile.TemporaryDirectory() as d:
        for k, v in (("r", "M10"), ("q", role)): Path(d, k + ".fa").write_text(f">{k}\n{fa[WIN[v]]}\n")
        paf = subprocess.run(["minimap2", "-cx", "asm20", "--eqx", "-t", "8", f"{d}/r.fa", f"{d}/q.fa"], capture_output=True, text=True, check=True).stdout.splitlines()
    out, q = {}, fa[WIN[role]]; kept = 0
    for x in sorted((l.split("\t") for l in paf), key=lambda x: -int(x[9])):
        if x[4] != "+": log(f"{role}: skipped the minus-strand alignment of {int(x[3]) - int(x[2])} bp (query {x[2]}-{x[3]}, window {x[7]}-{x[8]})"); continue
        kept += 1; qs, rs = int(x[2]), int(x[7])
        for n, op in re.findall(r"(\d+)([=XID])", re.search(r"cg:Z:(\S+)", "\t".join(x[12:])).group(1)):
            n = int(n)
            if op in "=X":
                for k in range(n): out.setdefault(rs + k, (q[qs + k], op))
                qs += n; rs += n
            elif op == "I": qs += n
            else: rs += n
    log(f"{role}: {kept} plus-strand alignments, {len(out)} positions of the maternal 10p window aligned"); return out
B = {r: bases(r) for r in ("P10", "P18", "M18")}; m10 = fa[WIN["M10"]]
t = "contig_pos\twindow_offset\tmat10p\tpat10p\tpat18p\tmat18p\n" + "".join(f"{r + WS}\t{r}\t{m10[r]}\t{b}\t{B['P18'].get(r, ('NA',))[0]}\t{B['M18'].get(r, ('NA',))[0]}\n" for r, (b, op) in sorted(B["P10"].items()) if op == "X")
put("hg03239_10p_sites.tsv", t.encode(), H + ORIGIN["hg03239_windows.fa"], f"{mm} -cx asm20 --eqx of the paternal 10p, paternal 18p and maternal 18p windows against the maternal 10p window, one row per single-base mismatch between the paternal and the maternal 10p window with the aligned base of the two 18p windows (NA when not aligned), contig_pos = window start of the name ({WS}) + offset, origin_md5 is the md5 of the four windows as read from the bgzip FASTA (names in the file, reader make_homogenization_fetch_windows.py)")
with open(OUT / "MANIFEST.tsv", "w") as fh:
    fh.write("file\torigin\torigin_md5\thow\n")
    for f, o, how in rows: fh.write(f"{f}\t{o}\t{omd5[o.split(' + ')[0]]}\t{how}\n")
log(f"wrote {OUT}/MANIFEST.tsv with {len(rows)} files")
