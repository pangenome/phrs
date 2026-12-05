#!/usr/bin/env python3
"""Read support at a chromosome end with a suspect join, one page per flank, 0 = telomere (q arms flipped).
Panels: HiFi and ONT depth of primary alignments (grey = all, dark line = MAPQ >= 10); the single ONT and HiFi primary alignments within +-30 kb of the join
(grey MAPQ >= 10, orange MAPQ < 10, red tick = clip >= 500 bp at that end; a read runs through the join if it is aligned >= 5 kb on both sides);
the assembly (KaryoScope chromosome label per 1 kb bin, telomeric array black, TAR1 red, N hatched); HMM-Flagger v1.2.0 HiFi and ONT (conservative, canonical, no_Hap) and NucFlag v0.3.3;
the outer piece (telomere -> join) and where minimap2 -x asm20 places it in the same flank past the join and in the other haplotype's flank of the same arm.
usage: plot_end_support.py FLANKS_TSV(flank, group) BINS_TSV JOINS_TSV TELDUP_TSV KS_COLORS NUCFLAG_INDEX CACHE_DIR OUT_PDF
Sequences come from octopus01 (500 kb flank FASTA, samtools faidx), reads and QC BEDs from the public HPRC bucket (HTTPS); everything is cached in CACHE_DIR."""
import sys, os, re, csv, subprocess, urllib.request, collections, datetime
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
FL, BINS, JT, TD, KC, NI, C, OUT = sys.argv[1:9]; os.makedirs(C, exist_ok=True)
S3 = "https://s3-us-west-2.amazonaws.com/human-pangenomics"; QC = "submissions/ca366a13-5bad-487b-8a57-97344e9aa0e4--HPRC_RELEASE_2_SUPPLEMENTARY_ASSEMBLY_QC"
FA = "/moosefs/guarracino/HPRCv2/PHR_III/hprcv2.1Mb.telo_500kb_trimmed.fa.gz"; SAM = "/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools"
NAME = re.compile(r"^(([^#]+)#([^#]+)#[^:]+):(\d+)-(\d+)_(chr[0-9XY]+)_(parm|qarm)$"); OP = re.compile(r"(\d+)([MIDNSHP=X])"); PAD, ANCH = 30000, 5000
log = lambda m: print(f"[{datetime.datetime.now():%F %T}] {m}", file=sys.stderr, flush=True)
rd = lambda p: list(csv.DictReader(open(p), delimiter="\t"))
def run(c, **k):
    r = subprocess.run(c, capture_output=True, text=True, **k)
    if r.returncode: sys.exit(f"FATAL {' '.join(c)[:200]}: {r.stderr[-400:]}")
    return r.stdout
def keys(prefix):
    x = urllib.request.urlopen(f"{S3}?list-type=2&prefix={prefix}", timeout=60).read().decode(); return re.findall(r"<Key>([^<]+)</Key>", x)
grp = {r["flank"]: r["group"] for r in rd(FL)}; jt = {r["flank"]: r for r in rd(JT)}; td = {r["flank"]: r for r in rd(TD)}
bins = collections.defaultdict(list)
for r in rd(BINS): bins[r["flank"]].append((r["kind"], int(r["start"]), int(r["len"]), r["label"]))
col = {r["feature"]: r["color"] for r in rd(KC) if r["feature_set"] == "chromosome"}; col["novel"] = "#C8C8C8"; col["unannotated"] = "#FFFFFF"
nuc = {(r["sample_id"], r["haplotype"]): r["location"].replace("s3://human-pangenomics", S3) for r in csv.DictReader(open(NI))}
log(f"{len(grp)} flanks; nucflag index {len(nuc)} haplotypes")
# sequences: each flank and the other haplotype's flank of the same arm, telomere first
fai = [l.split("\t")[0] for l in run(["ssh", "octopus01", f"cut -f1 {FA}.fai"]).split("\n") if l]
def other(nm):
    sm, hp = NAME.match(nm).group(2, 3); o = [x for x in fai if x.startswith(f"{sm}#") and not x.startswith(f"{sm}#{hp}#") and x.rsplit("_", 2)[1:] == nm.rsplit("_", 2)[1:]]
    return o[0] if len(o) == 1 else None
need = sorted({x for f in grp for x in (f, other(f)) if x}); fa_c = f"{C}/seqs.fa"
if not os.path.exists(fa_c) or set(need) - {l[1:].strip() for l in open(fa_c) if l.startswith(">")}:
    open(fa_c, "w").write(run(["ssh", "octopus01", f"{SAM} faidx {FA} -r /dev/stdin"], input="\n".join(need) + "\n")); log(f"fetched {len(need)} sequences")
seq, cur = {}, None
for l in open(fa_c):
    if l.startswith(">"): cur = l[1:].strip(); seq[cur] = []
    else: seq[cur].append(l.strip().upper())
rc = str.maketrans("ACGTN", "TGCAN")
seq = {k: ("".join(v).translate(rc)[::-1] if k.endswith("qarm") else "".join(v)) for k, v in seq.items()}
def cut(nm):  # outer piece end J (bp from telomere), join length, kind
    if nm in jt:
        js = [(float(m.group(2)) * 1000, int(m.group(3)), m.group(1)) for m in re.finditer(r"([A-Z+]+)@([\d.]+):(\d+):\w+", jt[nm]["joins(kind@kb:len:class)"])]
        w = jt[nm]["first_wrong_join_kb_from_telomere"]
        j = min(js, key=lambda x: abs(x[0] - float(w) * 1000)) if w != "." else ([x for x in js if "TEL" in x[2]] or js)[0]; return int(j[0]), j[1], j[2]
    return int(float(td[nm]["offset_kb"]) * 1000), 0, "k-mer copy offset"
def aln(q, t, tag):  # hits >= 1 kb of the outer piece: (q start, q end, t start, t end, identity)
    p = f"{C}/{tag}"; open(f"{p}.q.fa", "w").write(f">q\n{q}\n"); open(f"{p}.t.fa", "w").write(f">t\n{t}\n")
    h = [l.split("\t") for l in run(["minimap2", "-x", "asm20", "-c", "-t", "4", f"{p}.t.fa", f"{p}.q.fa"]).splitlines()]
    return sorted((int(x[2]), int(x[3]), int(x[7]), int(x[8]), int(x[9]) / int(x[10])) for x in h if int(x[3]) - int(x[2]) >= 1000)
def tf(nm):  # contig (1-based) -> telomere-first half-open interval
    fa, fb = (int(x) for x in NAME.match(nm).group(4, 5))
    return (lambda s, e: (s - fa, e - fa + 1)) if nm.endswith("parm") else (lambda s, e: (fb - e, fb - s + 1))
def reads(nm, pl):  # cached: start, end, mapq, clip at the telomere-side end, clip at the far end (telomere-first)
    cf = f"{C}/{nm.replace('#', '_').replace(':', '_')}.{pl}.tsv"
    if not os.path.exists(cf):
        ctg, sm = NAME.match(nm).group(1, 2); fa, fb = (int(x) for x in NAME.match(nm).group(4, 5))
        k = [x for x in keys(f"{QC}/{sm}/hprc_r2/assembly_qc/read_alignments/{pl}/") if x.endswith(".bam")]
        if len(k) != 1: log(f"{nm} {pl}: {len(k)} BAMs, skipped"); open(cf, "w").write("NA\n"); return None
        t = tf(nm); rows = []
        for l in run(["samtools", "view", "-F", "0x904", f"{S3}/{k[0]}", f"{ctg}:{fa}-{fb}"]).splitlines():
            f = l.split("\t", 6); pos = int(f[3]); c = OP.findall(f[5]); end = pos + sum(int(n) for n, op in c if op in "MDN=X") - 1
            cl = (int(c[0][0]) if c[0][1] in "SH" else 0, int(c[-1][0]) if c[-1][1] in "SH" else 0); s, e = t(pos, end)  # unclamped
            if nm.endswith("qarm"): cl = cl[::-1]
            rows.append(f"{s}\t{e}\t{f[4]}\t{cl[0]}\t{cl[1]}")
        open(cf, "w").write("\n".join(rows) + "\n"); log(f"{nm} {pl}: {len(rows)} primary alignments from {k[0].rsplit('/', 1)[1]}")
    x = open(cf).read().split("\n")
    return None if x[0] == "NA" else [tuple(int(v) for v in l.split("\t")) for l in x if l]
def flagger(nm, pl):  # telomere-first intervals with label
    ctg, sm = NAME.match(nm).group(1, 2); cf = f"{C}/{sm}.flagger_{pl}.bed"
    if not os.path.exists(cf):
        k = [x for x in keys(f"{QC}/{sm}/hprc_r2/assembly_qc/hmm_flagger/v1.2.0_{pl}/") if x.endswith("prediction.conservative.canonical.no_Hap.bed")]
        if len(k) != 1: log(f"{sm} flagger {pl}: {len(k)} BEDs, skipped"); open(cf, "w").write(""); return None
        urllib.request.urlretrieve(f"{S3}/{k[0]}", cf); log(f"{sm} flagger {pl}: {k[0].rsplit('/', 1)[1]}")
    return bed(nm, cf)
def bed(nm, path):
    ctg = NAME.match(nm).group(1); t = tf(nm); L = len(seq[nm]); out = []
    for l in open(path):
        x = l.split("\t")
        if x[0] != ctg or l.startswith("track"): continue
        s, e = t(int(x[1]) + 1, int(x[2]))
        if e > 0 and s < L: out.append((max(s, 0), min(e, L), x[3].strip()))
    return out
def nucflag(nm):
    sm, hp = NAME.match(nm).group(2, 3); u = nuc.get((sm, hp)); cf = f"{C}/{sm}_{hp}.nucflag.bed"
    if u is None: return None
    if not os.path.exists(cf): urllib.request.urlretrieve(u, cf); log(f"{sm} hap {hp} nucflag: {u.rsplit('/', 1)[1]}")
    return bed(nm, cf)
def cov(hh):  # share of the outer piece [0, J) covered by the hits (overlaps merged)
    tot, ce = 0, -1
    for a, b in sorted((h[0], h[1]) for h in hh):
        tot += max(0, b - max(a, ce)); ce = max(ce, b)
    return tot / J if J else 0
QCOL = {"Err": "#d73027", "Dup": "#fdae61", "Col": "#7b3294", "NNN": "#bdbdbd", "Hap": "#4393c3", "MISJOIN": "#d73027", "COLLAPSE": "#7b3294", "COLLAPSE_VAR": "#c2a5cf", "COLLAPSE_OTHER": "#9970ab", "HET": "#4393c3"}
pdf = PdfPages(OUT); summ = []
for nm in sorted(grp, key=lambda f: (grp[f], f)):
    s = seq[nm]; L = len(s); J, jl, kind = cut(nm); oh = other(nm)
    hs = aln(s[:J], s[J + jl:], "self"); ho = aln(s[:J], seq[oh], "other") if oh else []
    lo, hi = 0, min(L, max(J + jl + 80000, max([h[3] + J + jl for h in hs], default=0) + 60000))
    R = {pl: reads(nm, pl) for pl in ("hifi", "ont")}
    fig = plt.figure(figsize=(13, 9.5)); ax = {}
    lay = [("hifi_d", 0.86, 0.07), ("ont_d", 0.77, 0.07), ("ont_r", 0.56, 0.19), ("hifi_r", 0.40, 0.14), ("asm", 0.33, 0.04), ("fh", 0.28, 0.03), ("fo", 0.245, 0.03), ("nf", 0.21, 0.03), ("cp", 0.07, 0.11)]
    for k, y, h in lay: ax[k] = fig.add_axes([0.11, y, 0.70, h]); ax[k].set_xlim(lo / 1e3, hi / 1e3)
    thru = {}
    for pl, kd, kr in (("hifi", "hifi_d", "hifi_r"), ("ont", "ont_d", "ont_r")):
        a, ar = ax[kd], ax[kr]; x = R[pl]
        if x is None:
            for q in (a, ar): q.text(0.5, 0.5, f"no {pl.upper()} alignments in the HPRC bucket for this sample", transform=q.transAxes, ha="center", fontsize=8); q.set_yticks([])
            thru[pl] = "NA"; continue
        d0, d10 = [0] * (L + 1), [0] * (L + 1)
        for st, en, mq, _, _ in x:
            st, en = max(st, 0), min(en, L)
            for arr in ((d0, d10) if mq >= 10 else (d0,)): arr[st] += 1; arr[en] -= 1
        for arr in (d0, d10):
            for i in range(1, L + 1): arr[i] += arr[i - 1]
        B = 500; xs = [(i + B / 2) / 1e3 for i in range(0, L, B)]
        a.fill_between(xs, [sum(d0[i:i + B]) / B for i in range(0, L, B)], color="#e0dcdc", lw=0); a.plot(xs, [sum(d10[i:i + B]) / B for i in range(0, L, B)], color="#444444", lw=0.8)
        a.set_ylabel(f"{pl.upper()} depth", fontsize=8); a.tick_params(labelsize=7); plt.setp(a.get_xticklabels(), visible=False)
        near = sorted([r for r in x if r[1] > J - PAD and r[0] < J + jl + PAD], key=lambda r: (r[0], r[1])); n_thru = sum(1 for r in x if r[0] <= J - ANCH and r[1] >= J + jl + ANCH); thru[pl] = n_thru
        for i, (st, en, mq, c0, c1) in enumerate(near):
            ar.plot([st / 1e3, en / 1e3], [i, i], color="#888888" if mq >= 10 else "#f18c3a", lw=0.9, solid_capstyle="butt")
            for p, c in ((st, c0), (en, c1)):
                if c >= 500 and 0 <= p <= L: ar.plot([p / 1e3], [i], marker="|", color="#d73027", ms=4, mew=1.2)
        ar.set_ylim(-1, max(len(near), 1)); ar.set_yticks([]); plt.setp(ar.get_xticklabels(), visible=False)
        ar.set_ylabel(f"{pl.upper()} reads\nnear the join", fontsize=8)
        ar.text(0.5, 1.01, f"{len(near)} alignments within {PAD // 1000} kb of the join, {n_thru} run through it (>= 5 kb aligned on both sides)", transform=ar.transAxes, ha="center", fontsize=7.5, style="italic")
    a = ax["asm"]
    for k2, st, n, lab in bins[nm]:
        if k2 == "chr": a.broken_barh([(st / 1e3, n / 1e3)], (0, 1), facecolors=col.get(lab, "#999999"), edgecolor="none")
    for k2, st, n, lab in bins[nm]:
        if k2 == "TEL": a.broken_barh([(st / 1e3, max(n, 600) / 1e3)], (0, 1), facecolors="black", edgecolor="none")
        if k2 == "TAR1": a.broken_barh([(st / 1e3, max(n, 600) / 1e3)], (0, 1), facecolors="red", edgecolor="none")
        if k2 == "N": a.add_patch(plt.Rectangle((st / 1e3, 0), max(n, 300) / 1e3, 1, fc="white", ec="black", lw=0.5, hatch="/////"))
    a.set_yticks([0.5]); a.set_yticklabels(["assembly"], fontsize=8); plt.setp(a.get_xticklabels(), visible=False)
    for k2, lab, iv in (("fh", "Flagger HiFi", flagger(nm, "hifi")), ("fo", "Flagger ONT", flagger(nm, "ont")), ("nf", "NucFlag", nucflag(nm))):
        a = ax[k2]; a.set_yticks([0.5]); a.set_yticklabels([lab], fontsize=7.5); a.set_ylim(0, 1); plt.setp(a.get_xticklabels(), visible=False)
        if iv is None: a.text(0.5, 0.5, "no BED for this sample", transform=a.transAxes, ha="center", fontsize=7); continue
        for st, en, l2 in iv:
            if l2 in ("Hap", "CORRECT", "GOOD") or l2 not in QCOL: continue
            a.broken_barh([(st / 1e3, max(en - st, 300) / 1e3)], (0, 1), facecolors=QCOL[l2], edgecolor="none")
            if en > lo and st < hi and en - st >= (hi - lo) / 60: a.text((max(st, lo) + min(en, hi)) / 2e3, 0.5, l2, ha="center", va="center", fontsize=6, color="white")
    a = ax["cp"]; a.set_ylim(0, 3); a.set_yticks([2.5, 1.5, 0.5]); a.set_yticklabels(["outer piece", "copy in the\nsame flank", "copy in the\nother haplotype"], fontsize=7.5)
    a.broken_barh([(0, J / 1e3)], (2.2, 0.6), facecolors="#4a4a4a")
    for h in hs: a.broken_barh([((h[2] + J + jl) / 1e3, (h[3] - h[2]) / 1e3)], (1.2, 0.6), facecolors="#6a8fd8")
    for h in ho: a.broken_barh([(h[2] / 1e3, (h[3] - h[2]) / 1e3)], (0.2, 0.6), facecolors="#9ab0e0")
    idw = lambda hh: sum(h[4] * (h[1] - h[0]) for h in hh) / sum(h[1] - h[0] for h in hh) if hh else float("nan")
    a.text(1.0, 1.5, f"  {cov(hs):.0%} of the outer piece, identity {idw(hs):.2%}", va="center", fontsize=7.5, transform=a.get_yaxis_transform())
    a.text(1.0, 0.5, f"  {cov(ho):.0%}, identity {idw(ho):.2%}" + ("" if oh else " (no other haplotype flank)"), va="center", fontsize=7.5, transform=a.get_yaxis_transform())
    a.set_xlabel("distance from the telomere (kb)", fontsize=8); a.tick_params(labelsize=7)
    for k2 in ax:
        for xv in (J, J + jl): ax[k2].axvline(xv / 1e3, color="black", ls=(0, (3, 3)), lw=0.7)
    v = jt.get(nm, {}).get("verdict", "not read-checked")
    fig.text(0.02, 0.985, f"{nm}   [{grp[nm]}]", fontsize=11, weight="bold", va="top")
    fig.text(0.02, 0.955, f"join {kind} at {J / 1e3:.1f} kb ({jl / 1e3:.1f} kb), read-check verdict {v}; reads through the join: HiFi {thru['hifi']}, ONT {thru['ont']}; "
             f"outer piece {J / 1e3:.1f} kb, copy past the join {cov(hs):.0%} at {idw(hs):.2%}, other haplotype {cov(ho):.0%} at {idw(ho):.2%}", fontsize=8.5, va="top")
    summ.append((grp[nm], nm, J, kind, v, thru["hifi"], thru["ont"], cov(hs), idw(hs), cov(ho), idw(ho)))
    pdf.savefig(fig); fig.savefig(f"{C}/{nm.replace('#', '_').replace(':', '_')}.png", dpi=110); plt.close(fig); log(f"page {nm}")
pdf.close()
with open(OUT.replace(".pdf", ".tsv"), "w") as o:
    o.write("group\tflank\tJ_bp\tjoin\tverdict\thifi_through\tont_through\tself_copy_cover\tself_copy_identity\tother_hap_cover\tother_hap_identity\n")
    for r in summ: o.write("\t".join(f"{x:.4f}" if isinstance(x, float) else str(x) for x in r) + "\n")
log(f"wrote {OUT}")
