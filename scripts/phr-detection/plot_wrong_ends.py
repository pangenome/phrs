#!/usr/bin/env python3
"""Overview of the 33 chromosome ends excluded as assembly errors, with the 8 read-verified correct joins as controls.
One row per end, 0-500 kb from the telomere (q arms flipped). Per row:
  strips: the assembly (KaryoScope chromosome label per 1 kb bin, telomeric array black, TAR1 magenta, N grey); the outer piece (telomere -> join)
          and where minimap2 -x asm20 places it in the same flank past the join (hatched); HMM-Flagger v1.2.0 HiFi and ONT (conservative, canonical,
          no_Hap) and NucFlag v0.3.3 calls;
  reads:  ONT and HiFi depth per 1 kb bin, bins that no ONT read crosses with >= 5 kb on both sides (orange), and bins where reads end in a soft clip of
          telomere repeat (>= 50% TTAGGG/CCCTAA, red triangles: the molecule continues into a telomere there).
The join is the first wrong join of the read check (flank_joins_read_check.tsv), or for ends not in that table the first N run or internal telomere
block >= 2 kb from the end; ends without either are drawn without a join.
usage: plot_wrong_ends.py GROUPS_TSV(flank, group[, note: shown for ends without a join inside the flank]) BINS_TSV PROFILE_ONT PROFILE_HIFI JOINS_TSV KS_COLORS NUCFLAG_INDEX CACHE_DIR OUT_PREFIX
Sequences come from octopus01 (samtools faidx of the 500 kb flank FASTA), QC BEDs from the public HPRC bucket (HTTPS), cached in CACHE_DIR.
Writes OUT_PREFIX.pdf (one page per group block), OUT_PREFIX.p<N>.png and OUT_PREFIX.tsv (one line per end with the numbers in the row titles)."""
import sys, os, re, csv, subprocess, urllib.request, collections, datetime
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
GR, BINS, PONT, PHIFI, JT, KC, NI, C, OUT = sys.argv[1:10]; os.makedirs(C, exist_ok=True)
S3 = "https://s3-us-west-2.amazonaws.com/human-pangenomics"; QC = "submissions/ca366a13-5bad-487b-8a57-97344e9aa0e4--HPRC_RELEASE_2_SUPPLEMENTARY_ASSEMBLY_QC"
FA = "/moosefs/guarracino/HPRCv2/PHR_III/hprcv2.1Mb.telo_500kb_trimmed.fa.gz"; SAM = "/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools"
NAME = re.compile(r"^(([^#]+)#([^#]+)#[^:]+):(\d+)-(\d+)_(chr[0-9XY]+)_(parm|qarm)$"); XMAX = 500
log = lambda m: print(f"[{datetime.datetime.now():%F %T}] {m}", file=sys.stderr, flush=True)
rd = lambda p: list(csv.DictReader(open(p), delimiter="\t"))
def run(c, **k):
    r = subprocess.run(c, capture_output=True, text=True, **k)
    if r.returncode: sys.exit(f"FATAL {' '.join(c)[:200]}: {r.stderr[-400:]}")
    return r.stdout
def keys(prefix):
    x = urllib.request.urlopen(f"{S3}?list-type=2&prefix={prefix}", timeout=60).read().decode(); return re.findall(r"<Key>([^<]+)</Key>", x)
groups = [(r["flank"], r["group"]) for r in rd(GR)]; notes = {r["flank"]: r.get("note") or "" for r in rd(GR)}; order = list(dict.fromkeys(g for _, g in groups))
jt = {r["flank"]: r for r in rd(JT)}
bins = collections.defaultdict(list)
for r in rd(BINS): bins[r["flank"]].append((r["kind"], int(r["start"]), int(r["len"]), r["label"]))
miss = [f for f, _ in groups if f not in bins]
if miss: sys.exit(f"FATAL no KaryoScope bins for {len(miss)} flanks: {miss[:3]}")
prof = collections.defaultdict(dict)
for p in (PONT, PHIFI):
    for r in rd(p): prof[(r["flank"], r["platform"])][int(r["bin_kb"])] = (float(r["cov"]), int(r["span"]), int(r["tel_clips"]))
col = {r["feature"]: r["color"] for r in rd(KC) if r["feature_set"] == "chromosome"}; col["novel"] = "#C8C8C8"; col["unannotated"] = "#FFFFFF"
nuc = {(r["sample_id"], r["haplotype"]): r["location"].replace("s3://human-pangenomics", S3) for r in csv.DictReader(open(NI))}
log(f"{len(groups)} ends in {len(order)} groups; profiles ONT {sum(1 for f, _ in groups if (f, 'ont') in prof)}, HiFi {sum(1 for f, _ in groups if (f, 'hifi') in prof)}")
fa_c = f"{C}/seqs.fa"; need = [f for f, _ in groups]
if not os.path.exists(fa_c) or set(need) - {l[1:].strip() for l in open(fa_c) if l.startswith(">")}:
    open(fa_c, "w").write(run(["ssh", "octopus01", f"{SAM} faidx {FA} -r /dev/stdin"], input="\n".join(need) + "\n")); log(f"fetched {len(need)} sequences")
seq, cur = {}, None
for l in open(fa_c):
    if l.startswith(">"): cur = l[1:].strip(); seq[cur] = []
    else: seq[cur].append(l.strip().upper())
rc = str.maketrans("ACGTN", "TGCAN")
seq = {k: ("".join(v).translate(rc)[::-1] if k.endswith("qarm") else "".join(v)) for k, v in seq.items()}
def join(nm):  # (bp from telomere, length, kind, source) or None
    if nm in jt and jt[nm]["first_wrong_join_kb_from_telomere"] != "." or nm in jt and jt[nm]["verdict"] in ("correct", "undecided"):
        js = [(float(m.group(2)) * 1000, int(m.group(3)), m.group(1)) for m in re.finditer(r"([A-Z+]+)@([\d.]+):(\d+):\w+", jt[nm]["joins(kind@kb:len:class)"])]
        w = jt[nm]["first_wrong_join_kb_from_telomere"]
        j = min(js, key=lambda x: abs(x[0] - float(w) * 1000)) if w != "." else ([x for x in js if "TEL" in x[2]] or js)[0]
        return int(j[0]), j[1], j[2], "read check"
    c = sorted([(s, L, "N") for k, s, L, _ in bins[nm] if k == "N"] + [(s, L, "TEL") for k, s, L, _ in bins[nm] if k == "TEL" and s >= 2000])
    return (c[0][0], c[0][1], c[0][2], "first N run or internal telomere") if c else None
def aln(q, t, tag):
    p = f"{C}/{tag}"; open(f"{p}.q.fa", "w").write(f">q\n{q}\n"); open(f"{p}.t.fa", "w").write(f">t\n{t}\n")
    h = [l.split("\t") for l in run(["minimap2", "-x", "asm20", "-c", "-t", "4", f"{p}.t.fa", f"{p}.q.fa"]).splitlines()]
    return sorted((int(x[2]), int(x[3]), int(x[7]), int(x[8]), int(x[9]) / int(x[10])) for x in h if int(x[3]) - int(x[2]) >= 1000)
def tf(nm):
    fa, fb = (int(x) for x in NAME.match(nm).group(4, 5))
    return (lambda s, e: (s - fa, e - fa + 1)) if nm.endswith("parm") else (lambda s, e: (fb - e, fb - s + 1))
def bed(nm, path):
    ctg = NAME.match(nm).group(1); t = tf(nm); L = len(seq[nm]); out = []
    for l in open(path):
        x = l.split("\t")
        if x[0] != ctg or l.startswith("track"): continue
        s, e = t(int(x[1]) + 1, int(x[2]))
        if e > 0 and s < L: out.append((max(s, 0), min(e, L), x[3].strip()))
    return out
def flagger(nm, pl):
    sm = NAME.match(nm).group(2); cf = f"{C}/{sm}.flagger_{pl}.bed"
    if not os.path.exists(cf):
        k = [x for x in keys(f"{QC}/{sm}/hprc_r2/assembly_qc/hmm_flagger/v1.2.0_{pl}/") if x.endswith("prediction.conservative.canonical.no_Hap.bed")]
        if len(k) != 1: log(f"{sm} flagger {pl}: {len(k)} BEDs, skipped"); open(cf, "w").write(""); return None
        urllib.request.urlretrieve(f"{S3}/{k[0]}", cf); log(f"{sm} flagger {pl}: {k[0].rsplit('/', 1)[1]}")
    return bed(nm, cf) if os.path.getsize(cf) else None
def nucflag(nm):
    sm, hp = NAME.match(nm).group(2, 3); u = nuc.get((sm, hp)); cf = f"{C}/{sm}_{hp}.nucflag.bed"
    if u is None: log(f"{sm} hap {hp}: no NucFlag BED in the index"); return None
    if not os.path.exists(cf): urllib.request.urlretrieve(u, cf); log(f"{sm} hap {hp} nucflag: {u.rsplit('/', 1)[1]}")
    return bed(nm, cf)
QCOL = {"Err": "#d73027", "Dup": "#fdae61", "Col": "#7b3294", "NNN": "#bdbdbd", "Hap": "#4393c3", "MISJOIN": "#d73027", "COLLAPSE": "#7b3294",
        "COLLAPSE_VAR": "#c2a5cf", "COLLAPSE_OTHER": "#9970ab", "HET": "#4393c3"}
GCOL = ["#d95f02", "#7570b3", "#e7298a", "#66a61e", "#1b9e77", "#a6761d"]
def short(f):
    m = NAME.match(f); return f"{m.group(2)}#{m.group(3)} {m.group(6)[3:]}{m.group(7)[0]}"
rows = []
for nm, g in groups:
    j = join(nm); s = seq[nm]; L = len(s); r = {"flank": nm, "group": g, "short": short(nm), "join": j}
    if j and j[0] >= 1000:
        J, JL = j[0], j[1]; hh = [h for h in aln(s[:J], s[J + JL:], "copy") if h[1] - h[0] >= 1000]
        tot, ce = 0, -1
        for a, b in sorted((h[0], h[1]) for h in hh): tot += max(0, b - max(a, ce)); ce = max(ce, b)
        r["copy"] = [(J + JL + h[2], J + JL + h[3], h[4]) for h in hh]; r["cover"] = tot / J
        r["identity"] = sum((h[1] - h[0]) * h[4] for h in hh) / sum(h[1] - h[0] for h in hh) if hh else None
    else: r["copy"], r["cover"], r["identity"] = [], None, None
    for pl in ("ont", "hifi"):
        p = prof.get((nm, pl), {})
        if not p: r[f"cross_{pl}"] = r[f"telclip_{pl}"] = None; continue
        if j:
            b0, b1 = max(0, j[0] // 1000 - 1), (j[0] + j[1]) // 1000 + 1
            r[f"cross_{pl}"] = min(p[k][1] for k in range(b0, b1 + 1) if k in p)
            r[f"telclip_{pl}"] = sum(p[k][2] for k in range(b0 - 4, b1 + 5) if k in p)
        else: r[f"cross_{pl}"] = r[f"telclip_{pl}"] = None
    r["flagger_hifi"], r["flagger_ont"], r["nucflag"] = flagger(nm, "hifi"), flagger(nm, "ont"), nucflag(nm)
    rows.append(r); log(f"{r['short']} ({g}): join {j}, copy cover {r['cover']}, crossing ONT/HiFi {r['cross_ont']}/{r['cross_hifi']}, telomere clips ONT/HiFi {r['telclip_ont']}/{r['telclip_hifi']}")
with open(f"{OUT}.tsv", "w") as o:
    o.write("flank\tgroup\tjoin_kb\tjoin_len\tjoin_kind\tjoin_source\tcopy_cover\tcopy_identity\tcross_ont\tcross_hifi\ttel_clips_ont\ttel_clips_hifi\n")
    for r in rows:
        j = r["join"] or (None, None, None, None); fmt = lambda v, f: "NA" if v is None else format(v, f)
        o.write(f"{r['flank']}\t{r['group']}\t{fmt(j[0] / 1000 if j[0] is not None else None, '.1f')}\t{fmt(j[1], 'd')}\t{j[2] or 'NA'}\t{j[3] or 'NA'}\t"
                f"{fmt(r['cover'], '.3f')}\t{fmt(r['identity'], '.4f')}\t{fmt(r['cross_ont'], 'd')}\t{fmt(r['cross_hifi'], 'd')}\t{fmt(r['telclip_ont'], 'd')}\t{fmt(r['telclip_hifi'], 'd')}\n")
PER = 9; pages = []
for gi, g in enumerate(order):
    rr = [r for r in rows if r["group"] == g]
    for i in range(0, len(rr), PER): pages.append((gi, g, rr[i:i + PER]))
with PdfPages(f"{OUT}.pdf") as pdf:
    for pn, (gi, g, rr) in enumerate(pages, 1):
        fig = plt.figure(figsize=(11, 1.5 * PER + 1.4)); gs = fig.add_gridspec(3 * PER, 1, height_ratios=[0.32, 1.0, 0.9] * PER, hspace=0.08, top=0.94, bottom=0.08, left=0.06, right=0.99)
        gc = GCOL[gi % len(GCOL)]; fig.suptitle(g, x=0.06, ha="left", fontsize=11, color=gc, fontweight="bold")
        for k, r in enumerate(rr):
            a1 = fig.add_subplot(gs[3 * k + 1]); a2 = fig.add_subplot(gs[3 * k + 2], sharex=a1); nm = r["flank"]
            ys = {"asm": 4, "piece": 3, "fh": 2, "fo": 1, "nf": 0}
            for kd, s0, L0, lab in bins[nm]:
                if s0 / 1000 > XMAX: continue
                c = col.get(lab, "#FFFFFF") if kd == "chr" else {"TEL": "black", "TAR1": "#e7298a", "N": "#636363"}[kd]
                a1.add_patch(plt.Rectangle((s0 / 1000, ys["asm"] + (0.1 if kd == "chr" else 0.0)), max(L0 / 1000, 0.6 if kd != "chr" else 0), 0.8 if kd == "chr" else 1.0, color=c, lw=0, zorder=2 if kd != "chr" else 1))
            if r["join"]:
                J = r["join"][0] / 1000
                a1.add_patch(plt.Rectangle((0, ys["piece"] + 0.15), J, 0.7, color=gc, alpha=0.6, lw=0))
                for c0, c1, _ in r["copy"]: a1.add_patch(plt.Rectangle((c0 / 1000, ys["piece"] + 0.15), (c1 - c0) / 1000, 0.7, facecolor="none", edgecolor=gc, hatch="////", lw=0.8))
                for a in (a1, a2): a.axvline(J, color=gc, lw=0.8, ls="--")
            for key, iv in (("fh", r["flagger_hifi"]), ("fo", r["flagger_ont"]), ("nf", r["nucflag"])):
                if iv is None: a1.text(1, ys[key] + 0.5, "no data", fontsize=5, va="center", color="#969696"); continue
                for s0, e0, lab in iv:
                    if lab in QCOL and s0 / 1000 < XMAX: a1.add_patch(plt.Rectangle((s0 / 1000, ys[key] + 0.15), max((e0 - s0) / 1000, 0.6), 0.7, color=QCOL[lab], lw=0))
            a1.set_ylim(0, 5); a1.set_yticks([v + 0.5 for v in ys.values()]); a1.set_yticklabels(["assembly", "outer piece", "Flagger HiFi", "Flagger ONT", "NucFlag"], fontsize=5)
            ymax = 1
            for pl, cc in (("ont", "#252525"), ("hifi", "#969696")):
                p = prof.get((nm, pl), {})
                if not p: continue
                xs = sorted(x for x in p if x < XMAX); ymax = max(ymax, max(p[x][0] for x in xs))
                a2.plot([x + 0.5 for x in xs], [p[x][0] for x in xs], color=cc, lw=0.8)
            po = prof.get((nm, "ont"), {})
            for x in sorted(po):
                if x < XMAX and po[x][1] == 0: a2.axvspan(x, x + 1, color="#fdd0a2", lw=0, zorder=0)
            for pl, cc in (("ont", "#b2182b"), ("hifi", "#ef8a62")):
                p = prof.get((nm, pl), {})
                tx = [x + 0.5 for x in p if x < XMAX and p[x][2] > 0]
                if tx: a2.scatter(tx, [ymax * (1.18 if pl == "ont" else 1.06)] * len(tx), marker="v", s=9, color=cc, zorder=3, lw=0)
            a2.set_ylim(0, ymax * 1.3); a2.set_xlim(0, XMAX); a2.tick_params(labelsize=6); a2.set_ylabel("depth", fontsize=6)
            plt.setp(a1.get_xticklabels(), visible=False); a1.tick_params(axis="x", length=0)
            if k < len(rr) - 1: plt.setp(a2.get_xticklabels(), visible=False)
            for a in (a1, a2):
                for sp in ("top", "right"): a.spines[sp].set_visible(False)
            f = lambda v: "NA" if v is None else str(v)
            jt_ = f"join {r['join'][2]} at {r['join'][0] / 1000:.1f} kb ({r['join'][1]:,} bp)" if r["join"] else (notes[nm] or "no join inside the flank")
            cp = f"; outer piece copied: {r['cover']:.0%} at {r['identity']:.2%}" if r["cover"] is not None and r["identity"] is not None else ("; outer piece not found elsewhere in the flank" if r["cover"] == 0 else "")
            a1.set_title(f"{r['short']}   {jt_};  reads crossing ONT/HiFi {f(r['cross_ont'])}/{f(r['cross_hifi'])};  telomere-clipped reads at the join ONT/HiFi {f(r['telclip_ont'])}/{f(r['telclip_hifi'])}{cp}",
                         fontsize=6.5, loc="left", pad=2)
        a2.set_xlabel("distance from the telomere (kb)", fontsize=8)
        h = [plt.Line2D([], [], color="#252525", lw=1), plt.Line2D([], [], color="#969696", lw=1), plt.Rectangle((0, 0), 1, 1, color="#fdd0a2"),
             plt.Line2D([], [], marker="v", color="#b2182b", lw=0), plt.Rectangle((0, 0), 1, 1, color="black"), plt.Rectangle((0, 0), 1, 1, color="#e7298a"),
             plt.Rectangle((0, 0), 1, 1, color="#636363"), plt.Rectangle((0, 0), 1, 1, facecolor="none", edgecolor="#555555", hatch="////"),
             plt.Rectangle((0, 0), 1, 1, color="#d73027"), plt.Rectangle((0, 0), 1, 1, color="#fdae61"), plt.Rectangle((0, 0), 1, 1, color="#7b3294"),
             plt.Rectangle((0, 0), 1, 1, color="#4393c3"), plt.Rectangle((0, 0), 1, 1, color="#bdbdbd")]
        fig.legend(h, ["ONT depth", "HiFi depth", "no ONT read crosses (5 kb each side)", "reads ending in telomere repeat (ONT dark, HiFi light)", "telomere repeat", "TAR1",
                       "N run", "copy of the outer piece", "Flagger Err / NucFlag MISJOIN", "Flagger Dup", "Flagger Col / NucFlag COLLAPSE", "Flagger Hap / NucFlag HET",
                       "Flagger NNN (gap)"], loc="lower center", ncol=5, fontsize=6.5, frameon=False, bbox_to_anchor=(0.5, 0.0))
        fig.text(0.06, 0.955, "assembly bar: CHM13 chromosome of each 1 kb assigned by KaryoScope (one colour per chromosome, light blue = k-mers shared by several chromosomes)",
                 fontsize=6.5, color="#555555")
        pdf.savefig(fig); fig.savefig(f"{OUT}.p{pn}.png", dpi=130); plt.close(fig)
log(f"{len(rows)} ends, {len(pages)} pages -> {OUT}.pdf, {OUT}.tsv")
