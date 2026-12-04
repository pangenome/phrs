#!/usr/bin/env python3
"""What kind of error each correction fixed: the released and the corrected sequence of every change, aligned to each other.

usage: error_nature.py SAMTOOLS MINIMAP2 D VERSION_DIR OUT_PREFIX [FINALS_TSV]   (D = washu_v131; VERSION_DIR = the 4 changes tables)
Inputs: VERSION_DIR/<v>.<SM>.changes.tsv (g1_changes_report.py), norm_<v>/<SM>#<h>.fa.gz (release), the corrected FASTA of
FINALS_TSV (default g1_finals.tsv next to this script; columns version, sample, dir), g1/rebuild_<v>/<SM>/{tasks.tsv,cand.tsv} (the flagged 10 kb bins behind each G1 locus).
Per change: release [orig_start - 2 kb, orig_end + 2 kb) and corrected [final_start - 2 kb, final_end + 2 kb) (cut at the contig ends),
minimap2 -cx asm20 --eqx -z 1000000,1000000 -r 2000,500000 (corrected = query, release = target), primary records only. A window
with no record is aligned again with -f 100000, which keeps the minimizers of telomeric repeats that the default fraction filter
drops in windows made of the array (logged; column minimap2_f). -f 100000 is not used everywhere: it ran > 8 min on one satellite window.
Counts: substitutions (=X bases), small indels (I/D < 50 bp, plus release or corrected stretches < 50 bp outside every record,
which happens at a contig end with no flank: events, bp), large indels (I/D >= 50 bp plus stretches >= 50 bp outside every record).
Class (first that applies): end_replace, tip_trim, gap (N count changed), structural (any large indel), small_indel, substitution,
identical. Read signal (G1): low_depth (a flagged bin with HiFi depth <= 0.25 x contig median), snv (HiFi SNV >= 3), or both.
out: OUT_PREFIX.nature.tsv (one row per change), OUT_PREFIX.errors.bed (BED9 on the release coordinates; itemRgb by class;
an insertion, orig_start = orig_end, is written as the 1 bp before the insertion point); log on stderr.
"""
import collections, csv, glob, os, re, subprocess, sys, tempfile, time
S, MM, D, VD, OUT = sys.argv[1:6]; F, SV = 2000, 50
FT = sys.argv[6] if len(sys.argv) > 6 else f"{os.path.dirname(os.path.abspath(__file__))}/g1_finals.tsv"
def log(m): print(f"[{time.strftime('%Y-%m-%d %H:%M:%S %Z')}] {m}", file=sys.stderr, flush=True)
RGB = {"end_replace": "235,104,52", "tip_trim": "235,104,52", "gap": "27,175,122", "structural": "196,30,58",
       "small_indel": "42,120,214", "substitution": "122,92,196", "identical": "163,162,158"}
here = os.path.dirname(os.path.abspath(__file__))
fin = {(r["version"], r["sample"]): r["dir"] for r in csv.DictReader(open(FT), delimiter="\t")}
files = sorted(glob.glob(f"{VD}/*.changes.tsv")); log(f"inputs: {files}; finals {FT}; D {D}; samtools {S}; minimap2 {MM}")
if len(files) != 4: sys.exit(f"ERROR expected 4 changes tables in {VD}, found {len(files)}")
rows = [r for f in files for r in csv.DictReader(open(f), delimiter="\t")]
V = rows[0]["version"]; log(f"version {V}: {len(rows)} changes")
def fai(fa): return {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(fa + ".fai")}
def faidx(fa, regs):  # regs: list of (contig, a, b) 0-based; one samtools call; returns sequences in order
    if not regs: return []
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as t: t.writelines(f"{c}:{a + 1}-{b}\n" for c, a, b in regs)
    out = subprocess.run([S, "faidx", fa, "-r", t.name], capture_output=True, text=True, check=True).stdout; os.unlink(t.name)
    seqs = ["".join(x.split("\n")[1:]) for x in out.split(">")[1:]]
    if len(seqs) != len(regs): sys.exit(f"ERROR {fa}: {len(regs)} regions asked, {len(seqs)} returned")
    for (c, a, b), s in zip(regs, seqs):
        if len(s) != b - a: sys.exit(f"ERROR {fa} {c}:{a}-{b}: {len(s)} bp returned")
    return seqs
cand = {}  # (SM, h, locus) -> (low_depth, snv)
for sm in sorted({r["sample"] for r in rows}):
    rd = f"{D}/g1/rebuild_{V}/{sm}"; cr = {(r["contig"], int(r["start"]), int(r["end"])): r for r in csv.DictReader(open(f"{rd}/cand.tsv"), delimiter="\t")}
    n = 0
    for l in open(f"{rd}/tasks.tsv"):
        i, g, reg = l.split("\t")[:3]; c, ab = reg.rsplit(":", 1); a, b = map(int, ab.split("-"))
        r = cr.get((c, a - 1, b))
        if r is None: continue  # locus not from cand.tsv (end sweep); read signal NA
        cand[(sm, f"{i}.{g}")] = (float(r["hifi_depth_min"]) <= 0.25 * float(r["hifi_depth_contig_median"]), int(r["hifi_snv"]) >= 3); n += 1
    log(f"{sm}: {n} loci with a flagged-bin group in {rd}/cand.tsv")
def cig(paf):  # counts from the primary records of one PAF; target = release window, query = corrected window
    recs = [l.split("\t") for l in paf.splitlines() if "tp:A:P" in l]
    sub = si = sib = li = lib = 0; tcov, qcov = [], []
    for f in recs:
        qcov.append((int(f[2]), int(f[3]))); tcov.append((int(f[7]), int(f[8])))
        cg = next(x[5:] for x in f[12:] if x.startswith("cg:Z:"))
        for n, op in re.findall(r"(\d+)([=XIDM])", cg):
            n = int(n)
            if op == "X": sub += n
            elif op in "ID":
                if n >= SV: li += 1; lib += n
                else: si += 1; sib += n
    return recs, sub, si, sib, li, lib, tcov, qcov
def uncovered(iv, L):  # stretches of [0, L) outside the intervals: (>= SV bp, < SV bp)
    big, small, p = [], [], 0
    for a, b in sorted(iv) + [(L, L)]:
        if a > p: (big if a - p >= SV else small).append(a - p)
        p = max(p, b)
    return big, small
by = collections.defaultdict(list)
for k, r in enumerate(rows): by[(r["sample"], int(r["haplotype"]))].append(k)
res = {}
with tempfile.TemporaryDirectory(dir=os.environ.get("TMPDIR", "/tmp")) as T:
    for (sm, h), ks in sorted(by.items()):
        fo, ff = f"{D}/norm_{V}/{sm}#{h}.fa.gz", f"{D}/{fin[(V, sm)]}/{sm}#{h}.fa.gz"; Lo, Lf = fai(fo), fai(ff)
        ro, rf = [], []
        for k in ks:
            r = rows[k]; c = r["contig"]; a, b, fa_, fe_ = (int(r[x]) for x in ("orig_start", "orig_end", "final_start", "final_end"))
            ro.append((c, max(0, a - F), min(Lo[c], b + F))); rf.append((c, max(0, fa_ - F), min(Lf[c], fe_ + F)))
        so, sf = faidx(fo, ro), faidx(ff, rf); log(f"{sm}#{h}: {len(ks)} changes, release {fo}, corrected {ff}")
        for k, o, n_ in zip(ks, so, sf):
            r = rows[k]
            with open(f"{T}/t.fa", "w") as t: t.write(f">t\n{o}\n")
            with open(f"{T}/q.fa", "w") as q: q.write(f">q\n{n_}\n")
            for ff_ in ("default", "100000"):
                paf = subprocess.run([MM, "-cx", "asm20", "--eqx", "-z", "1000000,1000000", "-r", "2000,500000", "-t", "2"] + (["-f", ff_] if ff_ != "default" else [])
                                     + [f"{T}/t.fa", f"{T}/q.fa"], capture_output=True, text=True, check=True).stdout
                recs, sub, si, sib, li, lib, tcov, qcov = cig(paf)
                if recs: break
                log(f"NO ALIGNMENT with -f {ff_}: {r['contig']} {r['change_id']} {r['step']}: release {len(o)} bp, corrected {len(n_)} bp")
            (ut, st_), (uq, sq) = uncovered(tcov, len(o)), uncovered(qcov, len(n_))
            li += len(ut) + len(uq); lib += sum(ut) + sum(uq); si += len(st_) + len(sq); sib += sum(st_) + sum(sq)
            step = r["step"]; dN = int(r["final_N"]) - int(r["orig_N"])
            cl = step if step != "G1" else "gap" if dN else "structural" if li else "small_indel" if si else "substitution" if sub else "identical"
            ld, sn = cand.get((sm, r["change_id"]), (None, None))
            sig = "NA" if ld is None else "both" if ld and sn else "low_depth" if ld else "snv" if sn else "none"
            res[k] = dict(cls=cl, records=len(recs), substitutions=sub, small_indels=si, small_indel_bp=sib, large_indels=li, large_indel_bp=lib,
                          release_window_bp=len(o), corrected_window_bp=len(n_), read_signal=sig, minimap2_f=ff_)
cols = list(rows[0].keys()) + ["class", "read_signal", "substitutions", "small_indels", "small_indel_bp", "large_indels", "large_indel_bp",
                               "records", "release_window_bp", "corrected_window_bp", "minimap2_f"]
with open(f"{OUT}.nature.tsv", "w") as o:
    o.write("\t".join(cols) + "\n")
    for k, r in enumerate(rows):
        x = res[k]; o.write("\t".join([r[c] for c in rows[0]] + [str(x[c]) for c in ("cls", "read_signal", "substitutions", "small_indels",
                         "small_indel_bp", "large_indels", "large_indel_bp", "records", "release_window_bp", "corrected_window_bp", "minimap2_f")]) + "\n")
with open(f"{OUT}.errors.bed", "w") as o:
    for k, r in sorted(enumerate(rows), key=lambda kr: (kr[1]["contig"], int(kr[1]["orig_start"]))):
        a, b = int(r["orig_start"]), int(r["orig_end"])
        if a == b: a = max(0, a - 1); b = a + 1
        x = res[k]; nm = f"{r['change_id']}|{x['cls']}|sub={x['substitutions']},indel<50={x['small_indels']},indel>=50={x['large_indels']}|{r['sample']}"
        o.write(f"{r['contig']}\t{a}\t{b}\t{nm}\t0\t.\t{a}\t{b}\t{RGB[x['cls']]}\n")
c = collections.Counter(x["cls"] for x in res.values()); s = collections.Counter(x["read_signal"] for x in res.values())
log(f"classes {dict(c)}; read signal {dict(s)}; no alignment {sum(x['records'] == 0 for x in res.values())}")
log(f"wrote {OUT}.nature.tsv and {OUT}.errors.bed ({len(rows)} rows)")
