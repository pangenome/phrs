#!/usr/bin/env python3
"""Is the outer piece of a flank (telomere -> join) a second copy of sequence that exists elsewhere, with reads split between the copies?
Per flank (telomere-first coordinates, q arms reverse-complemented):
  J        outer piece end: the join (wrong join of flank_joins_read_check.tsv, else its first join with a telomeric array, else its first join);
           flanks without a join use the k-mer copy offset (teldup.k500.tsv)
  copy     minimap2 -x asm20 of the outer piece [0, J) against (a) the same flank past the join and (b) the other haplotype's flank of the same arm:
           query cover, identity (matches / block length) and target range of the hits (primary and secondary)
  reads    HPRC release-2 ONT and HiFi alignments (HTTPS, as flank_read_profile.py), primary only: mean depth (all MAPQ and MAPQ >= 10) on the outer piece
           (2 kb trimmed at both ends), on the copy (a) and on the background (rest of the flank, N bases, outer piece and copy +-5 kb left out,
           median of 1 kb bins); share of outer reads with MAPQ 0; outer reads with a supplementary alignment (SA) in the copy (a).
usage: teldup_confirm.py GROUPS_TSV JOINS_TSV TELDUP_TSV FASTA_GZ OUT_TSV   (samtools and minimap2 in PATH)"""
import sys, re, csv, subprocess, urllib.request, datetime, statistics as st, tempfile, os
G, JT, TD, FA, OUT = sys.argv[1:6]; TRIM = 2000
S3 = "https://s3-us-west-2.amazonaws.com/human-pangenomics"; QC = "submissions/ca366a13-5bad-487b-8a57-97344e9aa0e4--HPRC_RELEASE_2_SUPPLEMENTARY_ASSEMBLY_QC"
NAME = re.compile(r"^(([^#]+)#([^#]+)#[^:]+):(\d+)-(\d+)_(chr[0-9XY]+)_(parm|qarm)$"); OP = re.compile(r"(\d+)([MIDNSHP=X])")
log = lambda m: print(f"[{datetime.datetime.now():%F %T}] {m}", file=sys.stderr, flush=True); bams = {}
def bam(sm, pl):
    if (sm, pl) not in bams:
        x = urllib.request.urlopen(f"{S3}?list-type=2&prefix={QC}/{sm}/hprc_r2/assembly_qc/read_alignments/{pl}/", timeout=60).read().decode()
        k = [k for k in re.findall(r"<Key>([^<]+)</Key>", x) if k.endswith(".bam")]; bams[sm, pl] = f"{S3}/{k[0]}" if len(k) == 1 else None
    return bams[sm, pl]
def run(c):
    r = subprocess.run(c, capture_output=True, text=True)
    if r.returncode: sys.exit(f"FATAL {' '.join(c[:3])}: {r.stderr[-400:]}")
    return r.stdout
rc = str.maketrans("ACGTNacgtn", "TGCANtgcan")
def seq(nm):  # telomere first
    s = "".join(run(["samtools", "faidx", FA, nm]).split("\n")[1:]).upper()
    return s.translate(rc)[::-1] if nm.endswith("qarm") else s
fai = [l.split("\t")[0] for l in open(FA + ".fai")]
grp = {r["flank"]: r["group"] for r in csv.DictReader(open(G), delimiter="\t")}
jt = {r["flank"]: r for r in csv.DictReader(open(JT), delimiter="\t")}
td = {r["flank"]: r for r in csv.DictReader(open(TD), delimiter="\t")}
log(f"{len(grp)} flanks; joins table {len(jt)}; teldup {len(td)}; fasta {FA} ({len(fai)} sequences)")
def cut(nm):  # J (bp from telomere), join length, how J was chosen
    if nm in jt:
        js = [(float(m.group(2)) * 1000, int(m.group(3)), m.group(1)) for m in re.finditer(r"([A-Z+]+)@([\d.]+):(\d+):\w+", jt[nm]["joins(kind@kb:len:class)"])]
        w = jt[nm]["first_wrong_join_kb_from_telomere"]
        if w != ".": j = min(js, key=lambda x: abs(x[0] - float(w) * 1000)); return int(j[0]), j[1], "wrong_join"
        t = [x for x in js if "TEL" in x[2]]; j = (t or js)[0]; return int(j[0]), j[1], "tel_join" if t else "first_join"
    if td[nm]["offset_kb"]: return int(float(td[nm]["offset_kb"]) * 1000), 0, "kmer_offset"
    sys.exit(f"FATAL {nm}: no join and no k-mer offset")
def aln(q, t, d):  # minimap2 outer piece vs target: query cover, identity, target range of hits covering >= 1 kb
    open(f"{d}/q.fa", "w").write(f">q\n{q}\n"); open(f"{d}/t.fa", "w").write(f">t\n{t}\n")
    h = [l.split("\t") for l in run(["minimap2", "-x", "asm20", "-c", "-t", "2", f"{d}/t.fa", f"{d}/q.fa"]).splitlines()]
    h = [x for x in h if int(x[3]) - int(x[2]) >= 1000]
    if not h: return 0.0, float("nan"), "", 0
    iv = sorted((int(x[2]), int(x[3])) for x in h); cov = 0; cs, ce = iv[0]
    for a, b in iv[1:]:
        if a > ce: cov += ce - cs; cs, ce = a, b
        else: ce = max(ce, b)
    cov += ce - cs; best = max(h, key=lambda x: int(x[9]))
    return cov / len(q), sum(int(x[9]) for x in h) / sum(int(x[10]) for x in h), f"{int(best[7]) / 1000:.1f}-{int(best[8]) / 1000:.1f}", len(h)
def reads(nm, pl, L, J, cp, nmask):
    ctg, sm, hp, fa, fb, chrom, arm = NAME.match(nm).groups(); fa, fb = int(fa), int(fb); b = bam(sm, pl)
    if b is None: log(f"SKIPPED {nm} {pl}: no single BAM"); return None
    tel = (lambda p: p - fa) if arm == "parm" else (lambda p: fb - p)  # contig pos -> bp from telomere
    d0, d10 = [0] * (L + 1), [0] * (L + 1); o_reads = o_q0 = o_sa = out = 0
    for l in run(["samtools", "view", "-F", "0x904", b, f"{ctg}:{fa}-{fb}"]).splitlines():
        out += 1
        f = l.split("\t"); pos, mq = int(f[3]), int(f[4]); end = pos + sum(int(k) for k, op in OP.findall(f[5]) if op in "MDN=X") - 1
        s, e = sorted((tel(max(pos, fa)), tel(min(end, fb))))
        for arr in ((d0, d10) if mq >= 10 else (d0,)): arr[s] += 1; arr[e + 1] -= 1
        if s < J - TRIM and e > TRIM:
            o_reads += 1; o_q0 += mq == 0
            sa = [x for x in f[11:] if x.startswith("SA:Z:")]
            if sa and cp and any(c.split(",")[0] == ctg and cp[0] <= tel(int(c.split(",")[1])) <= cp[1] for c in sa[0][5:].split(";") if c): o_sa += 1
    for arr in (d0, d10):
        for i in range(1, L + 1): arr[i] += arr[i - 1]
    mean = lambda a, s, e: sum(a[s:e]) / (e - s) if e > s else float("nan")
    skip = set(range(0, min(L, J + 5000))) | (set(range(max(0, cp[0] - 5000), min(L, cp[1] + 5000))) if cp else set())
    bins = [mean(d0, i, i + 1000) for i in range(0, L - 999, 1000) if not any(x in skip or nmask[x] for x in (i, i + 499, i + 999))]
    bg = st.median(bins) if bins else float("nan"); od, oq = mean(d0, TRIM, J - TRIM), mean(d10, TRIM, J - TRIM)
    cd = mean(d0, cp[0], cp[1]) if cp else float("nan")
    log(f"{nm[:45]} {pl}: {out} alignments in the flank, background {bg:.1f} ({len(bins)} bins), outer {od:.1f} (MAPQ>=10 {oq:.1f}), copy {cd:.1f}, outer reads {o_reads} (MAPQ 0 {o_q0}, SA in copy {o_sa})")
    return bg, od, oq, cd, o_reads, o_q0, o_sa
with open(OUT, "w") as o, tempfile.TemporaryDirectory(dir=os.environ.get("TMPDIR")) as d:
    o.write("group\tflank\tJ_kb\tJ_from\tkmer_offset_kb\tself_cover\tself_identity\tself_target_kb\tother_hap\tother_cover\tother_identity\tother_target_kb\t"
            "platform\tbg_depth\touter_depth\touter_ratio\touter_q10_depth\tcopy_depth\tcopy_ratio\touter_reads\touter_mapq0_share\touter_sa_in_copy\n")
    for nm, g in grp.items():
        J, jl, how = cut(nm); s = seq(nm); L = len(s); nmask = [c == "N" for c in s]
        if J < 3 * TRIM: log(f"{nm}: outer piece {J} bp < {3 * TRIM}, read metrics not computed")
        sc, si, stg, sn = aln(s[:J], s[J + jl:], d)
        cp = None
        if stg: a, b2 = (float(x) * 1000 for x in stg.split("-")); cp = (int(min(a, b2)) + J + jl, int(max(a, b2)) + J + jl)
        ctg, sm, hp = NAME.match(nm).group(1, 2, 3); tag = nm.rsplit("_", 2)[1:]
        oh = [x for x in fai if x.startswith(f"{sm}#") and not x.startswith(f"{sm}#{hp}#") and x.rsplit("_", 2)[1:] == tag]
        oc, oi, otg, _ = aln(s[:J], seq(oh[0]), d) if len(oh) == 1 else (float("nan"), float("nan"), "", 0)
        log(f"{g} {nm}: J {J} ({how}, join {jl} bp), self copy cover {sc:.2f} id {si:.4f} at {stg} kb past the join ({sn} hits) -> copy {cp}; other hap {oh} cover {oc:.2f} id {oi:.4f} at {otg}")
        stgo = f"{cp[0] / 1000:.1f}-{cp[1] / 1000:.1f}" if cp else ""
        for pl in ("ont", "hifi"):
            r = reads(nm, pl, L, J, cp, nmask) if J >= 3 * TRIM else None
            f = lambda x: f"{x:.3f}" if isinstance(x, float) else str(x)
            m = "\t".join(f(x) for x in (r[0], r[1], r[1] / r[0], r[2], r[3], r[3] / r[0], r[4], r[5] / r[4] if r[4] else float("nan"), r[6])) if r else "\t".join(["NA"] * 9)
            o.write(f"{g}\t{nm}\t{J / 1000:.1f}\t{how}\t{td.get(nm, {}).get('offset_kb', '')}\t{sc:.3f}\t{si:.4f}\t{stgo}\t{oh[0] if len(oh) == 1 else ''}\t{oc:.3f}\t{oi:.4f}\t{otg}\t{pl}\t{m}\n")
log("done")
