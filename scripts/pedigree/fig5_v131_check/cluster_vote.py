#!/usr/bin/env python3
"""Per-cluster read vote: is each cluster of differences inside a replaced piece a correction or a new error?

usage: cluster_vote.py D VERSION SAMPLE CLUSTERS_TSV FLANK WORK OUT_PREFIX
CLUSTERS_TSV from piece_clusters.py (released coordinates of norm_VERSION). Same logic as the G1 vote (g1_locus.sbatch), one
cluster at a time. Per cluster of SAMPLE:
  old = released [rel_start - FLANK, rel_end + FLANK); new = the same window with only this cluster replaced by cor_seq (the
  other clusters stay released in both, so they cannot bias the vote).
  reads = primary records (-F 0x900) of the whole-genome HiFi BAMs / ONT CRAMs (norm_VERSION) on [rel_start - 1 kb, rel_end + 1 kb),
  plus reads at the places where the new bases also match elsewhere (new cluster +- 2 kb, >= 500 bp, mapped to the released
  diploid with -N 20 -p 0.5; hits outside the window +- 10 kb), as G1 recruits them.
  AS old / AS new: read aligned to the old and the new window (minimap2 2.31 map-hifi / map-ont -c, best record).
  AS elsewhere: best record of the read on the released diploid (g1/mmi/VERSION/SAMPLE.<tech>.mmi, -N 20 -p 0.5) outside the window.
  vote old when AS old > max(AS new, AS elsewhere), new when AS new > max(AS old, AS elsewhere) (G1 rule), else none.
  call per tech: one-sided binomial P(X >= k | n = old + new, p = 0.5) < 0.01 for new or old, else none.
  verdict: correction (HiFi new, ONT new), new_error (both old), conflict (one new, one old), weak_new / weak_old (one tech, the
  other none), undecided (none). ONT misreads homopolymer lengths: see repeat_length_only.
out: OUT_PREFIX.reads.tsv (key, tech, read, mapq, AS old, new, elsewhere, vote), OUT_PREFIX.clusters.tsv. Log on stderr.
"""
import collections, glob, math, os, subprocess, sys, time
D, V, SM, CL, F, W, OUT = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], int(sys.argv[5]), sys.argv[6], sys.argv[7]
S = "/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools"; MM = f"{D}/scripts_tmp/minimap2-2.31/minimap2"; T = os.environ.get("SLURM_CPUS_PER_TASK", "4")
def log(m): print(f"[{time.strftime('%Y-%m-%dT%H:%M:%S%z')}] {m}", file=sys.stderr, flush=True)
def run(c): return subprocess.run(c, capture_output=True, text=True, check=True).stdout
def paf_as(out):  # read -> list of (target, start, end, AS)
    d = collections.defaultdict(list)
    for l in out.splitlines():
        x = l.split("\t"); a = [int(y[5:]) for y in x[12:] if y.startswith("AS:i:")]
        if a: d[x[0]].append((x[5], int(x[7]), int(x[8]), a[0]))
    return d
def binom(k, n): return sum(math.exp(math.lgamma(n + 1) - math.lgamma(i + 1) - math.lgamma(n - i + 1) - n * math.log(2)) for i in range(k, n + 1)) if n else 1.0
REF = {h: f"{D}/norm_{V}/{SM}#{h}.fa.gz" for h in ("1", "2")}
LEN = {h: {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(REF[h] + ".fai")} for h in REF}
BAM = {"hifi": sorted(glob.glob(f"{D}/hifi/bam/SRR*.{SM}.{V}.bam")), "ont": sorted(glob.glob(f"{D}/ont_full/SRR*.{SM}.{V}.cram"))}
MMI = {t: f"{D}/g1/mmi/{V}/{SM}.{t}.mmi" for t in BAM}
for t in BAM:
    if not BAM[t] or not os.path.exists(MMI[t]): sys.exit(f"ERROR {t}: alignments {BAM[t]} or index {MMI[t]} missing")
rows = [l.rstrip("\n").split("\t") for l in open(CL)]; h = rows[0]; rows = [dict(zip(h, r)) for r in rows[1:]]
rows = [r for r in rows if r["sample"] == SM and r["version"] == V]
log(f"start {SM} {V} on {os.uname()[1]}: {len(rows)} clusters, flank {F}, HiFi {len(BAM['hifi'])} BAMs, ONT {len(BAM['ont'])} CRAMs, indexes {MMI}")
os.makedirs(W, exist_ok=False)
def view(t, regs):
    out = {}
    for b in BAM[t]:
        for l in run([S, "view", "-F", "0x900"] + (["-T", f"{D}/cram_refs/norm_{V}.{SM}.fa.gz"] if b.endswith(".cram") else []) + [b] + regs).splitlines():
            x = l.split("\t")
            if x[0] not in out and x[9] != "*": out[x[0]] = (int(x[4]), x[9], x[10] if x[10] != "*" else "I" * len(x[9]))
    return out
# 1 windows and the new-sequence queries for recruitment
C = []
with open(f"{W}/q.fa", "w") as q:
    for r in rows:
        key = f"{r['version']}|{r['change_id']}|{r['contig']}|c{r['cluster']}"; c, hp = r["contig"], r["haplotype"]
        a, e = int(r["rel_start"]), int(r["rel_end"]); ws, we = max(0, a - F), min(LEN[hp][c], e + F)
        old = "".join(run([S, "faidx", REF[hp], f"{c}:{ws + 1}-{we}"]).split("\n")[1:])
        if len(old) != we - ws: sys.exit(f"ERROR window length {key}: {len(old)} vs {we - ws}")
        new = old[:a - ws] + r["cor_seq"] + old[e - ws:]
        C.append(dict(r=r, key=key, c=c, a=a, e=e, ws=ws, we=we, old=old, new=new))
        qs, qe = max(0, a - ws - 2000), min(len(new), a - ws + len(r["cor_seq"]) + 2000)
        if len(r["cor_seq"]) + e - a >= 500 or int(r["differences"]) >= 50: q.write(f">{len(C) - 1}\n{new[qs:qe]}\n")
log(f"1 windows: {len(C)}; recruitment queries {sum(1 for l in open(f'{W}/q.fa') if l.startswith('>'))}")
hits = collections.defaultdict(set)
if os.path.getsize(f"{W}/q.fa"):
    for l in run([MM, "-c", "-N", "20", "-p", "0.5", "-t", T, MMI["hifi"], f"{W}/q.fa"]).splitlines():
        x = l.split("\t"); k = C[int(x[0])]; tc, ts, te = x[5], int(x[7]), int(x[8])
        if not (tc == k["c"] and te > k["ws"] and ts < k["we"]): hits[int(x[0])].add(f"{tc}:{max(1, ts - 10000)}-{te + 10000}")
log("1 recruitment hits: " + ", ".join(f"{C[i]['key']} {len(v)}" for i, v in sorted(hits.items())))
# 2 reads per cluster and tech, diploid mapping of their union
R = {}
for t in BAM:
    allr = {}
    for i, k in enumerate(C):
        own = view(t, [f"{k['c']}:{max(1, k['a'] - 1000)}-{k['e'] + 1000}"]); rec = view(t, sorted(hits[i])) if hits[i] else {}
        R[(i, t)] = {**rec, **own}; allr.update(R[(i, t)])
        log(f"2 reads {k['key']} {t}: {len(own)} at the cluster, {len(set(rec) - set(own))} recruited")
    with open(f"{W}/{t}.fq", "w") as f:
        for n, (m, s, qq) in allr.items(): f.write(f"@{n}\n{s}\n+\n{qq}\n")
    log(f"2 diploid mapping {t}: {len(allr)} reads, {sum(len(v[1]) for v in allr.values())} bp")
    R[("dip", t)] = paf_as(run([MM, "-c", "-x", f"map-{t}", "-N", "20", "-p", "0.5", "-t", T, MMI[t], f"{W}/{t}.fq"]))
    log(f"2 diploid mapping {t}: {len(R[('dip', t)])} reads aligned")
# 3 votes
ro = open(f"{OUT}.reads.tsv", "w"); ro.write("key\ttech\tread\tmapq\tas_old\tas_new\tas_elsewhere\tvote\n")
co = open(f"{OUT}.clusters.tsv", "w")
co.write("key\tcontig\trel_start\trel_end\tdifferences\tmain\tborder_bp\trepeat_length_only\twindow_bp\trecruit_regions\t"
         + "\t".join(f"{t}_{s}" for t in ("hifi", "ont") for s in ("old", "new", "none", "p_new", "p_old", "call")) + "\tverdict\n")
for i, k in enumerate(C):
    for side in ("old", "new"): open(f"{W}/{side}.fa", "w").write(f">{side}\n{k[side]}\n")
    call = {}; cnt = collections.Counter(); pv = {}
    for t in BAM:
        rd = R[(i, t)]
        with open(f"{W}/r.fq", "w") as f:
            for n, (m, s, qq) in rd.items(): f.write(f"@{n}\n{s}\n+\n{qq}\n")
        asw = {side: paf_as(run([MM, "-c", "-x", f"map-{t}", "--secondary=no", "-t", T, f"{W}/{side}.fa", f"{W}/r.fq"])) for side in ("old", "new")}
        for n, (m, s, qq) in rd.items():
            ao = max([x[3] for x in asw["old"].get(n, [])], default=0); an = max([x[3] for x in asw["new"].get(n, [])], default=0)
            ae = max([x[3] for x in R[("dip", t)].get(n, []) if not (x[0] == k["c"] and x[2] > k["ws"] and x[1] < k["we"])], default=0)
            v = "old" if ao > max(an, ae) else "new" if an > max(ao, ae) else "none"; cnt[(t, v)] += 1
            ro.write(f"{k['key']}\t{t}\t{n}\t{m}\t{ao}\t{an}\t{ae}\t{v}\n")
        o_, n_ = cnt[(t, "old")], cnt[(t, "new")]; pv[(t, "new")], pv[(t, "old")] = binom(n_, o_ + n_), binom(o_, o_ + n_)
        call[t] = "new" if pv[(t, "new")] < 0.01 else "old" if pv[(t, "old")] < 0.01 else "none"
    hc, oc = call["hifi"], call["ont"]
    vd = ("correction" if hc == oc == "new" else "new_error" if hc == oc == "old" else "conflict" if {hc, oc} == {"new", "old"}
          else "weak_new" if "new" in (hc, oc) else "weak_old" if "old" in (hc, oc) else "undecided")
    r = k["r"]
    co.write(f"{k['key']}\t{k['c']}\t{k['a']}\t{k['e']}\t{r['differences']}\t{r['main']}\t{r['border_bp']}\t{r['repeat_length_only']}\t{k['we'] - k['ws']}\t{len(hits[i])}\t"
             + "\t".join(f"{cnt[(t, 'old')]}\t{cnt[(t, 'new')]}\t{cnt[(t, 'none')]}\t{pv[(t, 'new')]:.3g}\t{pv[(t, 'old')]:.3g}\t{call[t]}" for t in ("hifi", "ont")) + f"\t{vd}\n")
    co.flush(); ro.flush()
    log(f"3 {k['key']}: {r['differences']} differences, main {r['main']}, repeat {r['repeat_length_only']}; HiFi old/new/none {cnt[('hifi', 'old')]}/{cnt[('hifi', 'new')]}/{cnt[('hifi', 'none')]} {hc}, ONT {cnt[('ont', 'old')]}/{cnt[('ont', 'new')]}/{cnt[('ont', 'none')]} {oc} -> {vd}")
for f in os.listdir(W): os.remove(f"{W}/{f}")
os.rmdir(W); log("end")
