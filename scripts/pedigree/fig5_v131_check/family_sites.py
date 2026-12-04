#!/usr/bin/env python3
"""Family check of every difference of every change (user 2026-12-03: always, information only, never changes sequence).

usage: family_sites.py D VERSION SAMPLE CHANGES_TSV FINAL_DIR MQ_FINAL_TAG WORK OUT_PREFIX
CHANGES_TSV = g1_changes_report.py output (release [orig_start, orig_end), final [final_start, final_end), 0-based).
Per change: release and final sequence +- 100 bp, aligned end to end (wfa2_global, gap-affine 2-piece); differences closer than
100 bp form one site. Per site: release context = the site +- 100 bp of the release, corrected context = the same on the final.
Both contexts are mapped (minimap2 2.31 -c -N 200 -p 0.5) to the released diploid of each relative (g1/mmi/VERSION/<rel>.hifi.mmi);
each record covering >= 90% of a context gives one relative copy (extended to the whole context, strand-aware; overlapping records
of the two contexts = one copy). Per copy, an exact match (string equality) is searched among all the sequences that take, at each
difference of the site independently, either the released or the corrected allele (flanks and the bases between differences as
released): the copy carries, per difference, rel or fin; no exact match = other. Relatives: PAN010, PAN011 -> PAN027, PAN028;
PAN027 -> PAN010, PAN011, PAN028; PAN028 -> PAN027. Merqury error k-mers starting within the difference (20 bp before it included):
release (merqury/VERSION) and final (TAG).
call per difference: corrected (some copy has the corrected allele, none the released one), released (the opposite), both,
neither (no copy matches exactly); call_same_chr: the same, counting only copies on the chromosome of the change.
out: OUT_PREFIX.sites.tsv (one row per difference), OUT_PREFIX.summary.tsv (calls per change); log on stderr.
"""
import collections, csv, gzip, os, re, subprocess, sys, time
D, V, SM, CH, FD, MQ, W, OUT = sys.argv[1:9]; F = 100
S = "/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools"; MM = f"{D}/scripts_tmp/minimap2-2.31/minimap2"; WF = f"{D}/scripts_tmp/wfa2-49c255d/wfa2_global"
REL = {"PAN010": ["PAN027", "PAN028"], "PAN011": ["PAN027", "PAN028"], "PAN027": ["PAN010", "PAN011", "PAN028"], "PAN028": ["PAN027"]}[SM]
T = os.environ.get("SLURM_CPUS_PER_TASK", "4")
def log(m): print(f"[{time.strftime('%Y-%m-%dT%H:%M:%S%z')}] {m}", file=sys.stderr, flush=True)
def run(c): return subprocess.run(c, capture_output=True, text=True, check=True).stdout
def fai(fa): return {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(fa + ".fai")}
def get(fa, c, a, b): return "".join(run([S, "faidx", fa, f"{c}:{a + 1}-{b}"]).split("\n")[1:]).upper() if b > a else ""
def kmers(tag):
    p = collections.defaultdict(list)
    for h in (1, 2):
        for l in gzip.open(f"{D}/merqury/{tag}/{SM}/{SM}_hap{h}_only.bed.gz", "rt"): f = l.split("\t"); p[f[0]].append(int(f[1]))
    return p
def nk(p, c, a, b): return sum(1 for x in p.get(c, []) if a - 20 <= x < max(b, a + 1))
os.makedirs(W, exist_ok=False); KR, KF = kmers(V), kmers(MQ); rows = list(csv.DictReader(open(CH), delimiter="\t")); sites = []
log(f"start {SM} {V}: {len(rows)} changes, relatives {REL}, final {FD}, merqury {V} / {MQ}")
for r in rows:
    if "NA" in (r["final_start"], r["final_end"]): log(f"skip {r['change_id']}: no final coordinates"); continue
    c, h = r["contig"], r["haplotype"]; rf, ff = f"{D}/norm_{V}/{SM}#{h}.fa.gz", f"{FD}/{SM}#{h}.fa.gz"
    o0, o1, f0, f1 = int(r["orig_start"]), int(r["orig_end"]), int(r["final_start"]), int(r["final_end"])
    ro, fo = max(0, o0 - F), max(0, f0 - F); rs, fs = get(rf, c, ro, min(fai(rf)[c], o1 + F)), get(ff, c, fo, min(fai(ff)[c], f1 + F))
    open(f"{W}/t.fa", "w").write(f">t\n{rs}\n"); open(f"{W}/q.fa", "w").write(f">q\n{fs}\n")
    t = q = 0; ev = []
    for k, op in re.findall(r"(\d+)([=XID])", run([WF, f"{W}/q.fa", f"{W}/t.fa"]).split("\t")[1]):
        k = int(k)
        if op == "=": t += k; q += k; continue
        ev.append([t, t + (k if op != "I" else 0), q, q + (k if op != "D" else 0), f"{k}{op}"]); t, q = ev[-1][1], ev[-1][3]
    if (t, q) != (len(rs), len(fs)): sys.exit(f"ERROR {r['change_id']}: CIGAR walks to {t},{q}, lengths {len(rs)},{len(fs)}")
    cl = []
    for e in ev:
        if cl and e[0] - cl[-1][-1][1] < F: cl[-1].append(e)
        else: cl.append([e])
    for i, cs in enumerate(cl):
        a, b, x, y = cs[0][0], cs[-1][1], cs[0][2], cs[-1][3]; L0, Q0 = max(0, a - F), max(0, x - F)
        sites.append(dict(change=r["change_id"], step=r["step"], contig=c, site=i + 1, ro=ro, fo=fo, ev=cs, L0=L0,
                          segs=[rs[L0:cs[0][0]]] + [rs[cs[j][1]:cs[j + 1][0]] for j in range(len(cs) - 1)] + [rs[cs[-1][1]:b + F]],
                          alle=[(rs[e[0]:e[1]], fs[e[2]:e[3]]) for e in cs], rel_ctx=rs[L0:b + F], fin_ctx=fs[Q0:y + F]))
    log(f"{r['change_id']} {c}:{o0}-{o1}: {len(ev)} differences, {len(cl)} sites")
with open(f"{W}/q.fa", "w") as o:
    for i, s in enumerate(sites): o.write(f">{i}|rel\n{s['rel_ctx']}\n>{i}|fin\n{s['fin_ctx']}\n")
def match(st, r):  # allele choices (0 rel, 1 fin) per difference that rebuild r exactly; up to 2 solutions
    out = []
    def go(j, p, ch):
        if len(out) > 1: return
        g = st["segs"][j]
        if r[p:p + len(g)] != g: return
        p += len(g)
        if j == len(st["alle"]): (out.append(ch) if p == len(r) else None); return
        for k in (0, 1):
            al = st["alle"][j][k]
            if r[p:p + len(al)] == al: go(j + 1, p + len(al), ch + [k])
    go(0, 0, []); return out
def rc(x): return x.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]
RF = {R: {h: f"{D}/norm_{V}/{R}#{h}.fa.gz" for h in "12"} for R in REL}; RL = {R: {h: fai(RF[R][h]) for h in "12"} for R in REL}
res = collections.defaultdict(list)  # (site, relative) -> [(copy contig, start, strand, choices or None)]
for R in REL:
    cp = collections.defaultdict(list)
    for l in run([MM, "-c", "-N", "200", "-p", "0.5", "-t", T, f"{D}/g1/mmi/{V}/{R}.hifi.mmi", f"{W}/q.fa"]).splitlines():
        z = l.split("\t"); ql, qs, qe, ts, te = int(z[1]), int(z[2]), int(z[3]), int(z[7]), int(z[8])
        if qe - qs < 0.9 * ql: continue
        tc, st = z[5], z[4]; xs, xe = (ts - qs, te + ql - qe) if st == "+" else (ts - (ql - qe), te + qs)
        cp[int(z[0].split("|")[0])].append((tc, st, max(0, xs), min(RL[R][tc.split("#")[1]][tc], xe)))
    n = collections.Counter()
    for i, L in cp.items():
        L.sort(); grp = []
        for u in L:
            if grp and grp[-1][-1][0] == u[0] and grp[-1][-1][1] == u[1] and u[2] < grp[-1][-1][3]: grp[-1].append(u)
            else: grp.append([u])
        for g in grp:
            ch = None
            for tc, st, xs, xe in g:
                q = get(RF[R][tc.split("#")[1]], tc, xs, xe); m = match(sites[i], q if st == "+" else rc(q))
                if m: ch = m; break
            res[(i, R)].append((g[0][0], g[0][2], g[0][1], ch)); n["copies"] += 1; n["exact" if ch else "other"] += 1; n["ambiguous"] += bool(ch and len(ch) > 1)
    log(f"{R}: {len(sites)} sites x 2 contexts mapped; copies {n['copies']}, exact match {n['exact']} (ambiguous {n['ambiguous']}), other {n['other']}")
def call(a, b): return "both" if a and b else "released" if a else "corrected" if b else "neither"
rows_out = []
with open(f"{OUT}.sites.tsv", "w") as o:
    o.write("change_id\tstep\tcontig\tsite\tdifference\trel_start\trel_end\tfin_start\tfin_end\top\tkmers_rel\tkmers_fin\tcall\tcall_same_chr\t"
            + "\t".join(f"{R}_rel\t{R}_fin\t{R}_other\t{R}_rel_same_chr\t{R}_fin_same_chr\t{R}_rel_copies\t{R}_fin_copies" for R in REL) + "\n")
    for i, s_ in enumerate(sites):
        chrom = s_["contig"].split("#")[-1]
        for j, e in enumerate(s_["ev"]):
            cnt, cn = {}, {}
            for R in REL:
                v = {"rel": [], "fin": [], "other": []}
                for tc, xs, st, ch in res[(i, R)]:
                    k = "other" if not ch or len({c[j] for c in ch}) > 1 else ("rel", "fin")[ch[0][j]]; v[k].append(f"{tc}:{xs}{st}")
                cnt[R] = v
            a = any(cnt[R]["rel"] for R in REL); b = any(cnt[R]["fin"] for R in REL)
            sa = any(x.split(":")[0].split("#")[-1] == chrom for R in REL for x in cnt[R]["rel"]); sb = any(x.split(":")[0].split("#")[-1] == chrom for R in REL for x in cnt[R]["fin"])
            t0, t1, q0, q1 = s_["ro"] + e[0], s_["ro"] + e[1], s_["fo"] + e[2], s_["fo"] + e[3]
            row = dict(change=s_["change"], call=call(a, b), call_same=call(sa, sb))
            rows_out.append(row)
            o.write(f"{s_['change']}\t{s_['step']}\t{s_['contig']}\t{s_['site']}\t{j + 1}\t{t0}\t{t1}\t{q0}\t{q1}\t{e[4]}\t{nk(KR, s_['contig'], t0, t1)}\t{nk(KF, s_['contig'], q0, q1)}\t{row['call']}\t{row['call_same']}\t"
                    + "\t".join(f"{len(cnt[R]['rel'])}\t{len(cnt[R]['fin'])}\t{len(cnt[R]['other'])}\t"
                                 f"{sum(1 for x in cnt[R]['rel'] if x.split(':')[0].split('#')[-1] == chrom)}\t{sum(1 for x in cnt[R]['fin'] if x.split(':')[0].split('#')[-1] == chrom)}\t"
                                 f"{','.join(cnt[R]['rel'])[:300] or '-'}\t{','.join(cnt[R]['fin'])[:300] or '-'}" for R in REL) + "\n")
by = collections.defaultdict(collections.Counter)
for x in rows_out: by[x["change"]][x["call"]] += 1; by[x["change"]]["same_" + x["call_same"]] += 1
K = ("corrected", "released", "both", "neither")
with open(f"{OUT}.summary.tsv", "w") as o:
    o.write("change_id\tdifferences\t" + "\t".join(K) + "\t" + "\t".join(f"same_chr_{k}" for k in K) + "\n")
    for ch, c in by.items(): o.write(f"{ch}\t{sum(c[k] for k in K)}\t" + "\t".join(str(c[k]) for k in K) + "\t" + "\t".join(str(c["same_" + k]) for k in K) + "\n")
log(f"differences {len(rows_out)}: " + ", ".join(f"{k} {v}" for k, v in sorted(collections.Counter(x['call'] for x in rows_out).items()))
    + "; same chromosome: " + ", ".join(f"{k} {v}" for k, v in sorted(collections.Counter(x['call_same'] for x in rows_out).items())))
for f in os.listdir(W): os.remove(f"{W}/{f}")
os.rmdir(W); log("end")
