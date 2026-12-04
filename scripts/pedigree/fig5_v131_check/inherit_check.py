#!/usr/bin/env python3
"""Inheritance check of each cluster of differences: what do the relatives carry at the same inherited copy?

usage: inherit_check.py D VERSION CLUSTERS_TSV FLANK WORK OUT_TSV
Relatives (WashU pedigree): PAN010 and PAN011 -> PAN027 (child), PAN028 (grandchild); PAN027 -> PAN010, PAN011 (parents),
PAN028 (child); PAN028 -> PAN027 (mother; the other copy comes from the unsampled father).
Per cluster: old = released [rel_start - FLANK, rel_end + FLANK) of norm_VERSION, new = old with only this cluster replaced.
old is mapped (minimap2 2.31 -c -N 10 -p 0.5) to each relative's released diploid (g1/mmi/VERSION/<rel>.hifi.mmi); records
covering >= 80% of old, best two by matches. The relative's sequence there (extended to the whole window, strand-aware)
is compared to old and to new (edit distance = NM of the minimap2 asm5 record + unaligned bases): rel_has = new / old / neither (equal distances).
Inherited copy (IBD) when the best record's smaller distance <= max(3, 0.0005 x window) and the second best is >= 2x larger
(or absent). Reads of the relative (whole-genome primary records on norm_VERSION, at the cluster position +- 1 kb of the best
record) are aligned to old and to new (map-hifi / map-ont, --secondary=no); a read votes for the higher AS.
out: one row per cluster and relative. Log on stderr.
"""
import collections, glob, os, re, subprocess, sys, time
D, V, CL, F, W, OUT = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), sys.argv[5], sys.argv[6]
S = "/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools"; MM = f"{D}/scripts_tmp/minimap2-2.31/minimap2"; T = os.environ.get("SLURM_CPUS_PER_TASK", "4")
REL = {"PAN010": ["PAN027", "PAN028"], "PAN011": ["PAN027", "PAN028"], "PAN027": ["PAN010", "PAN011", "PAN028"], "PAN028": ["PAN027"]}
def log(m): print(f"[{time.strftime('%Y-%m-%dT%H:%M:%S%z')}] {m}", file=sys.stderr, flush=True)
def run(c): return subprocess.run(c, capture_output=True, text=True, check=True).stdout
def rc(s): return s.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]
def get(fa, c, a, b): return "".join(run([S, "faidx", fa, f"{c}:{a + 1}-{b}"]).split("\n")[1:]).upper()
def ed(x, y):  # edit distance from minimap2 asm5: NM of the best record + bases of either sequence left out of it (octopus has no edlib)
    open(f"{W}/ex.fa", "w").write(f">x\n{x}\n"); open(f"{W}/ey.fa", "w").write(f">y\n{y}\n"); best = None
    for l in run([MM, "-c", "-x", "asm5", "--eqx", "-t", "1", f"{W}/ex.fa", f"{W}/ey.fa"]).splitlines():
        z = l.split("\t"); nm = [int(u[5:]) for u in z[12:] if u.startswith("NM:i:")][0]
        d = nm + max(int(z[1]) - (int(z[3]) - int(z[2])), int(z[6]) - (int(z[8]) - int(z[7])))
        best = d if best is None else min(best, d)
    return best if best is not None else max(len(x), len(y))
def fai(fa): return {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(fa + ".fai")}
rows = [l.rstrip("\n").split("\t") for l in open(CL)]; h = rows[0]; rows = [dict(zip(h, r)) for r in rows[1:] if r[0] == V]
log(f"start {V} on {os.uname()[1]}: {len(rows)} clusters, flank {F}")
os.makedirs(W, exist_ok=False)
C = []
for r in rows:
    ref = f"{D}/norm_{V}/{r['sample']}#{r['haplotype']}.fa.gz"; c = r["contig"]; a, e = int(r["rel_start"]), int(r["rel_end"])
    ws, we = max(0, a - F), min(fai(ref)[c], e + F); old = get(ref, c, ws, we); new = old[:a - ws] + r["cor_seq"] + old[e - ws:]
    C.append(dict(r=r, key=f"{V}|{r['change_id']}|{c}|c{r['cluster']}", old=old, new=new, p0=a - ws, p1=a - ws + len(r["cor_seq"]), ol=len(old)))
with open(OUT, "w") as o:
    o.write("key\tsample\trelative\tmain\trepeat_length_only\tdifferences\twindow_bp\trel_contig\trel_start\trel_end\tstrand\td_old\td_new\tsecond_d\trel_has\tibd\t"
            "hifi_old\thifi_new\thifi_tie\tont_old\tont_new\tont_tie\n")
    for R in ("PAN010", "PAN011", "PAN027", "PAN028"):
        idx = [i for i, k in enumerate(C) if R in REL[k["r"]["sample"]]]
        if not idx: continue
        RF = {h_: f"{D}/norm_{V}/{R}#{h_}.fa.gz" for h_ in ("1", "2")}; RL = {h_: fai(RF[h_]) for h_ in RF}
        BAM = {"hifi": sorted(glob.glob(f"{D}/hifi/bam/SRR*.{R}.{V}.bam")), "ont": sorted(glob.glob(f"{D}/ont_full/SRR*.{R}.{V}.cram"))}
        if not BAM["hifi"] or not BAM["ont"]: sys.exit(f"ERROR no reads for {R} {V}: {BAM}")
        with open(f"{W}/q.fa", "w") as q:
            for i in idx: q.write(f">{i}\n{C[i]['old']}\n")
        hits = collections.defaultdict(list)
        for l in run([MM, "-c", "-N", "10", "-p", "0.5", "-t", T, f"{D}/g1/mmi/{V}/{R}.hifi.mmi", f"{W}/q.fa"]).splitlines():
            x = l.split("\t"); ql, qs, qe = int(x[1]), int(x[2]), int(x[3])
            if qe - qs >= 0.8 * ql: hits[int(x[0])].append((int(x[9]), x[5], int(x[7]), int(x[8]), x[4], qs, qe, ql))
        log(f"{R}: {len(idx)} clusters mapped, {sum(1 for i in idx if hits[i])} with a record covering >= 80%")
        for i in idx:
            k = C[i]; hs = sorted(hits[i], reverse=True)[:2]; res = []
            for m, tc, ts, te, st, qs, qe, ql in hs:
                L = RL[tc.split("#")[1]][tc]
                xs, xe = (ts - qs, te + (ql - qe)) if st == "+" else (ts - (ql - qe), te + qs)
                xs, xe = max(0, xs), min(L, xe); s = get(RF[tc.split("#")[1]], tc, xs, xe); s = s if st == "+" else rc(s)
                res.append((tc, xs, xe, st, ed(k["old"], s), ed(k["new"], s)))
            if not res:
                o.write(f"{k['key']}\t{k['r']['sample']}\t{R}\t{k['r']['main']}\t{k['r']['repeat_length_only']}\t{k['r']['differences']}\t{k['ol']}\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tno_hit\tno" + "\tNA" * 6 + "\n"); continue
            tc, xs, xe, st, do, dn = res[0]; sd = min(res[1][4:6]) if len(res) > 1 else -1; dm = min(do, dn)
            ibd = "yes" if dm <= max(3, 0.0005 * k["ol"]) and (sd < 0 or sd >= 2 * max(dm, 1)) else "no"
            has = "new" if dn < do else "old" if do < dn else "neither"
            cs, ce = (xs + k["p0"], xs + k["p1"]) if st == "+" else (xe - k["p1"], xe - k["p0"])
            open(f"{W}/old.fa", "w").write(f">old\n{k['old']}\n"); open(f"{W}/new.fa", "w").write(f">new\n{k['new']}\n"); cnt = collections.Counter()
            for t in ("hifi", "ont"):
                rd = {}
                for b in BAM[t]:
                    for l in run([S, "view", "-F", "0x904"] + (["-T", f"{D}/cram_refs/norm_{V}.{R}.fa.gz"] if b.endswith(".cram") else []) + [b, f"{tc}:{max(1, cs - 1000)}-{ce + 1000}"]).splitlines():
                        x = l.split("\t")
                        if x[9] != "*": rd.setdefault(x[0], x[9])
                with open(f"{W}/r.fa", "w") as f:
                    for n, s in rd.items(): f.write(f">{n}\n{s}\n")
                asw = {}
                for side in ("old", "new"):
                    for l in run([MM, "-c", "-x", f"map-{t}", "--secondary=no", "-t", T, f"{W}/{side}.fa", f"{W}/r.fa"]).splitlines():
                        x = l.split("\t"); a_ = [int(y[5:]) for y in x[12:] if y.startswith("AS:i:")]
                        if a_: asw[(x[0], side)] = max(asw.get((x[0], side), 0), a_[0])
                for n in rd:
                    ao, an = asw.get((n, "old"), 0), asw.get((n, "new"), 0); cnt[(t, "old" if ao > an else "new" if an > ao else "tie")] += 1
            o.write(f"{k['key']}\t{k['r']['sample']}\t{R}\t{k['r']['main']}\t{k['r']['repeat_length_only']}\t{k['r']['differences']}\t{k['ol']}\t{tc}\t{xs}\t{xe}\t{st}\t{do}\t{dn}\t{sd}\t{has}\t{ibd}\t"
                    + "\t".join(str(cnt[(t, v)]) for t in ("hifi", "ont") for v in ("old", "new", "tie")) + "\n"); o.flush()
            log(f"{k['key']} in {R}: {tc}:{xs}-{xe} {st}, d old {do} new {dn}, second {sd}, has {has}, IBD {ibd}; HiFi old/new/tie {cnt[('hifi', 'old')]}/{cnt[('hifi', 'new')]}/{cnt[('hifi', 'tie')]}, ONT {cnt[('ont', 'old')]}/{cnt[('ont', 'new')]}/{cnt[('ont', 'tie')]}")
for f in os.listdir(W): os.remove(f"{W}/{f}")
os.rmdir(W); log("end")
