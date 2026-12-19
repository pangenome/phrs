#!/usr/bin/env python3
"""Tables for the two TUBB8 conversion cases from the all-flank minimap2 alignments (proof_tubb8_align.sbatch).
Target = a segment of the maternal HG03239 10p window (A_long contig 40,000-70,000, A_tract 52,300-52,800) or of the maternal HG01884 18p
window (B_long contig 4,866-70,000), query = each of the 18,794 final flanks, PAF with cs tags. A base of a flank at a target position
is read from the cs string (strand-independent, target orientation). Contig positions are 1-based.
  donor     HG03239 tract (9 sites, contig 52,472-52,655): per flank the best record covering the 9 sites, per arm the haplotypes that carry the tract allele
  junction  HG01884 18p: per 2 kb bin and arm the fewest differences to the maternal 18p, and the 10p-type or 18p-type call of every 10p vs 18p diagnostic site
usage: proof_tubb8_tables.py donor A_long.paf.gz A_tract.paf.gz keep18794.txt REF_A_long.fa OUTDIR
       proof_tubb8_tables.py junction B_long.paf.gz keep18794.txt REF_B_long.fa OUTDIR"""
import collections, gzip, lzma, re, statistics as st, sys, time
import numpy as np

log = lambda *a: print(time.strftime("%F %T"), *a, file=sys.stderr, flush=True)
CS = re.compile(r":(\d+)|\*([a-z])([a-z])|\+([a-z]+)|-([a-z]+)")
ARM = re.compile(r"_chr([0-9XY]+)_([pq])arm$")
arm_of = lambda n: (lambda m: m.group(1) + m.group(2))(ARM.search(n))
hap_of = lambda n: "#".join(n.split("#")[:2])
# the 9 tract sites (contig positions on the maternal HG03239 10p) and the alleles of the paternal 10p, paternal 18p, maternal 18p (hg03239_10p_sites.tsv)
TRACT = [52472, 52490, 52499, 52506, 52511, 52514, 52528, 52531, 52655]
SELF_A, SELF_B = "HG03239#2#CM088765.1:12821-512820_chr10_parm", "HG01884#2#CM086429.1:4866-504865_chr18_parm"


def read_fa(p):
    n, s = None, []
    for l in open(p):
        if l[0] == ">": n = l[1:].split()[0]; s = []
        else: s.append(l.strip())
    return n, "".join(s).upper()


def records(paf, tstart1, span=None):
    """yield dict per PAF record: flank, strand, ts/te (1-based contig, [ts, te]), nmatch, blen, AS, tp, events [(kind, contig_pos, a, b)]
    span = (a, b): only records that cover contig positions a..b"""
    for l in gzip.open(paf, "rt"):
        f = l.rstrip("\n").split("\t")
        if span and not (int(f[7]) + tstart1 <= span[0] and int(f[8]) + tstart1 - 1 >= span[1]): continue
        tag = {x[:2]: x[5:] for x in f[12:]}
        pos = int(f[7]) + tstart1; ev = []
        for m in CS.finditer(tag["cs"]):
            if m.group(1): pos += int(m.group(1))
            elif m.group(2): ev.append(("X", pos, m.group(2).upper(), m.group(3).upper())); pos += 1
            elif m.group(4): ev.append(("I", pos, "", m.group(4).upper()))
            else: d = m.group(5).upper(); ev.append(("D", pos, d, "")); pos += len(d)
        yield dict(flank=f[0], strand=f[4], ts=int(f[7]) + tstart1, te=int(f[8]) + tstart1 - 1, nmatch=int(f[9]), blen=int(f[10]), AS=int(tag["AS"]), tp=tag["tp"], ev=ev)


def ndiff(r, a, b):
    """mismatches, deleted target bases and insertion events of the record inside contig positions a..b"""
    n = 0
    for k, p, x, y in r["ev"]:
        if k == "X" and a <= p <= b: n += 1
        elif k == "D": n += max(0, min(p + len(x) - 1, b) - max(p, a) + 1)
        elif k == "I" and a <= p <= b: n += 1
    return n


def base_at(r, p, ref, tstart1):
    if not (r["ts"] <= p <= r["te"]): return "."
    for k, q, x, y in r["ev"]:
        if k == "X" and q == p: return y
        if k == "D" and q <= p < q + len(x): return "-"
    return ref[p - tstart1]


def exact_run(r, p0, p1):
    """length of the gap-free exact stretch of the record that contains p0..p1 (0 when the record has a difference inside p0..p1)"""
    if not (r["ts"] <= p0 and p1 <= r["te"]) or ndiff(r, p0, p1): return 0
    lo, hi = r["ts"], r["te"]
    for k, p, x, y in r["ev"]:
        if k == "I" and p0 < p <= p1 + 1: return 0
        if k in "XD":
            e = p + (1 if k == "X" else len(x)) - 1
            if e < p0: lo = max(lo, e + 1)
            elif p > p1: hi = min(hi, p - 1)
        elif k == "I":
            if p <= p0: lo = max(lo, p)
            else: hi = min(hi, p - 1)
    return hi - lo + 1


def donor(a_long, a_tract, keep, ref, out):
    name, seq = read_fa(ref); t0 = int(name.rsplit(":", 1)[1].split("-")[0])
    mat10 = [seq[p - t0] for p in TRACT]; log(f"mat10p tract alleles {''.join(mat10)} from {ref}")
    pat10 = dict(zip(TRACT, "CGAGATTTG")); pat18 = dict(zip(TRACT, "TAGCGCACA")); mat18 = dict(zip(TRACT, "CAGGATACA"))
    flanks = [l.strip() for l in open(keep)]; scanned = collections.Counter(arm_of(n) for n in flanks)
    rows, best = [], {}
    for r in records(a_long, t0, (TRACT[0], TRACT[-1])):  # must span all 9 sites
        if r["flank"] not in best or r["AS"] > best[r["flank"]]["AS"]: best[r["flank"]] = r
    log(f"{len(best)} flanks have a record spanning all 9 tract sites in {a_long}")
    for f, r in best.items():
        h = "".join(base_at(r, p, seq, t0) for p in TRACT)
        rows.append(dict(flank=f, arm=arm_of(f), hap=hap_of(f), strand=r["strand"], ts=r["ts"], te=r["te"], ident=round(r["nmatch"] / r["blen"], 4), tp=r["tp"], hap9=h,
                         n_tract=sum(a == b for a, b in zip(h, mat10)), n_first8=sum(a == b for a, b in zip(h[:8], mat10[:8])), n_first6=sum(a == b for a, b in zip(h[:6], mat10[:6])), n_pat10p=sum(a == pat10[p] for a, p in zip(h, TRACT)), n_gap=h.count("-"),
                         diff_tract=ndiff(r, 52472, 52655), diff_left=ndiff(r, 52000, 52471), diff_right=ndiff(r, 52656, 53127), exact_run=exact_run(r, 52472, 52655), self=int(f == SELF_A)))
    cols = list(rows[0]);
    with lzma.open(f"{out}/tubb8_hg03239_tract_copies.tsv.xz", "wt", preset=9 | lzma.PRESET_EXTREME) as fh:
        fh.write("\t".join(cols) + "\n")
        for x in sorted(rows, key=lambda x: (x["arm"], x["flank"])): fh.write("\t".join(str(x[c]) for c in cols) + "\n")
    # arm summary (the self flank is left out of its own arm)
    R = [x for x in rows if not x["self"]]; arms = sorted({x["arm"] for x in R}, key=lambda a: (-sum(x["arm"] == a for x in R), a))
    hdr = ["arm", "flanks_scanned", "flanks_with_copy_over_all_9_sites", "carry_9_of_9_tract_alleles", "carry_8", "carry_7", "carry_6_or_fewer", "carry_9_of_9_pat10p_alleles", "carry_sites_1_to_8", "carry_sites_1_to_6",
           "haps_with_9_of_9", "median_diff_tract", "median_diff_left_472bp", "median_diff_right_472bp", "median_exact_run_of_9_of_9", "max_exact_run", "median_ident_9_of_9"]
    lines = []
    for a in arms:
        X = [x for x in R if x["arm"] == a]; N = [x for x in X if x["n_tract"] == 9]
        med = lambda L, k: st.median(x[k] for x in L) if L else "NA"
        lines.append([a, scanned[a] - (a == "10p"), len(X), len(N), sum(x["n_tract"] == 8 for x in X), sum(x["n_tract"] == 7 for x in X), sum(x["n_tract"] <= 6 for x in X), sum(x["n_pat10p"] == 9 for x in X),
                      sum(x["n_first8"] == 8 for x in X), sum(x["n_first6"] == 6 for x in X), len({x["hap"] for x in N}), med(N, "diff_tract"), med(N, "diff_left"), med(N, "diff_right"), med(N, "exact_run"), max([x["exact_run"] for x in N], default="NA"), med(N, "ident")])
    with open(f"{out}/tubb8_hg03239_tract_arm_summary.tsv", "w") as fh:
        fh.write("\t".join(hdr) + "\n" + "".join("\t".join(map(str, l)) + "\n" for l in lines))
    # the 9-site haplotypes by arm
    c = collections.Counter((x["arm"], x["hap9"]) for x in R)
    with open(f"{out}/tubb8_hg03239_tract_haplotypes.tsv", "w") as fh:
        fh.write(f"# sites {' '.join(map(str, TRACT))}; maternal 10p of HG03239 {''.join(mat10)}, paternal 10p {''.join(pat10[p] for p in TRACT)}, paternal 18p {''.join(pat18[p] for p in TRACT)}, maternal 18p {''.join(mat18[p] for p in TRACT)}\narm\thap9\tflanks\n")
        for (a, h), n in sorted(c.items(), key=lambda kv: (kv[0][0], -kv[1])): fh.write(f"{a}\t{h}\t{n}\n")
    # per site and arm: flanks covering the site (A_tract records, all flanks) and carrying the tract allele
    cov, car, oth = collections.defaultdict(int), collections.defaultdict(int), collections.defaultdict(collections.Counter)
    bf = {}
    for r in records(a_tract, 52300):
        if r["flank"] not in bf or r["AS"] > bf[r["flank"]]["AS"]: bf[r["flank"]] = r
    for f, r in bf.items():
        if f == SELF_A: continue
        for p, m in zip(TRACT, mat10):
            b = base_at(r, p, seq, t0)
            if b == ".": continue
            cov[(arm_of(f), p)] += 1; car[(arm_of(f), p)] += b == m; oth[(arm_of(f), p)][b] += 1
    with open(f"{out}/tubb8_hg03239_tract_sites.tsv", "w") as fh:
        fh.write("arm\tcontig_pos\ttract_allele\tpaternal10p_allele\tflanks_covering\tflanks_with_tract_allele\tfraction\tallele_counts\n")
        for a in sorted({k[0] for k in cov}):
            for p, m in zip(TRACT, mat10):
                n = cov[(a, p)]
                if n: fh.write(f"{a}\t{p}\t{m}\t{pat10[p]}\t{n}\t{car[(a, p)]}\t{car[(a, p)] / n:.3f}\t{','.join(f'{k}:{v}' for k, v in sorted(oth[(a, p)].items()))}\n")
    log(f"wrote donor tables in {out}")


def junction(b_long, keep, ref, out, binsize=2000):
    name, seq = read_fa(ref); t0 = int(name.rsplit(":", 1)[1].split("-")[0]); L = len(seq); nb = (L + binsize - 1) // binsize
    log(f"target {name} {L} bp, {nb} bins of {binsize}")
    ok = collections.defaultdict(dict)  # bin -> flank -> (diffs, overlap, record)
    n = 0
    for r in records(b_long, t0):
        n += 1; a_, b_ = r["ts"], r["te"]
        for b in range((a_ - t0) // binsize, (b_ - t0) // binsize + 1):
            lo, hi = t0 + b * binsize, min(t0 + (b + 1) * binsize - 1, t0 + L - 1); ov = min(b_, hi) - max(a_, lo) + 1
            if ov < 0.9 * (hi - lo + 1): continue
            d = ndiff(r, max(a_, lo), min(b_, hi)); cur = ok[b].get(r["flank"])
            if cur is None or (d, -ov) < (cur[0], -cur[1]): ok[b][r["flank"]] = (d, ov, r)
    log(f"{n} records in {b_long}")
    arms_s = lambda a: a
    with open(f"{out}/tubb8_hg01884_18p_bins.tsv", "w") as fh:
        fh.write("bin_start\tbin_end\tarm\tflanks_covering\tmin_diffs\tmedian_diffs\tflanks_with_min\n")
        summ = []
        for b in range(nb):
            lo, hi = t0 + b * binsize, min(t0 + (b + 1) * binsize - 1, t0 + L - 1); per = collections.defaultdict(list)
            for f, (d, ov, r) in ok[b].items():
                if f != SELF_B: per[arm_of(f)].append(d)
            best = {a: min(v) for a, v in per.items()}
            for a in sorted(per, key=lambda a: best[a]): fh.write(f"{lo}\t{hi}\t{a}\t{len(per[a])}\t{best[a]}\t{st.median(per[a])}\t{sum(x == best[a] for x in per[a])}\n")
            summ.append((lo, hi, best))
    with open(f"{out}/tubb8_hg01884_18p_bin_nearest.tsv", "w") as fh:
        fh.write("bin_start\tbin_end\tmin_diffs_10p\tmin_diffs_18p\tmin_diffs_best_other_arm\tbest_other_arm\tnearest_arms\tcall\n")
        for lo, hi, best in summ:
            o = {a: v for a, v in best.items() if a not in ("10p", "18p")}; bo = min(o, key=o.get) if o else "NA"; m = min(best.values()) if best else None
            nearest = ",".join(sorted(a for a, v in best.items() if v == m)); d10, d18 = best.get("10p"), best.get("18p")
            call = "NA" if d10 is None or d18 is None else "10p-type" if d10 < d18 else "18p-type" if d18 < d10 else "tie"
            fh.write(f"{lo}\t{hi}\t{d10}\t{d18}\t{o[bo] if o else 'NA'}\t{bo}\t{nearest}\t{call}\n")
    # allele matrix: every flank at every target position, taken from its best record in the 2 kb bin of the position
    flanks = sorted({f for b in ok for f in ok[b]}); fi = {f: i for i, f in enumerate(flanks)}
    code = {c: i for i, c in enumerate("ACGT-")}; M = np.full((len(flanks), L), 255, dtype=np.uint8)
    for b in range(nb):
        for f, (d, ov, r) in ok[b].items():
            lo, hi = max(r["ts"], t0 + b * binsize), min(r["te"], t0 + (b + 1) * binsize - 1)
            row = np.array([code.get(c, 255) for c in seq[lo - t0:hi - t0 + 1]], dtype=np.uint8)
            for k, p, x, y in r["ev"]:
                if k == "X" and lo <= p <= hi: row[p - lo] = code.get(y, 255)
                elif k == "D":
                    for q in range(max(p, lo), min(p + len(x) - 1, hi) + 1): row[q - lo] = 4
            M[fi[f], lo - t0:hi - t0 + 1] = row
    armv = np.array([arm_of(f) for f in flanks]); selfi = fi.get(SELF_B); ref_row = M[selfi] if selfi is not None else None
    log(f"allele matrix {M.shape}, self flank row {selfi}")
    wide = (M < 255).sum(1) >= 10000  # flanks with >= 10 kb of the target aligned
    sites, other_arms = [], [a for a, c in collections.Counter(armv[wide]).most_common() if a not in ("10p", "18p")][:8]
    log(f"flanks with >= 10 kb aligned per arm: {dict(collections.Counter(armv[wide]).most_common())}")
    for j in range(L):
        col = M[:, j]; res = {}
        for a in ["10p", "18p"]:
            v = col[(armv == a) & (np.arange(len(flanks)) != selfi) & (col < 4)]
            if len(v) < 20: break
            cnt = np.bincount(v, minlength=4); res[a] = (int(cnt.argmax()), cnt.max() / len(v), len(v))
        else:
            if res["10p"][0] != res["18p"][0] and res["10p"][1] >= 0.9 and res["18p"][1] >= 0.9:
                cj = int(ref_row[j]) if ref_row is not None else 255; fr = []
                for a in other_arms:
                    v = col[(armv == a) & (col < 4)]; fr.append(f"{(v == res['10p'][0]).sum()}/{len(v)}")
                sites.append((t0 + j, "ACGT"[res["10p"][0]], f"{res['10p'][1]:.3f}", "ACGT"[res["18p"][0]], f"{res['18p'][1]:.3f}", "ACGT-"[cj] if cj < 5 else "NA",
                              "10p-type" if cj == res["10p"][0] else "18p-type" if cj == res["18p"][0] else "other" if cj < 255 else "NA", *fr))
    with open(f"{out}/tubb8_hg01884_18p_diagnostic_sites.tsv", "w") as fh:
        fh.write("contig_pos\tallele_10p\tfreq_10p\tallele_18p\tfreq_18p\tmaternal_18p_HG01884\tcall\t" + "\t".join(f"{a}_with_10p_allele" for a in other_arms) + "\n")
        for s in sites: fh.write("\t".join(map(str, s)) + "\n")
    log(f"{len(sites)} diagnostic sites; wrote {out}/tubb8_hg01884_18p_*.tsv")


if __name__ == "__main__":
    if sys.argv[1] == "donor": donor(*sys.argv[2:7])
    elif sys.argv[1] == "junction": junction(*sys.argv[2:6])
    else: sys.exit(__doc__)
