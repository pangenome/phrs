#!/usr/bin/env python3
"""Classify mouse meiotic Hi-C contact reads per map (stage_rep) and write aggregated counters.

Reads contact_reads/<map>.tsv.gz (one row per PHR-placed mate) and <map>.wg.tsv (one row per
contact with edit distances).  Reuses the exact satellite-strand and cut-site definitions of
scripts/hic/contact_direction.py satellite:
  - satellite strand of a mate: >=15% of its 11-mers occur on one strand of the 120-bp minor
    satellite unit and >5x as many as on the other strand;
  - cut-site distance: distance from the mate's 5' end, in reading direction, to the next GATC
    in the extended end sequence; sum over the two mates;
  - telomere direction: away(x) = (strand == '+') == end ends with 'p'.
Outputs one JSON file per map with counters for exact reproduction and subsets.

usage: classify_mouse_map.py MAP OUT.json [--limit N] [--root DIR]
"""
import argparse, collections, csv, gzip, json, os, re, sys, time
import bisect

UNIT = ("GGAAAATGATAAAAACCACACTGTAGAACATATTAGATGAGTGAGTTACACTGAAAAACACATTCGTTGGAAACGGGATTTGT"
        "AGAACAGTGTATATCAATGAGTTACAATGAGAAACAT")
SITE = "GATC"
CONF_LEVELS = ("all", "one chromosome explains it", "certain", "certain, 9 extra edits", "own edits > 10")
PAIR_KIND = lambda a, b: "".join(sorted((a[-1], b[-1])))

def load_domains_fasta(fa):
    S = {}; name = None; buf = []
    with gzip.open(fa, "rt") as f:
        for l in f:
            if l.startswith(">"):
                if name: S[name] = "".join(buf).upper()
                name, buf = l[1:].split()[0], []
            else:
                buf.append(l.strip())
    S[name] = "".join(buf).upper()
    P = collections.defaultdict(list)
    for h, s in S.items():
        c, r = h.rsplit(":", 1)
        a = int(r.split("-")[0]) - 1
        P[c].append((a, a + len(s), [a + m.start() for m in re.finditer(f"(?={SITE})", s)]))
    return P

def load_sat_mask_bins(sat_bed, chrom_sizes, bin_size=20000):
    """Return {chrom: set(bin_start) of bins with >=50%, >=25%, >=90% satellite}."""
    iv = collections.defaultdict(list)
    for l in open(sat_bed):
        c = l.split(); iv[c[0]].append((int(c[1]), int(c[2])))
    out = {}
    for cc, size in chrom_sizes.items():
        nb = (size + bin_size - 1) // bin_size
        cov = [0] * nb
        for s, e in iv.get(cc, ()):
            b0 = s // bin_size; b1 = min(nb - 1, (e - 1) // bin_size)
            for b in range(b0, b1 + 1):
                bs, be = b * bin_size, min(size, (b + 1) * bin_size)
                cov[b] += max(0, min(e, be) - max(s, bs))
        frac = [x / bin_size for x in cov]
        out[cc] = (frac, {f: {b for b, v in enumerate(frac) if v >= f} for f in (0.25, 0.50, 0.90)})
    return out

def load_chrom_sizes(path):
    d = {}
    for l in open(path):
        c, n = l.split()[:2]; d[c] = int(n)
    return d

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("map")
    ap.add_argument("out")
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--root", default="/moosefs/guarracino/HPRCv2/PHR_III/simhic_final33")
    ap.add_argument("--satmask", default="/moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T/satmask")
    a = ap.parse_args()
    t0 = time.time()
    C = f"{a.root}/realdist/contact_reads"
    P = load_domains_fasta(f"{a.root}/mouse_null.ext.fa.gz")
    chrom_sizes = load_chrom_sizes("/moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T/b6remap/index_b6xym/chrom.sizes")
    satbins = load_sat_mask_bins(f"{a.satmask}/mask/sat.chrom.bed", chrom_sizes)
    # satellite 11-mer lookup
    tr = str.maketrans("ACGTN", "TGCAN"); rc = lambda s: s.translate(tr)[::-1]
    fu = UNIT * 2; bu = rc(UNIT) * 2
    F = {fu[i:i + 11] for i in range(len(fu))}
    B = {bu[i:i + 11] for i in range(len(bu))}
    assert not F & B
    look = {k: 1 for k in F}; look.update({k: 2 for k in B})
    def sat_strand(seq, strand):
        s = seq.upper(); n = len(s) - 10; f = b = 0
        if n <= 0: return "."
        get = look.get
        for i in range(n):
            v = get(s[i:i + 11], 0)
            if v == 1: f += 1
            elif v == 2: b += 1
        v = "+" if f >= .15 * n and f > 5 * b else "-" if b >= .15 * n and b > 5 * f else "."
        if strand == "+" or v == ".": return v
        return "-+"["-+".index(v) - 1]
    def site_at(c, s, e, st):
        for lo, hi, q in P[c]:
            if lo <= s < hi:
                i = bisect.bisect_left(q, s) if st == "+" else bisect.bisect_right(q, e) - 1
                return 10 ** 6 if not 0 <= i < len(q) else abs(q[i] - (s if st == "+" else e))
        raise SystemExit(f"no end holds {c}:{s}-{e}")
    # edit/extra table
    K = {}
    with open(f"{C}/{a.map}.wg.tsv") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            own = max(int(r["edits_a"]), int(r["edits_b"])); extra = int(r["extra_edits"])
            lvl = ("own edits > 10" if own > 10 and extra >= 3 else
                   "one chromosome explains it" if extra < 3 else "certain")
            # keep base certainty too: level() maps 9+ back to certain; mimic reference
            K[r["read"]] = (lvl, extra >= 9, own, extra, int(r["mapq_a"]), int(r["mapq_b"]),
                            r["end_a"], r["end_b"], int(r["length_a"]), int(r["length_b"]),
                            int(r["edits_a"]), int(r["edits_b"]))
    msg = (f"map {a.map}: {len(K)} contacts in wg table; domains {len(P)} chroms; "
           f"sat bins built {time.time() - t0:.1f}s")
    print(msg, file=sys.stderr, flush=True)

    # counters
    summ = collections.defaultdict(lambda: collections.Counter())          # (map, level) -> exact cols
    kind_c = collections.defaultdict(lambda: collections.Counter())        # (stage, kind, level) -> counts + same_dir
    mapq_c = collections.defaultdict(lambda: collections.Counter())        # (stage, kind, mapq_min) -> counts
    arm_c = collections.defaultdict(lambda: collections.Counter())         # (stage, arm_pair, subset) -> counts
    phr_c = collections.defaultdict(lambda: collections.Counter())         # (stage, end_pair, subset) -> counts
    kind_sub = collections.defaultdict(lambda: collections.Counter())      # (stage, kind, subset) -> counts
    hist = collections.defaultdict(lambda: collections.Counter())          # (stage, level, kind, bothsat) -> cutdist bin counts

    edges = [0, 1, 10, 50, 100, 200, 500, 1000, 2000, 5000, 10000, 100000, 1000000, 10000000]
    def binidx(x):
        for i in range(len(edges) - 1):
            if x < edges[i + 1]: return i
        return len(edges) - 1

    last = {}; n = 0
    with gzip.open(f"{C}/{a.map}.tsv.gz", "rt") as f:
        rd = csv.DictReader(f, delimiter="\t")
        for x in rd:
            if a.limit and n >= a.limit: break
            if x["region"] != "PHR": continue
            r = x["read"]
            s, e, st = int(x["start"]), int(x["stop"]), x["strand"]
            v = (site_at(x["chrom"], s, e, st), sat_strand(x["sequence"], st),
                 (st == "+") == x["end"].endswith("p"), x["end"], x["chrom"], s, e, st)
            if r not in last:
                last[r] = v; continue
            w = last.pop(r); n += 1
            if r not in K: raise SystemExit(f"read {r} not in wg table")
            lvl, nine, own, extra, mq_a, mq_b, wa, wb, la, lb, ea, eb = K[r]
            # order canonical for pair: use end names sorted
            both_sat = "." not in (v[1], w[1])
            same_sat = both_sat and v[1] == w[1]
            same_dir = v[2] == w[2]
            near = v[0] + w[0] <= 1000
            near500 = v[0] + w[0] <= 500
            near2000 = v[0] + w[0] <= 2000
            kind = PAIR_KIND(v[3], w[3])
            e1, e2 = sorted((v[3], w[3])); apair = f"{e1}--{e2}"; epair = apair
            # bin mask flags
            b_a = v[5] // 20000; b_b = w[5] // 20000
            fracs = satbins[v[4]]; fracs_b = satbins[w[4]]; keeps = {}
            for fr in (0.25, 0.50, 0.90):
                keeps[fr] = (b_a not in fracs[1][fr]) and (b_b not in fracs_b[1][fr])
            keep50 = keeps[0.50]; keep25 = keeps[0.25]; keep90 = keeps[0.90]
            subsets = {
                "all": True,
                "certain": lvl == "certain",
                "strict": lvl == "certain" and nine,
                "onechrom": lvl == "one chromosome explains it",
                "ownbad": lvl == "own edits > 10",
                "bin50keep": keep50, "bin50drop": not keep50,
                "bin25keep": keep25, "bin90keep": keep90,
                "bin50keep_certain": keep50 and lvl == "certain",
                "bin50keep_notsat": keep50 and not both_sat,
            }
            # exact summary (level incl strict pseudo-row handled separately)
            for L in (("all", lvl) + (("certain, 9 extra edits",) if lvl == "certain" and nine else ())):
                c = summ[(a.map, L)]
                c["contacts"] += 1; c["both_on_the_satellite"] += both_sat
                c["same_strand_of_the_satellite"] += same_sat
                c["within_1_kb_of_cut_sites"] += near
                c["within_1_kb,_not_both_on_the_satellite"] += near and not both_sat
                c["same_direction,_within_1_kb,_not_both_on_the_satellite"] += near and not both_sat and same_dir
                c["both_sat_same_dir"] += both_sat and same_dir
                c["both_sat_same_dir_same_sat"] += both_sat and same_dir and same_sat
                c["both_sat_same_dir_not_same_sat"] += both_sat and same_dir and not same_sat
                c["same_direction_telomere"] += same_dir
                c["same_direction_both_sat"] += both_sat and same_dir
                c["same_direction_not_both_sat"] += (not both_sat) and same_dir
                c["within_500"] += near500; c["within_2_kb"] += near2000
            c = kind_c[(a.map.split("_")[0], kind, lvl)]
            c["contacts"] += 1; c["same_dir"] += same_dir; c["both_sat"] += both_sat
            c["same_dir_both_sat"] += both_sat and same_dir; c["same_dir_not_both_sat"] += (not both_sat) and same_dir
            c["same_sat"] += same_sat; c["near1k"] += near
            c["near1k_not_both"] += near and not both_sat
            c["same_dir_near1k_not_both"] += near and not both_sat and same_dir
            qmin = min(mq_a, mq_b)
            for m in (1, 10, 30):
                if qmin >= m:
                    cm = mapq_c[(a.map.split("_")[0], kind, m)]
                    cm["contacts"] += 1; cm["same_dir"] += same_dir
                    cm["both_sat"] += both_sat; cm["same_sat"] += same_sat
            for sub, ok in subsets.items():
                if not ok: continue
                ca = arm_c[(a.map.split("_")[0], apair, sub)]
                ca["contacts"] += 1; ca["same_dir"] += same_dir
                ca["both_sat"] += both_sat; ca["same_sat"] += same_sat
                ca["same_dir_both_sat"] += both_sat and same_dir; ca["same_dir_not_both_sat"] += (not both_sat) and same_dir
                ca["near1k"] += near; ca["near1k_not_both"] += near and not both_sat
                ca["same_dir_near1k_not_both"] += near and not both_sat and same_dir
                cp = phr_c[(a.map.split("_")[0], epair, sub)]
                cp["contacts"] += 1; cp["same_dir"] += same_dir
                cp["both_sat"] += both_sat; cp["same_sat"] += same_sat
                cp["same_dir_both_sat"] += both_sat and same_dir; cp["same_dir_not_both_sat"] += (not both_sat) and same_dir
                cp["near1k"] += near; cp["near1k_not_both"] += near and not both_sat
                cs = kind_sub[(a.map.split("_")[0], kind, sub)]
                cs["contacts"] += 1; cs["same_dir"] += same_dir
                cs["both_sat"] += both_sat; cs["same_sat"] += same_sat
                cs["same_dir_both_sat"] += both_sat and same_dir; cs["same_dir_not_both_sat"] += (not both_sat) and same_dir
                cs["near1k"] += near; cs["near1k_not_both"] += near and not both_sat
                cs["same_dir_near1k_not_both"] += near and not both_sat and same_dir
            hl = "certain, 9 extra edits" if (lvl == "certain" and nine) else lvl
            hist[("all", hl, kind, int(both_sat))][binidx(v[0] + w[0])] += 1
            if n % 200000 == 0:
                print(f"  {a.map}: {n} contacts {time.time() - t0:.1f}s", file=sys.stderr, flush=True)
    if n != len(K):
        print(f"WARN {a.map}: n {n} != K {len(K)}", file=sys.stderr)
    out = {
        "map": a.map, "n_contacts": n, "n_wg": len(K),
        "summary": {f"{m}\t{L}": dict(c) for (m, L), c in summ.items()},
        "kind": {f"{st}\t{k}\t{L}": dict(c) for (st, k, L), c in kind_c.items()},
        "mapq": {f"{st}\t{k}\t{mq}": dict(c) for (st, k, mq), c in mapq_c.items()},
        "arm": {f"{st}\t{ap}\t{sub}": dict(c) for (st, ap, sub), c in arm_c.items()},
        "phr": {f"{st}\t{ep}\t{sub}": dict(c) for (st, ep, sub), c in phr_c.items()},
        "kind_sub": {f"{st}\t{k}\t{sub}": dict(c) for (st, k, sub), c in kind_sub.items()},
        "hist": {f"{L}\t{lvl}\t{kind}\t{both}\t{i}": cnt for (L, lvl, kind, both), cc in hist.items() for i, cnt in cc.items()},
        "stage": a.map.split("_")[0], "rep": int(a.map.split("_rep")[1]) if "_rep" in a.map else 0,
        "edges": edges,
    }
    with open(a.out, "w") as o:
        json.dump(out, o)
    print(f"done {a.map}: {n} contacts {time.time() - t0:.1f}s -> {a.out}", file=sys.stderr, flush=True)

if __name__ == "__main__":
    main()
