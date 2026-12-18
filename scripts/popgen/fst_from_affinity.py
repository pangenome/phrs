#!/usr/bin/env python3
"""Superpopulation enrichment of cross-arm affinity and Hudson F_ST (Module 3 of analyze-within-arm-heterogeneity.R at arm
level, then compute_fst_superpop.py), from cross_arm_affinity.py output.
Per (community, arm): sequences on the arm (at least 5), cross = affinity > 1.0, self = the rest (at least 2 of each),
superpopulation of each sequence from LABELS (CHM13 = EUR as in the R script), 2 x 5 Fisher test with simulated p
(R fisher.test, B = 10,000, set.seed(SEED)), BH over all arms. Blocks with BH < 0.05 enter F_ST per superpopulation pair, by
two estimators on the cross-arm frequency p of each superpopulation (n sequences): Hudson (Bhatia 2013 eq. 10, the reported
one), ((p1-p2)^2 - p1(1-p1)/(n1-1) - p2(1-p2)/(n2-1)) / (p1(1-p2) + p2(1-p1)), and uncorrected (no sample-size correction),
(Ht - Hs)/Ht. Per pair, each estimator is the ratio of the sums of numerators and denominators over the blocks (ratio of
averages, Bhatia 2013, as the genome-wide baseline of genomewide_fst_hprcv2.py), with a delete-one-block jackknife: standard
error from the pseudo-values, 95% interval estimate +- t(0.975, blocks - 1) x SE; comparison with
the published genome-wide values (matched_fst_d_m6.PUBLISHED_FST_1000G_HGDP). Per block: mean AFR-vs-non-African F_ST and
mean arm-level Jaccard distance between the block arm and the other arms of its community (ARM_DIST), and their Pearson r.
SAMPLE=DROP removes that sample's sequences from every count (the affinity of the other sequences is unchanged).
usage: fst_from_affinity.py AFFINITY_TSV LABELS_TSV ARM_DIST_TSV SEED OUT_PREFIX [SAMPLE=SUPERPOP|DROP ...]"""
import collections, csv, itertools, math, re, statistics as st, subprocess, sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from matched_fst_d_m6 import PUBLISHED_FST_1000G_HGDP
from scipy.stats import t as student_t

aff, labels, armdist, seed, out = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), sys.argv[5]
log = lambda *m: print(time.strftime("%Y-%m-%d %H:%M:%S %Z"), *m, file=sys.stderr, flush=True)
log(f"inputs: affinity {aff}, labels {labels}, arm distances {armdist}, seed {seed}, out {out}")
SP = ["AFR", "AMR", "EAS", "EUR", "SAS"]
lab = {r["sample"]: r["superpopulation"] for r in csv.DictReader(open(labels), delimiter="\t")}
lab["CHM13"] = "EUR"
for o in sys.argv[6:]:
    s, p = o.split("="); log(f"label override {s}: {lab.get(s)} -> {p}"); lab[s] = p
rows = list(csv.DictReader(open(aff), delimiter="\t"))
miss = sorted({r["sample"] for r in rows} - set(lab))
if miss: sys.exit(f"FATAL samples without a superpopulation: {miss}")
drop = {s for s, p in lab.items() if p == "DROP"}
if drop:
    if drop - {r["sample"] for r in rows}: sys.exit(f"FATAL DROP samples not in the affinity table: {sorted(drop - {r['sample'] for r in rows})}")
    n0 = len(rows); rows = [r for r in rows if r["sample"] not in drop]
    log(f"dropped {n0 - len(rows)} sequences of {len(drop)} samples ({', '.join(sorted(drop))}): {len(rows)} sequences, {len({r['sample'] for r in rows})} samples left")
blk = collections.defaultdict(lambda: {"cross": collections.Counter(), "self": collections.Counter(), "n": 0})
for r in rows:
    b = blk[(r["community"], r["own_arm"])]; b["n"] += 1; b["cross" if r["cross"] == "1" else "self"][lab[r["sample"]]] += 1
log(f"{len(rows)} sequences, {sum(r['cross'] == '1' for r in rows)} cross-arm, {len(blk)} community/arm blocks")
tested = []
for (c, a), b in sorted(blk.items()):
    nc, ns = sum(b["cross"].values()), sum(b["self"].values())
    if b["n"] < 5 or nc < 2 or ns < 2: log(f"  not tested {c} {a}: n {b['n']}, cross {nc}, self {ns}"); continue
    tested.append((c, a, b))
tab = Path(out + ".contingency.tsv")
with open(tab, "w") as f:
    f.write("block\trow\t" + "\t".join(SP) + "\n")
    for c, a, b in tested:
        for k in ("cross", "self"): f.write(f"{c}|{a}\t{k}\t" + "\t".join(str(b[k][s]) for s in SP) + "\n")
R = f"""set.seed({seed}); d <- read.delim("{tab}", check.names = FALSE); out <- NULL
for (k in unique(d$block)) {{ m <- as.matrix(d[d$block == k, 3:7]); m <- m[, colSums(m) > 0, drop = FALSE]
  p <- if (ncol(m) < 2) NA else fisher.test(m, simulate.p.value = TRUE, B = 10000)$p.value
  out <- rbind(out, data.frame(block = k, fisher_p = p)) }}
out$p_adjusted <- p.adjust(out$fisher_p, method = "BH"); write.table(out, "{out}.fisher.tsv", sep = "\\t", quote = FALSE, row.names = FALSE)
cat(R.version.string, "\\n")"""
log(subprocess.run(["Rscript", "-e", R], check=True, capture_output=True, text=True).stdout.strip())
fp = {r["block"]: r for r in csv.DictReader(open(out + ".fisher.tsv"), delimiter="\t")}
with open(out + ".enrichment.tsv", "w") as f:
    f.write("community\tarm\tn_cross\tn_self\tcross_superpop_dist\tself_superpop_dist\tfisher_p\tp_adjusted\n")
    for c, a, b in tested:
        r = fp[f"{c}|{a}"]; d = lambda k: "; ".join(f"{s}={b[k][s]}" for s in SP)
        f.write(f"{c}\t{a}\t{sum(b['cross'].values())}\t{sum(b['self'].values())}\t{d('cross')}\t{d('self')}\t{r['fisher_p']}\t{r['p_adjusted']}\n")
sig = [(c, a, b) for c, a, b in tested if float(fp[f"{c}|{a}"]["p_adjusted"]) < 0.05]
log(f"{len(tested)} blocks tested, {len(sig)} with BH < 0.05: " + ", ".join(f"{c}/{a}" for c, a, _ in sig))
def ratio_jackknife(N, D):
    """Ratio of sums sum(N)/sum(D) over blocks, delete-one-block jackknife SE from the pseudo-values, interval with t(0.975, g-1)."""
    g, tN, tD = len(N), sum(N), sum(D); est = tN / tD
    ps = [g * est - (g - 1) * (tN - a) / (tD - b) for a, b in zip(N, D)]; mp = sum(ps) / g
    se = math.sqrt(sum((p - mp) ** 2 for p in ps) / (g * (g - 1))); q = student_t.ppf(0.975, g - 1)
    return est, est - q * se, est + q * se
def fst(ci, ni, cj, nj):
    """(Hudson N, Hudson D, uncorrected N, uncorrected D) of one block and pair."""
    pi, pj = ci / ni, cj / nj; d = pi * (1 - pj) + pj * (1 - pi); hs = (2 * pi * (1 - pi) + 2 * pj * (1 - pj)) / 2; pp = (ci + cj) / (ni + nj); ht = 2 * pp * (1 - pp)
    if d == 0 or ht == 0: sys.exit(f"FATAL F_ST undefined, both superpopulations fixed: counts {ci}/{ni}, {cj}/{nj}")
    return (pi - pj) ** 2 - pi * (1 - pi) / (ni - 1) - pj * (1 - pj) / (nj - 1), d, ht - hs, ht
per = collections.defaultdict(list); unc = collections.defaultdict(list); blockrows = []
with open(out + ".fst_per_arm_per_pair.tsv", "w") as f:
    f.write("pop1\tpop2\tarm_community\tfst\tfst_uncorrected\n")
    for p1, p2 in itertools.combinations(SP, 2):
        for c, a, b in sig:
            ni, nj = b["cross"][p1] + b["self"][p1], b["cross"][p2] + b["self"][p2]
            if ni == 0 or nj == 0: log(f"  skip {c}/{a} {p1}-{p2}: n {ni}, {nj}"); continue
            hn, hd, un, ud = fst(b["cross"][p1], ni, b["cross"][p2], nj); per[(p1, p2)].append((hn, hd)); unc[(p1, p2)].append((un, ud)); v, u = hn / hd, un / ud
            f.write(f"{p1}\t{p2}\t{c}/{a.replace('arm', '')}\t{v:.6f}\t{u:.6f}\n")
with open(out + ".matched.tsv", "w") as f:
    f.write("superpop_pair\tsubtelo_fst\tjk95_lo\tjk95_hi\tmatched_genomewide_fst\tratio\tn_blocks\tuncorrected_fst\tuncorrected_jk95_lo\tuncorrected_jk95_hi\n")
    for (p1, p2), v in per.items():
        m, lo, hi = ratio_jackknife([a for a, _ in v], [b for _, b in v]); g = PUBLISHED_FST_1000G_HGDP.get((p1, p2), PUBLISHED_FST_1000G_HGDP.get((p2, p1)))
        um, ulo, uhi = ratio_jackknife([a for a, _ in unc[(p1, p2)]], [b for _, b in unc[(p1, p2)]])
        f.write(f"{p1}-{p2}\t{m:+.4f}\t{lo:+.4f}\t{hi:+.4f}\t{g:.3f}\t{m / g:.3f}\t{len(v)}\t{um:+.4f}\t{ulo:+.4f}\t{uhi:+.4f}\n"); log(f"{p1}-{p2} Hudson F_ST {m:+.4f} [{lo:+.4f}, {hi:+.4f}] published genome-wide {g:.3f} ratio {m / g:.3f}; uncorrected {um:+.4f} [{ulo:+.4f}, {uhi:+.4f}] ({len(v)} blocks)")
D = {}
with open(armdist) as f:
    hdr = f.readline().rstrip("\n").split("\t")[1:]
    for l in f:
        x = l.rstrip("\n").split("\t"); D[x[0]] = dict(zip(hdr, map(float, x[1:])))
norm = lambda a: a if a in D else re.sub(r"_(p|q)arm$", r"_\1", a)
comm_arms = collections.defaultdict(set)
for r in rows: comm_arms[r["community"]].add(r["own_arm"])
afr_all = []
with open(out + ".blocks.tsv", "w") as f:
    f.write("block\tafr_vs_nonafr_fst\tmean_arm_jaccard_distance_to_community\n")
    for c, a, b in sig:
        vals = []
        for p in SP[1:]:
            ni, nj = b["cross"]["AFR"] + b["self"]["AFR"], b["cross"][p] + b["self"][p]
            if ni and nj: x = fst(b["cross"]["AFR"], ni, b["cross"][p], nj); vals.append(x[0] / x[1])
        afr_all += vals; others = sorted(comm_arms[c] - {a})
        dist = st.mean(D[norm(a)][norm(o)] for o in others); m = st.mean(vals)
        blockrows.append((m, dist)); f.write(f"{c}/{a}\t{m:.4f}\t{dist:.4f}\n"); log(f"block {c}/{a}: AFR-vs-non-African F_ST {m:+.4f} (pairs " + ", ".join(f"{v:+.3f}" for v in vals) + f"), mean arm distance to {','.join(others)} {dist:.4f}")
r = st.correlation([x for x, _ in blockrows], [y for _, y in blockrows]) if len(blockrows) > 2 else float("nan")
allv = [a / b for vs in per.values() for a, b in vs]
log(f"Hudson AFR-vs-non-African block means span {min(x for x, _ in blockrows):+.3f} to {max(x for x, _ in blockrows):+.3f}; s.d. over {len(allv)} block x pair estimates {st.stdev(allv):.3f}; Pearson r (block F_ST, block distance) {r:+.3f} over {len(blockrows)} blocks")
log("done")
