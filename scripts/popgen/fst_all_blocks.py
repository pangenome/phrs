#!/usr/bin/env python3
"""Hudson F_ST of the cross-arm label over every testable community/arm block, and its sensitivity to the analysis choices.

Same label, estimator and jackknife as fst_from_affinity.py (Bhatia 2013 eq. 10, ratio of the sums of numerators and
denominators over blocks, delete-one-block jackknife, interval estimate +- t(0.975, blocks - 1) x SE), but the blocks are
not selected by the Fisher test: a block enters when it has at least MIN sequences of each label (cross-arm, own-arm), and
it enters a superpopulation pair when both superpopulations have at least 2 sequences and the denominator is not 0.
Runs: label threshold (cross-arm affinity above 0.8, 0.9, 1.0, 1.1, 1.2) x MIN (2, 5, 10), and at threshold 1.0 the five
blocks selected by the Fisher test and the tested blocks not selected. Per block (threshold 1.0, MIN 2): mean of the four
AFR-versus-non-African values and mean arm-level Jaccard distance of the block arm to the other arms of its community.
Outputs: OUT.runs.tsv (one row per run and pair), OUT.blocks.tsv, OUT.summary.tsv. Log to stderr.
usage: fst_all_blocks.py AFFINITY.tsv.xz LABELS.tsv GENOMEWIDE.tsv FISHER.tsv ARM_DIST.tsv OUT"""
import collections, csv, itertools, lzma, math, re, statistics as st, sys, time
from scipy.stats import t as student_t, pearsonr
aff, labels, gwf, fisher, armdist, out = sys.argv[1:7]
log = lambda m: print(f"[{time.strftime('%F %T %Z')}] {m}", file=sys.stderr, flush=True)
log(f"inputs: affinity {aff}, labels {labels}, genome-wide {gwf}, fisher {fisher}, arm distances {armdist}, out {out}")
SP = ["AFR", "AMR", "EAS", "EUR", "SAS"]; THR = (0.8, 0.9, 1.0, 1.1, 1.2); MIN = (2, 5, 10)
lab = {r["sample"]: r["superpopulation"] for r in csv.DictReader(open(labels), delimiter="\t")}; lab["CHM13"] = "EUR"
rows = list(csv.DictReader(lzma.open(aff, "rt"), delimiter="\t"))
gw = {r["superpop_pair"]: float(r["hudson_fst"]) for r in csv.DictReader(open(gwf), delimiter="\t")}
sig = {r["block"] for r in csv.DictReader(open(fisher), delimiter="\t") if float(r["p_adjusted"]) < 0.05}
bad = sum((float(r["cross_arm_affinity"]) > 1.0) != (r["cross"] == "1") for r in rows)
log(f"{len(rows)} sequences, {len({r['sample'] for r in rows})} samples, {len(sig)} blocks selected by the Fisher test; rows where affinity > 1.0 disagrees with the cross column: {bad}")
if bad: sys.exit("FATAL the cross column is not affinity > 1.0")
def blocks(thr):
    b = collections.defaultdict(lambda: {"cross": collections.Counter(), "self": collections.Counter()})
    for r in rows: b[f'{r["community"]}|{r["own_arm"]}']["cross" if float(r["cross_arm_affinity"]) > thr else "self"][lab[r["sample"]]] += 1
    return b
def jk(N, D):
    g, tN, tD = len(N), sum(N), sum(D); est = tN / tD
    ps = [g * est - (g - 1) * (tN - a) / (tD - b) for a, b in zip(N, D)]; mp = sum(ps) / g
    se = math.sqrt(sum((p - mp) ** 2 for p in ps) / (g * (g - 1))); q = student_t.ppf(0.975, g - 1); return est, est - q * se, est + q * se
def term(b, p1, p2):
    ci, cj = b["cross"][p1], b["cross"][p2]; ni, nj = ci + b["self"][p1], cj + b["self"][p2]
    if ni < 2 or nj < 2: return None
    pi, pj = ci / ni, cj / nj; d = pi * (1 - pj) + pj * (1 - pi)
    return None if d == 0 else ((pi - pj) ** 2 - pi * (1 - pi) / (ni - 1) - pj * (1 - pj) / (nj - 1), d)
runs = []
def run(name, thr, mn, b, keys):
    for p1, p2 in itertools.combinations(SP, 2):
        t = [x for x in (term(b[k], p1, p2) for k in keys) if x]
        e, lo, hi = jk([x[0] for x in t], [x[1] for x in t]); g = gw[f"{p1}-{p2}"]
        runs.append(dict(run=name, threshold=thr, min_per_label=mn, blocks=len(keys), pair=f"{p1}-{p2}", african=int(p1 == "AFR"), blocks_used=len(t), fst=e, lo=lo, hi=hi, genomewide=g, ratio=e / g, genomewide_inside=int(lo <= g <= hi), zero_inside=int(lo <= 0 <= hi)))
    log(f"run {name}, threshold {thr}, min per label {mn}: {len(keys)} blocks")
tested = lambda b, mn: sorted(k for k, v in b.items() if sum(v["cross"].values()) >= mn and sum(v["self"].values()) >= mn)
for thr in THR:
    b = blocks(thr)
    for mn in MIN: run("all_testable", thr, mn, b, tested(b, mn))
b1 = blocks(1.0); t1 = tested(b1, 2)
if not sig <= set(t1): sys.exit("FATAL a selected block is not testable")
run("selected", 1.0, 2, b1, sorted(sig)); run("not_selected", 1.0, 2, b1, [k for k in t1 if k not in sig])
with open(out + ".runs.tsv", "w") as f:
    f.write("\t".join(runs[0]) + "\n")
    for r in runs: f.write("\t".join(f"{v:.4f}" if isinstance(v, float) and k not in ("threshold",) else str(v) for k, v in r.items()) + "\n")
D = {}
with open(armdist) as f:
    hdr = f.readline().rstrip("\n").split("\t")[1:]
    for l in f: x = l.rstrip("\n").split("\t"); D[x[0]] = dict(zip(hdr, map(float, x[1:])))
norm = lambda a: a if a in D else re.sub(r"_(p|q)arm$", r"_\1", a)
comm = collections.defaultdict(set)
for r in rows: comm[r["community"]].add(r["own_arm"])
br = []
with open(out + ".blocks.tsv", "w") as f:
    f.write("block\tselected\tafr_pairs\tafr_vs_nonafr_fst\tmean_arm_jaccard_distance_to_community\n")
    for k in t1:
        v = [x[0] / x[1] for x in (term(b1[k], "AFR", p) for p in SP[1:]) if x]; c, a = k.split("|")
        d = st.mean(D[norm(a)][norm(o)] for o in comm[c] - {a}); br.append((st.mean(v), d)); f.write(f"{k}\t{int(k in sig)}\t{len(v)}\t{st.mean(v):.4f}\t{d:.4f}\n")
pr = pearsonr([x for x, _ in br], [y for _, y in br])
main = [r for r in runs if r["run"] == "all_testable" and r["threshold"] == 1.0 and r["min_per_label"] == 2]; allr = [r for r in runs if r["run"] == "all_testable"]
af = lambda rr: [r for r in rr if r["african"]]; na = lambda rr: [r for r in rr if not r["african"]]
S = [("blocks_tested_main", len(t1)), ("main_african_fst_min", min(r["fst"] for r in af(main))), ("main_african_fst_max", max(r["fst"] for r in af(main))),
     ("main_african_lo_min", min(r["lo"] for r in af(main))), ("main_african_hi_max", max(r["hi"] for r in af(main))), ("main_african_blocks_used_min", min(r["blocks_used"] for r in af(main))),
     ("main_african_ratio_min", min(r["ratio"] for r in af(main))), ("main_african_ratio_max", max(r["ratio"] for r in af(main))),
     ("main_african_genomewide_inside", sum(r["genomewide_inside"] for r in af(main))), ("main_african_zero_inside", sum(r["zero_inside"] for r in af(main))),
     ("main_nonafrican_fst_min", min(r["fst"] for r in na(main))), ("main_nonafrican_fst_max", max(r["fst"] for r in na(main))), ("main_nonafrican_genomewide_inside", sum(r["genomewide_inside"] for r in na(main))), ("main_nonafrican_pairs", len(na(main))),
     ("runs_all_testable", len(allr) // 10), ("all_runs_african_fst_min", min(r["fst"] for r in af(allr))), ("all_runs_african_fst_max", max(r["fst"] for r in af(allr))),
     ("all_runs_african_ratio_min", min(r["ratio"] for r in af(allr))), ("all_runs_african_ratio_max", max(r["ratio"] for r in af(allr))),
     ("all_runs_african_comparisons", len(af(allr))), ("all_runs_african_genomewide_inside", sum(r["genomewide_inside"] for r in af(allr))), ("all_runs_african_zero_inside", sum(r["zero_inside"] for r in af(allr))),
     ("blocks_afr_fst_min", min(x for x, _ in br)), ("blocks_afr_fst_max", max(x for x, _ in br)), ("blocks_distance_pearson_r", pr[0]), ("blocks_distance_pearson_p", pr[1])]
with open(out + ".summary.tsv", "w") as f:
    f.write("key\tvalue\n")
    for k, v in S: f.write(f"{k}\t{v:.4f}\n" if isinstance(v, float) else f"{k}\t{v}\n"); log(f"{k}: {v}")
log("done")
