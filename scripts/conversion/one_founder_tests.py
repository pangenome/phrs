#!/usr/bin/env python3
"""Does one founding copy per arm explain the 2 kb conversion scan? Two tests on the table of two_way_scan.py (all windows, summed over the chunks).
share: percent of converted bins that one founding copy per arm predicts at every arm and telomere bin, from the measured divergence to the own arm and to every other arm
       compared in at least half of the windows (one_founder_null share, 40 haplotypes, REPS bins). The founding time is calibrated on the ratio of the two medians.
pairs: positions of two arms (bins matched within one bin) at which haplotypes of one arm, or of both, are closer to the other arm (at least 5 and 1% of the haplotypes, 20 compared
       on each side), and the same in REPS2 simulated bins per position (one_founder_null pair, 400 haplotypes per arm) founded once with the measured divergences.
Pairs of two acrocentric short arms (C7), Xp-Yp and Xq-Yq are left out of pairs, recipient arms of C7, C14 and C15 out of the second line of share.
usage: one_founder_tests.py TABLE.tsv.xz ASSIGNMENTS NULL_BINARY OUT_PREFIX [REPS REPS2]"""
import collections, csv, lzma, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
SPECIAL = ("C7", "C14", "C15"); SEX = ({"chrX_parm", "chrY_parm"}, {"chrX_qarm", "chrY_qarm"})


def load(path):
    "position table {(arm, bin, other, other bin): [n, n_pass, n near, n_pass near, sum own, sum other]} and the same per window {(arm, bin): ...}"
    C, W = {}, {}
    for r in csv.DictReader(lzma.open(path, "rt"), delimiter="\t"):
        v = [int(r[k]) for k in ("n", "n_pass", "n_same_place", "n_pass_same_place")] + [float(r["sum_own"]), float(r["sum_other"])]; k = r["arm"], int(r["telomere_bin"])
        if r["other"] == "ANY": W[k] = v
        else: C[(*k, r["other"], int(r["other_bin"]))] = v
    return C, W


def communities(path): return {r["ChromArm"].replace("_p", "_parm").replace("_q", "_qarm"): r["Community"] for r in csv.DictReader(open(path), delimiter="\t")}


def positions(C, com, q=0.01):
    "[(arm, bin, other, bin, forward, backward)] over the homologous positions of the pairs of arms that are not left out"
    out = []
    for (a, da, y, dy), v in sorted(C.items()):
        if a > y or v[0] < 20 or com.get(a) == "C7" == com.get(y) or {a, y} in SEX: continue
        B = [u for x in (0, -1, 1) for w in (0, -1, 1) if (u := C.get((y, dy + x, a, da + w))) and u[0] >= 20]
        if B: b = max(B, key=lambda u: u[0]); out.append((a, da, y, dy, v[1] >= max(5, q * v[0]), b[1] >= max(5, q * b[0])))
    return out


def simulate(binary, mode, lines, reps, n):
    with ThreadPoolExecutor(16) as ex:
        R = ex.map(lambda i: subprocess.run([binary, mode, str(reps), str(100 + i), str(n)], input="\n".join(lines[i::16]) + "\n", capture_output=True, text=True, check=True).stdout.splitlines(), range(min(16, len(lines))))
        return {l.split("\t")[0]: l.split("\t")[1:] for r in R for l in r}


def main():
    table, assign, binary, out = sys.argv[1:5]; REPS, REPS2 = map(int, sys.argv[5:7] or (2000, 10)); C, W = load(table); com = communities(assign)
    print(f"inputs {table}: {len(C)} positions, {len(W)} arm and bin cells, {sum(v[0] for v in W.values())} window bins, {sum(v[1] for v in W.values())} converted", flush=True)
    P = collections.defaultdict(lambda: [0, 0.])
    for (a, b, y, _), v in C.items(): z = P[a, b, y]; z[0] += v[0]; z[1] += v[5]
    grid = [1 + x / 20 for x in range(41)] + [3.5 + x / 2 for x in range(34)] + [25, 30, 40, 60, 100, 200]; g = simulate(binary, "share", [f"{x} 0.003 a 1 {x * .003}" for x in grid], 4000, 40)
    cal = sorted((float(v[2]) / float(v[1]), float(k)) for k, v in g.items()); k0 = sum(float(v[1]) for v in g.values()) / len(g) / .3
    def target(r):
        if r <= cal[0][0]: return cal[0][1]
        for (a, x), (b, y) in zip(cal, cal[1:]):
            if a <= r <= b: return x + (y - x) * (r - a) / max(b - a, 1e-9)
        return r
    others = collections.defaultdict(list)
    for (a, b, y), z in sorted(P.items()):
        if z[0] >= .5 * W[a, b][0]: others[a, b].append(z[1] / z[0])
    cells = [k for k in sorted(W) if others[k] and W[k][4] > 0]; res = {}
    for side in "ah":
        L = []
        for k in cells: al = W[k][4] / W[k][0]; t = max(al / k0, 1e-5); L.append(f"{k[0]}|{k[1]} {t:.7f} {side} {len(others[k])} " + " ".join(f"{t * target(p / al):.7f}" for p in others[k]))
        res[side] = simulate(binary, "share", L, REPS, 40)
    with open(out + "share.tsv", "w") as o:
        o.write("arm\ttelomere_bin\tcommunity\tbins\tconverted\tpredicted_percent_source_of_every_copy\tpredicted_percent_source_of_half\n")
        for a, b in cells: o.write(f"{a}\t{b}\t{com.get(a, 'none')}\t{W[a, b][0]}\t{W[a, b][1]}\t{res['a'][f'{a}|{b}'][0]}\t{res['h'][f'{a}|{b}'][0]}\n")
    for name, K in (("all arms", cells), ("without C7, C14, C15", [k for k in cells if com.get(k[0]) not in SPECIAL])):
        n = sum(W[k][0] for k in K); f = lambda s: sum(W[k][0] * float(res[s][f"{k[0]}|{k[1]}"][0]) for k in K) / n
        print(f"share, {name}: {len(K)} cells, {n} bins, converted {100 * sum(W[k][1] for k in K) / n:.2f}%, one founding copy predicts {f('a'):.2f}% when the arm is the source of every copy, {f('h'):.2f}% when it is the source of half", flush=True)
    S = positions(C, com); L = []
    for a, da, y, dy, f, b in S:
        own = [W[k][4] / W[k][0] for k in ((a, da), (y, dy)) if k in W]; L.append(f"{a}|{da}|{y}|{dy} {max(sum(own) / len(own), 1e-5):.7f} {P[a, da, y][1] / P[a, da, y][0]:.7f}")
    sim = simulate(binary, "pair", L, REPS2, 400)
    with open(out + "pairs.tsv", "w") as o:
        o.write("arm\ttelomere_bin\tother\tother_bin\tarm_closer_to_other\tother_closer_to_arm\tsimulated_bins\tsimulated_arm_closer\tsimulated_other_closer\tsimulated_both\n")
        for a, da, y, dy, f, b in S: o.write(f"{a}\t{da}\t{y}\t{dy}\t{int(f)}\t{int(b)}\t" + "\t".join(sim[f"{a}|{da}|{y}|{dy}"]) + "\n")
    two = [s for s in S if s[4] and s[5]]; t = [sum(int(v[i]) for v in sim.values()) for i in range(4)]
    print(f"pairs: {len(S)} positions of {len({(s[0], s[2]) for s in S})} pairs of arms, one arm or both closer at {sum(s[4] or s[5] for s in S)}, both at {len(two)}, in {len({(s[0], s[2]) for s in two})} pairs of arms on {len({x for s in two for x in (s[0], s[2])})} arms")
    print(f"pairs, one founding copy: {t[0]} simulated bins, the source closer in {t[1]}, the founded arm closer in {t[2]}, both in {t[3]}")


if __name__ == "__main__": main()
