"""copies of a molecule among the reads with certain contacts, by an independent rule (whole reads compared with edlib) against contact_copies.py. usage: contact_copies_whole_reads.py READS_LIST CHECK_TSV MAX_DIFFERENCE"""
import collections, csv, edlib, gzip, os, re, sys, time, zlib
from multiprocessing import Pool
from contact_copies import copies
T = str.maketrans("ACGTN", "TGCAN"); rc = lambda s: s.translate(T)[::-1]; F = open(sys.argv[1]).read().split(); lim = float(sys.argv[3]); arm = lambda e: re.sub("_MATERNAL|_PATERNAL", "", e); t0 = time.time(); csv.field_size_limit(10**7)
def load(a):  # reads of one file: ends, sequences and own edits of the monomers in order
    f, p = a; G = collections.defaultdict(list)
    for x in csv.DictReader(gzip.open(p, "rt"), delimiter="\t"): G[x["read"]].append((x["region"] == "PHR", x["end"], x["chrom"], x["sequence"], int(x["edits"]), int(x["aligned"])))
    return [(f, r, v) for r, v in G.items()]
def sk(s): return {h for t in (s, rc(s)) for i in range(len(t) - 14) for h in [zlib.crc32(t[i:i + 15].encode())] if h % 16 == 0}
def near(w):
    a, b = sorted(w[:2], key=len); return w[3], w[4], min((x for x in (edlib.align(q, b, mode="HW", task="distance", k=int(w[2] * len(a)) + 1)["editDistance"] for q in (a, rc(a))) if x >= 0), default=10**9) / len(a), len(a), len(b)
if __name__ == "__main__":
    with Pool(int(os.environ["CPUS"])) as p: L = [x for z in p.imap(load, enumerate(F)) for x in z]
    K = csv.DictReader(open(sys.argv[2]), delimiter="\t"); use = {}; R = {}; n = 0; own = [0, 0]
    for f, r, v in L:
        w = [x for x in v if x[0]]
        for i, x in enumerate(w):
            for j, y in enumerate(w[i + 1:], i + 1):
                if x[2] == y[2]: continue
                k = next(K); n += 1; assert (k["end_a"], k["end_b"]) == (x[1], y[1]), (f, r, k)
                if int(k["extra_edits"]) >= 3 and max(int(k["edits_a"]), int(k["edits_b"])) <= 10 and arm(x[1]) != arm(y[1]): use.setdefault((f, r), []).append((i, j)); R[f, r] = v
    assert next(K, None) is None; print(f"[{time.time() - t0:.0f} s] {len(L)} reads, {n} contacts = check, reads with a certain contact {len(use)}", flush=True)
    for v in R.values():
        for x in v: own[0] += x[4]; own[1] += x[5]
    print(f"edits of these reads at their own places: {100 * own[0] / own[1]:.2f}% of {own[1]} bases"); out, _ = copies(F, use); O = list(use); S = ["".join(x[3] for x in R[r]) for r in O]
    with Pool(int(os.environ["CPUS"])) as p: Q = p.map(sk, S, 16)
    ix = collections.defaultdict(list); W = []
    for i, k in enumerate(Q):
        for j, v in collections.Counter(j for z in k for j in ix[z]).items():
            m = min(len(k), len(Q[j]))
            if v >= (.2 if m >= 100 else .1) * m: W.append((S[i], S[j], lim, j, i))
        for z in k: ix[z].append(i)
    W.sort(key=lambda w: -len(w[0]) * len(w[1])); print(f"[{time.time() - t0:.0f} s] pairs of reads to align {len(W)} of {len(S) * (len(S) - 1) // 2}", flush=True); E, part, tried = [], [], len(W)
    with Pool(int(os.environ["CPUS"])) as p:
        for n, r in enumerate(p.imap_unordered(near, W, 8), 1):
            if n % 20000 == 0: print(f"[{time.time() - t0:.0f} s] aligned {n}", flush=True)
            if r[2] <= lim: (E if r[4] - r[3] <= .05 * r[4] + 20 else part).append(r)
    p = list(range(len(S)))
    def f(i):
        while p[i] != i: i = p[i]
        return i
    for j, i, *_ in E: p[f(i)] = f(j)
    G = collections.defaultdict(list); [G[f(i)].append(i) for i in range(len(S))]; partner = {z for e in E for z in e[:2]}; stay = [[i for i in g if O[i] not in out] for g in G.values()]
    print(f"[{time.time() - t0:.0f} s] pairs aligned {tried}; whole reads alike within {100 * lim:.0f}%: {len(E)} pairs, more than one read of a molecule {len(S) - len(G)}; removed by contact_copies.py {len(out)}; copies that stay {sum(max(len(g) - 1, 0) for g in stay)}; removed without a read alike {sum(O[i] in out and i not in partner for i in range(len(S)))}; one read inside a longer one {len(part)}, of these both kept {sum(O[a] not in out and O[b] not in out for a, b, *_ in part)}")
    if len(sys.argv) > 4: open(sys.argv[4], "w").writelines(f"{O[i][0]}\t{O[i][1]}\n" for g in stay for i in sorted(g)[1:])
    for g in stay:
        if len(g) > 1: print("  stay", [(O[i], len(S[i]), len(R[O[i]]), [x[1] for x in R[O[i]] if x[0]][:4]) for i in g][:3])
    for a, b, d, x, y in part[:20]: print("  inside", O[a], O[b], round(d, 3), x, y, "removed", O[a] in out, O[b] in out)
