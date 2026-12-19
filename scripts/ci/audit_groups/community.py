"""Audit group `community`: pangenome graph of the PHRs, arm-level Leiden communities (754-seed partition), UPGMA and bootstrap controls,
D4Z4 copy numbers, population structure of the PHRs, PCLAI coverage and the pedigree runs quoted in Referee #1 minor point 8.
Every value is computed from a table or a log of the final set (18,794 flanks, 15,641 PHRs, 754-seed partition, 231 individuals):
  graph, seeds, UPGMA, affinity, remove33  data/audit_sources/community/ (copied from /moosefs/guarracino/HPRCv2/PHR_III by make_community_sources.sh)
  calls, assignments, distance matrix      data/all-vs-all.1Mb.p95.id95.len.final33.tsv, data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv, data/hprcv2.1Mb.subtelo.arm_dist_matrix.final33.tsv
  superpopulations                         scripts/popgen/phr_superpop_descriptives.py run here, data/hprcv2.sample_superpopulation.tsv
  arm type without C7, C6, C14, C15         scripts/cladistics/peerq3_arm_type_asymmetry.py --exclude, run here
  pedigree runs                            submission/supporting_material/Fig5_pedigree_runs.tsv"""
import ast, collections, csv, math, re, statistics as st, subprocess, sys, tempfile
import numpy as np
from scipy.stats import pearsonr


def run(A):
    G, N, L, S, W, E, R = "community", A.PAPER, A.LETTER, "data/audit_sources/community/", A.WORD, A.EXEMPT, A.ROOT
    need = lambda d, p, s: A.need(G, d, p, s); fact = lambda t, ok, s: A.fact(G, t, ok, s)
    num = lambda a: int(re.match(r"\d+", a)[0]) if re.match(r"\d+", a) else 99; arm = lambda a: re.sub(r"chr(\w+)_([pq])(?:arm)?", r"\1\2", a)  # chr3_q -> 3q
    arms = lambda s: ", ".join(sorted((arm(a) for a in s), key=lambda a: (num(a), a))); sets = lambda d: frozenset(frozenset(v) for v in groups(d).values())
    andl = lambda s: " and ".join(s.rsplit(", ", 1))  # "a, b, c" -> "a, b and c"
    def groups(d):
        g = collections.defaultdict(set)
        for a, c in d.items(): g[c].add(a)
        return g
    # ---- the final partition, the calls and the arm distance matrix
    AS, CT, DM = "data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv", "data/all-vs-all.1Mb.p95.id95.len.final33.tsv", "data/hprcv2.1Mb.subtelo.arm_dist_matrix.final33.tsv"
    asg = {r["ChromArm"]: r["Community"] for r in A.tsv(AS)}; comm = groups(asg); n_arm, n_comm = len(asg), len(comm); ref = sets(asg)
    cl = {r["arm"]: r["community"] for r in A.tsv(S + "arm.arm-leiden.communities.freq754.tsv")}
    fact("the repository assignments are the cluster file arm.arm-leiden.communities.freq754.tsv", cl == asg, S + "arm.arm-leiden.communities.freq754.tsv")
    ct = A.tsv(CT); phr = [r for r in ct if r["region_start"] != "."]; n_phr, n_flank = len(phr), len(ct); armof = lambda r: r["self_chr"] + "_" + r["arm"][0]
    haps = {"#".join(r["seq"].split("#")[:2]) for r in ct}; samples = {r["seq"].split("#")[0] for r in ct}; n_ind = len(samples - {"CHM13"})
    flen = {int(m[2]) - int(m[1]) + 1 for r in ct for m in [re.search(r":(\d+)-(\d+)_chr", r["seq"])]}; fact("every flank is 500 kb long", len(flen) == 1, CT); flen = flen.pop()
    fact("the PHR-bearing arms of the calls are the arms of the partition", {armof(r) for r in phr} == set(asg), CT)
    mx = A.raw(DM).splitlines(); names = mx[0].split("\t")[1:]; D = np.array([[float(x) for x in l.split("\t")[1:]] for l in mx[1:]]); np.fill_diagonal(D, 0)
    def sil(d):  # mean silhouette width of a partition (R cluster::silhouette on as.dist: diagonal ignored, singletons 0)
        lab = np.array([d[a] for a in names]); s = []
        for i in range(len(names)):
            own = lab == lab[i]; k = own.sum()
            if k == 1: s.append(0); continue
            a = D[i, own].sum() / (k - 1); b = min(D[i, lab == c].mean() for c in set(lab) if c != lab[i]); s.append((b - a) / max(a, b))
        return float(np.mean(s))
    # ---- graph: nodes, edges, components
    O = S + "odgi_stats.2994072.log"; g = lambda i: A.grab(O, r"^" + r"\d+\t" * i + r"(\d+)" + r"\t\d+" * (4 - i) + r"$", int)
    nodes, edges, paths = g(1), g(2), g(3); P = S + "pggb.2927018.extract.log"; MC = S + "maincomp.2994578.log"; jb = "scripts/cladistics/jaccard_boot/jacboot.2994585.log"
    inseq = A.grab(P, r"input \S+: (\d+) sequences", int); fasta = A.grab(jb, r"(\d+) sequences in the FASTA index", int)
    fact("15,641 PHRs: calls, odgi paths, pggb input and bootstrap FASTA index agree", n_phr == paths == inseq == fasta, f"{CT}, {O}, {P}, {jb}")
    main, tot = A.grab(MC, r"paths in main component \(most nodes\): (\d+) of \d+", int), A.grab(MC, r"paths in main component \(most nodes\): \d+ of (\d+) =", int)
    comps = ast.literal_eval(A.grab(MC, r"paths per component \(top 12\): (\[.*\])")); ncomp = A.grab(MC, r"components (\d+) paths", int)
    outside = re.findall(r"^  (\S+_chr\w+_[pq]arm)$", A.raw(MC), re.M); oc = collections.Counter(re.search(r"_(chr\w+_[pq])arm$", x)[1] for x in outside)
    cnt = [c for _, c in comps]; xy, acro, single = cnt[1], cnt[2], [c for c in cnt[3:] if c == 1]
    fact("main component and the others add up to the PHRs, and the three listed components are all the components", main + sum(cnt[1:]) == tot == n_phr and len(comps) == ncomp and cnt[0] == main, MC)
    fact("the paths outside the main component are the Xp and Yp, the acrocentric p-arm and the 7q PHRs of the component sizes", oc["chrX_p"] + oc["chrY_p"] == xy and sum(oc[f"chr{c}_p"] for c in (13, 14, 15, 21, 22)) == acro and oc["chr7_q"] == len(single) == len(outside) - xy - acro, MC)
    need(N, f"we built an explicit pangenome graph from all {n_phr:,} PHR sequences", f"{CT}, {O}"); need(N, f"We extracted the {n_phr:,} called PHR intervals", CT)
    need(N, f"Its main connected component contains {main:,} of the sequences ({100 * main / tot:.1f}%)", MC)
    need(N, f"Of the other {tot - main}, {xy} Xp and Yp PHRs form a second component, {acro} acrocentric short-arm PHRs a third and {W[len(single)]} 7q PHRs one component each", MC)
    # ---- software and parameters of the graph
    V = {k: A.grab(P, rx) for k, rx in dict(pggb=r"pggb (v[\d.]+)-", commit=r"pggb v[\d.]+-\d+-g([0-9a-f]{7})", wfmash=r"host \S+; (v[\d.]+)-", seqwish=r"seqwish (v[\d.]+)-", smoothxg=r"smoothxg (v[\d.]+)-", odgi=r"odgi (v[\d.]+)-", gfaffix=r"gfaffix ([\d.]+);").items()}
    pid = A.grab(P, r"pggb -i \S+ -o \S+ -p (\d+) ")
    VG = S + "pggb.2927018.vg_evidence.log"; vgt = A.raw(VG)  # vg is not computed: the run did not have it (see the fact below), so the version in the text stays @@
    fact("the final graph run had no vg: its log says vg was not found, its parameter file has an empty vg version and no vg deconstruct, so no vg version can be computed for this graph", "vg: command not found" in vgt and re.search(r"^\d+-\s+version:\s*$", vgt, re.M) is not None and "deconstruct:        false" in vgt, VG)
    need(N, f"input to pggb {V['pggb']} (commit {V['commit']}, with wfmash {V['wfmash']}, seqwish {V['seqwish']}, smoothxg {V['smoothxg']}, odgi {V['odgi']}, GFAffix v{V['gfaffix']} and vg @@) at {pid}% identity, giving an explicit graph with {nodes:,} nodes and {edges:,} edges", f"{P}; vg: not found in this run ({VG}), the only vg version in the repository is the pin of the earlier graph (submission call) in response/notes/tool_versions_and_pins.md")
    nm = A.grab(S + "comm.2927019.log", r"\[CHECK\] Distance matrix: (\d+) x \d+", int); fact("the similarity matrix of the community job has one row per PHR", nm == n_phr, S + "comm.2927019.log")
    need(N, f"giving a {nm:,}×{nm:,} matrix", S + "comm.2927019.log")
    # ---- communities, seeds, silhouettes
    need(N, f"partitions the {n_arm} PHR-bearing arms into {n_comm} arm-level communities", AS); need(N, f"heatmap ({n_arm}×{n_arm}) from the graph of the final PHR set", AS)
    need(N, f"the same matrix ordered by the {n_comm} arm-level communities (Methods)", AS)
    lg = A.grab(S + "comm.2927019.log", r"\[CHECK\] (\d+) arms assigned to \d+ communities", int); fact("the community job log gives the same number of arms", lg == n_arm, S + "comm.2927019.log")
    sd = A.tsv(S + "arm-leiden.seeds.tsv.xz"); SD = S + "arm-leiden.seeds.tsv.xz"; parts = collections.defaultdict(list)
    for r in sd: parts[frozenset(frozenset(c.strip().split("+")) for c in r["partition"].split(" | "))].append(r)
    r754 = parts[ref]; rest = sorted((k for k in parts if k != ref), key=lambda k: -len(parts[k])); p213, p32, p1 = rest; n_seed, n754, n213 = len(sd), len(r754), len(parts[p213])
    fact("four distinct partitions, three with the communities of the reported one, and k of the table is the number of clusters", len(ref) == len(p213) == len(p1) and len(parts) == 4 and all({int(r["k"]) for r in parts[k]} == {len(k)} for k in parts), SD)
    ds = sorted(c for c, s in comm.items() if frozenset(s) not in p213); fact("the 213-seed partition differs from ours in two communities, C3 and C8", len(ds) == 2 and ref - p213 == {frozenset(comm[c]) for c in ds}, SD)
    six = [a for k in p213 - ref for a in k if len(k) > 1]; alone = [a for k in p213 - ref for a in k if len(k) == 1]; shared = len(ref & p213)
    fact("the six arms joined by the 213-seed partition are the arms of C3 and C8 without 15q, which stays alone", set(six) == set().union(*(comm[c] for c in ds)) - set(alone) and alone == ["chr15_q"], SD)
    mean_sil = lambda rows: st.mean(float(r["final_silhouette"]) for r in rows); sil754, sil213 = sil(asg), sil({a: k for k, s in enumerate(p213) for a in s})
    Sm = 1 - D; ix = {a: i for i, a in enumerate(names)}; sim = lambda a, b: Sm[ix[a], ix[b]]; two = lambda x: f"{x:.2f}"
    c6 = sorted(comm["C6"]); pr = [(sim(a, b), a, b) for i, a in enumerate(c6) for b in c6[i + 1:]]; lo, hi = min(pr), max(pr)
    btw = [Sm[i, j] for i in range(len(names)) for j in range(i + 1, len(names)) if asg[names[i]] != asg[names[j]]]
    core = [a for a in c6 if a not in (lo[1], lo[2])]; cp = [sim(a, b) for i, a in enumerate(core) for b in core[i + 1:]]; wk = [sim(a, b) for a in (lo[1], lo[2]) for b in core]
    fact("the two C6 arms of the weakest pair are the two arms least similar to the other four", max(wk) < min(cp), DM)
    need(N, f"The {len(pr)} pairs of C6 arms range from {two(lo[0])} ({andl(arms([lo[1], lo[2]]))}) to {two(hi[0])} ({andl(arms([hi[1], hi[2]]))}), with a mean of {two(st.mean(p for p, _, _ in pr))} against {two(st.mean(btw))} for pairs of arms in different communities: {andl(arms(core))} are {two(min(cp))} to {two(max(cp))} similar to each other, whereas {andl(arms([lo[1], lo[2]]))} join them at {two(min(wk))} to {two(max(wk))}, so C6 is a neighbourhood with a core of {W[len(core)]} arms and {W[2]} weaker members", DM + " + " + AS)
    fact("the silhouettes of the seed table are the ones computed from the arm distance matrix", abs(mean_sil(r754) - sil754) < 1e-6 and abs(mean_sil(parts[p213]) - sil213) < 1e-6, f"{SD}, {DM}")
    res = sorted({float(r["resolution"]) for r in r754}); fact("two resolutions give the reported partition", len(res) == 2, SD)
    sc = [float(r["resolution"]) for r in A.tsv(S + "arm.arm-leiden.leiden_scan.tsv")]; nseed = A.grab(S + "comm.2927019.log", r"arm_leiden_seeds\.R \S+ \S+ (\d+) ", int)
    fact("the seed scan ran the number of seeds of the table", nseed == n_seed, S + "comm.2927019.log")
    need(N, f"Repeating Leiden with {n_seed:,} random seeds gives this partition in {n754} seeds and, in {n213} seeds, a partition that differs only in {ds[0]} and {ds[1]} (Methods)", SD)
    need(N, f"scanning Leiden resolution from {min(sc):.1f} to {max(sc):.1f}, and we selected the maximum-silhouette partition (resolution {res[0]:.2f} or {res[1]:.2f} for the reported partition)", f"{S}arm.arm-leiden.leiden_scan.tsv, {SD}")
    need(N, f"we repeated the resolution scan and the final partition with {n_seed:,} seeds on the arm-level matrix of the final PHR set", SD)
    need(N, f"They gave {W[len(parts)]} distinct partitions: a {n_comm}-community partition in {n754} seeds, which we report, a second {len(p213)}-community partition in {n213} seeds (mean silhouette {sil213:.3f} against {sil754:.3f}), a {len(p32)}-community partition in {len(parts[p32])} seeds and a fourth {len(p1)}-community partition in {W[len(parts[p1])]} seed", SD)
    need(L, f"The second partition, in {n213} seeds (mean silhouette {sil213:.3f} against {sil754:.3f}), joins these {W[len(six) + len(alone)]} arms except {arms(alone)} in one community, and all other communities are identical", SD)
    need(N, f"The {n213}-seed partition differs from ours only in {ds[0]} ({arms(comm[ds[0]])}) and {ds[1]} ({arms(comm[ds[1]])}): it joins {andl(arms(six))} in one community and leaves {arms(alone)} alone, and all other communities are identical", SD)
    need(N, f"The {n754}-seed and {n213}-seed partitions together account for {n754 + n213} of the {n_seed:,} seeds and share {shared} of their {n_comm} communities", SD)
    need(N, f"compared the within-community counts with the corresponding counts across all {n_arm * (n_arm - 1) // 2} possible pairs of the {n_arm} PHR-bearing arms", AS)
    # ---- UPGMA
    up = {r["ChromArm"]: r["Community"] for r in A.tsv(S + "arm-upgma.communities.tsv")}; k_up = len(set(up.values())); agree = len(ref & sets(up)); sil_up = sil(up); U = S + "comm.2927019.log"
    fact("the UPGMA lines of the community job log are the cut and the silhouette recomputed from the partition", (A.grab(U, r"UPGMA optimal k (\d+) ", int), A.grab(U, r"UPGMA optimal k \d+ \(silhouette ([\d.]+)\)")) == (k_up, f"{sil_up:.3f}"), U)
    need(N, f"with exact agreement on {agree} of the {n_comm} communities", S + "arm-upgma.communities.tsv")
    need(N, f"cutting the dendrogram into {k_up} clusters gave a mean silhouette of {sil_up:.3f}", S + "arm-upgma.communities.tsv"); need(N, f"and exact agreement with {agree} of the {n_comm} Leiden communities", S + "arm-upgma.communities.tsv")
    # ---- bootstrap
    BS = "scripts/cladistics/jaccard_boot/clade_support.tsv"; row = [r for r in A.tsv(BS) if r["clade"].endswith("(213-seed)")]; fact("one clade row of the 213-seed community, made of the six joined arms", len(row) == 1 and set(re.findall(r"\d+_[pq]", row[0]["arms"])) == {a.replace("chr", "") for a in six}, BS)
    row = row[0]; reps = A.grab(jb, r"replicates (\d+), out", int); fact("clade_support.tsv counts the arms of the 213-seed community as the six arms", int(row["n_arms"]) == len(six), BS)
    need(N, f"In each of {reps:,} replicates we resampled the PHRs of every arm with replacement ({fasta:,} PHRs, arm sizes kept), recomputed the arm-level matrix as the mean pairwise Jaccard distance from the full matrix of all {fasta:,} PHRs against each other", jb)
    need(N, f"The {W[len(six)]} arms that the {n213}-seed partition joins ({arms(six)}) are recovered in {row['support_nj_pct']}% and {row['support_upgma_pct']}% of replicates", BS)
    ac = {k["clade"]: k for k in A.tsv(BS) if k["clade"].startswith("acro_p")}; ex4 = set(re.findall(r"\d+_[pq]", ac["acro_p+4p"]["arms"])) - set(re.findall(r"\d+_[pq]", ac["acro_p"]["arms"]))
    fact("the acrocentric short arms and their grouping with one more arm are recovered in every replicate by both methods", all(k["support_nj_pct"] == k["support_upgma_pct"] == "100" for k in ac.values()) and len(ac) == 2 and len(ex4) == 1, BS)
    need(N, f"The {W[int(ac['acro_p']['n_arms'])]} acrocentric short arms are recovered in every replicate, and so is their grouping with {ex4.pop().replace('_', '')}", BS)
    c6 = [c for c, m_ in comm.items() if len(m_) > 2 and all(a.endswith("_q") for a in m_)]; c7 = [c for c, m_ in comm.items() if len(m_) > 2 and all(a.endswith("_p") for a in m_)]; par_c = [c for c, m_ in comm.items() if len(m_) == 2 and all(re.match(r"chr[XY]_", a) for a in m_)]
    fact("one community of q-arms and one of p-arms among the communities of three or more arms, and the p-arms are the acrocentric short arms", len(c6) == len(c7) == 1 and comm[c7[0]] == {f"chr{c}_p" for c in (13, 14, 15, 21, 22)}, AS)
    need(N, f"One community, {c6[0]}, groups {W[len(comm[c6[0]])]} q-arms", AS); need(N, f"the {W[len(par_c)]} pseudoautosomal pairs Xp/Yp and Xq/Yq", AS); need(N, f"the {W[len(comm[c7[0]])]} acrocentric short arms", AS)
    CI = 95; need(N, f"F_ST carries a block-jackknife {A.lit(CI, E[4])}% interval", "definition of the interval level")
    # ---- arm type without C7, C6 and the pseudoautosomal communities (the script of the core, with --exclude)
    ex = ["C7", "C14", "C15", "C6"]; s = "scripts/cladistics/peerq3_arm_type_asymmetry.py"
    with tempfile.TemporaryDirectory() as t: out = subprocess.run([sys.executable, str(R / s), "--exclude", ",".join(ex), "--out", f"{t}/t.tsv"], capture_output=True, text=True, check=True).stdout
    A.log(f"source {s} --exclude {','.join(ex)}: ran"); m = lambda rx: re.search(rx, out).groups()
    w, wt, a, at = map(int, m(r"within communities (\d+) of (\d+) \([\d.]+\); all arm pairs (\d+) of (\d+)")); narm, = map(int, m(r"arms: (\d+)")); p, = m(r"\(P-Q <= obs\): ([\d.]+)")
    need(N, f"{w} of {wt} within-community pairs ({100 * w / wt:.0f}%) join arms of the same type, against {a} of {at} ({100 * a / at:.0f}%) among all pairs of the remaining {narm} arms (p = {float(p):.2f})", s)
    fact("the communities left out are the acrocentric community, the pseudoautosomal communities and the community of q-arms", ex == c7 + sorted(par_c, key=lambda c_: int(c_[1:])) + c6, AS)
    need(N, f"Without {c7[0]}, {c6[0]} and the {W[len(par_c)]} pseudoautosomal communities, {w} of {wt} within-community pairs", s)
    need(N, f"once over all {n_arm} arms and once without the acrocentric community {ex[0]}, the pseudoautosomal communities {ex[1]} and {ex[2]}, and {ex[3]} ({narm} arms, {at} pairs)", s)
    fact("the arms remaining without the four communities, and every pair of them counts", narm == n_arm - sum(len(comm[c]) for c in ex) and at == narm * (narm - 1) // 2, s)
    # ---- D4Z4: DUX4/DUX4L copies per 4q and 10q window without the 33 removed ends, and the comparison with spanning reads
    DX, RM, XR = "scripts/cladistics/dux4_copies_per_window.tsv", S + "remove33.txt", "scripts/cladistics/d4z4_xiao2026_read_counts.tsv"
    rm = set(A.raw(RM).split()); win = [l.split("\t") for l in A.raw(DX).splitlines()]; keep = [x for x in win if x[0] not in rm]; byarm = collections.defaultdict(list); ours = collections.defaultdict(list)
    for w_, a_, c_ in keep: byarm[a_].append(int(c_)); ours[(w_.split("#")[0], a_)].append(int(c_))
    q4, q10 = byarm["chr4_qarm"], byarm["chr10_qarm"]; fl_ = collections.Counter(r["self_chr"] for r in ct if r["arm"] == "qarm" and r["self_chr"] in ("chr4", "chr10")); fact("every window of the DUX4 table is a 4q or 10q flank of the final set", {x[0] for x in keep} <= {r["seq"] for r in ct}, f"{DX}, {CT}")
    A.log(f"DUX4 windows {len(win)}, removed {len(win) - len(keep)} (33 ends of {RM}), kept {len(keep)}: 4q {len(q4)} of {fl_['chr4']} flanks, 10q {len(q10)} of {fl_['chr10']} flanks (fewest copies in a window: {min(q4)} on 4q, {min(q10)} on 10q, so windows without a copy are not listed)"); fact("the windows lost are the removed ends on 4q and 10q", len(win) - len(keep) == sum(x.endswith(("chr4_qarm", "chr10_qarm")) for x in rm), RM)
    need(N, f"places a median of {st.median(q4):.0f} DUX4/DUX4L copies, about one per D4Z4 unit, on 4q (range {min(q4)} to {max(q4)}, {len(q4)} haplotypes) and {st.median(q10):.0f} on 10q (range {min(q10)} to {max(q10)}, {len(q10)} haplotypes)", f"{DX} without {RM}")
    need(L, f"places a median of {st.median(q4):.0f} DUX4/DUX4L copies on 4q (range {min(q4)} to {max(q4)}, {len(q4)} haplotypes) and {st.median(q10):.0f} on 10q (range {min(q10)} to {max(q10)}, {len(q10)} haplotypes)", f"{DX} without {RM}")
    need(N, f"with {min(q4)}-{max(q4)} (4q) and {min(q10)}-{max(q10)} (10q) DUX4/DUX4L copies per haplotype", f"{DX} without {RM}")
    rows = []
    for r in A.tsv(XR):
        x = sorted(int(c) for c in r["full_units"].split(",")); o = sorted(ours[(r["sample"], r["arm_type"])])
        if not o: raise SystemExit(f"no window for {r['sample']} {r['arm_type']}")
        if len(x) == len(o): pairs = list(zip(x, o))
        else:  # each value of the shorter side with the closest unused value of the other side, as compare_d4z4_xiao2026.py
            few, many = (x, o) if len(x) < len(o) else (o, x); left, pairs = list(many), []
            for c in few: u = min(left, key=lambda q: abs(q - c)); left.remove(u); pairs.append((c, u) if few is x else (u, c))
        rows += [(r["sample"], b - a_) for a_, b in pairs]
    close = sum(abs(d) <= 1 for _, d in rows); need(N, f"For {len(rows)} of these arrays, in {W[len({s for s, _ in rows})]} individuals whose complete arrays were also counted on spanning nanopore reads, the two counts agree within one unit in {close}", f"{XR} and {DX} without {RM}")
    # ---- superpopulations (Supplementary Tables 2 and 3) and the individuals of the population genetics
    LB = "data/hprcv2.sample_superpopulation.tsv"; lab = {r["sample"]: r["superpopulation"] for r in A.tsv(LB)}; SP = "scripts/popgen/phr_superpop_descriptives.py"
    with tempfile.TemporaryDirectory() as t:
        subprocess.run([sys.executable, str(R / SP), str(R / CT), str(R / LB), str(flen), f"{t}/d.tsv"], capture_output=True, text=True, check=True); desc = list(csv.DictReader(open(f"{t}/d.tsv"), delimiter="\t"))
    A.log(f"source {SP}: ran, {len(desc)} rows"); T2 = "submission/supporting_material/Supplementary_Table_2_superpopulation_descriptives.tsv"; fact("Supplementary Table 2 is what the script gives on the final calls", desc == A.tsv(T2), T2)
    sp5 = [r for r in desc if r["superpopulation"] != "CHM13"]; fr = [int(r["phrs"]) / int(r["flanks"]) for r in sp5]; md = {r["median_phr_kb"] for r in sp5}; na = {r["arms_with_phrs"] for r in sp5}
    fact("all five superpopulations have one median PHR length and one set of arms, the 41 arms of the partition", len(md) == len(na) == 1 and int(na.pop()) == n_arm, SP)
    fact("the five superpopulations hold the HPRC individuals, and all PHRs and flanks of the final set", sum(int(r["individuals"]) for r in sp5) == n_ind and sum(int(r["phrs"]) for r in desc) == n_phr and sum(int(r["flanks"]) for r in desc) == n_flank, SP)
    cnt = collections.defaultdict(collections.Counter)
    for r in phr:
        s_ = r["seq"].split("#")[0]
        if s_ != "CHM13": cnt[lab[s_]][asg[armof(r)]] += 1
    tot_sp = {k: sum(v.values()) for k, v in cnt.items()}; share = {c: {k: cnt[k][c] / tot_sp[k] for k in cnt} for c in comm}; T3 = "data/hprcv2.phr_superpop_community_shares.tsv"
    fact("Supplementary Table 3 holds the PHR counts of this computation", all(int(r[f"{k}_phrs"]) == cnt[k][r["community"]] for r in A.tsv(T3) for k in cnt), T3)
    rg = {c: 100 * (max(v.values()) - min(v.values())) for c, v in share.items()}; top = max(rg, key=rg.get); bound = math.ceil(rg[top] * 10 - 1e-9) / 10; lo, hi = min(share[top], key=share[top].get), max(share[top], key=share[top].get)
    A.log(f"largest spread of a community share between superpopulations: {rg[top]:.3f} percentage points in {top} ({lo} {100 * share[top][lo]:.3f}% to {hi} {100 * share[top][hi]:.3f}%), stated as at most {bound:.1f}"); fact("C7 is made of the five acrocentric short arms", comm[top] == {f"chr{c}_p" for c in (13, 14, 15, 21, 22)}, AS)
    kb = f"{float(md.pop()):.0f}"; fl = f"{100 * min(fr):.1f}"; fh = f"{100 * max(fr):.1f}"; sh = f"within {bound:.1f} percentage points"
    need(N, f"All five superpopulations carry PHRs on the same {n_arm} arms, with the same median PHR length of {kb} kb and {fl}-{fh}% of flanks carrying a PHR (Supplementary Table 2), and each community holds the same share of the PHRs of every superpopulation {sh}", f"{SP}, {CT}")
    need(L, f"all five superpopulations carry PHRs on the same {n_arm} arms, with the same median PHR length of {kb} kb and {fl} to {fh}% of flanks carrying a PHR", f"{SP}, {CT}")
    need(L, f"Each community holds the same share of the PHRs of every superpopulation, {sh} (largest range in {top}, the acrocentric short arms, {100 * share[top][lo]:.1f}% of {lo} PHRs to {100 * share[top][hi]:.1f}% of {hi} PHRs", f"{CT}, {AS}, {LB}")
    aff = A.tsv(S + "affinity.final.freq754_231x.lambda01.tsv.xz"); AF = S + "affinity.final.freq754_231x.lambda01.tsv.xz"; ni = len({r["sample"] for r in aff})
    fact("the affinity table of the 231 individuals holds neither HG00272 nor CHM13 and has 231 samples, one fewer than the HPRC individuals", ni == n_ind - 1 and not {"HG00272", "CHM13"} & {r["sample"] for r in aff} and ni == len(lab) - 1, AF)
    anmin = A.grab("scripts/popgen/genomewide_fst_hprcv2.py", r'if min\(an\) < (\d+): n\["an_lt2"\]', int); need(N, f"with at least {W[anmin]} called haplotypes per superpopulation that are polymorphic in the {ni} individuals", "scripts/popgen/genomewide_fst_hprcv2.py")
    ed8 = [re.fullmatch(r"ED8\w_(C\d+)_chr(\d+|[XY])([pq])\.png", f.name).groups() for f in sorted((R / "submission/fig/MainFigures").glob("ED8*.png"))]
    fact("every ED8 panel shows an arm of the community in its file name", all(f"chr{a}_{b}" in comm[c] for c, a, b in ed8), "submission/fig/MainFigures/ED8* + " + AS)
    need(N, f"duplications and gene models) of {W[len({c for c, _, _ in ed8})]} communities", "submission/fig/MainFigures/ED8*")
    need(N, f"that are polymorphic in the {ni} individuals, counted alleles per haplotype per superpopulation", AF); need(N, f"for the {A.lit(CI, E[4])}% interval", "definition of the interval level")
    need(N, f"We used the {ni} individuals present in the HPRCv2 graph (HG00272 was held out of the graph by the HPRC) and excluded HG00272 and CHM13 from the subtelomeric analysis at input", AF)
    need(L, f"Both sides use the same {ni} individuals: HG00272 is not in the HPRC v2 graph, so we excluded it and CHM13 from the subtelomeric analysis at input", AF)
    need(L, f"(genome-wide baseline computed on the same {ni} individuals, scripts/popgen/genomewide_fst_hprcv2.py)", AF)
    par = [float(r["cross_arm_affinity"]) for r in aff if r["community"] == asg["chrX_p"]]; fact("the PAR1 community is Xp and Yp", comm[asg["chrX_p"]] == {"chrX_p", "chrY_p"}, AS)
    thr = A.grab("scripts/popgen/cross_arm_affinity.py", r"int\(aff > ([\d.]+)\)", float)
    need(N, f"so the cross-arm affinity of every PAR1 sequence lies within {min(par):.2f}-{max(par):.2f} and the cross-arm label at {thr:.1f} does not separate them", f"{AF}, scripts/popgen/cross_arm_affinity.py")
    F = "scripts/popgen/fst_final/"; bl = A.tsv(F + "freq754_231x.blocks.tsv"); nb = len(bl); r_, p_ = pearsonr([float(x["mean_arm_jaccard_distance_to_community"]) for x in bl], [float(x["afr_vs_nonafr_fst"]) for x in bl])
    need(N, f"block means of within-community Jaccard distance against AFR-vs-non-African F_ST, r = {r_:+.2f}, {W[nb]} blocks, p = {p_:.2f}", F + "freq754_231x.blocks.tsv"); need(N, f"p = {p_:.2f}), a trend we do not interpret on {W[nb]} blocks", F + "freq754_231x.blocks.tsv")
    parb = sorted({r["own_arm"] for r in aff if r["community"] == asg["chrX_p"]}); xy = [re.sub(r"^chr|_?([pq])arm$", r"\1", a) for a in parb]; cx = asg["chrX_p"]
    fact("the PAR1 blocks are the blocks of the PAR1 community, and none of them is a block of the F_ST table", len(parb) == len(comm[cx]) and not any(r["block"].startswith(cx + "/") for r in bl), F + "freq754_231x.blocks.tsv + " + AF)
    need(N, f"The {W[len(parb)]} PAR1 blocks ({cx}/chr{xy[0]} and {cx}/chr{xy[1]}) do not pass the block test", F + "freq754_231x.blocks.tsv + " + AF)
    A.exempt(N, "We measured the similarity of two arms as one minus their distance in the arm-level matrix", E[4])
    need(L, f"We chose the {W[nb]} blocks by a test of the same cross-arm label against superpopulation (Methods)", F + "freq754_231x.blocks.tsv")
    fpar = {r["block"]: float(r["p_adjusted"]) for r in A.tsv(F + "freq754_231x.fisher.tsv") if r["block"].startswith("C15|")}
    need(L, f"The {W[len(parb)]} PAR1 blocks ({xy[0]} and {xy[1]}) do not pass that test (adjusted P {fpar['C15|chrX_parm']:.2f} and {fpar['C15|chrY_parm']:.2f}), and because {xy[0]} and {xy[1]} carry the same sequence the cross-arm label cannot separate them", F + "freq754_231x.fisher.tsv + " + AF)
    mt = {r["superpop_pair"]: r for r in A.tsv(F + "freq754_231x.matched_hprcv2.tsv")}; non = [k for k in mt if not k.startswith("AFR-")]
    f2 = lambda ks, c, fmt: (fmt.format(min(float(mt[k][c]) for k in ks)), fmt.format(max(float(mt[k][c]) for k in ks))); nn, gn = f2(non, "subtelo_fst", "{:+.2f}"), f2(non, "genomewide_hprcv2_hudson_fst", "{:.2f}")
    need(L, f"Within non-Africa the subtelomeric values are {nn[0]} to {nn[1]}, against {gn[0]} to {gn[1]} genome-wide", F + "freq754_231x.matched_hprcv2.tsv")
    nblk = {int(r["n_blocks"]) for r in mt.values()}; fact("one block count, as many as the rows of the block table", nblk == {nb}, F + "freq754_231x.matched_hprcv2.tsv")
    need(N, f"We summarized each pair as the ratio of the sums of the numerators and denominators over the {W[nb]} blocks", F + "freq754_231x.blocks.tsv")
    need(N, f"with a delete-one-block jackknife over arms giving a {A.lit(CI, E[4])}% interval (estimate \\pm the {100 - (100 - CI) / 2:g}% quantile of Student's t with {nb - 1} degrees of freedom times the jackknife standard error)", F + "freq754_231x.blocks.tsv")
    # ---- PCLAI coverage of the flanks
    PC = "scripts/popgen/pclai_flank_coverage.final.txt"; gp = lambda rx, cast=str: A.grab(PC, rx, cast); noarm = gp(r"arms without any call: (\d+) \[", int); nofl = gp(r"arms without any call: \d+ \[.*\] \((\d+) flanks\)", int)
    lst = ast.literal_eval(gp(r"arms without any call: \d+ (\[.*\]) \(")); fact("the nine arms without a call are the acrocentric short arms, Xp, Xq, Yp and Yq", set(lst) == {f"chr{c}p" for c in (13, 14, 15, 21, 22)} | {"chrXp", "chrXq", "chrYp", "chrYq"} and len(lst) == noarm, PC)
    n_all = len({armof(r) for r in ct}); other = gp(r"other (\d+) arms: ", int); fact("the other arms are the arms of the flanks without the nine", other == n_all - noarm, PC)
    nfl = gp(r"other \d+ arms: (\d+) flanks", int); med = gp(r"other \d+ arms: \d+ flanks, covered fraction median ([\d.]+)", float); zero = gp(r"other \d+ arms: \d+ flanks, covered fraction median [\d.]+, 0 coverage (\d+)", int)
    withc = gp(r"flanks with a call (\d+), lowest", int); lowc = gp(r"lowest confidence >= (\d+) in \d+ \(", int); lown = gp(r"lowest confidence >= \d+ in (\d+) \(", int); mxc = gp(r"lowest confidence min \d+ p1 \d+ median \d+ max (\d+)", int)
    pa = {k: float(x) for k, x in re.findall(r"(chr\w+) ([\d.]+)", gp(r"per-arm median covered fraction: (.*)"))}; lo_a, hi_a = min(pa, key=pa.get), max(pa, key=pa.get); chm = gp(r"chm13_coord on the same arms: \d+ haplotype x CHM13-flank pairs; covered fraction median ([\d.]+)", float)
    x127 = sum(r["seq"].split("#")[0] in ("CHM13", "HG00272") for r in ct); n_pclai = gp(r"asm_coord, all flanks: n (\d+);", int); fact("the flanks of CHM13 and HG00272 are the flanks the PCLAI table lacks", x127 == n_flank - n_pclai, PC)
    need(N, f"They contain no call on the X, Y and acrocentric short-arm flanks ({nofl:,} of the {n_flank:,} flanks), and the {x127} flanks of CHM13 and HG00272, which have no PCLAI release, do not enter", f"{PC}, {CT}")
    need(N, f"On the other {other} arms they cover a median of {100 * med:.0f}% of the {flen // 1000} kb flank (per-arm medians from {100 * pa[lo_a]:.0f}% on {lo_a.replace("chr", "")} to {100 * pa[hi_a]:.1f}%) and nothing on {zero} of {nfl:,} flanks, and the lowest window confidence in a flank is {lowc} or more (of {mxc:,}) in {100 * lown / withc:.0f}% of the flanks with a call", PC)
    need(N, f"Projected onto CHM13, the calls of each haplotype cover a median of {100 * chm:.0f}% of the CHM13 flank on the same arms", PC)
    # ---- ED3 legend, ED8
    BIN = A.grab("scripts/cladistics/arm_module_architecture.py", r"^BIN = (\d+)", int); top12 = A.grab("paper_prep/figures/ed3_module_maps/figure_ed3_module_maps.R", r"\[1:min\((\d+),", int)
    TL = "scripts/cladistics/arm_module_tiling.final33.freq754.tsv"; fact("every bin of the tiling table is one bin wide", all(int(r["end"]) - int(r["start"]) == BIN for r in A.tsv(TL)), TL)
    need(N, f"Each chromosome end is cut into {BIN // 1000} kb bins and each bin is labelled with the partner arm contributing the most aligned base pairs to it, aggregated across {n_ind} individuals and CHM13 in the HPRCv2 all-vs-all flank alignments", "scripts/cladistics/arm_module_architecture.py, " + CT)
    need(N, f"Rows are the {top12} ends with the most labelled bins", "paper_prep/figures/ed3_module_maps/figure_ed3_module_maps.R")
    # ---- Fig. 2a legend: nodes of the main component under the single-arm communities
    LY = "data/fig2a_pggb_layout.final33.og.lay.tsv.gz"; NC = "data/fig2a_node_community.final33.freq754.tsv.gz"; ly = A.tsv(LY); nc = {int(a): b for a, b in (l.split("\t") for l in A.raw(NC).splitlines())}
    cn = collections.defaultdict(set)
    for r in ly: cn[r["component"]].add(int(r["idx"]) // 2 + 1)
    mainc = max(cn.values(), key=len); fact("the layout has the nodes of the odgi stats and the main component has the sizes of the longest component", sum(map(len, cn.values())) == nodes == len(nc) and len(mainc) > 0, f"{LY}, {NC}")
    single_c = sorted((c for c, s in comm.items() if len(s) == 1), key=lambda c: int(c[1:])); cc = collections.Counter(nc[n] for n in mainc)
    need(N, f"{', '.join(single_c[:-1])} and {single_c[-1]} ({', '.join(f'{cc[c]:,}' for c in single_c[:-1])} and {cc[single_c[-1]]:,} of {len(mainc):,} nodes) lie under larger communities", f"{LY}, {NC}")
    # ---- Referee #3 major point 1 and Referee #1 minor point 11
    need(L, f"high-identity sharing extends to {n_arm} of {n_all} arms in {len(haps)} assemblies", CT)
    # ---- pedigree runs of Referee #1 minor point 8
    PR = "submission/supporting_material/Fig5_pedigree_runs.tsv"; pr = A.tsv(PR); par1 = sorted((r for r in pr if r["category"] == "PAR_XY"), key=lambda r: int(r["query"].split(":")[1].split("-")[0]))
    iv = [tuple(int(x) for x in r["query"].split(":")[1].split("-")) for r in par1]; kbp = lambda r: int(r["bp"]) // 1000; tot_bp = sum(int(r["bp"]) for r in pr); od = [r for r in pr if r["category"] == "acro_other"]
    fact("each PAR1 run length is the width of its query interval", all(int(r["bp"]) == e - s for r, (s, e) in zip(par1, iv)) and len(par1) == 2, PR)
    need(L, f"PAR1 gives {W[len(par1)]} runs, {kbp(par1[0])} kb (chrX {iv[0][0]:,}-{iv[0][1]:,}) and {kbp(par1[1])} kb (chrX {iv[1][0]:,}-{iv[1][1]:,})", PR)
    need(L, f"The {sum(kbp(r) for r in par1)} kb is their sum", PR); need(L, f"PAR1, {sum(kbp(r) for r in par1)} kb in the text against {kbp(par1[0])} kb in the figure", PR)
    q = od[0]["query"]; need(L, f"has one run of the same kind, {kbp(od[0])} kb from the chr1q pericentromeric region at {int(q.split(':')[1].split('-')[0]) / 1e6:.0f} Mb to chr22p", PR)
    fact("one run joins a non-acrocentric arm to an acrocentric short arm, chr1q to chr22p", len(od) == 1 and (od[0]["query_arm"], od[0]["donor_arm"]) == ("chr1_q", "chr22_p"), PR)
    need(L, f"It is the satellite-type call the referee anticipated, {len(od)} of the {len(pr)} runs and {kbp(od[0])} kb of {tot_bp // 1000:,} kb", PR)
    # ---- numbers that are not data
    A.exempt(N, "complete chromosome 4 assemblies", E[3]); A.exempt(L, "Science 349:aab3761", E[5]); A.exempt(L, "1000 Genomes Project Consortium 2015", E[5]); A.exempt(L, "~2.7 Mb (major point 8)", E[4])
    lay1 = r"\labelfig:fig2 \endfigure \beginfigure[h!] \centering \makebox[\linewidth][l]\hspace*22.1pt% \beginoverpic[scale=1,abs,unit=1pt]fig/MainFigures/Fig3a_human_scatter.pdf% \put(-6,127.8)\textbf\large\sffamily a\endoverpic\hspace9.3pt% \raisebox-9.59pt\beginoverpic[scale=1,abs,unit=1pt]fig/MainFigures/Fig3b_porec_community.pdf% \put(-6,149)\textbf\large\sffamily b\endoverpic\par \makebox[\linewidth][l]\hspace*22.1pt% \beginoverpic[scale=1,abs,unit=1pt]fig/MainFigures/Fig3c_mouse_zygotene.pdf% \put(-6,127.8)\textbf\large\sffamily c\endoverpic"
    lay2 = r"\labelfig:ed3 \endfigure \clearpage \beginfigure[htb!] \centering \beginoverpic[scale=1,abs,unit=1pt]fig/ExtendedDataFigures/ED_Fig4_paralog_allelic_scope.pdf% \put(0,255)\textbf\large\sffamily a\put(175,255)\textbf\large\sffamily b\put(0,139)\textbf\large\sffamily c\put(0,70)\textbf\large\sffamily d\endoverpic"
    for t in (lay1, lay2): A.exempt(N, t, E[0])
