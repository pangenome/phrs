#!/usr/bin/env python3
"""Numbers of the contact and mouse text of the paper and the letter as they are written there, from the tables of a folder (data/audit_sources/contact3d): direction/d.MAP.tsv (contact_direction.py classes), ratio/{main,more,leave,known}.tsv (contact_certain_ratio.py with RESULT), nb/LOW.HIGH.tsv (the same on the tables of neighbour_contacts.py), loci/MAP.tsv (contact_certain_loci.py), mapq.txt (twin_mapq.sbatch), mouse/s.RUN.tsv (contact_direction.py satellite), counts.tsv.
usage: contact_text_values.py FOLDER ORIENTATION_PERCENT SHARE_HG002 SHARE_CHM13 [REGEX]    prints key and text, as a module texts(FOLDER, ORIENTATION, (SHARE_HG002, SHARE_CHM13))"""
import ast, collections, csv, glob, math, os, re, sys
MAP = {"hg002hic": "HG002 Hi-C", "chm13": "CHM13 Hi-C", "porec": "HG002 Pore-C", "cifi": "HG002 CiFi"}; ALL = "porec+cifi+hg002hic+chm13"
def f(x, d=1): return f"{x:.{d}f}"
def load(D):
    V = {}
    for m in MAP:  # direction: mean over the reads
        for r in csv.DictReader(open(f"{D}/direction/d.{m}.tsv"), delimiter="\t"):
            if r["similarity"] == "any" and r["arms"] == "all arms": k = {"certain": "cert", "certain, 9 extra edits": "strict", "one chromosome explains it": "one", "own edits > 10": "own", "mates overlap": "overlap"}[r["contacts_kind"]]; V[f"dir_{m}_{k}"], V[f"dirse_{m}_{k}"], V[f"n_{m}_{k}"], V[f"reads_{m}_{k}"] = float(r["mean_over_reads_pct"]), float(r["standard_error"]), int(r["contacts"]), int(r["reads"])
        s = V[f"dir_{m}_one"]; V[f"piece_{m}"] = 100 - 2 * s if m in ("hg002hic", "chm13") else 2 * s - 100  # share of uncut pieces when all the other contacts have the same direction in half of the cases
        n = sum(V.get(f"n_{m}_{k}", 0) for k in ("cert", "one", "own")); V[f"n_{m}"] = n
    short = lambda n: "all" if n == ALL else n
    for r in csv.reader(open(f"{D}/ratio/main.tsv"), delimiter="\t"): V[f"{short(r[0])}_{r[1]}_{r[2]}_{r[5]}"] = r[6] if r[5].endswith("_arm") else float(r[6])
    for r in csv.reader(open(f"{D}/ratio/more.tsv"), delimiter="\t"): V["more", short(r[0]), int(r[1]), int(r[2]), r[3], r[4], r[5]] = r[6] if r[5].endswith("_arm") else float(r[6])
    for r in csv.reader(open(f"{D}/ratio/leave.tsv"), delimiter="\t"): V["leave", short(r[0]), int(r[1]), int(r[2]), r[5]] = r[6] if r[5].endswith("_name") else float(r[6])
    for r in csv.reader(open(f"{D}/ratio/known.tsv"), delimiter="\t"): V["known", short(r[0]), int(r[1]), int(r[2]), r[5]] = float(r[6])
    for p in glob.glob(f"{D}/nb/*.tsv"):  # LOW.HIGH.tsv: sequence next to the PHRs, six genomes
        for r in csv.reader(open(p), delimiter="\t"): n = r[0].count("+") + 1; V["nb", os.path.basename(p)[:-4], "all" if n == 6 else r[0], int(r[1]), int(r[2]), r[5]] = r[6] if r[5].endswith("_arm") else float(r[6])
    for p in glob.glob(f"{D}/loci/*.tsv"):
        for r in csv.reader(open(p), delimiter="\t"): V["loci", os.path.basename(p)[:-4], int(r[0]), r[1], r[2]] = float(r[3])
    q = collections.defaultdict(list)
    for l in open(f"{D}/mapq.txt"):
        z = re.match(r"RESULT (\S+) seed (\S+) MAPQ>=(\d+) (\d+) (\S+)\t(\S+)", l); assert z, l; g, s, t, b, v, p = z.groups(); q[g, "real" if s == "real" else "free", int(t), int(b)].append(None if v == "NA" else float(v))  # NA: no contact between two ends
    V["mapq"] = dict(q); M = collections.Counter()
    for p in glob.glob(f"{D}/mouse/s.*.[12].tsv"):
        for r in csv.DictReader(open(p), delimiter="\t"):
            for k, v in r.items():
                if k not in ("map", "contacts_kind"): M[r["contacts_kind"], k] += int(v)
    V["mouse"] = dict(M); return V
def texts(D, orient, share):
    V = load(D); q = V["mapq"]; M = V["mouse"]; T = {}
    def p_(x): return f"{x:.4f}".rstrip("0") if x < .01 else f"{x:.3f}".rstrip("0")
    for m in MAP:
        for k in ("one", "cert", "strict"): T[f"dir_{m}_{k}"] = f(V[f"dir_{m}_{k}"])
        T[f"piece_{m}"] = str(math.floor(V[f"piece_{m}"])); T[f"reads_{m}"] = f"{int(V[f'{m}_3_0_reads']):,}"
        T[f"true_{m}"] = f(100 * V[f"all_3_0_true_share_{m}"]) if f"all_3_0_true_share_{m}" in V else None
    c = [V[f"piece_{m}"] for m in MAP]; T["piece_min"], T["piece_max"] = str(math.floor(min(c))), str(math.floor(max(c))); T["overlap_hg002hic"], T["overlap_chm13"] = (f(100 * V[f"n_{m}_overlap"] / V[f"n_{m}_one"], 0) for m in ("hg002hic", "chm13")); c = [100 * V[f"all_3_0_true_share_{m}"] for m in MAP]; T["true_min"], T["true_max"] = f(min(c)), f(max(c))
    c = [V[f"dir_{m}_cert"] for m in MAP]; T["dir_cert_min"], T["dir_cert_max"] = f(min(c)), f(max(c))
    for x in (3, 9):
        for l in (0, 1, 2):
            k = "" if x == 3 else "s"; g = lambda w: V[f"all_{x}_{l}_{w}"]; T[f"ratio{k}{l}"] = f(g("sim_ratio")); T[f"ci{k}{l}"] = f"{f(g('sim_low'), 2)} to {f(g('sim_high'), 2)}"; T[f"p{k}{l}"] = p_(g("sim_p")); T[f"com{k}{l}"] = f(g("com_ratio")); T[f"comci{k}{l}"] = f"{f(g('com_low'), 2)} to {f(g('com_high'), 2)}"; T[f"comp{k}{l}"] = p_(g("com_p")); T["perm"] = f"{int(g('sim_permutations')):,}"; T[f"permmed{k}{l}"], T[f"permlow{k}{l}"], T[f"permhigh{k}{l}"] = f(g("sim_perm_median")), f(g("sim_perm_low")), f(g("sim_perm_high"))
    r = lambda g, k, t=1, b=50000: [v for v in q[g, k, t, b] if v is not None]; G = {"CHM13": "chm13", "HG002": "hg002hic", "porec": "porec", "cifi": "cifi"}; real = [r(g, "real")[0] for g in G]; T["rho_real_min"], T["rho_real_max"] = f(min(real), 2), f(max(real), 2); T["rho_real_cifi"] = f(r("cifi", "real")[0], 2)
    rng = lambda v: f"{f(min(v), 2)} to {f(max(v), 2)}"; T["rho_free_hic"] = rng(r("CHM13", "free") + r("HG002", "free")) + f" against {f(r('CHM13', 'real')[0], 2)} and {f(r('HG002', 'real')[0], 2)}"; T["rho_free_porec"] = rng(r("porec", "free")) + f" against {f(r('porec', 'real')[0], 2)}"; T["rho_free_cifi"] = rng(r("cifi", "free"))
    assert T["permmed1"] == T["permmed2"]
    for k, x in (("", 3), ("s", 9)): T[f"porec{k}2"], T[f"porec{k}ci2"] = f(V[f"porec_{x}_2_sim_ratio"]), f"{f(V[f'porec_{x}_2_sim_low'], 2)} to {f(V[f'porec_{x}_2_sim_high'], 2)}"
    g = lambda w: V["more", "porec", 3, 2, "read", "UNIQUE=1", w]; T["poreu2"], T["poreuci2"] = f(g("sim_ratio")), f"{f(g('sim_low'), 2)} to {f(g('sim_high'), 2)}"
    assert V["porec_3_2_sim_low"] > 1 > max(V["porec_9_2_sim_low"], g("sim_low")) and all(V[f"{m}_3_2_sim_low"] < 1 for m in MAP if m != "porec")
    R = {(x[1], x[2], x[4], x[5]): float(x[6]) for p in ("extra", "inter") for x in (l.rstrip("\n").split("\t") for l in open(f"{D}/ratio/{p}.tsv")) if x[0].count("+") == 3 and x[5] == "sim_ratio"}  # the same ratios without 63 more copies, without contacts with a piece that fits as well inside another chromosome
    c = [abs(R["3", str(l), o, "sim_ratio"] / V[f"all_3_{l}_sim_ratio"] - 1) for l in (0, 1, 2) for o in ("-", "UNIQUE=1")]; T["near_max"] = str(math.ceil(100 * max(c))); T["porec_copies"] = re.search(r"copies that stay (\d+)", open(f"{D}/logs/porec_copies.log").read())[1]
    for l in (0, 1, 2):  # contacts whose two pieces fit no other arm as well
        g = lambda w: V["more", "all", 3, l, "read", "UNIQUE=1", w]; T[f"uratio{l}"] = f(g("sim_ratio")); T[f"uci{l}"] = f"{f(g('sim_low'), 2)} to {f(g('sim_high'), 2)}"
        if ("nb", "100.600", "all", 3, l, "sim_ratio") in V:
            for d, k in (("0.100", "a"), ("100.600", ""), ("600.1000", "z")): h = lambda w: V["nb", d, "all", 3, l, w]; T[f"nb{k}{l}"] = f(h("sim_ratio")); T[f"nbci{k}{l}"] = f"{f(h('sim_low'), 2)} to {f(h('sim_high'), 2)}"
    k = lambda l, w: V["known", "all", 3, l, w]; 
    for s, a in (("0", ""), ("0.3", "s")):
        for l in (0, 1, 2): c = [k(l, f"known_{R}_{s}_median") for R in ("1", "1.5", "2", "3")]; T[f"known{a}{l}"] = ", ".join(f(x, 2) for x in c[:3]) + f" and {f(c[3], 2)}"
        T[f"known{a}_max"] = f(100 * max(abs(k(l, f"known_{R}_{s}_median") / float(R) - 1) for l in (0, 1, 2) for R in ("1", "1.5", "2", "3")), 1)
    T["draws"] = str(int(k(2, "known_1_0_draws"))); pw = {R: sorted({f(100 * k(2, f"known_{R}_{s}_interval_above_1"), 0) for s in ("0", "0.3")}, key=float) for R in ("1.5", "2")}; T["pow15"], T["pow2"] = (" to ".join(pw[R]) for R in ("1.5", "2"))
    for m, w in (("hg002", "hg002hic"), ("chm13", "chm13")): T[f"pairs_{m}"], T[f"top_{m}"] = (str(int(V[f"{w}_3_0_{x}"])) for x in ("pairs", "pairs_top"))
    c = [100 * V[f"{m}_3_{l}_share_from_left_out"] for m in MAP for l in (1, 2)]; T["left_min"], T["left_max"] = f(min(c)), f(max(c))
    for l in open(f"{D}/logs/tab.3000507.log"):
        if z := re.match(r"copies of a molecule: (\d+) of (\d+) reads", l): cp = 100 * int(z[1]) / int(z[2])
        if z := re.match(r"\[\S+\] (\w+) contacts between PHRs \d+, between arms (\d+), .* certain \(3 extra edits\) (\d+), .* per pair of PHRs mean ([\d.]+),", l): T[f"copies_{z[1]}"] = f(cp); T[f"share_{z[1]}"] = f(100 * int(re.search(r"used \(3, 9 extra edits\) (\d+),", l)[1]) / int(z[2])); T[f"simn_{z[1]}"] = z[4]
    for m, w in (("hg002", "hg002hic"), ("chm13", "chm13hic")):
        for s, x in (("phr", "PHR"), ("ctl", "control")): T[f"dup_{s}_{m}"] = str(int(V["loci", w, 3, x, "loci"]))
    for m, w in (("hg002hic",) * 2, ("chm13", "chm13hic"), ("porec",) * 2, ("cifi",) * 2):
        for s, x in (("phr", "PHR"), ("ctl", "control"), ("both", "both")):
            if ("loci", w, 3, x, "ratio") in V: g = lambda q: V["loci", w, 3, x, q]; T[f"dup_{s}_ratio_{m}"] = f(g("ratio")); T[f"dup_{s}_ci_{m}"] = f"{f(g('low'), 2)} to {f(g('high'), 2)}"
    P = {(float(z[1]), float(z[2])): z for z in re.finditer(r"ratio (\S+), SD of the arms (\S+): .*?error of the log \(jackknife, median\) (\S+), .*?p <= 0.05 in (\S+), <= 0.01 in (\S+) \| interval without 1 in (\S+),.*? of (\d+) draws", open(f"{D}/logs/permk.log").read())}
    for s, k in ((.3, 3), (.5, 5)): z = P[1, s]; T[f"permk{k}"], T[f"permi{k}"], T[f"permse{k}"], T["permn"] = f(100 * float(z[4]), 0), f(100 * float(z[6]), 0), f(float(z[3]), 2), z[7]
    T["knownh1"], T["knownh15"] = (f(float(re.search(rf"ratio {R}, SD of the arms 0.5: median (\S+),", open(f"{D}/logs/permk.log").read())[1]), 2) for R in ("1", "1.5")); T["permse"] = f(V["all_3_2_sim_se"], 2); assert float(P[1, .3][3]) < V["all_3_2_sim_se"] < float(P[1, .5][3])
    z = [re.match(r"(HG002|CHM13)_\d\.tsv pairs (\d+) \| rho (\S+) .* above: (.+)", l) for l in open(f"{D}/logs/mis.log")]
    for g in ("HG002", "CHM13"): c = [x for x in z if x[1] == g]; T[f"mis_{g.lower()}"] = " and ".join(f(float(x[3]), 2) for x in c); T[f"misn_{g.lower()}"] = f"{int(c[0][2]):,}"; r = [[float(v.strip("%")) for v in x[4].split()] for x in c]; assert len(r) == 2; w = [(lambda x: "below 0.001" if x < .001 else f(x, 2) if x < .1 else f(x))(sum(v) / 2) for v in zip(*r)]; T[f"misr_{g.lower()}"] = ", ".join(w[:-1]) + " and " + w[-1]
    K = [l.rstrip("\n").split("\t") for l in open(f"{D}/mouse/kind.tsv")]; qq = [x for x in K if x[2:4] == ["q-q", "all"]]; c = [int(x[4]) for x in qq]; T["mouse_qq_min"], T["mouse_qq_max"] = f"{min(c):,}", f"{max(c):,}"; c = [float(x[6]) for x in qq]; T["mouse_qqs_min"], T["mouse_qqs_max"] = f(min(c)), f(max(c)); c = [int(x[4]) for x in K if x[2:4] == ["q-q", "certain"]]; assert len(qq) == len(c) == 4; T["mouse_qqc_min"], T["mouse_qqc_max"] = str(min(c)), str(max(c))
    for l in open(f"{D}/mouse/repeats.txt"):
        if z := re.match(r"PHRs ([pq]): \d+ ends, ([\d.]+) Mb, satellite ([\d.]+) Mb \(([\d.]+)%\)", l): T[f"mrep_{z[1]}mb"], T[f"mrep_{z[1]}sat"], T[f"mrep_{z[1]}"] = z[2], z[3], f(float(z[4]))
    w = {int(z[1]): z[2] for z in re.finditer(r"RESULT HG002 seed real MAPQ>=(\d+) 50000 .*? ends with a weight (\d+) of 77 ", open(f"{D}/mapq.txt").read())}; T["w20"], T["w30"] = w[20], {"1": "one"}[w[30]]
    T["orient"] = orient
    F = [l.rstrip("\n").split("\t") for p in sorted(glob.glob(f"{D}/misall/*.tsv")) for l in open(p)]
    for g in ("HG002", "CHM13"):
        for k, w in (("misc", "phr"), ("misf", "flank")):
            if c := [100 * int(x[4]) / int(x[3]) for x in F if x[0].startswith(g) and x[1:3] == [w, "all"]]: assert len(c) == 2; c = sorted({f(v) for v in c}, key=float); T[f"{k}_{g.lower()}"] = " to ".join(c)
    z = [ast.literal_eval(l[l.index("{"):]) for l in open(f"{D}/logs/neighbours.log") if "both mates with one place" in l]  # one line per genome of neighbour_contacts.py table
    if len(z) == 6: T["nb_pairs"], T["nb_kept"] = (f"{sum(x[k] for x in z):,}" for k in ("contacts", "both mates with one place (3 or more extra edits)"))
    assert V["all_3_2_sim_low"] < 1 < 2 < V["all_3_2_sim_high"]  # "includes 1 and also 2"
    c = [float(l.split("hicPCA ")[1].split()[0]) for l in open(f"{D}/logs/hicpca.log")]; assert max(c) < 1e-12; T["pca_n"] = str(len(c))
    c = {l.rstrip("\n") for l in open(f"{D}/logs/compartments.log") if l.rstrip().endswith("bp: left out")}; T["short_ends"] = {4: "four", 5: "five", 6: "six", 7: "seven", 8: "eight", 9: "nine"}[len(c)]; assert len({l.split()[0] for l in c}) > 1  # one line per end of genome_domains.py
    k = collections.defaultdict(set)  # known answers of the test next to the PHRs, the same for the three sets of ends
    for r in csv.reader(open(f"{D}/ratio/nbknown.tsv"), delimiter="\t"):
        if r[0].count("+") == 5 and r[5].endswith("_interval_above_1"): k[r[5]].add(f(100 * float(r[6]), 0))
    T["nbk_pow0"], T["nbk_pow3"], T["nbk_false"], T["nbk_false0"] = (" to ".join(sorted(k[f"known_{r}_{s}_interval_above_1"], key=float)) for r, s in (("1.5", "0"), ("1.5", "0.3"), ("1", "0.3"), ("1", "0"))); T["nbk_n"] = re.search(r"nbk\.sh \S+ 100000 600000 3 \d (\d+) ", open(f"{D}/logs/nbknown.log").read())[1]
    if "nb0" in T: assert all(V["nb", "100.600", "all", 3, l, "sim_low"] < 1 for l in (0, 1, 2)); T["nb_all"] = "\nAll three intervals include 1, so next to the PHRs we do not demonstrate an excess for any set of ends."
    z = re.search(r"\['porec', 'cifi', 'hg002hic', 'chm13'\] effective reads \[(\d+), (\d+), (\d+), (\d+)\]", open(f"{D}/logs/permk.log").read()); T["neff"] = "{:,} in Pore-C, {:,} in CiFi, {:,} in HG002 Hi-C and {:,} in CHM13 Hi-C".format(*map(int, z.groups()))
    u = [l.rstrip("\n").split("\t") for l in open(f"{D}/logs/ubin.log") if re.match(r"(HG002|CHM13)_HiC\t", l)]; w = {(x[0], x[1]): x[5] for x in (l.rstrip("\n").split("\t") for l in open(f"{D}/unique_bins_random.tsv"))}
    for i, g in enumerate(("HG002", "CHM13")):
        k = g.lower(); r = [float(x[3]) for x in u if x[0] == g + "_HiC" and x[1:3] == ["real", "unique"]]; c = sorted(float(x[3]) for x in u if x[0] == g + "_HiC" and x[1].startswith("simulated") and x[2] == "unique"); assert len(r) == 1 and len(c) == 2 and f(r[0], 3) == w[g + "_HiC", "unique"]; T[f"ub_share_{k}"], T[f"ub_real_{k}"], T[f"ub_free_{k}"] = share[i], f(r[0], 2), f"{f(c[0], 2)} and {f(c[1], 2)}"
    n_ = {x[0]: x[9] for x in (l.rstrip("\n").split("\t") for l in open(f"{D}/unique_bins_random.tsv")) if x[1] == "unique"}; T["ub_n_porec"], T["ub_n_cifi"] = n_["HG002_PoreC"], n_["HG002_CiFi"]
    T["mouse_ends"] = str(sum(1 for _ in open(f"{D}/mouse/mouse_null.domains.tsv")) - 1)
    n = lambda k, w: M[k, w]; T["mouse_n"] = f"{n('all', 'contacts'):,}"; T["mouse_nsat"] = f"{n('all', 'both_on_the_satellite'):,}"; T["mouse_same"] = f"{n('all', 'same_strand_of_the_satellite'):,}"; T["mouse_sat"] = f(100 * n("all", "both_on_the_satellite") / n("all", "contacts")); T["mouse_uncut"] = f(100 - 100 * n("all", "same_strand_of_the_satellite") / n("all", "both_on_the_satellite"))
    T["mouse_cert"] = f"{n('certain', 'contacts'):,}"; T["mouse_lig"] = str(n("certain", "within_1_kb,_not_both_on_the_satellite")); T["mouse_ligsame"] = str(n("certain", "same_direction,_within_1_kb,_not_both_on_the_satellite")); T["mouse_ligs"] = str(n("certain, 9 extra edits", "within_1_kb,_not_both_on_the_satellite"))
    for r in csv.DictReader(open(f"{D}/ceiling/ceiling.tsv"), delimiter="\t"):  # largest share of true contacts
        m, k = r["map"], (r["weight"], r["beyond_kb"])
        if k == ("contact", "50"): T[f"ceil_{m}"], T[f"ceila_{m}"], T[f"ceilci_{m}"], T[f"ceilt_{m}"], T[f"left_{m}"] = f(float(r["ceiling"]), 0), f(float(r["ceiling"])), f"{f(float(r['low']))} to {f(float(r['high']))}", f(float(r["same_in_true_map"]), 2), f"{int(r['left_out_edits']):,}"; assert float(r["high"]) < 50, m  # "most contacts are false"
        if k == ("contact", "10"): T[f"ceilten_{m}"] = f(float(r["ceiling"]))
        if k == ("read", "50"): T[f"ceilr_{m}"] = f(float(r["ceiling"]))
    assert T.pop("left_chm13") == "0"; c = [r for m in MAP for r in csv.DictReader(open(f"{D}/ceiling/{m}.places.tsv"), delimiter="\t") if (r["pairs_of_arms"], r["beyond_kb"]) == ("most similar quarter", "50")]; assert len(c) == 4 and all(float(r["low"]) < 1 < float(r["high"]) and float(r["low_explained"]) > 1 for r in c)
    for k, w in (("reg", "ratio"), ("regx", "ratio_explained")): v = [float(r[w]) for r in c]; T[f"{k}_min"], T[f"{k}_max"] = f(min(v), 2), f(max(v), 2)
    c = {(r["map"], r["density_times"]): r for r in csv.DictReader(open(f"{D}/ceiling/blind.tsv"), delimiter="\t") if r["recognized_below"] == "0.02"}
    for m in MAP: T[f"blindn_{m}"] = c[m, "1000"]["pairs_of_arms"]
    r = c["hg002hic", "1000"]; assert r["no_solution"] == "0" and r["distance_classes_settled"] == r["draws"]; T["blind_plant"], T["blind_model"] = f(float(r["planted_pct"])), f(float(r["model_pct"]))
    return T
if __name__ == "__main__": [print(k, v, sep="\t") for k, v in texts(sys.argv[1], sys.argv[2], sys.argv[3:5]).items() if re.search(sys.argv[5] if len(sys.argv) > 5 else ".", k)]
