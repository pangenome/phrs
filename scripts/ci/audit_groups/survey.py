"""Group survey: the whole-genome survey (Fig. 1a), the flank extraction and exclusions, the PHR length distribution (Fig. 1b), the sample counts.
Sections: abstract and introduction, "A whole-genome survey reveals subtelomeric sharing", Methods "Whole-genome implicit pangenome survey" and
"Exclusions and flank extraction", the Fig. 1 legend, Data availability (paper), and the matching passages of the letter (Referee #1 minor 2, 4, 5, 6,
Referee #3 major 2, Referee #5 L86-90 and L348-351, Notes on the tags, Summary of the main changes, Editorial requirements).
Final set only: 465 assemblies, call w500final33.f773342 (18,794 flanks, 15,641 PHRs), 754-seed partition.
Sources (data/audit_sources/survey/ unless a path is given, origins and md5 in MANIFEST.tsv, built by make_survey_sources.sh):
  data/all-vs-all.1Mb.p95.id95.len.final33.tsv            final call (md5 3d02045876edcb9d1115eda5a22af8f7, same bytes as on octopus01)
  data/hprc25272-wf.CHM13.100kb-xm5-id098-l10000-o3000{,-qend}.tsv.gz   survey tables of Fig. 1a (impg 0.3.4, transitive length 10 kb)
  scripts/ci/end_concentration_sd_null.py, scripts/ci/end_profile_crosscorr.py   run here, output parsed (also compared with the committed .txt)
  sat1110.calls.tsv.xz, sat1110_flank5mb_lengths.tsv.xz   5 Mb call of the 1,110 flanks whose PHR reaches the end of the 500 kb flank
  kmer_kfinal33.call.tsv.xz                               alignment-free call on the final set
  survey_sequences.txt.xz, survey_pairs_*.txt             sequences and sampled pairs of the whole-genome survey
  remove33.txt, paper_prep/_brainstorming/wrong_ends/*.tsv, chimera_contigs.tsv, telomere_blocks.tsv   the 33 excluded flanks
  survlen_records.tsv                                     alignment records of the chr3p and chr8q windows of the submitted Fig. 1a"""
import collections, datetime, gzip, lzma, math, re, statistics as st, subprocess, sys, tempfile
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

G = "survey"; D = "data/audit_sources/survey/"; CALLS = "data/all-vs-all.1Mb.p95.id95.len.final33.tsv"
SURV = "data/hprc25272-wf.CHM13.100kb-xm5-id098-l10000-o3000.tsv.gz"; SURVQ = SURV.replace(".tsv.gz", "-qend.tsv.gz")
P_CONN, GRID = 0.9999, 5  # connection probability the Methods quote for the random-graph model, and the step of the quoted share of pairs in thousandths (0.5%)
HAP_INSET = 100  # haplotypes per partner chromosome the Fig. 1a legend counts at the chr5 q-end
CHR_SHOWN = (3, 6, 15)  # chromosome counts per window of the sensitivity table the letter quotes
ALT_HAPS = (1, 5, 24)  # haplotype thresholds of the profile test besides the default of the script
def rnd(x, d=0): return f"{Decimal(repr(x)).quantize(Decimal(1).scaleb(-d), ROUND_HALF_UP):f}"  # text rounding, half up (2.435 -> 2.44)
def windows(A, p):  # (chromosome, start, end, {partner chromosome: haplotypes}) of a survey table
    for l in A.raw(p).splitlines()[1:]:
        f = l.split("\t"); yield f[0].split("#")[-1], int(f[1]), int(f[2]), {k: int(v) for k, v in (x.rsplit("-", 1) for x in f[7].split(",") if x)}
def er_disconnected(n, p):  # exact probability that the random graph G(n, p) is not connected (recursion over the component of vertex 1)
    q, c = 1 - p, [0.0, 1.0]
    for m in range(2, n + 1): c.append(1 - sum(math.exp(math.lgamma(m) - math.lgamma(k) - math.lgamma(m - k + 1) + k * (m - k) * math.log(q)) * c[k] for k in range(1, m)))
    return 1 - c[n]
def script(A, name, *args):  # run a repository script from the repository root, return stdout and stderr
    r = subprocess.run([sys.executable, str(A.ROOT / name), *args], capture_output=True, text=True, check=True, cwd=A.ROOT)
    A.log(f"source {name} {' '.join(args)}: ran, {len(r.stdout.splitlines())} lines of output"); return r.stdout + r.stderr


def run(A):
    P, L, W = A.PAPER, A.LETTER, A.WORD; both = (P, L); X = A.EXEMPT
    def need(group, docs, phrase, src):  # the phrase is the third argument, as in A.need, so that --lint reads it
        for d in docs: A.need(group, d, phrase, src)
    def fact(what, ok, src): A.fact(G, what, ok, src)
    comma = lambda n: f"{n:,}"; g = A.grab
    # ---- final call, arms, flanks
    calls = A.tsv(CALLS); N = len(calls); arm = {r["seq"]: r["self_chr"] + r["arm"][0] for r in calls}
    flen = {r["seq"]: None if r["region_start"] == "." else int(r["region_end"]) - int(r["region_start"]) for r in calls}
    phr = [s for s in arm if flen[s]]; NP = len(phr); ARMS = {arm[s] for s in phr}
    CYT = "data/chm13v2.0_cytobands_allchrs.bed"; chroms = sorted({l.split("\t")[0] for l in A.raw(CYT).splitlines()}); ALL = {c + a for c in chroms for a in "pq"}
    sens = {r["variant"]: r for r in A.tsv("scripts/cladistics/phr_call_threshold_sensitivity.final33.tsv") if r["variant"] == "PUBLISHED_TABLE"}["PUBLISHED_TABLE"]
    XTR = D + "phr500final33.2927016.extract.txt"; WIN = int(g(XTR, r"--window (\d+)"))  # one 5 kb call window is the tolerance at the end of a flank, as in scripts/phr_flank5mb/sat5mb/m8_numbers.py
    fact("the call table is the final call: flanks and PHRs equal the sensitivity table and the caller log of w500final33.f773342", (N, NP) == (int(sens["n_flanks"]), int(sens["n_phrs"])) == tuple(int(x) for x in re.search(r"calls: (\d+) sequences, (\d+) with a region", A.raw(XTR)).groups()), f"{CALLS}, {XTR}")
    fai = [l.split("\t") for l in A.raw(D + "telo_500kb_trimmed.fai.cols1-2.tsv.xz").splitlines()]; NF = len(fai); FL = max(int(f[1]) for f in fai)
    fact("the candidate flank count equals the fai length quoted in the caller log", NF == int(A.grab(XTR, r"\((\d+) sequences\)")), D + "telo_500kb_trimmed.fai.cols1-2.tsv.xz")
    fai_arms = {re.search(r"_(chr\w+)_([pq])arm$", f[0]).expand(r"\1\2") for f in fai}
    fact("the longest candidate flank is the scan limit of the caller and a whole number of survey windows", FL == int(g(XTR, r"--max (\d+)")) and FL % 100000 == 0, XTR)
    # ---- samples, sequences, pairs
    seqs = A.raw(D + "survey_sequences.txt.xz").split(); NS = len(seqs); n38 = sum("GRCh38" in s for s in seqs); n13 = sum("chm13" in s for s in seqs); NH = NS - n13 - n38
    ind = {re.search(r"/([A-Za-z]{2}\d+)", s).group(1).upper() for s in seqs if "chm13" not in s and "GRCh38" not in s}; NA_ = NS - n38
    smp = A.tsv("data/hprcv2.sample_superpopulation.tsv"); NI = len(smp); sup = collections.Counter(r["superpopulation"] for r in smp); n29 = sum(r["source"] != "hprc-sequence-production.tsv" for r in smp)
    fact("the individuals of the 464 haplotype files are the individuals of the sample table, and the whole-genome set is these haplotypes plus CHM13 and GRCh38", ind == {r["sample"] for r in smp} and (n13, n38) == (1, 1), D + "survey_sequences.txt.xz, data/hprcv2.sample_superpopulation.tsv")
    pairs = [tuple(map(int, l.split())) for l in A.raw(D + "survey_pairs_first25272.txt.xz").splitlines()]; NPAIR = len(pairs)
    array = int(g("README.md", r"--array=1-(\d+) \$dir_base/scripts/all-vs-all\.aln\.sh")); TOT = int(A.raw(D + "survey_pairs_total_lines.txt").split()[0])
    fact("the first array of the alignment script is the number of sampled pairs, no sampled pair repeats, and the whole pair file has one line per ordered pair of the sequences", array == NPAIR == len(set(pairs)) and TOT == NS ** 2 and max(max(p) for p in pairs) == NS, "README.md step 1, " + D + "survey_pairs_total_lines.txt")
    und = {frozenset(p) for p in pairs if p[0] != p[1]}; frac_und = len(und) / math.comb(NS, 2); fr = NPAIR / TOT
    seen = {x for p in pairs for x in p}; adj = collections.defaultdict(set)
    for a, b in pairs: adj[a].add(b); adj[b].add(a)
    todo, comp = [1], {1}
    while todo:
        for y in adj[todo.pop()] - comp: comp.add(y); todo.append(y)
    fact("the sampled pairs connect all sequences", len(comp) == NS == len(seen), D + "survey_pairs_first25272.txt.xz")
    fact("the share of unordered pairs covered by the sample equals the model value 1-(1-p)^2 to within 0.1 point", abs(frac_und - (1 - (1 - fr) ** 2)) < 0.001, D + "survey_pairs_first25272.txt.xz")
    # the text quotes the exact share of the possible pairs at which the network is connected with probability above P_CONN; the grid brackets it (steps of
    # GRID of the possible pairs, from 2%, since the recursion is only stable above about 1% of the pairs) at which the probability of a disconnected random graph is at most 1 - P_CONN
    pnot = {}
    for k in range(20, 1000, GRID):  # stops at the first grid value
        pnot[k] = er_disconnected(NS, k / 1000)
        if pnot[k] <= 1 - P_CONN: break
    first = k; P_DRAW = first / 1000; lo_, hi_ = (first - GRID) / 1000, P_DRAW
    for _ in range(40): mid = (lo_ + hi_) / 2; lo_, hi_ = (mid, hi_) if er_disconnected(NS, mid) > 1 - P_CONN else (lo_, mid)
    xing = hi_  # exact share at which P(connected) first reaches P_CONN
    A.log(f"random graph on {NS} vertices: P(not connected) at {', '.join(f'{k / 10:g}%: {v:.3g}' for k, v in pnot.items())}; first grid value (step {GRID / 10:g}%) with P(not connected) <= {1 - P_CONN:.1e} is {100 * P_DRAW:g}%, exact crossing {100 * xing:.3f}%")
    fact("the random graph of the sequences is connected with probability above the quoted value from the first grid value of the quoted share on, and the grid value before it is not", pnot[first] <= 1 - P_CONN < pnot[first - GRID] and xing <= P_DRAW, f"exact recursion over the component of one vertex, grid steps of {GRID / 10:g}% of the possible pairs (exact crossing {100 * xing:.3f}%)")
    dia = math.sqrt(2 * math.log(NS) / NS); fact("the share of unordered pairs covered by the sample exceeds the diameter-two threshold", frac_und > dia, "sqrt(2 ln n / n)")
    two_ = {frozenset((a, b)) for v in adj.values() for a in v for b in v if a != b}; npair_ = math.comb(NS, 2); fact("every pair of sequences is sampled or shares a sequence sampled with both", len(und | two_) == npair_, D + "survey_pairs_first25272.txt.xz")
    need(G, [A.LETTER], f"In the pairs we sampled this holds for all {npair_:,} pairs of sequences: {len(und):,} are aligned directly and the other {len(two_ - und):,} share at least one sequence aligned to both.", D + "survey_pairs_first25272.txt.xz")
    # ---- survey parameters (impg 0.3.4 query of the survey tables)
    SB = "scripts/phr_flank5mb/fig1a/fig1a_table_tl.sbatch"; hops = int(g(SB, r"-x -m (\d+) --min-identity")); ident = float(g(SB, r"--min-identity ([\d.]+) ")); lmin = int(g(SB, r"-l (\d+)"))
    tl = int(g(D + "fig1atl10c.2972807.extract.txt", r"\+ TL=(\d+)")); fact("the transitive length of the table file name, the log and the first argument of the survey script agree", f"l{tl}-o{lmin}" in SURV and tl == int(g(D + "fig1atl10c.2972807.extract.txt", r"min-transitive-len (\d+)")), SURV)
    wf_p = int(g("README.md", r"\$WFMASH (\d+) inf")); ivr = g(D + "fig1atl10c.2972807.extract.txt", r"^impg ([\d.]+)$")
    M = list(windows(A, SURV)); QW = list(windows(A, SURVQ)); width = collections.Counter(e - s for _, s, e, _ in M).most_common(1)[0][0]
    short = sorted(c for c, s, e, _ in M if e - s < tl); NW = len(M) - len(short); qper = collections.Counter(c for c, *_ in QW)
    fact("each chromosome has the same number of q-end windows in the second survey table", len(set(qper.values())) == 1 and len(qper) == len(chroms), SURVQ)
    # ---- end concentration against the segmental-duplication null (scripts/ci/end_concentration_sd_null.py) and the profile test (end_profile_crosscorr.py)
    SD = "scripts/ci/end_concentration_sd_null.py"
    with tempfile.TemporaryDirectory() as t:
        Path(f"{t}/sd.bed").write_text(A.raw(D + "chm13v2.0_SD.cols1-4.bed.xz")); sd = script(A, SD, "--sd", f"{t}/sd.bed")
    # where the shared windows away from the ends lie: acrocentric short arm (up to the acen bands), in or within 2 Mb of the acen bands, rest
    WT, SDB = "data/hprc25272-wf.CHM13.100kb-xm5-id098-l10000-o3000.tsv.gz", "data/audit_sources/survey/chm13v2.0_SD.cols1-4.bed.xz"
    cen, sdi, wl, end_of = {}, collections.defaultdict(list), [], collections.defaultdict(int)
    for f in (l.split() for l in open(A.ROOT / CYT)):
        if f[4] == "acen": x = cen.get(f[0], (10**9, 0)); cen[f[0]] = (min(x[0], int(f[1])), max(x[1], int(f[2])))
    with lzma.open(A.ROOT / SDB, "rt") as fh:
        for f in (l.split("\t") for l in fh):
            if f[3].split(":")[0] != f[0]: sdi[f[0]].append((int(f[1]), int(f[2])))
    with gzip.open(A.ROOT / WT, "rt") as fh:
        next(fh)
        for f in (l.rstrip("\n").split("\t") for l in fh):
            c, s0, e0 = f[0].split("#")[-1], int(f[1]), int(f[2]); end_of[c] = max(end_of[c], e0)
            if c != "chrM" and e0 - s0 >= 10000 and any(x.rsplit("-", 1)[0] not in (c, "chrUn") and int(x.rsplit("-", 1)[1]) >= 47 for x in (f[7].split(",") if len(f) > 7 and f[7] else [])): wl.append((c, s0, e0))
    away = [w for w in wl if w[1] >= 10**6 and w[2] <= end_of[w[0]] - 10**6]; PC = 2; cl = collections.Counter(); xy = collections.Counter(); half = 0; XYR = [(f[0], int(f[1]), int(f[2]), f[3]) for f in (l.split() for l in A.raw("data/chm13-annotations.bed").splitlines()) if f[3].startswith(("PAR", "XTR"))]
    for c, s0, e0 in away:
        k = "acro" if c in ("chr13", "chr14", "chr15", "chr21", "chr22") and e0 <= cen[c][0] else "cen" if s0 < cen[c][1] + PC * 10**6 and e0 > cen[c][0] - PC * 10**6 else "rest"
        cl[k] += 1; last = s0; cv = 0
        for n in {x[3][:3] for x in XYR if k == "rest" and x[0] == c and s0 < x[2] and e0 > x[1]}: xy[n] += 1
        for a, b in sorted((max(a, s0), min(b, e0)) for a, b in sdi[c] if a < e0 and b > s0):
            a = max(a, last)
            if b > a: cv += b - a; last = b
        half += cv >= 0.5 * (e0 - s0)
    fact("the shared windows and those within 1 Mb of an end are those of the null script", (len(wl), len(wl) - len(away)) == tuple(map(int, re.search(r"haplotypes\) (\d+); shared at an end (\d+)", sd).groups())), WT)
    need(G, both, f"ost shared windows lie elsewhere: of the {len(away)} beyond {round(10**6 / 1e6)} Mb of a chromosome end, {cl['acro']} lie on the acrocentric short arms outside the centromere (cytogenetic bands), another {cl['cen']} in or within {PC} Mb of a centromere, and {cl['rest']} in the rest of the genome, {sum(xy.values())} of them in regions that chromosomes X and Y share ({xy['XTR']} in the X-transposed region and {xy['PAR']} in PAR1). Inter-chromosomal segmental duplications cover at least half of {half} of the {len(away)}", f"{WT}, {CYT}, {SDB}")
    fact("the output of the null script equals the committed output", sd.strip() == A.raw("scripts/ci/end_concentration_sd_null.txt").strip(), "scripts/ci/end_concentration_sd_null.txt")
    nw, nend, fend, hmin, nsh, nshe, fsh = re.search(r"windows (\d+), at an end (\d+) \(([\d.]+)\); shared \(>= \d+ other chromosome, >= (\d+) haplotypes\) (\d+); shared at an end (\d+) = ([\d.]+)", sd).groups()
    nw, nend, hmin, nsh, nshe = map(int, (nw, nend, hmin, nsh, nshe)); fend, fsh = float(fend), float(fsh)
    ex = re.findall(r"expected share of shared windows at an end ([\d.]+) \((\d+)% ([\d.]+)-([\d.]+)\); observed ([\d.]+); enrichment ([\d.]+)x; one-sided p ([\d.]+) \((\d+) permutations\)", sd)
    (e1, lvl, lo1, hi1, ob, enr, pv, nperm), (e2, *_) = ex[0], ex[1]
    bs_n, bs_b, bs_r, bs_l, bs_lo, bs_hi = re.search(r"bootstrap over (\d+) chromosomes \((\d+) replicates\): observed / expected share ([\d.]+), (\d+)% ([\d.]+)-([\d.]+)", sd).groups(); fact("the bootstrap ratio is the enrichment of the permutation test, and its interval excludes 1", abs(float(bs_r) - float(enr)) < 0.01 and float(bs_lo) > 1, SD)
    nperm = int(nperm); edges = [float(x) for x in re.search(r"null within inter-chromosomal SD density classes \[([^\]]*)\]", sd).group(1).split(",")]
    endmb = float(g(SD, r'"--end-mb", type=float, default=([\d.]+)')); fact("the script defaults are the survey definitions: windows reached by this many haplotypes, same window size, same minimum window length", hmin == int(g(SD, r'"--min-haps", type=int, default=(\d+)')) and nw == NW and len(short) == int(re.search(r"dropped (\d+) windows", sd).group(1)), SD)
    fact("the windows within the end distance, the shared windows and those at an end add up", abs(nend / nw - fend) < 5e-5 and abs(nshe / nsh - fsh) < 5e-5 and abs(float(ob) - fsh) < 5e-5, SD)
    CC = "scripts/ci/end_profile_crosscorr.py"; cc = {h: script(A, CC, *(["--min-haps", str(h)] if h != hmin else [])) for h in (hmin, *ALT_HAPS)}
    fact("the output of the profile script equals the committed output", cc[hmin].strip() == A.raw("scripts/ci/end_profile_crosscorr.txt").strip(), "scripts/ci/end_profile_crosscorr.txt")
    sm = {h: tuple(map(int, re.search(r"SUMMARY: (\d+) ends tested; (\d+) share the reference profile \(circular-shift p < [\d.]+\); (\d+) without sharing in the span; (\d+) with sharing but not significant", o).groups())) for h, o in cc.items()}
    tested, same, nosh, nsig = sm[hmin]; span = float(g(CC, r'"--span-mb", type=float, default=([\d.]+)')); alpha = g(CC, r'"--alpha", type=float, default=([\d.]+)'); nwin = int(re.search(r"= (\d+) windows", cc[hmin]).group(1))
    ns = {m.group(1): int(m.group(3)) for m in re.finditer(r"^(\w+)\t[\d.]+\t[\d.]+\t(\d+)\t(\d+)\tnot significant$", cc[hmin], re.M)}
    fact("the span in windows is the span in Mb over the window width, the q-end table supplies as many windows, and the two ends without a significant profile are 3p and 6p", nwin * width == round(span * 1e6) == qper[chroms[0]] * width and set(ns) == {"3p", "6p"}, CC)
    fact("the shared-window threshold is about a tenth of the input sequences", round(100 * hmin / NS) == 10, SD)
    # ---- PHR lengths (Fig. 1b)
    lens = sorted(flen[s] for s in phr); NE = sum(x == FL for x in lens); acro = {l.split("\t")[0] for l in A.raw(CYT).splitlines() if l.split("\t")[4] == "stalk"}
    edge = collections.Counter("acrocentric short arms" if r["self_chr"] in acro and r["arm"] == "parm" else "Xp and Yp" if r["self_chr"] in ("chrX", "chrY") and r["arm"] == "parm" else "other ends" for r in calls if flen[r["seq"]] == FL)
    R1B = "submission/scripts/figures/make_fig1b_lengths.R"; binw, swin = int(g(R1B, r"^binwidth_kbp <- (\d+)")), int(g(R1B, r"^search_window_kbp <- (\d+)")); nbin = sum(x >= (swin - binw) * 1000 for x in lens)
    fact("the flank length of the Fig. 1b script is the flank length of the call", swin * 1000 == FL, R1B)
    # ---- 5 Mb flanks of the 1,110 saturated PHRs (scripts/phr_flank5mb/sat5mb/m8_numbers.py logic)
    sat = A.tsv(D + "sat1110.calls.tsv.xz"); fl5 = {l.split("\t")[0]: int(l.split("\t")[1]) for l in A.raw(D + "sat1110_flank5mb_lengths.tsv.xz").splitlines()}; MB5 = max(fl5.values())
    fkey = lambda n: (lambda m: (m[1], m[4], m[5], m[2] if m[5] == "p" else m[3]))(re.match(r"(.+):(\d+)-(\d+)_(chr\w+)_([pq])arm$", n))  # the telomere end of a flank is the same in the 500 kb and the 5 Mb flank
    fact("the flanks of the 5 Mb call are the flanks whose PHR reaches the end of the 500 kb flank", {fkey(r["seq"]) for r in sat} == {fkey(s) for s in phr if flen[s] == FL} and set(fl5) == {r["seq"] for r in sat}, D + "sat1110.calls.tsv.xz")
    ga = lambda r: "acro" if r["self_chr"] in acro and r["arm"] == "parm" else "xy" if r["self_chr"] in ("chrX", "chrY") and r["arm"] == "parm" else "other"
    s5 = collections.defaultdict(list)
    for r in sat: s5[ga(r)].append((int(r["region_end"]) - int(r["region_start"]), int(r["region_end"]) >= min(MB5, fl5[r["seq"]]) - WIN))
    # ---- CHM13 PHRs without acrocentric short arms and PARs
    par = [l.split("\t") for l in A.raw("data/chm13-annotations.bed").splitlines() if l.split("\t")[3].startswith("PAR") and l.split("\t")[0] == "chrX"]
    ch = [(r[0], int(r[1]), int(r[2]), r[3].strip()) for r in (l.split("\t") for l in A.raw("data/chm13.phrs.final.bed").splitlines())]
    keep = [x for x in ch if not (x[0] in acro and x[3].endswith("_p")) and not any(x[0] == p[0] and x[1] < int(p[2]) and x[2] > int(p[1]) for p in par)]
    par2 = next(int(p[2]) - int(p[1]) for p in par if p[3] == "PAR2"); medk = st.median(b - a for _, a, b, _ in keep)
    # ---- the exclusions
    WE = "paper_prep/_brainstorming/wrong_ends/"; we = A.tsv(WE + "wrong_ends.tsv"); gr = {r["flank"]: r["group"] for r in A.tsv(WE + "groups.tsv")}
    grp = collections.defaultdict(list)
    for r in we: grp[r["group"]].append(r)
    ctl = grp[next(k for k in grp if k.startswith("Controls"))]; chim = grp[next(k for k in grp if k.startswith("Scaffolding"))]
    cause = {k: len(v) for k, v in grp.items() if not k.startswith(("Controls", "Scaffolding"))}; rem = A.raw(D + "remove33.txt").split(); NX = len(rem)
    fact("the 33 removed flanks are the flanks of the three causes and the chimeras, and they are the flanks missing from the final call", set(rem) == {f for f, k in gr.items() if not k.startswith("Controls")} and not set(rem) & set(arm) and N == NF - NX, D + "remove33.txt, " + WE + "groups.tsv")
    inside = [r for k, v in grp.items() if k in cause for r in v]; NIN = len(inside); jk = [float(r["join_kb_after_telomere"]) for r in inside]
    fact("no ONT read crosses the join of any flank of the three causes, and the controls are crossed by the reads", all(r["cross_ont"] == "0" for r in inside) and all(int(r["cross_ont"]) > 0 for r in ctl), WE + "wrong_ends.tsv")
    cc_ = lambda k: [int(r["cross_ont"]) for r in k]
    shortp = int(re.search(r"Short outer piece \(< (\d+) kb\)", " ".join(grp)).group(1))
    # chimeras: contig lengths, N runs, alignments (chimera_contigs.tsv), telomere repeat before the gap (telomere_blocks.tsv)
    chi = A.tsv(D + "chimera_contigs.tsv"); byc = collections.defaultdict(list)
    for r in chi: byc[r["flank_contig"]].append(r)
    c18, c3, cX = byc["JBKABS010000018.1"], byc["CM094434.1"], byc["JBHDVO010000052.1"]
    fact("the three chimeras of the table are the three contigs of the chimera file", {re.search(r"#([^#:]+):", r["flank"]).group(1) for r in chim} == {k for k in byc}, WE + "wrong_ends.tsv, " + D + "chimera_contigs.tsv")
    c18c = next(r for r in c18 if r["chm13_chromosome"].endswith("chr18")); cXc = next(r for r in c18 if r["chm13_chromosome"].endswith("chrX"))
    runs18 = sorted({(int(r["n_run_start"]), int(r["n_run_end"])) for r in c18}); jun = next(x for x in runs18 if x[1] == int(cXc["alignment_start"]))  # the N run that ends where the chrX alignment starts
    end18 = int(c18[0]["contig_length"]) - int(c18[0]["terminal_telomere_end_bp"]); piece = end18 - jun[1]
    hap = lambda contig: [re.match(r"(\w+)#(\d)#", r["flank"]).groups() for r in chim if f"#{contig}:" in r["flank"]][0]
    tb = {(r["flank"], r["dist_from_telomere"]): r for r in A.tsv("paper_prep/_brainstorming/flank_joins_karyoscope/telomere_blocks.tsv")}
    def tel_before_gap(contig):  # TTAGGG bases of the telomere block that ends within 100 bp before the N run
        L_ = int(byc[contig][0]["contig_length"]); s0 = int(byc[contig][0]["n_run_start"])
        b = [r for (f, d), r in tb.items() if f"#{contig}:" in f and 0 <= s0 - (L_ - int(d)) < 100]; assert len(b) == 1, (contig, len(b)); return int(b[0]["length"]) * float(b[0]["share_TTAGGG"])
    t3, tX = tel_before_gap("CM094434.1"), tel_before_gap("JBHDVO010000052.1")
    t2t = {r["flank"]: r["hprc_t2t_level"] for r in A.tsv("scripts/phr-detection/flank_joins_read_check.tsv")}; lv = collections.Counter(t2t[r["flank"]] for r in inside)
    fact("none of the 30 flanks with a join inside the flank is a gapless T2T contig, and 24 are T2T scaffolds (the table lacks the three chimeras)", lv["contig"] == 0 and lv["scaffold"] == 24, "scripts/phr-detection/flank_joins_read_check.tsv")
    # ---- PHR call sensitivity and alignment-free call
    sw = collections.defaultdict(dict)
    for r in A.tsv("scripts/cladistics/phr_call_threshold_sensitivity.final33.tsv"): sw[r["variant"]][r["value"]] = int(r["n_phrs"])
    stop, lim, dch = sw["SWEEP_CONSECUTIVE_STOP"], sw["SWEEP_FLANK_LIMIT"], sw["SWEEP_MIN_DIFF_CHRS"]
    km = A.tsv(D + "kmer_kfinal33.call.tsv.xz"); both_ = sum(int(r["mash_len"]) > 0 and int(r["paper_len"]) > 0 for r in km); monly = [r for r in km if int(r["mash_len"]) > 0 and int(r["paper_len"]) == 0]
    fact("the alignment-free call covers the 18,794 flanks of the final call, and every flank with an alignment PHR has an alignment-free PHR", len(km) == N and sum(int(r["paper_len"]) > 0 for r in km) == NP == both_, D + "kmer_kfinal33.call.tsv.xz")
    m8 = [r for r in monly if r["arm"] == "chr8q"]; p8 = collections.Counter(c for r in m8 for c in r["mash_partners"].split(",") if c != "chr8")
    fact("the partners of the chr8q flanks that only the alignment-free call finds are three chromosomes", len(p8) == 3, D + "kmer_kfinal33.call.tsv.xz")
    # ---- survey: PHR-free arms, chr5 q-end, per-arm partners
    free = sorted(ALL - ARMS, key=lambda a: (int(re.sub(r"\D", "", a)) if re.sub(r"\D", "", a) else 99, a)); Lc = {}
    for c, s, e, p in M: Lc[c] = max(Lc.get(c, 0), e)
    def terminal(a):  # partner chromosomes (chrUn too) in the terminal 500 kb of an arm at one haplotype
        c = a[:-1]; w = [r for r in M if r[0] == c and r[1] < FL] if a[-1] == "p" else [r for r in QW if r[0] == c and r[2] > Lc[c] - FL]
        assert len(w) * width == FL, (a, len(w)); return {k for r in w for k in r[3] if k != c}
    need(G, (P,), f"The remaining {W[len(free)]} arms ({', '.join(free)}) contained no PHR under our detection criteria", CALLS)
    fact("none of the arms without PHRs has a partner chromosome in its terminal 500 kb in the survey table, at one haplotype", all(not terminal(a) for a in free), f"{SURV}, {SURVQ}")
    last2 = [r for r in M if r[0] == "chr5"][-2:]; c5 = [sum(1 for k, v in r[3].items() if k not in ("chr5", "chrUn") and v >= HAP_INSET) for r in last2]
    fact("the last two windows of chr5 each have the same number of partner chromosomes", len(set(c5)) == 1, SURV)
    cb = [x.strip() for x in g("submission/scripts/figures/make_fig1a_genomewide.R", r"^count_breaks <- c\((.*Inf)\)$").split(",")]
    # ---- release v1.3.2 (letter summary)
    rel = A.raw("data/pedigree_v1.3.2/README.md"); rows_ = [[c.strip() for c in l.strip("|").split("|")] for l in rel.splitlines() if re.match(r"\| (changes in|short-read calls|repeat lengths|children's|one homopolymer|calls of both|all) ", l)]
    chg = int(rows_[-1][-1].replace(",", "")); fact("the change counts of the release table add up to the total", sum(int(r[-1].replace(",", "")) for r in rows_[:-1]) == chg, "data/pedigree_v1.3.2/README.md")
    # ---- editorial table
    ED = Path("submission/fig/ExtendedDataFigures/tif"); ntif = len(list((A.ROOT / ED).glob("*.tif"))); tex = (A.ROOT / P).read_text(); ed_part = tex[tex.index("\\section*{Extended Data Figure Legends}"):]
    ned = len(set(re.findall(r"\\label\{fig:(ed\d+)\}", ed_part))); ntb = len(re.findall(r"\\begin\{table\*?\}", tex[tex.index("\\section*{Extended Data Tables}"):])); xl = (A.ROOT / "submission/source_data/Source_Data_Fig2.xlsx").stat().st_size
    fact("every Extended Data figure and table of the paper has a .tif", ntif == ned + ntb and len(list((A.ROOT / ED).glob("ED_Table*.tif"))) == ntb, ED.as_posix())
    TC = "submission/paper_tracked_changes.pdf"; pdfi = subprocess.run(["pdfinfo", str(A.ROOT / TC)], capture_output=True, text=True, check=True).stdout; txt = subprocess.run(["pdftotext", str(A.ROOT / TC), "-"], capture_output=True, text=True, check=True).stdout
    npg = int(re.search(r"^Pages:\s+(\d+)", pdfi, re.M).group(1)); nund = txt.count("??"); built = datetime.datetime.strptime(re.search(r"^CreationDate:\s+\w+ (\w+ +\d+ [\d:]+ \d+)", pdfi, re.M).group(1), "%b %d %H:%M:%S %Y").date().isoformat()
    ldv = g("submission/make_tracked_changes.sh", r"latexdiff ([\d.]+) from conda-forge")
    A.log(f"tracked-changes PDF: {npg} pages, {nund} '??' in the text, created {built}")

    A.log(f"survey: final call {N} flanks, {NP} PHRs on {len(ARMS)} of {len(ALL)} arms, PHR-free arms {free}; candidate flanks {NF} on {len(fai_arms)} arms, flank length {FL}")
    A.log(f"survey: {NS} sequences = {NH} haplotypes + {n13} CHM13 + {n38} GRCh38, {len(ind)} individuals, {n29} without a production-table label, superpopulations {dict(sup)}")
    A.log(f"survey: {NPAIR} sampled ordered pairs of {TOT} ({100 * fr:.2f}%), {len(und)} distinct unordered pairs of {math.comb(NS, 2)} ({100 * frac_und:.2f}%), model {100 * (1 - (1 - fr) ** 2):.2f}%, diameter-two threshold {100 * dia:.2f}%")
    A.log(f"survey: impg {ivr}, -m {hops} identity {ident} -l {lmin} transitive length {tl}, wfmash -p {wf_p}, window {width} bp, {len(M)} windows of which {len(short)} shorter than {tl} bp ({short}), {len(QW)} q-end windows, {qper[chroms[0]]} per chromosome")
    A.log(f"survey: SD null {nw} windows, {nend} within {endmb} Mb of an end ({fend}), {nsh} shared, {nshe} shared at an end ({fsh}), expected {e1} ({lvl}% {lo1}-{hi1}), enrichment {enr}x, p {pv}, {nperm} permutations, class edges {edges}, any-SD expected {e2}")
    A.log(f"survey: profile test at {hmin} haplotypes {sm[hmin]} (tested, same profile, no sharing, not significant), not significant ends {ns}, at {ALT_HAPS} haplotypes {[sm[h] for h in ALT_HAPS]}, span {span} Mb = {nwin} windows")
    A.log(f"survey: PHR lengths median {st.median(lens)} mean {st.mean(lens):.0f}, {NE} at the flank edge by group {dict(edge)}, {nbin} of at least {(swin - binw) * 1000} bp; 5 Mb call {len(sat)} flanks, groups { {k: (len(v), st.median(x for x, _ in v), sum(e for _, e in v)) for k, v in s5.items()} }")
    A.log(f"survey: CHM13 PHRs {len(ch)}, {len(keep)} without acrocentric short arms and PARs, total {sum(b - a for _, a, b, _ in keep)} bp, median {medk}, PAR2 {par2} bp (ratio {par2 / medk:.2f})")
    A.log(f"survey: exclusions {NX} = causes {cause} + {len(chim)} chimeras, {NIN} with a join inside the flank at {min(jk)}-{max(jk)} kb (median {st.median(jk)}), controls {len(ctl)} with {min(cc_(ctl))}-{max(cc_(ctl))} ONT reads, T2T levels of the {NIN} {dict(lv)}; 18q chimera aligned {c18c['alignment_start']}-{c18c['alignment_end']} to chr18, junction N run {jun}, end {end18}, piece {piece}; TTAGGG bp before the gap {t3:.0f} and {tX:.0f}")
    A.log(f"survey: alignment-free call {len(km)} flanks, both {both_}, only alignment-free {len(monly)}, chr8q {len(m8)} with partners {dict(p8)}, mash length {min(int(r['mash_len']) for r in m8)}-{max(int(r['mash_len']) for r in m8)}; chr5 q-end partners at >= {HAP_INSET} haplotypes in the last two windows {c5}; release changes {chg}")
    A.log(f"survey: {ntif} tif files, {ned} Extended Data figures and {ntb} tables, Source_Data_Fig2.xlsx {xl} bytes, tracked-changes PDF {npg} pages, {nund} '??', created {built}, latexdiff {ldv}")
    # =============================== paper: abstract and introduction
    need(G, [P], f"approach to {NA_} near-complete human assemblies", CALLS); need(G, [P], f"occur on {len(ARMS)} of {len(ALL)} chromosome arms", CALLS)
    need(G, [P], f"The {W[len(acro)]} acrocentric chromosomes ({', '.join(c.removeprefix('chr') for c in sorted(acro, key=lambda c: int(c[3:])))})", "data/chm13v2.0_cytobands_allchrs.bed (stalk bands)")
    need(G, [P], f"for {NI} individuals from {W[len(sup)]} superpopulations", "data/hprcv2.sample_superpopulation.tsv")
    need(G, both, f"compare the {NA_} assemblies with one another, without a reference", D + "survey_sequences.txt.xz")
    # ends that match the control profile and share only in the window next to the telomere, counted from the survey tables
    pw_ = collections.defaultdict(dict); WP, WQ = "data/hprc25272-wf.CHM13.100kb-xm5-id098-l10000-o3000.tsv.gz", "data/hprc25272-wf.CHM13.100kb-xm5-id098-l10000-o3000-qend.tsv.gz"; part_ = lambda f, c: len({x for x, k in (q.rsplit("-", 1) for q in f[7].split(",")) if x not in (c, "chrUn") and int(k) >= hmin}) if len(f) > 7 and f[7] else 0
    for fn_, arm_ in ((WP, "p"), (WQ, "q")):
        rw_ = [l.split("\t") for l in A.raw(fn_).splitlines() if not l.startswith("chrom")]; sz_ = collections.defaultdict(int)
        for f in rw_: sz_[f[0]] = max(sz_[f[0]], int(f[2]))
        for f in rw_: k_ = int(f[1]) // width if arm_ == "p" else (sz_[f[0]] - int(f[1])) // width - 1; c_ = f[0].split("#")[-1]; pw_[c_.removeprefix("chr") + arm_].update({k_: part_(f, c_)} if k_ < nwin else {})
    okp = [l.split("\t") for l in cc[hmin].splitlines() if l.endswith("\tsame profile")]; first = [r[0] for r in okp if {k for k, v in pw_[r[0]].items() if v} == {0}]
    fact("the partner chromosomes counted here in the window next to the telomere and at most in the span are those of the profile script", len(okp) == same and all((pw_[r[0]][0], max(pw_[r[0]].values())) == (int(r[3]), int(r[4])) for r in okp), f"{WP}, {WQ}, {CC}")
    need(G, [L], f"{W[len(first)].capitalize()} of the {same} ({', '.join(first[:-1])} and {first[-1]}) share sequence only in the first {width // 1000} kb", f"{WP}, {WQ}"); fact("in all matching ends but one every window with sharing lies in the first 300 kb", sum(max(k for k, v in pw_[r[0]].items() if v) > 2 for r in okp) == 1, f"{WP}, {WQ}")
    # =============================== paper: results, the survey
    pct1 = rnd(100 * fr, 1)
    need(G, [P], f"We aligned {comma(NPAIR)} sampled ordered pairs ({pct1}% of all possible) from a {NS}-sequence whole-genome set comprising {NH} HPRCv2 haplotypes plus CHM13v2.0 and GRCh38", D + "survey_pairs_first25272.txt.xz")
    need(G, [P], f"for each non-overlapping {width // 1000} kb CHM13 window we queried the indexed alignments and followed up to {W[hops]} alignment hops", SB)
    need(G, [P], f"The {rnd(100 * fend, 1)}% of {width // 1000} kb windows that lie within {endmb:g} Mb of a chromosome end hold {rnd(100 * fsh)}% of the windows that share sequence with another chromosome, {rnd(float(enr), 1)} times the share expected from their density of inter-chromosomal segmental duplications ({bs_l}% interval {rnd(float(bs_lo), 1)}-{rnd(float(bs_hi), 1)} from a bootstrap over chromosomes, Methods)", SD)
    need(G, [P], f"{same} of the {tested - nosh} ends that share sequence with another chromosome within {span:g} Mb of the telomere match it (correlation with the control profile against circular shifts, p < {alpha}, Methods), {len(first)} of them with sharing in the first {width // 1000} kb only, and the two exceptions reach {W[ns['6p']]} (6p) and {W[ns['3p']]} (3p) partner chromosomes", CC)
    need(G, [P], f"The remaining {nosh} ends share no sequence above this threshold, and the {W[len(free)]} arms without PHRs (below) share none in their terminal {FL // 1000} kb even at a single haplotype", CC)
    need(G, [P], f"Applying this approach to {NA_} near-complete assemblies, we identified {comma(NP)} PHRs on {len(ARMS)} of the {len(ALL)} chromosome arms", CALLS)
    need(G, [P], f"We extracted the {FL // 1000} kb flank inward from each telomere", D + "telo_500kb_trimmed.fai.cols1-2.tsv.xz")
    win, pid, mcount, mstop = WIN, float(g(XTR, r"--min-identity ([\d.]+)")), int(g(XTR, r"--min-count (\d+)")), int(g(XTR, r"--min-consecutive-stop (\d+)"))
    need(G, [P], f"the last {win // 1000} kb window that contained at least {W[mcount]} alignments", XTR); need(G, [P], f"\\geq {rnd(100 * pid)}% identity, bridging up to {W[mstop - 1]} windows", XTR)
    need(G, [P], f"within the {FL // 1000} kb flank for {comma(NP - NE)} of the {comma(NP)} PHRs", CALLS)
    need(G, [P], f"(all {comma(NP)} PHRs, median {rnd(st.median(lens) / 1000)} kb, mean {rnd(st.mean(lens) / 1000)} kb", CALLS)
    need(G, [P], f"The other {comma(NE)} PHRs reach the end of the flank, {edge['acrocentric short arms']} on the acrocentric short arms, {edge['Xp and Yp']} on Xp and Yp and {edge['other ends']} on other ends", CALLS)
    need(G, [P], f"On {MB5 // 10 ** 6} Mb flanks the acrocentric short-arm PHRs reach a median of {rnd(st.median(x for x, _ in s5['acro']) / 1e6, 1)} Mb, {sum(e for _, e in s5['acro'])} of {len(s5['acro'])} up to the end of the flank, and the Xp and Yp PHRs end at a median of {rnd(st.median(x for x, _ in s5['xy']) / 1e6, 2)} Mb", D + "sat1110.calls.tsv.xz")
    need(G, [P], f"summed their lengths ({len(keep)} PHRs, {rnd(sum(b - a for _, a, b, _ in keep) / 1e6, 2)} Mb, median {rnd(medk / 1000)} kb)", "data/chm13.phrs.final.bed, data/chm13-annotations.bed")
    need(G, [P], f"the {len(keep)} PHRs total {rnd(sum(b - a for _, a, b, _ in keep) / 1e6, 2)} Mb of subtelomeric sequence, with the median PHR about a {A.ORD[round(par2 / medk)]} the length of PAR2", "data/chm13.phrs.final.bed, data/chm13-annotations.bed")
    # =============================== paper: Fig. 1 legend
    need(G, [P], f"comprising {NH} HPRCv2 haplotypes, CHM13 and GRCh38", D + "survey_sequences.txt.xz")
    need(G, [P], f"a track of {width // 1000} kb windows coloured by the number of distinct partner chromosomes reached elsewhere in the pangenome ({cb[0]} to {cb[-2]} or more)", "submission/scripts/figures/make_fig1a_genomewide.R")
    need(G, [P], f"(which shares with {c5[0]} other chromosomes in at least {HAP_INSET} haplotypes in each of its last two windows)", SURV)
    need(G, both, f"over at least {lmin // 1000} kb", SB)
    need(G, [P], f"The {W[len(free)]} arms without PHRs in b show no partner in their terminal {FL // 1000} kb in a", f"{SURV}, {SURVQ}")
    need(G, [P], f"per {binw} kb length bin", R1B)
    need(G, [P], f"The last column ({swin}+) holds the {comma(nbin)} PHRs of {swin - binw} kb or more, among them the {comma(NE)} that reach the edge of the {FL // 1000} kb input flank", CALLS)
    for t in ("\\put(0.5,50)", "\\put(0.5,39)", "\\put(0.5,40)", "scale=1,abs,unit=1pt", "\\put(-6,264.5)", "\\put(149,264.5)", "\\put(-6,127.8)"): A.exempt(P, t, X[4])
    # =============================== paper: Methods, whole-genome implicit pangenome survey
    need(G, [P], f"The dataset comprised {NH} haplotype-resolved HPRCv2 assemblies from {NI} individuals plus CHM13v2.0, for {NA_} near-complete assemblies", "data/hprcv2.sample_superpopulation.tsv, " + D + "survey_sequences.txt.xz")
    need(G, [P], f"for the {n29} individuals without one there", "data/hprcv2.sample_superpopulation.tsv"); A.exempt(P, "HPRC release 2", X[1])
    need(G, [P], f"({sup['AFR']} AFR, {sup['AMR']} AMR, {sup['EAS']} EAS, {sup['EUR']} EUR and {sup['SAS']} SAS individuals)", "data/hprcv2.sample_superpopulation.tsv")
    need(G, [P], f"giving {NS} input sequences", D + "survey_sequences.txt.xz")
    need(G, [P], f"(\\texttt-p {wf_p} -P inf) to align {comma(NPAIR)} sampled ordered target-query pairs, representing {pct1}% of the {comma(TOT)} ({NS} squared) possible ordered pairs", "README.md step 1, " + D + "survey_pairs_total_lines.txt")
    need(G, [P], f"the network of {NS} sequences is connected with near-certainty (probability above {100 * P_CONN:g}%) once about {100 * xing:.1f}% of the possible pairs are drawn", "exact random-graph recursion")
    sub35 = re.search(r"once about ([\d.]+)\\% of the possible pairs", subprocess.run(["git", "-C", str(A.ROOT), "show", "cc7921d:submission/paper.tex"], check=True, capture_output=True, text=True).stdout)[1]  # value of the submitted Methods
    pr = (A.ROOT / "response/PEER_REVIEW.md").read_text().split("Minor points\n", 1)[1]; mn = []
    for l in pr.splitlines():
        m = re.match(r"(\d+)\. ", l)
        if not m: break
        mn.append(int(m[1]))
    runs_ = []
    for k in mn:
        if runs_ and k == runs_[-1][1] + 1: runs_[-1][1] = k
        else: runs_.append([k, k])
    rs_ = [f"{a}" if a == b else f"{a} to {b}" for a, b in runs_]
    need(G, [L], f"The report we received numbers the minor points {', '.join(rs_[:-1])} and {rs_[-1]}, and we answer each of them below under its number", "response/PEER_REVIEW.md (Referee #1 minor points)")
    need(G, [L], f"The model reaches a connection probability of {100 * P_CONN:g}% at {100 * xing:.1f}% of the possible pairs, not at the {sub35}% we wrote, and we corrected Methods", "exact random-graph recursion")
    need(G, both, f"sampling {pct1}% of the ordered pairs connects about {rnd(100 * frac_und)}% of the unordered sequence pairs", D + "survey_pairs_first25272.txt.xz")
    need(G, [P], f"twice the natural logarithm of {NS} to {NS}, about {rnd(100 * dia)}%", "sqrt(2 ln n / n)")
    need(G, [P], f"in non-overlapping {width // 1000} kb windows spanning CHM13, following at most {W[hops]} transitive alignment hops at a minimum estimated identity of {rnd(100 * ident)}%", SB)
    need(G, [P], f"from an alignment of at least {tl // 1000} kb and keeping sequences reached over at least {lmin // 1000} kb", SB)
    need(G, [P], f"reached by at least {hmin} haplotypes ({rnd(100 * hmin / NS)}%), and asked what share of the {nsh} shared windows lies within {endmb:g} Mb of a chromosome end ({nshe}, {rnd(100 * fsh, 1)}%, against {nend} of {comma(nw)} windows, {rnd(100 * fend, 1)}%)", SD)
    need(G, [P], f"We left out the last window of {' and '.join(sorted(set(re.findall(r'(chr\d+):', sd)), key=lambda c: int(c[3:])))}, shorter than {tl // 1000} kb, which the survey cannot query with a {tl // 1000} kb minimum transitive length", SD)
    ed = lambda i: f"{min(edges[i], 1):g}"
    need(G, [P], f"we permuted the shared label {comma(nperm)} times among windows of the same inter-chromosomal segmental-duplication density class (CHM13v2.0 duplication annotation, partner on another chromosome, with covered fraction below {ed(1)}, {ed(1)}-{ed(2)}, {ed(2)}-{ed(3)}, {ed(3)}-{ed(4)}, {ed(4)}-{ed(5)} and {ed(5)}-{ed(6)})", SD)
    need(G, [P], f"The expected share at the ends is {rnd(100 * float(e1), 1)}%, and with classes of any duplication it is {rnd(100 * float(e2), 1)}%. Because neighbouring windows are not independent, we resampled the {bs_n} chromosomes with replacement ({comma(int(bs_b))} replicates), which gives a {bs_l}% interval of {rnd(float(bs_lo), 1)} to {rnd(float(bs_hi), 1)} for the ratio of observed to expected share", SD)
    need(G, [P], f"reached by at least {hmin} haplotypes in each {width // 1000} kb window over the {span:g} Mb next to the telomere", CC)
    need(G, [P], f"for q ends we queried {qper[chroms[0]]} extra windows per chromosome", SURVQ)
    need(G, [P], f"by {A.lit(1, X[4])} to {nwin - 1} windows", CC)
    need(G, [P], f"With a partner chromosome counted at {ALT_HAPS[0]}, {ALT_HAPS[1]} or {ALT_HAPS[2]} haplotypes instead of {hmin}, the profile matches {sm[ALT_HAPS[0]][1]}, {sm[ALT_HAPS[1]][1]} and {sm[ALT_HAPS[2]][1]} of the {tested} ends, and {nsig} of the ends with sharing do not match it at each threshold", CC)
    fact("the ends with sharing but without a significant profile are the same number at every haplotype threshold", {sm[h][3] for h in sm} == {nsig}, CC)
    # =============================== paper: Methods, exclusions and flank extraction
    sv = A.raw(D + "seqtk_version.txt"); need(G, [P], f"seqtk {re.search(r'Version: ([\d.]+)-r(\d+)', sv).group(1)}-r{re.search(r'Version: ([\d.]+)-r(\d+)', sv).group(2)}", D + "seqtk_version.txt")
    need(G, [P], f"classified each contig at least {int(g('scripts/phr-detection/classify_contigs.py', r'default=(\d+),\n\s+help=.Minimum contig length')) // 10 ** 6} Mb long", "scripts/phr-detection/classify_contigs.py")
    need(G, [P], f"retained the {FL // 1000} kb immediately internal to it as the flank", D + "telo_500kb_trimmed.fai.cols1-2.tsv.xz")
    need(G, [P], f"producing {comma(NF)} candidate flanks across the {len(fai_arms)} arms", D + "telo_500kb_trimmed.fai.cols1-2.tsv.xz")
    SC = "scripts/phr-detection/scan_flank_joins.py"; mtel, edg = int(g(SC, r'"--min-tel", type=int, default=(\d+)')), int(g(SC, r'"--edge", type=int, default=(\d+)')); binb, hexn = int(g(SC, r"s\[i:i \+ (\d+)\]")), int(g(SC, r"\* 6 >= (\d+)"))
    need(G, [P], f"(at least {mtel // 1000} kb with at least {rnd(100 * hexn / binb)}% TTAGGG hexamers, at least {edg // 1000} kb from the flank end)", SC)
    need(G, [P], f"cross it with at least {int(g('scripts/phr-detection/join_read_check.py', r'\"--anchor\", type=int, default=(\d+)')) // 1000} kb on each side", "scripts/phr-detection/join_read_check.py")
    need(G, [P], f"We excluded {NX} flanks", D + "remove33.txt")
    need(G, [P], f"In {NIN}, no ONT read crosses the join, {rnd(min(jk))} to {rnd(max(jk))} kb from the terminal telomere (median {rnd(st.median(jk))} kb), whereas {min(cc_(ctl))} to {max(cc_(ctl))} ONT reads cross the N runs of {W[len(ctl)]} control flanks", WE + "wrong_ends.tsv")
    tk = [k for k in cause if k.startswith("Internal")][0]; nk = [k for k in cause if k.startswith("N run")][0]; sk = [k for k in cause if k.startswith("Short")][0]
    A.exempt(P, "telomere-associated repeat 1", X[4])
    need(G, [P], f"in {cause[tk]} an internal telomeric array followed by TAR1", WE + "wrong_ends.tsv"); need(G, [P], f"in {cause[nk]} only a run of Ns marks the join, and in {cause[sk]} a piece shorter than {shortp} kb ending in telomeric repeat follows the join", WE + "wrong_ends.tsv")
    need(G, [P], f"The other {len(chim)} are scaffolding chimeras", WE + "wrong_ends.tsv")
    need(G, [P], f"the chr18q flank of {hap('JBKABS010000018.1')[0]} haplotype {hap('JBKABS010000018.1')[1]} (contig JBKABS010000018.1), whose first {rnd((int(c18c['alignment_end']) - int(c18c['alignment_start'])) / 1e6, 2)} Mb map to chr18 and a terminal {rnd(piece / 1000)} kb ({rnd(jun[1] / 1e6, 2)}-{rnd(end18 / 1e6, 2)} Mb) to chrX PAR1 across a {jun[1] - jun[0]} bp gap of Ns", D + "chimera_contigs.tsv")
    need(G, [P], f"the chr3q flank of {hap('CM094434.1')[0]} haplotype {hap('CM094434.1')[1]} and the chrXq flank of {hap('JBHDVO010000052.1')[0]} haplotype {hap('JBHDVO010000052.1')[1]}", WE + "wrong_ends.tsv")
    TB = "paper_prep/_brainstorming/flank_joins_karyoscope/telomere_blocks.tsv"
    need(G, [P], f"which continue across a {int(c3[0]['n_run_end']) - int(c3[0]['n_run_start'])} bp gap of Ns", D + "chimera_contigs.tsv")
    need(G, [P], f"after {rnd(t3 / 1000)} and", D + "chimera_contigs.tsv, " + TB); need(G, [P], f"and {rnd(tX / 1000)} kb of telomeric repeat", D + "chimera_contigs.tsv, " + TB)
    fact("the three gaps of the chimeras have the same length", len({int(r["n_run_end"]) - int(r["n_run_start"]) for r in c3 + cX} | {jun[1] - jun[0]}) == 1, D + "chimera_contigs.tsv")
    lv = {r["flank"]: r["hprc_t2t_level"] for r in A.tsv("scripts/phr-detection/flank_joins_read_check.tsv")}; ex33 = A.raw(D + "remove33.txt").split(); chim = [k for k in ex33 if k not in lv]
    cl = (lambda keys: [next((r["level"] for f in sorted((A.ROOT / "data/audit_sources/survey/hprc_t2t").glob("*.tsv")) for r in A.tsv("data/audit_sources/survey/hprc_t2t/" + f.name) if r["sequence_id"] == k.split(":")[0]), "not T2T") for k in keys])(chim); fact("the release level is known for the 33 excluded ends and none is a gapless contig", len(ex33) == NX and len(chim) == len(cl) and "contig" not in cl and all(lv[k] != "contig" for k in ex33 if k in lv), "scripts/phr-detection/flank_joins_read_check.tsv, data/audit_sources/survey/hprc_t2t/")
    need(G, [P], f"The release labels {sum(lv[k] == 'scaffold' for k in ex33 if k in lv) + cl.count('scaffold')} of the {NX} as telomere-to-telomere scaffolds and none as gapless", "scripts/phr-detection/flank_joins_read_check.tsv, data/audit_sources/survey/hprc_t2t/")
    need(G, [P], f"This left {comma(N)} flanks for the all-against-all alignment and PHR calling", CALLS)
    # =============================== paper: Data availability
    nfq = len(A.raw(D + "HG002_hic_fastq_list.txt").split()); use = A.tsv(D + "HG002_hic_used.tsv"); tot = int(next(l.split("\t")[1] for l in A.raw(D + "HG002_hic_001.mpairstat").splitlines() if l.startswith("Total_pairs_processed"))); names = set(A.raw(D + "HG002_hic_fastq_list.txt").split())
    fact("the four FASTQ pairs of the HG002 Hi-C map hold every pair HiC-Pro processed and are in the release", sum(int(r["read_pairs"]) for r in use) == tot and all(f"{r['fastq_pair']}_R{m}_001.fastq.gz" in names for r in use for m in (1, 2)), D + "HG002_hic_used.tsv, HG002_hic_001.mpairstat, HG002_hic_fastq_list.txt")
    need(G, [P], f"Of its {nfq} FASTQ files", D + "HG002_hic_fastq_list.txt"); need(G, [P], f"we used {2 * len(use)}, the two lanes of", D + "HG002_hic_used.tsv"); need(G, [P], f"({comma(tot)} read pairs). CHM13", D + "HG002_hic_001.mpairstat"); A.exempt(P, "658a-4248-b2b8", X[1])

    # =============================== letter
    need(G, [L], f"We excluded {NX} chromosome ends with assembly errors at the telomere join (in {NIN} of them no Oxford Nanopore Technologies, ONT, read crosses the join)", WE + "wrong_ends.tsv")
    need(G, [L], f"`-F {g('scripts/phr_flank5mb/final33/submit_allF001.sh', r'--extra .-F ([\d.]+)')}`", "scripts/phr_flank5mb/final33/submit_allF001.sh")
    need(G, [L], f"({comma(chg)} changes, release v1.3.2)", "data/pedigree_v1.3.2/README.md"); need(G, [L], f"We made {comma(chg)} changes (release v1.3.2", "data/pedigree_v1.3.2/README.md")
    need(G, [L], f"repeated it on {MB5 // 10 ** 6} Mb flanks", D + "sat1110_flank5mb_lengths.tsv.xz")
    sl = A.tsv(D + "survlen_records.tsv"); sp = [int(r["query_span_bp"]) for r in sl]
    need(G, [L], f"short sequences, {min(sp)} bp to", D + "survlen_records.tsv"); need(G, [L], f"{rnd(max(sp) / 1000, 1)} kb, reached through transitive alignment hops", D + "survlen_records.tsv")
    need(G, [L], f"keeping only sequences reached over at least {lmin // 1000} kb", SB)
    need(G, [L], f"none of the {W[len(free)]} arms without PHRs ({', '.join(free)}) shows a partner chromosome in its terminal {FL // 1000} kb, even at a single haplotype", f"{SURV}, {SURVQ}")
    need(G, [L], f"which finds sharing only in the first {rnd(min(int(r['mash_len']) for r in m8) / 1000)} to {rnd(max(int(r['mash_len']) for r in m8) / 1000)} kb of {len(m8)} chr8q flanks, in telomeric windows that match {', '.join(c for c, _ in p8.most_common()[:-1])} and {p8.most_common()[-1][0]}", D + "kmer_kfinal33.call.tsv.xz")
    need(G, [L], f"Fig. 1a redrawn with a {lmin // 1000} kb minimum length and a {tl // 1000} kb minimum transitive length", f"{SB}")
    cen = {l.split("\t")[0] for l in A.raw(CYT).splitlines() if l.split("\t")[4] == "acen"}; fact("every chromosome of the cytoband file has a centromere", cen == set(chroms), CYT)
    need(G, [L], f"We drew the centromeres of all {len(cen)} chromosomes", "data/chm13v2.0_cytobands_allchrs.bed")
    need(G, [L], f"We call a {width // 1000} kb window shared when at least one chromosome other than its own is reached by at least {hmin} haplotypes ({rnd(100 * hmin / NS)}%)", SD)
    need(G, [L], f"The {rnd(100 * fend, 1)}% of windows that lie within {endmb:g} Mb of a chromosome end ({nend} of {comma(nw)} measured windows) hold {rnd(100 * fsh, 1)}% of the shared windows ({nshe} of {nsh})", SD)
    need(G, [L], f"We permuted the shared label {comma(nperm)} times among windows of the same inter-chromosomal segmental-duplication density class, and the expected share at the ends is {rnd(100 * float(e1), 1)}%, so the observed share is {rnd(float(enr), 1)} times the expected ({bs_l}% interval {rnd(float(bs_lo), 1)}-{rnd(float(bs_hi), 1)} from a bootstrap over chromosomes)", SD)
    need(G, [L], f"With density classes of any duplication the expected share is {rnd(100 * float(e2), 1)}%", SD)
    need(G, [L], f"reached by at least {hmin} haplotypes in each {width // 1000} kb window over the {span:g} Mb next to the telomere, and we correlated it with the mean profile", CC)
    need(G, [L], f"by {A.lit(1, X[4])} to {nwin - 1} windows", CC)
    need(G, [L], f"Of the {tested - nosh} other chromosome ends that share sequence with another chromosome within {span:g} Mb of the telomere, {same} match the control profile", CC)
    need(G, [L], f"(p < {alpha}), and the two exceptions reach {W[ns['6p']]} (6p) and {W[ns['3p']]} (3p) partner chromosomes", CC)
    need(G, [L], f"The remaining {nosh} ends share no sequence above this threshold", CC)
    need(G, [L], f"With a partner counted at {ALT_HAPS[0]}, {ALT_HAPS[1]} or {ALT_HAPS[2]} haplotypes instead of {hmin}, the profile matches {sm[ALT_HAPS[0]][1]}, {sm[ALT_HAPS[1]][1]} and {sm[ALT_HAPS[2]][1]} of the {tested} ends", CC)
    ref = int(g("response/PEER_REVIEW.md", r"windows of, say, (\d+) kbp"))
    need(G, [L], f"We use the {width // 1000} kb windows only for the genome-wide survey of Fig. 1a", SURV)
    need(G, [L], f"complete all-against-all alignment of the {FL // 1000} kb telomere-anchored flanks, in {win // 1000} kb windows walked inward from each telomere, so the PHR call is already {W[ref // (win // 1000)]} times finer than the {ref} kb windows the referee suggests", f"{XTR}, response/PEER_REVIEW.md")
    SENS = "scripts/cladistics/phr_call_threshold_sensitivity.final33.tsv"; fact("the PHR count is the same at every scan limit", len(set(lim.values())) == 1, SENS)
    need(G, [L], f"Stopping after {W[1]}, {W[2]} or {W[3]} failed windows gives {comma(stop['1'])}, {comma(stop['2'])} and {comma(stop['3'])} PHRs", SENS)
    need(G, [L], f"requiring {CHR_SHOWN[0]}, {CHR_SHOWN[1]} or {CHR_SHOWN[2]} chromosomes per window gives {comma(dch[str(CHR_SHOWN[0])])}, {comma(dch[str(CHR_SHOWN[1])])} and {comma(dch[str(CHR_SHOWN[2])])} PHRs", SENS)
    need(G, [L], f"with the same {win // 1000} kb windows finds a PHR in all {comma(both_)} flanks of the alignment call and in {len(monly)} more", D + "kmer_kfinal33.call.tsv.xz")
    need(G, [L], f"({win // 1000} kb windows, separate all-against-all of the flanks)", XTR); A.exempt(L, "(L86-90)", X[0])
    need(G, [L], f"(about {rnd(100 * dia)}%)", "sqrt(2 ln n / n)"); need(G, [L], f"for {NS} sequences", D + "survey_sequences.txt.xz")
    need(G, [L], f"alignment of the flanks in {win // 1000} kb windows", XTR)
    # editorial requirements
    need(G, [L], f"done, {ned} figures and {ntb} tables as .tif in `submission/fig/ExtendedDataFigures/tif/`", ED.as_posix()); A.exempt(L, "At most 10 Extended Data items", X[4])
    need(G, [L], f"| {ned} figures and {ntb} tables, {ned + ntb} items", "submission/paper.tex"); need(G, [L], f"The {NX} excluded ends are described in Methods only", D + "remove33.txt")
    need(G, [L], f"`Source_Data_Fig2.xlsx` ({rnd(xl / 1e6, 1)} MB)", "submission/source_data/Source_Data_Fig2.xlsx")
    need(G, [L], f"latexdiff {ldv} against the submitted version (commit cc7921d), `submission/paper_tracked_changes.pdf` ({npg} pages, {nund} undefined references, rebuilt {built})", TC)
