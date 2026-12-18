#!/usr/bin/env python3
"""Check that the numbers in the paper and in the response letter are the ones the source tables give.

For every statistic below we compute the value from a table in this repository, write it into the phrase that carries it in
submission/paper.tex or response/RESPONSE_LETTER.md, and require that phrase in the document. No expected value is typed
here: a number that this script does not compute is written as @@ in a phrase (any token matches) and is listed at the end.
The documents are compared as plain text (plain()): LaTeX markup, markdown emphasis, quoted referee lines and comment lines
removed, whitespace collapsed.

Groups and sources (final set: 18,794 flanks, 15,641 PHRs, 754-seed partition):
  fst      scripts/popgen/fst_final/ (copies of popgen_final33/fst_hudson_ratio/ on moosefs, README step 13)
  module   scripts/cladistics/arm_module_{orientation.final33,order.final33.freq754,blocks.final33.freq754,tiling.final33.freq754}.tsv
  clade    scripts/cladistics/jaccard_boot/clade_support.tsv
  armtype  scripts/cladistics/peerq3_arm_type_asymmetry.py, run here on data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv
  mouse    scripts/mouse/satmask/{mantel_all_summary,mantel_unmasked_on_satpairs,sharing_pair_ranks}.tsv
  release  record counts of data/pedigree_v1.3.2/*.vcf.gz from their indexes (bcftools index -n)

usage: python3 scripts/ci/audit_response_numbers.py        exit 1 if a phrase is missing or a stated property is false"""
import csv, hashlib, math, re, statistics as st, subprocess, sys, tempfile, time
from pathlib import Path
from scipy.stats import mannwhitneyu, pearsonr

ROOT = Path(__file__).resolve().parents[2]
PAPER, LETTER = "submission/paper.tex", "response/RESPONSE_LETTER.md"
log = lambda *a: print(time.strftime("%Y-%m-%d %H:%M:%S %Z"), *a, flush=True)


def tsv(p):
    b = (ROOT / p).read_bytes(); rows = list(csv.DictReader(b.decode().splitlines(), delimiter="\t"))
    log(f"source {p} md5 {hashlib.md5(b).hexdigest()} rows {len(rows)}"); return rows


def plain(p):
    s = (ROOT / p).read_text(); n = len(s.split("\n"))
    if p.endswith(".tex"):
        keep = [l for l in s.split("\n") if not l.lstrip().startswith("%")]
        s = "\n".join(keep)
        for a, b in (("\\%", "%"), ("--", "-"), ("\\,", " "), ("~", " "), ("\\ ", " "), ("\\times", "×"), ("\\leq", "≤"), ("\\rho", "ρ"), ("$", ""), ("{", ""), ("}", "")): s = s.replace(a, b)
    else:
        keep = [l for l in s.split("\n") if not l.startswith(">")]
        s = "\n".join(keep)
        for a, b in (("–", "-"), ("−", "-"), ("*", "")): s = s.replace(a, b)
    log(f"document {p}: {n} lines, {n - len(keep)} dropped ({'comment' if p.endswith('.tex') else 'quoted referee'} lines)")
    return re.sub(r"\s*×\s*", "×", re.sub(r"\s+", " ", s))


checks = []  # (group, document, phrase, source, found)
def need(group, doc, phrase, src):
    rx = r"\S+".join(re.escape(x) for x in re.sub(r"\s*×\s*", "×", phrase).split("@@"))
    checks.append((group, doc, phrase, src, re.search(rx, TEXT[doc]) is not None))
def fact(group, what, ok, src): checks.append((group, "property", what, src, bool(ok)))


def sci(p):  # 2.8e-08 -> 3×10^-8
    e = math.floor(math.log10(p)); m = round(p / 10 ** e)
    if m == 10: m, e = 1, e + 1
    return f"{m}×10^{e}"
WORD = {1: "one", 2: "two", 3: "three", 4: "four", 5: "five", 6: "six", 7: "seven", 8: "eight", 9: "nine", 10: "ten", 11: "eleven", 12: "twelve"}
ORD = {1: "first", 2: "second", 3: "third", 4: "fourth", 5: "fifth", 6: "sixth", 7: "seventh", 8: "eighth", 9: "ninth", 10: "tenth"}
short = lambda b: b.replace("_qarm", "q").replace("_parm", "p")  # C5/chr6_parm -> C5/chr6p


def fst():
    D = "scripts/popgen/fst_final/"; m = {r["superpop_pair"]: r for r in tsv(D + "freq754_231x.matched_hprcv2.tsv")}
    gw = {r["superpop_pair"]: r for r in tsv(D + "genomewide_hprcv2.tsv")}; bl = tsv(D + "freq754_231x.blocks.tsv"); pa = tsv(D + "freq754_231x.fst_per_arm_per_pair.tsv")
    afr = [k for k in m if k.startswith("AFR-")]; non = [k for k in m if not k.startswith("AFR-")]; src = D + "freq754_231x.matched_hprcv2.tsv"
    f = lambda k, c: float(m[k][c]); rng = lambda ks, c, fmt="{:.2f}": (fmt.format(min(f(k, c) for k in ks)), fmt.format(max(f(k, c) for k in ks)))
    a, lo, hi, g, ra = rng(afr, "subtelo_fst"), min(f(k, "jk95_lo") for k in afr), max(f(k, "jk95_hi") for k in afr), rng(afr, "genomewide_hprcv2_hudson_fst"), rng(afr, "ratio_hprcv2")
    nb = {m[k]["n_blocks"] for k in m}; fact("fst", "one block count for all pairs", len(nb) == 1, src); nb = WORD[int(nb.pop())]
    sites = {int(r["sites"]) for r in gw.values()}; fact("fst", "one SNV count for all pairs", len(sites) == 1, D + "genomewide_hprcv2.tsv"); sites = sites.pop()
    gblocks = {r["blocks"] for r in gw.values()}.pop(); nn, gn = rng(non, "subtelo_fst", "{:+.2f}"), rng(non, "genomewide_hprcv2_hudson_fst")
    pv = lambda k: f"AFR-{k} {f('AFR-' + k, 'subtelo_fst'):+.3f} versus {f('AFR-' + k, 'genomewide_hprcv2_hudson_fst'):+.3f}"
    need("fst", PAPER, f"gives {a[0]}-{a[1]} (block-jackknife 95% confidence interval, CI, {lo:+.2f} to {hi:+.2f} across {nb} arm/community blocks), against genome-wide values of {g[0]}-{g[1]}", src)
    need("fst", PAPER, f"from {sites / 1e6:.1f} million biallelic autosomal single-nucleotide variants (SNVs) of the same @@ individuals (ratios {ra[0]}-{ra[1]}; {pv('EAS')}; {pv('EUR')})", src)
    need("fst", PAPER, f"values are {nn[0]} to {nn[1]}, against {gn[0]}-{gn[1]} genome-wide", src)
    need("fst", LETTER, f"is {a[0]} to {a[1]} (block-jackknife 95% CI {lo:.2f} to {hi:+.2f} across {nb} arm/community blocks), against genome-wide values of {g[0]} to {g[1]}", src)
    need("fst", LETTER, f"from {sites / 1e6:.1f} million biallelic autosomal single-nucleotide variants (SNVs) of the same @@ individuals", src)
    need("fst", LETTER, f"(ratios {ra[0]} to {ra[1]}, and every AFR interval includes the genome-wide value)", src)
    inside = lambda k, e="": f(k, e + "jk95_lo") <= f(k, "genomewide_hprcv2_" + ("uncorrected" if e else "hudson") + "_fst") <= f(k, e + "jk95_hi")
    fact("fst", "all AFR values above the genome-wide value", all(f(k, "subtelo_fst") > f(k, "genomewide_hprcv2_hudson_fst") for k in afr), src)
    fact("fst", "every AFR interval includes the genome-wide value", all(inside(k) for k in afr), src)
    fact("fst", "all non-African values below the genome-wide value", all(f(k, "subtelo_fst") < f(k, "genomewide_hprcv2_hudson_fst") for k in non), src)
    fact("fst", "no pair has an interval above its genome-wide value", all(f(k, "jk95_lo") <= f(k, "genomewide_hprcv2_hudson_fst") for k in m), src)
    ex = [k for k in non if not inside(k)]; fact("fst", "the intervals that exclude the genome-wide value are EAS-EUR and EAS-SAS", ex == ["EAS-EUR", "EAS-SAS"], src)
    need("fst", PAPER, "the EAS-EUR and EAS-SAS intervals exclude them (" + ", and ".join(f"{f(k, 'subtelo_fst'):+.2f}, interval {f(k, 'jk95_lo'):+.2f} to {f(k, 'jk95_hi'):+.2f}, against {f(k, 'genomewide_hprcv2_hudson_fst'):+.2f}" for k in ex) + ")", src)
    ur = rng(afr, "ratio_hprcv2_uncorrected"); need("fst", PAPER, f"the interval of every AFR pair includes the genome-wide value (ratios {ur[0]}-{ur[1]}), and so do those of all non-African pairs except EAS-EUR", src)
    fact("fst", "uncorrected: every AFR interval includes the genome-wide value", all(inside(k, "uncorrected_") for k in afr), src)
    fact("fst", "uncorrected: the only interval that excludes the genome-wide value is EAS-EUR", [k for k in m if not inside(k, "uncorrected_")] == ["EAS-EUR"], src)
    need("fst", PAPER, f"kept the {sites:,} biallelic SNVs on chr1-22", D + "genomewide_hprcv2.tsv"); need("fst", PAPER, f"delete-one-block jackknife over {gblocks} blocks of 5 Mb", D + "genomewide_hprcv2.tsv")
    b = sorted((float(r["afr_vs_nonafr_fst"]), short(r["block"])) for r in bl); src = D + "freq754_231x.blocks.tsv"; sp = f"{b[0][0]:+.2f} to {b[-1][0]:+.2f}"
    sd = st.stdev(float(r["fst"]) for r in pa if r["pop1"] == "AFR"); n = sum(r["pop1"] == "AFR" for r in pa)
    need("fst", PAPER, f"values span {sp} (s.d. {sd:.2f} over {n} arm×pair estimates)", D + "freq754_231x.fst_per_arm_per_pair.tsv")
    need("fst", PAPER, f"({b[0][1]} {b[0][0]:+.2f}, {b[1][1]} {b[1][0]:+.2f}), and others are as differentiated as any autosomal region ({b[-1][1]} {b[-1][0]:+.2f}, {b[-2][1]} {b[-2][0]:+.2f})", src)
    r, p = pearsonr([float(x["mean_arm_jaccard_distance_to_community"]) for x in bl], [float(x["afr_vs_nonafr_fst"]) for x in bl])
    need("fst", LETTER, f"values span {sp}, with a weak trend toward more differentiation on arms more distant from the rest of their community (r = {r:+.2f} between block-mean within-community Jaccard distance and F_ST, {WORD[len(bl)]} blocks, p = {p:.2f})", src)


def module():
    C = "scripts/cladistics/arm_module_"; o = tsv(C + "orientation.final33.tsv"); src = C + "orientation.final33.tsv"
    pct = lambda q: 100 * sum(int(x["same_bp"]) for x in q) / sum(int(x["total_bp"]) for x in q); ty = lambda *t: [x for x in o if x["type"] in t]
    gb, same, n = f"{sum(int(x['total_bp']) for x in o) / 1e9:.1f}", f"{pct(o):.1f}", len(o); pq = f"{pct(ty('P-Q', 'Q-P')):.1f}"
    fr = [float(x["same_fraction"]) for x in o]; low = sum(v < 0.9 for v in fr)
    od = tsv(C + "order.final33.freq754.tsv"); v = lambda c, k: [float(r[c]) for r in od if r["community_relation"] == k]
    med = lambda c: (f"{st.median(v(c, 'same')):.2f}", f"{st.median(v(c, 'diff')):.2f}", mannwhitneyu(v(c, "same"), v(c, "diff"), alternative="greater").pvalue)
    rs, rd, rp = med("order_rho"); js, jd, jp = med("repertoire_jaccard"); osrc = C + "order.final33.freq754.tsv"
    bk = tsv(C + "blocks.final33.freq754.tsv"); bs, bd = (f"{st.median(float(r['median_block']) for r in bk if r['relation'] == k) / 1e3:.1f}" for k in ("same", "diff")); bsrc = C + "blocks.final33.freq754.tsv"
    nt = len({r["arm"] for r in tsv(C + "tiling.final33.freq754.tsv")})
    need("module", PAPER, f"{gb} Gb of inter-arm alignment in the HPRCv2 all-vs-all maps, {same}% of matched base pairs sit in the same orientation relative to the telomere ({pq}% for p-q pairs", src)
    need("module", PAPER, f"Across {n} arm pairs and {gb} Gb of inter-arm alignment {same}% of matched base pairs lie in the same orientation relative to the telomere (P-P {pct(ty('P-P')):.1f}%, Q-Q {pct(ty('Q-Q')):.1f}%, P-Q {pq}%, homolog-versus-homolog pairs excluded; per-pair median {100 * st.median(fr):.0f}%, {low} of {n} pairs below 90%)", src)
    need("module", LETTER, f"Across {n} arm pairs and {gb} Gb of inter-arm alignment, {same}% of matched base pairs lie in the same orientation relative to the telomere", src)
    need("module", PAPER, f"(median Spearman ρ {rd} between communities and {rs} within, one-sided Mann-Whitney p = {rp:.2f})", osrc)
    for d in (PAPER, LETTER): need("module", d, f"(median Spearman ρ {rs} within and {rd} between communities, one-sided Mann-Whitney p = {rp:.2f})", osrc)
    need("module", PAPER, f"(Jaccard {js} within versus {jd} between communities, one-sided Mann-Whitney p = {sci(jp)}) and the length of the shared blocks (median {bs} versus {bd} kb)", osrc + " + " + bsrc)
    need("module", PAPER, f"(Jaccard {js} within versus {jd} between, one-sided Mann-Whitney p = {sci(jp)}) and shared block length (median {bs} versus {bd} kb)", osrc + " + " + bsrc)
    need("module", LETTER, f"(Jaccard {js} within against {jd} between communities, one-sided Mann-Whitney p = {sci(jp)}) and the length of the shared blocks (median {bs} against {bd} kb)", osrc + " + " + bsrc)
    need("module", PAPER, f"{nt} of the @@ arm ends receive enough inter-arm alignment to be tiled", C + "tiling.final33.freq754.tsv")


def clade():
    src = "scripts/cladistics/jaccard_boot/clade_support.tsv"; c = {r["clade"]: r for r in tsv(src) if re.fullmatch(r"C\d+", r["clade"])}
    low = sorted((min(float(r["support_nj_pct"]), float(r["support_upgma_pct"])), k) for k, r in c.items()); worst = c[low[0][1]]; n = len(c); fl = math.floor(low[1][0])
    arms = ", ".join(sorted((a.replace("_", "") for a in worst["arms"].split()), key=lambda a: int(a[:-1])))
    fact("clade", "C6 is recovered in every replicate by both methods", c["C6"]["support_nj_pct"] == c["C6"]["support_upgma_pct"] == "100", src)
    need("clade", PAPER, f"{WORD[n - 1].capitalize()} of the {WORD[n]} communities with two or more arms are recovered in at least {fl}% of replicates by both methods, C6 in all of them", src)
    need("clade", PAPER, f"{low[0][1]} ({arms}) is recovered in {worst['support_nj_pct']}% of neighbour-joining trees and in {worst['support_upgma_pct']}% of UPGMA trees", src)
    need("clade", LETTER, f"{n - 1} of the {n} communities with two or more arms are recovered in at least {fl}% of replicates", src)


def armtype():
    s = "scripts/cladistics/peerq3_arm_type_asymmetry.py"
    with tempfile.TemporaryDirectory() as t:
        out = subprocess.run([sys.executable, str(ROOT / s), "--out", f"{t}/t.tsv"], capture_output=True, text=True, check=True).stdout
        c = {r["community"]: r for r in csv.DictReader(open(f"{t}/t.tsv"), delimiter="\t")}
    log(f"source {s}: ran, {len(c)} communities"); g = lambda rx: re.search(rx, out).groups()
    w, wt, a, at = map(int, g(r"within communities (\d+) of (\d+) \([\d.]+\); all arm pairs (\d+) of (\d+)")); narm, = g(r"arms: (\d+)"); nperm, = g(r"shuffle, (\d+) perms"); p = float(g(r"\(P-Q <= obs\): ([\d.]+)")[0])
    need("armtype", PAPER, f"C7 ({c['C7']['P-P']} p-p pairs) and the six q-arms of C6 ({c['C6']['Q-Q']} q-q pairs)", s)
    sent = f"{w} of {wt} within-community pairs ({100 * w / wt:.0f}%) join two arms of the same type, against {a} of {at} ({100 * a / at:.0f}%) among all pairs of the {narm} PHR-bearing arms"
    need("armtype", PAPER, sent + f" (arm type permuted with community sizes fixed, p = {p:.3f})", s); need("armtype", LETTER, sent + f" (p = {p:.3f})", s)
    for d in (PAPER, LETTER): need("armtype", d, f"({int(nperm):,} permutations", s)


def mouse():
    M = "scripts/mouse/satmask/"; r = tsv(M + "mantel_all_summary.tsv"); src = M + "mantel_all_summary.tsv"; ST = ("leptotene", "zygotene", "pachytene", "diplotene")
    g = lambda v, res=None: [x for x in r if x["variant"].startswith(v) and x["pairs"] == "all" and res in (None, x["res_kb"])]
    four = lambda rows, c="rho": "{}, {}, {} and {}".format(*(f"{float({x['stage']: x for x in rows}[s][c]):.2f}" for s in ST))
    nm = g("nomask", "20"); n = {x["n_arm_pairs"] for x in nm}.pop(); nperm = {round(1 / float(x["p_perm"])) - 1 for x in nm}.pop()
    fact("mouse", "all four arm-level p values are at most 10^-4", all(float(x["p_perm"]) <= 1e-4 for x in nm), src)
    need("mouse", PAPER, f"arm-level Mantel test ({n} arm pairs, {nperm:,} row-and-column permutations; ρ = {four(nm)} from leptotene to diplotene, all p ≤ 10^-4)", src)
    b = g("both"); rr = lambda rows, c, fmt: (fmt.format(min(float(x[c]) for x in rows)), fmt.format(max(float(x[c]) for x in rows))); br, bp = rr(b, "rho", "{:.2f}"), rr(b, "p_perm", "{:.2g}")
    need("mouse", PAPER, f"(ρ = {br[0]}-{br[1]}, p = {bp[0]}-{bp[1]} over the four stages, 20 and 50 kb and three satellite thresholds)", src)
    need("mouse", LETTER, f"(rho {br[0]} to {br[1]}, p {bp[0]} to {bp[1]} over the four stages, 20 and 50 kb, and contact bins dropped at 25%, 50% or 90% satellite)", src)
    so = g("sat", "20"); sr = rr(so, "rho", "{:.2f}"); fact("mouse", "satellite bins dropped, original PHRs, 20 kb: all p at most 10^-4", all(float(x["p_perm"]) <= 1e-4 for x in so), src)
    need("mouse", PAPER, f"(ρ = {sr[0]}-{sr[1]} at 20 kb, all p ≤ 10^-4)", src); need("mouse", LETTER, f"(rho {sr[0]} to {sr[1]} at 20 kb, all p ≤ 10^-4)", src)
    u = tsv(M + "mantel_unmasked_on_satpairs.tsv"); nu = {x["n_arm_pairs"] for x in u}.pop()
    need("mouse", LETTER, f"On the {nu} arm pairs that keep contact after we drop the bins that are at least half satellite, the association is {four(u, 'rho_unmasked')} (leptotene to diplotene) with all contact bins and {four(u, 'rho_sat_dropped')} without the bins that are at least half satellite", M + "mantel_unmasked_on_satpairs.tsv")
    k = [x for x in tsv(M + "sharing_pair_ranks.tsv") if x["res_kb"] == "20" and x["stage"] in ("leptotene", "pachytene")]; ksrc = M + "sharing_pair_ranks.tsv"
    ranks = lambda *th: {tuple(sorted(int(x["rank"]) for x in k if x["stage"] == s and f"sat{t}_" in x["contact_dir"])) for t in th for s in ("leptotene", "pachytene")}
    lo, hi = ranks("025", "050"), ranks("090"); fact("mouse", "one set of ranks at 25% and 50% satellite, and one at 90%, at both stages", len(lo) == len(hi) == 1, ksrc)
    words = lambda t: "{}, {} and {}".format(*(ORD[i] for i in t)); nk = {x["n_arm_pairs"] for x in k}.pop(); lo, hi = sorted(lo)[0], sorted(hi)[0]
    for d in (PAPER, LETTER): need("mouse", d, f"these three pairs rank {words(lo)} in contact among {nk} arm pairs at 20 kb at leptotene and pachytene ({words(hi)} at 90%)", ksrc)


def release():
    v = sorted((ROOT / "data/pedigree_v1.3.2").glob("*.vcf.gz")); n = sum(int(subprocess.run(["bcftools", "index", "-n", str(x)], capture_output=True, text=True, check=True).stdout) for x in v)
    src = "data/pedigree_v1.3.2/*.vcf.gz (indexes)"; log(f"source {src}: {len(v)} files, {n} records")
    need("release", PAPER, f"@@ changes in {n:,} records", src)
    for d in ("data/pedigree_v1.3.2/README.md", "scripts/pedigree/fig5_v131_check/release_v132_README.md"): TEXT[d] = plain(d); need("release", d, f"{n:,} records in all", src)


if __name__ == "__main__":
    log("start"); TEXT = {d: plain(d) for d in (PAPER, LETTER)}
    for group in (fst, module, clade, armtype, mouse, release): group()
    bad = [c for c in checks if not c[4]]; wild = [c for c in checks if "@@" in c[2]]
    for g, d, ph, src, ok in checks: print(f"{'ok     ' if ok else 'MISSING'}\t{g}\t{d}\t{ph}\t[{src}]")
    for g, d, ph, src, ok in wild: print(f"not computed here (@@)\t{g}\t{d}\t{ph}")
    log(f"done: {len(checks)} checks ({sum(c[1] == 'property' for c in checks)} properties), {len(checks) - len(bad)} ok, {len(bad)} missing, {len(wild)} phrases with a number not computed here")
    sys.exit(1 if bad else 0)
