#!/usr/bin/env python3
"""Check that the numbers in the paper and in the response letter are the ones the source tables give.

For every statistic below we compute the value from a table in this repository, write it into the phrase that carries it in
submission/paper.tex or response/RESPONSE_LETTER.md, and require that phrase in the document. No expected value is typed
here: a number that this script does not compute is written as @@ in a phrase (any token matches) and is listed at the end.
The documents are compared as plain text (plain()): LaTeX markup, markdown emphasis, quoted referee lines and comment lines
removed, whitespace collapsed. Of the paper we read the abstract, the main text, Methods, the legends and the Extended Data
tables (not the preamble, the Acknowledgements and declarations, or the consortium author list).

Every other group lives in scripts/ci/audit_groups/NAME.py, which defines run(A) with A = this module and calls
A.need(group, document, phrase, source), A.fact(group, statement, true_or_false, source), A.tsv(path) (also .gz, .xz),
A.grab(path, regex) (a value captured from a script, a config or a log, for parameters and logged results) and
A.exempt(document, phrase, reason) for a number that is not data (reasons in EXEMPT). A phrase given to need() holds no
typed number: a number that is not data but must sit inside a phrase is written {A.lit("95", reason)}, and --lint lists
every typed number left in a phrase. References (figures, tables, referee points, citation years, headings) are exempt
by pattern (AUTO). --uncovered lists every numeric token of the two documents that no phrase covers, with its section and
sentence, and the number words (one to twenty, thirty, forty, fifty, hundred) that stand within two words before a noun that
counts data (events, copies, covariates, communities, families, arms, ends, haplotypes, individuals, pairs, blocks, runs, genes,
loci, sites, windows, chromosomes, samples, terms). --plain prints the plain text of a document one sentence per line.
AUDIT_GROUPS=a,b runs only those group files (then the repeated-sentence check is skipped).
A phrase that matches in one place can leave another copy of the same sentence with other numbers: for each phrase we also
match the sentence with every number replaced by a number pattern, and the copies that the phrase does not match are printed as
REPEAT-MISMATCH (exit 1) when they hold a number that no check covers.

Groups and sources (final set: 18,794 flanks, 15,641 PHRs, 754-seed partition):
  fst      scripts/popgen/fst_final/ (copies of popgen_final33/fst_hudson_ratio/ on moosefs, README step 13)
  module   scripts/cladistics/arm_module_{orientation.final33,order.final33.freq754,blocks.final33.freq754,tiling.final33.freq754}.tsv
  clade    scripts/cladistics/jaccard_boot/clade_support.tsv
  armtype  scripts/cladistics/peerq3_arm_type_asymmetry.py, run here on data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv
  mouse    scripts/mouse/satmask/{mantel_all_summary,mantel_unmasked_on_satpairs,sharing_pair_ranks}.tsv
  release  record counts of data/pedigree_v1.3.2/*.vcf.gz from their indexes (bcftools index -n)

usage: python3 scripts/ci/audit_response_numbers.py [--uncovered] [--lint] [--plain [DOC ...]]
exit 1 if a phrase is missing, a stated property is false, or --lint finds a typed number"""
import ast, collections, csv, gzip, hashlib, importlib.util, lzma, math, os, re, statistics as st, subprocess, sys, tempfile, time
from pathlib import Path
from scipy.stats import pearsonr

ROOT = Path(__file__).resolve().parents[2]
PAPER, LETTER = "submission/paper.tex", "response/RESPONSE_LETTER.md"
log = lambda *a: print(time.strftime("%Y-%m-%d %H:%M:%S %Z"), *a, flush=True)


def raw(p):  # text of a repository file (.gz and .xz decompressed), logged with the md5 of the file on disk
    b = (ROOT / p).read_bytes(); t = (gzip.decompress(b) if str(p).endswith(".gz") else lzma.decompress(b) if str(p).endswith(".xz") else b).decode()
    log(f"source {p} md5 {hashlib.md5(b).hexdigest()} lines {t.count(chr(10))}"); return t
def tsv(p): return list(csv.DictReader(raw(p).splitlines(), delimiter="\t"))
def grab(p, rx, cast=str):  # the single value that regex rx captures in file p (error if it matches nowhere or with different values)
    v = {m.group(1) for m in re.finditer(rx, raw(p), re.M)}
    if len(v) != 1: raise SystemExit(f"grab: {rx!r} captures {sorted(v)} in {p}, expected one value")
    return cast(v.pop())


def plain(p):
    s = (ROOT / p).read_text()
    if p == PAPER:  # abstract to Acknowledgements, Figure Legends to the bibliography, Extended Data legends and tables to the consortium list
        cut = lambda a, b: s[s.index(a):s.index(b)]
        s = cut("\\abstract{", "\\subsection*{Acknowledgements}") + cut("{\\large\\bfseries Figure Legends}", "\\bibliography{") + cut("\\section*{Extended Data Figure Legends}", "\\subsection*{Human Pangenome Reference Consortium}")
    n = len(s.split("\n"))  # headings become §title§ marks, which uncovered() reads as section labels
    if p.endswith(".tex"):
        keep = [l for l in s.split("\n") if not l.lstrip().startswith("%")]
        s = re.sub(r"\\caption\{\\textbf\{([^}]*)\}", r"§Legend: \1§ \1", re.sub(r"\\(?:sub)?section\*\{([^}]*)\}", r"§\1§ ", "\n".join(keep)))
        for a, b in (("\\%", "%"), ("--", "-"), ("\\,", " "), ("~", " "), ("\\ ", " "), ("\\times", "×"), ("\\leq", "≤"), ("\\rho", "ρ"), ("$", ""), ("{", ""), ("}", "")): s = s.replace(a, b)
    else:
        keep = [l for l in s.split("\n") if not l.startswith(">")]; ref = ""
        for i, l in enumerate(keep):
            if l.startswith("#"):
                h = l.lstrip("# ").strip(); ref = h if h.startswith("Referee") else ref if l.startswith("###") else ""; keep[i] = f"§{ref + ' ' if ref and ref != h else ''}{h}§"
        s = "\n".join(keep)
        for a, b in (("–", "-"), ("−", "-"), ("*", "")): s = s.replace(a, b)
    log(f"document {p}: {n} lines, {n - len(keep)} dropped ({'comment' if p.endswith('.tex') else 'quoted referee'} lines)")
    return re.sub(r"\s*×\s*", "×", re.sub(r"\s+", " ", s))


checks, SPANS = [], {}  # (group, document, phrase, source, found); document -> [(start, end, "checked" or exemption reason)]
EXEMPT = ("reference to a figure, table, section or equation", "identifier, accession, grant or version", "date", "name of a chromosome, locus or sample", "definition or convention", "quoted from a cited publication")
NUMPAT = r"[-+]?\d+(?:,\d{3})*(?:\.\d+)?(?:×10\^-?\d+|\^-?\d+)?%?"  # any number as the documents write it
NWORDS = ("one", "two", "three", "four", "five", "six", "seven", "eight", "nine", "ten", "eleven", "twelve", "thirteen", "fourteen", "fifteen", "sixteen", "seventeen", "eighteen", "nineteen", "twenty", "thirty", "forty", "fifty", "hundred")
NWRX = r"\b(?:" + "|".join(NWORDS) + r")\b"  # number words, the pattern of a word is matched without regard to case
NOUNS = ("events", "copies", "covariates", "communities", "families", "arms", "ends", "haplotypes", "individuals", "pairs", "blocks", "runs", "genes", "loci", "sites", "windows", "chromosomes", "samples", "terms")
SKEL, REPEATS = [], []  # (group, document, phrase, source, skeleton regex, tokens of the phrase, spans of its exact matches); the repeated copies that differ from their phrase
def skeleton(phrase):  # the phrase with every number and number word replaced by a capture group, to find the copies of the sentence that carry other numbers
    toks, out = [], []
    for part in phrase.split("@@"):
        pos, s = 0, ""
        for t in re.finditer(NUM.pattern + "|" + NWRX, part, re.I):
            toks.append(t.group().lower()); s += re.escape(part[pos:t.start()]) + "(" + (NUMPAT if re.match(r"[-+\d]", t.group()) else "(?i:" + "|".join(NWORDS) + ")") + ")"; pos = t.end()
        out.append(s + re.escape(part[pos:]))
    return r"\S+".join(out), toks
def need(group, doc, phrase, src, kind="checked"):
    if doc not in TEXT: TEXT[doc] = plain(doc)
    ph = re.sub(r"\s*×\s*", "×", re.sub(r"\s+", " ", phrase)); rx = r"\S+".join(re.escape(x) for x in ph.split("@@")); m = list(re.finditer(rx, TEXT[doc]))
    SPANS.setdefault(doc, []).extend((x.start(), x.end(), kind) for x in m); checks.append((group, doc, phrase, src, bool(m)))
    if m: sk, toks = skeleton(ph); SKEL.append((group, doc, phrase, src, sk, toks, [(x.start(), x.end()) for x in m]))
def fact(group, what, ok, src): checks.append((group, "property", what, src, bool(ok)))
LITS = []
def lit(text, reason):  # a number that is not data, written inside a need() phrase
    if reason not in EXEMPT: raise SystemExit(f"lit: reason {reason!r} is not one of {EXEMPT}")
    LITS.append((str(text), reason)); return str(text)
AUTO = (r"§[^§]*§", r"Referee #\d", r"(?i:major|minor) points? \d+(?:(?:, \d+)* and \d+)?", r"(?:Extended Data |Supplementary )?(?:Figs?\.|Tables?|Note) \d+[a-z]?(?:(?:-|, | and | to )\d+[a-z]?(?![\d.,]*\d? ?(?:kb|Mb|bp|%)))*", r"et al\.,? \(?\d{4}[a-z]?")
def auto():
    for d in (PAPER, LETTER): SPANS.setdefault(d, []).extend((m.start(), m.end(), EXEMPT[0]) for rx in AUTO for m in re.finditer(rx, TEXT[d]))
def repeats():  # a phrase that holds in one place of a document must not leave another copy of the same sentence with other numbers unchecked
    for g, d, ph, src, sk, toks, ex in SKEL:
        for x in re.finditer(sk, TEXT[d]):
            if any(x.start() < b and a < x.end() for a, b in ex): continue  # an exact match of the phrase
            diff = [(x.start(i), x.end(i)) for i in range(1, len(toks) + 1) if x.group(i).lower() != toks[i - 1]]
            lone = [(a, b) for a, b in diff if not any(c <= a and b <= e for c, e, _ in SPANS.get(d, []))]  # differing numbers that no other check covers
            if lone: REPEATS.append((g, d, ph, src, x.start(), TEXT[d][max(0, x.start() - 40):x.end() + 40], [TEXT[d][a:b] for a, b in lone], toks))
def sentences(t): return re.finditer(r".+?(?:(?<=[.!?])\s(?=[A-Z\\(§])|$)", t)
def lint(files):  # typed numbers in the phrase argument of need(), and in the strings assigned to the names used there
    n = 0
    for f in files:
        tree = ast.parse(f.read_text()); calls = [c for c in ast.walk(tree) if isinstance(c, ast.Call) and getattr(c.func, "attr", getattr(c.func, "id", "")) == "need" and len(c.args) > 2]
        names = {x.id for c in calls for x in ast.walk(c.args[2]) if isinstance(x, ast.Name)}
        roots = [c.args[2] for c in calls] + [a.value for a in ast.walk(tree) if isinstance(a, ast.Assign) and any(isinstance(t, ast.Name) and t.id in names for t in a.targets)]
        def strings(node):  # string constants that end up in the phrase, not those inside a call or a subscript
            if isinstance(node, ast.Constant) and isinstance(node.value, str): yield node
            elif isinstance(node, ast.JoinedStr): yield from (v for v in node.values if isinstance(v, ast.Constant))
            elif isinstance(node, ast.BinOp): yield from strings(node.left); yield from strings(node.right)
            elif isinstance(node, ast.IfExp): yield from strings(node.body); yield from strings(node.orelse)
        for r in roots:
            for c in strings(r):
                for m in NUM.finditer(re.sub(r"\s*×\s*", "×", c.value)): n += 1; print(f"LINT\t{f.relative_to(ROOT)}:{c.lineno}\ttyped number {m.group()!r} in phrase part {c.value[max(0, m.start() - 30):m.end() + 30]!r}")
    log(f"lint: {n} typed numbers in need() phrases of {len(files)} files"); return n
def exempt(doc, phrase, reason):
    if reason not in EXEMPT: raise SystemExit(f"exempt: reason {reason!r} is not one of {EXEMPT}")
    need("exempt", doc, phrase, reason, reason)
NUM = re.compile(r"(?<![\w.^])[-+]?\d+(?:,\d{3})*(?:\.\d+)?(?:×10\^-?\d+|\^-?\d+)?%?(?![A-Za-z\d])")
def uncovered():  # every numeric token outside all phrase spans, with its section and sentence: digits, and number words followed within two words by a data noun
    WORDNUM = re.compile(r"\b(" + "|".join(NWORDS) + r")\b(?:\s+[\w'’-]+)?\s+(?:" + "|".join(NOUNS) + r")\b", re.I); total = 0
    for d in (PAPER, LETTER):
        t = TEXT[d]; sp = SPANS.get(d, []); n = c = nw = cw = 0; kinds = {}
        sec = {m.start(): m.group(1) for m in re.finditer(r"§([^§]*)§", t)}; pos = sorted(sec)
        for s in sentences(t):
            out, last, miss = [], s.start(), 0; here = next((sec[a] for a in reversed(pos) if a <= s.start()), "start")
            toks = sorted([(m.start(), m.end(), False) for m in NUM.finditer(t, s.start(), s.end())] + [(m.start(1), m.end(1), True) for m in WORDNUM.finditer(t, s.start(), s.end())])
            for a, b, word in toks:
                if word: nw += 1
                else: n += 1
                k = next((k for x, y, k in sp if x <= a and b <= y), None)
                if k: kinds[k] = kinds.get(k, 0) + 1; continue
                miss += 1; cw += word; out.append(t[last:a] + "«" + t[a:b] + "»"); last = b
            if miss: c += miss; print(f"UNCOVERED\t{d}\t{here}\t{''.join(out) + t[last:s.end()].rstrip()}")
        log(f"{d}: {n} numeric tokens and {nw} number words before a data noun, {kinds.get('checked', 0)} checked, {sum(v for k, v in kinds.items() if k != 'checked')} exempt, {c} uncovered ({cw} of them number words)"); total += c
    return total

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
    CI = lit("95", EXEMPT[4]); blk = grab("scripts/popgen/genomewide_fst_hprcv2.py", r"BLOCK = ([\d_]+)", int) // 10 ** 6
    nind = len({r["sample"] for r in tsv("data/audit_sources/community/affinity.final.freq754_231x.lambda01.tsv.xz")})  # individuals of the affinity table that the F_ST run read
    need("fst", LETTER, f"from {sites / 1e6:.1f} million biallelic autosomal single-nucleotide variants (SNVs) of the same {nind} individuals", src)
    A = "scripts/popgen/fst_all_blocks/"; ru = tsv(A + "freq754_231x.runs.tsv"); S = {r["key"]: float(r["value"]) for r in tsv(A + "freq754_231x.summary.tsv")}; asrc = A + "freq754_231x.runs.tsv"
    q = lambda name, thr="1.0", mn="2", afr_=None: [r for r in ru if r["run"] == name and r["threshold"] == thr and r["min_per_label"] == mn and (afr_ is None or r["african"] == afr_)]
    mm = lambda rr, c, fmt="{:.2f}": (fmt.format(min(float(r[c]) for r in rr)), fmt.format(max(float(r[c]) for r in rr))); ma, mnon = q("all_testable", afr_="1"), q("all_testable", afr_="0")
    fact("fst", "the main run of the all-block table has the label threshold and the minimum per label of the Fisher test, on the same blocks", int(ma[0]["blocks"]) == int(S["blocks_tested_main"]), asrc)
    nb = int(ma[0]["blocks"]); used = sorted({int(r["blocks_used"]) for r in ma}); few = [r["pair"].split("-")[1] for r in ma if int(r["blocks_used"]) < nb]
    fact("fst", "pairs that use fewer blocks use one fewer", used == [nb - 1, nb], asrc)
    a, lo, hi, g = mm(ma, "fst"), min(float(r["lo"]) for r in ma), max(float(r["hi"]) for r in ma), mm(ma, "genomewide"); nn, gn = mm(mnon, "fst"), mm(mnon, "genomewide")
    allr = [r for r in ru if r["run"] == "all_testable" and r["african"] == "1"]; ncomb = len({(r["threshold"], r["min_per_label"]) for r in allr}); ar = mm(allr, "fst")
    fact("fst", "every AFR interval of the main run includes zero and the genome-wide value", all(r["zero_inside"] == "1" and r["genomewide_inside"] == "1" for r in ma), asrc)
    need("fst", PAPER, f"over the {nb} arm/community blocks in which the label can be tested ({used[0]} for {few[0]} and {few[1]}), gives {a[0]}-{a[1]} (block-jackknife {CI}% confidence interval, CI, {lo:+.2f} to {hi:+.2f}), against genome-wide values of {g[0]}-{g[1]}", asrc)
    need("fst", PAPER, f"from {sites / 1e6:.1f} million biallelic autosomal single-nucleotide variants (SNVs) of the same {nind} individuals. Within non-Africa the values are {nn[0]}-{nn[1]}, against {gn[0]}-{gn[1]} genome-wide", asrc)
    need("fst", PAPER, f"over {ncomb} combinations of label threshold and minimum number of sequences per label the AFR estimates run from {ar[0]} to {ar[1]} (Methods)", asrc)
    need("fst", LETTER, f"over the {nb} arm/community blocks in which the label can be tested, is {a[0]} to {a[1]} (block-jackknife {CI}% CI {lo:.2f} to {hi:+.2f}), against genome-wide values of {g[0]} to {g[1]}", asrc)
    need("fst", LETTER, f"Within non-Africa the subtelomeric values are {nn[0]} to {nn[1]}, against {gn[0]} to {gn[1]} genome-wide", asrc)
    need("fst", LETTER, f"over {ncomb} combinations of label threshold and minimum number of sequences per label the AFR estimates run from {ar[0]} to {ar[1]}", asrc)
    nonr = [r for r in ru if r["run"] == "all_testable" and r["african"] == "0"]; bel = lambda rr: sum(float(r["hi"]) < float(r["genomewide"]) for r in rr)
    fact("fst", "no interval of a non-African pair lies above the genome-wide value, and the table has every pair in every combination", not any(float(r["lo"]) > float(r["genomewide"]) for r in nonr) and len(nonr) == ncomb * len(mnon), asrc)
    for doc_, what_ in ((PAPER, "the compartment"), (LETTER, "subtelomeric sharing")): need("fst", doc_, f"so for the AFR pairs this statistic cannot tell whether {what_} is differentiated like the rest of the genome. For the non-African pairs the interval lies below the genome-wide value in {WORD[bel(mnon)]} of {WORD[len(mnon)]} pairs, and in {bel(nonr)} of the {len(nonr)} comparisons over the same combinations", asrc)
    thrs = sorted({r["threshold"] for r in allr}, key=float); mins_ = sorted({int(r["min_per_label"]) for r in allr})
    need("fst", PAPER, f"with the label threshold at {', '.join(thrs[:-1])} and {thrs[-1]} and with at least {mins_[0]}, {mins_[1]} or {mins_[2]} sequences of each label per block", asrc)
    nsel, nnot = int(q("selected")[0]["blocks"]), int(q("not_selected")[0]["blocks"])
    ab = tsv(A + "freq754_231x.blocks.tsv"); bv = [float(r["afr_vs_nonafr_fst"]) for r in ab]; fact("fst", "the block table has the tested blocks, selected plus not selected", len(ab) == nb == nsel + nnot, A + "freq754_231x.blocks.tsv")
    need("fst", PAPER, f"Across the {nb} blocks the mean AFR-versus-non-African value spans {min(bv):+.2f} to {max(bv):+.2f}, and the label differs between superpopulations in {WORD[nsel]} of them (Fisher test, adjusted P<{lit('0.05', EXEMPT[4])}, Methods)", A + "freq754_231x.blocks.tsv + " + asrc)
    need("fst", LETTER, f"Across the {nb} blocks the AFR-versus-non-African values span {min(bv):+.2f} to {max(bv):+.2f}, and the cross-arm label differs between superpopulations in {WORD[nsel]} of them (Fisher test, adjusted P < {lit('0.05', EXEMPT[4])}, Methods)", A + "freq754_231x.blocks.tsv + " + asrc)
    need("fst", PAPER, f"All {nb} blocks entered the F_ST, a block entering a pair when both superpopulations have at least {WORD[grab('scripts/popgen/fst_all_blocks.py', r'if ni < (\d+) or nj <', int)]} sequences in it and the label is not fixed across the two", "scripts/popgen/fst_all_blocks.py")
    fact("fst", "the all-block script drops a block from a pair when the denominator is zero", "return None if d == 0 else" in (ROOT / "scripts/popgen/fst_all_blocks.py").read_text(), "scripts/popgen/fst_all_blocks.py")
    need("fst", PAPER, f"kept the {sites:,} biallelic SNVs on chr1-{lit('22', EXEMPT[3])}", D + "genomewide_hprcv2.tsv"); need("fst", PAPER, f"delete-one-block jackknife over {gblocks} blocks of {blk} Mb", D + "genomewide_hprcv2.tsv")
    fi = tsv(D + "freq754_231x.fisher.tsv"); lg = (ROOT / (D + "freq754_231x.log")).read_text(); fsrc = D + "freq754_231x.fisher.tsv + " + D + "freq754_231x.log"
    nblk = int(re.search(r"cross-arm, (\d+) community/arm blocks", lg)[1]); mins = [int(x) for x in re.findall(r"n (\d+), cross", lg)]
    sel = [r["block"] for r in fi if float(r["p_adjusted"]) < 0.05]; bn = lambda k: k.split("|")[0] + "/" + k.split("|")[1].replace("chr", "").replace("_parm", "p").replace("_qarm", "q")
    fact("fst", "the five blocks with BH < 0.05 are the blocks of the F_ST table, and the log lists the same tested count", sorted(bn(k) for k in sel) == sorted(short(r["block"]).replace("chr", "") for r in bl) and f"{len(fi)} blocks tested, {len(sel)} with BH < 0.05" in lg, fsrc)
    sb = [bn(k) for k in sorted(sel, key=lambda k: (int(k.split("|")[0][1:]), k))]
    seed = re.search(r"B = ([\d,]*\d)", (ROOT / "scripts/popgen/fst_from_affinity.py").read_text())[1]
    need("fst", PAPER, f"Of the {nblk} community/arm blocks, {len(fi)} have at least {lit(5, EXEMPT[4])} sequences and at least {lit(2, EXEMPT[4])} of each label, and for each we tested the label against the five superpopulations with a {lit(2, EXEMPT[4])}×{lit(5, EXEMPT[4])} Fisher exact test ({seed} simulated tables) with Benjamini-Hochberg correction over the {len(fi)} blocks. {WORD[len(sel)].capitalize()} blocks have adjusted P<{lit('0.05', EXEMPT[4])} ({', '.join(sb[:-1])} and {sb[-1]})", fsrc)
    need("fst", PAPER, f"(one minus the graph similarity, {lit(1, EXEMPT[4])} for pairs without one)", "scripts/popgen/cross_arm_affinity.py"); need("fst", PAPER, f"we labelled the sequence cross-arm when the affinity exceeds {lit('1.0', EXEMPT[4])}", "scripts/popgen/cross_arm_affinity.py")
    par = {r["block"]: float(r["p_adjusted"]) for r in fi if r["block"].startswith("C15|")}
    need("fst", PAPER, f"do not pass the block test (adjusted P {par['C15|chrX_parm']:.2f} and {par['C15|chrY_parm']:.2f}, Methods)", fsrc)


def module():
    C = "scripts/cladistics/arm_module_"; o = tsv(C + "orientation.final33.tsv"); src = C + "orientation.final33.tsv"
    pct = lambda q: 100 * sum(int(x["same_bp"]) for x in q) / sum(int(x["total_bp"]) for x in q); ty = lambda *t: [x for x in o if x["type"] in t]
    gb, same, n = f"{sum(int(x['total_bp']) for x in o) / 1e9:.1f}", f"{pct(o):.1f}", len(o); pq = f"{pct(ty('P-Q', 'Q-P')):.1f}"
    fr = [float(x["same_fraction"]) for x in o]; TH = 0.9; low = sum(v < TH for v in fr)
    od = tsv(C + "order.final33.freq754.tsv"); v = lambda c, k: [float(r[c]) for r in od if r["community_relation"] == k]
    med = lambda c: (f"{st.median(v(c, 'same')):.2f}", f"{st.median(v(c, 'diff')):.2f}")
    rs, rd = med("order_rho"); js, jd = med("repertoire_jaccard"); osrc = C + "order.final33.freq754.tsv"
    bk = tsv(C + "blocks.final33.freq754.tsv"); bs, bd = (f"{st.median(float(r['median_block']) for r in bk if r['relation'] == k) / 1e3:.1f}" for k in ("same", "diff")); bsrc = C + "blocks.final33.freq754.tsv"
    nu_ = len({frozenset((r["target_arm"], r["query_arm"])) for r in o}); fact("module", "the orientation table has one row per combination of a CHM13 end and another arm", len(o) == len({(r["target_arm"], r["query_arm"]) for r in o}) and all(r["target_arm"] != r["query_arm"] for r in o), src)
    nt = len({r["arm"] for r in tsv(C + "tiling.final33.freq754.tsv")})
    need("module", PAPER, f"{gb} Gb of inter-arm alignment in the HPRCv2 all-vs-all maps, {same}% of matched base pairs sit in the same orientation relative to the telomere ({pq}% for p-q pairs", src)
    need("module", PAPER, f"Across {nu_} pairs of arms ({n} combinations of a CHM13 end and a partner arm) and {gb} Gb of inter-arm alignment {same}% of matched base pairs lie in the same orientation relative to the telomere (P-P {pct(ty('P-P')):.1f}%, Q-Q {pct(ty('Q-Q')):.1f}%, P-Q {pq}%, homolog-versus-homolog pairs excluded, median of the {n} combinations {100 * st.median(fr):.0f}%, {low} of them below {100 * TH:.0f}%)", src)
    need("module", LETTER, f"Across {nu_} pairs of arms ({n} combinations of a CHM13 end and a partner arm) and {gb} Gb of inter-arm alignment, {same}% of matched base pairs lie in the same orientation relative to the telomere", src)
    ssrc = "scripts/cladistics/arm_module_arm_permutation.final33.freq754.tsv"; ap = {(r["measure"], r["pairs_compared"]): r for r in tsv(ssrc)}; p2 = lambda m, k: float(ap[m, k]["p_two_sided"])
    fact("module", "the arm permutation ran on the pairs of the order table", all((int(r["n_pairs"]), int(r["n_within"])) == (len(od), len(v("order_rho", "same"))) for r in ap.values()), ssrc)
    tst = {(r["measure"], r["pairs_compared"]): r for r in csv.DictReader(subprocess.run([sys.executable, str(ROOT / "scripts/cladistics/arm_module_arm_permutation.py"), str(ROOT / osrc), str(ROOT / "data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv"), "200000", "7", "2"], capture_output=True, text=True, check=True).stdout.splitlines(), delimiter="\t")}
    fact("module", "a rerun of the arm permutation with another seed and 200,000 permutations gives the same observed values and p within 0.003", all(tst[k]["observed"] == r["observed"] and abs(float(tst[k]["p_two_sided"]) - float(r["p_two_sided"])) < 0.003 for k, r in ap.items()), ssrc)
    mo = (ROOT / "scripts/cladistics/arm_module_order.py").read_text(); mins = int(re.search(r"if len\(shared\) < (\d+):", mo)[1]); minkb = float(re.search(r'"--min-kb", type=float, default=([\d.]+)', mo)[1])
    need("module", PAPER, f"that share at least {WORD[mins]} partner arms with at least {minkb:g} kb each)", "scripts/cladistics/arm_module_order.py"); exempt(PAPER, "from the telomere along two arms that share", EXEMPT[4])
    sp_ = f"two-sided p = {sci(p2('order_rho', 'all'))} when we permute the communities over the arms, and p = {sci(p2('order_rho', 'same_n_partners'))} when we compare only pairs that share as many partner arms)"; jp = p2("repertoire_jaccard", "all")
    com = {r["ChromArm"]: r["Community"] for r in tsv("data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv")}; rc = lambda k: f"{st.median(float(r['order_rho']) for r in od if com[r['arm1']] == com[r['arm2']] == k):.2f}"
    pl_ = collections.defaultdict(list); [pl_[re.search(r"_(chr\w+_[pq])arm$", r["seq"])[1]].append(int(r["region_end"]) - int(r["region_start"])) for r in tsv("data/all-vs-all.1Mb.p95.id95.len.final33.tsv") if r["region_start"] != "."]; m6 = sorted(st.median(pl_[k]) / 1e3 for k in com if com[k] == "C6"); lsrc = osrc + " + data/all-vs-all.1Mb.p95.id95.len.final33.tsv"
    need("module", PAPER, f"In C7 they also lie in a similar order (median ρ {rc('C7')}), which we cannot assess in C6 ({rc('C6')}), where the median PHR of an arm is only {m6[0]:.0f} to {m6[-1]:.0f} kb long", lsrc); need("module", LETTER, f"which we cannot assess in C6 (median ρ {rc('C6')}), where the median PHR of an arm is only {m6[0]:.0f} to {m6[-1]:.0f} kb long", lsrc)
    inv = {frozenset((x["target_arm"], x["query_arm"])) for x in o if float(x["same_fraction"]) < 0.5}; fact("module", "the net inverted pairs are 8p with 1p, 8p with 2q and 5p with 2q", inv == {frozenset(x) for x in (("chr8_p", "chr1_p"), ("chr8_p", "chr2_q"), ("chr5_p", "chr2_q"))}, src)
    for d in (PAPER, LETTER): need("module", d, f"(median Spearman ρ {rs} within and {rd} between communities, {sp_}", osrc + " + " + ssrc)
    need("module", PAPER, f"(Jaccard {js} within versus {jd} between communities, same permutation, p = {sci(jp)}) and the length of the shared blocks (median {bs} versus {bd} kb)", osrc + " + " + bsrc)
    need("module", PAPER, f"(Jaccard {js} within versus {jd} between, same permutation, p = {sci(jp)}) and shared block length (median {bs} versus {bd} kb)", osrc + " + " + bsrc)
    need("module", LETTER, f"(Jaccard {js} within against {jd} between communities, same permutation, p = {sci(jp)}) and the length of the shared blocks (median {bs} against {bd} kb)", osrc + " + " + bsrc)
    r0 = ap["order_rho", "all"]; need("module", PAPER, f"we take the {r0['n_pairs']} pairs of arms that share at least {WORD[mins]} partner arms ({r0['n_arms']} arms, {r0['n_within']} pairs within a community)", ssrc); need("module", PAPER, f"We permute the communities over the arms {int(r0['n_perm']):,} times with community sizes fixed", ssrc)
    nchm = sum(r["seq"].startswith("CHM13#") for r in tsv("data/all-vs-all.1Mb.p95.id95.len.final33.tsv"))  # CHM13 flanks of the final call, the ends that arm_module_architecture.py reads
    need("module", PAPER, f"{nt} of the {nchm} CHM13 arm ends have at least one bin with a partner", C + "tiling.final33.freq754.tsv")


def clade():
    src = "scripts/cladistics/jaccard_boot/clade_support.tsv"; c = {r["clade"]: r for r in tsv(src) if re.fullmatch(r"C\d+", r["clade"])}
    low = sorted((min(float(r["support_nj_pct"]), float(r["support_upgma_pct"])), k) for k, r in c.items()); worst = c[low[0][1]]; n = len(c); fl = math.floor(low[1][0])
    arms = ", ".join(sorted((a.replace("_", "") for a in worst["arms"].split()), key=lambda a: int(a[:-1])))
    fact("clade", "C6 is recovered in every replicate by both methods", c["C6"]["support_nj_pct"] == c["C6"]["support_upgma_pct"] == "100", src)
    need("clade", PAPER, f"{WORD[n - 1].capitalize()} of the {WORD[n]} communities with two or more arms are recovered in at least {fl}% of replicates by both methods, C6 in all of them", src)
    need("clade", PAPER, f"{low[0][1]} ({arms}) is recovered in {worst['support_nj_pct']}% of neighbour-joining trees and in {worst['support_upgma_pct']}% of UPGMA trees", src)
    need("clade", LETTER, f"{n - 1} of the {n} communities with two or more arms are recovered in at least {fl}% of replicates", src)
    J = "scripts/cladistics/jaccard_boot/"; bs, bl = J + "block_{}kb.clade_support.tsv", J + "block_{}kb.leiden.replicates.tsv.gz"; KB = [int(x) for x in grab(J + "jaccard_block_boot.py", r"sizes in kb (\d+ \d+)").split()]; G5 = [a for a in c["C6"]["arms"].split() if a != "17_q"]; jk = next(r for r in tsv(src) if r["clade"].endswith("-seed)")); cj = jk["arms"].split(); n2 = re.search(r"(\d+)-seed", jk["clade"])[1]
    sp = {b: {r["clade"]: [float(r["support_nj_pct"]), float(r["support_upgma_pct"])] for r in tsv(bs.format(b))} for b in KB}; top = ["C1", "C2", "C4", "C7", "C14", "C15"]; mid = ["C5", "C6", "C11"]; rest = ["C8", "C3", "C12"]
    v = lambda cs, bb: sorted(x for b in bb for k in cs for x in sp[b][k]); r1 = lambda cs, bb: f"{v(cs, bb)[0]:.1f} to {v(cs, bb)[-1]:.1f}"; fact("clade", "the block bootstrap names every community with two or more arms once", sorted(top + mid + rest) == sorted(c), bs)
    SEEDS = "data/audit_sources/community/arm-leiden.seeds.tsv.xz"; sq = [len({q[a] for a in cj}) == 1 for q in ({a.replace("chr", "").replace("arm", ""): i for i, g in enumerate(r["partition"].split(" | ")) for a in g.split("+")} for r in tsv(SEEDS))]; lr, wh = {}, {}
    for b in KB:
        rows = [r for r in tsv(bl.format(b)) if r["rep"] != "0"]; q = [{a.replace("chr", ""): i for i, g in enumerate(r["partition"].split(" | ")) for a in g.split("+")} for r in rows]; f5 = [len({x[a] for a in G5}) == 1 for x in q]
        wh[b] = {a: 100 * st.mean(sum(x[a] == x[o] for o in G5 + ["17_q"] if o != a) >= 3 for x in q) for a in G5 + ["17_q"]}
        lr[b] = (len({r["rep"] for r in rows}), len({r["seed"] for r in rows}), 100 * st.mean(len({x[a] for a in cj}) == 1 for x in q), 100 * st.mean(f5), 100 * st.mean(k and x["17_q"] != x[G5[0]] for k, x in zip(f5, q)))
    nb = {b: grab(J + "block_bootstrap.log", rf"block {b}000 bp: (\d+) blocks") for b in KB}; b1, b2 = KB; nr, ns = lr[b1][:2]; fact("clade", "both block sizes have the same replicates and seeds", lr[b1][:2] == lr[b2][:2], bl)
    need("clade", PAPER, f"into blocks of {b1} kb ({nb[b1]} blocks) or {b2} kb ({nb[b2]} blocks), gave every block a random weight (exponential distribution, mean {grab(J + 'jaccard_block_boot.py', r'[.]exponential[(]([0-9]+), nb[)]')}) in each of {nr:,} replicates", J + "block_bootstrap.log")
    need("clade", PAPER, f"{', '.join(top[:-1])} and {top[-1]} are recovered in at least {v(top, KB)[0]:.1f}% of the trees", bs); need("clade", PAPER, f"{', '.join(mid[:-1])} and {mid[-1]} are recovered in {r1(mid, [b1])}% of the trees with {b1} kb blocks and in {r1(mid, [b2])}% with {b2} kb blocks, {rest[0]} in {r1(rest[:1], KB)}% over both block sizes, {rest[1]} in {r1(rest[1:2], KB)}% and {rest[2]} in {r1(rest[2:], KB)}%", bs)
    need("clade", PAPER, f"with Leiden ({WORD[ns]} seeds each), the {WORD[len(cj)]} arms that the {n2}-seed partition joins fall in one community in {lr[b1][2]:.1f}% of the runs with {b1} kb blocks and in {lr[b2][2]:.1f}% with {b2} kb blocks, against {100 * st.mean(sq):.1f}% of the {len(sq):,} seeds on the full data", f"{bl}, {SEEDS}")
    fact("clade", "17q is the arm that leaves C6: without it the other five stay together, and no other arm is as often outside", all(min(o[a] for a in G5) > o["17_q"] for o in wh.values()), bl)
    x1, x2 = sp[b1]["C6"], sp[b2]["C6"]; fact("clade", "C6 has the same rounded support in both trees with 100 kb blocks", f"{x2[0]:.0f}" == f"{x2[1]:.0f}", bs)
    need("clade", LETTER, f"C6 is recovered in {min(x1):.0f} to {max(x1):.0f}% of the trees with {b1} kb blocks and in {x2[0]:.0f}% with {b2} kb blocks. In the Leiden runs of this test the other {WORD[len(G5)]} arms of C6 stay together in {lr[b1][3]:.1f}% and {lr[b2][3]:.1f}% of the runs, and 17q leaves them in {lr[b1][4]:.0f}% and {lr[b2][4]:.0f}%", f"{bs}, {bl}")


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
    g = lambda v, res=None: [x for x in r if x["variant"].startswith(v) and x["pairs"] == "all" and res in (None, int(x["res_kb"]))]
    four = lambda rows, c="rho": "{}, {}, {} and {}".format(*(f"{float({x['stage']: x for x in rows}[s][c]):.2f}" for s in ST))
    RES = 20; pb = lambda rows: f"10^{round(math.log10(max(float(x['p_perm']) for x in rows)))}"  # resolution of the main text, bound on p as a power of ten
    kb = sorted({int(x["res_kb"]) for x in r}); th = sorted({int(x["variant"][-3:]) for x in r if x["variant"].startswith("both")}); fact("mouse", "two resolutions and three satellite thresholds", (len(kb), len(th)) == (2, 3), src)
    nm = g("nomask", RES); n = {x["n_arm_pairs"] for x in nm}.pop(); nperm = {round(1 / float(x["p_perm"])) - 1 for x in nm}.pop()
    fact("mouse", "all four arm-level p values are at most 10^-4", all(float(x["p_perm"]) <= 1e-4 for x in nm), src)
    need("mouse", PAPER, f"arm-level Mantel test ({n} arm pairs, {nperm:,} row-and-column permutations, ρ = {four(nm)} from leptotene to diplotene, all p ≤ {pb(nm)})", src)
    b = g("both"); rr = lambda rows, c, fmt: (fmt.format(min(float(x[c]) for x in rows)), fmt.format(max(float(x[c]) for x in rows))); br, bp = rr(b, "rho", "{:.2f}"), rr(b, "p_perm", "{:.2g}")
    need("mouse", PAPER, f"(ρ = {br[0]}-{br[1]}, p = {bp[0]}-{bp[1]} over the four stages, {kb[0]} and {kb[1]} kb and three satellite thresholds)", src)
    need("mouse", LETTER, f"(rho {br[0]} to {br[1]}, p {bp[0]} to {bp[1]} over the four stages, {kb[0]} and {kb[1]} kb, and contact bins dropped at {th[0]}%, {th[1]}% or {th[2]}% satellite)", src)
    so = g("sat", RES); sr = rr(so, "rho", "{:.2f}"); fact("mouse", "satellite bins dropped, original PHRs, 20 kb: all p at most 10^-4", all(float(x["p_perm"]) <= 1e-4 for x in so), src)
    need("mouse", PAPER, f"(ρ = {sr[0]}-{sr[1]} at {RES} kb, all p ≤ {pb(so)})", src); need("mouse", LETTER, f"(rho {sr[0]} to {sr[1]} at {RES} kb, all p ≤ {pb(so)})", src)
    u = tsv(M + "mantel_unmasked_on_satpairs.tsv"); nu = {x["n_arm_pairs"] for x in u}.pop()
    need("mouse", LETTER, f"On the {nu} arm pairs that keep contact after we drop the bins that are at least half satellite, the association is {four(u, 'rho_unmasked')} (leptotene to diplotene) with all contact bins and {four(u, 'rho_sat_dropped')} without the bins that are at least half satellite", M + "mantel_unmasked_on_satpairs.tsv")
    k = [x for x in tsv(M + "sharing_pair_ranks.tsv") if int(x["res_kb"]) == RES and x["stage"] in ("leptotene", "pachytene")]; ksrc = M + "sharing_pair_ranks.tsv"
    ranks = lambda *th: {tuple(sorted(int(x["rank"]) for x in k if x["stage"] == s and f"sat{t}_" in x["contact_dir"])) for t in th for s in ("leptotene", "pachytene")}
    lo, hi = ranks(f"{th[0]:03d}", f"{th[1]:03d}"), ranks(f"{th[2]:03d}"); fact("mouse", "one set of ranks at 25% and 50% satellite, and one at 90%, at both stages", len(lo) == len(hi) == 1, ksrc)
    words = lambda t: "{}, {} and {}".format(*(ORD[i] for i in t)); nk = {x["n_arm_pairs"] for x in k}.pop(); lo, hi = sorted(lo)[0], sorted(hi)[0]
    for d in (PAPER, LETTER): need("mouse", d, f"these three pairs rank {words(lo)} in contact among {nk} arm pairs at {RES} kb at leptotene and pachytene ({words(hi)} at {th[2]}%)", ksrc)


def release():
    v = sorted((ROOT / "data/pedigree_v1.3.2").glob("*.vcf.gz")); n = sum(int(subprocess.run(["bcftools", "index", "-n", str(x)], capture_output=True, text=True, check=True).stdout) for x in v)
    src = "data/pedigree_v1.3.2/*.vcf.gz (indexes)"; log(f"source {src}: {len(v)} files, {n} records")
    napp = sum(int(r["changes"].replace(",", "")) for r in tsv("data/audit_sources/pedigree/release_changes.summary.tsv") if r["status"] == "applied")
    need("release", PAPER, f"{napp:,} changes in {n:,} records", src + ", data/audit_sources/pedigree/release_changes.summary.tsv")
    for d in ("data/pedigree_v1.3.2/README.md", "scripts/pedigree/fig5_v131_check/release_v132_README.md"): need("release", d, f"{n:,} records in all", src)


if __name__ == "__main__":
    log("start"); TEXT = {d: plain(d) for d in (PAPER, LETTER)}
    for group in (fst, module, clade, armtype, mouse, release): group()
    only = os.environ.get("AUDIT_GROUPS")  # comma-separated group file names, to run a subset
    gf = [f for f in sorted((ROOT / "scripts/ci/audit_groups").glob("*.py")) if not f.name.startswith("make_") and (not only or f.stem in only.split(","))]  # make_*.py derive source tables, they are not groups
    for f in gf:
        log(f"group file {f.relative_to(ROOT)}"); sp = importlib.util.spec_from_file_location(f.stem, f); m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); m.run(sys.modules[__name__])
    auto()
    if only: log(f"AUDIT_GROUPS={only}: repeated-sentence check skipped, the groups that cover the other copies did not run")
    else: repeats()
    if "--plain" in sys.argv:
        for d in sys.argv[sys.argv.index("--plain") + 1:] or (PAPER, LETTER):
            for x in sentences(TEXT[d] if d in TEXT else plain(d)): print(f"PLAIN\t{d}\t{x.group().strip()}")
    nu = uncovered() if "--uncovered" in sys.argv else None
    nl = lint([Path(__file__)] + gf) if "--lint" in sys.argv else 0
    bad = [c for c in checks if not c[4]]; ex = sum(c[0] == "exempt" for c in checks); wild = [c for c in checks if "@@" in c[2]]
    for g, d, ph, src, ok in checks: print(f"{'ok     ' if ok else 'MISSING'}\t{g}\t{d}\t{ph}\t[{src}]")
    for g, d, ph, src, at, ctx, nums, toks in REPEATS: print(f"REPEAT-MISMATCH\t{g}\t{d}\t{ph}\t[{src}]\tcopy at character {at} has numbers {nums} that no check covers: {ctx!r}")
    for g, d, ph, src, ok in wild: print(f"not computed here (@@)\t{g}\t{d}\t{ph}")
    log(f"done: {len(checks)} checks ({sum(c[1] == 'property' for c in checks)} properties), {len(checks) - len(bad)} ok, {len(bad)} missing, {len(REPEATS)} repeat-mismatches, {ex} exemptions, {len(wild)} phrases with a number not computed here" + (f", {nu} uncovered" if nu is not None else "") + f", {nl} lint")
    for t, r in sorted(set(LITS)): print(f"lit\t{t}\t{r}")
    sys.exit(1 if bad or REPEATS or nl or nu else 0)
