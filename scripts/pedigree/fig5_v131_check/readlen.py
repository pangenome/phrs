"""Shared helper: allele length read by read between exact 12 bp flanks (any bases between them, so a SNV inside the tract is kept)."""
import collections, re, subprocess
A = 12
def ref_end(pos, cig): return pos - 1 + sum(int(n) for n, op in re.findall(r"(\d+)([MDN=X])", cig))
def seg_hist(st, fa, cram, ctg, sp, j, T, extra=60):
    """sp: contig sequence (0-based), tract = sp[j:j+T]. Returns (Counter of tract lengths in reads, reads spanning the flanks, reads matched)."""
    L, R = sp[j - A:j], sp[j + T:j + T + A]; s0, e0 = j - A + 1, j + T + A
    out = subprocess.run([st, "view", "-F", "0x904", "-q", "1", "-T", fa, cram, f"{ctg}:{s0}-{e0}"], capture_output=True, text=True, check=True).stdout
    h = collections.Counter(); span = mat = 0
    for l in out.splitlines():
        x = l.split("\t", 10)
        if int(x[3]) > s0 or ref_end(int(x[3]), x[5]) < e0: continue
        span += 1; s = x[9]; i = s.find(L)
        if i < 0: continue
        k = s.find(R, i + A, i + A + T + extra)
        if k < 0: continue
        mat += 1; h[k - i - A] += 1
    return h, span, mat
def parent_corrections(hp, log):
    """Length change per run anchor (contig, 1-based VCF pos) of haplotype hp: correct_* rows of hp.rule.tsv plus correct_multi rows of hp.multi.tsv."""
    import csv
    c = {}
    for r in csv.DictReader(open(f"illumina/concord/{hp}.rule.tsv"), delimiter="\t"):
        if r["decision"].startswith("correct_"): c[(r["contig"], int(r["pos"]))] = len(r["alt"]) - len(r["ref"])
    n1, both = len(c), 0
    for r in csv.DictReader(open(f"illumina/concord/{hp}.multi.tsv"), delimiter="\t"):
        if r["decision"] != "correct_multi": continue
        k = (r["contig"], int(r["pos"]))
        if k in c: both += 1; log(f"ERROR {hp} {k} corrected by both rule and multi"); raise SystemExit(1)
        c[k] = len(r["new_alt"]) - len(r["ref"])
    log(f"{hp}: {n1:,} rule corrections + {len(c) - n1:,} multi corrections")
    return c
