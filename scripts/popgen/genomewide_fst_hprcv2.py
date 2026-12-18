#!/usr/bin/env python3
"""Genome-wide Hudson F_ST between the five HPRC v2 superpopulations, on the same individuals, labels and unit
(haplotypes) as the subtelomeric F_ST of fst_from_affinity.py, from the HPRC v2 Minigraph-Cactus CHM13 vcfwave VCF.
Input stream (one autosome, from genomewide_fst_hprcv2.sbatch): CHROM POS then AC and AN per superpopulation
(bcftools view -v snps | +fill-tags -S sample->superpopulation -t AC,AN), so allele counts per population are haplotype
counts and missing genotypes do not count. Kept: one ALT allele (AC_AFR without a comma, as AC has one value per ALT: the
-m2 -M2 filter, applied here so the multiallelic SNV records are counted in the same pass), AN >= 2 in every superpopulation. Per site and pair, two estimators:
  hudson (Bhatia 2013 eq. 10): N = (p1-p2)^2 - p1(1-p1)/(n1-1) - p2(1-p2)/(n2-1), D = p1(1-p2) + p2(1-p1)
  uncorrected (no sample-size correction, the second estimator of fst_from_affinity.py): N = Ht - Hs, D = Ht
F_ST = sum N / sum D over sites (ratio of averages). Sums per 5 Mb CHM13 block; 95% CI from the weighted delete-one-block
jackknife (Busing et al. 1999, weights = kept sites per block), estimate +- 1.96 SE.
usage: genomewide_fst_hprcv2.py blocks CHROM < stream > blocks.tsv
       genomewide_fst_hprcv2.py combine OUT_TSV SUBTELO_MATCHED_TSV OUT_RATIO_TSV BLOCKS_TSV..."""
import itertools, math, sys, time
sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
from matched_fst_d_m6 import PUBLISHED_FST_1000G_HGDP

SP = ["AFR", "AMR", "EAS", "EUR", "SAS"]; PAIRS = list(itertools.combinations(range(5), 2)); BLOCK = 5_000_000
log = lambda *m: print(time.strftime("%Y-%m-%d %H:%M:%S %Z"), *m, file=sys.stderr, flush=True)

def blocks(chrom):
    S = {}; n = {"records": 0, "multiallelic_snv": 0, "an_lt2": 0, "monomorphic_in_232": 0, "kept": 0, "dup_pos": 0}; last = None
    for l in sys.stdin:
        x = l.split("\t"); n["records"] += 1
        if x[0] != chrom: sys.exit(f"FATAL contig {x[0]} in stream for {chrom}")
        if "," in x[2]: n["multiallelic_snv"] += 1; continue
        pos = int(x[1]); n["dup_pos"] += pos == last; last = pos
        ac = [int(v) for v in x[2:12:2]]; an = [int(v) for v in x[3:13:2]]
        if min(an) < 2: n["an_lt2"] += 1; continue
        if sum(ac) in (0, sum(an)): n["monomorphic_in_232"] += 1; continue
        n["kept"] += 1; p = [a / b for a, b in zip(ac, an)]; b = S.setdefault(pos // BLOCK, [0] + [0.0] * 40); b[0] += 1
        for k, (i, j) in enumerate(PAIRS):
            pi, pj, ni, nj = p[i], p[j], an[i], an[j]
            b[1 + 4 * k] += (pi - pj) ** 2 - pi * (1 - pi) / (ni - 1) - pj * (1 - pj) / (nj - 1)
            b[2 + 4 * k] += pi * (1 - pj) + pj * (1 - pi)
            pp = (ac[i] + ac[j]) / (ni + nj); ht = 2 * pp * (1 - pp)
            b[3 + 4 * k] += ht - (pi * (1 - pi) + pj * (1 - pj)); b[4 + 4 * k] += ht
    print("chrom\tblock\tsites\t" + "\t".join(f"{SP[i]}-{SP[j]}_{t}" for i, j in PAIRS for t in ("hN", "hD", "sN", "sD")))
    if not n["kept"]: sys.exit(f"FATAL {chrom}: no site kept {n}")
    for k in sorted(S): print(f"{chrom}\t{k}\t{S[k][0]}\t" + "\t".join(repr(v) for v in S[k][1:]))
    log(f"{chrom}: SNV records {n['records']:,}; dropped multiallelic (more than one ALT) {n['multiallelic_snv']:,}, AN < 2 in a superpopulation {n['an_lt2']:,}, monomorphic in the 232 {n['monomorphic_in_232']:,}; kept {n['kept']:,} in {len(S)} blocks; kept-or-dropped records sharing POS with the previous biallelic record {n['dup_pos']:,}")

def jackknife(N, D, m):
    """Weighted delete-one-block jackknife (Busing 1999) of sum(N)/sum(D); m = sites per block."""
    tN, tD, tm, g = sum(N), sum(D), sum(m), len(m); est = tN / tD
    loo = [(tN - a) / (tD - b) for a, b in zip(N, D)]
    tj = g * est - sum((1 - mj / tm) * t for mj, t in zip(m, loo))
    var = sum(((tm / mj) * est - (tm / mj - 1) * t - tj) ** 2 / (tm / mj - 1) for mj, t in zip(m, loo)) / g
    return est, math.sqrt(var)

def combine(out, subtelo, ratio_out, files):
    rows = []
    for f in files:
        L = open(f).read().splitlines(); hdr = L[0].split("\t"); rows += [l.split("\t") for l in L[1:]]
    m = [int(r[2]) for r in rows]; log(f"{len(files)} block files, {len(rows)} blocks of {BLOCK:,} bp, {sum(m):,} sites")
    res = {}
    with open(out, "x") as o:
        o.write("superpop_pair\thudson_fst\thudson_se\thudson_jk95_lo\thudson_jk95_hi\tuncorrected_fst\tuncorrected_jk95_lo\tuncorrected_jk95_hi\tpublished_fst\tsites\tblocks\n")
        for k, (i, j) in enumerate(PAIRS):
            col = lambda t: [float(r[hdr.index(f"{SP[i]}-{SP[j]}_{t}")]) for r in rows]
            h, hse = jackknife(col("hN"), col("hD"), m); s, sse = jackknife(col("sN"), col("sD"), m)
            pair = f"{SP[i]}-{SP[j]}"; pub = PUBLISHED_FST_1000G_HGDP[(SP[i], SP[j])]; res[pair] = (h, h - 1.96 * hse, h + 1.96 * hse, s, pub)
            o.write(f"{pair}\t{h:.5f}\t{hse:.5f}\t{h - 1.96 * hse:.5f}\t{h + 1.96 * hse:.5f}\t{s:.5f}\t{s - 1.96 * sse:.5f}\t{s + 1.96 * sse:.5f}\t{pub:.3f}\t{sum(m)}\t{len(m)}\n")
            log(f"{pair}: Hudson {h:.4f} [{h - 1.96 * hse:.4f}, {h + 1.96 * hse:.4f}], uncorrected {s:.4f} [{s - 1.96 * sse:.4f}, {s + 1.96 * sse:.4f}], published {pub:.3f}")
    L = open(subtelo).read().splitlines(); hdr = L[0].split("\t")
    with open(ratio_out, "x") as o:
        o.write("superpop_pair\tsubtelo_fst\tjk95_lo\tjk95_hi\tgenomewide_hprcv2_hudson_fst\tratio_hprcv2\tbaseline_in_subtelo_ci\tsubtelo_uncorrected_fst\tuncorrected_jk95_lo\tuncorrected_jk95_hi\tgenomewide_hprcv2_uncorrected_fst\tratio_hprcv2_uncorrected\tuncorrected_baseline_in_ci\tpublished_fst\tratio_published\tn_blocks\n")
        for l in L[1:]:
            r = dict(zip(hdr, l.split("\t"))); f, lo, hi = float(r["subtelo_fst"]), float(r["jk95_lo"]), float(r["jk95_hi"]); h, _, _, s, pub = res[r["superpop_pair"]]
            u, ulo, uhi = float(r["uncorrected_fst"]), float(r["uncorrected_jk95_lo"]), float(r["uncorrected_jk95_hi"])
            yn = lambda a, g, b: "yes" if a <= g <= b else "no"
            o.write(f"{r['superpop_pair']}\t{f:+.4f}\t{lo:+.4f}\t{hi:+.4f}\t{h:.4f}\t{f / h:.3f}\t{yn(lo, h, hi)}\t{u:+.4f}\t{ulo:+.4f}\t{uhi:+.4f}\t{s:.4f}\t{u / s:.3f}\t{yn(ulo, s, uhi)}\t{pub:.3f}\t{f / pub:.3f}\t{r['n_blocks']}\n")
            log(f"{r['superpop_pair']}: Hudson subtelo {f:+.4f} [{lo:+.4f}, {hi:+.4f}] / HPRC v2 {h:.4f} = {f / h:.3f} (in CI {yn(lo, h, hi)}); uncorrected subtelo {u:+.4f} [{ulo:+.4f}, {uhi:+.4f}] / HPRC v2 {s:.4f} = {u / s:.3f} (in CI {yn(ulo, s, uhi)}); old published {pub:.3f} ratio {f / pub:.3f}")

if __name__ == "__main__":
    log("argv:", " ".join(sys.argv))
    if sys.argv[1] == "blocks": blocks(sys.argv[2])
    elif sys.argv[1] == "combine": combine(sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5:])
    else: sys.exit(f"FATAL unknown mode {sys.argv[1]}")
    log("done")
