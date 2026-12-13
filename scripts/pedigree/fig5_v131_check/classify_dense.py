#!/usr/bin/env python3
"""What the dense clusters of remaining Merqury error k-mers on v1.3.2 are (user 2026-12-11, option 3: analysis only, no sequence change).
usage: classify_dense.py DENSE.tsv OUT_TSV CORES   (run in washu_v131; DENSE = reasm_candidates.py on merqury/v132r3 with fai v132_work/round3)
Per region (v1.3.2 coordinates): v1.3.1 interval through v132_work/release_vcf/HAP.v1.3.1_to_v1.3.2.chain (query -> target, ends moved
outward to the nearest aligned base); bp overlapping the cenSat annotation (annot_v131b/SM.polished.diploid.cenSat.bed, all labels; and
rDNA, GAP separately) and the IG/TR/HLA mask (illumina/immune/HAP.mask.bed, with its locus names); distance to the contig end; Illumina
cell depth (the Merqury reads, short/meryl from the cell-line Illumina runs) over the v1.3.1 interval from illumina/cram/HAP.illumina_cell.cram
(samtools bedcov, all reads and MAPQ >= 20) relative to the haplotype's median PASS DP of illumina/dv/HAP.illumina_cell.pb.vcf.gz.
class (first that holds): immune (>= 50% in the mask), satellite (>= 50% cenSat), chrom_end (< 500 kb from an end), low_depth (Illumina depth
< 0.5x median), collapsed (depth > 1.5x median), other.
out: OUT_TSV (one row per region) and OUT_TSV.summary.tsv (error k-mers per haplotype and class); log on stderr."""
import sys, csv, gzip, collections, subprocess, statistics, datetime
DN, O, C = sys.argv[1:4]; ST = "/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools"
log = lambda m: print(f"[{datetime.datetime.now().isoformat(timespec='seconds')}] {m}", file=sys.stderr, flush=True)
R = list(csv.DictReader(open(DN), delimiter="\t")); log(f"{len(R)} regions from {DN}")
def ov(iv, s, e): return sum(max(0, min(e, b) - max(s, a)) for a, b, *_ in iv)
def chainmap(H):
    B = collections.defaultdict(list); c = None
    for x in open(f"v132_work/release_vcf/{H}.v1.3.1_to_v1.3.2.chain"):
        x = x.split()
        if not x: continue
        if x[0] == "chain": c = x[2]; t, q = int(x[5]), int(x[10]); continue
        n = int(x[0]); B[c].append((t, q, n))
        if len(x) == 3: t += n + int(x[1]); q += n + int(x[2])
    return B
def to131(B, c, p, step):  # 0-based query position -> target, moved outward to the nearest aligned base
    for t, q, n in B[c]:
        if q <= p < q + n: return t + p - q
    if step < 0: t, q, n = max((b for b in B[c] if b[1] + b[2] <= p), key=lambda b: b[1]); return t + n - 1
    t, q, n = min((b for b in B[c] if b[1] > p), key=lambda b: b[1]); return t
out, MD, CH, CS, MK = [], {}, {}, {}, {}
for r in R:
    H = r["hap"]; SM, h = H.split("#"); c = r["contig"]; chrom = c.split("#")[2]
    if H not in CH:
        CH[H] = chainmap(H)
        MK[H] = collections.defaultdict(list)
        for l in open(f"illumina/immune/{H}.mask.bed"): x = l.split(); MK[H][x[0]].append((int(x[1]), int(x[2]), x[3]))
        if SM not in CS:
            CS[SM] = collections.defaultdict(list)
            for l in open(f"annot_v131b/{SM}.polished.diploid.cenSat.bed"): x = l.split("\t"); CS[SM][x[0]].append((int(x[1]), int(x[2]), x[3]))
        dps = []
        for l in gzip.open(f"illumina/dv/{H}.illumina_cell.pb.vcf.gz", "rt"):
            if l[0] == "#": continue
            x = l.split("\t", 10)
            if x[6] == "PASS": dps.append(int(dict(zip(x[8].split(":"), x[9].split(":")))["DP"]))
        MD[H] = statistics.median(dps); log(f"{H}: median PASS DP Illumina cell {MD[H]} over {len(dps):,} calls")
    s, e = int(r["start"]) - 1, int(r["end"]); s1, e1 = to131(CH[H], c, s, -1), to131(CH[H], c, e - 1, +1) + 1
    cn = f"{SM}.{chrom}." + ({"1": "maternal", "2": "paternal"}[h] if SM == "PAN027" else f"haplotype{h}")  # PAN027 cenSat names: maternal = hap1 (chromosome lengths)
    if cn not in CS[SM]: log(f"ERROR {cn} not in the cenSat BED of {SM}"); sys.exit(1)
    cs = CS[SM][cn]; L1 = e1 - s1
    sat = ov(cs, s1, e1); rdna = ov([x for x in cs if x[2].startswith("rDNA")], s1, e1); gap = ov([x for x in cs if x[2].startswith("GAP")], s1, e1)
    imm = ov(MK[H][c], s1, e1); locus = ",".join(sorted({x[2] for x in MK[H][c] if x[0] < e1 and s1 < x[1]})) or "."
    labs = collections.Counter()
    for a, b, lab in cs:
        o = max(0, min(e1, b) - max(s1, a))
        if o: labs[lab.split("(")[0]] += o
    bed = f"{c}\t{s1}\t{e1}\n"; d = {}
    for Q in (0, 20):
        x = subprocess.run([ST, "bedcov", "-Q", str(Q), "-j", "--reference", f"illumina/ref/{H}.decoy.fa", "/dev/stdin", f"illumina/cram/{H}.illumina_cell.cram"],
                           input=bed, capture_output=True, text=True, check=True).stdout.split()
        d[Q] = int(x[3]) / L1
    rel = d[0] / MD[H]; dist = int(r["dist_to_end"])
    cl = ("immune" if imm >= 0.5 * L1 else "satellite" if sat >= 0.5 * L1 else "chrom_end" if dist < 500000 else
          "low_depth" if rel < 0.5 else "collapsed" if rel > 1.5 else "other")
    out.append({**r, "v131_start": s1 + 1, "v131_end": e1, "censat_bp": sat, "censat_labels": ",".join(f"{k}:{v}" for k, v in labs.most_common()) or ".",
                "rDNA_bp": rdna, "gap_bp": gap, "immune_bp": imm, "immune_locus": locus, "depth_all": round(d[0], 1), "depth_q20": round(d[20], 1),
                "median_dp": MD[H], "depth_rel": round(rel, 2), "class": cl})
    log(f"{H} {c}:{r['start']}-{r['end']} {r['error_kmers']} error k-mers -> {cl} (cenSat {sat}, mask {imm} {locus}, depth {d[0]:.1f}/{MD[H]})")
with open(O, "w") as f:
    w = csv.DictWriter(f, fieldnames=list(out[0].keys()), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(out)
S = collections.Counter(); N = collections.Counter()
for x in out: S[(x["hap"], x["class"])] += int(x["error_kmers"]); N[(x["hap"], x["class"])] += 1
with open(O + ".summary.tsv", "w") as f:
    f.write("hap\tclass\tregions\terror_kmers\n"); [f.write(f"{h}\t{c}\t{N[(h, c)]}\t{v}\n") for (h, c), v in sorted(S.items())]
T = collections.Counter(); [T.update({c: v}) for (h, c), v in S.items()]
log(f"DONE: error k-mers per class {dict(T)}")
