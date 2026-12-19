#!/usr/bin/env python3
"""Per-read alleles of the HPRC HiFi and ONT reads (aligned to the same assembly) at the sites of the two TUBB8 conversion cases.
tract     HG03239 maternal 10p: the 9 tract sites, assembly allele = tract allele (T A G C G C A C A), alternative = paternal 10p allele (C G A G A T T T G)
junction  HG01884 maternal 18p: the 10p vs 18p diagnostic sites (tubb8_hg01884_18p_diagnostic_sites.tsv) in contig 39,936-46,069, assembly allele = call 10p-type or 18p-type
A read counts when it is primary (not secondary or supplementary) and covers every site that is required (tract: all 9, junction: the last 10p-type site 42,937 and the first 18p-type site 43,069).
Output: one row per read, then a summary per platform and MAPQ filter.
usage: proof_tubb8_site_reads.py tract BAM [BAM ...] --out F.tsv
       proof_tubb8_site_reads.py junction DIAGNOSTIC_SITES.tsv BAM [BAM ...] --out F.tsv"""
import collections, sys, time
import pysam

log = lambda *a: print(time.strftime("%F %T"), *a, file=sys.stderr, flush=True)
mode = sys.argv[1]; out = sys.argv[sys.argv.index("--out") + 1]; args = [a for a in sys.argv[2:] if a != "--out" and a != out]
TRACT = dict(zip([52472, 52490, 52499, 52506, 52511, 52514, 52528, 52531, 52655], zip("TAGCGCACA", "CGAGATTTG")))  # contig pos -> (assembly allele, paternal 10p allele)
if mode == "tract":
    bams, contig, sites, need = args, "HG03239#2#CM088765.1", {p: (a, b) for p, (a, b) in TRACT.items()}, list(TRACT)
else:
    diag = [l.split("\t") for l in open(args[0]).read().splitlines()[1:]]; bams, contig = args[1:], "HG01884#2#CM086429.1"
    sites = {int(d[0]): (d[1], d[3]) for d in diag if 39936 <= int(d[0]) <= 46069}  # (10p allele, 18p allele)
    need = [42937, 43069]; log(f"{len(sites)} diagnostic sites in 39,936-46,069, {sum(int(d[0]) <= 42937 for d in diag if int(d[0]) in sites)} at or left of 42,937")
lo, hi = min(sites), max(sites); rows = []
for path in bams:
    plat = "hifi" if "hifi" in path else "ont"; bam = pysam.AlignmentFile(path)
    for r in bam.fetch(contig, lo - 1, hi):
        if r.is_secondary or r.is_supplementary or r.is_unmapped: continue
        pm = {rp + 1: qp for qp, rp in r.get_aligned_pairs(matches_only=True)}
        if not (r.reference_start + 1 <= min(need) and r.reference_end >= max(need)): continue
        b = {p: (r.query_sequence[pm[p]] if p in pm else "-") for p in sites}
        if mode == "tract":
            s = "".join(b[p] for p in sorted(b)); rows.append((plat, r.query_name, r.mapping_quality, r.reference_start + 1, r.reference_end, "-" if r.is_reverse else "+", s,
                    sum(b[p] == sites[p][0] for p in sites), sum(b[p] == sites[p][1] for p in sites)))
        else:
            c = collections.Counter();
            for p, (a10, a18) in sites.items():
                side = "left" if p <= 42937 else "right"; x = b[p]
                c[(side, "10p" if x == a10 else "18p" if x == a18 else "gap" if x == "-" else "other")] += 1
            rows.append((plat, r.query_name, r.mapping_quality, r.reference_start + 1, r.reference_end, "-" if r.is_reverse else "+",
                         *[c[(s, t)] for s in ("left", "right") for t in ("10p", "18p", "other", "gap")]))
log(f"{len(rows)} reads span the required sites in {len(bams)} BAMs")
with open(out, "w") as fh:
    if mode == "tract": fh.write("platform\tread\tmapq\tref_start\tref_end\tstrand\talleles_at_9_sites\tn_tract_allele\tn_paternal10p_allele\n")
    else: fh.write("platform\tread\tmapq\tref_start\tref_end\tstrand\tleft_10p\tleft_18p\tleft_other\tleft_gap\tright_10p\tright_18p\tright_other\tright_gap\n")
    for r in rows: fh.write("\t".join(map(str, r)) + "\n")
    fh.write("# summary\n")
    for plat in ("hifi", "ont"):
        for mq in (0, 20):
            R = [r for r in rows if r[0] == plat and r[2] >= mq]
            A = [r for r in R if r[3] <= min(need) - 5000 and r[4] >= max(need) + 5000]  # also anchored 5 kb on each side
            if mode == "tract":
                fh.write(f"# {plat} MAPQ>={mq}: reads covering all 9 sites {len(R)}, with 9 of 9 tract alleles {sum(r[7] == 9 for r in R)}, with 8 or more {sum(r[7] >= 8 for r in R)}, with at least one paternal-10p allele {sum(r[8] > 0 for r in R)}; of the reads that also span 5 kb on each side: {len(A)} reads, {sum(r[7] == 9 for r in A)} with 9 of 9, {sum(r[8] > 0 for r in A)} with a paternal-10p allele\n")
            else:
                fh.write(f"# {plat} MAPQ>={mq}: reads spanning 42,937 and 43,069 {len(R)}; of them with all left-of-junction diagnostic bases 10p-type (no 18p-type) {sum(r[7] == 0 and r[6] > 0 for r in R)} "
                         f"and all right-of-junction diagnostic bases 18p-type (no 10p-type) {sum(r[10] == 0 and r[11] > 0 for r in R)}; left 10p-type bases {sum(r[6] for r in R)}, left 18p-type {sum(r[7] for r in R)}, right 10p-type {sum(r[10] for r in R)}, right 18p-type {sum(r[11] for r in R)}; of the reads that also span 5 kb on each side: {len(A)} reads, {sum(r[7] == 0 and r[6] > 0 for r in A)} all left 10p-type, {sum(r[10] == 0 and r[11] > 0 for r in A)} all right 18p-type\n")
log("wrote", out)
