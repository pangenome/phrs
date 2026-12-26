"""domains of the ends of a genome for arm_covariates.py: the PHR and the next 600 kb. The end of a contig that is assigned to a chromosome but not placed (chr3_ACCESSION_random_PATERNAL) is named after its chromosome. Ends on contigs shorter than 10 Mb are left out, because the first eigenvector of a contig of a few Mb is no A/B compartment and its values grow as the number of bins falls (fill_compartments.py gives these arms a value). usage: genome_domains.py CALLS_TSV SAMPLE CONTIG_RENAME_TSV FAI OUT_TSV"""
import csv, re, sys
calls, sample, ren, fai, out = sys.argv[1:]; N = dict(l.rstrip("\n").split("\t")[:2] for l in open(ren)); size = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(fai)}; n = 0
with open(out, "w") as o:
    print("end", "chrom", "arm", "phr_start", "phr_end", "flank_start", "flank_end", "ext_start", "ext_end", sep="\t", file=o)
    for r in csv.DictReader(open(calls), delimiter="\t"):
        if not r["seq"].startswith(sample + "#") or r["region_start"] == ".": continue
        c, x = r["seq"].rsplit(":", 1); s = int(x.split("-")[0]) - 1; c = N.get(c, c.split("#")[-1] if sample == "CHM13" else None)
        if size[c] < 10000000: print(sample, c, size[c], "bp: left out", file=sys.stderr); continue
        q = r["arm"] == "qarm"; u, v = s + int(r["region_start"]), s + int(r["region_end"]); w = (max(u - 600000, 0), v) if q else (u, min(v + 600000, size[c])); n += 1
        print(re.sub(r"^(chr[0-9XY]+)_.*_random_(PATERNAL|MATERNAL)$", r"\1_\2", c) + ("_q" if q else "_p"), c, "q" if q else "p", u, v, u, v, *w, sep="\t", file=o)
print(sample, n, "ends", file=sys.stderr); assert n
