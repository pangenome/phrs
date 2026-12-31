#!/usr/bin/env python3
"""Pore-C and CiFi monomer calibration: recompute the monomer edit/length statistics from the raw
contact_reads tables (real and simulated) and restriction-motif counts from the read sequences.
Output: tables/porec_cifi_monomer_calibration.tsv
"""
import collections, csv, glob, gzip, os, sys
import numpy as np

SIM = "/moosefs/guarracino/HPRCv2/PHR_III/simhic_final33"
OUT = "/home/erikg/phrs/reconciliation/lanes/C/tables"

def stats_from_files(files, motif, label):
    n = collections.Counter(); lens = collections.defaultdict(list); eds = collections.defaultdict(list)
    # sample capped lists for quantiles to control memory
    rng = np.random.default_rng(1)
    for p in files:
        op = gzip.open if p.endswith(".gz") else open
        with op(p, "rt") as f:
            rd = csv.DictReader(f, delimiter="\t")
            for x in rd:
                reg = x["region"]; L = int(x["length"]); ed = int(x["edits"]); al = int(x["aligned"])
                seq = x["sequence"]
                mot = seq.count(motif) if motif else -1
                for k in (reg, "all"):
                    n[k, "n"] += 1; n[k, "ed"] += ed; n[k, "al"] += al; n[k, "len"] += L
                    n[k, "zero"] += ed == 0; n[k, "one"] += ed == 1; n[k, "two"] += ed == 2; n[k, "ge3"] += ed >= 3
                    n[k, "motif"] += mot; n[k, "len_motif_rows"] += (mot >= 0)
                    n[k, "n_N"] += seq.count("N")
                if len(lens[reg]) < 100000:
                    lens[reg].append(L); eds[reg].append(ed)
    rows = []
    for k in sorted({a for a, b in n if b == "n"}):
        c = n; m = c[k, "n"]
        lv = np.array(lens[k]) if lens[k] else np.array([np.nan]); ev = np.array(eds[k]) if eds[k] else np.array([np.nan])
        rows.append(dict(dataset=label, region=k, n_monomers=int(m), mean_length=c[k, "len"] / m,
                         median_length=float(np.median(lv)), mean_edits=c[k, "ed"] / m, median_edits=float(np.median(ev)),
                         mean_edits_per_aligned=c[k, "ed"] / max(c[k, "al"], 1),
                         pct_zero=100 * c[k, "zero"] / m, pct_one=100 * c[k, "one"] / m,
                         pct_two=100 * c[k, "two"] / m, pct_3plus=100 * c[k, "ge3"] / m,
                         mean_motif_per_monomer=(c[k, "motif"] / m if motif else np.nan),
                         pct_N_bases=100 * c[k, "n_N"] / max(c[k, "len"], 1)))
    return rows

rows = []
root = f"{SIM}/realdist/contact_reads"
# Real Pore-C: contact_reads/porec1.part*.tsv.gz + porec2.part*
porec_real = sorted(glob.glob(f"{root}/porec1.part*.tsv.gz")) + sorted(glob.glob(f"{root}/porec2.part*.tsv.gz"))
print("porec real files", len(porec_real), flush=True)
rows += stats_from_files(porec_real, "CATG", "Pore-C real")
rows += stats_from_files([f"{SIM}/realdist/contact_reads/psim121.tsv.gz"], "CATG", "Pore-C sim psim121")
rows += stats_from_files([f"{SIM}/flank_bridge/point3/psim121g.tsv.gz"], "CATG", "Pore-C sim psim121g")
# CiFi real
cifi_real = sorted(glob.glob(f"{root}/cifi.part*.tsv.gz"))
print("cifi real files", len(cifi_real), flush=True)
rows += stats_from_files(cifi_real, "GATC", "CiFi real")
# CiFi simulated: ctl/cifi.phr.tsv.gz and ctl/cifi.control.tsv.gz (identify by monomer count)
rows += stats_from_files([f"{root}/ctl/cifi.phr.tsv.gz"], "GATC", "CiFi sim ctl/cifi.phr")
rows += stats_from_files([f"{root}/ctl/cifi.control.tsv.gz"], "GATC", "CiFi sim ctl/cifi.control")

with open(f"{OUT}/porec_cifi_monomer_calibration.tsv", "w") as o:
    H = list(rows[0].keys()); o.write("\t".join(H) + "\n")
    for r in rows:
        o.write("\t".join(f"{r[h]:.6g}" if isinstance(r[h], float) else str(r[h]) for h in H) + "\n")
print(open(f"{OUT}/porec_cifi_monomer_calibration.tsv").read())
