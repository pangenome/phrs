"""covariate tables (arm_covariates.py) of several genomes with a value for every arm: an arm without an end in a genome (genome_domains.py) gets the median compartment of the other genomes. Alu and L1 content are the same in all tables. usage: fill_compartments.py OUT_DIR NAME=TABLE [NAME=TABLE ..]"""
import csv, statistics, sys
T = {n: {r["arm"]: r for r in csv.DictReader(open(p), delimiter="\t")} for n, p in (a.split("=") for a in sys.argv[2:])}; A = sorted(set().union(*T.values()))
for a in A: assert len({(t[a]["alu"], t[a]["l1"]) for t in T.values() if a in t}) == 1, a
for n, t in T.items():
    with open(f"{sys.argv[1]}/{n}.armcov_rep.tsv", "w") as o:
        print("arm", "compartment", "alu", "l1", sep="\t", file=o)
        for a in A:
            v = [u for m, u in T.items() if a in u]; print(a, t[a]["compartment"] if a in t else f"{statistics.median(float(u[a]['compartment']) for u in v):.6f}", v[0][a]["alu"], v[0][a]["l1"], sep="\t", file=o)
    print(n, len(t), "arms with an own compartment, median of the other genomes for", *([a for a in A if a not in t] or ["none"]), flush=True)
