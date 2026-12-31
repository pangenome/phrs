#!/usr/bin/env python3
"""Prepare the whole-genome edit-distance queries for the selected simulated contacts.

Reads r2_tables/sim_read_table.tsv (monomers of the bowtie2 re-mapping of the deterministically
replayed step2b reads), keeps contacts whose two mates remapped to the same clean-arm exact-flank
pair (sim_remap_summary.tsv status ok, same_pair=1) and own edits <= 10, and writes the deduplicated
(id, sequence, edits+8) query tables for genome_edits.

Outputs:
  r2_tables/sim_contact_universe.tsv  (one row per selected contact with per-mate own edits etc.)
  tmp/sim_edits_queries_{G}.tsv
  tmp/sim_mate_ids_{G}.tsv            (monomer -> query id)
"""
import collections, csv, os

L = "/home/erikg/phrs/reconciliation/lanes/C"
OUT = f"{L}/r2_tables"
TMP = f"{L}/tmp"

remap = {}
for r in csv.DictReader(open(f"{OUT}/sim_remap_summary.tsv"), delimiter="\t"):
    remap[(r["genome"], r["seed"], r["read"])] = r
mono = collections.defaultdict(dict)
for r in csv.DictReader(open(f"{OUT}/sim_read_table.tsv"), delimiter="\t"):
    mono[(r["genome"], r["seed"], r["read"])][r["monomer"].rsplit("/", 1)[-1]] = r

universe = []
queries = collections.defaultdict(dict)  # G -> (seq, k) -> id
mate_id = collections.defaultdict(list)  # G -> rows (monomer, id, own, base)
for (G, SD, rd_), ms in sorted(mono.items()):
    rm = remap.get((G, SD, rd_))
    if rm is None or rm["status"] != "ok" or rm["same_pair"] != "1":
        continue
    if set(ms) != {"1", "2"}:
        continue
    m1, m2 = ms["1"], ms["2"]
    e1, e2 = int(m1["edits"]), int(m2["edits"])
    if e1 > 10 or e2 > 10:
        continue
    # canonical arm order not needed; use the arms from the remapped alignment (same pair)
    a1, a2 = m1["arm"], m2["arm"]
    universe.append(dict(genome=G, seed=SD, read=rd_, arm_a=a1, arm_b=a2,
                         end_a=m1["end"], end_b=m2["end"],
                         chrom_a=m1["chrom"], chrom_b=m2["chrom"],
                         edits_a=e1, edits_b=e2,
                         mapq_a=m1["mapq"], mapq_b=m2["mapq"]))
    for tag, m in (("a", m1), ("b", m2)):
        key = (m["sequence"], int(m["edits"]) + 8)
        d = queries[G]
        if key not in d:
            d[key] = len(d)
        mon = f"{G}|{SD}|{rd_}|{tag}"
        base = m["chrom"]
        for suf in ("_MATERNAL", "_PATERNAL"):
            base = base.replace(suf, "")
        mate_id[G].append((mon, d[key], int(m["edits"]), base, m["chrom"]))

os.makedirs(TMP, exist_ok=True)
for G in ("CHM13", "HG002"):
    q = queries[G]
    with open(f"{TMP}/sim_edits_queries_{G}.tsv", "w") as o:
        for (seq, k), i in q.items():
            o.write(f"{i}\t{seq}\t{k}\n")
    with open(f"{TMP}/sim_mate_ids_{G}.tsv", "w") as o:
        o.write("monomer\tid\town\tbase_chrom\tchrom\n")
        for row in mate_id[G]:
            o.write("\t".join(map(str, row)) + "\n")
    print(G, "universe contacts", sum(1 for x in universe if x["genome"] == G),
          "unique query sequences", len(q), "monomers", len(mate_id[G]), flush=True)

with open(f"{OUT}/sim_contact_universe.tsv", "w") as o:
    H = list(universe[0].keys()); o.write("\t".join(H) + "\n")
    for r in universe:
        o.write("\t".join(str(r[h]) for h in H) + "\n")
print("wrote universe", len(universe))
