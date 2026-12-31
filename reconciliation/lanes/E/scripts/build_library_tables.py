#!/usr/bin/env python3
"""Library, strain, duplicate and mapping-quality tables for the mouse Hi-C data.

Writes:
  tables/library_runs.tsv            per-run (stage x replicate) read/valid/duplicate and PHR-contact counts
  tables/mapq_mantel.tsv             haploid-PHR Mantel rho vs similarity at MAPQ thresholds
  tables/strain_check.tsv            B6+CAST genotype check, summarized with CAST chrX separated
  tables/library_facts.tsv           key/value provenance and technical facts
"""
import collections, csv, glob, json, os
import numpy as np
from scipy.stats import rankdata

B = "/moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T/b6remap"
X = "/moosefs/guarracino/HPRCv2/PHR_III/simhic_final33"
STAGES = ["leptotene", "zygotene", "pachytene", "diplotene"]
MAPS = [f"{s}_rep{r}" for s in STAGES for r in (1, 2)]
SRR = {"leptotene_rep1": "SRR12376885", "leptotene_rep2": "SRR12376886",
       "zygotene_rep1": "SRR12376887", "zygotene_rep2": "SRR12376888",
       "pachytene_rep1": "SRR12376889", "pachytene_rep2": "SRR12376890",
       "diplotene_rep1": "SRR12376891", "diplotene_rep2": "SRR12376892"}
SPOTS = {"leptotene_rep1": 562169655, "leptotene_rep2": 780571465,
         "zygotene_rep1": 679735837, "zygotene_rep2": 771263660,
         "pachytene_rep1": 691238458, "pachytene_rep2": 726559838,
         "diplotene_rep1": 962267888, "diplotene_rep2": 834375949}


def read_mergestat(m, st):
    d = {}
    for l in open(f"{B}/hicpro/merged/{m}/stats/{m}_allValidPairs.mergestat"):
        k, v = l.split(); d[k] = int(v)
    return d


def mapq_counts(m):
    """Counts by minimum MAPQ from b6remap/mapq/<m>.tsv; all=all valid pairs, pair=PHR-PHR contacts."""
    out = collections.defaultdict(lambda: collections.Counter())
    for l in open(f"{B}/mapq/{m}.tsv"):
        k, a, b, q, n = l.split("\t"); q = int(q); n = int(n)
        out[k][q] += n
    return out


def read_haploid_dist():
    rows = [l.rstrip("\n").split("\t") for l in open(f"{B}/phr_1Mb/similarity_1Mb/mouse.dist_matrix.tsv")]
    arms = rows[0][1:]; d = {}
    for r in rows[1:]:
        for b, v in zip(arms, r[1:]):
            if v not in ("", "NA", "nan"):
                d[tuple(sorted((r[0], b)))] = float(v)
    return arms, d


def main():
    os.makedirs("tables", exist_ok=True)
    # orientation counts for extra columns
    cert = collections.Counter(); strict = collections.Counter()
    for m in MAPS:
        d = json.load(open(f"work/{m}.json"))
        for k, v in d["summary"].items():
            if k.endswith("\tcertain"): cert[m] = v["contacts"]
            if k.endswith("\tcertain, 9 extra edits"): strict[m] = v["contacts"]

    rows = []
    for m in MAPS:
        st = m.split("_rep")[0]
        mg = read_mergestat(m, st)
        mq = mapq_counts(m)
        allp = mq["all"]; pair = mq["pair"]
        n_all = sum(allp.values()); n_pair = sum(pair.values())
        rows.append(dict(map=m, srr=SRR[m], stage=st, rep=int(m.split("_rep")[1]),
                         read_pairs_sra=SPOTS[m],
                         valid_interaction_raw=mg["valid_interaction"],
                         valid_interaction_rmdup=mg["valid_interaction_rmdup"],
                         duplicate_pairs_removed=mg["valid_interaction"] - mg["valid_interaction_rmdup"],
                         duplicate_pct=round(100 * (1 - mg["valid_interaction_rmdup"] / mg["valid_interaction"]), 2),
                         trans_interaction=mg["trans_interaction"], cis_interaction=mg["cis_interaction"],
                         cis_short=mg["cis_shortRange"], cis_long=mg["cis_longRange"],
                         all_pairs_mapq_sum=n_all,
                         phr_pair_interchrom_contacts=n_pair,
                         phr_pair_mapq0=pair[0], phr_pair_mapq1=pair[1],
                         phr_pair_mapq_ge2=sum(v for q, v in pair.items() if q >= 2),
                         phr_pair_mapq_ge10=sum(v for q, v in pair.items() if q >= 10),
                         phr_pair_mapq_ge20=sum(v for q, v in pair.items() if q >= 20),
                         phr_pair_mapq_ge30=sum(v for q, v in pair.items() if q >= 30),
                         phr_pair_mapq_ge2_pct=round(100 * sum(v for q, v in pair.items() if q >= 2) / n_pair, 3),
                         all_valid_mapq_ge2_pct=round(100 * sum(v for q, v in allp.items() if q >= 2) / n_all, 3),
                         contact_reads_contacts=json.load(open(f"work/{m}.json"))["n_contacts"],
                         certain=cert[m], strict=strict[m]))
    cols = list(rows[0].keys())
    with open("tables/library_runs.tsv", "w") as o:
        o.write("\t".join(cols) + "\n")
        for r in rows:
            o.write("\t".join(str(r[c]) for c in cols) + "\n")
    print("library runs written", len(rows))

    # ---- MAPQ-resolved Mantel on the haploid PHR set (same code as mapq_test.py)
    arms, dist = read_haploid_dist()
    PH = [l.split() for l in open(f"{B}/mapq/phrs.txt")]
    A = [p[3] for p in PH]; ch = [p[0] for p in PH]
    ln = np.array([int(p[2]) - int(p[1]) + 1 for p in PH])
    ix = {a: i for i, a in enumerate(A)}
    # similarity matrix in PH order (same arms as distance matrix)
    S = np.full((27, 27), np.nan)
    for r in [l.rstrip("\n").split("\t") for l in open(f"{B}/phr_1Mb/similarity_1Mb/mouse.dist_matrix.tsv")][1:]:
        for b, v in zip([l.rstrip("\n").split("\t") for l in open(f"{B}/phr_1Mb/similarity_1Mb/mouse.dist_matrix.tsv")][0][1:], r[1:]):
            if r[0] in ix and b in ix and v not in ("", "NA", "nan") and r[0] != b:
                S[ix[r[0]], ix[b]] = 1 - float(v)
    def rho(Y, keep, nperm=1000):
        I, J = np.where(np.triu(np.ones((27, 27)), 1) > 0)
        ok = np.array([ch[i] != ch[j] and keep[i] and keep[j] and np.isfinite(Y[i, j]) for i, j in zip(I, J)])
        I, J = I[ok], J[ok]; T = sorted(set(I) | set(J))
        if len(T) < 5 or np.ptp(Y[I, J]) == 0: return None, 0, 0
        ry = rankdata(Y[I, J]); obs = float(np.corrcoef(rankdata(S[I, J]), ry)[0, 1])
        g = np.random.default_rng(7); id_ = np.arange(27); cnt = 0
        for _ in range(nperm):
            q = id_.copy(); q[T] = g.permutation(T)
            if np.corrcoef(rankdata(S[q[I], q[J]]), ry)[0, 1] >= obs - 1e-12: cnt += 1
        return obs, len(T), (cnt + 1) / (nperm + 1)
    mqrows = []
    for st in STAGES:
        files = glob.glob(f"{B}/mapq/{st}_rep*.tsv")
        for q in (0, 1, 2, 10, 20, 30):
            D = np.zeros((27, 27)); own = np.zeros(27)
            for f in files:
                for l in open(f):
                    k, a, b, mm, n = l.split("\t"); mm = int(mm); n = int(n)
                    if mm < q: continue
                    if k == "pair" and ch[ix[a]] != ch[ix[b]]:
                        D[ix[a], ix[b]] += n; D[ix[b], ix[a]] += n
                    elif k == "phr" and a in ix:
                        own[ix[a]] += n
            keep_all = np.ones(27, bool); keep_noxy = np.array([not c.startswith(("chrX", "chrY")) for c in ch])
            r1, n1, p1 = rho(D / np.outer(ln, ln), keep_all)
            r2, n2, p2 = rho(D / np.maximum(np.outer(own, own), 1), keep_all & (own > 0))
            r3, n3, p3 = rho(D / np.outer(ln, ln), keep_noxy)
            mqrows.append(dict(stage=st, mapq_min=q, pairs_contacts=int(np.triu(D, 1).sum()),
                               arm_pairs_with_contact=int((np.triu(D, 1) > 0).sum()),
                               rho_all_by_length="" if r1 is None else round(r1, 4),
                               n_arms_all=n1, p_all="" if r1 is None else round(p1, 4),
                               rho_all_by_coverage="" if r2 is None else round(r2, 4),
                               rho_noxy_by_length="" if r3 is None else round(r3, 4), n_arms_noxy=n3))
    cols = ["stage", "mapq_min", "pairs_contacts", "arm_pairs_with_contact", "rho_all_by_length",
            "n_arms_all", "p_all", "rho_all_by_coverage", "rho_noxy_by_length", "n_arms_noxy"]
    with open("tables/mapq_mantel.tsv", "w") as o:
        o.write("\t".join(cols) + "\n")
        for r in mqrows: o.write("\t".join(str(r[c]) for c in cols) + "\n")
    print("mapq mantel written", len(mqrows))

    # ---- strain check: add CAST non-X share
    srows = []
    raw = {}
    for r in csv.DictReader(open(f"{B}/strain_check.tsv"), delimiter="\t"):
        raw[r["run"]] = r
    for f in sorted(glob.glob(f"{B}/strain_hits.SRR*.tsv.gz")):
        run = f.split("strain_hits.")[-1].split(".tsv")[0]
        castx = 0; cast = 0; tot = 0
        import gzip
        for l in gzip.open(f, "rt"):
            chr_, pos, mq, AS, XS = l.split(); tot += 1
            if chr_.endswith("_MATERNAL"):
                cast += 1
                if chr_.startswith("chrX"): castx += 1
        r = dict(raw[run])
        r["mapq30_CAST_nonX"] = cast - castx
        r["CAST_share_nonX"] = round((cast - castx) / tot, 5)
        r["CAST_chrX"] = castx
        srows.append(r)
    cols = ["run", "reads", "mapped", "mapq30", "mapq30_B6", "mapq30_CAST", "CAST_share",
            "CAST_chrX", "mapq30_CAST_nonX", "CAST_share_nonX", "seconds"]
    with open("tables/strain_check.tsv", "w") as o:
        o.write("\t".join(cols) + "\n")
        for r in srows: o.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")

    # ---- facts table
    facts = [
        ("dataset", "Zuo et al. 2021 Nat Commun 12:5827; GEO GSE155638; SRR12376885-SRR12376892"),
        ("stages", "leptotene, zygotene, pachytene, diplotene; 2 replicates each; 8 paired-end runs"),
        ("library_assay", "Hi-C (HiC-Pro 3.0.0; bowtie2 --very-sensitive-local -L 30 --score-min G,20,8 --local --reorder)"),
        ("read_length_bp", "150 (all 872,348 monomer rows of leptotene_rep1 contact_reads table; length column)"),
        ("restriction_enzyme_motif", "GATC (DpnII/MboI; used by contact_direction.py); 120-bp minor satellite unit has 0 GATC; HiC-Pro config has empty LIGATION_SITE and GENOME_FRAGMENT (no fragment-aware filtering)"),
        ("diploid_reference", "B6.PanSN.fa (GCA_964188535, chr1-19 + unplaced) + CAST.PanSN.fa; 78 trimmed 1 Mb flanks, 49 PHRs, 27 arms; chrX present only as chrX_MATERNAL"),
        ("haploid_reference", "B6 chr1-19 (B6.PanSN.fa) + mhaESC v1.1 chrX/chrY + chrM (index_b6xym); 27 PHRs on 27 ends"),
        ("phr_sets", "published 49-PHR diploid set (344 arm pairs; 318 after sat050) vs haploid 27-PHR set (345 arm pairs; 27 ends)"),
        ("strain_check", "first 1M R1 reads/run to B6+CAST diploid index: 13.5-21.0% MAPQ30 reads on CAST; 97% of those are chrX_MATERNAL (no chrX_PATERNAL in index); CAST non-X share 0.38-0.52%, consistent with B6"),
        ("duplicate_handling", "HiC-Pro RM_DUP=1: merge_persample removes duplicate pairs by (chr1, chr2, pos1, pos2, strand1, strand2); 21.5-42.0% of raw valid pairs are removed as duplicates by position (e.g. leptotene_rep1 554,727,909 -> 382,782,273)"),
        ("mapq_handling", "HiC-Pro MIN_MAPQ=0; RM_MULTI=0, RM_SINGLETON=1; of PHR-PHR interchromosomal pairs, 97.0-98.9% have both-mate minimum MAPQ 0-1, 1.1-3.0% >=2, 0-9 contacts per map (3-13 per stage) >=20"),
        ("satellite_reference", "RepeatMasker 4.2.4 / Dfam 4.0 on 78 flanks: p-arm flank 95.89% satellite, q-arm 0.14%; p-arm PHRs 94.42% (15.61/16.53 Mb), q-arm PHRs 1.56% (0.03/2.10 Mb); mask bed has no chrX_PATERNAL/chrY_PATERNAL entries"),
    ]
    with open("tables/library_facts.tsv", "w") as o:
        o.write("item\tvalue\n")
        for k, v in facts: o.write(f"{k}\t{v}\n")
    print("facts written")

if __name__ == "__main__":
    main()
