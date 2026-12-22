#!/usr/bin/env python3
"""R1-M9: the paper's CHM13 V7 ontology enrichment with copies collapsed to families (one unit per gene family).

The referee asked for the enrichment "with copies collapsed to families". The published test (V7) counts every physical
gene copy; the letter so far removed each term's largest family. Here the unit is the family (functional_source_id of
the V6 copy map, the family of response/notes/M9_enrichment_dependence.md and m9_matched_sd_enrichment.py):
  population N  every family with at least one ontology-eligible CHM13 copy
  target K      families with at least one eligible copy whose midpoint (primary) or any base (sensitivity) lies in a PHR
  background    the complete set complement of the target families (as V7 uses the complement of the PHR copies)
  a_T           target families of which at least one target copy carries term T          (rule 'target_copies')
  c_T           background families of which at least one copy carries T
  test          the V7 exact hypergeometric upper tail P[X >= a | N, M = a + c, K], BH within collection (GO_BP, GO_MF,
                GO_CC, Reactome) and Holm over all 31,235 frozen hypotheses; supported = BH <= 0.05 and Holm <= 0.05
Variant 'any_copy': a target family counts for T if any of its copies anywhere carries T.
Regression first: v7.infer_term_results on the same membership must reproduce REF_TERM_RESULTS (the final-set V7 run:
integers and decisions identical, p/q to relative 1e-9) and its supported midpoint terms.
Records of one gene on the same DNA count once (one_copy_per_locus.py).
usage: m9_family_collapsed.py V7_DIR PHR_BED REF_TERM_RESULTS OUT_DIR"""
import collections, hashlib, importlib.util, json, sys, time
from pathlib import Path

v7dir, bed_path, ref_path, out = map(Path, sys.argv[1:5])
log = lambda *m: print(time.strftime("%Y-%m-%d %H:%M:%S %Z"), *m, file=sys.stderr, flush=True)
def die(m): log("FATAL", m); sys.exit(1)
spec = importlib.util.spec_from_file_location("v7", v7dir / "v7_copy_enrichment.py")
v7 = importlib.util.module_from_spec(spec); spec.loader.exec_module(v7)
out.mkdir(parents=True, exist_ok=False)
for p in (v7dir / "v7_copy_enrichment.py", v7.COPY_MAP, v7.COPY_EDGES, v7.HYPOTHESES, bed_path, ref_path):
    log(f"input {p} bytes {p.stat().st_size} sha256 {hashlib.sha256(p.read_bytes()).hexdigest()}")
fz = v7.validate_frozen_inputs()
if fz["status"] != "PASS": die(f"V7 frozen-input validation failed: {fz['errors']}")
log("V7 frozen-input validation PASS")
copies = list(v7.read_rows(v7.COPY_MAP)); hyps = list(v7.read_rows(v7.HYPOTHESES))
import one_copy_per_locus
copies, kept_edges, hyps = one_copy_per_locus.apply(v7, copies, hyps, log)
elig = {r["copy_id"]: r for r in copies if int(r["closure_term_count"]) > 0}
log(f"copy map rows {len(copies)}; ontology-eligible {len(elig)} (dropped {len(copies) - len(elig)}: no GO/Reactome term); hypotheses {len(hyps)}")

iv = collections.defaultdict(list)
for l in open(bed_path):
    if l.strip() and not l.startswith("#"): f = l.split("\t"); iv[f[0]].append((int(f[1]), int(f[2])))
log(f"{bed_path}: {sum(map(len, iv.values()))} intervals, {sum(e - s for v in iv.values() for s, e in v)} bp")
mem = {"midpoint": {}, "overlap": {}}
for r in copies:  # the V6 join rule, as m9_matched_sd_enrichment.py
    s0, e0 = int(r["start0"]), int(r["end0"]); m0 = (s0 + e0) // 2; L = iv.get(r["seqid"], [])
    h = [x for x in L if x[0] <= m0 < x[1]]
    if len(h) > 1: die(f"copy {r['copy_id']} midpoint in {len(h)} intervals")
    mem["midpoint"][r["copy_id"]] = int(bool(h)); mem["overlap"][r["copy_id"]] = int(any(x[0] < e0 and s0 < x[1] for x in L))
for a in mem: log(f"{a}: PHR copies all {sum(mem[a].values())}, eligible {sum(mem[a][c] for c in elig)}")

# regression: the published copy-level test on this membership
log("regression: copy-level V7 inference start")
rows = [dict(r, phr_midpoint_cn=str(mem["midpoint"][r["copy_id"]]), phr_any_overlap_cn=str(mem["overlap"][r["copy_id"]])) for r in copies]
res, audit = v7.infer_term_results(rows, kept_edges(), hyps)
ref = list(v7.read_rows(ref_path))
if len(ref) != len(res): die(f"rows {len(res)} != reference {len(ref)}")
INT = ("assignment", "collection", "relation", "term_id", "a_T", "b_T", "c_T", "d_T", "M_T_genome_burden", "K_phr_total", "N_eligible_total", "primary_support", "sensitivity_support")
FL = ("p_exact_upper", "bh_q_within_collection", "holm_p_global")
nint = sum(any(str(x[k]) != str(y[k]) for k in INT) for x, y in zip(ref, res))
rel = max(abs(float(x[k]) - float(y[k])) / max(abs(float(x[k])), 1e-300) for x, y in zip(ref, res) for k in FL)
pub = [r for r in res if r["assignment"] == "midpoint" and r["primary_support"]]
log(f"regression: audit {json.dumps(audit)}; rows with integer/decision differences {nint}; max relative p/q difference {rel:.3e}; supported midpoint terms {len(pub)}")
nref = sum(r["primary_support"] == "1" for r in ref)
if nint or rel > 1e-9 or len(pub) != nref: die(f"copy-level test does not reproduce REF_TERM_RESULTS ({nref} supported terms)")
log(f"regression PASS: copy-level results equal the published final-set V7 TERM_RESULTS, {len(pub)} supported terms")

fam = {c: r["functional_source_id"] for c, r in elig.items()}
sym = {r["functional_source_id"]: r["functional_source_symbol"] for r in elig.values()}
fams = set(fam.values()); log(f"families (functional_source_id) with an eligible copy: {len(fams)}")
hidx = {(h["collection"], h["relation"], h["term_id"]): i for i, h in enumerate(hyps)}
f_all = collections.defaultdict(set); f_tgt = {a: collections.defaultdict(set) for a in mem}; ne = 0
log("edge pass start")
for e in kept_edges():
    i = hidx[(v7.collection_for(e), e["relation"], e["term_id"])]; c = e["copy_id"]; f = fam[c]; ne += 1
    f_all[f].add(i)
    for a in mem:
        if mem[a][c]: f_tgt[a][f].add(i)
log(f"edge pass end: {ne} edges; {len(f_all)} families with terms")
if set(f_all) != fams: die("families without edges")

summ, tables = {}, {}
for a in mem:
    T = {fam[c] for c in elig if mem[a][c]}; N, K = len(fams), len(T)
    nb = collections.Counter(i for f in fams - T for i in f_all[f])
    for rule in ("target_copies", "any_copy"):
        na = collections.Counter(i for f in T for i in (f_tgt[a][f] if rule == "target_copies" else f_all[f]))
        p = [v7.exact_upper_tail(N, na[i] + nb[i], K, na[i]) for i in range(len(hyps))]
        holm = v7.adjust_holm(p); q = [1.0] * len(hyps)
        for col in v7.COLLECTIONS:
            idx = [i for i, h in enumerate(hyps) if h["collection"] == col]
            for j, v in zip(idx, v7.adjust_bh([p[i] for i in idx])): q[j] = v
        sup = [i for i in range(len(hyps)) if q[i] <= 0.05 and holm[i] <= 0.05]
        tables[(a, rule)] = (na, nb, p, q, holm, N, K)
        copy_sup = {int(r["hypothesis_index"]) for r in res if r["assignment"] == a and float(r["bh_q_within_collection"]) <= 0.05 and float(r["holm_p_global"]) <= 0.05}
        s = dict(N_families=N, K_target_families=K, supported=len(sup), supported_among_copy_supported=len(set(sup) & copy_sup),
                 copy_supported=len(copy_sup), nominal_p05_among_copy_supported=sum(p[i] <= 0.05 for i in copy_sup),
                 bh05_among_copy_supported=sum(q[i] <= 0.05 for i in copy_sup),
                 supported_terms=[f"{hyps[i]['collection']}|{hyps[i]['relation']}|{hyps[i]['term_id']}|{hyps[i]['term_name']}|a={na[i]}/{K}|M={na[i] + nb[i]}/{N}|p={p[i]:.3g}|q={q[i]:.3g}|holm={holm[i]:.3g}" for i in sorted(sup, key=lambda i: p[i])],
                 target_families=sorted(f"{sym[f]} ({f})" for f in T))
        summ[f"{a}.{rule}"] = s
        log(f"{a} {rule}: N {N} families, K {K} target families; supported {len(sup)}; of the {len(copy_sup)} copy-level supported terms: "
            f"{s['supported_among_copy_supported']} supported, {s['bh05_among_copy_supported']} BH<=0.05, {s['nominal_p05_among_copy_supported']} nominal p<=0.05")
        for t in s["supported_terms"]: log(f"   supported {t}")

cols = ["collection", "relation", "term_id", "term_name", "copy_a", "copy_K", "copy_M", "copy_N", "copy_p", "copy_holm"]
for rule in ("target_copies", "any_copy"):
    cols += [f"{rule}_{k}" for k in ("a", "K", "M", "N", "fold", "p", "bh_q", "holm", "supported")]
mid = {int(r["hypothesis_index"]): r for r in res if r["assignment"] == "midpoint"}
keep = sorted({int(r["hypothesis_index"]) for r in pub} | {i for rule in ("target_copies", "any_copy") for i in range(len(hyps))
               if tables[("midpoint", rule)][3][i] <= 0.05 and tables[("midpoint", rule)][4][i] <= 0.05})
with open(out / "M9_FAMILY_COLLAPSED.midpoint.tsv", "w") as fh:
    fh.write("\t".join(cols) + "\n")
    for i in keep:
        r = mid[i]; v = [r["collection"], r["relation"], r["term_id"], r["term_name"], r["a_T"], r["K_phr_total"], r["M_T_genome_burden"], r["N_eligible_total"], "%.3e" % float(r["p_exact_upper"]), "%.3e" % float(r["holm_p_global"])]
        for rule in ("target_copies", "any_copy"):
            na, nb, p, q, holm, N, K = tables[("midpoint", rule)]; M = na[i] + nb[i]
            v += [na[i], K, M, N, "%.3f" % ((na[i] / K) / (M / N)) if M else "NA", "%.3e" % p[i], "%.3e" % q[i], "%.3e" % holm[i], int(q[i] <= 0.05 and holm[i] <= 0.05)]
        fh.write("\t".join(map(str, v)) + "\n")
log(f"wrote {out / 'M9_FAMILY_COLLAPSED.midpoint.tsv'} ({len(keep)} rows)")
json.dump(summ, open(out / "M9_FAMILY_COLLAPSED.summary.json", "w"), indent=1); log(f"wrote {out / 'M9_FAMILY_COLLAPSED.summary.json'}; done")
