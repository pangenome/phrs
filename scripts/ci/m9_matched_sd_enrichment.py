#!/usr/bin/env python3
"""R1-M9: the paper's CHM13 V7 copy-number-aware ontology enrichment, with matched non-subtelomeric SD loci as target.

V7 (paper_prep/_brainstorming/chm13_copy_enrichment/ontology_v7) is an exact finite-population hypergeometric test:
for each of the 31,235 frozen (collection, relation, term) hypotheses it compares the term-bearing physical gene
copies whose midpoint lies in the target intervals (K copies) with the complete set complement of the
31,966 ontology-eligible CHM13 copies. There is no randomization null, so nothing assumes telomere-anchored blocks.
We call v7.infer_term_results unchanged and only swap the target membership columns (phr_midpoint_cn,
phr_any_overlap_cn) of the frozen V6 copy map, computed with the V6 join rule (midpoint0 = (start0+end0)//2 in
[s, e); any overlap s < end0 and start0 < e).

Targets:
  PHR     the 37 PHR intervals used by V7 (chm13.phrs.bed, sha256 03cc73f0...); must reproduce V7 byte for byte
  SD_CTRL the matched non-subtelomeric SD control loci (set == control in the matched-SD pairs table)
  SD_PHR  the SEDEF SD loci that overlap PHRs in the same table (set == PHR), the like-for-like SD-defined PHR set
Family dependence (as response/notes/M9_enrichment_dependence.md, source family = functional_source_id): for every
hypothesis with a_T > 0, remove the target copies of the term's largest family (ties: smallest family id);
  M9 rule:   p' = P[X >= a - aF | N, M, K - KF] (background held), BH within collection + global Holm over all rows;
  symmetric: p' = P[X >= a - aF | N - GF, M - mFT, K - KF], the family removed from the background as well.
usage: m9_matched_sd_enrichment.py V7_DIR PHR_BED PAIRS_TSV REF_TERM_RESULTS OUT_DIR
(env M9_PHR_FROZEN=0 for a PHR_BED other than the frozen V6 one, with REF_TERM_RESULTS from ontology_final_phr.py)"""
import collections, hashlib, importlib.util, json, sys, time
from pathlib import Path

v7dir, bed_path, pairs_path, ref_path, out = map(Path, sys.argv[1:6])
log = lambda *m: print(time.strftime("%Y-%m-%d %H:%M:%S %Z"), *m, file=sys.stderr, flush=True)
def die(m): log("FATAL", m); sys.exit(1)
spec = importlib.util.spec_from_file_location("v7", v7dir / "v7_copy_enrichment.py")
v7 = importlib.util.module_from_spec(spec); spec.loader.exec_module(v7)
out.mkdir(parents=True, exist_ok=False)
digest = lambda p, h: h(p.read_bytes()).hexdigest()
inputs = [v7dir / "v7_copy_enrichment.py", v7.COPY_MAP, v7.COPY_EDGES, v7.HYPOTHESES, bed_path, pairs_path, ref_path]
for p in inputs: log(f"input {p} bytes {p.stat().st_size} md5 {digest(p, hashlib.md5)} sha256 {digest(p, hashlib.sha256)}")
fz = v7.validate_frozen_inputs()
if fz["status"] != "PASS": die(f"V7 frozen-input validation failed: {fz['errors']}")
log("V7 frozen-input validation PASS")

copies = list(v7.read_rows(v7.COPY_MAP)); hyps = list(v7.read_rows(v7.HYPOTHESES))
import one_copy_per_locus
copies, kept_edges, hyps = one_copy_per_locus.apply(v7, copies, hyps, log)
elig = [r for r in copies if int(r["closure_term_count"]) > 0]
log(f"copy map rows {len(copies)}; ontology-eligible {len(elig)}; hypotheses {len(hyps)}")

def bed_intervals(path):
    iv = collections.defaultdict(list)
    for l in open(path):
        if l.strip() and not l.startswith("#"):
            f = l.split("\t"); iv[f[0]].append((int(f[1]), int(f[2])))
    return iv
def pairs_intervals(path, sets):
    iv, cls = collections.defaultdict(set), collections.Counter()
    for r in v7.read_rows(path):
        if r["set"] not in sets: continue
        for s in "AB":
            k = (r["chr" + s], int(r["start" + s]), int(r["end" + s]))
            if k[1:] not in iv[k[0]]: cls[r["class" + s]] += 1
            iv[k[0]].add(k[1:])
    return {c: sorted(v) for c, v in iv.items()}, cls
def membership(iv):
    mid, ovl = {}, {}
    for r in copies:
        s0, e0 = int(r["start0"]), int(r["end0"]); m0 = (s0 + e0) // 2; L = iv.get(r["seqid"], [])
        hits = [x for x in L if x[0] <= m0 < x[1]]
        if len(hits) > 1: die(f"copy {r['copy_id']} midpoint in {len(hits)} target intervals")
        mid[r["copy_id"]] = int(bool(hits)); ovl[r["copy_id"]] = int(any(x[0] < e0 and s0 < x[1] for x in L))
    return mid, ovl

phr_iv = bed_intervals(bed_path)
ctrl_iv, ctrl_cls = pairs_intervals(pairs_path, {"control"})
sdphr_iv, sdphr_cls = pairs_intervals(pairs_path, {"PHR"})
targets = {"PHR": phr_iv, "SD_CTRL": ctrl_iv, "SD_PHR": sdphr_iv}
for t, iv in targets.items():
    log(f"target {t}: {sum(map(len, iv.values()))} intervals, {sum(e - s for v in iv.values() for s, e in v)} bp, "
        f"{len(iv)} chromosomes" + (f"; classes {dict(ctrl_cls)}" if t == "SD_CTRL" else f"; classes {dict(sdphr_cls)}" if t == "SD_PHR" else ""))
if set(ctrl_cls) - {"peri", "interstitial", "acro"}: die(f"control loci with classes {dict(ctrl_cls)}")
ov = sum(1 for c, v in ctrl_iv.items() for s, e in v for ps, pe in phr_iv.get(c, []) if s < pe and ps < e)
log(f"control loci overlapping a PHR interval: {ov}")
if ov: die("control SD loci overlap PHR intervals")

mem = {t: membership(iv) for t, iv in targets.items()}
bad = sum(mem["PHR"][0][r["copy_id"]] != int(r["phr_midpoint_cn"]) or mem["PHR"][1][r["copy_id"]] != int(r["phr_any_overlap_cn"]) for r in copies)
log(f"PHR membership recomputed from {bed_path.name} vs frozen phr_midpoint_cn/phr_any_overlap_cn: {bad} of {len(copies)} rows differ")
import os
FROZEN = os.environ.get("M9_PHR_FROZEN", "1") == "1"  # 0: PHR_BED is a new PHR set, REF_TERM_RESULTS its own V7 run (ontology_final_phr.py)
if bad and FROZEN: die("PHR membership does not reproduce the frozen V6 columns")
if not FROZEN: log(f"M9_PHR_FROZEN=0: new PHR set, {bad} copies change membership; PHR target is checked against {ref_path}")
both = sum(mem["PHR"][0][r["copy_id"]] and mem["SD_CTRL"][0][r["copy_id"]] for r in copies)
log(f"copies with midpoint in both PHR and SD_CTRL: {both}")
for t, (mid, ovl) in mem.items():
    log(f"target {t}: copies by midpoint all {sum(mid.values())}, eligible {sum(mid[r['copy_id']] for r in elig)}; "
        f"by any overlap all {sum(ovl.values())}, eligible {sum(ovl[r['copy_id']] for r in elig)}")

hidx = {(h["collection"], h["relation"], h["term_id"]): i for i, h in enumerate(hyps)}
results = {}
for t, (mid, ovl) in mem.items():
    log(f"V7 inference start, target {t}")
    rows = [dict(r, phr_midpoint_cn=str(mid[r["copy_id"]]), phr_any_overlap_cn=str(ovl[r["copy_id"]])) for r in copies]
    res, audit = v7.infer_term_results(rows, kept_edges(), hyps)
    p = out / f"{t}.TERM_RESULTS.tsv.gz"; v7.write_rows(p, v7.TERM_FIELDS, res)
    results[t] = {a: [r for r in res if r["assignment"] == a] for a in ("midpoint", "overlap")}
    n = {a: sum(int(r["primary_support"] or r["sensitivity_support"]) for r in rs) for a, rs in results[t].items()}
    log(f"V7 inference end, target {t}: audit {json.dumps(audit)}; supported midpoint {n['midpoint']}, overlap {n['overlap']}; "
        f"wrote {p} sha256 {digest(p, hashlib.sha256)}")
# the committed V7 file was written by another Python build: integer cells and decisions must be identical,
# floating p/q values equal to a relative 1e-9 (last-digit rounding of lgamma/fsum differs between builds)
ref = list(v7.read_rows(ref_path)); new = list(v7.read_rows(out / "PHR.TERM_RESULTS.tsv.gz"))
if len(ref) != len(new): die(f"PHR rows {len(new)} != committed {len(ref)}")
INT = ("assignment", "collection", "relation", "term_id", "a_T", "b_T", "c_T", "d_T", "M_T_genome_burden", "K_phr_total",
       "N_eligible_total", "primary_support", "sensitivity_support")
FL = ("p_exact_upper", "bh_q_within_collection", "by_q_within_collection", "holm_p_global", "bonferroni_p_global")
nint = sum(any(x[k] != y[k] for k in INT) for x, y in zip(ref, new))
rel = [abs(float(x[k]) - float(y[k])) / max(abs(float(x[k])), 1e-300) for x, y in zip(ref, new) for k in FL]
nfl = sum(r > 0 for r in rel)
log(f"PHR target vs committed V7 TERM_RESULTS: {len(new)} rows; rows with any integer/decision difference {nint}; "
    f"p/q values differing {nfl} of {len(rel)}, max relative difference {max(rel):.3e}")
if nint or max(rel) > 1e-9: die("PHR target does not reproduce the committed V7 TERM_RESULTS")

# family dependence: one pass over the edges for target copies' terms and genome family-by-term counts
fam = {r["copy_id"]: r["functional_source_id"] for r in elig}
sym = {r["functional_source_id"]: r["functional_source_symbol"] for r in elig}
G = collections.Counter(fam.values())
tcopies = {cid for t in mem for a in (0, 1) for cid, v in mem[t][a].items() if v and cid in fam}
cterms, mFT = collections.defaultdict(list), collections.Counter()
log("edge pass for family dependence start")
for e in kept_edges():
    i = hidx[(v7.collection_for(e), e["relation"], e["term_id"])]
    mFT[(i, fam[e["copy_id"]])] += 1
    if e["copy_id"] in tcopies: cterms[e["copy_id"]].append(i)
log(f"edge pass end: {len(mFT)} (term, family) cells; {len(cterms)} target copies with terms")

def leaveout(t, a):
    rs, m = results[t][a], mem[t][0 if a == "midpoint" else 1]
    K, N = int(rs[0]["K_phr_total"]), int(rs[0]["N_eligible_total"])
    tc = [c for c in fam if m[c]]; KF = collections.Counter(fam[c] for c in tc)
    if len(tc) != K: die(f"{t} {a}: {len(tc)} eligible target copies != K {K}")
    per = collections.defaultdict(collections.Counter)
    for c in tc:
        for i in cterms[c]: per[i][fam[c]] += 1
    pm, ps, info = [1.0] * len(rs), [1.0] * len(rs), {}
    for i, r in enumerate(rs):
        if int(r["a_T"]) == 0: continue
        cnt = per[i]
        if sum(cnt.values()) != int(r["a_T"]): die(f"{t} {a} hypothesis {i}: contributor count {sum(cnt.values())} != a_T {r['a_T']}")
        best = max(cnt.values()); F = sorted(f for f, v in cnt.items() if v == best)[0]
        aa, M = int(r["a_T"]) - best, int(r["M_T_genome_burden"])
        pm[i] = v7.exact_upper_tail(N, M, K - KF[F], aa)
        ps[i] = v7.exact_upper_tail(N - G[F], M - mFT[(i, F)], K - KF[F], aa)
        info[i] = (F, best, KF[F], len(cnt))
    adj = {}
    for name, pv in (("m9", pm), ("sym", ps)):
        q = [0.0] * len(rs)
        for col in v7.COLLECTIONS:
            idx = [i for i, r in enumerate(rs) if r["collection"] == col]
            for j, v in zip(idx, v7.adjust_bh([pv[i] for i in idx])): q[j] = v
        adj[name] = (pv, q, v7.adjust_holm(pv))
    return info, adj, KF

sup = lambda r: float(r["bh_q_within_collection"]) <= 0.05 and float(r["holm_p_global"]) <= 0.05
fold = lambda r: r["fold_enrichment"]
summary, LO = {}, {}
for t in targets:
    for a in ("midpoint", "overlap"):
        info, adj, KF = leaveout(t, a); LO[(t, a)] = (info, adj)
        S = [i for i, r in enumerate(results[t][a]) if sup(r)]
        surv = {n: sum(adj[n][1][i] <= 0.05 and adj[n][2][i] <= 0.05 for i in S) for n in adj}
        nom = {n: sum(adj[n][0][i] <= 0.05 for i in S) for n in adj}
        bh = {n: sum(adj[n][1][i] <= 0.05 for i in S) for n in adj}
        dom = collections.Counter(sym[info[i][0]] for i in S)
        rs = results[t][a]
        summary[f"{t}.{a}"] = dict(K=int(rs[0]["K_phr_total"]), N=int(rs[0]["N_eligible_total"]), supported=len(S),
            by_collection=dict(collections.Counter(rs[i]["collection"] for i in S)),
            single_family_terms=sum(info[i][3] == 1 for i in S),
            leaveout_m9_survive=surv["m9"], leaveout_m9_nominal=nom["m9"], leaveout_m9_bh=bh["m9"],
            leaveout_sym_survive=surv["sym"], leaveout_sym_nominal=nom["sym"], leaveout_sym_bh=bh["sym"],
            dominant_family_terms=dict(dom.most_common()),
            target_families=len(KF), top_target_families={f"{sym[f]} ({f})": n for f, n in KF.most_common(12)})
        log(f"{t} {a}: {json.dumps(summary[f'{t}.{a}'])}")

# comparison table: every term supported (midpoint) in any target, plus the headline terms
HEAD = {"GO:0070317", "GO:0070316", "R-HSA-9819196", "R-HSA-9816359", "GO:0007286", "GO:0048515", "GO:0001764",
        "GO:0038146", "GO:1990700", "GO:0007608", "GO:0004984", "GO:0050911", "R-HSA-9752946"}
mids = {t: results[t]["midpoint"] for t in targets}
keep = [i for i in range(len(hyps)) if any(sup(mids[t][i]) for t in targets) or
        (hyps[i]["term_id"] in HEAD and any(int(mids[t][i]["a_T"]) for t in targets))]
cols = ["collection", "relation", "term_id", "term_name", "headline"]
for t in targets:
    cols += [f"{t}_{c}" for c in ("a", "K", "c", "fold", "p", "bh_q", "holm", "supported", "largest_family",
                                  "largest_family_copies", "n_families", "p_leaveout_m9", "survive_leaveout_m9",
                                  "p_leaveout_sym", "survive_leaveout_sym")]
tab = []
for i in keep:
    h = hyps[i]; row = dict(collection=h["collection"], relation=h["relation"], term_id=h["term_id"],
                            term_name=h["term_name"], headline=int(h["term_id"] in HEAD))
    for t in targets:
        r = mids[t][i]; info, adj = LO[(t, "midpoint")]; F = info.get(i)
        row.update({f"{t}_a": r["a_T"], f"{t}_K": r["K_phr_total"], f"{t}_c": r["c_T"], f"{t}_fold": fold(r),
                    f"{t}_p": "%.3e" % float(r["p_exact_upper"]), f"{t}_bh_q": "%.3e" % float(r["bh_q_within_collection"]),
                    f"{t}_holm": "%.3e" % float(r["holm_p_global"]), f"{t}_supported": int(sup(r)),
                    f"{t}_largest_family": f"{sym[F[0]]}" if F else "", f"{t}_largest_family_copies": F[1] if F else 0,
                    f"{t}_n_families": F[3] if F else 0,
                    f"{t}_p_leaveout_m9": "%.3e" % adj["m9"][0][i],
                    f"{t}_survive_leaveout_m9": int(sup(r) and adj["m9"][1][i] <= 0.05 and adj["m9"][2][i] <= 0.05),
                    f"{t}_p_leaveout_sym": "%.3e" % adj["sym"][0][i],
                    f"{t}_survive_leaveout_sym": int(sup(r) and adj["sym"][1][i] <= 0.05 and adj["sym"][2][i] <= 0.05)})
    tab.append(row)
tab.sort(key=lambda r: (-r["PHR_supported"], float(r["PHR_holm"]), -r["SD_CTRL_supported"], float(r["SD_CTRL_holm"])))
v7.write_rows(out / "M9_SD_COMPARISON.tsv", cols, tab)
log(f"wrote {out / 'M9_SD_COMPARISON.tsv'}: {len(tab)} terms")

P = {i for i in range(len(hyps)) if sup(mids["PHR"][i])}
for t in ("SD_CTRL", "SD_PHR"):
    T = {i for i in range(len(hyps)) if sup(mids[t][i])}
    shared = P & T
    sf = sum(LO[("PHR", "midpoint")][0][i][0] == LO[(t, "midpoint")][0][i][0] for i in shared)
    summary[f"PHR_vs_{t}"] = dict(PHR_supported=len(P), target_supported=len(T), shared=len(shared), PHR_only=len(P - T),
        target_only=len(T - P), shared_same_largest_family=sf,
        PHR_only_survive_leaveout_m9=sum(1 for i in P - T if LO[("PHR", "midpoint")][1]["m9"][1][i] <= 0.05 and LO[("PHR", "midpoint")][1]["m9"][2][i] <= 0.05),
        PHR_only_survive_leaveout_sym=sum(1 for i in P - T if LO[("PHR", "midpoint")][1]["sym"][1][i] <= 0.05 and LO[("PHR", "midpoint")][1]["sym"][2][i] <= 0.05),
        PHR_only_by_dominant_family=dict(collections.Counter(sym[LO[("PHR", "midpoint")][0][i][0]] for i in P - T).most_common()),
        shared_by_PHR_dominant_family=dict(collections.Counter(sym[LO[("PHR", "midpoint")][0][i][0]] for i in shared).most_common()),
        target_only_by_dominant_family=dict(collections.Counter(sym[LO[(t, "midpoint")][0][i][0]] for i in T - P).most_common()))
    log(f"PHR vs {t}: {json.dumps(summary[f'PHR_vs_{t}'])}")
(out / "M9_SD_SUMMARY.json").write_text(json.dumps(summary, indent=1) + "\n")
log(f"wrote {out / 'M9_SD_SUMMARY.json'}; done")
