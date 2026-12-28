#!/usr/bin/env python3
"""The paper's CHM13 V7 physical-copy ontology enrichment on a new PHR BED (the final PHR set).

V7 (paper_prep/_brainstorming/chm13_copy_enrichment/ontology_v7) tests the 31,235 frozen hypotheses on the
ontology-eligible CHM13 copies, with PHR membership taken from the phr_midpoint_cn / phr_any_overlap_cn columns of
the frozen V6 copy map, which V6 computed from data/chm13.phrs.bed. The catalog, the copies, the edges and the
eligible universe do not depend on the PHR BED. Here we recompute only the two membership columns from NEW_BED with
the V6 join rule (midpoint0 = (start0+end0)//2 in [s, e); any overlap s < end0 and start0 < e), rebuild the V6
contributor ledger (edges of copies with any overlap, fields as v6_engine.py) and run the unchanged V7 inference,
contributor, mapping, cohort and community code.
Regression first: OLD_BED must reproduce the frozen columns (0 rows differ), and the rebuilt ledger with OLD_BED
must equal the V6 release ledger row for row. After the regression, records of one gene on the same DNA count once
(one_copy_per_locus.py) and the genome count of every hypothesis is taken over the kept copies.
ONLY_OWN_ANNOTATION=1 in the environment leaves out, in the PHRs and in the genome, the copies that take their terms from a related functional gene
(most of them pseudogenes), and keeps those annotated under their own gene.
usage: ontology_final_phr.py V7_DIR COPY_SOURCE_EVIDENCE_TSV_GZ OLD_BED NEW_BED OUT_DIR"""
import collections, hashlib, importlib.util, json, os, sys, time
from pathlib import Path

v7dir, evid_path, old_bed, new_bed, out = map(Path, sys.argv[1:6])
log = lambda *m: print(time.strftime("%Y-%m-%d %H:%M:%S %Z"), *m, file=sys.stderr, flush=True)
def die(m): log("FATAL", m); sys.exit(1)
spec = importlib.util.spec_from_file_location("v7", v7dir / "v7_copy_enrichment.py")
v7 = importlib.util.module_from_spec(spec); spec.loader.exec_module(v7)
out.mkdir(parents=True, exist_ok=False)
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
for p in (v7dir / "v7_copy_enrichment.py", v7.COPY_MAP, v7.COPY_EDGES, v7.HYPOTHESES, v7.V6_CONTRIBUTORS, evid_path, old_bed, new_bed, v7.COMMUNITIES):
    log(f"input {p} bytes {p.stat().st_size} sha256 {sha(p)}")
fz = v7.validate_frozen_inputs()
if fz["status"] != "PASS": die(f"V7 frozen-input validation failed: {fz['errors']}")
log("V7 frozen-input validation PASS")
audited = {r["path"]: r["sha256"] for r in v7.read_rows(v7.V6_AUDITED_MANIFEST)}
if audited.get(evid_path.name) != sha(evid_path): die(f"{evid_path.name} sha256 differs from the V6 audited manifest")
log(f"{evid_path.name} sha256 = V6 audited manifest")

copies = list(v7.read_rows(v7.COPY_MAP)); hyps = list(v7.read_rows(v7.HYPOTHESES))
edges = list(v7.read_rows(v7.COPY_EDGES)); evidence = {r["copy_id"]: r for r in v7.read_rows(evid_path)}
cmap = {r["copy_id"]: r for r in copies}
log(f"copies {len(copies)}; edges {len(edges)}; hypotheses {len(hyps)}; evidence routes {len(evidence)}")

def bed(path):
    iv = collections.defaultdict(list)
    for l in open(path):
        if l.strip() and not l.startswith("#"): f = l.split("\t"); iv[f[0]].append((int(f[1]), int(f[2])))
    log(f"{path.name}: {sum(map(len, iv.values()))} intervals, {sum(e - s for v in iv.values() for s, e in v):,} bp")
    return iv
def membership(iv):
    mid, ovl = {}, {}
    for r in copies:
        s0, e0 = int(r["start0"]), int(r["end0"]); m0 = (s0 + e0) // 2; L = iv.get(r["seqid"], [])
        hits = [x for x in L if x[0] <= m0 < x[1]]
        if len(hits) > 1: die(f"copy {r['copy_id']} midpoint in {len(hits)} PHR intervals")
        mid[r["copy_id"]] = int(bool(hits)); ovl[r["copy_id"]] = int(any(x[0] < e0 and s0 < x[1] for x in L))
    return mid, ovl
def ledger(mid, ovl):  # v6_engine.py contributor rows, in edge order
    rows = []
    for e in edges:
        c = e["copy_id"]
        if not ovl[c]: continue
        cp, rt = cmap[c], evidence[c]
        if rt["admissible_for_ontology"] != "1" or rt["functional_source_id"] != e["functional_source_id"]: die(f"route of {c}")
        rows.append({"schema_version": "chm13-physical-copy-ontology-v6.0", "collection": v7.collection_for(e),
            **{k: e[k] for k in ("relation", "ontology", "namespace", "term_id", "term_name", "copy_id")},
            **{k: cp[k] for k in ("seqid", "start0", "end0", "strand", "gene_name", "gene_biotype", "physical_copy_cn")},
            "phr_midpoint_cn": str(mid[c]), "phr_any_overlap_cn": str(ovl[c]),
            **{k: e[k] for k in ("own_annotation_id", "functional_source_id", "functional_source_symbol", "source_assignment_disposition")},
            **{k: cp[k] for k in ("assignment_tier", "mapping_confidence", "relationship_semantics")},
            "source_evidence_record_id": e["source_evidence_record_id"], "source_evidence_release": cp["source_evidence_release"],
            "evidence_route_source": rt["evidence_source"], "evidence_route_record_id": rt["evidence_record_id"],
            "evidence_route_disposition": rt["disposition"], "evidence_route_admissible": rt["admissible_for_ontology"],
            "evidence_route_record_sha256": rt["evidence_record_sha256"],
            **{k: e[k] for k in ("minimum_distance", "inherited_from_direct_term_ids")},
            "analysis_role": "EXACT_PHYSICAL_COPY_CONTRIBUTOR_SOURCE_EVIDENCE"})
    return rows

# regression with the BED of the frozen release
om, oo = membership(bed(old_bed))
bad = sum(om[r["copy_id"]] != int(r["phr_midpoint_cn"]) or oo[r["copy_id"]] != int(r["phr_any_overlap_cn"]) for r in copies)
log(f"regression: {old_bed.name} membership vs frozen columns: {bad} of {len(copies)} rows differ")
if bad: die("old BED does not reproduce the frozen membership columns")
ref = list(v7.read_rows(v7.V6_CONTRIBUTORS)); fields = list(ref[0])
reb = [{k: str(v) for k, v in r.items()} for r in ledger(om, oo)]
nd = sum(x != {k: y[k] for k in fields} for x, y in zip(ref, reb)) if len(ref) == len(reb) and list(reb[0]) == fields else -1
log(f"regression: rebuilt contributor ledger {len(reb)} rows vs V6 release {len(ref)}; differing rows {nd}")
if nd != 0: die("rebuilt contributor ledger differs from the V6 release ledger")

# one copy per stretch of DNA, then the final PHR set
import one_copy_per_locus
other = {r["copy_id"] for r in copies if evidence[r["copy_id"]]["disposition"] == "EXPLICIT_RELATED_FUNCTIONAL_GENE"} if os.environ.get("ONLY_OWN_ANNOTATION") == "1" else frozenset()
copies, kept_edges, hyps = one_copy_per_locus.apply(v7, copies, hyps, log, other); edges = list(kept_edges())
om, oo = ({r["copy_id"]: d[r["copy_id"]] for r in copies} for d in (om, oo))
nm, no = membership(bed(new_bed))
elig = {r["copy_id"] for r in copies if int(r["closure_term_count"]) > 0}
for name, o, n in (("midpoint", om, nm), ("overlap", oo, no)):
    gain = sorted(c for c in n if n[c] and not o[c]); loss = sorted(c for c in n if o[c] and not n[c])
    log(f"{name}: PHR copies all {sum(o.values())} -> {sum(n.values())}, eligible {sum(o[c] for c in elig)} -> {sum(n[c] for c in elig)}; "
        f"gained {len(gain)} (eligible {len(set(gain) & elig)}), lost {len(loss)} (eligible {len(set(loss) & elig)})")
    for c in gain + loss: log(f"  {name} {'gained' if c in gain else 'lost'} {c} eligible {int(c in elig)} source {cmap[c]['functional_source_symbol']}")
rows = [dict(r, phr_midpoint_cn=str(nm[r["copy_id"]]), phr_any_overlap_cn=str(no[r["copy_id"]]), phr_interval="") for r in copies]
led = ledger(nm, no); lp = out / "V6_EXACT_TERM_CONTRIBUTORS.final.tsv.gz"; v7.write_rows(lp, fields, led)
log(f"final contributor ledger {len(led)} rows -> {lp}")
v7.V6_CONTRIBUTORS = lp
v7.EXPECTED_K = {"midpoint": sum(nm[c] for c in elig), "overlap": sum(no[c] for c in elig)}
log(f"EXPECTED_K set to the final eligible PHR copies {v7.EXPECTED_K} (frozen release: 187 / 193)")

res, audit = v7.infer_term_results(rows, iter(edges), hyps)
v7.write_rows(out / "TERM_RESULTS.tsv.gz", v7.TERM_FIELDS, res)
v7.emit_mapping_coverage(rows, audit, out); v7.emit_named_cohort_audit(rows, out)
contrib = v7.emit_contributor_ledger(res, out); v7.emit_community_summary(res, contrib, out)
val = v7.validate_release(out); v7.write_json(out / "V7_VALIDATION.json", val)
fails = [c for c in val["checks"] if c["status"] != "PASS"]
for c in fails: log(f"validation FAIL {c['check']}: {json.dumps(c['evidence'])[:400]}")
EXPECT = {"inherited_v6_frozen_objects", "contributor_ledger_inherited_and_statused"}  # new ledger: other sha256 and row count
if os.environ.get("ONLY_OWN_ANNOTATION") == "1": EXPECT.add("coordinate_copies_not_source_collapsed")  # it needs the DUX4-like copies with the terms of DUX4, which this run leaves out
other = [c["check"] for c in fails if c["check"] not in EXPECT]
ifz = next(c for c in val["checks"] if c["check"] == "inherited_v6_frozen_objects")["evidence"]
if other or (ifz["status"] != "PASS" and ifz["errors"] != ["v6_exact_contributor_checksum"]): die(f"unexpected validation failures {other} {ifz['errors']}")
log(f"validation: {val['checks_passed']} of {val['checks_total']} checks PASS; the {len(fails)} failures are the expected new-ledger checks")
# the two V7 checks pinned to the frozen V6 ledger (its sha256, its 17,579 rows), re-evaluated on the final ledger
for c in val["checks"]:
    if c["check"] == "inherited_v6_frozen_objects":
        ok = ifz["errors"] in ([], ["v6_exact_contributor_checksum"]); c["evidence"] = dict(ifz, final_phr_ledger_sha256=sha(lp), final_phr_ledger_rows=len(led))
    elif c["check"] == "contributor_ledger_inherited_and_statused":
        ok = len(contrib) == len(led) and all(r["v7_status"] == "PASS" for r in contrib); c["evidence"] = {"rows": len(contrib), "final_phr_ledger_rows": len(led)}
    else: continue
    c["status"] = "PASS" if ok else "FAIL"; c["final_phr_set_reevaluated"] = True
    log(f"final-set re-evaluation {c['check']}: {c['status']} {json.dumps(c['evidence'])[:300]}")
val["errors"] = [c["check"] for c in val["checks"] if c["status"] != "PASS"]; val["status"] = "PASS" if not val["errors"] else "FAIL"
val["checks_passed"] = sum(c["status"] == "PASS" for c in val["checks"]); val["final_phr_bed"] = str(new_bed)
v7.write_json(out / "V7_VALIDATION.json", val); log(f"V7_VALIDATION on the final PHR set: {val['status']} {val['checks_passed']} of {val['checks_total']}")
if val["status"] != "PASS": die(f"final-set validation failed: {val['errors']}")
sup = {a: [r for r in res if r["assignment"] == a and int(r["primary_support" if a == "midpoint" else "sensitivity_support"])] for a in ("midpoint", "overlap")}
summ = dict(K=v7.EXPECTED_K, N=v7.EXPECTED_N, ledger_rows=len(led), supported={a: len(v) for a, v in sup.items()},
            supported_by_collection={a: dict(collections.Counter(r["collection"] for r in v)) for a, v in sup.items()},
            validation_passed=val["checks_passed"], validation_total=val["checks_total"])
v7.write_json(out / "SUMMARY.json", summ); log(f"summary {json.dumps(summ)}")
for p in sorted(out.iterdir()): log(f"output {p.name} bytes {p.stat().st_size} sha256 {sha(p)}")
log("done")
