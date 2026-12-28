"""One gene copy per stretch of DNA, for the CHM13 V7 ontology enrichment.

The RefSeq/Liftoff annotation places some genes twice on the same DNA, for example SEPTIN14P11 and SEPTIN14P22 (an extra
copy added by Liftoff on the other strand) both at chr11:145,023-147,605. Two records count as one copy when they take
their terms from the same gene (functional_source_id) and overlap by at least half of the shorter one. We keep the longest
record of each group (ties: first copy_id). Records of different genes stay separate, also when they overlap.
apply(v7, copies, hyps, log, exclude) first removes the copies in the set exclude (default none), then returns copies, a function that reads the term edges of the kept copies, and the hypotheses
with the genome counts of the kept copies, and sets EXPECTED_N and EXPECTED_RAW_COPIES of the V7 module."""
import collections

MIN_SHARE = 0.5

def drop_list(copies):
    by = collections.defaultdict(list)
    for r in copies:
        if r["functional_source_id"]: by[r["seqid"], r["functional_source_id"]].append((int(r["start0"]), int(r["end0"]), r["copy_id"]))
    par = {c: c for v in by.values() for *_, c in v}; size = {c: e - s for v in by.values() for s, e, c in v}
    def root(x):
        while par[x] != x: x = par[x]
        return x
    for v in by.values():
        v.sort()
        for i, (s, e, c) in enumerate(v):
            for s2, e2, c2 in v[i + 1:]:
                if s2 >= e: break
                if min(e, e2) - s2 >= MIN_SHARE * min(e - s, e2 - s2): par[root(c)] = root(c2)
    g = collections.defaultdict(list)
    for c in par: g[root(c)].append(c)
    return {c: keep for m in g.values() if len(m) > 1 for keep in [min(m, key=lambda c: (-size[c], c))] for c in m if c != keep}

def apply(v7, copies, hyps, log, exclude=frozenset()):
    n_all = len(copies); copies = [r for r in copies if r["copy_id"] not in exclude]
    if exclude: log(f"copies excluded before the count per locus: {n_all - len(copies)} of {n_all}")
    drop = drop_list(copies); cm = {r["copy_id"]: r for r in copies}
    log(f"one copy per locus: {len(drop)} of {len(copies)} records dropped (same term source, overlap at least {MIN_SHARE:g} of the shorter)")
    for c, k in sorted(drop.items()): log(f"  dropped {c} kept {k} source {cm[c]['functional_source_symbol']}")
    terms, n = collections.defaultdict(set), collections.Counter()
    pair = set(drop) | set(drop.values())
    for e in v7.read_rows(v7.COPY_EDGES):
        k = (v7.collection_for(e), e["relation"], e["term_id"])
        if e["copy_id"] in pair: terms[e["copy_id"]].add(k)
        if e["copy_id"] not in drop and e["copy_id"] not in exclude: n[k] += 1
    if any(terms[c] != terms[k] for c, k in drop.items()): raise SystemExit("FATAL a dropped record has other terms than the kept one")
    log("every dropped record has the terms of the kept one")
    kept = [r for r in copies if r["copy_id"] not in drop]
    v7.EXPECTED_RAW_COPIES = len(kept); v7.EXPECTED_N = sum(int(r["closure_term_count"]) > 0 for r in kept)
    log(f"copies {len(copies)} -> {len(kept)}, with a term {sum(int(r['closure_term_count']) > 0 for r in copies)} -> {v7.EXPECTED_N}")
    return kept, lambda: (e for e in v7.read_rows(v7.COPY_EDGES) if e["copy_id"] not in drop and e["copy_id"] not in exclude), \
        [dict(h, genome_physical_copy_burden=str(n[h["collection"], h["relation"], h["term_id"]])) for h in hyps]
