#!/usr/bin/env python3
"""Ledger of every v1.3.2 change (user 2026-12-09: track all changes, also structural ones Merqury cannot see).
usage: v132_ledger.py OUT_PREFIX   (run in washu_v131 on lambda01)
in: v132_work/full/HAP.edits.vcf.gz (applied: SRC = rule_repeat, rule_long, multi, het_phased, long_both, patch1),
    release_v1.3.1-patch1/for_collaborators/SM_hapN.v1.3.1_to_patch1.vcf.gz (CHANGE id groups the patch1 records of one change),
    v132_work/reasm/accepted.tsv (local reassemblies: hap, contig, v131 start, end, new length, evidence); applied when
    v132_work/reasm_applied/HAP.fa.report.tsv exists (apply_reasm.py), and then the earlier edits inside a piece get status replaced_by_reassembly,
    v132_work/round4/HAP.final.vcf.gz (round-2, -3 and -4 edits, SRC r2_* / r3_* / r4_*, positions on the base = full build or reassembled
    haplotype), when present. Release coordinates (v132_start/end) = after the reassembly pieces and the round-2/3/4 edits; their v1.3.1
    positions through v132_work/full/HAP.chain ("." for an edit inside a reassembly piece or inside bases inserted by an earlier edit: it
    changes that piece or insertion, not v1.3.1 sequence).
One row per change: patch1 records grouped by CHANGE, every other edit alone. Coordinates: 1-based on v1.3.1 and on v1.3.2
(shifted by the length change of all earlier applied edits on the contig). class: small (span and |length change| <= 50 bp) or
structural (> 50 bp). out: PREFIX.tsv (all changes), PREFIX.summary.tsv (per haplotype, source and class), PREFIX.structural.tsv."""
import sys, gzip, collections, os, bisect
O = sys.argv[1]; FD = os.environ.get("FINAL_DIR", "v132_work/round4"); HAPS = [f"{s}#{h}" for s in ("PAN010", "PAN011", "PAN027", "PAN028") for h in (1, 2)]
rows, summ, R2_ALL = [], collections.Counter(), {}
for H in HAPS:
    sm, hn = H.split("#"); grp = {}
    for l in gzip.open(f"release_v1.3.1-patch1/for_collaborators/{sm}_hap{hn}.v1.3.1_to_patch1.vcf.gz", "rt"):
        if l[0] == "#": continue
        x = l.split("\t"); info = dict(f.split("=", 1) for f in x[7].strip().split(";") if "=" in f)
        grp[(f"{H}#{x[0].split('.')[1]}", int(x[1]))] = (info["CHANGE"], info.get("STEP", "."))
    E = []
    for l in gzip.open(f"v132_work/full/{H}.edits.vcf.gz", "rt"):
        if l[0] == "#": continue
        c, p, _, r, a, *_x, info = l.rstrip("\n").split("\t")[:8]; E.append((c, int(p), r, a, info.split("SRC=")[1]))
    PC = collections.defaultdict(list); rp = f"v132_work/reasm_applied/{H}.fa.report.tsv"
    if os.path.exists(rp):
        for l in list(open(rp))[1:]: x = l.split("\t"); PC[x[0]].append((int(x[3]), int(x[4]), int(x[6])))
    def v2b(c, p):  # full -> base (pieces applied), None inside a piece
        sh = 0
        for a, b, L in sorted(PC[c]):
            if p < a: break
            if p <= b: return None
            sh += L - (b - a + 1)
        return p + sh
    def b2v(c, p):
        sh = 0
        for a, b, L in sorted(PC[c]):
            if p < a + sh: break
            if p < a + sh + L: return None
            sh += L - (b - a + 1)
        return p - sh
    R2 = collections.defaultdict(list); r2 = f"{FD}/{H}.final.vcf.gz"
    if os.path.exists(r2):
        for l in gzip.open(r2, "rt"):
            if l[0] != "#": x = l.split("\t"); R2[x[0]].append((int(x[1]), x[3], x[4], x[7].strip().split("SRC=")[1]))
    for c in R2: R2[c].sort(); R2_ALL[(H, c)] = R2[c]
    cum = {c: [0] + list(__import__("itertools").accumulate(len(a) - len(r) for _, r, a, _ in v)) for c, v in R2.items()}
    def fin(c, p):  # full -> release, None inside a reassembly piece
        b = v2b(c, p)
        if b is None: return None
        return b + (cum[c][bisect.bisect_left([x[0] for x in R2[c]], b)] if c in R2 else 0)
    CB = collections.defaultdict(list); cc = None
    for x in open(f"v132_work/full/{H}.chain"):
        x = x.split()
        if not x: continue
        if x[0] == "chain": cc = x[2]; t, q = int(x[5]), int(x[10]); continue
        n = int(x[0]); CB[cc].append((t, q, n))
        if len(x) == 3: t += n + int(x[1]); q += n + int(x[2])
    def to131(c, p):
        for t, q, n in CB[c]:
            if q < p <= q + n: return t + p - q
        return None
    E.sort(key=lambda e: (e[0], e[1])); off = collections.Counter(); ch = {}
    for c, p, r, a, s in E:
        np_ = fin(c, p + off[c]); off[c] += len(a) - len(r)
        if s == "patch1":
            cid, step = grp[(c, p)]; k = (c, cid)
            if k not in ch: ch[k] = [c, p, p + len(r) - 1, np_, 0, 0, 0, f"patch1:{cid}:{step}"]
            g = ch[k]; g[2] = max(g[2], p + len(r) - 1); g[4] += len(r); g[5] += len(a); g[6] += 1
        else: ch[(c, p, s)] = [c, p, p + len(r) - 1, np_, len(r), len(a), 1, s]
    if (len(E), sum(1 for e in E if e[4] == "patch1")) != (sum(g[6] for g in ch.values()), sum(g[6] for g in ch.values() if g[7].startswith("patch1"))):
        sys.exit(f"ERROR {H} record count mismatch")
    for g in ch.values():
        c, s, e, ns, rl, al, n, src = g; span = e - s + 1; d = al - rl
        cl = "structural" if span > 50 or abs(d) > 50 else "small"; st = "applied" if ns is not None else "replaced_by_reassembly"
        rows.append((H, c, s, e, ns if ns is not None else ".", ns + span - 1 + d if ns is not None else ".", rl, al, d, n, src.split(":")[0], src, cl, st)); summ[(H, src.split(":")[0], cl, st)] += 1
    for c, v in R2.items():
        for i, (p, r, a, sr) in enumerate(v):
            v2 = b2v(c, p); v1 = to131(c, v2) if v2 is not None else None; ns = p + cum[c][i]; d = len(a) - len(r); cl = "structural" if len(r) > 50 or abs(d) > 50 else "small"
            rnd = {"r2": "round2", "r3": "round3", "r4": "round4", "r5": "site_check"}[sr.split("_")[0]]
            where = "" if v1 else (":inside_reassembly_piece" if v2 is None else ":inside_earlier_insertion")  # the release VCF folds these into that record
            rows.append((H, c, v1 if v1 else ".", v1 + len(r) - 1 if v1 else ".", ns, ns + len(r) - 1 + d, len(r), len(a), d, 1, rnd, sr + where, cl, "applied")); summ[(H, rnd, cl, "applied")] += 1
if os.path.exists("v132_work/reasm/accepted.tsv"):
    for l in open("v132_work/reasm/accepted.tsv"):
        if l.startswith("hap\t"): continue
        H, c, s, e, nl, ev = l.rstrip("\n").split("\t")[:6]; s, e, nl = int(s), int(e), int(nl); rp = f"v132_work/reasm_applied/{H}.fa.report.tsv"
        ap = [x.split("\t") for x in (list(open(rp))[1:] if os.path.exists(rp) else []) if x.split("\t")[0] == c and int(x.split("\t")[1]) == s]
        st = "applied" if ap else "accepted_not_applied"; a2 = int(ap[0][3]) if ap else None
        if ap:  # release start: earlier pieces on the contig + round-2 edits before it
            P = sorted((int(x.split("\t")[3]), int(x.split("\t")[4]), int(x.split("\t")[6])) for x in list(open(rp))[1:] if x.split("\t")[0] == c)
            b = a2 + sum(L - (bb - aa + 1) for aa, bb, L in P if bb < a2); v = sorted(R2_ALL.get((H, c), []))
            r2s = sum(len(x[2]) - len(x[1]) for x in v if x[0] < b); ns = b + r2s
            ins = sum(len(x[2]) - len(x[1]) for x in v if b <= x[0] < b + nl)  # round-2/3 edits inside the piece (own ledger rows)
        rows.append((H, c, s, e, ns if ap else ".", ns + nl - 1 + ins if ap else ".", e - s + 1, nl, nl - (e - s + 1), 1, "reassembly", ev, "structural", st)); summ[(H, "reassembly", "structural", st)] += 1
for H in HAPS:  # check: release length = v1.3.1 length + length changes of the applied rows, per contig
    rel = next(p for p in (f"{FD}/{H}.fa", f"v132_work/round3/{H}.fa", f"v132_work/round2/{H}.fa", f"v132_work/reasm_applied/{H}.fa", f"v132_work/full/{H}.fa") if os.path.exists(p))
    L1 = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(f"illumina/ref/{H}.decoy.fa.fai")}; d = collections.Counter()
    for r in rows:
        if r[0] == H and r[13] == "applied": d[r[1]] += r[8]
    bad = [(c, n, L1[c] + d[c]) for c, n in ((l.split("\t")[0], int(l.split("\t")[1])) for l in open(rel + ".fai")) if L1[c] + d[c] != n]
    if bad: sys.exit(f"ERROR {H} release {rel}: length differs from v1.3.1 + ledger on {bad[:3]}")
    print(f"{H}: release {rel} contig lengths = v1.3.1 + ledger length changes", file=sys.stderr)
LB = lambda s: "local_reassembly" + s[6:] if s.startswith("patch1") else s  # release label of the local reassemblies
rows = [r[:10] + (LB(r[10]), LB(r[11])) + r[12:] for r in rows]; summ = collections.Counter({(h, LB(s), c, t): n for (h, s, c, t), n in summ.items()})
hdr = "haplotype\tcontig\tv131_start\tv131_end\tv132_start\tv132_end\tbp_removed\tbp_inserted\tlength_change\trecords\tsource\tsource_detail\tclass\tstatus\n"
with open(O + ".tsv", "w") as f: f.write(hdr); [f.write("\t".join(map(str, r)) + "\n") for r in rows]
with open(O + ".structural.tsv", "w") as f: f.write(hdr); [f.write("\t".join(map(str, r)) + "\n") for r in rows if r[12] == "structural"]
with open(O + ".summary.tsv", "w") as f:
    f.write("haplotype\tsource\tclass\tstatus\tchanges\n"); [f.write(f"{h}\t{s}\t{c}\t{t}\t{n}\n") for (h, s, c, t), n in sorted(summ.items())]
print(f"{len(rows)} changes, {sum(1 for r in rows if r[12] == 'structural')} structural")
