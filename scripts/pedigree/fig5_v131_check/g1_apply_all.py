#!/usr/bin/env python3
"""Apply accepted G1 pieces to one person's assembly.

usage: g1_apply_all.py NORM_DIR SAMPLE RUN_DIR ANCHOR VOTE OUT_DIR [KEEP_TXT] [--trim-to-error WFA2_GLOBAL]
--trim-to-error (user 2026-12-02: do not change more than needed where a problem was found): a piece inside its locus error
window (summary.tsv "error") is applied as it is (status inside_window). Any other kept piece is aligned end to end to the
input sequence it replaces (wfa2_global: WFA2-lib gap-affine 2-piece, wfmash penalties 5,8,2,24,1, exact, user 2026-12-03);
differences closer than 5 kb (input) form clusters; only clusters overlapping the error window are applied, the input
sequence stays elsewhere. A piece with all clusters in the window is applied as it is (unchanged), one with some is cut to
its first and last changed base (trimmed), one with none is not applied (dropped_outside_error). OUT_DIR/trim.tsv lists
every piece and what was kept.
KEEP_TXT (g1_merqury_filter.py): only these loci are applied; other accepted pieces are listed as dropped_merqury.
Per locus RUN_DIR/<id>.<name>/ (g1_locus.sbatch): candidates of rule ANCHOR (any mode); a candidate passes when the
VOTE rule (more, ratio2, binom as in g1_grid_score.py) holds for HiFi and ONT; the passing one with most HiFi + ONT
candidate votes is applied. Overlapping accepted pieces on the same contig: the one with more votes is kept, the other
is listed as dropped. Pieces are applied right to left: start/end are on the input assembly, new_start/new_end on the
output (0-based, end excluded).
out: OUT_DIR/SAMPLE#{1,2}.fa (all contigs), OUT_DIR/corrections.tsv (applied and dropped, with votes and md5).
"""
import collections, glob, gzip, hashlib, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from g1_grid_score import passes, votes  # same vote counting as the grid

args = sys.argv[1:]; ALN = None
if "--trim-to-error" in args: i = args.index("--trim-to-error"); ALN = args[i + 1]; del args[i:i + 2]
na, sm, rd, ar, vr, out = args[:6]
kl = set(l.strip() for l in open(args[6])) if len(args) > 6 else None
GAP = 5000; TRIM = []
def trim(a, s):  # a: accepted piece, s: input contig sequence; updates a in place, returns False when nothing is left to apply
    import re, shutil, subprocess, tempfile
    c, w = a["error"].rsplit(":", 1); wa, wb = int(w.split("-")[0]) - 1, int(w.split("-")[1])
    if c != a["contig"]: sys.exit(f"ERROR {a['locus']}: error window {a['error']} not on {a['contig']}")
    old, new0 = s[a["start"]:a["end"]], a["seq"]
    if wa <= a["start"] and a["end"] <= wb:  # the whole piece lies in the error window: nothing to cut, no alignment needed
        TRIM.append(f"{a['locus']}\t{a['contig']}\t{a['error']}\t{a['start']}\t{a['end']}\t{len(old)}\t{len(new0)}\tNA\tNA\t-\tinside_window\t{a['start']}\t{a['end']}\t{len(new0)}")
        return True
    if not old or not new0: ev = [[0, len(old), 0, len(new0)]]  # pure insertion or deletion: one difference
    else:
        d = tempfile.mkdtemp(dir=f"/scratch/{os.environ['USER']}/tmp/phrs")
        open(f"{d}/t.fa", "w").write(f">t\n{old}\n"); open(f"{d}/q.fa", "w").write(f">q\n{new0}\n")
        sc, cig = subprocess.run([ALN, f"{d}/q.fa", f"{d}/t.fa"], capture_output=True, text=True, check=True).stdout.rstrip("\n").split("\t")
        shutil.rmtree(d); t = q = 0; ev = []  # t on input (old), q on piece; I = piece only, D = input only
        for k, op in re.findall(r"(\d+)([=XID])", cig):
            k = int(k)
            if op == "=": t += k; q += k; continue
            ev.append([t, t + (k if op != "I" else 0), q, q + (k if op != "D" else 0)]); t, q = ev[-1][1], ev[-1][3]
        if (t, q) != (len(old), len(new0)): sys.exit(f"ERROR {a['locus']}: CIGAR walks to {t},{q}, lengths {len(old)},{len(new0)}")
    cl = []
    for e in ev:
        if cl and e[0] - cl[-1][1] < GAP: cl[-1][1], cl[-1][3] = max(cl[-1][1], e[1]), max(cl[-1][3], e[3]); cl[-1][4] += 1
        else: cl.append(e + [1])
    inw = [(a["start"] + x[0] < wb and a["start"] + x[1] > wa) or (x[0] == x[1] and wa <= a["start"] + x[0] <= wb) for x in cl]
    new, p = [], 0
    for x, k in zip(cl, inw):
        if k: new += [old[p:x[0]], a["seq"][x[2]:x[3]]]; p = x[1]
    new = "".join(new + [old[p:]]); i = 0
    while i < min(len(old), len(new)) and old[i] == new[i]: i += 1
    j = 0
    while j < min(len(old), len(new)) - i and old[-1 - j] == new[-1 - j]: j += 1
    out_ = [f"{a['contig']}:{a['start'] + x[0]}-{a['start'] + x[1]}({x[4]})" for x, k in zip(cl, inw) if not k]
    st = "unchanged" if all(inw) else "dropped_outside_error" if not any(inw) else "trimmed"
    TRIM.append(f"{a['locus']}\t{a['contig']}\t{a['error']}\t{a['start']}\t{a['end']}\t{len(old)}\t{len(a['seq'])}\t{len(cl)}\t{sum(inw)}\t{','.join(out_) or '-'}\t{st}\t"
                + (f"{a['start']}\t{a['end']}\t{len(a['seq'])}" if all(inw) else f"{a['start'] + i}\t{a['end'] - j}\t{len(new) - i - j}" if any(inw) else "NA\tNA\tNA"))
    print(f"{sm}: trim {a['locus']} {a['contig']}:{a['start']}-{a['end']} window {a['error']}: {len(cl)} clusters, {sum(inw)} in the window -> {st}", file=sys.stderr)
    if not any(inw): return False
    if all(inw): return True  # piece applied exactly as before (same coordinates, so the polish step sees the same intervals)
    a["start"], a["end"], a["seq"] = a["start"] + i, a["end"] - j, new[i:len(new) - j]; return True
acc = []
for sf in sorted(glob.glob(f"{rd}/*/summary.tsv")):
    ev = os.path.dirname(sf); rows = [l.rstrip("\n").split("\t") for l in open(sf)]
    rows = [dict(zip(rows[0], r)) for r in rows[1:]]; v = votes(ev); best = None
    for r in rows:
        if r["rule"] != ar or r["id"] == "NA": continue
        h, o = v["hifi"][r["id"]], v["ont"][r["id"]]
        if passes(vr, *h) and passes(vr, *o) and (best is None or h[1] + o[1] > best[0]): best = (h[1] + o[1], r, h, o)
    if best is None: continue
    n, r, h, o = best
    seq = None
    for l in open(f"{ev}/pieces.fa"):
        if l.startswith(">"): cur = l[1:].split()[0]
        elif cur == r["id"]: seq = l.strip()
    if seq is None: sys.exit(f"ERROR {r['id']} not in {ev}/pieces.fa")
    c = r["error"].split(":")[0]
    acc.append(dict(locus=os.path.basename(ev), contig=c, start=int(r["asm_start"]), end=int(r["asm_end"]), seq=seq, error=r["error"],
                    mode=r["mode"], votes=n, hifi=f"{h[0]}/{h[1]}", ont=f"{o[0]}/{o[1]}"))
print(f"{sm}: {len(glob.glob(rd + '/*/summary.tsv'))} loci, {len(acc)} accepted ({ar}, {vr})", file=sys.stderr)
by = collections.defaultdict(list)
for a in acc: by[a["contig"]].append(a)
keep, drop, dmq = [], [], []
if kl is not None:
    dmq = [a for a in acc if a["locus"] not in kl]; acc = [a for a in acc if a["locus"] in kl]
    by = collections.defaultdict(list)
    for a in acc: by[a["contig"]].append(a)
    print(f"{sm}: keep list {len(kl)} loci, {len(acc)} applied candidates, {len(dmq)} dropped by merqury", file=sys.stderr)
for c, l in by.items():
    for a in sorted(l, key=lambda a: -a["votes"]):
        (drop if any(a["start"] < b["end"] and b["start"] < a["end"] for b in keep if b["contig"] == c) else keep).append(a)
print(f"{sm}: kept {len(keep)}, dropped {len(drop)} (overlap with a piece with more votes)", file=sys.stderr)
os.makedirs(out, exist_ok=True)
for h in (1, 2):
    with gzip.open(f"{na}/{sm}#{h}.fa.gz", "rt") as f, open(f"{out}/{sm}#{h}.fa", "w") as o:
        name, parts = None, []
        def flush():
            if name is None: return
            s = "".join(parts)
            for a in sorted((a for a in keep if a["contig"] == name), key=lambda a: -a["start"]):
                if ALN and not trim(a, s): a["dropped_trim"] = True; continue
                s = s[:a["start"]] + a["seq"] + s[a["end"]:]
            o.write(f">{name}\n{s}\n")
        for l in f:
            if l.startswith(">"): flush(); name, parts = l[1:].split()[0], []
            else: parts.append(l.strip())
        flush()
with open(f"{out}/corrections.tsv", "w") as o:
    o.write("status\tlocus\tcontig\tstart\tend\told_bp\tnew_bp\tnew_start\tnew_end\tmode\tanchor\tvote\thifi_votes_asm_cand\tont_votes_asm_cand\tpiece_md5\n")
    shift = collections.Counter()
    dt = [a for a in keep if a.get("dropped_trim")]; keep = [a for a in keep if not a.get("dropped_trim")]
    for st, l in (("applied", keep), ("dropped", drop), ("dropped_merqury", dmq), ("dropped_outside_error", dt)):
        for a in sorted(l, key=lambda a: (a["contig"], a["start"])):
            ns = a["start"] + shift[a["contig"]] if st == "applied" else "NA"; ne = ns + len(a["seq"]) if st == "applied" else "NA"
            if st == "applied": shift[a["contig"]] += len(a["seq"]) - (a["end"] - a["start"])
            o.write(f"{st}\t{a['locus']}\t{a['contig']}\t{a['start']}\t{a['end']}\t{a['end'] - a['start']}\t{len(a['seq'])}\t{ns}\t{ne}\t{a['mode']}\t{ar}\t{vr}\t{a['hifi']}\t{a['ont']}\t{hashlib.md5(a['seq'].encode()).hexdigest()[:12]}\n")
if ALN:
    with open(f"{out}/trim.tsv", "w") as o:
        o.write("locus\tcontig\terror_window\tstart\tend\told_bp\tpiece_bp\tclusters\tclusters_in_window\tclusters_left_as_input\tstatus\tapplied_start\tapplied_end\tapplied_bp\n")
        for l in TRIM: o.write(l + "\n")
    print(f"{sm}: trim " + " ".join(f"{k} {v}" for k, v in collections.Counter(l.split("\t")[10] for l in TRIM).items()), file=sys.stderr)
print(f"{sm}: wrote {out}", file=sys.stderr)
