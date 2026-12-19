#!/usr/bin/env python3
"""Divergence by distance from the telomere, counted base by base, for allelic and paralogous pairs of flanks.

Unlike telomere_end_ratio_curves.py, which assigns a whole record to the bin of its midpoint, each aligned base is
counted in the bin of its own target position, so a long record contributes to every bin it crosses.
Rows are also given per query arm (query_arm, the arm of the other flank; ALL = every query arm), so that one pair of arms can be followed along the flank.
Class allelic: query and target on the same arm. Class paralog: on different chromosomes (same chromosome, other arm, skipped).
For every target flank and every other flank (a pair), in each distance bin from the telomere
(2 kb bins to 50 kb, then 50-75, 75-100, 100-150, 150-200 and 200-500 kb, the bins of telomere_end_ratio_curves.py), from the CIGAR restricted to the bin:
  covered_bp    target bp of the bin covered by at least one record of the pair
  ambiguous_bp  target bp covered by two or more records of the same pair (the same target sequence placed twice)
  match, mismatch, ins_bp, del_bp  inside the bin (divergence = mismatch / (match + mismatch), as the profile script)
  match_off_*, mismatch_off_*  the same counts split by the offset class of the record, so that divergence_off_lt2000_pct
                compares only copies at the same distance from their telomere (offset below 2 kb, one bin)
  offset        per record, |query distance from its telomere - target distance from its telomere| at the first aligned
                base in the bin (a record placed on another copy of a tandem array is shifted by the copy length)
Rows are split by the share of the target bin annotated as satellite (tandem) in the repeat mask: <5%, 5-50%, >=50%.
Second output OUT.pairs.tsv: for every haplotype pair (target flank, query flank) the matches and mismatches of its records with
offset below 2 kb, summed in the zones 0-2, 2-6, 6-10, 10-30, 30-50, 50-200 and 200-500 kb and added up by class, target arm,
query arm and the pair's own interior divergence (30-500 kb: below 0.5%, 0.5-1, 1-2, 2-3, 3% or more, or no_interior when
the pair has fewer than 1,000 such bases there), so the tip of a pair can be compared with the interior of the same pair.
Records with fewer than 1,000 aligned bases are skipped, as in telomere_end_ratio_curves.py.
"""
import argparse, bisect, glob, gzip, os, re, sys, time
from collections import defaultdict
from multiprocessing import Pool

NAME_RE = re.compile(r"^(.*?):(\d+)-(\d+)_(chr[0-9XY]+)_(parm|qarm)$")
CIGAR_RE = re.compile(r"(\d+)([=XIDM])")
CG_TAG = re.compile(r"cg:Z:([^\t\n]+)")
BINS = [(i, i + 2000) for i in range(0, 50000, 2000)] + [(50000, 75000), (75000, 100000), (100000, 150000), (150000, 200000), (200000, 500000)]  # the whole 500 kb flank
STARTS = [lo for lo, hi in BINS]
ZONES = ((0, 2), (2, 6), (6, 10), (10, 30), (30, 50), (50, 200), (200, 500))  # kb, for the per-pair table
ZONE_OF = [next(i for i, (lo, hi) in enumerate(ZONES) if lo * 1000 <= s < hi * 1000) for s in STARTS]
INTERIOR = (4, 5, 6)  # zones from 30 kb inward: the pair's own interior
INT_CLASS = ("int<0.5%", "int0.5-1%", "int1-2%", "int2-3%", "int>=3%")
OFF = (50, 500, 2000)  # offset classes: <50, 50-499, 500-1999, >=2000 bp
SAT = {}


def binof(d):
    if d < 50000: return d // 2000
    return bisect.bisect_right(STARTS, d) - 1 if 0 <= d < BINS[-1][1] else -1


def satclass(share):
    return "sat<5%" if share < 0.05 else ("sat5-50%" if share < 0.5 else "sat>=50%")


def load_mask(path, keep):
    bp = defaultdict(lambda: [0] * len(BINS)); n = 0
    with gzip.open(path, "rt") as f:
        for l in f:
            name, s, e, c = l.rstrip("\n").split("\t")
            if c != "sat" or name not in keep: continue
            n += 1; s, e = int(s), int(e)
            if name.endswith("_qarm"): s, e = 500000 - e, 500000 - s
            for i, (lo, hi) in enumerate(BINS):
                o = min(e, hi) - max(s, lo)
                if o > 0: bp[name][i] += o
    return {k: tuple(v) for k, v in bp.items()}, n


def process(path):
    out = defaultdict(lambda: [0] * 22)  # pairs, covered, ambiguous, m, x, ins, del, records, minus, off0..off3, pairs_div>1%
    pair = defaultdict(lambda: defaultdict(lambda: [[], 0, 0, 0, 0]))  # query -> bin -> [intervals, m, x, m and x of records with offset < 2 kb]
    pz = defaultdict(lambda: [0] * (2 * len(ZONES) + 1))  # (class, arm, query arm, interior class) -> pairs, then m and x per zone
    tname = None; nrec = nused = 0
    with gzip.open(path, "rt") as fh:
        for line in fh:
            f = line.split("\t", 12)
            qn, tn = f[0], f[5]
            mq, mt = NAME_RE.match(qn), NAME_RE.match(tn)
            if not mq or not mt: raise SystemExit(f"FATAL: name not parsed in {path}: {qn} {tn}")
            nrec += 1
            if qn == tn: continue
            if (mq.group(4), mq.group(5)) == (mt.group(4), mt.group(5)): cls = "allelic"
            elif mq.group(4) != mt.group(4): cls = "paralog"
            else: continue
            qlen, qs, qe, strand, tlen, ts, te = int(f[1]), int(f[2]), int(f[3]), f[4], int(f[6]), int(f[7]), int(f[8])
            p = mt.group(5) == "parm"
            dlo, dhi = (ts, te) if p else (tlen - te, tlen - ts)
            if not any(dlo < hi and dhi > lo for lo, hi in BINS): continue
            mc = CG_TAG.search(line)
            if mc is None: raise SystemExit(f"FATAL: no cg tag in {path}")
            ops = CIGAR_RE.findall(mc.group(1))
            if sum(int(n) for n, op in ops if op in "=XM") < 1000: continue
            nused += 1; tname = tn; arm = mt.group(4) + ("_p" if p else "_q"); qarm = mt_arm(qn); qp = mq.group(5) == "parm"
            t, q = ts, (qs if strand == "+" else qe)
            acc = {}  # bin -> [m, x, ins, del, tmin, tmax, offset]
            for n, op in ops:
                n = int(n)
                if op == "I":
                    b = binof(t if p else tlen - t)
                    if b >= 0 and b in acc: acc[b][2] += n
                    q += n if strand == "+" else -n
                    continue
                left = n
                while left:
                    d = t if p else tlen - t - 1
                    b = binof(d)
                    if b >= 0:
                        step = min(left, (BINS[b][1] - d) if p else (d - BINS[b][0] + 1))
                    else:  # jump to the next bin of interest along the target
                        nxt = [lo - d for lo, hi in BINS if lo > d] if p else [d - hi + 1 for lo, hi in BINS if hi <= d]
                        step = min(left, min(nxt)) if nxt else left
                    if b >= 0:
                        a = acc.get(b)
                        if a is None:
                            dq = q if qp else qlen - q  # the query's own telomere: position 0 on a p arm, the end on a q arm
                            a = acc[b] = [0, 0, 0, 0, t, t, abs(dq - (t if p else tlen - t))]
                        if op == "D": a[3] += step
                        elif op == "X": a[1] += step
                        else: a[0] += step
                        a[5] = t + step
                    t += step; left -= step
                    if op != "D": q += step if strand == "+" else -step
            for b, a in acc.items():
                k = (cls, arm, qarm, b, satclass(SAT.get(tn, (0,) * len(BINS))[b] / (BINS[b][1] - BINS[b][0])))
                o = out[k]; o[3] += a[0]; o[4] += a[1]; o[5] += a[2]; o[6] += a[3]; o[7] += 1; o[8] += strand == "-"
                c = sum(a[6] >= x for x in OFF); o[9 + c] += 1; o[14 + 2 * c] += a[0]; o[15 + 2 * c] += a[1]
                pr = pair[(cls, qn)][b]; pr[0].append((a[4], a[5])); pr[1] += a[0]; pr[2] += a[1]
                if c < 3: pr[3] += a[0]; pr[4] += a[1]
    for (cls, qn), bins in pair.items():
        z = [0] * (2 * len(ZONES))
        for b, v in bins.items():
            z[2 * ZONE_OF[b]] += v[3]; z[2 * ZONE_OF[b] + 1] += v[4]
        im, ix = sum(z[2 * i] for i in INTERIOR), sum(z[2 * i + 1] for i in INTERIOR)
        ic = "no_interior" if im + ix < 1000 else INT_CLASS[sum(100 * ix / (im + ix) >= t for t in (0.5, 1, 2, 3))]
        o = pz[(cls, mt_arm(tname), mt_arm(qn), ic)]; o[0] += 1
        for i, v in enumerate(z): o[i + 1] += v
        for b, (iv, m, x, _, _) in bins.items():
            k = (cls, mt_arm(tname), mt_arm(qn), b, satclass(SAT.get(tname, (0,) * len(BINS))[b] / (BINS[b][1] - BINS[b][0]))); o = out[k]
            iv.sort(); cov = amb = 0; end = -1
            for s, e in iv:
                if s >= end: cov += e - s
                else: amb += min(e, end) - s; cov += max(0, e - end)
                end = max(end, e)
            o[0] += 1; o[1] += cov; o[2] += amb; o[13] += (m + x > 0 and x / (m + x) > 0.01)
    return dict(out), nrec, nused, dict(pz)


def mt_arm(name):
    m = NAME_RE.match(name); return m.group(4) + ("_p" if m.group(5) == "parm" else "_q")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pafdir", required=True); ap.add_argument("--mask", required=True); ap.add_argument("--keep", required=True)
    ap.add_argument("--workers", type=int, default=14); ap.add_argument("--limit", type=int, default=0); ap.add_argument("--out", required=True)
    a = ap.parse_args(); t0 = time.time()
    log = lambda s: print(f"[{time.strftime('%F %T %Z')}] {s}", file=sys.stderr, flush=True)
    files = sorted(glob.glob(os.path.join(a.pafdir, "*.paf.gz")))
    if a.limit: files = files[:a.limit]
    keep = set(l.strip() for l in open(a.keep))
    global SAT
    SAT, nrows = load_mask(a.mask, keep)
    log(f"inputs: {len(files)} PAFs in {a.pafdir}, keep {len(keep)} flanks ({a.keep}), mask {a.mask}: {nrows} satellite rows on {len(SAT)} flanks, bins {BINS}, workers {a.workers}")
    tot = defaultdict(lambda: [0] * 22); ptot = defaultdict(lambda: [0] * (2 * len(ZONES) + 1)); nrec = nused = 0
    with Pool(a.workers) as pool:
        for i, (part, r, u, pzp) in enumerate(pool.imap_unordered(process, files, chunksize=4), 1):
            nrec += r; nused += u
            for k, v in pzp.items():
                o = ptot[k]
                for j, x in enumerate(v): o[j] += x
            for k, v in part.items():
                o = tot[k]
                for j, x in enumerate(v): o[j] += x
            if i % 1000 == 0: log(f"{i}/{len(files)} PAFs, {int(time.time() - t0)} s")
    log(f"records read {nrec}, used {nused} (allelic or paralog, other flank, overlapping a bin, at least 1,000 aligned bases), dropped {nrec - nused}")
    cols = "pairs covered_bp ambiguous_bp match mismatch ins_bp del_bp records minus_strand off_lt50 off_50_499 off_500_1999 off_ge2000 pairs_div_gt1pct match_off_lt50 mismatch_off_lt50 match_off_50_499 mismatch_off_50_499 match_off_500_1999 mismatch_off_500_1999 match_off_ge2000 mismatch_off_ge2000".split()
    with open(a.out, "w") as f:
        f.write("class\tarm\tquery_arm\tbin_kb\tsat_class\t" + "\t".join(cols) + "\tdivergence_pct\tambiguous_pct\tdivergence_off_lt2000_pct\tdivergence_off_ge2000_pct\n")
        agg = defaultdict(lambda: [0] * 22)
        for (cls, arm, qa, b, sc), v in sorted(tot.items()):
            for key in ((cls, arm, qa, b, "any"), (cls, arm, "ALL", b, sc), (cls, arm, "ALL", b, "any"), (cls, "ALL", "ALL", b, sc), (cls, "ALL", "ALL", b, "any")):
                o = agg[key]
                for j, x in enumerate(v): o[j] += x
        for (cls, arm, qa, b, sc), v in sorted(agg.items()):
            div = 100 * v[4] / (v[3] + v[4]) if v[3] + v[4] else float("nan"); amb = 100 * v[2] / v[1] if v[1] else float("nan")
            ml, xl = v[14] + v[16] + v[18], v[15] + v[17] + v[19]
            dl = 100 * xl / (ml + xl) if ml + xl else float("nan"); dg = 100 * v[21] / (v[20] + v[21]) if v[20] + v[21] else float("nan")
            f.write(f"{cls}\t{arm}\t{qa}\t{BINS[b][0] // 1000}-{BINS[b][1] // 1000}\t{sc}\t" + "\t".join(map(str, v)) + f"\t{div:.4f}\t{amb:.4f}\t{dl:.4f}\t{dg:.4f}\n")
    with open(a.out[:-4] + ".pairs.tsv" if a.out.endswith(".tsv") else a.out + ".pairs.tsv", "w") as f:
        f.write("class\tarm\tquery_arm\tinterior_class\tpairs\t" + "\t".join(f"{k}_{lo}_{hi}kb" for lo, hi in ZONES for k in ("match", "mismatch")) + "\n")
        for k, v in sorted(ptot.items()): f.write("\t".join(k) + "\t" + "\t".join(map(str, v)) + "\n")
    log(f"written {a.out}: {len(agg)} rows, and the per-pair table: {len(ptot)} rows, {int(time.time() - t0)} s")


if __name__ == "__main__":
    main()
