#!/usr/bin/env python3
"""One row per window size of the PHR call on the final 18,794 flanks: parameters read in the job log, counts read in the call table.
usage (octopus01): window_size_table.py CHECK_DIR OUT.tsv   (CHECK_DIR has out/w500final33[.VARIANT].f773342.calls.tsv and logs/phr33VARIANT.JOB.log)"""
import collections, csv, glob, hashlib, re, statistics as st, sys
D, out = sys.argv[1:3]
arm = lambda s: re.search(r"_(chr[0-9XY]+)_([pq])arm$", s).group(1, 2)
def calls(p): return [(r["seq"], "".join(arm(r["seq"])), int(r["region_start"]), int(r["region_end"]), r["arms_involved"].split(",")) for r in csv.DictReader(open(p), delimiter="\t") if r["region_start"] != "."], sum(1 for _ in open(p)) - 1
base, nb = calls(f"{D}/out/w500final33.f773342.calls.tsv"); A0 = {r[1] for r in base}; rows = []
for tag, log in [("final", glob.glob(f"{D}/logs/phr500final33.*.log"))] + [(t, glob.glob(f"{D}/logs/phr33{t}.*.log")) for t in ("win2500c96", "win2500len3000c96", "win10000c96", "win20000c96", "win50000c96")]:
    p = f"{D}/out/w500final33.{'' if tag == 'final' else tag + '.'}f773342.calls.tsv"; c, n = calls(p)
    cmd = [x for l in log for x in re.findall(r"^\+ python3 \S*find-multichr-regions-incremental.py .*$", open(l).read(), re.M)]
    if len(set(cmd)) != 1: raise SystemExit(f"{tag}: {len(set(cmd))} different caller commands in {log}")
    last = lambda o: re.findall(rf"--{o} ([\d.]+)", cmd[0])[-1]  # the last value of a repeated option is the one that counts
    L = [e - s for _, _, s, e, _ in c]; a = {r[1] for r in c}; new = sorted(a - A0); x = [r for r in c if r[1] in new]
    first = collections.Counter((r[2], r[3]) for r in x).most_common(1)[0] if x else (("NA", "NA"), 0); part = collections.Counter(q for r in x for q in set(r[4]) - {r[1]}).most_common(1)[0] if x else ("NA", 0)
    rows.append([tag, *map(last, ("window", "step", "min-output-length", "min-consecutive-stop", "min-count", "min-diff-chrs", "min-identity")), n, len(c), len(a), ",".join(new) or "none", ",".join(sorted(A0 - a)) or "none", len(x), f"{first[0][0]}-{first[0][1]}", first[1], part[0], part[1], st.median(L), hashlib.sha256(open(p, "rb").read()).hexdigest()])
    print(*rows[-1][:-1], file=sys.stderr)
with open(out, "w") as o:
    w = csv.writer(o, delimiter="\t", lineterminator="\n"); w.writerow("variant window_bp step_bp min_output_len_bp stop min_count min_diff_chrs min_identity flanks phrs arms arms_added arms_lost added_phrs added_most_common_interval added_with_that_interval added_most_common_partner added_with_that_partner median_phr_bp calls_sha256".split()); w.writerows(rows)
