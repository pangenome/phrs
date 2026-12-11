#!/usr/bin/env python3
"""Drop from the HPRCv2 all-vs-all 500 kb flank PAFs (one per CHM13 arm end) every record whose query (col 1) or
target (col 6) is one of the flanks excluded from the final PHR set, so the module analyses (arm_module_*.py) run on
the final set without re-aligning. Logs records, kept and dropped per file and in total, and checks every excluded name
was seen.
usage: filter_paf_final33.py REMOVE_LIST IN_DIR OUT_DIR   (REMOVE_LIST e.g. pggb_final33/remove33.txt)"""
import glob, gzip, os, sys, time
rmf, ind, outd = sys.argv[1:]
rm = set(open(rmf).read().split())
log = lambda *m: print(time.strftime("%F %T %Z"), *m, flush=True)
log(f"remove list {rmf}: {len(rm)} names; drop a record if query (col1) or target (col6) is in it; in {ind} out {outd}")
os.makedirs(outd, exist_ok=True); T = K = D = 0; seen = set()
for f in sorted(glob.glob(os.path.join(ind, "*.paf.gz"))):
    n = k = d = 0
    with gzip.open(f, "rt") as fh, gzip.open(os.path.join(outd, os.path.basename(f)), "wt", compresslevel=1) as out:
        for l in fh:
            c = l.split("\t", 6); n += 1
            if c[0] in rm or c[5] in rm:
                d += 1; seen.add(c[0] if c[0] in rm else c[5]); continue
            out.write(l); k += 1
    log(os.path.basename(f), "records", n, "kept", k, "dropped", d, "(query/target among the excluded flanks)")
    T += n; K += k; D += d
log("TOTAL records", T, "kept", K, "dropped", D, f"; excluded names seen {len(seen)} of {len(rm)}")
if seen != rm: sys.exit(f"FATAL excluded names never seen in the PAFs: {sorted(rm - seen)}")
