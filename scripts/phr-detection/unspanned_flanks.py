"""Kept 500 kb flanks with a place that no ONT read spans with 5 kb on each side (flank_span_scan.py on the 5 Mb flanks), and the runs of Ns inside these places.
usage: unspanned_flanks.py ONT_SCAN_TSV REMOVED_FLANKS_TXT N_RUNS_TSV OUT_TSV      one row per place that starts within the flank, distances from the telomere in bp, n_runs = start:length of the runs of Ns inside the place"""
import collections, csv, re, sys
scan, removed, nruns, out = sys.argv[1:]; FLANK = 500000; key = lambda f: (f.split(":")[0], f.rsplit("_", 1)[1][0]); N = collections.defaultdict(list)  # key: sequence and arm, the 5 Mb and the 500 kb flanks have different coordinates
for r in csv.DictReader(open(nruns), delimiter="\t"): k = key(r["flank"]); s, n = int(r["start"]), int(r["run"]); N[k].append((s if k[1] == "p" else int(r["length"]) - s - n, n))
RM = {key(l.split()[0]) for l in open(removed)}; S = list(csv.DictReader(open(scan), delimiter="\t")); col = next(c for c in S[0] if c.startswith("breaks(")); c = collections.Counter(); samples = {r["sample"] for r in S}; w = csv.writer(open(out, "w"), delimiter="\t", lineterminator="\n"); w.writerow(["flank5mb", "sample", "arm", "place_start", "place_length", "n_runs"])
for r in S:
    k = key(r["flank"]); places = [tuple(map(int, x.split(":")[:2])) for x in r[col].split(",") if x != "."]; assert len(places) == int(r["breaks"]), r; places = [x for x in places if x[0] < FLANK]
    if not places: c["flanks spanned everywhere"] += 1; continue
    if k in RM: c["removed flanks"] += 1; continue
    c["kept flanks with a place"] += 1; hit = 0
    for s, n in places: runs = [x for x in N[k] if x[0] >= s and sum(x) <= s + n]; hit |= bool(runs); w.writerow([r["flank"], r["sample"], re.sub("arm$", "", r["flank"].rsplit("_", 2)[1] + r["flank"].rsplit("_", 1)[1]), s, n, ",".join(f"{a}:{b}" for a, b in sorted(runs)) or "."])
    c["of these with a run of Ns in a place"] += hit; c["of these without"] += not hit
print(f"{len(S)} flanks of {len(samples)} samples in the scan, {len(RM)} removed flanks, {sum(map(len, N.values()))} runs of Ns;", dict(c))
