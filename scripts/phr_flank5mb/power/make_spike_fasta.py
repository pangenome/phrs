#!/usr/bin/env python3
"""R1-M8 per-arm detection power: spike shared sequence into the flanks of one chromosome end.
For every haplotype that has a flank of ARM and of DONOR among the KEEP flanks, the L bp next to the DONOR telomere (in
telomere-to-centromere orientation) replace L bp of the ARM flank, at the telomere (--mode telomere) or right after the
haplotype's PHR in the final call (--mode after_phr), oriented so that the donor's telomere side faces the ARM telomere.
Each inserted copy carries exactly round((1 - D) * L) substitutions at distinct random positions (only at A, C, G or T, keeping the case), so its
identity to the donor sequence is D; the random generator is seeded by --seed, the flank name, L and D, so every run gives the
same sequences. Flank names do not change, so the final call's names, lengths and lists still apply.
Writes OUT.mod.fa (the modified ARM flanks), OUT.mod.txt (their names), OUT.queries_orig.txt (KEEP minus the modified flanks,
the queries to take from the original FASTA), OUT.targets.txt (N modified flanks sampled with --seed, the same for every L and
D), OUT.insert.tsv (flank, haplotype, PHR length in the final call, insert start and end in flank coordinates, substitutions).
p flanks have the telomere at position 0, q flanks at the end (as in find-multichr-regions-incremental.py).
--mode none writes the ARM flanks unchanged (regression test of the two-pass alignment against the final PAFs).
usage: make_spike_fasta.py --fasta FA_GZ --samtools BIN --keep TXT --calls TSV --arm chr3_p --donor chr16_q --length L
       --identity D --mode telomere|after_phr|none --targets N --seed S --out PREFIX"""
import argparse, collections, csv, hashlib, random, re, subprocess, sys, time

ap = argparse.ArgumentParser()
for a in ("--fasta", "--samtools", "--keep", "--calls", "--arm", "--donor", "--out"): ap.add_argument(a, required=True)
ap.add_argument("--length", type=int, required=True); ap.add_argument("--identity", type=float, required=True)
ap.add_argument("--mode", choices=["telomere", "after_phr", "none"], required=True)
ap.add_argument("--targets", type=int, required=True); ap.add_argument("--seed", type=int, required=True)
a = ap.parse_args()
log = lambda m: print(f"[{time.strftime('%F %T')}] {m}", file=sys.stderr, flush=True)
log(f"args {vars(a)}")
L, D = a.length, a.identity
if a.mode != "none" and (not 0 < D <= 1 or L <= 0): sys.exit("FATAL --identity in (0, 1] and --length > 0")
NAME = re.compile(r"^(.+?#\d+)#.*_(chr[0-9XY]+)_([pq])arm$")
keep = [l.strip() for l in open(a.keep) if l.strip()]
by = collections.defaultdict(dict)
for n in keep:
    m = NAME.match(n)
    if not m: sys.exit(f"FATAL flank name not parsed: {n}")
    by[m.group(1)][m.group(2) + "_" + m.group(3)] = n
hap = sorted(h for h in by if a.arm in by[h] and a.donor in by[h])
log(f"KEEP flanks {len(keep)}, haplotypes {len(by)}; with {a.arm} {sum(a.arm in v for v in by.values())}, with {a.donor} "
    f"{sum(a.donor in v for v in by.values())}, with both (modified) {len(hap)}")
if len(hap) < a.targets: sys.exit(f"FATAL only {len(hap)} haplotypes with both ends, {a.targets} targets asked")
phr = {}
for r in csv.DictReader(open(a.calls), delimiter="\t"):
    phr[r["seq"]] = 0 if r["region_start"] == "." else int(r["region_end"]) - int(r["region_start"])
need = [by[h][a.arm] for h in hap] + [by[h][a.donor] for h in hap]
miss = [n for n in need if n not in phr]
if miss: sys.exit(f"FATAL {len(miss)} flanks not in the calls, e.g. {miss[:3]}")
r = subprocess.run([a.samtools, "faidx", a.fasta] + need, check=True, capture_output=True, text=True).stdout
seq = {}; cur = None
for l in r.split("\n"):
    if l.startswith(">"): cur = l[1:].split()[0]; seq[cur] = []
    elif cur: seq[cur].append(l.strip())
seq = {k: "".join(v) for k, v in seq.items()}  # case kept (soft-masking as in the original FASTA)
if set(seq) != set(need): sys.exit(f"FATAL samtools returned {len(seq)} of {len(need)} sequences")
log(f"extracted {len(seq)} sequences ({sum(map(len, seq.values()))} bp)")
comp = str.maketrans("ACGTNacgtn", "TGCANtgcan"); rc = lambda s: s.translate(comp)[::-1]
nsub = round((1 - D) * L); nmod = 0
with open(f"{a.out}.mod.fa", "w") as fo, open(f"{a.out}.insert.tsv", "w") as ti:
    ti.write("flank\thaplotype\tphr_length_final\tinsert_start\tinsert_end\tsubstitutions\tdonor_N\n")
    for h in hap:
        t, d = by[h][a.arm], by[h][a.donor]; s, ds = seq[t], seq[d]
        if L > len(ds): sys.exit(f"FATAL donor {d} shorter than {L}")
        tel = ds[:L] if a.donor.endswith("_p") else rc(ds[-L:])  # donor segment, telomere first
        P = phr[t] if a.mode == "after_phr" else 0
        if P + L > len(s): sys.exit(f"FATAL {t}: PHR {P} + insert {L} > flank {len(s)}")
        rng = random.Random(int(hashlib.sha256(f"{a.seed}|{t}|{L}|{D}".encode()).hexdigest(), 16))
        ins = list(tel); pos = [i for i in range(L) if ins[i] in "ACGTacgt"]
        if len(pos) < nsub: sys.exit(f"FATAL {t}: {len(pos)} non-N bases for {nsub} substitutions")
        for i in rng.sample(pos, nsub):
            b = rng.choice([x for x in "ACGT" if x != ins[i].upper()]); ins[i] = b if ins[i].isupper() else b.lower()
        ins = "".join(ins)
        if a.mode == "none": st, new = 0, s  # regression: original sequence
        elif a.arm.endswith("_p"): st, new = P, s[:P] + ins + s[P + L:]
        else: st, new = len(s) - P - L, s[:len(s) - P - L] + rc(ins) + s[len(s) - P:]
        if len(new) != len(s): sys.exit(f"FATAL {t}: length changed")
        fo.write(f">{t}\n" + "\n".join(new[i:i + 60] for i in range(0, len(new), 60)) + "\n")
        ti.write(f"{t}\t{h}\t{phr[t]}\t{st}\t{st + (0 if a.mode == 'none' else L)}\t{0 if a.mode == 'none' else nsub}\t{sum(c not in 'ACGTacgt' for c in tel)}\n"); nmod += 1
mod = [by[h][a.arm] for h in hap]
open(f"{a.out}.mod.txt", "w").write("\n".join(mod) + "\n")
q = [n for n in keep if n not in set(mod)]
open(f"{a.out}.queries_orig.txt", "w").write("\n".join(q) + "\n")
tg = sorted(random.Random(a.seed).sample(sorted(mod), a.targets))
open(f"{a.out}.targets.txt", "w").write("\n".join(tg) + "\n")
log(f"modified {nmod} {a.arm} flanks with {L} bp of {a.donor} at identity {D} ({nsub} substitutions, mode {a.mode}); "
    f"original queries {len(q)}; targets {len(tg)}; outputs {a.out}.*")
