#!/usr/bin/env python3
"""Check one local-reassembly candidate against the v1.3.2 rule (user 2026-12-07), applying nothing.
usage: reasm_check.py OUT_DIR CONTIG_FA CONTIG CORES SM
in OUT_DIR: window.fa (assembly window), <CONTIG_FA> and its .paf (minimap2 -cx asm5 --cs, window = target).
1 cut points: L = 5 kb after the start of the last difference-free stretch >= 5 kb of the left block (largest-tstart block before the gap),
  R = 5 kb before the end of the first difference-free stretch >= 5 kb of the right block; replacement = contig[qL:qR] for window[L:R].
2 reads: HiFi blood, ONT duplex, ONT adaptive sampling reads of the window (all-to-all CRAMs, both haplotypes' windows) aligned with
  minimap2 2.28 to old and new window; per read, alignment score AS of the best primary record: new > old better, < worse.
3 k-mers: 21-mers of old window[L-1000:R+1000] and new equivalent absent from short/meryl/SM.k21.meryl (Illumina SRA runs of the person; Element not included).
out: OUT_DIR/check.tsv and new_window.fa"""
import sys, re, subprocess, collections, datetime, os, tempfile
O, CF, CT, C, SM = sys.argv[1:6]
ST = "/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools"; MM = "/gnu/store/rsmc9kvv071g67513m76pxxqvsvc8p4n-minimap2-2.28/bin/minimap2"
ML = "/gnu/store/8zwv41mb9sgb08652jfn9s4h697550v9-meryl-1.4.1/bin/meryl-lookup"
log = lambda m: print(f"[{datetime.datetime.now().isoformat(timespec='seconds')}] {m}", flush=True)
def fa(f):
    s = {}; c = None
    for l in open(f):
        if l[0] == ">": c = l[1:].split()[0]; s[c] = []
        else: s[c].append(l.strip())
    return {k: "".join(v).upper() for k, v in s.items()}
W = list(fa(f"{O}/window.fa").items())[0]; Q = fa(f"{O}/{CF}")[CT]
B = []
for l in open(f"{O}/{CF.replace('.fa', '.paf')}"):
    x = l.rstrip().split("\t")
    if x[0] != CT or int(x[9]) < 100000: continue
    cs = [f for f in x[12:] if f.startswith("cs:Z:")][0][5:]; t, q, st = int(x[7]), int(x[2]) if x[4] == "+" else None, x[4]
    if st != "+": sys.exit("ERROR minus-strand block: not handled")
    pts = []; d = []  # (t, q) at each step; difference positions in t
    for op, v in re.findall(r"([:*+\-])([A-Za-z0-9]+)", cs):
        if op == ":": pts.append((t, q, int(v))); t += int(v); q += int(v)
        elif op == "*": d.append(t); t += 1; q += 1
        elif op == "-": d.append(t); t += len(v)
        elif op == "+": d.append(t); q += len(v)
    B.append((int(x[7]), int(x[8]), pts, d))
B.sort(); left, right = B[0], B[-1]
log(f"blocks >= 100 kb: {[(b[0], b[1], len(b[3])) for b in B]}")
runs = lambda b: [(s, s + n, qq) for s, qq, n in b[2] if n >= 5000]
lr, rr = runs(left)[-1], runs(right)[0]
L, qL = lr[0] + 5000, lr[2] + 5000; R, qR = rr[1] - 5000, rr[2] + (rr[1] - rr[0]) - 5000
old, new = W[1], W[1][:L] + Q[qL:qR] + W[1][R:]
assert W[1][L - 5000:L] == Q[qL - 5000:qL] and W[1][R:R + 5000] == Q[qR:qR + 5000], "flanks not exact"
log(f"cut: window {L:,}-{R:,} ({R - L:,} bp) -> contig {qL:,}-{qR:,} ({qR - qL:,} bp); exact 5 kb flanks verified")
open(f"{O}/new_window.fa", "w").write(f">new\n{new}\n"); open(f"{O}/old_window.fa", "w").write(f">old\n{old}\n")
T = tempfile.mkdtemp(dir="/scratch/guarracino/tmp/phrs", prefix="rchk.")
res = [("cut_window", f"{L}-{R}"), ("cut_contig", f"{qL}-{qR}")]
wn = W[0]; ctg, rng = wn.rsplit(":", 1); a, b = map(int, rng.split("-")); hap = ctg.rsplit("#", 1)[0]; sis = hap[:-1] + ("2" if hap.endswith("1") else "1"); ch = ctg.rsplit("#", 1)[1]
for t in ("hifi_blood", "ont_duplex", "ont_as"):
    fq = f"{T}/{t}.fq"
    with open(fq, "w") as f:
        v = subprocess.run(f"taskset -c {C} {ST} view -F 0x904 -T longref/{SM}.dip.fa -b longmap/{SM}.{t}.cram '{ctg}:{a}-{b}' '{sis}#{ch}:{a}-{b}' | {ST} fastq - 2>/dev/null", shell=True, capture_output=True, text=True, check=True).stdout
        f.write(v)
    sc = {}
    for w in ("old", "new"):
        out = subprocess.run(f"taskset -c {C} {MM} -t 8 -a -x {'map-hifi' if t == 'hifi_blood' else 'map-ont'} {O}/{w}_window.fa {fq} 2>/dev/null | {ST} view -F 0x904 -", shell=True, capture_output=True, text=True, check=True).stdout
        sc[w] = {}
        for l in out.splitlines():
            x = l.split("\t"); s = [int(f[5:]) for f in x[11:] if f.startswith("AS:i:")][0]
            sc[w][x[0]] = max(s, sc[w].get(x[0], -10**9))
    n = set(sc["old"]) | set(sc["new"]); c = collections.Counter("better" if sc["new"].get(r, -10**9) > sc["old"].get(r, -10**9) else "worse" if sc["new"].get(r, -10**9) < sc["old"].get(r, -10**9) else "same" for r in n)
    log(f"{t}: {len(n)} reads aligned, new better {c['better']}, worse {c['worse']}, same {c['same']}"); res += [(f"{t}_{k}", c[k]) for k in ("better", "worse", "same")]
for w, s, e in (("old", L - 1000, R + 1000), ("new", L - 1000, L + (qR - qL) + 1000)):
    seq = (old if w == "old" else new)[s:e]; open(f"{T}/{w}.k.fa", "w").write(f">{w}\n{seq}\n")
    subprocess.run([ML, "-existence", "-sequence", f"{T}/{w}.k.fa", "-mers", f"short/meryl/{SM}.k21.meryl", "-output", f"{T}/{w}.k.txt"], check=True)
    x = open(f"{T}/{w}.k.txt").read().split(); tot, found = int(x[1]), int(x[3]); res.append((f"kmer_missing_{w}", tot - found)); log(f"k-mers {w}: {tot} total, {tot - found} absent from the reads")
open(f"{O}/check.tsv", "w").write("".join(f"{k}\t{v}\n" for k, v in res))
subprocess.run(["rm", "-r", T], check=True); log("DONE")
