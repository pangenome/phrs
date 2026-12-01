#!/usr/bin/env python3
"""Per-flank summary of the k-mer arm analysis.
usage: kmer_flank_summary.py TAG WINDOW REF_TSV SELF_TSV EXCLUDE_TSV CORRECT_NAMES_TSV OUT_TSV      (TAG k500 or k5m)
Window states: 'own' (a window of its own arm in another sample within mash distance 0.05), 'other' (no own-arm hit but another arm), 'none' (no hit).
Per flank: windows, shares of the three states, first_other = first window index of a run of >= 2 'other' windows that follows >= 1 'own' window (telomere side first), dup = windows with a same-flank hit >= 3 windows away.
Groups: excluded (the 28, matched on sample#hap chr arm), correct (the 8 spanned joins), random (rest)."""
import sys, re, csv, collections
TAG, W, REF, SELF, EX, CO, OUT = sys.argv[1:8]; W = int(W)
P = re.compile(r"^(([^#]+#[^#]+)#[^:]+:\d+-\d+_(chr[0-9XY]+)_(p|q)arm)\|(\d+)\|\d+$")
ex = {tuple(l.rstrip("\n").split("\t")) for l in open(EX) if l.strip()}
good = {tuple(l.rstrip("\n").split("\t")[:3]) for l in open(CO) if l.strip()}
st = collections.defaultdict(dict); dup = collections.defaultdict(int)
for r in csv.DictReader(open(REF), delimiter="\t"):
    m = P.match(r["window"]); st[m.group(1)][int(m.group(5))] = "own" if r["own_best"] != "NA" else "other" if r["other_arm"] != "NA" else "none"
for r in csv.DictReader(open(SELF), delimiter="\t"):
    if r["dup_best"] != "NA": dup[P.match(r["window"]).group(1)] += 1
NAME = re.compile(r"^([^#]+#[^#]+)#[^:]+:\d+-\d+_(chr[0-9XY]+)_(p|q)arm$")
with open(OUT, "w") as o:
    o.write("flank\tgroup\twindows\tshare_own\tshare_other\tshare_none\tfirst_other_idx\tfirst_other_kb\tdup_windows\tn_own_before\n")
    for f, d in sorted(st.items()):
        m = NAME.match(f); k = (m.group(1), m.group(2), m.group(3) + "arm"); g = "excluded" if k in ex else "correct" if k in good else "random"
        s = [d[i] for i in sorted(d)]; n = len(s); first = ""; seen_own = 0
        for i in range(n - 1):
            if s[i] == "own": seen_own += 1
            if seen_own and s[i] == "other" and s[i + 1] == "other": first = i; break
        o.write(f"{f}\t{g}\t{n}\t{s.count('own') / n:.3f}\t{s.count('other') / n:.3f}\t{s.count('none') / n:.3f}\t{first}\t{'' if first == '' else first * W // 1000}\t{dup[f]}\t{seen_own if first != '' else ''}\n")
print("wrote", OUT, file=sys.stderr)
