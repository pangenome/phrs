#!/usr/bin/env python3
"""GENECONV events by the counting rule of the Methods and the contig span of the fragments of the TUBB8 and SEPTIN14 events.
Rule (paper.tex, Methods "Gene conversion"): a copy is converted when it is in >= 3 cross-arm fragments with simulated p < 0.05 / number of batches,
and converted copies of one batch with the same fragments and the same partner arms are one event.
Input: gc_{tubb8,rest,acro}.summary.tsv and .fragments.cross_arm.tsv (data/audit_sources/homogenization/), the alignments and copy tables of
duplicon_monophyly.py (SEPTIN14_f8192_units.fa/.tsv, TUBB8_TUBB8B_f8192_units.fa/.tsv) and one FASTA with the windows of the focal copies.
The columns of a fragment are columns of the batch alignment after the filters of geneconv_families.py (>= 90% non-N columns, <= 2% from the arm consensus,
columns N or gap in every kept copy dropped, batches of 20 haplotypes sorted by name). The focal copy sequence between the two columns is searched in its window.
RM.tsv: RepeatMasker rows (BED 0-based, columns contig start end name score strand class family) of the two SEPTIN14 copies, from the assembly annotation.
usage: proof_tubb8_events.py HOMOG_DIR MSA_DIR WINDOWS.fa RM.tsv OUTDIR"""
import collections, csv, re, sys, time
from pathlib import Path

log = lambda *a: print(time.strftime("%F %T"), *a, file=sys.stderr, flush=True)
H, M, WIN, RMF, OUT = (Path(x) for x in sys.argv[1:6])
RC = str.maketrans("ACGT", "TGCA")


def fa(p):
    d, n = {}, None
    for l in open(p):
        l = l.rstrip("\n")
        if l.startswith(">"): n = l[1:].split()[0]; d[n] = []
        else: d[n].append(l)
    return {k: "".join(v) for k, v in d.items()}


def events(g):
    S = list(csv.DictReader(open(H / f"gc_{g}.summary.tsv"), delimiter="\t")); F = list(csv.DictReader(open(H / f"gc_{g}.fragments.cross_arm.tsv"), delimiter="\t"))
    groups = collections.defaultdict(list)
    for s in S: groups[re.sub(r"_b\d+$", "", s["alignment"])].append(s)
    for grp, SS in sorted(groups.items()):
        nb = len(SS); names = {s["alignment"] for s in SS}
        Fs = [f for f in F if f["alignment"] in names and float(f["sim_p"]) < 0.05 / nb]
        per = collections.defaultdict(lambda: collections.defaultdict(list))
        for f in Fs:
            a, b = f["names"].split(";")
            for x, y in ((a, b), (b, a)): per[f["alignment"]][x].append((y.split("_")[0], int(float(f["begin"])), int(float(f["end"]))))
        ev = collections.defaultdict(list)
        for al, c in per.items():
            for x, L in c.items():
                if len(L) >= 3: ev[(al, tuple(sorted(set(L))))].append((x, len(L)))
        yield grp, nb, len([f for f in F if f["alignment"] in names]), len(Fs), ev


def kept_columns(msa, batch, focal):
    """replicate geneconv_families.py: batch alignment, kept copies and kept columns; return the focal row and the column list"""
    seqs = fa(msa); L = len(next(iter(seqs.values()))); haps = sorted({"_".join(k.split("_")[1:3]) for k in seqs})
    hs = set(haps[(batch - 1) * 20:batch * 20]); b = {k: v for k, v in seqs.items() if "_".join(k.split("_")[1:3]) in hs}
    keep = {k: v for k, v in b.items() if sum(c != "N" for c in v) >= 0.9 * L}
    cons = {}
    for arm in {k.split("_")[0] for k in keep}:
        vs = [v for k, v in keep.items() if k.split("_")[0] == arm]
        cons[arm] = [(collections.Counter(c for c in (v[j] for v in vs) if c in "ACGT").most_common(1) or [("N", 0)])[0][0] for j in range(L)]
    far = []
    for k, v in keep.items():
        cs = cons[k.split("_")[0]]; n = sum(1 for j in range(L) if v[j] in "ACGT" and cs[j] != "N")
        if sum(1 for j in range(L) if v[j] in "ACGT" and cs[j] != "N" and v[j] != cs[j]) / max(1, n) > 0.02: far.append(k)
    for k in far: del keep[k]
    cols = [j for j in range(L) if any(v[j] not in "N-" for v in keep.values())]
    log(f"{Path(msa).name} batch {batch}: {len(b)} copies, {len(keep)} kept, {len(far)} far from the arm consensus, {len(cols)} of {L} columns used, focal {focal} kept {focal in keep}")
    return seqs[focal], cols


def span(msa, tsv, win, batch, focal, b, e):
    """contig span of the focal copy between reduced columns b..e (1-based)"""
    row, cols = kept_columns(msa, batch, focal); seg = "".join(c for c in row[cols[b - 1]:cols[e - 1] + 1] if c in "ACGT")
    t = next(r for r in csv.DictReader(open(tsv), delimiter="\t") if r["name"] == focal); w = win[t["target"]]; ws = int(re.search(r":(\d+)-", t["target"]).group(1))
    out = []
    for q in (seg, seg.translate(RC)[::-1]):
        i = w.find(q[:40]); j = w.find(q[-40:])
        if i >= 0 and j >= 0: out = [(ws + i, ws + j + 40 - 1, len(seg))]; break
    return t, seg, out


rows = []
for g in ("tubb8", "rest", "acro"):
    for grp, nb, nf, nfs, ev in events(g):
        rows.append((grp, nb, nf, nfs, len({x for k in ev.values() for x, _ in k}), len(ev)))
        for (al, key), xs in sorted(ev.items()):
            print(f"{grp}\t{al}\t{','.join(f'{x}:{n}' for x, n in xs)}\t{dict(collections.Counter(p for p, b, e in key))}\t{sorted({(b, e) for p, b, e in key})}")
with open(OUT / "geneconv_events.tsv", "w") as fh:
    fh.write("family_level\tbatches\tcross_arm_fragments\tsignificant_fragments_p_over_batches\tconverted_copies\tevents\n")
    for r in rows: fh.write("\t".join(map(str, r)) + "\n")
win = fa(WIN); log(f"windows {sorted(win)}")
with open(OUT / "geneconv_event_spans.tsv", "w") as fh:
    fh.write("family_level\tbatch\tcopy\tpartner_arm\tcolumn_begin\tcolumn_end\tcopy_window\tcontig_start\tcontig_end\tlength_bp\trepeatmasker_overlaps(name:class:bp_in_span)\talu_bp_in_span\tinside_one_alu\n")
    RM = [l.split("\t") for l in open(RMF).read().splitlines() if l]
    for fam, msa, tsv, grp in (("SEPTIN14", "SEPTIN14_f8192_units.fa", "SEPTIN14_f8192_units.tsv", "SEPTIN14_f8192_units"), ("TUBB8", "TUBB8_TUBB8B_f8192_units.fa", "TUBB8_TUBB8B_f8192_units.tsv", "TUBB8_TUBB8B_f8192_units")):
        g = "rest" if fam == "SEPTIN14" else "tubb8"
        for gg, nb, nf, nfs, ev in events(g):
            if gg != grp: continue
            for (al, key), xs in sorted(ev.items()):
                batch = int(al.rsplit("_b", 1)[1])
                for x, n in xs:
                    for p, b, e in key:
                        t, seg, sp = span(M / msa, M / tsv, win, batch, x, b, e)
                        s0, s1, ln = sp[0] if sp else ("NA", "NA", len(seg))
                        ov = [(r[3], r[6], min(int(r[2]), s1) - max(int(r[1]) + 1, s0) + 1, int(r[1]) + 1 <= s0 and int(r[2]) >= s1) for r in RM if sp and r[0] == t["target"].split(":")[0] and int(r[2]) >= s0 and int(r[1]) + 1 <= s1]
                        chk = any(r[0] == t["target"].split(":")[0] for r in RM)  # RepeatMasker rows given for this contig
                        rm = (",".join(f"{a}:{c}:{d}" for a, c, d, _ in ov) or "none", sum(d for a, c, d, _ in ov if c == "SINE"), int(any(z and a.startswith("Alu") for a, c, d, z in ov))) if chk else ("not_checked",) * 3
                        fh.write(f"{grp}\t{batch}\t{x}\t{p}\t{b}\t{e}\t{t['target']}\t{s0}\t{s1}\t{ln}\t" + "\t".join(map(str, rm)) + "\n")
log("wrote", OUT)
