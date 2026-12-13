#!/usr/bin/env python3
"""Review of the local reassemblies of one list (reasm_batch.sh / reasm_worker.sh), applying nothing.
usage: reasm_review.py LIST PAD OUT_TSV   (run in washu_v131; LIST rows: HAP CHR START END START132 END132, v1.3.1 1-based)
Per region dir v132_work/reasm/HAP.CHR.START-END.ul (window.fa = v1.3.1 window, region at START - window_start) and per assembly
(*.paf = minimap2 -cx asm5 --cs, window = target; flye.fa, hifiasm.*.fa) and contig: blocks are oriented (minus strand = reverse complement,
query positions counted on it); exact runs = cs ':' stretches >= 5 kb. A contig spans the region when, on one strand, an exact run ends
>= 5 kb before the region start (left cut L = that run's end) and another starts after the region end (right cut R = run start), with
the contig positions in order. The piece = oriented contig between the two cuts replaces window[L:R] (5 kb exact flanks by construction).
Per spanning contig: bp replaced, piece bp, identical to the window or not, and which other assemblies give the same new window over
the union of the cuts. Region class: chrom_end (< 500 kb from an end), satellite (window region +- 0 overlaps annot_v131b/SM cenSat BED,
v1.3.1 coordinates), inner. Decision per changed contig (rules of 2026-12-07/09): covered_by_accepted_piece (inside v132_work/reasm/
accepted.tsv); chrom_end or satellite: candidate only if hifiasm and flye give the same new window, else fail_needs_two_assemblies; inner:
fail_other_assembly_differs when the other assembler (hifiasm vs flye) also spans with another new window, else candidate. Candidates get a
check dir OUT_TSV.dirs/NAME (window.fa, new_window.fa, check.tsv) for reasm_reads.py, which tests reads and Illumina k-mers.
out: OUT_TSV (one row per region x assembly x spanning contig, plus a 'none' row per region and assembly without one)."""
import sys, os, re, glob, collections, datetime
LST, PAD, OUT = sys.argv[1], int(sys.argv[2]), sys.argv[3]
log = lambda m: print(f"[{datetime.datetime.now().isoformat(timespec='seconds')}] {m}", file=sys.stderr, flush=True)
RC = str.maketrans("ACGTN", "TGCAN")
def fa(f):
    s = {}; c = None
    for l in open(f):
        if l[0] == ">": c = l[1:].split()[0]; s[c] = []
        else: s[c].append(l.strip())
    return {k: "".join(v).upper() for k, v in s.items()}
FL = {}
for sm in ("PAN010", "PAN011", "PAN027", "PAN028"):
    for l in open(f"longref/{sm}.dip.fa.fai"): x = l.split("\t"); FL[x[0]] = int(x[1])
SAT = collections.defaultdict(list)
for sm in ("PAN010", "PAN011", "PAN027", "PAN028"):
    for l in open(f"annot_v131b/{sm}.polished.diploid.cenSat.bed"):
        x = l.split("\t"); n = x[0].split(".")  # PAN010/011/028: haplotype1/2; PAN027: maternal/paternal = hap 1/2 (checked by chromosome lengths 2026-12-11)
        hp = {"haplotype1": "1", "haplotype2": "2", "maternal": "1", "paternal": "2"}.get(n[2]) or sys.exit(f"ERROR unknown cenSat haplotype name {x[0]}")
        SAT[f"{n[0]}#{hp}#{n[1]}"].append((int(x[1]), int(x[2]), x[3]))
ACC = [l.rstrip("\n").split("\t") for l in open("v132_work/reasm/accepted.tsv")][1:]
rows = []; os.makedirs(OUT + ".dirs", exist_ok=True)
for line in open(LST):
    h, ch, s, e = line.split()[:4]; s, e = int(s), int(e); d = f"v132_work/reasm/{h}.{ch}.{s}-{e}.ul"; ctg = f"{h}#{ch}"
    if not os.path.exists(f"{d}/window.fa"): log(f"{d}: no window.fa (region failed early)"); rows.append((h, ch, s, e, "-", "-", "no_window") + ("",) * 8); continue
    (wn, W), = fa(f"{d}/window.fa").items(); a = int(wn.rsplit(":", 1)[1].split("-")[0]); rs, re_ = s - a, e - a + 1
    sat = [x[2] for x in SAT[ctg] if x[1] >= s and x[0] <= e]
    end = "chrom_end" if min(s, FL[ctg] - e) < 500000 else "satellite:" + ",".join(sorted(set(sat))) if sat else "inner"
    acc = any(x[1] == ctg and int(x[2]) <= e and s <= int(x[3]) for x in ACC)
    new = {}
    for paf in sorted(glob.glob(f"{d}/*.paf")):
        asm = os.path.basename(paf)[:-4]; Q = fa(f"{d}/{asm}.fa"); runs = collections.defaultdict(list)
        for l in open(paf):
            x = l.rstrip("\n").split("\t"); q, ql, st = x[0], int(x[1]), x[4]
            cs = [f for f in x[12:] if f.startswith("cs:Z:")][0][5:]; t = int(x[7]); qq = int(x[2]) if st == "+" else ql - int(x[3])
            for op, v in re.findall(r"([:*+\-])([A-Za-z0-9]+)", cs):
                if op == ":":
                    n = int(v)
                    if n >= 5000: runs[(q, st)].append((t, t + n, qq))
                    t += n; qq += n
                elif op == "*": t += 1; qq += 1
                elif op == "-": t += len(v)
                elif op == "+": qq += len(v)
        found = False
        for (q, st), rr in runs.items():
            lf = [r for r in rr if r[1] <= rs - 5000]; rt = [r for r in rr if r[0] >= re_]
            if not lf or not rt: continue
            l0 = max(lf, key=lambda r: r[1]); r0 = min(rt, key=lambda r: r[0]); L, qL = l0[1], l0[2] + l0[1] - l0[0]; R, qR = r0[0], r0[2]
            if qR <= qL: continue
            O = Q[q] if st == "+" else Q[q].translate(RC)[::-1]; piece = O[qL:qR]
            assert W[L - 5000:L] == O[qL - 5000:qL] and W[R:R + 5000] == O[qR:qR + 5000], "flanks not exact"
            nw = W[:L] + piece + W[R:]; ch_ = piece != W[L:R]; found = True; new[(asm, q)] = (L, R, qL, qR, nw, ch_, st)
        if not found: rows.append((h, ch, s, e, asm, "none", end) + ("",) * 8)
    for (asm, q), (L, R, qL, qR, nw, ch_, st) in new.items():
        same = sorted({a2 for (a2, q2), v in new.items() if a2 != asm and v[4] == nw})
        fam = lambda x: x == "flye"; agree = any(fam(x) != fam(asm) for x in same); ospan = any(fam(a2) != fam(asm) for a2, q2 in new)
        dec = ("-" if not ch_ else "covered_by_accepted_piece" if acc else ("candidate" if agree else "fail_needs_two_assemblies") if end != "inner"
               else "fail_other_assembly_differs" if ospan and not agree else "candidate")
        cand = dec == "candidate"
        rows.append((h, ch, s, e, asm, q, end, st, L, R, R - L, qR - qL, "changed" if ch_ else "identical", ",".join(same) or "-", dec))
        if cand:
            cd = f"{OUT}.dirs/{h}.{ch}.{s}.{asm}.{q}"; os.makedirs(cd, exist_ok=True)
            open(f"{cd}/window.fa", "w").write(f">{wn}\n{W}\n"); open(f"{cd}/new_window.fa", "w").write(f">new\n{nw}\n")
            open(f"{cd}/check.tsv", "w").write(f"cut_window\t{L}-{R}\ncut_contig\t{qL}-{qR}\n")
    log(f"{h} {ch} {s}-{e} ({end}): {len(new)} spanning contigs, {sum(v[5] for v in new.values())} changed")
with open(OUT, "w") as f:
    f.write("hap\tchr\tstart\tend\tassembly\tcontig\tposition\tstrand\tcut_L\tcut_R\twindow_bp\tpiece_bp\tvs_window\tsame_new_window_as\tdecision\n")
    for r in rows: f.write("\t".join(map(str, r)) + "\n")
log(f"wrote {OUT}: {len(rows)} rows, {sum(r[-1] == 'candidate' for r in rows)} candidates")
