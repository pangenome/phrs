#!/usr/bin/env python3
"""Iteration check of the v1.3.2 short-read correction (user 2026-12-10: iterate until no correctable candidate is left).
After a round changed a haplotype, only the sequence around its edits changed, so the next round needs only those places: per edit of
the last round (VCF on BASE coordinates, BASE = sequence the round was applied to), the 3 short-read sets (Illumina cell, Element cell,
blood Illumina) aligned to BASE (ILLDIR/cram/HAP.SRC.cram, primary records, edit +- 3 kb) are re-aligned with bwa mem 0.7.17 (-K 10000000,
as fq2bam) to the corrected sequence +- 3 kb (FINAL); each record keeps the MAPQ of its genome-wide alignment (placement in the genome
does not change for a few-bp edit, and a local reference alone would give MAPQ 60 to paralogous reads). Duplicates are marked
(samtools fixmate -m, markdup). Parabricks 4.7.1 deepvariant calls each source on all windows of all haplotypes together (one sample per
source; windows are separate contigs). Candidate = position within +- 1 kb of an edit where Illumina cell and Element are both PASS 1/1
GQ >= 20 with the same ALT and blood is PASS 1/1 with the same ALT (the hom_same class of blood_check.py at GQ >= 20). A candidate is
"known" when the genome-wide cell-line candidates of the base (ILLDIR/concord/HAP.cell.tsv, every row of which went through the rule of
round 2 or 3) hold the same contig, base position (FINAL position minus the length changes of the edits before it) and REF/ALT lengths;
only "new" candidates mean the correction has not converged (a known one was already decided, e.g. undecided_no_long_reads).
usage: local_round.py SPEC.tsv OUT_DIR GPU CORES   SPEC rows: HAP, BASE_FA, EDITS_VCF_GZ (BASE coordinates), FINAL_FA, ILLDIR
out: OUT_DIR/candidates.tsv (every candidate, column known), OUT_DIR/summary.tsv (per haplotype: edits, windows, reads per source,
candidates, new_candidates),
OUT_DIR/edit_sites.tsv (the 3 calls at each edit position on FINAL: expected no PASS variant)."""
import sys, os, gzip, subprocess, collections, datetime
SPEC, O, G, C = sys.argv[1:5]; os.makedirs(O, exist_ok=True); D = os.getcwd()
ST = "/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools"; BWA = os.path.expanduser("~/.guix-profile/bin/bwa")
SIF = "containers/parabricks_4.7.1-1.sif"; SRC = ("illumina_cell", "element_cell", "illumina_blood"); PAD, WIN = 3000, 1000
log = lambda m: print(f"[{datetime.datetime.now().isoformat(timespec='seconds')}] {m}", file=sys.stderr, flush=True)
sh = lambda c: subprocess.run(["bash", "-c", "set -euo pipefail; " + c], check=True, capture_output=True, text=True).stdout
fai = lambda f: {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(f + ".fai")}
ref_out, sites, summ = open(f"{O}/windows.fa", "w"), [], collections.OrderedDict(); ED, KN = {}, {}
for line in open(SPEC):
    if line.startswith("hap\t"): continue
    H, B, V, F, I = line.rstrip("\n").split("\t"); LB, LF = fai(B), fai(F)
    E = sorted((x[0], int(x[1]), x[3], x[4]) for x in (l.rstrip("\n").split("\t") for l in gzip.open(V, "rt")) if x[0][0] != "#")
    cum, sh_ = [], collections.Counter()
    for c, p, r, a in E: cum.append(p + sh_[c]); sh_[c] += len(a) - len(r)  # FINAL position of each edit
    ED[H] = [(c, fp, len(a) - len(r)) for (c, p, r, a), fp in zip(E, cum)]
    KN[H] = {(x[0], int(x[1]), len(x[2]), len(x[3])) for x in (l.split("\t") for l in open(f"{I}/concord/{H}.cell.tsv")) if x[0] != "contig"}
    W = []  # windows on FINAL, merged: (contig, start0, end0, [edits])
    for (c, p, r, a), fp in zip(E, cum):
        s, e = max(0, fp - 1 - PAD), min(LF[c], fp - 1 + len(a) + PAD)
        if W and W[-1][0] == c and s <= W[-1][2]: W[-1][2] = max(W[-1][2], e); W[-1][3].append((p, fp, r, a))
        else: W.append([c, s, e, [(p, fp, r, a)]])
    summ[H] = {"edits": len(E), "windows": len(W)}
    for c, s, e, ed in W:
        name = f"{H.replace('#', '_')}__{c.split('#')[-1]}__{s}"; seq = sh(f"{ST} faidx {F} '{c}:{s + 1}-{e}' | tail -n +2 | tr -d '\\n'")
        ref_out.write(f">{name}\n{seq}\n")
        for p, fp, r, a in ed: sites.append((H, c, p, fp, r, a, name, fp - 1 - s))
        for src in SRC:  # reads of the BASE region (edit shift is small: BASE window = FINAL window mapped back by the first edit)
            p0 = ed[0][0]; bs = max(1, p0 - PAD); be = bs + (e - s)  # base window = FINAL window placed at the first edit (records overlapping it)
            sam = sh(f"{ST} view -F 0x900 -T {I}/ref/{H}.decoy.fa {I}/cram/{H}.{src}.cram '{c}:{bs}-{be}'")
            with open(f"{O}/{name}.{src}.sam", "w") as f: f.write(sam)
ref_out.close(); sh(f"{BWA} index {O}/windows.fa 2>/dev/null; {ST} faidx {O}/windows.fa"); log(f"{len(sites)} edits in {sum(v['windows'] for v in summ.values())} windows")
names = [l[1:].strip() for l in open(f"{O}/windows.fa") if l[0] == ">"]
for src in SRC:
    mq = {}; fq1, fq2, fqs = open(f"{O}/{src}.1.fq", "w"), open(f"{O}/{src}.2.fq", "w"), open(f"{O}/{src}.s.fq", "w"); rec = collections.defaultdict(dict)
    for n in names:
        H = n.split("__")[0].replace("_", "#", 1); summ[H].setdefault(f"reads_{src}", 0)
        for l in open(f"{O}/{n}.{src}.sam"):
            x = l.split("\t"); k = 1 if int(x[1]) & 64 else 2; q, sq = x[9], x[10]
            if int(x[1]) & 16: q = q[::-1].translate(str.maketrans("ACGTN", "TGCAN")); sq = sq[::-1]
            rn = f"{H.replace('#', '_')}:{x[0]}"  # both haplotype CRAMs of a person hold the same read names
            if k in rec[rn]: continue
            rec[rn][k] = (q, sq); mq[(rn, k)] = int(x[4]); summ[H][f"reads_{src}"] += 1
    for r, v in rec.items():
        if 1 in v and 2 in v: fq1.write(f"@{r}\n{v[1][0]}\n+\n{v[1][1]}\n"); fq2.write(f"@{r}\n{v[2][0]}\n+\n{v[2][1]}\n")
        else: k, (q, sq) = next(iter(v.items())); fqs.write(f"@{r}_{k}\n{q}\n+\n{sq}\n"); mq[(f"{r}_{k}", 0)] = mq[(r, k)]
    for f in (fq1, fq2, fqs): f.close()
    rg = f"@RG\\tID:{src}\\tSM:{src}\\tLB:{src}\\tPL:{'ELEMENT' if src == 'element_cell' else 'ILLUMINA'}"
    raw = sh(f"taskset -c {C} {BWA} mem -t 16 -K 10000000 -R '{rg}' {O}/windows.fa {O}/{src}.1.fq {O}/{src}.2.fq 2>/dev/null; "
             f"taskset -c {C} {BWA} mem -t 16 -K 10000000 -R '{rg}' {O}/windows.fa {O}/{src}.s.fq 2>/dev/null | grep -v '^@'")
    out = []
    for l in raw.splitlines():
        if l[0] == "@": out.append(l); continue
        x = l.split("\t"); fl = int(x[1]); key = (x[0], 1 if fl & 64 else 2) if fl & 1 else (x[0], 0)
        if key not in mq: sys.exit(f"ERROR no genome-wide MAPQ for {key}")
        if x[2] != "*": x[4] = str(min(int(x[4]), mq[key]))
        out.append("\t".join(x))
    open(f"{O}/{src}.local.sam", "w").write("\n".join(out) + "\n")
    sh(f"cd {O}; {ST} sort -n {src}.local.sam | {ST} fixmate -m - - | {ST} sort - | {ST} markdup - {src}.bam; {ST} index {src}.bam")
    nm = sum(1 for l in out if l[0] != "@" and not int(l.split("\t")[1]) & 0x904); nt = sum(1 for l in out if l[0] != "@" and not int(l.split("\t")[1]) & 0x900)
    log(f"{src}: {len(rec):,} read names re-aligned; primary records {nt:,}, mapped {nm:,} ({nm / nt:.4f})")
    sh(f"cd {D}; CUDA_VISIBLE_DEVICES={G} taskset -c {C} apptainer exec --nv -B /moosefs,/scratch {SIF} pbrun deepvariant --ref {O}/windows.fa "
       f"--in-bam {O}/{src}.bam --out-variants {O}/{src}.vcf --num-gpus 1 --tmp-dir {O} > {O}/{src}.pb.log 2>&1")
    log(f"{src}: DeepVariant done")
call = {}
for src in SRC:
    for l in open(f"{O}/{src}.vcf"):
        if l[0] == "#": continue
        x = l.rstrip("\n").split("\t"); f = dict(zip(x[8].split(":"), x[9].split(":")))
        call[(src, x[0], int(x[1]))] = (x[3], x[4], x[6], f["GT"], int(f.get("GQ", 0) or 0))
cand = []
for (src, n, p), (r, a, flt, gt, gq) in call.items():
    if src != "illumina_cell" or flt != "PASS" or gt not in ("1/1", "1|1") or gq < 20: continue
    el, bl = call.get(("element_cell", n, p)), call.get(("illumina_blood", n, p))
    if not el or el[:3] != (r, a, "PASS") or el[3] not in ("1/1", "1|1") or el[4] < 20: continue
    if not bl or bl[:3] != (r, a, "PASS") or bl[3] not in ("1/1", "1|1"): continue
    near = [s for s in sites if s[6] == n and abs(s[7] - (p - 1)) <= WIN]
    if near:
        H, c = near[0][0], near[0][1]; fp = near[0][3] - near[0][7] + p - 1; bp = fp - sum(d for c2, f2, d in ED[H] if c2 == c and f2 < fp)
        cand.append((H, n, p, r, a, c, fp, bp, "yes" if (c, bp, len(r), len(a)) in KN[H] else "no"))
with open(f"{O}/candidates.tsv", "w") as f:
    f.write("haplotype\twindow\tpos_in_window\tref\talt\tcontig\tfinal_pos\tbase_pos\tknown\n"); [f.write("\t".join(map(str, c)) + "\n") for c in cand]
with open(f"{O}/edit_sites.tsv", "w") as f:
    f.write("haplotype\tcontig\tbase_pos\tfinal_pos\tref\talt\t" + "\t".join(SRC) + "\n")
    for H, c, p, fp, r, a, n, off in sites:
        cs = [";".join(f"{v[0]}>{v[1]}:{v[2]}:{v[3]}:GQ{v[4]}" for (s2, n2, p2), v in call.items() if s2 == s and n2 == n and abs(p2 - 1 - off) <= 5) or "none" for s in SRC]
        f.write(f"{H}\t{c}\t{p}\t{fp}\t{r}\t{a}\t" + "\t".join(cs) + "\n")
for H in summ: summ[H]["candidates"] = sum(1 for c in cand if c[0] == H); summ[H]["new_candidates"] = sum(1 for c in cand if c[0] == H and c[8] == "no")
with open(f"{O}/summary.tsv", "w") as f:
    k = ["edits", "windows"] + [f"reads_{s}" for s in SRC] + ["candidates", "new_candidates"]; f.write("haplotype\t" + "\t".join(k) + "\n")
    for H, v in summ.items(): f.write(H + "\t" + "\t".join(str(v.get(x, 0)) for x in k) + "\n")
log(f"DONE: {len(cand)} candidates, {sum(v['new_candidates'] for v in summ.values())} new; {dict((H, (v['candidates'], v['new_candidates'])) for H, v in summ.items())}")
