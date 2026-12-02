#!/usr/bin/env python3
"""Telomere + N-run joins: is the piece between the telomere and the first N run a real extra copy or an assembly artefact?
usage: undecided_join_check.py FASTA.gz GROUPS.tsv OUT.tsv   (samtools and minimap2 in PATH; GROUPS: flank, group per line, header 'flank')
Per flank, telomere-first (q arms reverse-complemented): first N run (>= 10 N) from the telomere; outer piece = telomere to the N run;
minimap2 -x asm20 of the outer piece on the rest of the flank (best primary: query cover, identity = matches / block length, offset of the
copy from the N run). Then for ONT and HiFi (HPRC release-2 QC alignments to the same assembly, HTTPS): over the outer piece, over the copy and
over a unique stretch (40 kb starting 20 kb past the copy), mean depth of primary alignments, the share of that depth with MAPQ >= 20, and
the primary reads that cross the N run with >= 5 kb on each side. Logs every flank, skipped samples and missing pieces."""
import sys, re, subprocess, urllib.request, datetime, tempfile, os
FA, GR, OUT = sys.argv[1:4]
S3 = "https://s3-us-west-2.amazonaws.com/human-pangenomics"; QC = "submissions/ca366a13-5bad-487b-8a57-97344e9aa0e4--HPRC_RELEASE_2_SUPPLEMENTARY_ASSEMBLY_QC"
NAME = re.compile(r"^(([^#]+)#[^#]+#[^:]+):(\d+)-(\d+)_(chr[0-9XY]+)_(parm|qarm)$"); OP = re.compile(r"(\d+)([MIDNSHP=X])")
log = lambda m: print(f"[{datetime.datetime.now():%F %T}] {m}", file=sys.stderr, flush=True); bams = {}
def bam(sm, pl):
    if (sm, pl) not in bams:
        x = urllib.request.urlopen(f"{S3}?list-type=2&prefix={QC}/{sm}/hprc_r2/assembly_qc/read_alignments/{pl}/", timeout=60).read().decode()
        k = [k for k in re.findall(r"<Key>([^<]+)</Key>", x) if k.endswith(".bam")]; bams[sm, pl] = f"{S3}/{k[0]}" if len(k) == 1 else None
    return bams[sm, pl]
def seq(region, rc):
    r = subprocess.run(["samtools", "faidx", FA, region] + (["-i"] if rc else []), check=True, capture_output=True, text=True)
    return "".join(r.stdout.split("\n")[1:]).upper()
def reads(b, ctg, lo, hi):
    r = subprocess.run(["samtools", "view", "-F", "0x904", b, f"{ctg}:{lo}-{hi}"], capture_output=True)
    if r.returncode: sys.exit(f"FATAL samtools view {b} {ctg}:{lo}-{hi}: {r.stderr[-300:].decode()}")
    out = []
    for l in r.stdout.decode().split("\n"):
        if not l: continue
        f = l.split("\t", 6); s = int(f[3]); e = s + sum(int(n) for n, o in OP.findall(f[5]) if o in "MDN=X"); out.append((s, e, int(f[4])))
    return out
grp = [l.rstrip("\n").split("\t") for l in open(GR) if l.strip() and not l.startswith("flank\t")]
log(f"{FA}; {len(grp)} flanks from {GR}")
with open(OUT, "w") as o:
    o.write("flank\tgroup\tn_start_kb\tn_len\tcopy_cover\tcopy_identity\tcopy_offset_kb\tcopy_strand\tplatform\touter_depth\touter_mapq20\tcopy_depth\tcopy_mapq20\tunique_depth\tunique_mapq20\tspanning_reads\n")
    for fl, g in grp:
        m = NAME.match(fl); ctg, sm, a, b, arm = m.group(1), m.group(2), int(m.group(3)), int(m.group(4)), m.group(6); q = arm == "qarm"
        s = seq(fl, q); L = len(s)
        nr = re.search(r"N{10,}", s)
        if not nr: log(f"{fl} ({g}): no N run, skipped"); o.write(f"{fl}\t{g}\tNA\t0" + "\tNA" * 12 + "\n"); continue
        n0, n1 = nr.start(), nr.end(); outer, inner = s[:n0], s[n1:]
        cov = idn = off = strand = "NA"; c0 = c1 = None
        if len(outer) >= 1000:
            with tempfile.TemporaryDirectory(dir=os.path.dirname(os.path.abspath(OUT))) as t:
                open(f"{t}/o.fa", "w").write(f">o\n{outer}\n"); open(f"{t}/i.fa", "w").write(f">i\n{inner}\n")
                r = subprocess.run(["minimap2", "-x", "asm20", "-c", "--secondary=no", f"{t}/i.fa", f"{t}/o.fa"], check=True, capture_output=True, text=True).stdout
            hits = sorted((l.split("\t") for l in r.split("\n") if l), key=lambda h: -int(h[9]))
            if hits:
                h = hits[0]; cov = f"{(int(h[3]) - int(h[2])) / len(outer):.3f}"; idn = f"{int(h[9]) / int(h[10]):.4f}"; strand = h[4]
                c0, c1 = n1 + int(h[7]), n1 + int(h[8]); off = f"{int(h[7]) / 1000:.1f}"
        tc = lambda t: (b - t) if q else (a + t)  # telomere offset -> contig position
        iv = {"outer": (0, n0), "copy": (c0, c1) if c0 is not None else None,
              "unique": (c1 + 20000, min(L, c1 + 60000)) if c1 is not None and c1 + 60000 <= L else None}
        for pl in ("ont", "hifi"):
            bb = bam(sm, pl)
            if bb is None: log(f"{fl}: no single {pl} BAM for {sm}, skipped"); o.write(f"{fl}\t{g}\t{n0 / 1000:.1f}\t{n1 - n0}\t{cov}\t{idn}\t{off}\t{strand}\t{pl}" + "\tNA" * 7 + "\n"); continue
            res = []
            for k in ("outer", "copy", "unique"):
                if iv[k] is None: res += ["NA", "NA"]; continue
                x0, x1 = sorted((tc(iv[k][0]), tc(iv[k][1]))); rd = reads(bb, ctg, x0, x1); w = x1 - x0
                d = sum(max(0, min(e, x1) - max(s0, x0)) for s0, e, mq in rd) / w; d20 = sum(max(0, min(e, x1) - max(s0, x0)) for s0, e, mq in rd if mq >= 20) / w
                res += [f"{d:.1f}", f"{d20 / d:.2f}" if d else "NA"]
            j0, j1 = sorted((tc(n0), tc(n1))); sp = sum(1 for s0, e, mq in reads(bb, ctg, j0, j1) if s0 <= j0 - 5000 and e >= j1 + 5000)
            o.write(f"{fl}\t{g}\t{n0 / 1000:.1f}\t{n1 - n0}\t{cov}\t{idn}\t{off}\t{strand}\t{pl}\t" + "\t".join(res) + f"\t{sp}\n"); o.flush()
            log(f"{fl} ({g}) {pl}: N at {n0 / 1000:.1f} kb, copy cover {cov} identity {idn}; outer/copy/unique depth {res[0]}/{res[2]}/{res[4]}, MAPQ>=20 share {res[1]}/{res[3]}/{res[5]}; spanning {sp}")
log(f"wrote {OUT}")
