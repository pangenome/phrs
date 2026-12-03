#!/usr/bin/env python3
"""Read support along each flank, in 1 kb bins from the telomere: HPRC release-2 ONT or HiFi alignments to the same assembly (supplementary QC bucket, HTTPS).
usage: flank_read_profile.py NAMES PLATFORM OUT_TSV   (NAMES: flank names contig:a-b_chrN_(parm|qarm); PLATFORM ont or hifi; samtools in PATH)
Per bin: cov = mean depth of primary alignments; span = minimum number of primary alignments that cover the bin with >= 5 kb on both sides
(0 = no read joins the two sides there, as flank_span_scan.py); clips = alignment ends (primary or supplementary) inside the bin with a clip >= 500 bp;
tel_clips = those clips that are soft clips with >= 50% of their bases in TTAGGG/CCCTAA hexamers (the read continues into telomere repeat there).
A sample without a single BAM of the platform is logged and skipped."""
import sys, re, subprocess, urllib.request, datetime
import numpy as np
NAMES, PL, OUT = sys.argv[1:4]; A = 5000; B = 1000
S3 = "https://s3-us-west-2.amazonaws.com/human-pangenomics"; QC = "submissions/ca366a13-5bad-487b-8a57-97344e9aa0e4--HPRC_RELEASE_2_SUPPLEMENTARY_ASSEMBLY_QC"
NAME = re.compile(r"^(([^#]+)#[^#]+#[^:]+):(\d+)-(\d+)_(chr[0-9XY]+)_(parm|qarm)$"); OP = re.compile(r"(\d+)([MIDNSHP=X])")
log = lambda m: print(f"[{datetime.datetime.now():%F %T}] {m}", file=sys.stderr, flush=True); bams = {}
def bam(sm):
    if sm not in bams:
        x = urllib.request.urlopen(f"{S3}?list-type=2&prefix={QC}/{sm}/hprc_r2/assembly_qc/read_alignments/{PL}/", timeout=60).read().decode()
        k = [k for k in re.findall(r"<Key>([^<]+)</Key>", x) if k.endswith(".bam")]; bams[sm] = f"{S3}/{k[0]}" if len(k) == 1 else None
    return bams[sm]
with open(OUT, "w") as o:
    o.write("flank\tplatform\tbin_kb\tcov\tspan\tclips\ttel_clips\n")
    for nm in [l.strip() for l in open(NAMES) if l.strip()]:
        ctg, sm, fa, fb, arm = NAME.match(nm).group(1, 2, 3, 4, 6); fa, fb = int(fa), int(fb); L = fb - fa + 1; b = bam(sm)
        if b is None: log(f"SKIPPED {nm}: no single {PL} BAM for {sm}"); continue
        r = subprocess.run(["samtools", "view", b, f"{ctg}:{max(1, fa - A)}-{fb + A}"], capture_output=True)
        if r.returncode: sys.exit(f"FATAL samtools {nm}: {r.stderr[-300:].decode()}")
        cov, span, clips, tclips = np.zeros(L + 1), np.zeros(L + 1, np.int32), np.zeros(L + 1, np.int32), np.zeros(L + 1, np.int32); n = 0
        for l in r.stdout.decode().splitlines():
            f = l.split("\t", 10); fl = int(f[1])
            if fl & 0x104: continue
            pos = int(f[3]); c = OP.findall(f[5]); end = pos + sum(int(k) for k, op in c if op in "MDN=X") - 1
            for p, cl, soft, side in ((pos, int(c[0][0]) if c[0][1] in "SH" else 0, c[0][1] == "S", 0), (end, int(c[-1][0]) if c[-1][1] in "SH" else 0, c[-1][1] == "S", 1)):
                if cl >= 500 and fa <= p <= fb:
                    clips[p - fa] += 1
                    if soft:
                        cs = f[9][:cl] if side == 0 else f[9][-cl:]
                        if 6 * (cs.count("TTAGGG") + cs.count("CCCTAA")) >= 0.5 * cl: tclips[p - fa] += 1
            if fl & 0x800: continue
            n += 1
            for arr, s, e in ((cov, pos, end), (span, pos + A, end - A)):
                s, e = max(s, fa) - fa, min(e, fb) - fa
                if s <= e: arr[s] += 1; arr[e + 1] -= 1
        cov, span = np.cumsum(cov)[:L], np.cumsum(span)[:L]; clips, tclips = clips[:L], tclips[:L]
        if arm == "qarm": cov, span, clips, tclips = cov[::-1], span[::-1], clips[::-1], tclips[::-1]  # bin 0 next to the telomere
        for i in range(0, L, B):
            o.write(f"{nm}\t{PL}\t{i // B}\t{cov[i:i + B].mean():.1f}\t{span[i:i + B].min()}\t{clips[i:i + B].sum()}\t{tclips[i:i + B].sum()}\n")
        log(f"{nm[:50]} {PL}: {n} primary alignments, minimum span {span[A:L - A].min() if L > 2 * A else 'NA'}")
log("done")
