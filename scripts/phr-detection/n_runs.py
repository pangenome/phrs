"""Every run of Ns (1 bp or more) of every sequence of a bgzipped FASTA: name, length of the sequence, start (0-based), length of the run. usage: n_runs.py FASTA_GZ OUT_TSV BGZIP"""
import re, subprocess, sys, time
fa, out, bgz = sys.argv[1:4]; t0 = time.time(); p = subprocess.Popen([bgz, "-dc", "-@", "6", fa], stdout=subprocess.PIPE, bufsize=1 << 24); n = b = r = 0; name = None; buf = []
o = open(out, "w"); o.write("flank\tlength\tstart\trun\n"); print(time.strftime("%F %T"), "reading", fa, flush=True)
def done():
    global n, b, r
    if name is None: return
    s = b"".join(buf); n += 1; b += len(s)
    if not s: sys.exit(f"empty sequence {name}")
    for m in re.finditer(rb"[Nn]+", s): r += 1; o.write(f"{name}\t{len(s)}\t{m.start()}\t{m.end() - m.start()}\n")
for l in p.stdout:
    if l[:1] == b">": done(); name = l[1:].split()[0].decode(); buf = []
    else: buf.append(l.strip())
done(); o.close(); rc = p.wait(); print(time.strftime("%F %T"), f"{n} sequences, {b} bases, {r} runs of Ns, bgzip exit {rc}, {time.time() - t0:.0f} s", flush=True); sys.exit(rc)
