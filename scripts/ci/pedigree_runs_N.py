#!/usr/bin/env python3
"""Count N and other non-ACGT bases in the query and donor interval of each of the 51 pedigree runs (Extended Data Fig. 6)
and within 50 kb on each side, reading the bgzip v1.3.2 assemblies by random access (.fai + .gzi).
Intervals come from data/audit_sources/pedigree/own_pedigree_runs.runs.tsv (copy given as RUNS).
usage (octopus01): python3 pedigree_runs_N.py RUNS > pedigree_runs_N.tsv"""
import csv

import struct, zlib, sys, os
D='/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/release_v1.3.2/assemblies'
TR = {"pat": "PAN011_to_PAN027", "mat": "PAN010_to_PAN027", "kid": "PAN027_to_PAN028"}
IV = []
for r in csv.DictReader(open(sys.argv[1]), delimiter="\t"):
    for role in ("query", "donor"):
        n, ab = r[role].rsplit(":", 1); a, b = map(int, ab.split("-")); IV.append((TR[r["transmission"]], r["run_id"], role, n, n.rsplit("#", 1)[0], a, b))
print(f"{len(IV)} intervals from {sys.argv[1]}", file=sys.stderr)
cache={}
def load(hap):
    if hap in cache: return cache[hap]
    fa=f'{D}/{hap}.fa.gz'
    fai={}
    for l in open(fa+'.fai'):
        p=l.split('\t'); fai[p[0]]=(int(p[1]),int(p[2]),int(p[3]),int(p[4]))
    g=open(fa+'.gzi','rb').read(); n=struct.unpack('<Q',g[:8])[0]
    tab=[(0,0)]+[struct.unpack('<QQ',g[8+16*i:24+16*i]) for i in range(n)]
    cache[hap]=(fa,fai,tab); return cache[hap]
def readu(fa,tab,u0,u1):
    # uncompressed byte range [u0,u1)
    import bisect
    keys=[t[1] for t in tab]
    i=bisect.bisect_right(keys,u0)-1
    c0,uo=tab[i]
    out=bytearray()
    with open(fa,'rb') as f:
        f.seek(c0)
        pos=uo
        while pos<u1:
            hdr=f.read(18)
            if len(hdr)<18: break
            xlen=struct.unpack('<H',hdr[10:12])[0]
            extra=hdr[12:12+xlen] if xlen<=6 else None
            rest=f.read(xlen-6) if xlen>6 else b''
            allx=hdr[12:18]+rest
            # find BC subfield
            j=0;bsize=None
            while j<len(allx):
                si=allx[j:j+2]; sl=struct.unpack('<H',allx[j+2:j+4])[0]
                if si==b'BC': bsize=struct.unpack('<H',allx[j+4:j+6])[0]
                j+=4+sl
            cdata=f.read(bsize+1-12-xlen-8)
            f.read(8)
            d=zlib.decompressobj(-15).decompress(cdata)
            if pos+len(d)>u0: out+=d[max(0,u0-pos):]
            pos+=len(d)
    return bytes(out[:u1-u0])
def fetch(hap,name,a,b):
    fa,fai,tab=load(hap)
    L,off,lb,lw=fai[name]
    a=max(0,a); b=min(L,b)
    u0=off+(a//lb)*lw+a%lb; u1=off+((b-1)//lb)*lw+(b-1)%lb+1
    raw=readu(fa,tab,u0,u1)
    return raw.replace(b'\n',b'')
# self-test against streaming for the first 1 kb of chr1 of first haplotype
import gzip
h0=IV[0][4]; fa,fai,tab=load(h0)
nm=list(fai)[0]
with gzip.open(fa,'rb') as z:
    hd=z.readline(); assert hd.strip()==(b'>'+nm.encode()), (hd,nm)
    seq=b''
    while len(seq)<2000: seq+=z.readline().strip()
assert fetch(h0,nm,0,2000)==seq[:2000]
print('selftest ok',h0,nm,file=sys.stderr)
print('transmission\trun_id\trole\tregion\tlen_read\tN_in\tN_in_pm50kb\tlen_pm50kb\tnonACGTN_in')
for t,r,role,name,hap,a,b in IV:
    s=fetch(hap,name,a,b); w=fetch(hap,name,a-50000,b+50000)
    nN=s.upper().count(b'N'); nw=w.upper().count(b'N')
    other=len(s)-sum(s.upper().count(x) for x in (b'A',b'C',b'G',b'T',b'N'))
    print(f'{t}\t{r}\t{role}\t{name}:{a}-{b}\t{len(s)}\t{nN}\t{nw}\t{len(w)}\t{other}')
