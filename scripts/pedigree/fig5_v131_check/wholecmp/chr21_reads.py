"""chr21 stretch of the PAN011 -> PAN027 transmission: does PAN011 carry the longer sequence that PAN027 has at chr21:2,926,614-3,054,724, or is his assembly short there?
A) PAN011 long reads aligned to PAN011 (longmap, v1.3.1): depth per 10 kb and clipped read ends (>= 2 kb) along his chr21 copy h1 around the junctions.
B) PAN011 ONT reads aligned to PAN027 (ont_full/*onPAN027.v131.cram): reads that cross the extra sequence on PAN027 paternal chr21, their largest insertion or deletion and mismatch rate, against control windows of the same size on the same copy."""
import subprocess as sp,re,glob,collections,sys,os,statistics as st
from multiprocessing import Pool
D="/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131"; ST="/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools"; CG=re.compile(r"(\d+)([MIDNSHP=X])")
def reads(a):
    cr,ref,reg=a; o=[]
    p=sp.run([ST,"view","-T",ref,"-F","0x904",cr,reg],capture_output=True,text=True); assert p.returncode==0,(cr,p.stderr[-400:])
    for l in p.stdout.splitlines():
        x=l.split("\t"); g=[(int(n),c) for n,c in CG.findall(x[5])]; s=int(x[3])-1; e=s+sum(n for n,c in g if c in "MDN=X"); nm=next((int(y[5:]) for y in x[11:] if y.startswith("NM:i:")),-1)
        big=[(c,n) for n,c in g if c in "ID" and n>=500]; lc=g[0][0] if g[0][1] in "SH" else 0; rc=g[-1][0] if g[-1][1] in "SH" else 0
        o.append((x[0],s,e,int(x[4]),nm-sum(n for c,n in big) if nm>=0 else -1,big,lc,rc))
    return os.path.basename(cr),reg,o
if __name__=="__main__":
    ref=f"{D}/longref/PAN011.dip.fa"; ctg=[l.split("\t")[0] for l in open(ref+".fai") if l.split("\t")[0].endswith("chr21")]; print("PAN011 chr21 names",ctg)
    h1=[c for c in ctg if "#1#" in c or "h1" in c][0]
    J=[(c,ref,f"{h1}:2700001-3300000") for c in sorted(glob.glob(f"{D}/longmap/PAN011.*.cram"))]
    r7=f"{D}/longref/PAN027.dip.fa"; c7=[l.split("\t")[0] for l in open(r7+".fai") if l.split("\t")[0].endswith("chr21")]; h2=[c for c in c7 if "#2#" in c or "h2" in c][0]; print("PAN027 paternal chr21",h2)
    K=[(c,r7,f"{h2}:2600001-3500000") for c in sorted(glob.glob(f"{D}/ont_full/*PAN011.onPAN027.v131.cram"))]
    with Pool(12) as p: A=p.map(reads,J+K,1)
    print("A) PAN011 reads on PAN011",h1)
    for n,reg,o in A[:len(J)]:
        dep=[]
        for w in range(2700000,3300000,20000): dep.append(sum(min(e,w+20000)-max(s,w) for _,s,e,*_r in o if s<w+20000 and e>w)/20000)
        cl=collections.Counter()
        for _,s,e,q,nm,big,lc,rc in o:
            if lc>=2000: cl[("start",s//2000*2000)]+=1
            if rc>=2000: cl[("end",e//2000*2000)]+=1
            for c,k in big: cl[(c,"indel>=500")]+=1
        print(n,"reads",len(o),"depth per 20 kb from 2.70 Mb",[round(d) for d in dep]); print("   clipped ends",[(k,v) for k,v in cl.most_common(12)])
    B=[x for n,reg,o in A[len(J):] for x in o]; print("B) PAN011 ONT reads on PAN027 paternal chr21, primary",len(B),"from",len(K),"files")
    for lab,a,b in [("junction left",2916000,2936000),("junction right",3044000,3064000),("extra sequence 2,926-3,055 whole",2926000,3055000),("stretch 3,000-3,014",3000000,3014000),("stretch +- 20 kb",2980000,3034000)]+[("control",x,x+129000) for x in (2620000,2760000,3080000,3220000)]+[("control 54 kb",x,x+54000) for x in (2620000,2760000,3080000,3220000)]:
        z=[r for r in B if r[1]<=a and r[2]>=b]; g=[r for r in z if not r[5]]
        print(f"{lab} {a}-{b}: spanning {len(z)}, without an indel >= 500 bp {len(g)}, of these MAPQ >= 20 {sum(r[3]>=20 for r in g)}, median differences per kb {st.median([1000*r[4]/(r[2]-r[1]) for r in g]) if g else 'NA'}")
