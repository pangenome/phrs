"""Direct scan of one transmission, no FastGA and no mapping filter. Step A: minimap2 of the child haplotype against both haplotypes of the parent, differences (X+I+D) per 2 kb window on the parent's same chromosome. Step B: stretches >= 10 kb of windows with >= 3 differences or no same-chromosome alignment (one good window tolerated inside) are aligned again to the whole parent, best same chromosome against best other chromosome."""
import sys, re, collections, subprocess as sp, time
t,q,p,wd,mm,th,out=sys.argv[1:8]; W=2000; ch=lambda n:re.split("[#_]",n)[-1]; log=lambda *a:print(time.strftime("[%H:%M:%S]"),*a,flush=True)
fai=lambda f:{x[0]:tuple(map(int,x[1:5])) for x in (l.split("\t") for l in open(f+".fai"))}
qi=fai(q); log(t,"query",len(qi),"sequences",sum(v[0] for v in qi.values()),"bp")
CG=re.compile(r"(\d+)([=XID])")
def walk(x):
    """per window of the query: [covered query bp, differences]"""
    cg=next(y[5:] for y in x if y.startswith("cg:Z:")); ops=CG.findall(cg); s,e=int(x[2]),int(x[3]); pos=s if x[4]=="+" else e; d=collections.defaultdict(lambda:[0,0])
    for n,o in ops:
        n=int(n)
        if o=="D": d[min(pos,e-1)//W if x[4]=="+" else max(pos-1,s)//W][1]+=n; continue
        while n:
            if x[4]=="+": b=pos//W; k=min(n,(b+1)*W-pos); pos+=k
            else: b=(pos-1)//W; k=min(n,pos-b*W); pos-=k
            d[b][0]+=k; d[b][1]+=k*(o!="="); n-=k
    return d
best={}; n=collections.Counter()
P=sp.Popen([mm,"-cx","asm5","--eqx","--secondary=no","-t",th,p,q],stdout=sp.PIPE,stderr=open(wd+"/a.log","w"),text=True)
for l in P.stdout:
    x=l.rstrip("\n").split("\t"); n["alignments"]+=1
    if ch(x[0])!=ch(x[5]): n["alignments to another chromosome"]+=1; continue
    for b,(c,d) in walk(x).items():
        if c==min(W,qi[x[0]][0]-b*W): k=(x[0],b); best[k]=min(best.get(k,10**9),d)
assert P.wait()==0; log("step A",dict(n))
R=[]; tot=collections.Counter()
for c,v in qi.items():
    N=v[0]//W; bad=[]
    for b in range(N):
        d=best.get((c,b)); tot["identical" if d==0 else "1-2 differences" if d is not None and d<3 else "3 or more" if d is not None else "no full same-chromosome alignment"]+=1
        if d is None or d>=3: bad.append(b)
    i=0
    while i<len(bad):
        j=i
        while j+1<len(bad) and bad[j+1]-bad[j]<=2: j+=1
        s,e=bad[i],bad[j]+1
        if e-s>=5: R+=[(c,a*W,min(a+50,e)*W) for a in range(s,e,50) if min(a+50,e)-a>=5]
        i=j+1
log("windows",dict(tot),"stretches",len(R),"kb",sum(e-s for _,s,e in R)/1000)
with open(q,"rb") as f, open(wd+"/r.fa","wb") as g:
    for c,s,e in R:
        L,o,b,w=qi[c]; f.seek(o+s//b*w+s%b); z=f.read((e//b*w+e%b)-(s//b*w+s%b)).replace(b"\n",b"").upper(); g.write(f">{c}:{s}-{e}\n".encode()+z+b"\n")
S=collections.defaultdict(dict)
P=sp.Popen([mm,"-cx","asm5","--eqx","-N","200","-p","0.05","-t",th,p,wd+"/r.fa"],stdout=sp.PIPE,stderr=open(wd+"/b.log","w"),text=True)
for l in P.stdout:
    x=l.rstrip("\n").split("\t"); nm=int(next(y for y in x if y.startswith("NM:i:"))[5:]); d=int(x[1])-(int(x[3])-int(x[2]))+nm; k="same" if ch(x[5])==ch(x[0].split(":")[0]) else "other"
    if k not in S[x[0]] or d<S[x[0]][k][0]: S[x[0]][k]=(d,x[5],int(x[7]),int(x[8]))
assert P.wait()==0
with open(out,"w") as g:
    print("transmission","query","bp","same_differences","same_seq","same_start","other_differences","other_seq","other_start",sep="\t",file=g); k=collections.Counter()
    for c,s,e in R:
        r=f"{c}:{s}-{e}"; a=S[r].get("same",(e-s,"none",0,0)); b=S[r].get("other",(e-s,"none",0,0)); k["other chromosome closer" if b[0]<a[0] else "same chromosome closer or equal"]+=1
        print(t,r,e-s,*a[:3],*b[:3],sep="\t",file=g)
log("step B",dict(k),"->",out)
