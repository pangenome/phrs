"""Second look at the direct scan. Every stretch whose best same-chromosome alignment has >= 5 differences is cut in 20 kb pieces (2 kb window grid kept) and aligned to the whole parent with all secondary alignments: per window the fewest differences on the same chromosome and on another one. An inherited copy is identical apart from assembly errors, so a window supports an exchange when another chromosome has <= 1 difference and the same chromosome >= 3 (or no copy). Runs: >= 5 supporting windows in a row."""
import sys, os, re, collections, subprocess as sp, csv
import importlib.util as u
V="/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/v132"; g=u.spec_from_file_location("x",V+"/wholecmp/scripts/runs_exact_match.py"); m=u.module_from_spec(g); g.loader.exec_module(m)
g=u.spec_from_file_location("p",V+"/wholecmp/scripts/walk.py"); wk=u.module_from_spec(g); g.loader.exec_module(wk)
t=sys.argv[1]; MM,TMP=os.environ["MM"],os.environ["TMPD"]; W=2000; Q,qi=m.Q[t]; P,pi=m.T[t]; OUT=V+"/wholecmp/direct"
if os.environ.get("QFA"): Q=os.environ["QFA"]; qi=m.fx(Q); OUT=os.environ["OUTD"]
R=[r for r in csv.DictReader(open(f"{OUT}/{t}.tsv"),delimiter="\t")]; S=[r for r in R if int(r["same_differences"])>=5]; print(t,"stretches",len(R),"with >= 5 differences on the best same-chromosome alignment",len(S),"kb",sum(int(r["bp"]) for r in S)/1000,flush=True)
wins=[]; qf=f"{TMP}/{t}.q.fa"
with open(qf,"wb") as f:
    for r in S:
        c,x=r["query"].rsplit(":",1); s,e=map(int,x.split("-"))
        for a in range(s,e,20000): z=m.seq(Q,qi,c,a,min(a+20000,e)); f.write(f">{c}:{a}\n".encode()+z+b"\n")
        wins+=[(c,w) for w in range(s,e,W)]
same,oth={},{}
pr=sp.Popen([MM,"-cx","asm5","--eqx","-N","200","-p","0.1","-f","0.0002","-t",os.environ["SLURM_CPUS_PER_TASK"],P,qf],stdout=sp.PIPE,stderr=open(TMP+"/log","w"),text=True); n=0
for l in pr.stdout:
    x=l.rstrip("\n").split("\t"); n+=1; c,a=x[0].rsplit(":",1); h=x[5]
    for b,(cov,d) in wk.walk(x).items():
        if cov!=W: continue
        k=(c,int(a)+b*W); D=same if m.ch(h)==m.ch(c) else oth
        if d<D.get(k,(10**9,))[0]: D[k]=(d,h,int(x[7]))
assert pr.wait()==0; print("alignments",n,"windows",len(wins),"with a same-chromosome copy",sum(w in same for w in wins),"with a copy on another",sum(w in oth for w in wins),flush=True)
with open(f"{OUT}/{t}.windows.tsv","w") as f:
    print("query","start","same_differences","same_seq","other_differences","other_seq","other_start",sep="\t",file=f)
    for w in wins: a,b=same.get(w,("NA","NA",0)),oth.get(w,("NA","NA",0)); print(*w,a[0],a[1],b[0],b[1],b[2],sep="\t",file=f)
ok=[w for w in wins if w in oth and oth[w][0]<=1 and (w not in same or same[w][0]>=3)]; so=set(ok); print("windows that support an exchange",len(ok),dict(collections.Counter(m.ch(w[0]) for w in ok)))
seen=set()
for w in ok:
    if w in seen: continue
    r=[w]
    while (r[-1][0],r[-1][1]+W) in so: r.append((r[-1][0],r[-1][1]+W))
    seen|=set(r)
    if len(r)>=3: print("RUN" if len(r)>=5 else "short",f"{w[0]}:{w[1]}-{r[-1][1]+W}",f"{len(r)*2} kb","same",[same.get(z,('NA',))[0] for z in r],"other",[oth[z][0] for z in r],dict(collections.Counter(oth[z][1] for z in r)))
