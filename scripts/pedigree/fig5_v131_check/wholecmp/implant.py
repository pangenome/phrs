"""End-to-end known-answer test of the direct scan on the acrocentric short arms, part 1: a child with implanted exchanges.
The child's five acrocentric chromosomes are copied. Stretches of L bp are taken at random positions (not on the 2 kb grid) of the short arms of the transmitting parent (either copy, no N), and each replaces the matching stretch of ANOTHER acrocentric short arm of the child, found with minimap2 (one alignment over >= 95% of the stretch). Implants stay >= 60 kb apart and >= 60 kb from Ns in the child. With ENDS=1 in the environment the same test on the other chromosome ends: the child has its 22 autosomes, and stretches come from and go to the last 500 kb of the arms that are not acrocentric short arms. usage: implant.py TRANSMISSION LENGTH N SEED OUT_FA TRUTH_TSV"""
import sys,os,re,random,collections,subprocess as sp
import importlib.util as u
V="/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/v132"; g=u.spec_from_file_location("x",V+"/wholecmp/scripts/runs_exact_match.py"); m=u.module_from_spec(g); g.loader.exec_module(m)
t,L,N,seed,out,truth=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]),sys.argv[5],sys.argv[6]; random.seed(seed); MM=os.environ["MM"]; TMP=os.environ["TMPD"]; AC=["chr13","chr14","chr15","chr21","chr22"]; ENDS=os.environ.get("ENDS")=="1"; SEL=[f"chr{i}" for i in range(1,23)] if ENDS else AC
ends=lambda c,n:([] if c in AC else [(0,500000)])+[(n-500000,n)]
Q,qi=m.Q[t]; P,pi=m.T[t]; par={"pat":"PAN011","mat":"PAN010","kid":"PAN027"}[t]
def hor(per):
    d={}
    for l in open(f"{V}/../annot_v132/{per}.polished.diploid.cenSat.bed"):
        x=l.split("\t"); p=x[0].split(".")
        if "active_hor" in x[3]: k=(p[1],p[2]); d[k]=min(d.get(k,10**12),int(x[1]))
    return d
hp=hor(par); hc=hor("PAN028" if t=="kid" else "PAN027"); cs={}; cend={}
for n in qi:
    c=m.ch(n)
    if c in SEL:
        cs[c]=(n,bytearray(m.seq(Q,qi,n))); lab={"pat":"paternal","mat":"maternal"}.get(t) or "haplotype"+n.split("#")[1]; cend[c]=ends(c,qi[n][0]) if ENDS else [(0,hc[(c,lab)])]
print("child regions",cend,flush=True)
# donors
ps={h:m.seq(P,pi,h) for h in pi if m.ch(h) in SEL}; D=[]
for h,z in ps.items():
    if ENDS: D+=[(h,*x) for x in ends(m.ch(h),len(z))]; continue
    hap={"1":("haplotype1","maternal"),"2":("haplotype2","paternal")}[re.search(r"h(\d)",h.split("#")[-1])[1]]; e=[hp[(m.ch(h),x)] for x in hap if (m.ch(h),x) in hp][0]; D+=[(h,0,e)]
c=[]; 
while len(c)<N*(60 if ENDS else 12):
    h,b,e=random.choices(D,[x[2]-x[1] for x in D])[0]; s=random.randrange(b,e-L)
    if b"N" not in ps[h][s:s+L]: c.append((h,s))
with open(TMP+"/child.fa","wb") as f:
    for n,z in cs.values(): f.write(b">"+n.encode()+b"\n"+bytes(z)+b"\n")
with open(TMP+"/d.fa","wb") as f:
    for h,s in c: f.write(f">{h}:{s}\n".encode()+ps[h][s:s+L]+b"\n")
H=collections.defaultdict(list)
r=sp.run([MM,"-cx","asm5","-N","50","-p","0.1","-t",os.environ["SLURM_CPUS_PER_TASK"],TMP+"/child.fa",TMP+"/d.fa"],capture_output=True,text=True); assert r.returncode==0,r.stderr[-500:]
for l in r.stdout.splitlines():
    x=l.split("\t"); h,s=x[0].rsplit(":",1); q=m.ch(x[5])
    if q!=m.ch(h) and int(x[3])-int(x[2])>=0.95*L and any(b<=int(x[7]) and int(x[8])<e for b,e in cend[q]) and not cs[q][1][max(0,int(x[7])-60000):int(x[8])+60000].count(b"N"): H[(h,int(s))].append((q,int(x[7]),int(x[8]),x[4],int(x[2]),int(x[3]),int(next(y for y in x if y.startswith("NM:i:"))[5:])))
used=collections.defaultdict(list); E=[]; random.shuffle(c)
for k in c:
    if len(E)>=N: break
    a=[y for y in H.get(k,[]) if all(y[2]+60000<u0 or y[1]-60000>u1 for u0,u1 in used[y[0]])]
    if a: y=random.choice(a); used[y[0]].append((y[1],y[2])); E.append((k,y))
print("stretches drawn",len(c),"with a matching place on another arm of the child",len(H),"implanted",len(E),flush=True)
sh=collections.defaultdict(int); T=[]
for (h,s),(q,a,b,st,qa,qb,nm) in sorted(E,key=lambda x:(x[1][0],x[1][1])):
    z=ps[h][s+qa:s+qb]; z=z if st=="+" else z.translate(m.C)[::-1]; o=sh[q]; cs[q][1][a+o:b+o]=z; sh[q]+=len(z)-(b-a); T.append((q,a+o,a+o+len(z),h,s+qa,s+qb,st,nm,len(z)-(b-a)))
with open(out,"wb") as f, open(out+".fai","w") as i:
    p=0
    for n,z in cs.values(): hd=b">"+n.encode()+b"\n"; f.write(hd+bytes(z)+b"\n"); p+=len(hd); print(n,len(z),p,len(z),len(z)+1,sep="\t",file=i); p+=len(z)+1
with open(truth,"w") as f:
    print("chrom","start","end","donor","donor_start","donor_end","strand","differences_replaced","length_change",sep="\t",file=f); [print(*x,sep="\t",file=f) for x in T]
