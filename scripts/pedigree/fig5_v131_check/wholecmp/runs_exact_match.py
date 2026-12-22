"""Second method, no aligner: for every 2 kb window of every run, is the child's sequence present letter by letter in the transmitting parent, on the same chromosome and on the donor chromosome? v1.3.2 sequences."""
import csv, collections, re, os
from multiprocessing import Pool
os.chdir("/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/v132")
S={"paper":"cenfix/own","n10":"wholecmp/scoring/ani_n10_whole/own","n18":"wholecmp/own","matches":"wholecmp/scoring/matches_whole/own","lla":"wholecmp/scoring/log-length-ani_whole/own"}
J={"pat":"PAN027pat_vs_PAN011","mat":"PAN027mat_vs_PAN010","kid":"PAN028mat_vs_PAN027"}
fx=lambda p:{x[0]:tuple(map(int,x[1:5])) for x in (l.split("\t") for l in open(p+".fai"))}
Q={t:(f"inputs/{j}_joint.query.fa",) for t,j in J.items()}; T={t:(f"inputs/{j}_joint.target.fa",) for t,j in J.items()}
Q={t:(p,fx(p)) for t,(p,) in Q.items()}; T={t:(p,fx(p)) for t,(p,) in T.items()}
def seq(p,i,n,s=0,e=None):
    L,o,b,w=i[n]; e=min(L,e or L)
    with open(p,"rb") as f: f.seek(o+s//b*w+s%b); r=f.read((e//b*w+e%b)-(s//b*w+s%b))
    return r.replace(b"\n",b"").upper()
C=bytes.maketrans(b"ACGTN",b"TGCAN"); ch=lambda n:re.split("[#_]",n)[-1]
R=[]
for k,d in S.items():
    for r in csv.DictReader(open(d+"/stats/pedigree_runs.runs.tsv"),delimiter="\t"):
        c,x=r["query"].rsplit(":",1); s,e=map(int,x.split("-")); R.append((k,r["category"],r["transmission"],ch(c),s,e,ch(r["donor"].rsplit(":",1)[0])))
N=collections.defaultdict(set)
for k,cat,t,c,s,e,o in R:
    for x in [(s,e)]+[(p,min(p+2000,e)) for p in range(s,e,2000)]:
        for tc in (c,o): N[(t,tc)].add((c,)+x)
def work(a):
    (t,tc),W=a; out={}; q,qi=Q[t]; p,pi=T[t]; pat={}
    for c,s,e in W:
        n=[x for x in qi if ch(x)==c]; assert len(n)==1,(t,c,n); pat[(c,s,e)]=seq(q,qi,n[0],s,e)
    H=[x for x in pi if ch(x)==tc]; assert H,(t,tc)
    for h in H:
        g=seq(p,pi,h)
        for w,z in pat.items():
            for z2 in (z,z.translate(C)[::-1]):
                i=g.find(z2,max(0,w[1]-1000000),w[2]+1000000) if tc==w[0] else -1
                near=i>=0
                if i<0: i=g.find(z2)
                if i>=0:
                    v=out.get((t,tc)+w,(False,False)); out[(t,tc)+w]=(True,v[1] or near)
    return out
if __name__=="__main__":
    A={}
    with Pool(40) as P:
        for o in P.imap_unordered(work,sorted(N.items(),key=lambda x:-len(x[1]))): A.update(o)
    for k in S:
        n=collections.Counter(); win=collections.Counter()
        for kk,cat,t,c,s,e,o in R:
            if kk!=k: continue
            w=[(c,p,min(p+2000,e)) for p in range(s,e,2000)]; a=[(t,c)+x in A for x in w]; near=[A.get((t,c)+x,(0,0))[1] for x in w]; b=[(t,o)+x in A for x in w]
            g=cat=="acro_acro" and "acro-acro" or cat
            n[(g,"runs")]+=1; n[(g,"whole run identical on the same chromosome of the parent")]+=(t,c,c,s,e) in A; n[(g,"every window identical on the same chromosome")]+=all(a); n[(g,"every window identical within 1 Mb of the same coordinate")]+=all(near); n[(g,"no window identical on the same chromosome")]+=not any(a)
            n[(g,"whole run identical on the donor chromosome")]+=(t,o,c,s,e) in A; n[(g,"every window identical on the donor chromosome")]+=all(b)
            for x,y in zip(a,b): win["same yes" if x else "same no","donor yes" if y else "donor no"]+=1
        print("\n"+k); [print("  ",g,"|",x,"|",v) for (g,x),v in sorted(n.items()) if v]; print("   windows",dict(win))
