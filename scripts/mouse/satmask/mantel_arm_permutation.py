#!/usr/bin/env python3
"""Arm-level Mantel test of the mouse maps with the arms permuted (rows and columns of the similarity matrix together), next to the null of
mantel_satmask.py, which permutes the arm pairs freely and so ignores that pairs share an arm. One- and two-sided p, 10,000 permutations.
Output columns: p1_arms p2_arms (arms permuted), p1_pairs p2_pairs (pairs permuted). usage: mantel_arm_permutation.py > OUT
With arguments it runs one set of tables (every stage or simulation in CONTACT_DIR), all arms and then without the arms of each EXCLUDE (comma list of prefixes, for example chrX,chrY):
mantel_arm_permutation.py DIST_MATRIX CONTACT_DIR [EXCLUDE ...] > OUT"""
import csv,os,sys,numpy as np
from multiprocessing import Pool
from scipy.stats import rankdata
B="/moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T/satmask/"
def dist(p):
    R=[l.rstrip("\n").split("\t") for l in open(p)]; h=R[0][1:]; return {(r[0],b):float(v) for r in R[1:] for b,v in zip(h,r[1:]) if v not in("","NA","nan")}
def con(p):
    a={}
    for r in csv.DictReader(open(p),delimiter="\t"):
        v=r.get("hic_contact_norm") or r.get("hic_contact_raw")
        if r["arm_a"]!=r["arm_b"] and v: a.setdefault(tuple(sorted((r["arm_a"],r["arm_b"]))),[]).append(float(v))
    return {k:np.mean(v) for k,v in a.items()}
def run(t):
    lab,D,c,st,res=t; d=dist(os.path.join(B,D)); C=con(f"{os.path.join(B,c)}/mouse_{st}_phr_{res}bp_seqlevel.tsv"); no=tuple(p+"_" for p in lab.split("without_")[1].split(",")) if "without_" in lab else ()
    K=[k for k in C if k in d and not(no and(k[0].startswith(no) or k[1].startswith(no)))]
    A=sorted({a for k in K for a in k}); ix={a:i for i,a in enumerate(A)}; n=len(A); S=np.full((n,n),np.nan)
    for a in A:
        for b in A:
            if a!=b and (a,b) in d: S[ix[a],ix[b]]=1-d[a,b]
    miss=int(np.isnan(S).sum()-n)
    I=np.array([ix[k[0]] for k in K]);J=np.array([ix[k[1]] for k in K]); ry=rankdata([C[k] for k in K]); f=lambda M:np.corrcoef(rankdata(M[I,J]),ry)[0,1]
    o=f(S); g=np.random.default_rng(7); N=np.array([f(S[np.ix_(p,p)]) for p in (g.permutation(n) for _ in range(10000))]); rx=rankdata(S[I,J])
    Q=np.array([np.corrcoef(rx[g.permutation(len(rx))],ry)[0,1] for _ in range(10000)])
    return lab,st,res,n,len(K),miss,round(o,4),(1+(N>=o-1e-12).sum())/10001,(1+(abs(N)>=abs(o)-1e-12).sum())/10001,(1+(Q>=o-1e-12).sum())/10001,(1+(abs(Q)>=abs(o)-1e-12).sum())/10001,np.round(np.percentile(N,[2.5,97.5]),2).tolist()
V=[("all_arms",*sys.argv[1:3])]+[("without_"+x,*sys.argv[1:3]) for x in sys.argv[3:]] if len(sys.argv)>1 else [(a,b+"/mouse.dist_matrix.tsv",c) for a,b,c in [("nomask","gate","contact_nomask"),("sat025","gate","contact_sat025_origphr"),("sat050","gate","contact_sat_origphr"),("sat090","gate","contact_sat090_origphr"),("both025","masked_v3","contact_sat025_maskedphr_v3"),("both050","masked_v3","contact_sat050_maskedphr_v3"),("both090","masked_v3","contact_sat090_maskedphr_v3")]]
ST=("leptotene","zygotene","pachytene","diplotene")
if len(sys.argv)>1: ST=sorted({f.split("_phr_")[0][6:] for f in os.listdir(sys.argv[2]) if f.endswith("bp_seqlevel.tsv")},key=lambda s:(ST.index(s) if s in ST else 9,s))
print("variant stage res arms pairs missing_sim rho p1_arms p2_arms p1_pairs p2_pairs null95_arms")
with Pool(24) as P:
    for r in P.imap(run,[(*v,s,q) for v in V for s in ST for q in(20000,50000)]): print(*r,flush=True)
