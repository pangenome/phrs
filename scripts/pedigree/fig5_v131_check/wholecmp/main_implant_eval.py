"""Planted exchanges found by the scan of the paper. A planted stretch is found when a run (at least 10 kb, mean identity at least 0.95) between the child's chromosome and the chromosome of the donor overlaps it.
usage: main_implant_eval.py TRUTH RUNS PAPER_RUNS LENGTH"""
import csv,sys
rd=lambda p:list(csv.DictReader(open(p),delimiter="\t")); T,R,P=map(rd,sys.argv[1:4]); L=int(sys.argv[4]); ch=lambda n:n.replace("#","_").split("_")[-1]
key=lambda r:(r["query_chrom"],int(r["query_start"]),int(r["query_end"]),r["donor_seq"],int(r["donor_start"]),int(r["donor_end"])); over=lambda r,t:r["query_chrom"]==t["chrom"] and int(r["query_start"])<int(t["end"]) and int(r["query_end"])>int(t["start"])
hit=[[r for r in R if over(r,t)] for t in T]; right=[any(r["target_chrom"]==ch(t["donor"]) for r in h) for h,t in zip(hit,T)]
cov=[sum(min(int(r["query_end"]),int(t["end"]))-max(int(r["query_start"]),int(t["start"])) for r in h if r["target_chrom"]==ch(t["donor"]))/(int(t["end"])-int(t["start"])) for h,t in zip(hit,T)]
away=[r for r in R if not any(over(r,t) for t in T)]; p=set(map(key,P)); c={t["chrom"] for t in T}
print("RESULT length",L,"planted",len(T),"found",sum(right),"with any other chromosome",sum(map(bool,hit)),"covered share of the found ones",round(sorted(x for x,y in zip(cov,right) if y)[sum(right)//2],3) if any(right) else "NA","runs",len(R),"of the paper",len(P),"identical",len(p&set(map(key,R))),"away from the planted stretches",len(away),"of them not in the paper",sum(key(r) not in p for r in away))
d=[int(t["differences_replaced"])/(int(t["end"])-int(t["start"]))*2000 for t in T]
for lo,hi in((0,3),(3,10),(10,1e9)): k=[h for h,x in zip(right,d) if lo<=x<hi]; print("   replaced differences per 2 kb",lo,"-",hi,":",sum(k),"of",len(k))
for r in away:
    if key(r) not in p: print("   new run",r["query_chrom"],r["query_start"],r["query_end"],r["donor_seq"],r["donor_start"],r["donor_end"],r["bp"],r["mean_same_identity"],r["mean_inter_identity"],r["category"])
for r in P:
    if key(r) not in set(map(key,R)): print("   run of the paper not found again",r["query_chrom"],r["query_start"],r["query_end"],r["donor_seq"],r["donor_start"],r["donor_end"],r["bp"],r["category"])
