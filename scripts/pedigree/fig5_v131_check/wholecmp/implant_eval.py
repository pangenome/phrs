"""Part 2: windows of the direct scan on the child with implants. An implant is found when the rule (>= 5 windows of 2 kb in a row, <= 1 difference to another chromosome, >= 3 to the own one or no own copy) gives a run that overlaps it. usage: implant_eval.py TRUTH WINDOWS LENGTH"""
import csv,sys,collections
T=list(csv.DictReader(open(sys.argv[1]),delimiter="\t")); L=int(sys.argv[3]); ok=collections.defaultdict(list); allw=collections.defaultdict(set)
for r in csv.DictReader(open(sys.argv[2]),delimiter="\t"):
    c=r["query"].split("#")[-1]; s,o=r["same_differences"],r["other_differences"]; allw[c].add(int(r["start"]))
    if o!="NA" and int(o)<=1 and (s=="NA" or int(s)>=3): ok[c].append(int(r["start"]))
runs=[]
for c,w in ok.items():
    w.sort(); a=p=w[0]
    for x in w[1:]+[None]:
        if x is None or x-p>2000:
            if p+2000-a>=10000: runs.append((c,a,p+2000))
            a=x
        p=x
hit=[any(c==t["chrom"] and s<int(t["end"]) and e>int(t["start"]) for c,s,e in runs) for t in T]; fp=[r for r in runs if not any(r[0]==t["chrom"] and r[1]<int(t["end"]) and r[2]>int(t["start"]) for t in T)]
d=[int(t["differences_replaced"])/(int(t["end"])-int(t["start"]))*2000 for t in T]
print("RESULT length",L,"implants",len(T),"found",sum(hit),f"{100*sum(hit)/max(1,len(T)):.1f}%","runs elsewhere",fp)
for lo,hi in((0,3),(3,10),(10,1e9)): k=[h for h,x in zip(hit,d) if lo<=x<hi]; print("   replaced differences per 2 kb",lo,"-",hi,":",sum(k),"of",len(k))
