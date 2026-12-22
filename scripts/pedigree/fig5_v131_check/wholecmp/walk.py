import re, collections
W=2000; CG=re.compile(r"(\d+)([=XID])")
def walk(x):
    ops=CG.findall(next(y[5:] for y in x if y.startswith("cg:Z:"))); s,e=int(x[2]),int(x[3]); fw=x[4]=="+"; pos=s if fw else e; d=collections.defaultdict(lambda:[0,0])
    for n,o in ops:
        n=int(n)
        if o=="D": d[(min(pos,e-1) if fw else max(pos-1,s))//W][1]+=n; continue
        while n:
            if fw: b=pos//W; k=min(n,(b+1)*W-pos); pos+=k
            else: b=(pos-1)//W; k=min(n,pos-b*W); pos-=k
            d[b][0]+=k; d[b][1]+=k*(o!="="); n-=k
    return d
