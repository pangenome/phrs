#!/usr/bin/env python3
"""Tip-to-interior contrast of the paralogous/allelic ratio, real data against the simulated nulls (100 seeds per scenario).
Per-base divergence, pooled over arms (rows arm == ALL, sat_class any). Real data: records at the same distance (offset < 2 kb).
contrast(zone) = ratio in the zone / ratio in the interior (48-50, 98-100 and 198-200 kb pooled)."""
import csv,glob,os,statistics as st,sys
TIP={'0-2':['0-2'],'0-6':['0-2','2-4','4-6'],'6-10':['6-8','8-10'],'0-10':['0-2','2-4','4-6','6-8','8-10'],'10-30':['%d-%d'%(i,i+2) for i in range(10,30,2)]}
INT=['48-50','98-100','198-200']
def load(p,same):
    D={}
    for r in csv.DictReader(open(p),delimiter='\t'):
        if r['arm']!='ALL' or r['sat_class']!='any': continue
        if same: m=sum(int(r[k]) for k in ('match_off_lt50','match_off_50_499','match_off_500_1999')); x=sum(int(r[k]) for k in ('mismatch_off_lt50','mismatch_off_50_499','mismatch_off_500_1999'))
        else: m,x=int(r['match']),int(r['mismatch'])
        D[(r['class'],r['bin_kb'])]=(m,x)
    return D
def div(D,c,bins): m=sum(D[(c,b)][0] for b in bins); x=sum(D[(c,b)][1] for b in bins); return x/(m+x)
def stats(D): 
    o={'int_ratio':div(D,'paralog',INT)/div(D,'allelic',INT)}
    for z,b in TIP.items(): o[z]=div(D,'paralog',b)/div(D,'allelic',b)/o['int_ratio']; o['ratio_'+z]=div(D,'paralog',b)/div(D,'allelic',b); o['allelic_'+z]=div(D,'allelic',b)/div(D,'allelic',INT); o['paralog_'+z]=div(D,'paralog',b)/div(D,'paralog',INT)
    return o
real=stats(load(sys.argv[1],True)); print('REAL interior ratio %.2f'%real['int_ratio'],' '.join('%s: ratio %.2f contrast %.3f'%(z,real['ratio_'+z],real[z]) for z in TIP))
print('REAL divergence relative to the interior: '+' '.join('%s allelic x%.2f paralog x%.2f'%(z,real['allelic_'+z],real['paralog_'+z]) for z in TIP))
for sc in ('uniform','tipmu','tipexchange'):
    S=[stats(load(p,False)) for p in sorted(glob.glob('%s/%s.seed*/divergence_by_distance.tsv'%(sys.argv[2],sc)))]
    print(sc,'n',len(S),'interior ratio median %.2f [%.2f-%.2f]'%(st.median(s['int_ratio'] for s in S),min(s['int_ratio'] for s in S),max(s['int_ratio'] for s in S)))
    for z in TIP:
        v=sorted(s[z] for s in S); n=len(v); le=sum(x<=real[z] for x in v)
        print('   %-6s contrast median %.3f, 2.5%% %.3f, 97.5%% %.3f, min %.3f, max %.3f | replicates with contrast <= real (%.3f): %d of %d, p = %.4f | allelic x%.2f paralog x%.2f (medians)'%(z,st.median(v),v[int(.025*(n-1))],v[int(.975*(n-1))],v[0],v[-1],real[z],le,n,(le+1)/(n+1),st.median(s['allelic_'+z] for s in S),st.median(s['paralog_'+z] for s in S)))
