#!/usr/bin/env python3
"""tei_flanks.py (2026-11-22): 200-bp flank (motif)n content (max of the two flanks, perfect 1-6 bp tract share) of all RM hits of Gar TE_00000306 and
Mac TE_00000235 vs NEG- = same-size windows 5-50 kb away (seed 5). Prints medians and share >= 0.5. usage: python -E -P tei_flanks.py"""
import sys,gzip,random,statistics as st
sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
from tei_common import *
W=OUT+'/work/'
rng=random.Random(5)
for G,f in (('Gar','TE_00000306'),('Mac','TE_00000235')):
    r=[l.rstrip('\n').split('\t') for l in gzip.open(W+f'tei_hits_{G}_{f}_2026-11-22.tsv.gz','rt')]; h=r[0]; r=[dict(zip(h,x)) for x in r[1:]]
    fa=Fa(f'{FUNC}/fClaHyb_{G}/fClaHyb_{G}_genome/fClaHyb_{G}_LG.fa')
    fl=[];neg=[]
    for x in sorted(r,key=lambda x:(x['chrom'],int(x['start0']))):
        c,a,b=x['chrom'],int(x['start0']),int(x['end'])
        fl.append(max(prim_share(fa.get(c,a-200,a)),prim_share(fa.get(c,b,b+200))))
        o=rng.randint(5000,50000)*rng.choice((-1,1))
        neg.append(max(prim_share(fa.get(c,a+o-200,a+o)),prim_share(fa.get(c,a+o+(b-a),a+o+(b-a)+200))))
    print(G,f,'flank max prim share median',round(st.median(fl),3),'share>=0.5',round(sum(v>=0.5 for v in fl)/len(fl),3),'NEG- offset 5-50kb median',round(st.median(neg),3),'share>=0.5',round(sum(v>=0.5 for v in neg)/len(neg),3))
