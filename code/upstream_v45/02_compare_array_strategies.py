#!/usr/bin/env python3
"""Optional ROS satellite-array candidate fan-out: compare, DO NOT replace 02.

Three strategies at identical chromosome interval grain:
  S_scan:      baseline 02 periodicity scan (imported exactly as-is).
  S_trf_union: windows with high union coverage of satellite-class TRF calls.
  S_trf_cluster: directly cluster satellite TRF intervals within a gap tolerance.
Outputs strategy-owned candidate IDs, overlap relations to S_scan, and an
UNMATCHED inventory. Match is not identity; never auto-merge arrays or assign
biological array IDs to new candidates without separate resolution.
"""
import argparse
import bisect
import collections
import csv
import os


# COMPARISON RECOMMENDATION [V3]: use genomic overlap, not
# COMPARISON RECOMMENDATION [V3]: compute UNION base coverage;
def overlap_bp(a,b):
    # COMPARISON RECOMMENDATION [IMPLEMENTED_V3]: use genomic overlap, not
    # equal repeat period or shared TRF source to claim same array.
    if a['chrom']!=b['chrom']: return 0
    return max(0,min(a['end'],b['end'])-max(a['start'],b['start']))


# COMPARISON RECOMMENDATION [V3]: compute UNION base coverage;
def covered_union(ivals,start,end):
    # COMPARISON RECOMMENDATION [IMPLEMENTED_V3]: compute UNION base coverage;
    # naive sum of overlapping TRF hits can exceed 100% repeat density.
    segments=sorted((max(start,s),min(end,e)) for s,e in ivals if e>start and s<end)
    last_end=start
    covered=0
    for s,e in segments:
        if e>last_end:
            covered+=e-max(s,last_end)
            last_end=e
    return covered


# COMPARISON RECOMMENDATION [V3]: TRF satellite-class is based
def load_trf(path):
    # COMPARISON RECOMMENDATION [IMPLEMENTED_V3]: TRF satellite-class is based
    # on period threshold, not validated family or centromeric designation.
    by=collections.defaultdict(list)
    with open(path) as f:
        for r in csv.DictReader(f,delimiter='\t'):
            if r.get('repeat_class')!='satellite':continue
            s,e=int(r['start_0based']),int(r['end'])
            if e>s:by[r['chrom']].append((s,e,r['repeat_id'],int(r['period_bp'])))
    for chrom in by:by[chrom].sort()
    return by


# COMPARISON RECOMMENDATION [V3]: density is genuinely a
def windows_from_trf(chrom,rs,win=10000,step=5000,min_density=.35,merge_gap=0):
    # COMPARISON RECOMMENDATION [IMPLEMENTED_V3]: density is genuinely a
    # competing discovery strategy; compare against sequence lag periodicity.
    # Restrict evaluation to window positions overlapping input TRF calls.
    if not rs:return []
    starts=set()
    for st,en,_,_ in rs:
        lo=max(0,((st-win+1)//step)*step)
        hi=((en-1)//step)*step
        starts.update(range(lo,hi+1,step))
    # Sweep through sorted intervals, considering only intersecting calls.
    intervals=[(s,e) for s,e,_,_ in rs]
    end_at_start=[]
    j=0
    positives=[]
    for st in sorted(starts):
        en=st+win
        while j<len(intervals) and intervals[j][1]<=st:j+=1
        k=j
        current=[]
        while k<len(intervals) and intervals[k][0]<en:
            s,e=intervals[k]
            if e>st:current.append((s,e))
            k+=1
        density=covered_union(current,st,en)/win
        if density>=min_density:
            positives.append((st,en,density))
    chunks=[]
    for st,en,dens in positives:
        if chunks and st-chunks[-1]['end']<=merge_gap:
            c=chunks[-1];c['end']=max(c['end'],en);c['densities'].append(dens)
        else:chunks.append(dict(chrom=chrom,start=st,end=en,densities=[dens]))
    return [dict(chrom=c['chrom'],start=c['start'],end=c['end'],
                 score=sum(c['densities'])/len(c['densities']),n_windows=len(c['densities'])) for c in chunks]


# COMPARISON RECOMMENDATION [V3]: TRF interval clustering may
def clusters_from_trf(chrom,rs,gap=20000,min_length=3000):
    # COMPARISON RECOMMENDATION [IMPLEMENTED_V3]: TRF interval clustering may
    # over-merge distinct tandem domains; carry cluster provenance for arbitration.
    chunks=[]
    for s,e,rid,per in rs:
        if chunks and s-chunks[-1]['end']<=gap:
            c=chunks[-1];c['end']=max(e,c['end']);c['ids'].append(rid);c['periods'].append(per)
        else:chunks.append(dict(chrom=chrom,start=s,end=e,ids=[rid],periods=[per]))
    return [dict(chrom=c['chrom'],start=c['start'],end=c['end'],
                 score=len(c['ids']),n_windows=len(c['ids']))
            for c in chunks if c['end']-c['start']>=min_length]


# v4.5.1 alternate S-A05/S-A08 (SRC-06, SRC-09): period-aware nearest-neighbour
# chain. Same gap rule as clusters_from_trf, but a call joins the current chunk
# only if its period is within log2_tol of the chunk's running period mode;
# otherwise a new chunk starts even if it is physically adjacent. This is the
# "two nearby arrays may be distinct" challenge to the 20 kb merge.
def period_chain_from_trf(chrom,rs,gap=20000,log2_tol=0.15,min_length=3000):
    import math
    chunks=[]
    for s,e,rid,per in rs:
        if chunks and s-chunks[-1]['end']<=gap:
            c=chunks[-1]
            mode=collections.Counter(c['periods']).most_common(1)[0][0]
            if abs(math.log2(per/mode))<=log2_tol:
                c['end']=max(e,c['end']);c['ids'].append(rid);c['periods'].append(per);continue
        chunks.append(dict(chrom=chrom,start=s,end=e,ids=[rid],periods=[per]))
    out=[]
    for c in chunks:
        if c['end']-c['start']<min_length:continue
        mode=collections.Counter(c['periods']).most_common(1)[0][0]
        out.append(dict(chrom=c['chrom'],start=c['start'],end=c['end'],
                        score=mode,n_windows=len(c['ids'])))
    return out


# v4.5.1 alternate S-A06 (REF-DBSCAN96): density clustering of satellite TRF
# calls in (genomic position, log2 period). eps=1 after scaling position by
# eps_bp and log2(period) by log2_scale, so two calls are neighbours when they
# are within eps_bp AND their periods differ by < ~log2_scale. Noise (-1)
# calls are retained as singletons >= min_length so nothing is dropped.
def dbscan_from_trf(chrom,rs,eps_bp=10000,log2_scale=0.2,min_samples=3,min_length=3000):
    import math
    try:
        from sklearn.cluster import DBSCAN
        import numpy as np
    except ImportError:
        return None
    if not rs:return []
    X=np.array([[(s+e)/2.0/eps_bp, math.log2(per)/log2_scale] for s,e,_,per in rs])
    lab=DBSCAN(eps=1.0,min_samples=min_samples).fit_predict(X)
    groups=collections.defaultdict(list)
    for (s,e,rid,per),l in zip(rs,lab):
        groups[(l if l>=0 else f'noise_{rid}')].append((s,e,rid,per))
    out=[]
    for key,members in groups.items():
        st=min(m[0] for m in members);en=max(m[1] for m in members)
        if en-st<min_length:continue
        mode=collections.Counter(m[3] for m in members).most_common(1)[0][0]
        out.append(dict(chrom=chrom,start=st,end=en,score=mode,n_windows=len(members),
                        _noise=isinstance(key,str)))
    out.sort(key=lambda d:d['start'])
    return out


# v4.5.1 alternate S-A07 (REF-HDBSCAN17): density clusters with variable
# spacing; same feature space as dbscan_from_trf, scikit-learn >= 1.3 HDBSCAN.
def hdbscan_from_trf(chrom,rs,eps_bp=10000,log2_scale=0.2,min_cluster_size=3,min_length=3000):
    import math
    try:
        from sklearn.cluster import HDBSCAN
        import numpy as np
    except ImportError:
        return None
    if len(rs)<min_cluster_size:return []
    X=np.array([[(s+e)/2.0/eps_bp, math.log2(per)/log2_scale] for s,e,_,per in rs])
    lab=HDBSCAN(min_cluster_size=min_cluster_size).fit_predict(X)
    groups=collections.defaultdict(list)
    for (s,e,rid,per),l in zip(rs,lab):
        groups[(l if l>=0 else f'noise_{rid}')].append((s,e,rid,per))
    out=[]
    for key,members in groups.items():
        st=min(m[0] for m in members);en=max(m[1] for m in members)
        if en-st<min_length:continue
        mode=collections.Counter(m[3] for m in members).most_common(1)[0][0]
        out.append(dict(chrom=chrom,start=st,end=en,score=mode,n_windows=len(members)))
    out.sort(key=lambda d:d['start'])
    return out


# COMPARISON RECOMMENDATION [V3]: one-to-many overlap must be
def compare(scan,other):
    # COMPARISON RECOMMENDATION [IMPLEMENTED_V3]: one-to-many overlap must be
    # visible; split and merge hypotheses require subsequent scientific audit.
    by=collections.defaultdict(list)
    for r in scan:by[r['chrom']].append(r)
    comparison=[]
    for a in other:
        hits=[]
        for b in by[a['chrom']]:
            ov=overlap_bp(a,b)
            if ov:
                hits.append((ov,b))
        if not hits:
            comparison.append(dict(candidate_id=a['candidate_id'],matched_scan_array_id='NA',
                 overlap_bp=0,reciprocal_candidate=0,reciprocal_scan=0,relationship='UNMATCHED'))
        else:
            for ov,b in hits:
                ra=ov/(a['end']-a['start']); rb=ov/(b['end']-b['start'])
                relationship=('RECIPROCAL_GT50' if ra>=.5 and rb>=.5 else
                              'OVERLAP_SPLIT_OR_MERGE_REVIEW')
                comparison.append(dict(candidate_id=a['candidate_id'],matched_scan_array_id=b['candidate_id'],
                          overlap_bp=ov,reciprocal_candidate=round(ra,4),reciprocal_scan=round(rb,4),
                          relationship=relationship))
    return comparison


# COMPARISON RECOMMENDATION [V3]: compare to strategy alternatives while preserving input/output grain and call provenance
def generate(trf_path,arrays_path,outdir,window=10000,step=5000,density=.35,cluster_gap=20000):
    os.makedirs(outdir,exist_ok=True)
    trf=load_trf(trf_path)
    scan=[]
    with open(arrays_path) as f:
        for r in csv.DictReader(f,delimiter='\t'):
            scan.append(dict(candidate_id=r['array_id'],chrom=r['chrom'],start=int(r['start_0based']),
                             end=int(r['end']),score=r.get('lag_identity_max',''),n_windows=r.get('n_windows','')))
    allrows=[]
    strategies=[('S_scan',scan),
                ('S_trf_union',[v for chrom,rs in sorted(trf.items()) for v in windows_from_trf(chrom,rs,window,step,density)]),
                ('S_trf_cluster',[v for chrom,rs in sorted(trf.items()) for v in clusters_from_trf(chrom,rs,cluster_gap)]),
                ('S_trf_period_chain',[v for chrom,rs in sorted(trf.items()) for v in period_chain_from_trf(chrom,rs,cluster_gap)])]
    db=[]
    for chrom,rs in sorted(trf.items()):
        got=dbscan_from_trf(chrom,rs)
        if got is None:
            db=None;break
        db.extend(got)
    if db is None:
        print('    S_trf_dbscan skipped: scikit-learn not importable')
    else:
        strategies.append(('S_trf_dbscan',db))
    hdb=[]
    for chrom,rs in sorted(trf.items()):
        got=hdbscan_from_trf(chrom,rs)
        if got is None:
            hdb=None;break
        hdb.extend(got)
    if hdb is None:
        print('    S_trf_hdbscan skipped: sklearn.cluster.HDBSCAN not available')
    else:
        strategies.append(('S_trf_hdbscan',hdb))
    for strat,source in strategies:
        for i,r in enumerate(source,1):
            allrows.append(dict(strategy_id=strat,candidate_id=r.get('candidate_id',f'{strat}_C{i:07d}'),
                                chrom=r['chrom'],start_0based=r['start'],end=r['end'],
                                interval_bp=r['end']-r['start'],strategy_score=r['score'],
                                contributing_windows_or_calls=r['n_windows'],
                                identity_status=('CANONICAL_ARRAY_IN_BASELINE' if strat=='S_scan' else 'UNRESOLVED_CANDIDATE')))
    with open(os.path.join(outdir,'02_fanout_candidates.tsv'),'w',newline='') as f:
        fields=list(allrows[0]) if allrows else []
        if fields:
            w=csv.DictWriter(f,fieldnames=fields,delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(allrows)
    views=[dict(candidate_id=r['candidate_id'],chrom=r['chrom'],start=r['start_0based'],end=r['end']) for r in allrows if r['strategy_id']!='S_scan']
    compared=compare(scan,views)
    with open(os.path.join(outdir,'02_fanout_vs_baseline.tsv'),'w',newline='') as f:
        fields=['candidate_id','matched_scan_array_id','overlap_bp','reciprocal_candidate','reciprocal_scan','relationship']
        w=csv.DictWriter(f,fieldnames=fields,delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(compared)
    return collections.Counter(r['strategy_id'] for r in allrows),len([r for r in compared if r['relationship']=='UNMATCHED'])


# COMPARISON RECOMMENDATION [V3]: compare to strategy alternatives while preserving input/output grain and call provenance
def main():
    p=argparse.ArgumentParser()
    p.add_argument('--trf',required=True);p.add_argument('--arrays',required=True);p.add_argument('--out',required=True)
    p.add_argument('--window',type=int,default=10000);p.add_argument('--step',type=int,default=5000)
    p.add_argument('--min-density',type=float,default=.35)
    p.add_argument('--cluster-gap',type=int,default=20000)
    a=p.parse_args()
    counts,n=generate(a.trf,a.arrays,a.out,a.window,a.step,a.min_density,a.cluster_gap)
    print('discovery strategy counts:',dict(counts),'unmatched alternate candidates:',n)

if __name__=='__main__':main()
