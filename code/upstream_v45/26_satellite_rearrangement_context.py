#!/usr/bin/env python3
"""Join version-scoped satellite array intervals to rearrangement event intervals.

Input: array TSV (Step02 array_id, chrom, start_0based, end) or BED3+
       event TSV (event_id, chrom, start_0based, end_0based_exclusive,
          event_type, event_geometry=[span|breakpoint_window]); or BED6+
Output: one row per array x event location that overlaps or falls within the
        requested distance. Coordinates are 0-based half-open.

A breakpoint_window is a *local* uncertainty interval, not a second chromosome
of a translocation. Translocations with two breakends should have two input rows
with the same event_id and different event_locus_id values. Pairing must be
resolved upstream; this script never manufactures a partner or event causality.
This is a provisional annotation/screening tool, not an SV caller.
"""
from __future__ import annotations
import argparse
import bisect
import csv
import os
import heapq
from collections import defaultdict

OUTPUT_COLUMNS = [
    'assembly_id','assembly_version','array_id','array_chrom','array_start_0based',
    'array_end_0based_exclusive','array_family_label_unverified',
    'event_id','event_locus_id','event_type','event_geometry','event_source',
    'event_evidence_status','event_chrom','event_start_0based',
    'event_end_0based_exclusive','overlap_bp','distance_to_event_interval_bp',
    'distance_to_nearest_breakpoint_bp','overlaps_breakpoint_window',
    'crosses_event_endpoint','relationship','priority_for_fish_review',
    'fish_specificity_status','polymorphism_status',
    'mapping_status','association_interpretation','source_array_file','source_event_file'
]

def field(row, *names, default=None):
    for n in names:
        val=row.get(n)
        if val is not None and str(val).strip()!='': return val
    return default

def read_intervals(path, kind):
    with open(path, encoding='utf8', newline='') as h:
        head=h.readline(); h.seek(0)
        if not head.strip(): return []
        if kind=='arrays' and not ('array_id' in head and '\t' in head):
            rows=[]
            for line in h:
                if line.startswith(('#','track','browser')) or not line.strip(): continue
                x=line.rstrip('\n').split('\t')
                if len(x)<3: raise ValueError('arrays BED requires >=3 columns')
                if len(x)<4: raise ValueError('arrays BED requires name in column 4 as stable array_id')
                rows.append({'chrom':x[0], 'start_0based':x[1], 'end_0based_exclusive':x[2], 'array_id':x[3]})
            return rows
        if kind=='events' and not ('event_id' in head and '\t' in head):
            raise ValueError('Rearrangement input must be headered TSV; see event schema')
        return list(csv.DictReader(h, delimiter='\t'))

def normalize(rows, kind, assembly_id, assembly_version):
    result=[]
    for i,r in enumerate(rows,1):
        chrom=field(r,'chrom','chromosome_id','chr')
        start=field(r,'start_0based','start','event_start_0based')
        end=field(r,'end_0based_exclusive','end','event_end_0based_exclusive')
        if not chrom or start is None or end is None:
            raise ValueError(f'{kind} line {i}: missing chrom/start/end')
        s,e=int(start),int(end)
        if s<0 or e<=s: raise ValueError(f'{kind} line {i}: invalid 0-based half-open interval {s}-{e}')
        source_assembly=field(r,'assembly_id', default=assembly_id)
        source_version=field(r,'assembly_version', default=assembly_version)
        if source_assembly != assembly_id or source_version != assembly_version:
            raise ValueError(f'{kind} line {i}: coordinate-space mismatch: {source_assembly}/{source_version} vs {assembly_id}/{assembly_version}; liftover is required')
        record={'chrom':chrom,'start':s,'end':e,'assembly_id':source_assembly,'assembly_version':source_version}
        if kind=='arrays':
            aid=field(r,'array_id')
            if not aid: raise ValueError(f'{kind} line {i}: missing array_id')
            record.update(array_id=aid,family=field(r,'family_id','dominant_family','dominant_family_id',default='NOT_EVALUATED'))
        else:
            eid=field(r,'event_id')
            if not eid: raise ValueError(f'{kind} line {i}: missing event_id')
            geometry=field(r,'event_geometry', default='span')
            if geometry not in ('span','breakpoint_window'):
                raise ValueError(f'{kind} line {i}: event_geometry must be span or breakpoint_window')
            record.update(event_id=eid,event_locus_id=field(r,'event_locus_id',default=f'{eid}_locus{i}'),
                          event_type=field(r,'event_type',default='UNRESOLVED'),event_geometry=geometry,
                          event_source=field(r,'event_source',default='UNSPECIFIED'),
                          event_evidence_status=field(r,'event_evidence_status',default='NOT_EVALUATED'),
                          polymorphism_status=field(r,'polymorphism_status',default='NOT_TESTED'))
        result.append(record)
    return result

def gap_bp(as_,ae,bs,be):
    return max(bs-ae,as_-be,0)

def overlap_bp(as_,ae,bs,be):
    return max(0,min(ae,be)-max(as_,bs))

def dist_to_point(s,e,pos):
    return 0 if s<=pos<e else (s-pos-1 if pos<s else pos-e)

def join_arrays(arrays, events, max_distance=100000, breakpoint_near=50000):
    """O((arrays+events)log(events)+candidate overlapping pairs), per chromosome."""
    a_by=defaultdict(list); e_by=defaultdict(list)
    for a in arrays: a_by[a['chrom']].append(a)
    for e in events: e_by[e['chrom']].append(e)
    for chrom in sorted(a_by):
        arrs=sorted(a_by[chrom],key=lambda d:(d['start'],d['end'],d['array_id']))
        evs=sorted(e_by[chrom],key=lambda d:(d['start'],d['end'],d['event_id']))
        active={}; heap=[]; j=0
        for a in arrs:
            hi=a['end']+max_distance
            while j<len(evs) and evs[j]['start']<=hi:
                idx=j; ev=evs[j]; active[idx]=ev
                heapq.heappush(heap,(ev['end'],idx)); j+=1
            lo=a['start']-max_distance
            while heap and heap[0][0]<lo:
                _,idx=heapq.heappop(heap); active.pop(idx,None)
            for ev in active.values():
                d=gap_bp(a['start'],a['end'],ev['start'],ev['end'])
                if d>max_distance: continue
                ov=overlap_bp(a['start'],a['end'],ev['start'],ev['end'])
                if ev['event_geometry']=='breakpoint_window':
                    dbp=d
                    crosses=ov>0
                else:
                    dbp=min(dist_to_point(a['start'],a['end'],ev['start']),
                            dist_to_point(a['start'],a['end'],ev['end']-1))
                    crosses=(a['start']<=ev['start']<a['end'] or a['start']<=ev['end']-1<a['end'])
                near_bp=dbp<=breakpoint_near
                if crosses and ev['event_geometry']=='span': rel='overlaps_event_endpoint'
                elif ev['event_geometry']=='breakpoint_window' and ov: rel='overlaps_breakpoint_window'
                elif ov: rel='inside_or_overlaps_event_span'
                elif near_bp: rel='near_event_breakpoint'
                else: rel='near_event_span_only'
                # No assay-specificity inference from coordinates alone.
                priority=('REVIEW_HIGH' if near_bp and ev['event_evidence_status'] not in ('NOT_EVALUATED','LOW','UNVALIDATED')
                          else 'REVIEW_CANDIDATE' if near_bp else 'CONTEXT_ONLY')
                yield {
                    'assembly_id':a['assembly_id'],'assembly_version':a['assembly_version'],
                    'array_id':a['array_id'],'array_chrom':chrom,'array_start_0based':a['start'],
                    'array_end_0based_exclusive':a['end'],'array_family_label_unverified':a['family'],
                    'event_id':ev['event_id'],'event_locus_id':ev['event_locus_id'],
                    'event_type':ev['event_type'],'event_geometry':ev['event_geometry'],
                    'event_source':ev['event_source'],'event_evidence_status':ev['event_evidence_status'],
                    'event_chrom':chrom,'event_start_0based':ev['start'],'event_end_0based_exclusive':ev['end'],
                    'overlap_bp':ov,'distance_to_event_interval_bp':d,
                    'distance_to_nearest_breakpoint_bp':dbp,'overlaps_breakpoint_window':int(ev['event_geometry']=='breakpoint_window' and ov>0),
                    'crosses_event_endpoint':int(crosses and ev['event_geometry']=='span'),
                    'relationship':rel,'priority_for_fish_review':priority,
                    'fish_specificity_status':'NOT_ASSESSED','polymorphism_status':ev['polymorphism_status'],
                    'mapping_status':'SAME_ASSEMBLY_COORDINATES','association_interpretation':'PROXIMITY_NOT_CAUSALITY',
                    'source_array_file':'', 'source_event_file':''
                }

def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--arrays',required=True, help='Step02 arrays TSV (or BED4 with array_id in col 4)')
    p.add_argument('--events',required=True, help='Headered SV/rearrangement-event intervals TSV; 0-based half-open')
    p.add_argument('--assembly-id',required=True)
    p.add_argument('--assembly-version',required=True)
    p.add_argument('--max-dist-bp',type=int,default=100000)
    p.add_argument('--breakpoint-near-bp',type=int,default=50000)
    p.add_argument('--output',required=True)
    args=p.parse_args(argv)
    if args.max_dist_bp<0 or args.breakpoint_near_bp<0: p.error('distances must be >=0')
    arrays=normalize(read_intervals(args.arrays,'arrays'),'arrays',args.assembly_id,args.assembly_version)
    events=normalize(read_intervals(args.events,'events'),'events',args.assembly_id,args.assembly_version)
    os.makedirs(os.path.dirname(os.path.abspath(args.output)),exist_ok=True)
    rows=0
    with open(args.output+'.partial','w',encoding='utf8',newline='') as h:
        writer=csv.DictWriter(h,fieldnames=OUTPUT_COLUMNS,delimiter='\t',lineterminator='\n');writer.writeheader()
        for r in join_arrays(arrays,events,args.max_dist_bp,args.breakpoint_near_bp):
            r['source_array_file']=os.path.abspath(args.arrays);r['source_event_file']=os.path.abspath(args.events)
            writer.writerow(r);rows+=1
    os.replace(args.output+'.partial',args.output)
    print(f'Wrote {rows} array-event locations; {len(arrays)} arrays; {len(events)} input event loci; {args.output}')

if __name__=='__main__':main()
