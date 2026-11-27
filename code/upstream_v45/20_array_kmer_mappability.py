#!/usr/bin/env python3
"""V4 two-phase exact ARRAY mappability/abundance with Jellyfish reference counts.

PREPARE: generate canonical array k-mers slid by ONE bp at k=24,36,50,100.
SCORE: compare per-array counts with genome-wide canonical k-mer counts.

Array-specific means: all occurrences of this k-mer in the EXACT SAME
assembly occur in the selected array. This is not globally single-copy,
read-supported or unique across Gar and Mac. No reference counts => UNKNOWN.
Run one selected array at a time until resource demand has been assessed.
"""
import argparse
import collections
import csv
import hashlib
import os
from v4_array_utils import IndexedFASTA,read_arrays,tsv_writer,open_text,strand_rc


def canon(kmer):return min(kmer,strand_rc(kmer))


# COMPARISON RECOMMENDATION [V4]: Sliding step 1 and invalid-N denominator must be tested against independent counter.
def window_kmers(seq,k):
    seq=seq.upper()
    for i in range(max(0,len(seq)-k+1)):
        raw=seq[i:i+k]
        if set(raw)<=set('ACGT'):
            yield i,canon(raw)


def prefix(out,aid,k):
    safe=aid.replace('/','_').replace('\\','_')
    return os.path.join(out,f'20_{safe}_k{k}')


# COMPARISON RECOMMENDATION [V4]: Compare memory/disk costs of Jellyfish, meryl or KMC and keep one selected array per pilot.
def prepare(genome, arrays, aid, ks, out, max_unique=1000000):
    reg=read_arrays(arrays)
    if aid not in reg:raise ValueError('unknown array_id')
    r=reg[aid];st,en=int(r['start_0based']),int(r['end']);chrom=r['chrom']
    os.makedirs(out,exist_ok=True);f=IndexedFASTA(genome)
    try: seq=f.fetch(chrom,st,en)
    finally:f.close()
    for k in ks:
        ctr=collections.Counter(kmer for _,kmer in window_kmers(seq,k))
        if len(ctr)>max_unique:
            raise RuntimeError(f'{aid}, k={k}: {len(ctr)} distinct kmers > {max_unique}; split candidate intervals or increase --max-unique intentionally')
        base=prefix(out,aid,k)
        h,w=tsv_writer(base+'.local.tsv.gz',['kmer','array_local_count'])
        with open(base+'.queries.fa','w') as q:
            for i,(kmer,count) in enumerate(sorted(ctr.items()),1):
                w.writerow(dict(kmer=kmer,array_local_count=count))
                q.write(f'>q{i}\n{kmer}\n')
        h.close()
        with open(base+'.manifest.tsv','w') as m:
            m.write('array_id\tchrom\tstart_0based\tend_0based\tk\tn_valid_windows\tn_unique_kmers\tgenome_reference\tgenome_size_scope\n')
            m.write(f'{aid}\t{chrom}\t{st}\t{en}\t{k}\t{sum(ctr.values())}\t{len(ctr)}\t{os.path.abspath(genome)}\tSINGLE_ASSEMBLY\n')
        print(f'{aid}: k={k}: {sum(ctr.values())} valid windows, {len(ctr)} unique canonical k-mers')


def read_query_counts(path):
    counts={}
    with open_text(path) as h:
        for no,line in enumerate(h,1):
            if not line.strip():continue
            parts=line.strip().split()
            if len(parts)!=2:raise ValueError(f'invalid jellyfish query output row {no} in {path}')
            kmer,n=parts[0].upper(),int(parts[1])
            if kmer in counts and counts[kmer]!=n:raise ValueError('contradictory reference kmer count')
            counts[kmer]=n
    return counts


# COMPARISON RECOMMENDATION [V4]: Score only against genome-matched canonical reference counts; read-based unique depth is different.
def score(out,aid,k,query_counts,strict_missing=True):
    base=prefix(out,aid,k)
    counts=read_query_counts(query_counts)
    local={}
    with open_text(base+'.local.tsv.gz') as h:
        for r in csv.DictReader(h,delimiter='\t'):
            key=r['kmer'];local[key]=int(r['array_local_count'])
    if strict_missing and any(key not in counts for key in local):
        raise ValueError('Some k-mers absent from reference query output; cannot assume missing means zero')
    valid=sum(local.values());specific=0;singleton=0;shared=0;unknown=0;incompatible=0
    ht,wt=tsv_writer(base+'.scored.tsv.gz',
        ['array_id','k','kmer','array_local_count','genome_total_count','outside_array_count',
         'classification','status'])
    try:
        for mer,n in sorted(local.items()):
            total=counts.get(mer)
            if total is None:
                cls='UNKNOWN_NO_REFERENCE_COUNT';unknown+=n;outcount='NA';state='UNRESOLVED'
            elif total<n:
                cls='INVALID_REFERENCE_COUNT';incompatible+=n;outcount=total-n;state='REFERENCE_MISMATCH'
            elif total==n:
                cls='ARRAY_SPECIFIC_EXACT';specific+=n;outcount=0;state='ASSEMBLY_ONLY'
                if total==1:singleton+=n
            else:
                cls='SHARED_OUTSIDE_ARRAY';shared+=n;outcount=total-n;state='ASSEMBLY_ONLY'
            wt.writerow(dict(array_id=aid,k=k,kmer=mer,array_local_count=n,
                            genome_total_count=total if total is not None else 'NA',
                            outside_array_count=outcount,classification=cls,status=state))
    finally:ht.close()
    hs,ws=tsv_writer(base+'.summary.tsv',
        ['array_id','k','n_valid_windows','n_distinct_kmers',
         'n_array_specific_windows','fraction_array_specific_windows',
         'n_single_copy_windows','fraction_single_copy_windows',
         'n_shared_windows','n_unknown_windows','n_reference_incompatible_windows',
         'reference_scope','status'])
    ws.writerow(dict(array_id=aid,k=k,n_valid_windows=valid,n_distinct_kmers=len(local),
        n_array_specific_windows=specific,
        fraction_array_specific_windows=round(specific/valid,7) if valid else 'NA',
        n_single_copy_windows=singleton,
        fraction_single_copy_windows=round(singleton/valid,7) if valid else 'NA',
        n_shared_windows=shared,n_unknown_windows=unknown,
        n_reference_incompatible_windows=incompatible,
        reference_scope='EXACT_SINGLE_ASSEMBLY',
        status='UNVERIFIED_REFERENCE' if unknown or incompatible else 'ASSEMBLY_ONLY'))
    hs.close()
    if incompatible:
        raise ValueError(f'{incompatible} local windows show genome count < array count; check reference FASTA/index or canonicalization')
    print(f'{aid} k={k} array-specific={specific}/{valid}, single-copy={singleton}/{valid}; not read-validated')



# COMPARISON RECOMMENDATION [V4]: Use nonoverlapping basewise bedGraph rates rather than overlapping k-mer intervals as bedGraph.
def make_spatial_track(out,aid,k,arrays,genome,emit_window_bed=False):
    """Nonoverlapping bedGraph of basewise fraction of covering k-windows that
    are exact array-specific among *known valid reference-count windows*.
    UNKNOWN windows are tracked via a second missingness bedGraph.
    """
    base=prefix(out,aid,k)
    reg=read_arrays(arrays)
    if aid not in reg:raise ValueError('unknown array_id')
    r=reg[aid];chrom=r['chrom'];st,en=int(r['start_0based']),int(r['end'])
    f=IndexedFASTA(genome)
    try:seq=f.fetch(chrom,st,en)
    finally:f.close()
    scores={}
    with open_text(base+'.scored.tsv.gz') as h:
        for row in csv.DictReader(h,delimiter='\t'):
            scores[row['kmer']]=row['classification']
    n=len(seq)
    spec=[0]*(n+1); known=[0]*(n+1); missing=[0]*(n+1)
    bed=(open_text(base+'.positions.bed.gz','wt') if emit_window_bed else None)
    try:
        for i,mer in window_kmers(seq,k):
            cls=scores.get(mer,'UNKNOWN_NO_REFERENCE_COUNT')
            if cls in ('ARRAY_SPECIFIC_EXACT','SHARED_OUTSIDE_ARRAY'):
                known[i]+=1;known[i+k]-=1
                if cls=='ARRAY_SPECIFIC_EXACT':spec[i]+=1;spec[i+k]-=1
            else:
                missing[i]+=1;missing[i+k]-=1
            if bed is not None:
                bed.write(f'{chrom}\t{st+i}\t{st+i+k}\t{aid}|k{k}|{cls}\t0\t.\n')
    finally:
        if bed:bed.close()
    def flush_track(path,arr_num,arr_denom):
        h=open(path,'w');a=b=0;prev=None;runstart=0
        for i in range(n+1):
            if i<n:
                a+=arr_num[i];b+=arr_denom[i]
                value=round(a/b,5) if b>0 else None
            else:value=None
            if i==0:prev=value;runstart=0;continue
            if value!=prev:
                if prev is not None:
                    h.write(f'{chrom}\t{st+runstart}\t{st+i}\t{prev:.5f}\n')
                prev=value;runstart=i
        h.close()
    flush_track(base+'.fraction_array_specific.bedGraph',spec,known)
    flush_track(base+'.missing_count_fraction.bedGraph',missing,
                [k+m for k,m in zip(known,missing)])
    return n


def main():
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest='cmd',required=True)
    prep=sub.add_parser('prepare')
    prep.add_argument('--genome',required=True);prep.add_argument('--arrays',required=True)
    prep.add_argument('--array-id',required=True);prep.add_argument('--k',default='24,36,50,100')
    prep.add_argument('--max-unique',type=int,default=1000000);prep.add_argument('--out',required=True)
    scr=sub.add_parser('score')
    scr.add_argument('--array-id',required=True);scr.add_argument('--k',type=int,required=True)
    scr.add_argument('--query-counts',required=True);scr.add_argument('--out',required=True)
    scr.add_argument('--allow-missing',action='store_true')
    tr=sub.add_parser('track')
    tr.add_argument('--array-id',required=True);tr.add_argument('--k',type=int,required=True)
    tr.add_argument('--genome',required=True);tr.add_argument('--arrays',required=True)
    tr.add_argument('--out',required=True);tr.add_argument('--window-bed',action='store_true')
    a=p.parse_args()
    if a.cmd=='prepare':
        ks=sorted(set(int(x) for x in a.k.split(',')))
        if min(ks)<2:raise ValueError('k >= 2')
        prepare(a.genome,a.arrays,a.array_id,ks,a.out,a.max_unique)
    elif a.cmd=='score':score(a.out,a.array_id,a.k,a.query_counts,not a.allow_missing)
    else:print('mapped array length',make_spatial_track(a.out,a.array_id,a.k,a.arrays,a.genome,a.window_bed))

if __name__=='__main__':main()
