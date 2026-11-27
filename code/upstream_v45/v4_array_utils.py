#!/usr/bin/env python3
"""Shared V4 source utilities: coordinate-certified, assembly-local and memory bounded.

Does not infer identities from chromosome labels or family names.
Coordinates from source Step 02/03 are 0-based half-open for V4 outputs.
"""
import csv
import gzip
import os
from collections import defaultdict


# COMPARISON RECOMMENDATION [V4]: Compare gz and plain TSV readers with correct newline behavior.
def open_text(path, mode='rt'):
    return gzip.open(path, mode, newline='') if str(path).endswith('.gz') else open(path, mode, newline='')


# COMPARISON RECOMMENDATION [V4]: Audit duplicate IDs and coordinate convention before any downstream joins.
def read_arrays(path):
    with open_text(path) as h:
        rows = list(csv.DictReader(h, delimiter='\t'))
    idx = {}
    for row in rows:
        key = row['array_id']
        if key in idx: raise ValueError(f'duplicate array_id: {key}')
        s,e = int(row['start_0based']), int(row['end'])
        if s<0 or e<=s: raise ValueError(f'invalid array coordinates: {key}')
        idx[key]=row
    return idx


# COMPARISON RECOMMENDATION [V4]: Require source array grouping; never aggregate across array IDs.
def iter_copy_arrays(path, selected=None):
    """Streaming source output, requiring contiguous groups; no global copy load."""
    seen=set(); prior=None; current=[]
    with open_text(path) as h:
        for row in csv.DictReader(h,delimiter='\t'):
            aid=row['array_id']
            if prior is not None and aid != prior:
                if selected is None or prior in selected:
                    yield prior, sorted(current,key=lambda r:(int(r['genomic_start_0based']),int(r['genomic_end'])))
                current=[]
            if aid!=prior:
                if aid in seen: raise ValueError(f'noncontiguous copy group {aid}; sort source by array_id, not monomer class')
                seen.add(aid)
            current.append(row)
            prior=aid
    if prior is not None and (selected is None or prior in selected):
        yield prior, sorted(current,key=lambda r:(int(r['genomic_start_0based']),int(r['genomic_end'])))


# COMPARISON RECOMMENDATION [V4]: Keep stable headers, explicit grains, and atomic outputs on production hardening.
def tsv_writer(path, fields):
    os.makedirs(os.path.dirname(os.path.abspath(path)),exist_ok=True)
    h=open_text(path, 'wt')
    wr=csv.DictWriter(h,fieldnames=fields,delimiter='\t',lineterminator='\n',extrasaction='ignore')
    wr.writeheader()
    return h, wr


# COMPARISON RECOMMENDATION [V4]: Compare output to samtools faidx for wrapped/CRLF FASTAs.
class IndexedFASTA:
    """Small samtools .fai-compatible byte-offset reader; never loads a chromosome.

    Requires matching FASTA and .fai and checks requested intervals.
    Caller is responsible for verifying provenance/hash pairing.
    """
    def __init__(self, fasta):
        self.fasta=str(fasta)
        fai=self.fasta+'.fai'
        if not os.path.exists(fai):
            raise FileNotFoundError(f'FASTA index missing: {fai}; run samtools faidx {self.fasta}')
        self.idx={}
        with open(fai) as h:
            for line in h:
                c,length,offset,bases,width,*_=line.rstrip('\n').split('\t')
                self.idx[c]=(int(length),int(offset),int(bases),int(width))
        self.handle=open(self.fasta,'rb')
    def close(self): self.handle.close()
    def fetch(self,chrom,start,end):
        if chrom not in self.idx: raise KeyError(f'chromosome absent from FASTA: {chrom}')
        length,off,bases,width=self.idx[chrom]
        if not (0<=start<=end<=length):
            raise ValueError(f'out of bounds FASTA extraction {chrom}:{start}-{end} / {length}')
        if start==end:return ''
        byte0=off + (start//bases)*width + (start%bases)
        byte1=off + ((end-1)//bases)*width + ((end-1)%bases) + 1
        self.handle.seek(byte0)
        seq=self.handle.read(byte1-byte0).replace(b'\n',b'').replace(b'\r',b'').decode('ascii').upper()
        if len(seq)!=end-start:
            raise ValueError(f'FASTA/.fai mismatch for {chrom}:{start}-{end}')
        return seq
    def length(self,chrom): return self.idx[chrom][0]


def strand_rc(s):return s.translate(str.maketrans('ACGTN','TGCAN'))[::-1]


# COMPARISON RECOMMENDATION [V4]: Booth O(n) canonical rotation rather than every O(n2) trial.
def min_rotation(s):
    """Booth minimal rotation in O(n); for exact rotation-invariant strings."""
    if not s: return s
    doubled=s+s;n=len(s);i=0;j=1;k=0
    while i<n and j<n and k<n:
        a,b=doubled[i+k],doubled[j+k]
        if a==b:k+=1;continue
        if a>b:i=i+k+1
        else:j=j+k+1
        if i==j:j+=1
        k=0
    start=min(i,j)
    return doubled[start:start+n]


# COMPARISON RECOMMENDATION [V4]: Rotation/RC identity is a separate optional biological criterion.
def canonical_circular(s):
    a=min_rotation(s)
    b=min_rotation(strand_rc(s))
    return a if a<=b else b
