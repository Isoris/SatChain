#!/usr/bin/env python3
"""
03c_concordance.py -- gate G5, agreement between the two decomposers.

G5 asks whether the two methods recover the same STRUCTURE, not whether they place
every boundary on the same base. Two different algorithms on a satellite whose
copies are 20-30% divergent drift by a few bp per boundary; that is not worth
failing an array over. What matters is:

  1. same period          |p_A - p_B| / p_A <= PERIOD_TOL
  2. same copy number     |n_A - n_B| / max <= COUNT_TOL
  3. boundaries line up   fraction of A starts within TOL of a B start >= CONC_MIN,
                          TOL scaled to the period, after allowing one global phase
                          offset (a tandem array cut one rotation over is the same
                          decomposition)

Failing 1 or 2 means the methods disagree about what the repeat unit is: a real
problem. Failing only 3 means the boundaries wobble: reported, downgraded to a pass
with a flag, because the unit and the copy number are still agreed.
"""
import argparse, csv, os, collections
import numpy as np

PERIOD_TOL=0.10; COUNT_TOL=0.15; CONC_MIN=0.75
TOL_FRAC=0.10; TOL_MIN=10; MAX_OFFSET_FRAC=0.6

# COMPARISON RECOMMENDATION [DESIGN_ONLY]: Compare phase-by-shift to copy-to-copy bipartite matching on absolute coordinates; retain unmatched copies and boundary uncertainty.
def best_phase(sa, sb, tol, maxoff):
    best=(0,-1.0)
    step=max(1, maxoff//60)
    for off in range(-maxoff, maxoff+1, step):
        i=np.searchsorted(sb, sa+off); i=np.clip(i,1,len(sb)-1)
        d=np.minimum(np.abs(sa+off-sb[i-1]), np.abs(sa+off-sb[i]))
        c=float((d<=tol).mean())
        if c>best[1]: best=(off,c)
    return best

# COMPARISON RECOMMENDATION [DESIGN_ONLY]: Concordance is an evidence overlay; compare periods, copy counts and boundaries without treating FAIL as absence of repeats.
def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--out',required=True); ap.add_argument('--tag',required=True)
    a=ap.parse_args(); P=lambda f: os.path.join(a.out,f)
    if not os.path.exists(P('03b_monomer_copies_alt.tsv')):
        print('    no Method B output; G5 not evaluable'); return
    # v4.5.1: the step-02 lag-scan period is an independent third estimate of
    # the unit; with it the table names WHICH decomposer deviates. (On the Gar
    # run, SD systematically returned ~25% shorter copies than both 02 and
    # Method B on 40-85 bp minisatellite units.)
    p02={}
    if os.path.exists(P('02_satellite_arrays.tsv')):
        for r in csv.DictReader(open(P('02_satellite_arrays.tsv')),delimiter='\t'):
            p02[r['array_id']]=float(r['period_mode_bp'])
    def vs02(aid,p):
        q=p02.get(aid)
        if q is None or p!=p: return 'NA'
        return 'agree' if abs(p-q)/q<=PERIOD_TOL else ('shorter' if p<q else 'longer')
    A=collections.defaultdict(list); B=collections.defaultdict(list)
    LA=collections.defaultdict(list); LB=collections.defaultdict(list)
    for r in csv.DictReader(open(P('03_monomer_copies.tsv')),delimiter='\t'):
        A[r['array_id']].append(int(r['genomic_start_0based']))
        LA[r['array_id']].append(int(r['observed_length_bp']))
    for r in csv.DictReader(open(P('03b_monomer_copies_alt.tsv')),delimiter='\t'):
        B[r['array_id']].append(int(r['genomic_start_0based']))
        LB[r['array_id']].append(int(r['observed_length_bp']))
    rows=[]
    for aid in sorted(A):
        sa=np.sort(np.array(A[aid])); sb=np.sort(np.array(B.get(aid,[])))
        pa=float(np.median(LA[aid])) if LA[aid] else float('nan')
        pb=float(np.median(LB.get(aid,[]))) if LB.get(aid) else float('nan')
        extra=[p02.get(aid,'NA'),vs02(aid,pa),vs02(aid,pb)]
        if len(sb)==0:
            rows.append([aid,len(sa),0,round(pa,1),'NA','NA','NA','NA',
                         'FAIL_no_methodB','Method B produced nothing']+extra); continue
        hi=min(sa.max(), sb.max())          # Method B is length-capped; compare the overlap
        sa_c=sa[sa<=hi]; sb_c=sb[sb<=hi]
        if len(sa_c)<3 or len(sb_c)<3:
            rows.append([aid,len(sa),len(sb),round(pa,1),round(pb,1),'NA','NA','NA',
                         'SKIP_too_few','fewer than 3 comparable copies']+extra); continue
        tol=max(TOL_MIN,int(TOL_FRAC*pa)) if pa==pa else TOL_MIN
        maxoff=int(MAX_OFFSET_FRAC*pa) if pa==pa else 120
        off,conc=best_phase(sa_c,sb_c,tol,maxoff)
        dper=abs(pa-pb)/pa if pa else float('nan')
        dcnt=abs(len(sa_c)-len(sb_c))/max(len(sa_c),len(sb_c))
        ok_p=dper<=PERIOD_TOL; ok_n=dcnt<=COUNT_TOL; ok_c=conc>=CONC_MIN
        if ok_p and ok_n and ok_c:
            v,n='PASS','period, count and boundaries agree'
        elif ok_p and ok_n:
            v,n='PASS_boundary_wobble',f'same unit and copy number; boundaries agree on {conc:.0%}'
        elif not ok_p:
            who=('SD_deviates_from_02' if extra[1]!='agree' and extra[2]=='agree' else
                 'methodB_deviates_from_02' if extra[2]!='agree' and extra[1]=='agree' else 'both_or_unknown')
            v,n='FAIL_period_disagreement',f'period {pa:.0f} vs {pb:.0f} bp ({dper:.0%} apart); {who}'
        else:
            v,n='FAIL_count_disagreement',f'{len(sa_c)} vs {len(sb_c)} copies ({dcnt:.0%} apart)'
        rows.append([aid,len(sa_c),len(sb_c),round(pa,1),round(pb,1),
                     round(dper,4),round(dcnt,4),round(conc,4),v,
                     n+f'; phase offset {off:+d} bp, tol +/-{tol} bp']+extra)
    with open(P('03c_decomposer_concordance.tsv'),'w',newline='') as fh:
        w=csv.writer(fh,delimiter='\t',lineterminator='\n')
        w.writerow(['array_id','n_monomers_A','n_monomers_B','period_A_bp','period_B_bp',
                    'period_disagreement','count_disagreement','boundary_concordance',
                    'G5_decomposer_concordance','note',
                    'period_02_bp','SD_vs_02','methodB_vs_02'])
        w.writerows(rows)
    who=collections.Counter((r[11],r[12]) for r in rows if r[8]=='FAIL_period_disagreement')
    if who: print('    period failures (SD_vs_02, methodB_vs_02): '+', '.join(f'{k[0]}/{k[1]}={v}' for k,v in who.most_common()))
    c=collections.Counter(r[8] for r in rows)
    print('    G5 concordance: '+', '.join(f'{k}={v}' for k,v in c.most_common()))

if __name__=='__main__': main()
