#!/usr/bin/env python
"""sv02_boundary_gaps.py - GT24 locus-boundary stability (merge-distance sweep + boundary extension) and GT19 gap recompute.

Run with no arguments: python code/sv02_boundary_gaps.py   (pandas from the user site, so no -I)
Reads (read-only): supermatrix loci.tsv, run/cat59/59_catalogue_<G>.tsv, architecture_v49/composite_units.tsv + geometry_types.tsv + level2_parts.tsv,
  fClaHyb_<G>_LG.gaps.fromFASTA.bed (annotation folder).
Writes: RESULTS/LOCUS_BOUNDARY_STABILITY_2026-11-23.tsv, RESULTS/GAP_RECOMPUTE_FASTA_2026-11-23.tsv
Definitions:
  inside run   = catalogue run lying within [locus start, locus end]; outside run = any other catalogue run on the chromosome.
  extension    = the locus grows if >= 1 outside catalogue run lies within +-5 kb (+-20 kb) of the locus.
  merge sweep  = catalogue runs on a chromosome chained with gap <= d (d = 5, 10, 20, 50 kb); for each locus: number of groups its inside runs fall in
                 (split), whether its group holds another locus's runs (merge) or outside runs not in any locus (grow), group span / locus span.
  PASS (GT24)  = no outside run within +-5 kb and +-20 kb AND inside runs form one group at 20 kb AND that group holds no other locus (not merged).
"""
import os, numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__)); LANE = os.path.dirname(HERE); EXTRAS = os.path.dirname(LANE); ROOT = os.path.dirname(EXTRAS)
RES = os.path.join(LANE, 'RESULTS')

GAR_FIX = os.path.join(LANE, 'inputs_Gar_fastagaps_arch')


def arch_table(name, **kw):
    """architecture table: Gar rows from the FASTA-gap rerun (inputs_Gar_fastagaps_arch), Mac rows from architecture_v49.
    The Gar detgaps.bed was deleted (it did not match the FASTA); architecture_v49 Gar tables were built from it."""
    a = pd.read_csv(os.path.join(ROOT, 'architecture_v49', name), sep='	', **kw)
    p = os.path.join(GAR_FIX, name)
    if os.path.exists(p) and 'genome' in a.columns:
        b = pd.read_csv(p, sep='	', **kw)
        a = pd.concat([a[a.genome != 'Gar'], b[b.genome == 'Gar']], ignore_index=True)
    return a
ANN = {'Gar': 'F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_Gar/fClaHyb_Gar_genome/fClaHyb_Gar_LG.gaps.fromFASTA.bed',
       'Mac': 'F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_Mac/fClaHyb_Mac_genome/fClaHyb_Mac_LG.gaps.fromFASTA.bed'}
DIST = [5000, 10000, 20000, 50000]


def groups(starts, ends, d):
    o = np.argsort(starts); s = starts[o]; e = ends[o]
    g = np.zeros(len(s), dtype=int); cur = 0; mx = e[0]
    for i in range(1, len(s)):
        if s[i] - mx > d:
            cur += 1
        g[i] = cur; mx = max(mx, e[i])
    out = np.empty(len(s), dtype=int); out[o] = g
    return out


def main():
    loci = pd.read_csv(os.path.join(EXTRAS, 'supermatrix_all_loci_2026-11-23', 'RESULTS', 'loci.tsv'), sep='\t')
    rows = []
    for sp in ('Gar', 'Mac'):
        cat = pd.read_csv(os.path.join(ROOT, 'run', 'cat59', f'59_catalogue_{sp}.tsv'), sep='\t', usecols=['run_id', 'chrom', 'start0', 'end'])
        L = loci[loci.species == sp]
        for chrom, cc in cat.groupby('chrom'):
            cs = cc.start0.to_numpy(); ce = cc.end.to_numpy()
            Lc = L[L.chrom == chrom]
            # owner locus of each catalogue run (inside = contained in a locus span)
            owner = np.full(len(cc), -1)
            for k, (_, r) in enumerate(Lc.iterrows()):
                m = (cs >= r.start0) & (ce <= r.end)
                owner[m] = k
            gr = {d: groups(cs, ce, d) for d in DIST}
            for k, (_, r) in enumerate(Lc.iterrows()):
                inside = owner == k
                rec = dict(species=sp, locus_id=r.locus_id, chrom=chrom, locus_start0=r.start0, locus_end=r.end, span_bp=r.end - r.start0, n_inside_runs=int(inside.sum()))
                outside = ~inside
                for w in (5000, 20000):
                    near = outside & (ce > r.start0 - w) & (cs < r.end + w)
                    rec[f'outside_runs_pm{w//1000}kb'] = int(near.sum())
                    rec[f'outside_run_bp_pm{w//1000}kb'] = int((np.minimum(ce[near], r.end + w) - np.maximum(cs[near], r.start0 - w)).sum())
                    nl = near & (owner >= 0)
                    rec[f'other_locus_runs_pm{w//1000}kb'] = int(nl.sum())
                for d in DIST:
                    g = gr[d]
                    gi = np.unique(g[inside]) if inside.any() else np.array([], dtype=int)
                    rec[f'groups_{d//1000}kb'] = len(gi)
                    if len(gi) == 1:
                        mem = g == gi[0]
                        rec[f'merged_other_locus_{d//1000}kb'] = int(len(np.unique(owner[mem & (owner >= 0) & (owner != k)])))
                        rec[f'grew_unowned_runs_{d//1000}kb'] = int((mem & (owner < 0)).sum())
                        rec[f'group_span_ratio_{d//1000}kb'] = round((ce[mem].max() - cs[mem].min()) / max(1, r.end - r.start0), 3)
                    else:
                        rec[f'merged_other_locus_{d//1000}kb'] = ''
                        rec[f'grew_unowned_runs_{d//1000}kb'] = ''
                        rec[f'group_span_ratio_{d//1000}kb'] = ''
                rows.append(rec)
    B = pd.DataFrame(rows)
    ok = (B.outside_runs_pm5kb == 0) & (B.outside_runs_pm20kb == 0) & (B.groups_20kb == 1) & (pd.to_numeric(B.merged_other_locus_20kb, errors='coerce').fillna(1) == 0)
    B['gt24_boundary_stability'] = np.where(B.n_inside_runs == 0, 'NOT_TESTED', np.where(ok, 'PASS', 'FAIL'))
    def why(r):
        w = []
        if r.n_inside_runs == 0: return 'no catalogue run inside locus span'
        if r.outside_runs_pm5kb: w.append('grows at +-5 kb')
        if r.outside_runs_pm20kb: w.append('grows at +-20 kb')
        if r.groups_20kb != 1: w.append('splits at 20 kb')
        if r.merged_other_locus_20kb not in ('', 0) and str(r.merged_other_locus_20kb) not in ('0',): w.append('merges with another locus at 20 kb')
        return '; '.join(w)
    B['gt24_reason'] = B.apply(why, axis=1)
    B.to_csv(os.path.join(RES, 'LOCUS_BOUNDARY_STABILITY_2026-11-23.tsv'), sep='\t', index=False)
    print(B.groupby(['species', 'gt24_boundary_stability']).size().unstack())
    print(B.gt24_reason.value_counts().head(8))

    # ---- GT19 gap recompute
    cu = arch_table('composite_units.tsv')
    gt = pd.read_csv(os.path.join(ROOT, 'architecture_v49', 'geometry_types.tsv'), sep='\t')
    out = []
    for sp in ('Gar', 'Mac'):
        gap = pd.read_csv(ANN[sp], sep='\t', header=None, usecols=[0, 1, 2], names=['chrom', 's', 'e'])
        U = cu[cu.genome == sp]
        for lid, uu in U.groupby('locus_id'):
            g = gap[gap.chrom == uu.chrom.iloc[0]]
            gs = g.s.to_numpy(); ge = g.e.to_numpy()
            has = np.array([bool(((gs < e) & (ge > s)).any()) for s, e in zip(uu.unit_start0, uu.unit_end)]) if len(g) else np.zeros(len(uu), bool)
            geo = gt[gt.locus_id == lid]
            out.append(dict(species=sp, locus_id=lid, n_units=len(uu), units_gap_v49=int(uu.has_gap.sum()), units_gap_fasta=int(has.sum()),
                            geometry_units_in_table=int(geo.n_units.sum()) if len(geo) else 0,
                            geometry_units_expected_if_gap_units_excluded=int(len(uu) - has.sum()),
                            geometry_matches_fasta_gap_rule=('yes' if (len(geo) and int(geo.n_units.sum()) == int(len(uu) - has.sum())) else ('no' if len(geo) else 'no geometry rows')),
                            v49_gap_matches_fasta=('yes' if int(uu.has_gap.sum()) == int(has.sum()) else 'no')))
    G = pd.DataFrame(out)
    G.to_csv(os.path.join(RES, 'GAP_RECOMPUTE_FASTA_2026-11-23.tsv'), sep='\t', index=False)
    print(G.groupby(['species', 'v49_gap_matches_fasta']).size().unstack())
    print(G.groupby(['species', 'geometry_matches_fasta_gap_rule']).size().unstack())


if __name__ == '__main__':
    main()
