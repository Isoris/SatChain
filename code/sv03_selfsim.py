#!/usr/bin/env python
"""sv03_selfsim.py - GT20: are L3 composite-unit boundaries at recurrent sequence (sequence self-similarity, no annotation)?

Run with no arguments: python code/sv03_selfsim.py
Per locus with >= 3 composite units (architecture_v49/composite_units.tsv): windows of +-250 bp around each unit start; canonical 15-mers;
statistic = mean pairwise Jaccard of the unit-start windows (at most 40 unit starts, seeded subsample when more) and median Jaccard of consecutive units.
Nulls (200 draws each, seed 20261123, same number of windows, same locus):
  NEG-random   = window centres uniform in the locus (the gate's null; periodic tandem arrays are NOT distinguishable from it by construction)
  NEG-halfunit = unit starts shifted by half the median unit length (phase control: a boundary-specific signal must drop when the phase is wrong)
Empirical P = (1 + #null >= obs) / (1 + 200).  Windows with > 20 % N are skipped.
Writes RESULTS/UNIT_BOUNDARY_SELFSIM_2026-11-23.tsv
"""
import os, sys, time, numpy as np, pandas as pd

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
FA = {'Gar': 'F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_Gar/fClaHyb_Gar_genome/fClaHyb_Gar_LG.fa',
      'Mac': 'F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_Mac/fClaHyb_Mac_genome/fClaHyb_Mac_LG.fa'}
K = 15; HALF = 250; NDRAW = 200; MAXU = 40
RC = str.maketrans('ACGT', 'TGCA')


class Fasta:
    def __init__(self, path):
        self.path = path; self.fh = open(path, 'rb'); self.idx = {}
        for line in open(path + '.fai'):
            f = line.split('\t'); self.idx[f[0]] = (int(f[1]), int(f[2]), int(f[3]), int(f[4]))
    def get(self, chrom, s, e):
        n, off, lw, lb = self.idx[chrom]; s = max(0, s); e = min(n, e)
        if e <= s: return ''
        a = off + (s // lw) * lb + s % lw; b = off + ((e - 1) // lw) * lb + (e - 1) % lw + 1
        self.fh.seek(a); return self.fh.read(b - a).replace(b'\n', b'').replace(b'\r', b'').decode().upper()


def kmers(seq):
    if seq.count('N') > 0.2 * len(seq) or len(seq) < 2 * K: return None
    out = set()
    for i in range(len(seq) - K + 1):
        k = seq[i:i + K]
        if 'N' in k: continue
        r = k.translate(RC)[::-1]
        out.add(k if k < r else r)
    return out if out else None


def jac(a, b):
    u = len(a | b); return len(a & b) / u if u else 0.0


def mean_pair(sets):
    n = len(sets)
    if n < 2: return float('nan')
    v = [jac(sets[i], sets[j]) for i in range(n) for j in range(i + 1, n)]
    return float(np.mean(v))


def consec_med(sets):
    return float(np.median([jac(sets[i], sets[i + 1]) for i in range(len(sets) - 1)])) if len(sets) > 1 else float('nan')


_G = {}


def _init():
    _G['fas'] = {sp: Fasta(p) for sp, p in FA.items()}


def one_locus(args):
    lid, uu, ls, le, seed = args
    rng = np.random.default_rng(seed)
    sp = uu.genome.iloc[0]; chrom = uu.chrom.iloc[0]; n_all = len(uu)
    rec = dict(species=sp, locus_id=lid, n_units=n_all)
    if n_all < 3:
        rec['gt20_status'] = 'NOT_TESTED'; rec['reason'] = '< 3 units'; return rec
    uu = uu.sort_values('unit_start0')
    starts = uu.unit_start0.to_numpy()
    if len(starts) > MAXU:
        starts = np.sort(rng.choice(starts, MAXU, replace=False)); rec['subsampled_to'] = MAXU
    fa = _G['fas'][sp]

    def sets_at(centres):
        out = []
        for c in centres:
            k = kmers(fa.get(chrom, int(c) - HALF, int(c) + HALF))
            if k is not None: out.append(k)
        return out
    obs_sets = sets_at(starts)
    if len(obs_sets) < 3:
        rec['gt20_status'] = 'NOT_TESTED'; rec['reason'] = 'fewer than 3 callable windows (N / edge)'; return rec
    obs = mean_pair(obs_sets); obs_c = consec_med(obs_sets)
    nneg = []; nneg_c = []; nhalf = []
    lo = ls + HALF; hi = le - HALF
    med_unit = float(uu.unit_bp.median())
    for _ in range(NDRAW):
        if hi > lo:
            cen = rng.integers(lo, hi, size=len(obs_sets)); cen.sort()
            s_ = sets_at(cen)
            if len(s_) >= 3: nneg.append(mean_pair(s_)); nneg_c.append(consec_med(s_))
        sh = starts + int(round(med_unit / 2))
        sh = sh[(sh > lo) & (sh < hi)] if hi > lo else sh
        if len(sh) >= 3:
            s_ = sets_at(sh)
            if len(s_) >= 3: nhalf.append(mean_pair(s_))
    P = (1 + sum(x >= obs for x in nneg)) / (1 + len(nneg)) if nneg else float('nan')
    Ph = (1 + sum(x >= obs for x in nhalf)) / (1 + len(nhalf)) if nhalf else float('nan')
    rec.update(n_windows=len(obs_sets), obs_mean_pair_jaccard=round(obs, 4), neg_random_median=round(float(np.median(nneg)), 4) if nneg else '',
               neg_random_q95=round(float(np.quantile(nneg, 0.95)), 4) if nneg else '', P_vs_NEG_random=round(P, 4) if P == P else '',
               neg_halfunit_median=round(float(np.median(nhalf)), 4) if nhalf else '', P_vs_NEG_halfunit=round(Ph, 4) if Ph == Ph else '',
               obs_consecutive_median=round(obs_c, 4), neg_random_consecutive_median=round(float(np.median(nneg_c)), 4) if nneg_c else '')
    cons_ok = bool(nneg_c) and obs_c > np.median(nneg_c)
    if P == P and P <= 0.05 and cons_ok:
        rec['gt20_status'] = 'PASS'; rec['reason'] = ''
    elif P == P:
        rec['gt20_status'] = 'FAIL'
        rec['reason'] = 'boundary windows not distinguishable from random positions of the locus at this resolution' + (' (obs > null but P > 0.05)' if P > 0.05 else '')
    else:
        rec['gt20_status'] = 'NOT_TESTED'; rec['reason'] = 'null not computable'
    return rec


def main():
    from multiprocessing import Pool
    t0 = time.time()
    cu = arch_table('composite_units.tsv')
    loci = pd.read_csv(os.path.join(EXTRAS, 'supermatrix_all_loci_2026-11-23', 'RESULTS', 'loci.tsv'), sep='	').set_index('locus_id')
    jobs = [(lid, uu, int(loci.loc[lid, 'start0']), int(loci.loc[lid, 'end']), 20261123 + k) for k, (lid, uu) in enumerate(cu.groupby('locus_id'))]
    jobs.sort(key=lambda j: -len(j[1]))
    rows = []
    with Pool(8, initializer=_init) as pool:
        for k, r in enumerate(pool.imap_unordered(one_locus, jobs)):
            rows.append(r)
            if k % 20 == 0: print(k, len(jobs), r['locus_id'], r.get('gt20_status'), f'{time.time()-t0:.0f}s', flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(RES, 'UNIT_BOUNDARY_SELFSIM_2026-11-23.tsv'), sep='	', index=False)
    print(df.groupby(['species', 'gt20_status']).size().unstack())


if __name__ == '__main__':
    main()
