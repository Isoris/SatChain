"""p4_align_events.py (2026-11-17, pattern 4): alignment that keeps inserted bases, and INDEL EVENTS per family.
Per family of <defs>/sampled_copies.tsv (>= MINCOP sampled copies): every copy is aligned to the family representative with an affine
gap cost and left-normalised gaps (satutils_contrib/p4_utils.call_events). Identical gaps (same kind, place, length) of different copies are one EVENT; near
identical ones are merged into the most frequent (short events < 5 bp: same length, place within 1 bp; longer: length and place within
10 %, inserted sequence >= 80 % identical; an insertion after the last base = an insertion before base 1 = the unit junction).
An event is CALLED when >= MINCAR copies and >= MINSHARE of the family's sampled copies carry it (p4_common; swept in p4_summary.py).
Per event: type (p4_common.etype) with its features, carriers by array / class / subfamily / letter, and two discriminators:
  array_pairs_obs / _exp    share of carrier pairs lying in the same array, and its expectation when carriers are drawn at random from
                            the family's sampled copies
  neighbour_obs / _exp      sampled copies that follow each other in one array (genome order) and both carry the event; expectation
                            when the carriers of each array are shuffled inside the array (inheritance in blocks of neighbouring copies)
  touching_obs / _exp       same, only pairs whose copies touch in the genome
  linked_r2 / linked_r2_null  largest r2 between the carriers of the event and the copies holding the second base of a position more
                            than FAR bp away from it (an inherited event travels with substitutions of its lineage; an alignment or
                            assembly error does not); null = the same for a random set of as many copies
Null for the type thresholds: every called event is put at NNULL random places of the representative (null_features.tsv).
Outputs in <P4>/<tag>/<G>/: events.tsv, copies.tsv, families_events.tsv, null_features.tsv, aln/<family>.pkl (matrix on the
representative's columns, carrier matrix, inserted sequences, copy table; read by p4_relate_definitions.py and the gallery).
usage: p4_align_events.py <G> <denovo_final dir of G> <tag> [family ...]"""
import sys, os, csv, collections, pickle, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import p4_common as C
G, D, TAG = sys.argv[1:4]; ONLY = set(sys.argv[4:]); MINCOP = 30; NNULL = 20; FAR = 10
O = f'{C.OUT}/{TAG}/{G}'; os.makedirs(O + '/aln', exist_ok=True)
fams, seqs, cop, var = C.load_defs(D)
order = [f for f in sorted(cop, key=lambda f: -int(fams[f]['confident_bp'])) if len(cop[f]) >= MINCOP and (not ONLY or f in ONLY)]
EV = []; CP = []; FA = []; NU = []; PAIRS = 0; t0 = time.time(); rng = np.random.default_rng(4)
for nf, f in enumerate(order, 1):
    rows = cop[f]; n = len(rows); R_ = C.call_events(seqs[fams[f]['representative']], [r['sequence'] for r in rows], min_report=2)
    ref = R_['ref']; L = len(ref); subs = R_['subperiods']; Q = R_['units']; GA = R_['gaps']; M = R_['M']; PAIRS += R_['equal_indel_pairs']
    arr = np.array([r['array_id'] for r in rows]); ua, ai = np.unique(arr, return_inverse=True); Na = np.bincount(ai).astype(float)
    exp_pairs = float((Na * (Na - 1)).sum() / max(1, n * (n - 1)))
    st = np.array([int(r['start0']) for r in rows]); lens = np.array([len(q) for q in Q]); og = np.lexsort((st, ai))
    cons = (ai[og][1:] == ai[og][:-1]); touch = cons & (np.abs(st[og][1:] - st[og][:-1]) <= 1.5 * np.maximum(lens[og][1:], lens[og][:-1]))
    ta = np.bincount(ai[og][1:][touch], minlength=len(ua)).astype(float)
    vr = [var.get((r['chrom'], r['start0']), '-') for r in rows]
    called = []; evrows = []
    Xm = np.zeros((n, L), np.float32)          # second base of each position (>= 2 copies), for the linkage discriminator
    for c_ in range(L):
        col = M[:, c_]; cb = np.bincount(col[col < 4], minlength=4); o2 = np.argsort(-cb)
        if cb[o2[1]] >= 2: Xm[:, c_] = col == o2[1]
    sx = Xm.sum(0); vx = sx / n * (1 - sx / n); pos = np.arange(L)
    def link(ind, r, l):
        a = ind.astype(np.float32); sa = a.sum(); va = sa / n * (1 - sa / n)
        if va <= 0: return 0.0
        cov = (a @ Xm) / n - sa / n * sx / n
        with np.errstate(invalid='ignore', divide='ignore'): r2 = np.where(vx > 0, cov ** 2 / (va * vx), 0.0)
        d = np.minimum(np.abs(pos - r), np.abs(pos - (r + l))); d = np.minimum(d, L - d); inside = (pos >= r) & (pos < r + l)
        r2[(d <= FAR) | inside] = 0
        return float(r2.max()) if L else 0.0
    for e_ in R_['events']:
        kind, r, l = e_['kind'], e_['r'], e_['length']; c = e_['carriers']; nc = len(c); sq = e_['sequence']; h = e_
        ft = {k: e_[k] for k in ('motif', 'motif_copies_adjacent', 'microhomology_bp', 'tandem_identity', 'subunit')}
        ind = np.zeros(n, bool); ind[c] = True; na = np.bincount(ai[ind], minlength=len(ua)).astype(float)
        io = ind[og]; nb = int((io[1:] & io[:-1] & cons).sum()); tb = int((io[1:] & io[:-1] & touch).sum())
        with np.errstate(invalid='ignore', divide='ignore'):
            frac = np.where(Na > 1, na * (na - 1) / (Na * (Na - 1)), 0.0); nexp = float(((Na - 1) * frac).sum()); texp = float((ta * frac).sum())
        lr = link(ind, r, l if kind == 'D' else 0); pm = np.zeros(n, bool); pm[rng.choice(n, nc, replace=False)] = True; lrn = link(pm, r, l if kind == 'D' else 0)
        is_called = e_['called']
        rec = dict(genome=G, family=f, unit_bp=L, event=C.ename(kind, r, l), kind='insertion' if kind == 'I' else 'deletion', after_position=r if kind == 'I' else '',
                   deleted_from=r + 1 if kind == 'D' else '', deleted_to=r + l if kind == 'D' else '', length_bp=l, length_percent_of_unit=round(100 * l / L, 2),
                   carriers=nc, copies_sampled=n, carrier_share=round(nc / n, 4), called=int(is_called), type=e_['type'], **ft,
                   at_unit_junction=int((kind == 'I' and r in (0, L)) or (kind == 'D' and (r == 0 or r + l == L))),
                   carrier_arrays=int((na > 0).sum()), arrays_sampled=len(ua), carrier_classes=len({(rows[i]['array_id'], rows[i]['monomer_class']) for i in c}),
                   carrier_subfamilies=len({rows[i]['class_subfamily'] for i in c}), carrier_letters=len({(rows[i]['class_subfamily'], rows[i]['letter']) for i in c}),
                   array_pairs_obs=round(float((na * (na - 1)).sum() / (nc * (nc - 1))), 4), array_pairs_exp=round(exp_pairs, 4),
                   neighbour_obs=nb, neighbour_exp=round(nexp, 3), touching_obs=tb, touching_exp=round(texp, 3), touching_pairs=int(touch.sum()), linked_r2=round(lr, 3), linked_r2_null=round(lrn, 3),
                   state_of_majority='with event' if nc > n / 2 else 'as representative', sequence=sq)
        evrows.append(rec)
        if is_called:
            called.append((h, rec, ind))
            for _ in range(NNULL):
                rr = int(rng.integers(0, L))
                X = ref if kind == 'D' else ref[:rr] + sq + ref[rr:]
                _, fn = C.seg_features(X, rr, l, [])
                NU.append(dict(genome=G, family=f, event=rec['event'], kind=rec['kind'], length_bp=l, microhomology_bp=fn['microhomology_bp'], tandem_identity=fn['tandem_identity'], motif=fn['motif'], motif_copies_adjacent=fn['motif_copies_adjacent']))
    EV += evrows
    E = np.array([ind for _, _, ind in called]).T if called else np.zeros((n, 0), bool)
    ins = {j: h['inserted'] for j, (h, rec, ind) in enumerate(called) if h['kind'] == 'I'}      # called insertion events: inserted sequence per carrier copy
    cnames = [[rec['event'] for j, (h, rec, ind) in enumerate(called) if ind[x]] for x in range(n)]
    meta = []
    for x, r in enumerate(rows):
        ib = sum(e[3] for e in GA[x] if e[0] == 'I'); db = sum(e[3] for e in GA[x] if e[0] == 'D')
        m = dict(genome=G, family=f, array_id=r['array_id'], monomer_class=r['monomer_class'], chrom=r['chrom'], start0=r['start0'], subfamily=r['class_subfamily'], letter=r['letter'],
                 variant=vr[x], copy_cluster_raw=r['copy_cluster_raw'], copy_length_bp=len(Q[x]), unit_bp=L, inserted_bp=ib, deleted_bp=db, gaps=len(GA[x]), called_events=';'.join(cnames[x]) or '-',
                 mismatches=int(((M[x] < 4) & (M[x] != np.array([C.B.get(c, 5) for c in ref]))).sum()))
        meta.append(m)
    CP += meta
    pickle.dump(dict(family=f, ref=ref, M=M, E=E, events=[rec for _, rec, _ in called], ins=ins, meta=meta, subperiods=subs), open(f'{O}/aln/{f}.pkl', 'wb'), protocol=4)
    ce = [rec for _, rec, _ in called]; big = [e for e in ce if e['length_bp'] >= max(3, 0.02 * L)]
    FA.append(dict(genome=G, family=f, unit_bp=L, copies_sampled=n, arrays_sampled=len(ua), subperiods=';'.join(f'{p}:{v}' for p, v in subs[:6]) or 'none',
                   gap_keys_all=R_['gap_keys'], equal_indel_pairs_within_3bp=R_['equal_indel_pairs'], events_2plus=len(evrows), events_called=len(ce), called_insertions=sum(e['kind'] == 'insertion' for e in ce), called_deletions=sum(e['kind'] == 'deletion' for e in ce),
                   called_length_events=len(big), **{'called_' + t: sum(e['type'] == t for e in ce) for t in ('slippage', 'subunit_multiple', 'tandem_segment', 'direct_repeat', 'other')},
                   copy_length_median=int(np.median(lens)), copy_length_min=int(lens.min()), copy_length_max=int(lens.max()),
                   copies_with_called_length_event=int(sum(any(e['event'] in cn for e in big) for cn in cnames)),
                   largest_called=';'.join(f"{e['event']}({e['carriers']})" for e in sorted(big, key=lambda e: -e['length_bp'])[:6]) or 'none'))
    print(f'[{G} {nf}/{len(order)}] {f} L={L} n={n} called={len(ce)} length events={len(big)} {time.time() - t0:.0f}s', flush=True)
if ONLY: sys.exit(0)
C.wr(f'{O}/events.tsv', EV); C.wr(f'{O}/copies.tsv', CP); C.wr(f'{O}/families_events.tsv', FA); C.wr(f'{O}/null_features.tsv', NU)
print('written', O, '| insertion + deletion pairs of equal length within 3 aligned bases (all copies):', PAIRS)
