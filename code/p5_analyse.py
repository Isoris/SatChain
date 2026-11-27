"""p5_analyse.py (2026-11-17, pattern 5 'run-end copies'): statistics, flag table and detector tables from p5_extract.py output.
Reads <dir>/p5_copies_<G>.tsv and p5_segments_<G>.tsv (both genomes), writes in <dir>:
  T1_by_rank.tsv            divergence, truncation, frame by rank from the end (1..6, interior = rank >= 4 from both ends), up / down
  T2_by_boundary.tsv        rank-1 and rank-2 tiles minus the interior median of their own segment, by boundary type and end; shuffle null
  T3_position_in_tile.tsv   where in the tile the edits fall (tenths, 5' -> 3'), end tiles vs interior
  T4_decomposition.tsv      share of the rank-1..3 excess by explanation (flank inside the tile, interior variant, boundary states
                            shared between segments, rare elsewhere, private) and the measures that create or remove an excess
  T5_consequences.tsv       tiles and bp affected, enrichment of end tiles among the most deviant tiles
  T6_window_edge.tsv        tiles on step-03 tiling window edges (inside segments)
  p5_flag_table_<G>.tsv     copy -> boundary type, rank from the end, in frame or not, recommended treatment
  detector_*.tsv            detector tables (shared first columns)
  p5_summary.pdf / .png     check figure (every number drawn is in T1-T4)
Segments used for statistics: >= MINN (8) tiles. usage: p5_analyse.py <dir>"""
import sys, os, csv, collections, array
import numpy as np
V = (os.environ.get('SATCHAIN_ROOT') or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path.insert(0, os.path.join(V, 'code', 'satutils_contrib'))
import p5_utils as pu
csv.field_size_limit(1 << 30)
D = sys.argv[1]; MINN = 8; rng = np.random.default_rng(5)
BT = pu.BOUNDARY_TYPES; BTI = {b: i for i, b in enumerate(BT)}
NUM = ['seg_n', 'pos_in_segment', 'rank_up', 'rank_down', 'rank_end', 'length', 'ref_len', 'window_edge_tile', 'd_total', 'tail5', 'tail3', 'd_tail5', 'd_tail3', 'd_core', 'core_len', 'in_frame', 'n_common', 'n_rankshared', 'n_rare_elsewhere', 'n_private']
def load(G):
    c = {k: array.array('i') for k in NUM + ['seg', 'side', 'bt', 'trunc', 'dp', 'da', 'ok', 'dpo', 'af', 'cen', 'start0', 'cont']}; idn = array.array('d'); ten = array.array('h'); segid = {}; afid = {}; keys = []
    with open(f'{D}/p5_copies_{G}.tsv', newline='') as fh:
        for r in csv.DictReader(fh, delimiter='\t'):
            for k in NUM: c[k].append(int(r[k]))
            c['seg'].append(segid.setdefault(r['segment_id'], len(segid))); c['side'].append(0 if r['nearer_end'] == 'up' else 1); c['bt'].append(BTI[r['boundary_nearer']]); c['trunc'].append(int(r['complete_or_truncated'] != 'complete'))
            for k, col in (('dp', 'd_project'), ('da', 'd_anchored'), ('ok', 'anchored_ok'), ('dpo', 'd_project_old')): c[k].append(int(r[col]) if r[col] != '' else -1)
            c['cont'].append(int(r['continues_beyond_nearer_end'])); c['af'].append(afid.setdefault((r['array_id'], r['family']), len(afid))); c['cen'].append(int(r['cen_L1'] == 'yes')); c['start0'].append(int(r['start0']))
            idn.append(float(r['step03_identity']) if r['step03_identity'] not in ('', 'nan') else np.nan); ten.extend(int(x) for x in r['edits_by_tenth'].split(','))
            keys.append((r['chrom'], r['end'], r['array_id'], r['monomer_id'], r['family'], r['segment_id'], r['monomer_class'], r['letter']))
    a = {k: np.frombuffer(v, dtype=np.int32).copy() for k, v in c.items()}; a['idn'] = np.array(idn); a['ten'] = np.array(ten, np.int16).reshape(-1, 10)
    a['keys'] = keys; a['afname'] = {v: k for k, v in afid.items()}; a['segname'] = {v: k for k, v in segid.items()}
    return a
out = {k: [] for k in ('T1', 'T2', 'T2b', 'T3', 'T4', 'T5', 'T6')}; FIG = {}
DETH = {'out_of_frame_copy': ['monomer_id', 'family', 'segment_id', 'rank_end', 'boundary_type'], 'run_end_copy': ['segment_id', 'family', 'segment_end', 'boundary_type', 'seg_n', 'monomer_id'],
        'boundary_monomer_copied_with_unit': ['family', 'segment_end'], 'degenerate_monomer_beyond_run_end': ['segment_id', 'family', 'segment_end'], 'window_edge_tile': ['family']}
for k, v in DETH.items(): open(f'{D}/detector_{k}.tsv', 'w', newline=chr(10)).write(chr(9).join(pu.DETECTOR_COLUMNS + v) + chr(10))
def sign_p(x):
    from scipy.stats import binomtest
    x = x[x != 0]; return binomtest(int((x > 0).sum()), len(x), 0.5).pvalue if len(x) else 1.0
for G in ('Gar', 'Mac'):
    a = load(G); n = len(a['seg']); print(G, 'tiles', n, 'segments', len(a['segname']), flush=True)
    o = np.lexsort((a['pos_in_segment'], a['seg']))
    for k in list(a):
        if isinstance(a[k], np.ndarray): a[k] = a[k][o]
    a['keys'] = [a['keys'][i] for i in o]
    L = a['ref_len']; cdiv = 100 * a['d_core'] / np.maximum(a['core_len'], 1); s3 = 100 - a['idn']; tdiv = 100 * a['d_total'] / a['length']; lenr = a['length'] / L
    tailb = np.where(a['side'] == 0, a['tail5'], a['tail3']); dtailb = np.where(a['side'] == 0, a['d_tail5'], a['d_tail3'])       # boundary-side tail
    st = np.r_[0, np.flatnonzero(np.diff(a['seg'])) + 1]; en = np.r_[st[1:], n]; big = a['seg_n'] >= MINN; inter = a['rank_end'] >= 4
    M = {'core_div_pct': cdiv, 'total_div_pct': tdiv, 'step03_div_pct': s3, 'tail_bp': (a['tail5'] + a['tail3']).astype(float), 'truncated': a['trunc'].astype(float), 'out_of_frame': 1.0 - a['in_frame'], 'length_ratio': lenr}
    im = {k: np.full(n, np.nan) for k in M}; sm = {k: np.full(n, np.nan) for k in M}
    for s, e in zip(st, en):
        if e - s < MINN: continue
        ii = inter[s:e]
        for k, v in M.items(): im[k][s:e] = np.nanmedian(v[s:e][ii]) if k in ('core_div_pct', 'total_div_pct', 'step03_div_pct', 'length_ratio') else np.nanmean(v[s:e][ii]); sm[k][s:e] = np.nanmean(v[s:e])
    # ---- T1 by rank
    for side, sname in ((0, 'up'), (1, 'down')):
        for r in list(range(1, 7)) + ['interior(>=4)']:
            m = big & ((inter if r == 'interior(>=4)' else (a['rank_end'] == r) & (a['side'] == side)))
            if r == 'interior(>=4)' and side == 1: continue
            row = [G, sname if r != 'interior(>=4)' else 'both', r, int(m.sum())]
            for k in ('core_div_pct', 'total_div_pct', 'step03_div_pct'): row += [f'{np.nanmedian(M[k][m]):.2f}', f'{np.nanmean(M[k][m]):.2f}']
            row += [f'{np.nanmean(M["truncated"][m]):.3f}', f'{np.nanmean(M["out_of_frame"][m]):.3f}', f'{np.nanmedian(lenr[m]):.3f}', f'{np.mean((a["tail5"] + a["tail3"])[m] > 0):.3f}', f'{np.nanmean(M["core_div_pct"][m] - im["core_div_pct"][m]):.2f}', f'{np.nanmean(M["step03_div_pct"][m] - im["step03_div_pct"][m]):.2f}']
            out['T1'].append(row); FIG[('rank', G, sname, r)] = (np.nanmean(M['core_div_pct'][m] - im['core_div_pct'][m]), np.nanmean(M['step03_div_pct'][m] - im['step03_div_pct'][m]), np.nanmean(M['total_div_pct'][m] - im['total_div_pct'][m]))
    # ---- T2 by boundary type and end, rank 1 and 2; shuffle null = a random tile of the same segment in place of the end tile
    segn = (en - st)
    def null(metric, sel_seg):
        """mean over the selected segments of (random tile - segment mean), 1,000 draws"""
        s0 = st[sel_seg]; nn = segn[sel_seg]; v = M[metric]; base = sm[metric][s0]; res = np.empty(1000)
        for p in range(1000): res[p] = np.nanmean(v[s0 + (rng.random(len(s0)) * nn).astype(int)] - base)
        return res
    segidx = np.searchsorted(st, np.arange(n), side='right') - 1
    GRP = [('ALL', np.ones(n, bool)), ('ALL [sequence ends at the boundary]', a['cont'] == 0), ('ALL [homologous sequence continues >= half a unit beyond]', a['cont'] == 1)] + [(b, a['bt'] == BTI[b]) for b in BT]
    GRP += [(f'{b} [sequence ends at the boundary]', (a['bt'] == BTI[b]) & (a['cont'] == 0)) for b in ('spacer_recurrent', 'spacer_unique', 'array_edge', 'family_change')] + [(f'{b} [homologous sequence continues]', (a['bt'] == BTI[b]) & (a['cont'] == 1)) for b in ('spacer_recurrent', 'spacer_unique', 'array_edge', 'family_change')]
    GRP += [('candidate centromere array (L1 flag), all boundary types', a['cen'] == 1), ('other arrays, all boundary types', a['cen'] == 0)]
    for side, sname in ((0, 'up'), (1, 'down')):
        for b, gm in GRP:
            for r in (1, 2, 3):
                m = big & (a['rank_end'] == r) & (a['side'] == side) & gm
                if m.sum() < 10: continue
                row = [G, b, sname, r, int(m.sum())]
                for k in ('core_div_pct', 'total_div_pct', 'step03_div_pct'):
                    d = M[k][m] - im[k][m]; d = d[~np.isnan(d)]; nl = null(k, segidx[m]); obs = np.nanmean(M[k][m] - sm[k][m])
                    row += [f'{np.median(d):.2f}', f'{d.mean():.2f}', f'{(d > 0).mean():.3f}', f'{sign_p(d):.2e}', f'{obs:.2f}', f'{np.percentile(nl, 97.5):.2f}', f'{(nl >= obs).mean():.3f}']
                    if r == 1: FIG[('bt', G, b, sname, k)] = (d.mean(), len(d))
                row += [f'{M["truncated"][m].mean():.3f}', f'{im["truncated"][m].mean():.3f}', f'{M["out_of_frame"][m].mean():.3f}', f'{im["out_of_frame"][m].mean():.3f}', f'{(tailb[m] > 0).mean():.3f}', f'{np.median(tailb[m][tailb[m] > 0]) if (tailb[m] > 0).any() else 0:.0f}', f'{np.median(lenr[m]):.3f}']
                out['T2'].append(row)
    # ---- T2b matched on class: end tile vs interior tiles of the same step-03 class in the same array and family
    cls = np.array([hash((a['af'][i], a['keys'][i][6])) for i in range(n)]); oc = np.argsort(cls, kind='stable'); cs = cls[oc]; b0 = np.r_[0, np.flatnonzero(np.diff(cs)) + 1]; b1 = np.r_[b0[1:], n]
    cm = {k: np.full(n, np.nan) for k in ('core_div_pct', 'step03_div_pct')}; nci = np.zeros(n, int)
    for s, e in zip(b0, b1):
        ix = oc[s:e]; ii = ix[inter[ix] & big[ix]]; nci[ix] = len(ii)
        if len(ii) >= 3:
            for k in cm: cm[k][ix] = np.nanmedian(M[k][ii])
    for side, sname in ((0, 'up'), (1, 'down')):
        for r in (1, 2, 3):
            m = big & (a['rank_end'] == r) & (a['side'] == side); mm = m & (nci >= 3); d1 = M['core_div_pct'][mm] - cm['core_div_pct'][mm]; d2 = M['step03_div_pct'][mm] - cm['step03_div_pct'][mm]; d2 = d2[~np.isnan(d2)]
            out['T2b'].append([G, sname, r, int(m.sum()), int(mm.sum()), f'{(nci[m] == 0).mean():.3f}', f'{np.median(d1):.2f}', f'{d1.mean():.2f}', f'{(d1 > 0).mean():.3f}', f'{sign_p(d1):.2e}', f'{np.median(d2):.2f}', f'{d2.mean():.2f}', f'{(d2 > 0).mean():.3f}'])
    # ---- T3 where in the tile (tenths)
    for lab, m in (('interior', big & inter), ('up rank 1', big & (a['rank_end'] == 1) & (a['side'] == 0)), ('down rank 1', big & (a['rank_end'] == 1) & (a['side'] == 1)), ('up rank 2', big & (a['rank_end'] == 2) & (a['side'] == 0)), ('down rank 2', big & (a['rank_end'] == 2) & (a['side'] == 1)),
                   ('window-edge tile, rank >= 2', big & (a['window_edge_tile'] == 1) & (a['rank_end'] >= 2))):
        for grp, mm in (('all boundary types', m),) + (tuple((b, m & (a['bt'] == BTI[b])) for b in BT) if 'rank 1' in lab else ()):
            if mm.sum() < 10: continue
            t = 100 * a['ten'][mm].sum(0) / (a['length'][mm].sum() / 10); out['T3'].append([G, lab, grp, int(mm.sum())] + [f'{x:.2f}' for x in t]); FIG[('ten', G, lab, grp)] = t
    # ---- T4 decomposition of the excess edits of rank 1-3 tiles (per tile, vs interior rate of the own segment)
    val = a['n_common'] >= 0; ctl = big & val & (a['rank_end'] >= 4) & (a['rank_end'] <= 6)
    cats = ('n_common', 'n_rankshared', 'n_rare_elsewhere', 'n_private')
    for side, sname in ((0, 'up'), (1, 'down')):
        base = {k: 100 * a[k][ctl & (a['side'] == side)].sum() / a['core_len'][ctl & (a['side'] == side)].sum() for k in cats}
        for b, gm in GRP:
            for r in (1, 2, 3):
                m = big & val & (a['rank_end'] == r) & (a['side'] == side) & gm
                if m.sum() < 10: continue
                ln = a['length'][m].sum(); cl = a['core_len'][m].sum(); exp_rate = np.nansum(im['total_div_pct'][m] * a['length'][m]) / ln
                tot = 100 * a['d_total'][m].sum() / ln; tail = 100 * dtailb[m].sum() / ln; othertail = 100 * (a['d_tail5'][m].sum() + a['d_tail3'][m].sum() - dtailb[m].sum()) / ln
                cm = ctl & (a['side'] == side) & np.isin(segidx, segidx[m]); base = {k: 100 * a[k][cm].sum() / max(a['core_len'][cm].sum(), 1) for k in cats}      # control = rank 4-6 tiles of the same segments, same side
                comp = {k: 100 * (a[k][m].sum() / cl - base[k] / 100) * cl / ln for k in cats}; exc = tot - exp_rate; s = tail + sum(comp.values())
                exc = s; exp_rate = tot - s; row = [G, b, sname, r, int(m.sum()), f'{tot:.2f}', f'{exp_rate:.2f}', f'{exc:.2f}', f'{tail:.2f}', f'{othertail:.2f}'] + [f'{comp[k]:.2f}' for k in cats]
                row += [f'{100 * x / s:.0f}' if s > 0 else 'NA' for x in [tail] + [comp[k] for k in cats]]
                out['T4'].append(row)
                if r == 1: FIG[('dec', G, b, sname)] = [tail] + [comp[k] for k in cats]
    # measures: step-03 divergence, circular projection (old / tie-fixed), copy-end repair, frame-free; rank 1-3 vs tested interior tiles
    pm = big & (a['dp'] >= 0); refi = pm & inter
    for lab, col in (('step-03 divergence (100 - identity), %', s3), ('circular projection, old (denovo_final.project), differences per 100 bp of unit', 100 * a['dpo'] / L), ('circular projection, tie-fixed (satutils.seq.project), per 100 bp', 100 * a['dp'] / L),
                     ('copy-end repair (project_anchored), per 100 bp', 100 * a['da'] / L), ('frame-free edits, per 100 bp of tile', tdiv), ('frame-free edits without flank inside the tile (core), per 100 bp', cdiv)):
        for side, sname in ((0, 'up'), (1, 'down')):
            for r in (1, 2, 3):
                m = pm & (a['rank_end'] == r) & (a['side'] == side)
                out['T4'].append([G, 'MEASURE: ' + lab, sname, r, int(m.sum()), f'{np.nanmean(col[m]):.2f}', f'{np.nanmean(col[refi]):.2f}', f'{np.nanmean(col[m]) - np.nanmean(col[refi]):.2f}', f'median {np.nanmedian(col[m]):.2f} vs {np.nanmedian(col[refi]):.2f}', f'anchored {np.mean(a["ok"][m] == 1):.2f} vs {np.mean(a["ok"][refi] == 1):.2f}'] + [''] * 9)
                if r == 1: FIG[('meas', G, lab, sname)] = np.nanmean(col[m]) - np.nanmean(col[refi])
    # ---- T5 consequences
    r1 = a['rank_end'] == 1; r2 = a['rank_end'] == 2; multi = a['seg_n'] >= 2
    dev = (cdiv - im['core_div_pct'] >= 2.0)
    rowsC = [('tiles in segments (complex families, in catalogue runs, homologous to the reference)', np.ones(n, bool)), ('tiles in segments of >= 8 tiles', big), ('rank-1 tiles (segments of >= 2 tiles)', r1 & multi), ('rank-2 tiles (segments of >= 4 tiles)', r2 & (a['seg_n'] >= 4)),
             ('single-tile segments', a['seg_n'] == 1), ('tiles with flank inside (non-homologous tail >= 8 bp)', (a['tail5'] + a['tail3']) > 0), ('  of which rank 1', ((a['tail5'] + a['tail3']) > 0) & r1), ('tiles not in frame (length or phase off, or tail)', a['in_frame'] == 0),
             ('  of which rank 1', (a['in_frame'] == 0) & r1), ('tiles on a step-03 window edge', a['window_edge_tile'] == 1), ('rank-1 tiles >= 2 points more diverged (core) than the interior of their segment (segments >= 8)', big & r1 & dev),
             ('rank-2 tiles >= 2 points more diverged', big & r2 & dev), ('rank-3 tiles >= 2 points more diverged', big & (a['rank_end'] == 3) & dev), ('interior tiles >= 2 points more diverged than their interior median', big & inter & dev),
             ('rank-1 tiles, step-03 identity >= 80 and complete (enter mutation / variant scripts)', r1 & multi & (a['idn'] >= 80) & (a['trunc'] == 0)), ('all tiles, step-03 identity >= 80 and complete', (a['idn'] >= 80) & (a['trunc'] == 0))]
    for lab, m in rowsC: out['T5'].append([G, lab, int(m.sum()), int(a['length'][m].sum()), f'{100 * m.sum() / n:.2f}'])
    # enrichment among the most deviant tiles of each (array, family) with >= 50 tiles: top 5 % by frame-free edits per bp and by old projection
    for lab, score, base in (('top 5 % by frame-free edits per bp', tdiv, np.ones(n, bool)), ('top 5 % by step-03 divergence, tiles complete and identity >= 80 only', s3, (a['idn'] >= 80) & (a['trunc'] == 0))):
        tot = top = 0; e = collections.Counter(); cnt = collections.Counter(); oaf = np.argsort(a['af'], kind='stable'); afs = a['af'][oaf]; bs = np.r_[0, np.flatnonzero(np.diff(afs)) + 1]; be = np.r_[bs[1:], n]
        for s, e_ in zip(bs, be):
            ix = oaf[s:e_]; ix = ix[base[ix] & ~np.isnan(score[ix])]
            if len(ix) < 50: continue
            k = max(1, len(ix) // 20); t = ix[np.argsort(-score[ix])[:k]]; tot += len(ix); top += k
            for nm, mk in (('rank 1', r1), ('rank 2', r2), ('window-edge tile', a['window_edge_tile'] == 1), ('rank 1-2 or window edge', r1 | r2 | (a['window_edge_tile'] == 1))): e[nm] += int(mk[t].sum()); cnt[nm] += int(mk[ix].sum())
        for nm in e: out['T5'].append([G, f'{lab}: {nm} among the top tiles (observed / expected at random); arrays x families with >= 50 tiles', e[nm], f'{top * cnt[nm] / max(tot, 1):.1f}', f'{100 * e[nm] / max(top, 1):.1f} % of {top} top tiles vs {100 * cnt[nm] / max(tot, 1):.1f} % of all'])
    # ---- T6 window-edge tiles inside segments
    we = big & (a['window_edge_tile'] == 1) & (a['rank_end'] >= 2); nw = big & (a['window_edge_tile'] == 0) & inter
    for lab, m in (('window-edge tiles (rank >= 2)', we), ('interior tiles not on a window edge', nw), ('rank-1 tiles at a window_edge boundary', big & r1 & (a['bt'] == BTI['window_edge']))):
        if m.sum(): out['T6'].append([G, lab, int(m.sum()), f'{np.nanmedian(s3[m]):.2f}', f'{np.nanmean(s3[m]):.2f}', f'{np.nanmedian(cdiv[m]):.2f}', f'{np.nanmean(cdiv[m]):.2f}', f'{a["trunc"][m].mean():.3f}', f'{np.median(lenr[m]):.3f}', f'{np.mean(a["in_frame"][m] == 0):.3f}'])
    # ---- flag table + detectors
    segs = {}
    for r in csv.DictReader(open(f'{D}/p5_segments_{G}.tsv'), delimiter='\t'): segs[(r['segment_id'], r['segment_end'])] = r
    with open(f'{D}/p5_flag_table_{G}.tsv', 'w', newline='\n') as fh:
        fh.write('genome\tchrom\tstart0\tend\tarray_id\tmonomer_id\tfamily\tletter\tmonomer_class\tsegment_id\tseg_n\trank_up\trank_down\trank_end\tnearer_end\tboundary_type\twindow_edge_tile\tin_frame\tframe_problem\ttail5_bp\ttail3_bp\tcore_div_pct\tinterior_median_core_div_pct\ttreatment\n')
        dO = open(f'{D}/detector_out_of_frame_copy.tsv', 'a', newline='\n')
        for i in range(n):
            ch, end, aid, mid, fam, sid, cls, let = a['keys'][i]; fp_ = []
            if a['tail5'][i] or a['tail3'][i]: fp_.append('flank_inside')
            if lenr[i] < 0.97 and abs(a['length'][i] - L[i]) > 2: fp_.append('partial')
            elif lenr[i] > 1.03 and abs(a['length'][i] - L[i]) > 2: fp_.append('extended')
            if not a['in_frame'][i] and not fp_: fp_.append('shifted_phase')
            re_ = a['rank_end'][i]; single = a['seg_n'][i] == 1
            tr = 'single_tile_segment: no context, exclude from rates' if single else 'exclude: flank inside the tile (or use the core only)' if 'flank_inside' in fp_ else 'exclude from per-position rates and variants (boundary tile)' if re_ == 1 else \
                 'treat apart: second tile from a boundary' if re_ == 2 else 're-cut before use (tiling window edge)' if a['window_edge_tile'][i] else 're-cut before use (not in frame)' if not a['in_frame'][i] else 'ok'
            fh.write('\t'.join(map(str, [G, ch, a['start0'][i], end, aid, mid, fam, let, cls, sid, a['seg_n'][i], a['rank_up'][i], a['rank_down'][i], re_, 'up' if a['side'][i] == 0 else 'down', BT[a['bt'][i]], a['window_edge_tile'][i], a['in_frame'][i], '+'.join(fp_) or 'none',
                                         a['tail5'][i], a['tail3'][i], f'{cdiv[i]:.2f}', '' if np.isnan(im['core_div_pct'][i]) else f'{im["core_div_pct"][i]:.2f}', tr])) + '\n')
            if not a['in_frame'][i] and not single:
                dO.write('\t'.join(map(str, pu.detector_row('out_of_frame_copy', G, aid, ch, a['start0'][i], end, '+'.join(fp_), 1, f'{lenr[i]:.3f}', 'clear' if ('flank_inside' in fp_ or abs(lenr[i] - 1) > 0.1) else 'weak',
                         dict(length=a['length'][i], unit=L[i], tail5=a['tail5'][i], tail3=a['tail3'][i], core_div_pct=f'{cdiv[i]:.2f}', step03_identity=a['idn'][i], window_edge=a['window_edge_tile'][i]), mid, fam, sid, re_, BT[a['bt'][i]]))) + '\n')
        dO.close()
    # detector: run-end copy (one row per segment end, segments >= 8 tiles)
    dR = open(f'{D}/detector_run_end_copy.tsv', 'a', newline='\n'); dS = open(f'{D}/detector_boundary_monomer_copied_with_unit.tsv', 'a', newline='\n'); dE = open(f'{D}/detector_degenerate_monomer_beyond_run_end.tsv', 'a', newline='\n'); dW = open(f'{D}/detector_window_edge_tile.tsv', 'a', newline='\n')
    agg = collections.defaultdict(lambda: collections.Counter())
    for s, e in zip(st, en):
        sid = a['keys'][s][5]; aid = a['keys'][s][2]; fam = a['keys'][s][4]; ch = a['keys'][s][0]
        for side, sname in ((0, 'up'), (1, 'down')):
            sr = segs.get((sid, sname))
            if sr is None: continue
            if int(sr['extension_outside_bp']) >= 0.5 * int(sr['ref_len']) and e - s >= 2:
                dE.write('\t'.join(map(str, pu.detector_row('degenerate_monomer_beyond_run_end', G, aid, ch, sr['start0'], sr['end'], sr['boundary'], 1, f'{int(sr["extension_outside_bp"]) / int(sr["ref_len"]):.2f}', 'clear' if int(sr['extension_outside_bp']) >= int(sr['ref_len']) else 'weak',
                         dict(extension_bp=sr['extension_outside_bp'], unit=sr['ref_len'], seg_n=sr['seg_n']), sid, fam, sname))) + '\n')
            if e - s < MINN: continue
            i1 = s if side == 0 else e - 1; idx = [s, s + 1, s + 2] if side == 0 else [e - 1, e - 2, e - 3]
            if a['side'][i1] != side: continue
            ex = [cdiv[i] - im['core_div_pct'][i] for i in idx]; ndev = sum(1 for x in ex if x >= 2.0); t = int(tailb[i1])
            item = 'flank_inside_end_tile' if t else 'deviant_end_tile' if ex[0] >= 2 else 'end_tile_like_interior'
            dR.write('\t'.join(map(str, pu.detector_row('run_end_copy', G, aid, ch, a['start0'][i1], a['keys'][i1][1], item, ndev, f'{ex[0]:.2f}', 'clear' if (t or ex[0] >= 5) else 'weak' if ex[0] >= 2 else 'none',
                     dict(excess_rank1=f'{ex[0]:.2f}', excess_rank2=f'{ex[1]:.2f}', excess_rank3=f'{ex[2]:.2f}', interior_median=f'{im["core_div_pct"][i1]:.2f}', tail_bp=t, step03_identity=a['idn'][i1], in_frame=a['in_frame'][i1], rankshared=a['n_rankshared'][i1], private=a['n_private'][i1], extension_bp=sr['extension_outside_bp']),
                     sid, fam, sname, sr['boundary'], e - s, a['keys'][i1][3]))) + '\n')
            if a['n_common'][i1] >= 0:
                c = agg[(aid, fam, ch, sname)]; c['ends'] += 1; c['shared'] += int(a['n_rankshared'][i1]); c['private'] += int(a['n_private'][i1]); c['rare'] += int(a['n_rare_elsewhere'][i1]); c['common'] += int(a['n_common'][i1]); c['with_shared'] += int(a['n_rankshared'][i1] >= 3)
                c['s0'] = min(c['s0'] or 10**12, int(sr['start0'])); c['e0'] = max(c['e0'], int(sr['end'])); c['dev'] += int(ex[0] >= 2)
    for (aid, fam, ch, sname), c in agg.items():
        if c['ends'] < 2: continue
        ne = c['shared'] + c['private'] + c['rare']; sh = c['shared'] / ne if ne else 0.0
        item = 'boundary_monomer_shared' if (c['with_shared'] >= 2 and sh >= 0.5) else 'private_changes_only' if ne and sh < 0.2 else 'mixed_or_none'
        dS.write('\t'.join(map(str, pu.detector_row('boundary_monomer_copied_with_unit', G, aid, ch, c['s0'], c['e0'], item, c['with_shared'], f'{sh:.3f}', 'clear' if (c['with_shared'] >= 3 and sh >= 0.5) else 'weak',
                 dict(ends=c['ends'], ends_with_3_shared_states=c['with_shared'], shared_states=c['shared'], rare_elsewhere=c['rare'], private=c['private'], interior_variant_states=c['common'], deviant_ends=c['dev']), fam, sname))) + '\n')
    oaf = np.argsort(a['af'], kind='stable'); afs = a['af'][oaf]; bs = np.r_[0, np.flatnonzero(np.diff(afs)) + 1]; be = np.r_[bs[1:], n]
    for s, e in zip(bs, be):
        ix = oaf[s:e]; w = ix[a['window_edge_tile'][ix] == 1]
        if not len(w): continue
        aid, fam = a['afname'][int(afs[s])]; nw_ = ix[a['window_edge_tile'][ix] == 0]
        dW.write('\t'.join(map(str, pu.detector_row('window_edge_tile', G, aid, a['keys'][ix[0]][0], int(a['start0'][ix].min()), max(int(a['keys'][i][1]) for i in ix), 'step03_tiling_window_edge', len(w), f'{len(w) / len(ix):.4f}', 'clear',
                 dict(step03_identity_edge=f'{np.nanmean(a["idn"][w]):.1f}', step03_identity_other=f'{np.nanmean(a["idn"][nw_]):.1f}' if len(nw_) else 'NA', core_div_edge=f'{np.mean(cdiv[w]):.2f}', core_div_other=f'{np.mean(cdiv[nw_]):.2f}' if len(nw_) else 'NA', truncated_share=f'{a["trunc"][w].mean():.2f}'), fam))) + '\n')
    for x in (dR, dS, dE, dW): x.close()
    del a
H = {'T1': ['genome', 'end', 'rank', 'n_tiles', 'core_div_median', 'core_div_mean', 'total_div_median', 'total_div_mean', 'step03_div_median', 'step03_div_mean', 'truncated_share', 'out_of_frame_share', 'length_ratio_median', 'share_with_flank_inside', 'core_div_minus_interior_median_mean', 'step03_div_minus_interior_median_mean'],
     'T2': ['genome', 'boundary_type', 'end', 'rank', 'n_tiles'] + [f'{k}_{x}' for k in ('core_div', 'total_div', 'step03_div') for x in ('excess_median', 'excess_mean', 'share_above_interior', 'sign_test_p', 'tile_minus_segment_mean', 'shuffle_null_97.5pct', 'shuffle_p')] + ['truncated_share', 'truncated_share_interior', 'out_of_frame_share', 'out_of_frame_share_interior', 'share_flank_inside_boundary_side', 'median_flank_bp', 'length_ratio_median'],
     'T2b': ['genome', 'end', 'rank', 'n_tiles', 'n_tiles_with_>=3_interior_tiles_of_the_same_class', 'share_of_tiles_whose_class_has_no_interior_tile', 'core_div_excess_median', 'core_div_excess_mean', 'share_above_class_interior', 'sign_test_p', 'step03_div_excess_median', 'step03_div_excess_mean', 'step03_share_above'],
     'T3': ['genome', 'tiles', 'boundary_type', 'n_tiles'] + [f'edits_per_100bp_tenth{i}' for i in range(1, 11)],
     'T4': ['genome', 'boundary_type_or_measure', 'end', 'rank', 'n_tiles', 'edits_per_100bp', 'expected_from_interior', 'excess', 'flank_inside_boundary_side', 'tail_other_side', 'excess_interior_variant_states', 'excess_states_shared_with_same_rank_other_segments', 'excess_rare_elsewhere', 'excess_private', 'pct_flank', 'pct_interior_variant', 'pct_shared_boundary', 'pct_rare_elsewhere', 'pct_private'],
     'T5': ['genome', 'item', 'tiles_or_observed', 'bp_or_expected', 'pct_of_tiles_or_note'],
     'T6': ['genome', 'tiles', 'n', 'step03_div_median', 'step03_div_mean', 'core_div_median', 'core_div_mean', 'truncated_share', 'length_ratio_median', 'out_of_frame_share']}
names = {'T1': 'T1_by_rank', 'T2': 'T2_by_boundary', 'T2b': 'T2b_same_class', 'T3': 'T3_position_in_tile', 'T4': 'T4_decomposition', 'T5': 'T5_consequences', 'T6': 'T6_window_edge'}
for k, rows in out.items():
    with open(f'{D}/{names[k]}.tsv', 'w', newline='\n') as fh:
        fh.write('\t'.join(H[k]) + '\n')
        for r in rows: fh.write('\t'.join(map(str, r)) + '\n')
import pickle; pickle.dump(FIG, open(f'{D}/p5_fig_numbers.pkl', 'wb'))
print('tables written')
