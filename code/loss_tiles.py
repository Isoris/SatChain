"""loss_tiles.py (2026-11-17, M095): stream the step-03 copy tables (existing + new) of one genome into a compact table without sequences.
Exact duplicate tiles (same array, start, end; StringDecomposer batch-overlap duplicates, CB01) are dropped as 56 / 59 do (higher identity kept).
out: work/tiles_<G>.npz. usage: loss_tiles.py <G>"""
import sys, os, numpy as np, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from loss_common import *
G = sys.argv[1]; A = a02(G); aid_ix = {a: i for i, a in enumerate(A)}
import array
TC = dict(arr='i', start='i', end='i', ident='f', complete='b', rev='b', cls='i', set='b', fam='i', sub='i', qc='b', second='f', ins='i', dele='i', phase='i', boundary='b', amb='b')
cls_ix = {}; cols = {k: array.array(t) for k, t in TC.items()}; ndup = 0; nrow = 0; fam_ix = {}; sub_ix = {}
for st, p in ((0, f'{V}/out/fClaHyb_{G}_satellites/03_monomer_copies.tsv'), (1, f'{V}/new03_{G}/03_monomer_copies.tsv')):
    with open(p, encoding='utf-8') as fh:
        h = fh.readline().rstrip('\n').split('\t'); ix = {k: i for i, k in enumerate(h)}; nf = len(h) - 1
        I = [ix[k] for k in ('array_id', 'genomic_start_0based', 'genomic_end', 'best_alignment_identity', 'complete_or_truncated', 'strand', 'monomer_class', 'family_id', 'subfamily_id',
                             'qc_flag', 'second_best_family_identity', 'insertions', 'deletions', 'phase_offset_bp', 'boundary_copy', 'strand_status')]
        prev = None
        for l in fh:
            f = l.split('\t', nf); nrow += 1
            a, s, e, idt, comp, strand, mc, fam, sub, qc, sb, ins, dele, ph, bc, ss = [f[i] for i in I]
            s = int(s); e = int(e)
            try: idt = float(idt)
            except ValueError: idt = 0.0
            key = (a, s, e)
            if key == prev:
                ndup += 1
                if idt > cols['ident'][-1]: cols['ident'][-1] = idt
                continue
            prev = key
            ck = (a, mc)
            if ck not in cls_ix: cls_ix[ck] = len(cls_ix)
            cols['arr'].append(aid_ix[a]); cols['start'].append(s); cols['end'].append(e); cols['ident'].append(idt); cols['complete'].append(comp == 'complete')
            cols['rev'].append(strand == '-'); cols['cls'].append(cls_ix[ck]); cols['set'].append(st)
            cols['fam'].append(fam_ix.setdefault(fam, len(fam_ix))); cols['sub'].append(sub_ix.setdefault(sub, len(sub_ix)))
            cols['qc'].append((1 if 'low_identity' in qc else 0) | (2 if 'SD_unreliable' in qc else 0) | (4 if 'overlap_trimmed' in qc else 0) | (8 if 'N_bases' in qc else 0))
            try: cols['second'].append(float(sb))
            except ValueError: cols['second'].append(-1.0)
            cols['ins'].append(int(ins)); cols['dele'].append(int(dele)); cols['phase'].append(int(ph) if ph != 'NA' else -1); cols['boundary'].append(bc == 'yes')
            cols['amb'].append(0 if ss == 'resolved' else 1 if ss == 'ambiguous' else 2)
dt = dict(arr='i4', start='i4', end='i4', ident='f4', complete='?', rev='?', cls='i4', set='i1', fam='i4', sub='i4', qc='i1', second='f4', ins='i4', dele='i4', phase='i4', boundary='?', amb='i1')
out = {k: np.array(v, dtype=dt[k]) for k, v in cols.items()}
out['arr_ids'] = np.array(list(A)); out['fam_names'] = np.array(list(fam_ix)); out['sub_names'] = np.array(list(sub_ix))
out['cls_names'] = np.array([a + '|' + c for a, c in cls_ix])
np.savez_compressed(f'{WORK}/tiles_{G}.npz', **out)
print(G, 'rows', nrow, 'dup dropped', ndup, 'tiles', len(out['arr']), 'classes', len(cls_ix), 'families', len(fam_ix))
