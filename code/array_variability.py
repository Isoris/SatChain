#!/usr/bin/env python3
"""array_variability.py (2026-11-17, round 2): variability of every PART of the composite unit, per unit shape, and LOCAL BLOCKS of
consecutive units that are alike.

ANNOTATION LAYER (measured quantities only); reads <dir>/loci.tsv, features.tsv, profile_parts.tsv (optional) and the genome FASTA by
offset; uses the unit grammar of array_levels.py. Loci with >= MIN_UNITS composite units without gap are analysed.
PART VARIABILITY, per locus x unit type x part slot (slot = the n-th occurrence of a part token in the unit, read along the satellite
+ strand): presence (share of the units of that type carrying the slot), length (median, IQR, robust CV = 1.4826 MAD / median),
orientation consistency (share of the occurrences of that part name on its modal strand), SEQUENCE variability between units (share of
the distinct forward K-mers of each occurrence found in the reference occurrence = the one of median length; median and minimum over
occurrences) and a POSITION-WISE profile: along the reference occurrence, the share of the other occurrences that hold the K-mer starting
at each position, averaged in NBIN bins from the start to the end of the part (conserved stretches near 1, variable stretches low).
LOCAL BLOCKS: consecutive units are 'alike' when they have the same unit type, the same main letter of the satellite block, the same
strand, and their spacers share >= BLOCK_MIN_SIM of their K-mers. A block = a maximal stretch of alike units. Null: the order of the
units is shuffled (type and letter labels), giving the number of blocks expected without local order. Each boundary is described: what
changes (unit type, letter, subfamily, strand, spacer similarity) and whether an assembly gap lies at it.
usage: python -E -P array_variability.py <dir> [--func F:/data/fClaHyb_func_annotation_v1.0]
"""
import os as _os5, sys as _sys5; _sys5.path.insert(0, _os5.path.dirname(_os5.path.abspath(__file__))); import sc5   # v5.0: genomes and paths from config
import sys, os, csv, argparse, collections, random, datetime
import numpy as np
csv.field_size_limit(1 << 30)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import array_levels as AL
TH = dict(GEOM_TOL=AL.GEOM_TOL, MIN_UNITS=4, K=11, NBIN=10, MAX_OCC=40, MAX_PART_BP=30000, MIN_PART_BP=60, BLOCK_MIN_SIM=0.80, NULL_PERM=200)
LUT = np.full(256, 255, dtype=np.uint8)
for _i, _ch in enumerate(b'ACGT'): LUT[_ch] = _i; LUT[_ch + 32] = _i
BCOMP = bytes.maketrans(b'ACGTacgt', b'TGCAtgca')
def rd(p): return list(csv.DictReader(open(p, newline=''), delimiter='\t'))
def wr(path, rows, cols=None):
    if cols is None:                                                    # union of the keys, in order of first appearance (rows may differ)
        cols = []
        for r in rows:
            for k in r:
                if k not in cols: cols.append(k)
        cols = cols or ['empty']
    with open(path, 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(cols)
        for r in rows: w.writerow([r.get(c, '') for c in cols])


class Fasta:
    def __init__(self, p):
        self.fh = open(p, 'rb'); self.idx = {l.split()[0]: tuple(map(int, l.split()[1:5])) for l in open(p + '.fai')}
    def get(self, c, a, b):
        L, off, lb, lby = self.idx[c]; a = max(0, a); b = min(L, b); self.fh.seek(off + (a // lb) * lby + a % lb)
        return self.fh.read((b - a) + ((b - a) // lb + 2) * (lby - lb)).replace(b'\n', b'').replace(b'\r', b'')[:b - a]


def codes(seq, k):
    """forward k-mer code per position (-1 where a base is not ACGT)"""
    s = LUT[np.frombuffer(seq, dtype=np.uint8)]; n = len(s) - k + 1
    if n <= 0: return np.zeros(0, dtype=np.int64)
    bad = np.convolve((s == 255).astype(np.int32), np.ones(k, dtype=np.int32), 'valid') > 0; f = np.zeros(n, dtype=np.int64); s64 = np.where(s == 255, 0, s).astype(np.int64)
    for j in range(k): f = (f << 2) | s64[j:j + n]
    f[bad] = -1; return f


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0]); ap.add_argument('dir'); ap.add_argument('--func', default=sc5.path('func_root', '')); a = ap.parse_args(); D = a.dir; rng = random.Random(1); K = TH['K']
    LOC = rd(os.path.join(D, 'loci.tsv')); FE = collections.defaultdict(list)
    for f in rd(os.path.join(D, 'features.tsv')): FE[(f['genome'], f['locus_id'])].append(f)
    for v in FE.values(): v.sort(key=lambda f: int(f['order']))
    EX = AL.load_parts(D); fas = {}; PV, BL, BD, SM = [], [], [], []; GT = []; GSH = collections.defaultdict(list)
    for m in LOC:
        k = (m['genome'], m['locus_id']); G = m['genome']; r = AL.analyse(m, FE[k], AL.TH, rng, 0, full=False, extra=EX.get(k, ())); good = r['good']
        if r['units']:                                                  # geometry types of every locus with units (all classes)
            gl, gt = AL.geometry_types(r['units']); st = []
            for lab_ in gl:
                if st and st[-1][0] == lab_: st[-1][1] += 1
                else: st.append([lab_, 1])
            for gname, (key, n) in gt.items():
                GT.append(dict(genome=G, chrom=m['chrom'], locus_id=m['locus_id'], arch_class=m['arch_class'], candidate_centromere_array=m['candidate_centromere_array'], geometry=gname, n_units=n, share_of_units=round(n / max(1, len(good)), 3),
                               stretches=sum(1 for l_, _ in st if l_ == gname), longest_stretch_units=max((c_ for l_, c_ in st if l_ == gname), default=0), n_parts=len(key), geometry_string=AL.geometry_text(key)))
                if n >= 2: GSH[(G, AL.geometry_text(key))].append((m['locus_id'], m['chrom'], n, m['arch_class'], m['candidate_centromere_array']))
        if len(good) < TH['MIN_UNITS']: continue
        if G not in fas: fas[G] = Fasta(__import__('satpaths').genome_fasta(a.func, G))
        minus = m['strand_major'] == '-'; c = m['chrom']; base = dict(genome=G, chrom=c, locus_id=m['locus_id'], arch_class=m['arch_class'], candidate_centromere_array=m['candidate_centromere_array'])
        def seq(a_, b_):
            s = fas[G].get(c, a_, b_); return s.translate(BCOMP)[::-1] if minus else s
        # part slots per unit type
        for t, us in sorted(r['types'].items(), key=lambda z: int(z[0][1:])):
            slots = collections.defaultdict(list); names = collections.defaultdict(collections.Counter)
            for u in us:
                seen = collections.Counter()
                for pos, x in enumerate(u['items']):
                    seen[x['tok']] += 1; slots[(x['tok'], seen[x['tok']])].append((x, pos)); names[x['name']][x['rs']] += 1
            for (tok, occ), v in sorted(slots.items(), key=lambda z: float(np.median([p for _, p in z[1]]))):
                x0 = v[0][0]; bp = np.array([x['bp'] for x, _ in v], dtype=float); med = float(np.median(bp)); mad = 1.4826 * float(np.median(np.abs(bp - med))); nm = names[x0['name']]
                row = dict(base, unit_type=t, units_of_type=len(us), part=tok, occurrence_in_unit=occ, kind=x0['kind'], feature_class=x0['cls'][:80], position_in_unit_median=float(np.median([p for _, p in v])) + 1,
                           presence_share=round(len(v) / len(us), 3), bp_median=int(med), bp_IQR='%d-%d' % (np.percentile(bp, 25), np.percentile(bp, 75)), bp_robust_CV=round(mad / med, 3) if med else '',
                           orientation_consistency=round(max(nm.values()) / sum(nm.values()), 3), modal_strand_relative_to_satellite=nm.most_common(1)[0][0])
                if x0['kind'] != 'GAP' and TH['MIN_PART_BP'] <= med <= TH['MAX_PART_BP'] and len(v) >= 3:
                    vv = sorted(v, key=lambda z: z[0]['a'])[::max(1, len(v) // TH['MAX_OCC'])][:TH['MAX_OCC']]; ref = sorted(vv, key=lambda z: (z[0]['bp'], z[0]['a']))[len(vv) // 2][0]
                    rc_ = codes(seq(ref['a'], ref['b']), K); ok = rc_ >= 0; cont = []; hit = np.zeros(len(rc_), dtype=float); no = 0
                    rset = np.unique(rc_[ok])
                    for x, _ in vv:
                        if x is ref: continue
                        q = np.unique(codes(seq(x['a'], x['b']), K)); q = q[q >= 0]
                        if not len(q) or not len(rset): continue
                        cont.append(len(np.intersect1d(q, rset, assume_unique=True)) / min(len(q), len(rset))); hit += np.isin(rc_, q); no += 1
                    if no:
                        prof = hit / no; prof[~ok] = np.nan; bins = np.array_split(prof, TH['NBIN']); pb = [float(np.nanmean(b)) if len(b) and np.isfinite(b).any() else float('nan') for b in bins]
                        row.update(occurrences_compared=no + 1, kmer_shared_with_reference_median=round(float(np.median(cont)), 3), kmer_shared_with_reference_min=round(float(np.min(cont)), 3),
                                   position_profile_start_to_end=';'.join('%.2f' % x if x == x else 'NA' for x in pb), most_variable_tenth=int(np.nanargmin(pb)) + 1 if np.isfinite(pb).any() else '',
                                   most_variable_tenth_value=round(float(np.nanmin(pb)), 3) if np.isfinite(pb).any() else '', reference_occurrence=f"{c}:{ref['a'] + 1}-{ref['b']}")
                PV.append(row)
        # local blocks of alike consecutive units
        U = r['units']; lab = []; spc = []
        for u in U:
            anc = u['items'][0]; d = AL.det(anc['run']) if 'run' in anc else {}
            lab.append((u['type'], d.get('letter', anc['name']), anc['name'], anc['rs']))
            a_ = min(x['a'] for x in u['items'][1:]) if len(u['items']) > 1 else None; b_ = max(x['b'] for x in u['items'][1:]) if len(u['items']) > 1 else None
            q = np.unique(codes(seq(a_, b_), K)) if (a_ is not None and b_ - a_ <= 60000 and not u['gap']) else np.zeros(0, dtype=np.int64); spc.append(q[q >= 0])
        sim = []
        for i in range(len(U) - 1):
            x, y = spc[i], spc[i + 1]; sim.append(len(np.intersect1d(x, y, assume_unique=True)) / min(len(x), len(y)) if len(x) and len(y) else float('nan'))
        cut = []; why = []
        for i in range(len(U) - 1):
            w = []
            if lab[i][0] != lab[i + 1][0]: w.append('unit type %s -> %s' % (lab[i][0], lab[i + 1][0]))
            if lab[i][1] != lab[i + 1][1]: w.append('main letter %s -> %s' % (lab[i][1], lab[i + 1][1]))
            if lab[i][2] != lab[i + 1][2]: w.append('subfamily %s -> %s' % (lab[i][2], lab[i + 1][2]))
            if lab[i][3] != lab[i + 1][3]: w.append('strand %s -> %s' % (lab[i][3], lab[i + 1][3]))
            if sim[i] == sim[i] and sim[i] < TH['BLOCK_MIN_SIM']: w.append('spacer similarity %.2f' % sim[i])
            cut.append(bool(w)); why.append(w)
        blocks = []; s0 = 0
        for i in range(len(U)):
            if i == len(U) - 1 or cut[i]: blocks.append((s0, i)); s0 = i + 1
        def nblocks(L): return 1 + sum(L[i][:2] != L[i + 1][:2] for i in range(len(L) - 1))
        obs = nblocks(lab); nul = []
        for _ in range(TH['NULL_PERM']): sh = lab[:]; rng.shuffle(sh); nul.append(nblocks(sh))
        z = (obs - float(np.mean(nul))) / (float(np.std(nul)) or 1.0)
        for bi, (i0, i1) in enumerate(blocks, 1):
            us = U[i0:i1 + 1]; ub = [u['bp'] for u in us if not u['gap']]; lets = collections.Counter(l[1] for l in lab[i0:i1 + 1]); ss = [x for x in sim[i0:i1] if x == x]
            ga = [min(x['a'] for x in u['items']) for u in us]; gb = [max(x['b'] for x in u['items']) for u in us]
            BL.append(dict(base, block=bi, n_blocks=len(blocks), first_unit=i0 + 1, last_unit=i1 + 1, n_units=len(us), start0=min(ga), end=max(gb), unit_types=';'.join(f'{k_}:{n}' for k_, n in collections.Counter(l[0] for l in lab[i0:i1 + 1]).most_common()),
                           satellite_subfamily=';'.join(sorted({l[2] for l in lab[i0:i1 + 1]})), main_letters=';'.join(f'{k_}:{n}' for k_, n in lets.most_common(6)), strand=';'.join(sorted({l[3] for l in lab[i0:i1 + 1]})),
                           unit_bp_median=int(np.median(ub)) if ub else '', unit_bp_robust_CV=round(1.4826 * float(np.median(np.abs(np.array(ub) - np.median(ub)))) / float(np.median(ub)), 3) if len(ub) > 1 else '',
                           spacer_similarity_between_neighbours_median=round(float(np.median(ss)), 3) if ss else ''))
        for i in range(len(U) - 1):
            if cut[i]:
                BD.append(dict(base, between_units=f'{i + 1}|{i + 2}', position_in_reading_bp=int(U[i + 1]['x0']), what_changes='; '.join(why[i]), unit_type_changes=int(lab[i][0] != lab[i + 1][0]), letter_changes=int(lab[i][1] != lab[i + 1][1]),
                               subfamily_changes=int(lab[i][2] != lab[i + 1][2]), strand_switch=int(lab[i][3] != lab[i + 1][3]), assembly_gap_at_boundary=int(U[i]['gap'] or U[i + 1]['gap']), spacer_similarity=round(sim[i], 3) if sim[i] == sim[i] else ''))
        SM.append(dict(base, n_units=len(U), n_blocks=len(blocks), largest_block_units=max(i1 - i0 + 1 for i0, i1 in blocks), blocks_by_type_and_letter=obs, blocks_shuffled_order_mean=round(float(np.mean(nul)), 2), z=round(z, 2),
                       local_order=('units of a kind are grouped locally' if z <= -3 else ('no local grouping detected' if abs(z) < 3 else 'kinds alternate more than chance')) if len(set(l[:2] for l in lab)) > 1 else 'one kind of unit',
                       boundaries=sum(cut), boundaries_with_strand_switch=sum(1 for i in range(len(cut)) if cut[i] and lab[i][3] != lab[i + 1][3]), boundaries_with_assembly_gap=sum(1 for i in range(len(cut)) if cut[i] and (U[i]['gap'] or U[i + 1]['gap'])),
                       boundaries_with_subfamily_change=sum(1 for i in range(len(cut)) if cut[i] and lab[i][2] != lab[i + 1][2]), boundaries_with_letter_change=sum(1 for i in range(len(cut)) if cut[i] and lab[i][1] != lab[i + 1][1]),
                       boundaries_spacer_similarity_only=sum(1 for i in range(len(cut)) if cut[i] and all(w.startswith('spacer') for w in why[i])), spacer_similarity_neighbours_median=round(float(np.nanmedian(sim)), 3) if len(sim) and np.isfinite(sim).any() else ''))
    wr(os.path.join(D, 'part_variability.tsv'), PV); wr(os.path.join(D, 'unit_blocks.tsv'), BL); wr(os.path.join(D, 'unit_block_boundaries.tsv'), BD); wr(os.path.join(D, 'unit_blocks_summary.tsv'), SM)
    wr(os.path.join(D, 'geometry_types.tsv'), GT)
    wr(os.path.join(D, 'geometry_shared_across_loci.tsv'), sorted((dict(genome=g, geometry_string=s_, n_loci=len(v), n_chromosomes=len({x[1] for x in v}), units_total=sum(x[2] for x in v), candidate_centromere_loci=sum(1 for x in v if x[4] == '1'),
                                                                        classes=';'.join(f'{k_}:{n_}' for k_, n_ in collections.Counter(x[3] for x in v).most_common()), loci=';'.join(f'{x[0]}({x[2]})' for x in v)) for (g, s_), v in GSH.items() if len(v) >= 2),
                                                                  key=lambda r_: (r_['genome'], -r_['n_loci'], -r_['units_total'])))
    wr(os.path.join(D, 'variability_thresholds.tsv'), [dict(threshold=k, value=v) for k, v in TH.items()])
    print('loci', len(SM), 'part slots', len(PV), 'blocks', len(BL), 'boundaries', len(BD), datetime.datetime.now().strftime('%H:%M'))


if __name__ == '__main__':
    main()
