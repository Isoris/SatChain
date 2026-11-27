"""p5_extract.py (2026-11-17, pattern 5 'run-end copies'; exploratory annotation layer, reads only, edits no pipeline file).
What happens to monomers next to a boundary, genome-wide. One pass over the step-03 copy tables, array by array (streamed).
  TILE      = one row of 03_monomer_copies.tsv (out/ and new03_<G>/).
  SEGMENT   = maximal series of tiles that lie in the same catalogue run (run/cat59), carry the same complex family, have the same
              orientation on the genome and touch each other. Rank = position counted from a segment end (1 = the tile at the end),
              'up' / 'down' = upstream / downstream end in the satellite's own orientation (orientation of the reference below).
  REFERENCE = for each (array, family): the step-03 class consensus (denovo_final support.tsv) of the class most frequent among the
              interior-like tiles (3 touching tiles of the family on each side; all tiles in runs when fewer than 5 such tiles).
              Every tile of the (array, family) is aligned to it frame-free (tile = query, reference x k = target, edlib HW, both
              orientations), so a partial or shifted tile is NOT penalised: only bases that differ inside the tile count.
  per tile  : d_total (edits), non-homologous tails (5' / 3', X-drop: +1 match, -2 edit, tail >= 8 bp), d_core (edits outside tails),
              edits per tenth of the tile (5' -> 3'), reference phase of the first base, in_frame, step-03 identity / truncation,
              state classes of the core edits for tiles within 6 of an end (common in interior >= 5 %; shared with the tile at the
              same rank and side of ANOTHER segment of the array; rare elsewhere; private = in no other tile of the array),
              continues_beyond_nearer_end = 1 when sequence homologous to the reference (<= 33 % edits, X-drop) goes on for >= half a
              unit beyond the nearer segment end (the 'end' is then a change of label or a degenerate monomer, not the end of satellite),
              and for ranks <= 3 + every 10th tile the pipeline's circular projection (denovo_final.project) and the
              copy-end repair (project_anchored, neighbours as the pipeline gives them).
  per end   : boundary type (strand_switch, window_edge = step-03 5-kb tiling window, small_gap, catalogue_run_cut, assembly_gap,
              family_change, spacer -> recurrent / repeated twice / unique after flank clustering, array_edge), 100-bp flank, homology
              extension beyond the boundary, reference phase where homology stops, phase step across an interruption.
Outputs <out>/p5_copies_<G>.tsv, p5_segments_<G>.tsv, p5_posmap_<G>.tsv
usage: p5_extract.py <G> <out dir>"""
import sys, os, csv, re, bisect, collections, time
import numpy as np, edlib
V = (os.environ.get('SATCHAIN_ROOT') or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path.insert(0, os.path.join(V, 'code'))
import denovo_final as df
sys.path.insert(0, os.path.join(V, 'code', 'satutils_contrib'))
import p5_utils as pu
from satutils import seq as sq
align = pu.frame_free_align; xdrop_len = pu.xdrop_prefix; tails = pu.nonhomologous_tails
csv.field_size_limit(1 << 30)
G, OUT = sys.argv[1:3]; os.makedirs(OUT, exist_ok=True); t0 = time.time()
D = f'{V}/denovo_final_2026-11-17/{G}'; FA = f'F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_{G}/fClaHyb_{G}_genome'
MAXI = 100000; MINTAIL = 8; CIG = re.compile(r'(\d+)([=XID])'); COMP = str.maketrans('ACGTN', 'TGCAN'); rc = lambda s: s.translate(COMP)[::-1]
class Fasta:
    def __init__(s, p):
        s.fh = open(p, 'rb'); s.ix = {}
        for l in open(p + '.fai'):
            n, ln, off, lb, lw = l.split('\t')[:5]; s.ix[n] = (int(ln), int(off), int(lb), int(lw))
    def get(s, c, a, b):
        ln, off, lb, lw = s.ix[c]; a = max(0, a); b = min(ln, b)
        if b <= a: return ''
        s.fh.seek(off + a // lb * lw + a % lb); x = s.fh.read((b - a) + ((b - a) // lb + 2) * (lw - lb)).replace(b'\n', b'').replace(b'\r', b'')
        return x[:b - a].decode().upper()
fa = Fasta(f'{FA}/fClaHyb_{G}_LG.fa')
gaps = collections.defaultdict(list)
for l in open(f'{FA}/fClaHyb_{G}_LG.gaps.detgaps.bed'):
    c, a, b = l.split()[:3]
    if int(b) > int(a): gaps[c].append((int(a), int(b)))
def has_gap(c, a, b): return any(x < b and y > a for x, y in gaps.get(c, ()))
runs = collections.defaultdict(list)
for r in csv.DictReader(open(f'{V}/run/cat59/59_catalogue_{G}.tsv'), delimiter='\t'):
    runs[r['array_id']].append((int(r['start0']), int(r['end']), r['run_id'], r['family'], r['element_class'], r['putative_centromeric_array_L1']))
for v in runs.values(): v.sort()
inter = {}
for r in csv.DictReader(open(f'{V}/run/cat59/59e_interruptions_{G}.tsv'), delimiter='\t'): inter[(r['chrom'], int(r['start0']))] = (r['class'], r['top_TE_label'])
seqs = {}; cplx = set()
for r in csv.DictReader(open(f'{D}/support.tsv'), delimiter='\t'): seqs[(r['array_id'], r['monomer_class'])] = r['sequence'].upper()
for r in csv.DictReader(open(f'{D}/classes_families.tsv'), delimiter='\t'):
    if r['sequence_type'] == 'complex' and r['family'] != 'unsupported': cplx.add(r['family'])
print(G, 'runs', sum(len(v) for v in runs.values()), 'classes', len(seqs), 'complex families', len(cplx), flush=True)
def extension(chrom, b, gside, ref, sat_down):
    """homology beyond the boundary b on genomic side gside ('R' / 'L'): 30 bp inside + up to 500 bp outside, read inside -> outside"""
    L = len(ref); W = min(max(L, 60), 500)
    x = fa.get(chrom, b - 30, b + W) if gside == 'R' else rc(fa.get(chrom, b - W, b + 30))
    if len(x) < 40 or 'N' in x: return 0, x[10:110]
    r = ref if sat_down else rc(ref)        # x reads inside -> outside: along the reference at the downstream end, against it at the upstream end
    qd, _, _ = align(x, r); e = xdrop_len(qd) - 30
    return (e if e >= MINTAIL else 0), x[10:110]
HC = ['genome', 'chrom', 'start0', 'end', 'array_id', 'monomer_id', 'run_id', 'element_class', 'cen_L1', 'family', 'letter', 'monomer_class', 'ref_class', 'ref_len', 'segment_id', 'seg_n', 'orientation', 'pos_in_segment', 'rank_up', 'rank_down', 'rank_end', 'nearer_end', 'boundary_nearer', 'boundary_up', 'boundary_down',
      'step03_identity', 'complete_or_truncated', 'length', 'window_edge_tile', 'd_total', 'tail5', 'tail3', 'd_tail5', 'd_tail3', 'd_core', 'core_len', 'core_div_pct', 'phase', 'in_frame', 'edits_by_tenth', 'n_common', 'n_rankshared', 'n_rare_elsewhere', 'n_private', 'd_project', 'd_anchored', 'anchored_ok', 'd_project_old', 'continues_beyond_nearer_end']
HS = ['genome', 'segment_id', 'chrom', 'start0', 'end', 'array_id', 'run_id', 'family', 'ref_class', 'ref_len', 'seg_n', 'orientation', 'segment_end', 'genomic_side', 'boundary', 'boundary_detail', 'distance_to_next_same_family', 'next_segment', 'next_same_orientation', 'int_class_59e', 'int_TE_59e', 'has_assembly_gap', 'tail_inside_bp', 'extension_outside_bp', 'phase_homology_stop', 'phase_step_across', 'flank_cluster_size', 'flank_100bp']
fc = open(f'{OUT}/p5_copies_{G}.tsv', 'w', newline='\n'); fc.write('\t'.join(HC) + '\n'); fs = open(f'{OUT}/p5_segments_{G}.tsv', 'w', newline='\n'); fs.write('\t'.join(HS) + '\n')
fp = open(f'{OUT}/p5_posmap_{G}.tsv', 'w', newline='\n'); fp.write('genome\tarray_id\tfamily\tref_class\tref_len\tcategory\tn_tiles\tedits_per_ref_position\n')
NT = [0, 0, 0]
def process(aid, rows, I):
    rs = runs.get(aid)
    if not rs: return
    T = []
    for r in rows:
        try: idn = float(r[I['best_alignment_identity']])
        except ValueError: idn = float('nan')
        T.append(dict(s=int(r[I['genomic_start_0based']]), e=int(r[I['genomic_end']]), strand=r[I['strand']], fam=r[I['family_id']], letter=r[I['subfamily_id']], cls=r[I['monomer_class']], idn=idn, comp=r[I['complete_or_truncated']],
                      seq=r[I['sequence']].upper(), mid=r[I['monomer_id']], rel=int(r[I['array_relative_start']]), chrom=r[I['chrom']], run=None, seg=None))
    T.sort(key=lambda t: t['s']); chrom = T[0]['chrom']; a0 = T[0]['s'] - T[0]['rel']; st = [x[0] for x in rs]
    for k, t in enumerate(T):
        t['k'] = k; m = (t['s'] + t['e']) // 2; i = bisect.bisect_right(st, m) - 1
        if i >= 0 and m < rs[i][1]: t['run'] = rs[i]
        t['we'] = int((t['s'] - a0) % 5000 == 500 or (t['e'] - a0) % 5000 == 500)
    byf = collections.defaultdict(list)
    for t in T:
        if t['run'] and t['fam'] in cplx and len(t['seq']) >= 10 and 'N' not in t['seq']: byf[t['fam']].append(t)
    segs = []; REF = {}
    for f, tl in byf.items():
        if len(tl) < 4: continue
        ks = {t['k'] for t in tl}           # reference = the class most frequent among tiles with 3 touching same-family tiles on each side (interior-like); all tiles when fewer than 5 such
        deep = [t for t in tl if all((t['k'] + d) in ks for d in (-3, -2, -1, 1, 2, 3)) and T[t['k'] + 3]['e'] - T[t['k'] - 3]['s'] == sum(T[t['k'] + d]['e'] - T[t['k'] + d]['s'] for d in range(-3, 4))]
        cl = collections.Counter(t['cls'] for t in (deep if len(deep) >= 5 else tl)); rcl = next((c for c, _ in cl.most_common() if (aid, c) in seqs), None)
        if rcl is None: continue
        ref = seqs[(aid, rcl)]; L = len(ref)
        if L < 20 or 'N' in ref: continue
        REF[f] = (rcl, ref)
        for t in tl:
            q = t['seq']; Tt = ref * (len(q) // L + 3); d1 = edlib.align(q, Tt, mode='HW', task='distance')['editDistance']; q2 = rc(q); d2 = edlib.align(q2, Tt, mode='HW', task='distance')['editDistance']
            fwd = d1 <= d2; q = q if fwd else q2; t['ori'] = t['strand'] if fwd else ('-' if t['strand'] == '+' else '+'); t['q'] = q
            qd, sta, qr = align(q, ref); n = len(q); t5, t3 = tails(qd); t['t5'] = t5; t['t3'] = t3; t['d'] = int(qd.sum()); t['dt5'] = int(qd[:t5].sum()); t['dt3'] = int(qd[n - t3:].sum()) if t3 else 0
            t['core'] = [(p, s) for i, p, s in sta if t5 <= i < n - t3]; t['ph'] = int(qr[0]); t['rp1'] = int(qr[t5]); t['rp2'] = int(qr[n - 1 - t3])
            b = np.minimum(np.arange(n) * 10 // n, 9); t['ten'] = np.bincount(b, weights=qd, minlength=10).astype(int); t['hom'] = pu.is_homologous(qd, t5, t3, L)
        NT[2] += sum(1 for t in tl if not t['hom']); segs.extend(pu.segments([t for t in tl if t['hom']]))
    if not segs: return
    segs.sort(key=lambda sg: sg[0]['s'])
    for i, sg in enumerate(segs):
        sid = f'{aid}|{i + 1}'
        for t in sg: t['seg'] = (sid, len(sg), sg)
    S = []; endof = {}
    for i, sg in enumerate(segs):
        f = sg[0]['fam']; rcl, ref = REF[f]; L = len(ref); ori = sg[0]['ori']; ends = {}
        for gside in 'LR':
            b = sg[0]['s'] if gside == 'L' else sg[-1]['e']; k = sg[0]['k'] - 1 if gside == 'L' else sg[-1]['k'] + 1; nb = T[k] if 0 <= k < len(T) else None
            last = sg[0] if gside == 'L' else sg[-1]; gapnb = (b - nb['e'] if gside == 'L' else nb['s'] - b) if nb else None
            sat_down = (gside == 'R') == (ori == '+'); typ = None; det = ''; dist = ''; nxt = None
            nbd = dict(gap=gapnb, same_orientation=nb['ori'] == ori, same_run=nb['run'] is last['run'], window_edge=bool(last['we'] or nb['we'])) if nb is not None and nb['fam'] == f and nb['seg'] is not None else None
            j = i + (1 if gside == 'R' else -1)
            while 0 <= j < len(segs) and segs[j][0]['fam'] != f: j += (1 if gside == 'R' else -1)
            if 0 <= j < len(segs):
                nxt = segs[j]; d = nxt[0]['s'] - b if gside == 'R' else b - nxt[-1]['e']; dist = d
                if d > MAXI or d < 0: nxt = None
            w = dist if nxt else 1000; a1, b1 = (b, b + w) if gside == 'R' else (b - w, b); gp = has_gap(chrom, a1 - 100, b1 + 100)
            other = nb is not None and gapnb <= 5 and nb['seg'] is not None and nb['fam'] != f and nb['seg'][1] >= 3
            typ = pu.classify_run_end(L, nbd, nxt is not None, gp, bool(other))
            if typ in ('window_edge', 'small_gap'): det = f'gap {gapnb} bp'
            if typ == 'family_change': det = nb['fam'] + (' (same family resumes)' if nxt else '')
            ic = inter.get((chrom, b if gside == 'R' else (b - dist if nxt else -1)), ('', '')) if nxt else ('', '')
            ext, flank = extension(chrom, b, gside, ref, sat_down)
            e = dict(gside=gside, typ=typ, det=det, dist=dist, nxt=nxt, gp=int(gp), ic=ic, ext=ext, flank=flank, tail=(last['t3'] if sat_down else last['t5']), php=(last['rp2'] if sat_down else last['rp1']), fcs=1)
            ends['down' if sat_down else 'up'] = e; endof[(id(sg), gside)] = e
        S.append((sg, ends))
    # flank clustering: same (family, satellite side); core 40 bp of one flank found in the other with <= 20 % edits
    grp = collections.defaultdict(list)
    for sg, ends in S:
        for side, e in ends.items(): grp[(sg[0]['fam'], side)].append(e)
    for key, el in grp.items():
        el = [e for e in el if len(e['flank']) >= 90]
        if len(el) < 2: continue
        step = max(1, len(el) // 150); probe = el[::step]
        for e in el:
            core = e['flank'][30:70]; e['fcs'] = 1 + sum(1 for o in probe if o is not e and edlib.align(core, o['flank'], mode='HW', task='distance', k=8)['editDistance'] >= 0) * step
    for sg, ends in S:
        for side, e in ends.items():
            if e['typ'] == 'spacer': e['typ'] = 'spacer_recurrent' if e['fcs'] >= 3 else 'spacer_repeated_twice' if e['fcs'] == 2 else 'spacer_unique'
    byfs = collections.defaultdict(list)
    for sg, ends in S: byfs[sg[0]['fam']].append((sg, ends))
    for f, lst in byfs.items():
        rcl, ref = REF[f]; L = len(ref); call = collections.Counter(); cint = collections.Counter(); nint = 0; rk = collections.defaultdict(collections.Counter)
        refrow = np.array([df.B.get(c, 4) for c in ref], np.int8)
        pm = {'up1': [np.zeros(L, int), 0], 'down1': [np.zeros(L, int), 0], 'interior': [np.zeros(L, int), 0]}
        for sg, ends in lst:
            n = len(sg); o = sg if sg[0]['ori'] == '+' else sg[::-1]
            for p, t in enumerate(o):
                t['ru'] = p + 1; t['rd'] = n - p; t['pos'] = p + 1; t['cs'] = set(t['core']); call.update(t['cs'])
                if t['ru'] >= 4 and t['rd'] >= 4: cint.update(t['cs']); nint += 1; t['int'] = 1; cat = 'interior'
                else: t['int'] = 0; cat = 'up1' if t['ru'] == 1 else 'down1' if t['rd'] == 1 else None
                if n >= 2 and cat:
                    pm[cat][1] += 1
                    for p_, s_ in t['core']: pm[cat][0][p_] += 1
                t['side'] = 'up' if t['ru'] <= t['rd'] else 'down'; t['rk'] = min(t['ru'], t['rd'])
                if t['rk'] <= 6: rk[(t['side'], t['rk'])].update(t['cs'])
        if sum(v[1] for v in pm.values()) >= 30 and pm['up1'][1] + pm['down1'][1] >= 4:
            for cat, (v, n) in pm.items(): fp.write(f'{G}\t{aid}\t{f}\t{rcl}\t{L}\t{cat}\t{n}\t' + ','.join(map(str, v)) + '\n')
        for sg, ends in lst:
            n = len(sg); ori = sg[0]['ori']; sid = sg[0]['seg'][0]
            for t in sg: t['mode_ok'] = abs(len(t['q']) - L) <= max(2, 0.03 * L) and t['t5'] == 0 and t['t3'] == 0
            phs = [t['ph'] for t in sg if t['mode_ok']]; mph = collections.Counter(phs).most_common(1)[0][0] if phs else None
            for t in sg:
                cc = [-1, -1, -1, -1]
                if t['rk'] <= 6 and nint - t['int'] >= 10:
                    cc = [0, 0, 0, 0]; own = rk[(t['side'], t['rk'])]
                    for s_ in t['cs']:
                        if (cint[s_] - t['int']) / (nint - t['int']) >= 0.05: cc[0] += 1
                        elif own[s_] >= 2: cc[1] += 1
                        elif call[s_] >= 2: cc[2] += 1
                        else: cc[3] += 1
                dp = da = ok = dpo = ''
                if n >= 6 and 60 <= L <= 3000 and (t['rk'] <= 3 or t['pos'] % 10 == 0):
                    k = t['k']; s = t['seq']; nx = T[k + 1]['seq'] if k + 1 < len(T) and T[k + 1]['s'] == t['e'] and T[k + 1]['strand'] == t['strand'] else None
                    pv = T[k - 1]['seq'] if k > 0 and T[k - 1]['e'] == t['s'] and T[k - 1]['strand'] == t['strand'] else None
                    if t['strand'] == '-': nx, pv = pv, nx
                    dp = int((sq.project(ref, s) != refrow).sum()); row, _, _, ok = sq.project_anchored(ref, s, nx, pv); da = int((row != refrow).sum()); dpo = int((df.project(ref, s) != refrow).sum())
                nl = len(t['q']); cl_ = nl - t['t5'] - t['t3']; dc = t['d'] - t['dt5'] - t['dt3']; e = ends[t['side']]
                inf = int(t['mode_ok'] and mph is not None and min((t['ph'] - mph) % L, (mph - t['ph']) % L) <= max(2, 0.02 * L))
                o = [G, t['chrom'], t['s'], t['e'], aid, t['mid'], t['run'][2], t['run'][4], t['run'][5], f, t['letter'], t['cls'], rcl, L, sid, n, ori, t['pos'], t['ru'], t['rd'], t['rk'], t['side'], e['typ'], ends['up']['typ'], ends['down']['typ'],
                     t['idn'], t['comp'], nl, t['we'], t['d'], t['t5'], t['t3'], t['dt5'], t['dt3'], dc, cl_, f'{100 * dc / max(cl_, 1):.2f}', t['ph'], inf, ','.join(map(str, t['ten']))] + cc + [dp, da, ok, dpo, int(e['ext'] >= 0.5 * L)]
                fc.write('\t'.join(map(str, o)) + '\n'); NT[0] += 1
    for sg, ends in S:
        f = sg[0]['fam']; rcl, ref = REF[f]; L = len(ref); sid = sg[0]['seg'][0]
        for side in ('up', 'down'):
            e = ends[side]; nxt = e['nxt']; step = ''; same = ''
            if nxt is not None:
                same = int(nxt[0]['ori'] == sg[0]['ori'])
                oe = endof.get((id(nxt), 'L' if e['gside'] == 'R' else 'R'))
                if same and oe is not None and e['ext'] == 0 and oe['ext'] == 0:
                    a, b = (e['php'], oe['php']) if side == 'down' else (oe['php'], e['php']); step = (b - a - 1) % L
                    if step > L // 2: step -= L
            fs.write('\t'.join(map(str, [G, sid, sg[0]['chrom'], sg[0]['s'], sg[-1]['e'], aid, sg[0]['run'][2], f, rcl, L, len(sg), sg[0]['ori'], side, e['gside'], e['typ'], e['det'], e['dist'], nxt[0]['seg'][0] if nxt else '', same, e['ic'][0], e['ic'][1], e['gp'],
                                         e['tail'], e['ext'], e['php'], step, e['fcs'], e['flank']])) + '\n'); NT[1] += 1
seen = set()
ONLY = set(sys.argv[3].split(',')) if len(sys.argv) > 3 else None
for d in (f'{V}/out/fClaHyb_{G}_satellites', f'{V}/new03_{G}'):
    with open(d + '/03_monomer_copies.tsv', newline='') as fh:
        rd = csv.reader(fh, delimiter='\t'); h = next(rd); I = {x: i for i, x in enumerate(h)}; ia = I['array_id']; cur = None; buf = []; na = 0
        for r in rd:
            if r[ia] != cur:
                if buf and (ONLY is None or cur in ONLY):
                    process(cur, buf, I); na += 1
                    if na % 500 == 0: print(f'  {d[-12:]} arrays {na} tiles written {NT[0]:,} segment ends {NT[1]:,} ({(time.time() - t0) / 60:.1f} min)', flush=True)
                if r[ia] in seen: print('WARNING array rows not contiguous', r[ia])
                seen.add(r[ia]); cur = r[ia]; buf = []
            buf.append(r)
        if buf and (ONLY is None or cur in ONLY): process(cur, buf, I)
for x in (fc, fs, fp): x.close()
print(G, 'done: tiles', NT[0], 'segment ends', NT[1], 'tiles of a complex family in runs that are not homologous to the reference (dropped)', NT[2], f'{(time.time() - t0) / 60:.1f} min')
