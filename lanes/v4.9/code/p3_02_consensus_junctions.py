"""p3_02_consensus_junctions.py (2026-11-17, pattern 3): spacer consensus per locus, junctions read ONCE per locus on the consensus and
projected to every unit, divergence of the copies inside a locus.
Input: gaps.tsv, rulers.tsv of p3_01. Per locus:
  extended spacer E = gap between two satellite blocks + up to 1,500 bp of each block (FL; never past the block itself, blocks
      < 560 bp are set aside), oriented by the left block (satellite + = master
      orientation); gaps with N are set aside;
  forms  = gaps grouped by length (single linkage, tolerance max(150 bp, 2 %)), separately for same-strand and opposite-strand flanks;
      the main form is the most frequent one;
  consensus per form = majority vote over the columns of the medoid (member of median length; its core without 150 bp at each end is
      aligned inside every member, edlib infix with path); an insertion enters when > 50 % of the members carry one there;
  satellite track on the consensus: 40-bp windows every 5 bp, edit distance to the tiled rulers (both strands);
  HOMOLOGY END of each side: prefix length c of the consensus (read from the block inwards) maximising c - 3 x edit distance to the
      tiled ruler (break-even 33 %); when the reading stops and the satellite goes on within 400 bp (150 bp at <= 25 %
      divergence, same orientation) it is taken up again (breaks_left / breaks_right count these); the monomer phase there = end of the alignment of the last 300 bp in the tiled ruler;
  ARRAY END of each side: last position up to which every one-monomer window stays <= max(0.12, array level + 0.08) divergent
      (array level = first 400 bp of the flank); precision about one monomer. Between the two = degenerate monomers (dm).
  stop / resume / missing as in p3_01 (missing = (resume - stop - 1) mod L folded; 0 = the spacer sits between two bases of one monomer).
Per unit: the consensus is aligned inside the unit's extended spacer; reported = identity of the non-satellite spacer, of the two
  satellite flanks (monomers at the same distance from the spacer in every unit = positional homologues), and whether each junction
  is the same as in the consensus (identity >= 0.85 and no indel >= 5 bp within +- 40 bp).
Outputs: locus_forms.tsv, units.tsv, unit_pairs.tsv, spacer_consensus.fa (non-satellite part), extended_consensus.fa,
consensus_profiles.tsv, unit_spacers_<G>.fa.  usage: p3_02_consensus_junctions.py"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from p3_common import *
FL = 1500; TRIM = 150; rng = random.Random(7)
master = load_reps('Mac')['MacSat03']; LM = len(master)
def fold(x, L):
    x %= L
    return x - L if x > L / 2 else x
def cols_of(q, t):
    """q inside t (infix). returns (t_start, list per q position of (t index or -1), dict q position -> inserted t string after it, edit distance)"""
    r = edlib.align(q, t, mode='HW', task='path'); a, b = r['locations'][0]; qi = 0; ti = a; m = [-1] * len(q); ins = {}
    for n, op in cigar_ops(r['cigar']):
        if op in '=X':
            for _ in range(n): m[qi] = ti; qi += 1; ti += 1
        elif op == 'I': qi += n                      # q bases without partner in t
        else: ins[qi - 1] = t[ti:ti + n]; ti += n     # t bases inserted after q position qi-1
    return a, m, ins, r['editDistance']
def consensus(members):
    lens = sorted((len(s), i) for i, s in enumerate(members)); med = members[lens[len(lens) // 2][1]]
    if len(members) < 3: return med[TRIM:-TRIM]
    Q = med[TRIM:-TRIM]; votes = [collections.Counter() for _ in Q]; insv = collections.defaultdict(collections.Counter)
    for s in members:
        a, m, ins, d = cols_of(Q, s)
        for i, ti in enumerate(m): votes[i][s[ti] if ti >= 0 else '-'] += 1
        for i, x in ins.items(): insv[i][x] += 1
    out = []; n = len(members)
    for i in range(len(Q)):
        b = votes[i].most_common(1)[0][0]
        if b != '-': out.append(b)
        if i in insv and sum(insv[i].values()) > n / 2: out.append(insv[i].most_common(1)[0][0])
    return ''.join(out)
def track(C, rulers, win=40, step=5):
    T = [t * (win // len(t) + 3) for f, r_, m_ in rulers[:3] for t in (r_, rc(r_))]; out = []
    for i in range(0, len(C) - win + 1, step):
        W = C[i:i + win]; out.append(min(edlib.align(W, t, mode='HW', task='distance')['editDistance'] for t in T) / win if 'N' not in W else 1.0)
    return np.array(out)
def read_side(S, rulers):
    """S = consensus read from inside a block towards (and across) the spacer. returns dict: hom_end (bases of S that are satellite
    homology), phase (ruler position, 1-based, of the last such base), o (+1: S runs along the ruler), ruler, arr_end, array_div, dm_div"""
    best = None
    for fam, rul, mp in rulers:
        L = len(rul)
        for o, t in ((1, rul), (-1, rc(rul))):
            d = edlib.align(S[:300], t * (300 // L + 3), mode='HW', task='distance')['editDistance']
            if best is None or d < best[0]: best = (d, fam, rul, mp, o, t)
    d0, fam, rul, mp, o, t = best; L = len(rul)
    if d0 > 75: return None
    T = t * (600 // L + 3); cur = 0; hom = None
    for it in range(40):
        W = S[cur:cur + 600]
        if len(W) < 100: break
        sc = lambda c: c - 3.0 * edlib.align(W[:c], T, mode='HW', task='distance')['editDistance']
        cs = list(range(30, len(W) + 1, 6)); c0 = cs[int(np.argmax([sc(c) for c in cs]))]
        s, c = max(((sc(c), c) for c in range(max(20, c0 - 8), min(len(W), c0 + 8) + 1)), key=lambda x: (x[0], -x[1]))
        if c >= len(W) - 15 and len(W) == 600: cur += 300; continue
        hom = cur + c; break
    if hom is None: return None
    # the walk stops at any discontinuity (an indel of tens of bp, a short foreign piece); if the satellite goes on within 400 bp
    # (150 bp at <= 25 % divergence from the tiled ruler, same orientation) the reading is taken up again there
    breaks = 0
    for rep in range(40):
        nxt = None
        for j in range(hom + 10, min(hom + 400, len(S) - 150), 10):
            if edlib.align(S[j:j + 150], T, mode='HW', task='distance')['editDistance'] <= 37: nxt = j; break
        if nxt is None: break
        cur = nxt; h2 = None
        for it in range(40):
            W = S[cur:cur + 600]
            if len(W) < 100: break
            sc = lambda c: c - 3.0 * edlib.align(W[:c], T, mode='HW', task='distance')['editDistance']
            cs = list(range(30, len(W) + 1, 6)); c0 = cs[int(np.argmax([sc(c) for c in cs]))]
            s_, c = max(((sc(c), c) for c in range(max(20, c0 - 8), min(len(W), c0 + 8) + 1)), key=lambda x: (x[0], -x[1]))
            if c >= len(W) - 15 and len(W) == 600: cur += 300; continue
            h2 = cur + c; break
        if h2 is None or h2 <= hom: break
        hom = h2; breaks += 1
    seg = S[max(0, hom - 300):hom]; r = edlib.align(seg, t * (300 // L + 3), mode='HW', task='locations'); e = min(e % L for _, e in r['locations'])
    p = (e + 1) if o == 1 else (L - e)
    # array end from one-monomer windows
    Tm = t * 4; base = edlib.align(S[:400], t * (400 // L + 3), mode='HW', task='distance')['editDistance'] / 400; thr = max(0.12, base + 0.08); arr = 0
    for i in range(0, max(1, hom - L + 1), 10):
        dv = edlib.align(S[i:i + L], Tm, mode='HW', task='distance')['editDistance'] / L
        if dv <= thr: arr = i + L
        else: break
    arr = min(arr, hom); dm = S[arr:hom]
    dmd = edlib.align(dm, t * (len(dm) // L + 3), mode='HW', task='distance')['editDistance'] / len(dm) if len(dm) >= 30 else ''
    pa = ''
    if arr >= 100:
        r2 = edlib.align(S[max(0, arr - 300):arr], t * (300 // L + 3), mode='HW', task='locations'); e2 = min(e % L for _, e in r2['locations']); pa = (e2 + 1) if o == 1 else (L - e2)
    return dict(hom=hom, phase=p, master=mp[p - 1], o=o, family=fam, L=L, arr=arr, arr_phase=pa, arr_master=mp[pa - 1] if pa else '', array_div=round(base, 4), dm_bp=hom - arr, dm_div=round(dmd, 3) if dmd != '' else '', breaks=breaks)
gaps = rd(f'{OUT}/gaps.tsv'); RUL = collections.defaultdict(list)
for r in rd(f'{OUT}/rulers.tsv'): RUL[r['locus']].append((r['family'], r['ruler'], [int(x) for x in r['map'].split(',')]))
LF = []; UN = []; PA = []; CONS = {}; ECONS = {}; PROF = []; loci = []
for g in gaps:
    if g['locus'] not in loci: loci.append(g['locus'])
for G in GEN:
    fx = Fasta(FA(G)); USP = {}
    for a in loci:
        gg = [g for g in gaps if g['locus'] == a and g['genome'] == G]
        if not gg: continue
        rulers = RUL[a]; chrom = gg[0]['chrom']; items = []
        for g in gg:
            if not g['kind'].startswith('spacer'): continue
            e1 = int(g['scan_left_end0']); s2 = int(g['scan_right_start0']); fl_l = min(FL, int(g['left_block_bp']) - 60); fl_r = min(FL, int(g['right_block_bp']) - 60)
            if min(fl_l, fl_r) < 500: UN.append(dict(genome=G, locus=a, chrom=chrom, gap_index=g['gap_index'], form='', status='flank_block_too_short', scan_gap_bp=s2 - e1)); continue
            E = fx.get(chrom, e1 - fl_l, s2 + fl_r)          # a flank never runs past its own block (short blocks: Mac LG09 has ~1.1-kb blocks)
            kind = 'same' if g['left_block_strand'] == g['right_block_strand'] else ('point_at_spacer' if g['left_block_strand'] == '+' else 'point_away')
            flip = g['left_block_strand'] == '-' and kind == 'same'
            if flip: E = rc(E)
            items.append(dict(g=g, E=E, gap=s2 - e1, kind=kind, flip=flip, e1=e1, s2=s2, ea=e1 - fl_l, eb=s2 + fl_r, hasN='N' in E))
        good = [x for x in items if not x['hasN']]; forms = []
        for kind in ('same', 'point_at_spacer', 'point_away'):
            xs = sorted([x for x in good if x['kind'] == kind], key=lambda x: x['gap'])
            for x in xs:
                if forms and forms[-1][0] == kind and x['gap'] - forms[-1][1][-1]['gap'] <= max(150, 0.02 * x['gap']): forms[-1][1].append(x)
                else: forms.append([kind, [x]])
        forms.sort(key=lambda f: -len(f[1]))
        for x in items:
            if x['hasN']: UN.append(dict(genome=G, locus=a, chrom=chrom, gap_index=x['g']['gap_index'], form='', status='assembly_gap', scan_gap_bp=x['gap']))
        for fi, (kind, xs) in enumerate(forms):
            fid = f'{a}|F{fi + 1}'; C = consensus([x['E'] for x in xs]); tr = track(C, rulers)
            for i in range(0, len(tr), 2): PROF.append(dict(locus=a, form=f'F{fi + 1}', pos=i * 5, div40=round(float(tr[i]), 3)))
            Ls = read_side(C, rulers); Rs = read_side(rc(C), rulers)
            row = dict(genome=G, locus=a, chrom=chrom, form=f'F{fi + 1}', main_form=int(fi == 0), flank_strands=kind, n_units=len(xs), scan_gap_bp_median=int(np.median([x['gap'] for x in xs])), consensus_bp=len(C),
                       locus_class=gg[0]['locus_class'], candidate_centromere_array=gg[0]['candidate_centromere_array'], dominant_family=gg[0]['dominant_family'], subfamily=gg[0]['subfamily'], status='ok')
            ECONS[fid] = C
            if Ls is None or Rs is None or Ls['hom'] + Rs['hom'] >= len(C) - 200:
                row['status'] = 'junction_not_read'; LF.append(row)
                for x in xs: UN.append(dict(genome=G, locus=a, chrom=chrom, gap_index=x['g']['gap_index'], form=f'F{fi + 1}', status='junction_not_read', scan_gap_bp=x['gap']))
                continue
            hl = Ls['hom']; hr = len(C) - Rs['hom']; al = Ls['arr']; ar = len(C) - Rs['arr']; L = Ls['L']
            # which side is 'stop' (satellite read forwards into the spacer) and which 'resume'
            sides = [('left', Ls, Ls['o'] == 1), ('right', Rs, Rs['o'] == 1)]    # third = this side reads the monomer forwards = a STOP position
            row.update(ruler_family=Ls['family'], ruler_bp=L, nonsat_bp=hr - hl, cons_hom_left=hl, cons_hom_right=hr, cons_arr_left=al, cons_arr_right=ar,
                       dm_left_bp=Ls['dm_bp'], dm_left_div=Ls['dm_div'], dm_right_bp=Rs['dm_bp'], dm_right_div=Rs['dm_div'], breaks_left=Ls['breaks'], breaks_right=Rs['breaks'], array_div_left=Ls['array_div'], array_div_right=Rs['array_div'],
                       left_reading='stop' if Ls['o'] == 1 else 'resume', left_phase=Ls['phase'], left_phase_master=Ls['master'], right_reading='resume' if Rs['o'] == -1 else 'stop', right_phase=Rs['phase'], right_phase_master=Rs['master'],
                       left_array_phase=Ls['arr_phase'], left_array_phase_master=Ls['arr_master'], right_array_phase=Rs['arr_phase'], right_array_phase_master=Rs['arr_master'])
            if kind == 'same' and Ls['o'] == 1 and Rs['o'] == -1 and Ls['L'] == Rs['L']:
                row.update(stop=Ls['phase'], resume=Rs['phase'], missing=fold(Rs['phase'] - Ls['phase'] - 1, L), stop_master=Ls['master'], resume_master=Rs['master'], missing_master_frame=fold(Rs['master'] - Ls['master'] - 1, LM))
                if Ls['arr_phase'] and Rs['arr_phase']: row.update(array_stop=Ls['arr_phase'], array_resume=Rs['arr_phase'], array_missing=fold(Rs['arr_phase'] - Ls['arr_phase'] - 1, L), array_stop_master=Ls['arr_master'], array_resume_master=Rs['arr_master'])
            elif kind == 'same': row['status'] = 'flank_orientation_unexpected'
            row.update(sat_before=C[max(0, hl - 40):hl], spacer_first40=C[hl:hl + 40], spacer_last40=C[hr - 40:hr], sat_after=C[hr:hr + 40]); LF.append(row)
            CONS[fid] = C[hl:hr]; per = []
            for x in xs:
                a0, m, ins, d = cols_of(C, x['E']); mm = np.array(m); E = x['E']
                def ident(p, q):
                    if q - p < 20: return ''
                    sub = mm[p:q]; ok = sum(1 for k in range(p, q) if m[k] >= 0 and E[m[k]] == C[k]); extra = sum(len(v) for k, v in ins.items() if p <= k < q - 1)
                    return round(ok / (q - p + extra), 4)
                def junction_ok(p):
                    lo, hi = max(0, p - 40), min(len(C), p + 40); idn = ident(lo, hi); big = any(len(v) >= 5 for k, v in ins.items() if lo <= k < hi); run = 0; mx = 0
                    for k in range(lo, hi):
                        run = run + 1 if m[k] < 0 else 0; mx = max(mx, run)
                    return int(idn != '' and idn >= 0.85 and not big and mx < 5)
                def proj(p):
                    k = p
                    while k < len(C) and m[k] < 0: k += 1
                    return m[k] if k < len(C) else len(E)
                p0, p1 = proj(hl), proj(hr); S = E[p0:p1]; 
                gs, ge = ((x['ea'] + p0, x['ea'] + p1) if not x['flip'] else (x['eb'] - p1, x['eb'] - p0))
                u = dict(genome=G, locus=a, chrom=chrom, gap_index=x['g']['gap_index'], form=f'F{fi + 1}', status='ok', scan_gap_bp=x['gap'], nonsat_start0=gs, nonsat_end=ge, nonsat_bp=ge - gs, flipped=int(x['flip']),
                         spacer_identity_to_consensus=ident(hl, hr), left_flank_identity=ident(max(0, al - 600), al), right_flank_identity=ident(ar, min(len(C), ar + 600)),
                         dm_left_identity=ident(al, hl), dm_right_identity=ident(hr, ar), left_junction_same=junction_ok(hl), right_junction_same=junction_ok(hr))
                UN.append(u); USP[f"{a}|{x['g']['gap_index']}"] = S; per.append((int(x['g']['gap_index']), S, E[proj(max(0, al - 600)):proj(al)], E[proj(ar):proj(min(len(C), ar + 600))]))
            # pairs of units: neighbours and a sample of others
            per.sort(); pr = [(i, i + 1) for i in range(len(per) - 1)]; allp = [(i, j) for i in range(len(per)) for j in range(i + 2, len(per))]; rng.shuffle(allp); pr += allp[:40]
            for i, j in pr:
                PA.append(dict(genome=G, locus=a, form=f'F{fi + 1}', gap_i=per[i][0], gap_j=per[j][0], separation=per[j][0] - per[i][0], spacer_identity=round(ident_nw(per[i][1], per[j][1]), 4),
                               left_flank_identity=round(ident_nw(per[i][2], per[j][2]), 4) if per[i][2] and per[j][2] else '', right_flank_identity=round(ident_nw(per[i][3], per[j][3]), 4) if per[i][3] and per[j][3] else ''))
            us = [u for u in UN if u['locus'] == a and u.get('form') == f'F{fi + 1}' and u['status'] == 'ok']
            print(f"{fid} {chrom[-4:]} {gg[0]['subfamily'].split('.')[-1]:>3s} {kind} n {len(xs)} non-sat {hr - hl} dm L/R {Ls['dm_bp']}/{Rs['dm_bp']} stop {row.get('stop', Ls['phase'])} resume {row.get('resume', Rs['phase'])} missing {row.get('missing', 'na')} "
                  f"master {Ls['master']}/{Rs['master']}; units: spacer id {np.median([u['spacer_identity_to_consensus'] for u in us]):.4f} flanks {np.median([u['left_flank_identity'] or 0 for u in us]):.4f}/{np.median([u['right_flank_identity'] or 0 for u in us]):.4f} "
                  f"junction same L {sum(u['left_junction_same'] for u in us)}/{len(us)} R {sum(u['right_junction_same'] for u in us)}/{len(us)} [{row['status']}]", flush=True)
    write_fa(f'{OUT}/unit_spacers_{G}.fa', USP)
write_fa(f'{OUT}/spacer_consensus.fa', CONS); write_fa(f'{OUT}/extended_consensus.fa', ECONS)
c1 = ['genome', 'locus', 'chrom', 'form', 'main_form', 'flank_strands', 'n_units', 'status', 'locus_class', 'candidate_centromere_array', 'dominant_family', 'subfamily', 'scan_gap_bp_median', 'consensus_bp', 'nonsat_bp', 'ruler_family', 'ruler_bp',
      'stop', 'resume', 'missing', 'stop_master', 'resume_master', 'missing_master_frame', 'array_stop', 'array_resume', 'array_missing', 'array_stop_master', 'array_resume_master', 'dm_left_bp', 'dm_left_div', 'dm_right_bp', 'dm_right_div', 'breaks_left', 'breaks_right',
      'array_div_left', 'array_div_right', 'left_reading', 'left_phase', 'left_phase_master', 'right_reading', 'right_phase', 'right_phase_master', 'left_array_phase', 'left_array_phase_master', 'right_array_phase', 'right_array_phase_master',
      'cons_hom_left', 'cons_hom_right', 'cons_arr_left', 'cons_arr_right', 'sat_before', 'spacer_first40', 'spacer_last40', 'sat_after']
c2 = ['genome', 'locus', 'chrom', 'gap_index', 'form', 'status', 'scan_gap_bp', 'nonsat_start0', 'nonsat_end', 'nonsat_bp', 'flipped', 'spacer_identity_to_consensus', 'left_flank_identity', 'right_flank_identity', 'dm_left_identity', 'dm_right_identity',
      'left_junction_same', 'right_junction_same']
wr(f'{OUT}/locus_forms.tsv', LF, c1); wr(f'{OUT}/units.tsv', UN, c2); wr(f'{OUT}/unit_pairs.tsv', PA); wr(f'{OUT}/consensus_profiles.tsv', PROF)
print('forms:', collections.Counter((r['genome'], r['status']) for r in LF), 'units:', collections.Counter((u['genome'], u['status']) for u in UN))
