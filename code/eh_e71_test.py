"""eh_e71_test.py (2026-11-23) - Part A: E71 array_architecture_test in Mac_SAT01513 (block 9607), exactly as predeclared in
RESULTS/PREDECLARATION_E71_array_test_2026-11-23.txt (written before this script was run). usage: python -I -B code/eh_e71_test.py
Seeds: observed nulls 20261123; controls 7. Outputs (RESULTS/): E71_ARRAY_UNITS, E71_ARRAY_TEST, E71_ARRAY_BEST_BLOCK, E71_ARRAY_CONTROLS,
E71_ARRAY_CONTROLS_SUMMARY (_2026-11-23.tsv) and _e71_figdata.npz (null distributions for the figures).
The short_spacing_test row is copied unchanged from ../E_period_modules_2026-11-23/RESULTS/MODULE_TEST_RUNS_2026-11-23.tsv."""
import os, sys, time, collections
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from eh_e71_core import *

NULL_N, SHIFT_N, ALPHA, ROB_MIN = 1000, 200, 0.05, 0.95
CTRL_NULL, CTRL_REP = 200, 20
t0 = time.time()
def log(*a): print(f'[{time.time() - t0:7.1f}s]', *a, flush=True)


def build_tokens(A, mods, juncs, jseq):
    st = scan_units(A)
    starts, isJ = tokens(A, st, juncs, jseq)
    mod = np.array([module_of(s + CORE_OFF, mods) for s in starts])
    keep = (mod >= 0) | isJ
    starts, isJ, mod = starts[keep], isJ[keep], mod[keep]
    mod[isJ] = -1
    return starts, isJ, mod


def score_from_positions(A, starts, isJ, lo=None, hi=None, ends=None, anchor=None, **kw):
    o = np.argsort(starts); s = starts[o]; J = isJ[o]
    e = (s + ELEN) if ends is None else ends[o]
    X = states(A, s if anchor is None else anchor[o], None if lo is None else lo[o], None if hi is None else hi[o])
    return pair_scores(X, J, tracts(s, e), **kw), o


def perms_within(mod_sorted, isJ_sorted, rng, N, glob=False):
    n = len(mod_sorted); P = np.tile(np.arange(n), (N, 1))
    groups = [np.nonzero(~isJ_sorted)[0]] if glob else [np.nonzero((mod_sorted == k) & ~isJ_sorted)[0] for k in sorted(set(mod_sorted[~isJ_sorted]))]
    for g in groups:
        if len(g) < 2: continue
        for r in range(N): P[r, g] = g[rng.permutation(len(g))]
    return P


def phase_draw(A, starts, isJ, mod, mods, juncs, rng):
    """one NEG-phase draw: E units re-drawn inside their module at positions with the same preceding dinucleotide; J fixed"""
    new = starts.copy(); fixed = list(starts[isJ])
    for k in sorted(set(mod[~isJ])):
        idx = np.nonzero((mod == k) & ~isJ)[0]; a, b = mods[k]; chosen = []
        for i in rng.permutation(idx):
            pre = A[starts[i] - 2:starts[i]]
            cand = [p for p in range(a, b - ELEN) if A[p - 2:p] == pre]
            ok = False
            for _ in range(60):
                p = cand[rng.integers(len(cand))]
                if all(abs(p - q) >= ELEN + 2 for q in chosen + fixed) and not any(p < jb and p + ELEN > ja for ja, jb in juncs):
                    ok = True; break
            chosen.append(p); new[i] = p
    return new


def insert_draw(A, starts, isJ, mod, mods, rng):
    """POST-HOC NEG-phase-insert draw (see addendum): per module, unit bodies (24 bp) excised, re-inserted in random order at background
    positions with the same preceding 2 bp as the body's original; module lengths / junctions unchanged. Returns (sequence, new starts)."""
    new = starts.copy(); pieces = [A[:mods[0][0]]]; cursor = mods[0][0]
    for k, (a, b) in enumerate(mods):
        pieces.append(A[cursor:a])
        idx = np.array(sorted(np.nonzero((mod == k) & ~isJ)[0], key=lambda i: starts[i]))
        if len(idx) == 0: pieces.append(A[a:b]); cursor = b; continue
        bg, prev = [], a
        for i in idx: bg.append(A[prev:starts[i]]); prev = starts[i] + ELEN
        bg.append(A[prev:b]); bg = ''.join(bg)
        bodies = [(A[starts[i]:starts[i] + ELEN], A[starts[i] - 2:starts[i]], i) for i in idx[rng.permutation(len(idx))]]
        used = set(); ins = []
        for body, pre, i in bodies:
            cand = [q for q in range(2, len(bg)) if bg[q - 2:q] == pre and q not in used]
            q = cand[rng.integers(len(cand))] if cand else int(rng.integers(2, len(bg)))
            used.add(q); ins.append((q, body, i))
        ins.sort(); mod_seq, prev, shift = [], 0, 0
        for q, body, i in ins:
            mod_seq.append(bg[prev:q]); new[i] = a + q + shift; mod_seq.append(body); shift += ELEN; prev = q
        mod_seq.append(bg[prev:]); pieces.append(''.join(mod_seq)); cursor = b
    pieces.append(A[cursor:])
    return ''.join(pieces), new


def analyze(A, mods, juncs, jseq, n_null, rng, do_shift=True, secondary=False):
    starts, isJ, mod = build_tokens(A, mods, juncs, jseq)
    S, o = score_from_positions(A, starts, isJ)
    Tobs = float(sw_split_batch(S[None])[0])
    ms, Js = mod[o], isJ[o]
    P = perms_within(ms, Js, rng, n_null)
    Tsh = sw_split_batch(S[P[:, :, None], P[:, None, :]])
    Sph = np.stack([score_from_positions(A, phase_draw(A, starts, isJ, mod, mods, juncs, rng), isJ)[0] for _ in range(n_null)])
    Tph = sw_split_batch(Sph)
    pv = lambda nul, t: (1 + int((nul >= t).sum())) / (len(nul) + 1)
    res = dict(n_units=int((~isJ).sum()), n_J=int(isJ.sum()), T=Tobs, Tsh=Tsh, Tph=Tph, P_shuffle=pv(Tsh, Tobs), P_phase=pv(Tph, Tobs))
    res['P_array'] = max(res['P_shuffle'], res['P_phase'])
    Sin = []
    for _ in range(n_null):
        B, ns = insert_draw(A, starts, isJ, mod, mods, rng); Sin.append(score_from_positions(B, ns, isJ)[0])
    Tin = sw_split_batch(np.stack(Sin))
    res.update(Tin=Tin, P_insert=pv(Tin, Tobs)); res['P_posthoc'] = max(res['P_shuffle'], res['P_insert'])
    if do_shift:
        Ss = []
        for _ in range(SHIFT_N):
            ds = rng.integers(-2, 3, size=len(starts)) + rng.choice([-2, 0, 2], size=len(starts))
            de = rng.integers(-2, 3, size=len(starts)) + rng.choice([-2, 0, 2], size=len(starts))
            s2 = starts + ds; e2 = starts + ELEN + de
            Ss.append(score_from_positions(A, s2, isJ, lo=s2 - 6, hi=e2 + 20, ends=e2, anchor=starts)[0])
        Tsft = sw_split_batch(np.stack(Ss))
        keep = np.array([pv(Tsh, t) <= ALPHA and pv(Tph, t) <= ALPHA for t in Tsft])
        keep2 = np.array([pv(Tsh, t) <= ALPHA and pv(Tin, t) <= ALPHA for t in Tsft])
        res.update(Tshift=Tsft, shift_robust_share=float(keep.mean()), shift_robust_share_posthoc=float(keep2.mean()))
    if secondary:
        Pg = perms_within(ms, Js, rng, n_null, glob=True); Tg = sw_split_batch(S[Pg[:, :, None], Pg[:, None, :]])
        res.update(Tglob=Tg, P_shuffle_global=pv(Tg, Tobs))
        for name, kw in (('variant_only', dict(use_tract=False)), ('tract_only', dict(use_var=False))):
            S2, _ = score_from_positions(A, starts, isJ, **kw); T2 = float(sw_split_batch(S2[None])[0])
            N2 = sw_split_batch(S2[P[:200, :, None], P[:200, None, :]]); res[name] = (T2, pv(N2, T2), float(np.median(N2)))
        nj = ~isJ
        S3, _ = score_from_positions(A, starts[nj], isJ[nj]); T3 = float(sw_split_batch(S3[None])[0])
        P3 = perms_within(mod[nj][np.argsort(starts[nj])], isJ[nj][np.argsort(starts[nj])], rng, 200)
        N3 = sw_split_batch(S3[P3[:, :, None], P3[:, None, :]]); res['no_J'] = (T3, pv(N3, T3), float(np.median(N3)))
        res.update(starts=starts, isJ=isJ, mod=mod, S=S, order=o)
    return res


def synth(A, mods, juncs, starts, isJ, mod, rng, plant_k=0):
    """unit segments permuted within modules (NEG-DNA-shuffle background); optional POS- planted duplicated block of plant_k segments"""
    segs = {}
    for k, (a, b) in enumerate(mods):
        ss = sorted(starts[(mod == k) & ~isJ])
        if not ss: segs[k] = (A[a:b], []); continue
        pieces = [A[x:y] for x, y in zip(ss, ss[1:] + [b])]
        segs[k] = (A[a:ss[0]], [pieces[i] for i in rng.permutation(len(pieces))])
    info = ''
    if plant_k:
        elig = [k for k in segs if len(segs[k][1]) >= plant_k]
        src, tgt = rng.choice(elig, size=2, replace=False)
        sp = segs[src][1]; i0 = int(rng.integers(0, len(sp) - plant_k + 1)); block = [list(x) for x in sp[i0:i0 + plant_k]]
        for piece in block:
            for j in range(len(piece)):
                if rng.random() < 0.02: piece[j] = 'ACGT'[(('ACGT'.index(piece[j]) if piece[j] in 'ACGT' else 0) + int(rng.integers(1, 4))) % 4]
        drop = int(rng.integers(1, plant_k - 1)); del block[drop]
        t = int(rng.integers(len(block)))
        if rng.random() < 0.5: block[t] = block[t] + list('AC')
        elif len(block[t]) > 32: block[t] = block[t][:-2]
        block = [''.join(x) for x in block]
        tp = segs[tgt][1]
        if len(tp) < len(block): return None
        j0 = int(rng.integers(0, len(tp) - len(block) + 1))
        segs[tgt] = (segs[tgt][0], tp[:j0] + block + tp[j0 + len(block):])
        info = f'k {plant_k}: module {src} segs {i0}-{i0 + plant_k - 1} -> module {tgt} slot {j0} (1 dropped, 2 % subst, 1 tract +-2)'
    out = A[:mods[0][0]]; nm, nj = [], []
    for k in range(len(mods)):
        a = len(out); out += segs[k][0] + ''.join(segs[k][1]); nm.append((a, len(out)))
        if k < len(juncs):
            ja, jb = juncs[k]; a = len(out); out += A[ja:jb]; nj.append((a, len(out)))
    out += A[mods[-1][1]:]
    return out, nm, nj, info


def main():
    A = load_region(); mods, juncs = real_layout(); jseq = rc(JUNCTION_SEQ_G)
    assert all(juncs[k][0] == mods[k][1] and juncs[k][1] == mods[k + 1][0] for k in range(len(juncs))), 'modules / junctions not contiguous'
    rng = np.random.default_rng(20261123)
    log('observed test ...')
    r = analyze(A, mods, juncs, jseq, NULL_N, rng, do_shift=True, secondary=True)
    log('T_obs', r['T'], 'P_shuffle', r['P_shuffle'], 'P_phase', r['P_phase'], 'robust', r['shift_robust_share'])
    starts, isJ, mod, S, o = r['starts'], r['isJ'], r['mod'], r['S'], r['order']
    # unit table
    s_sorted = starts[o]; J_sorted = isJ[o]; m_sorted = mod[o]; tr = tracts(s_sorted, s_sorted + ELEN)
    X = states(A, s_sorted)
    urows = []
    for i, s in enumerate(s_sorted):
        urows.append(dict(order_AC=i, token='J (47-bp junction)' if J_sorted[i] else 'E71 unit', module=('junction' if J_sorted[i] else f'module_{int(m_sorted[i]) + 1}'),
                          genome_start0=a2g_start(int(s), ELEN), genome_end=a2g_start(int(s), ELEN) + ELEN, strand='-',
                          upstream6_AC=A[s - 6:s], unit24_AC=A[s:s + ELEN], downstream20_AC=A[s + ELEN:s + ELEN + 20],
                          tract_to_next_bp='' if np.isnan(tr[i]) else int(tr[i]), tract_AC_units='' if np.isnan(tr[i]) else round(tr[i] / 2, 1)))
    write_tsv(f'{RES}/E71_ARRAY_UNITS_2026-11-23.tsv', urows, comments=[
        f'E71_ARRAY_UNITS_2026-11-23 ({STAMP}). Mac (C. macrocephalus) C_mac_LG22 block 9607 (Mac_SAT01513), AC reading (genome - strand), order 0 = '
        'highest genome coordinate. Unit = E71 3\' core TACAGTACACACGT (<= 2 mismatches) - 10 bp; J = unit inside a 47-bp junction (Mac_AC_J1538.12). '
        'module_1 = genome 372,401-373,543 ... module_6 = 368,996-369,160 (AC order). tract = next unit start - (unit start + 24).'])
    # best block
    Tv, m, pairs = sw_traceback(S)
    brow = []
    for i, j in pairs:
        brow.append(dict(unit_a_order=i, unit_a_genome_start0=a2g_start(int(s_sorted[i]), ELEN), unit_a_module=urows[i]['module'], unit_a_downstream20=urows[i]['downstream20_AC'],
                         unit_a_tract=urows[i]['tract_to_next_bp'], unit_b_order=j, unit_b_genome_start0=a2g_start(int(s_sorted[j]), ELEN), unit_b_module=urows[j]['module'],
                         unit_b_downstream20=urows[j]['downstream20_AC'], unit_b_tract=urows[j]['tract_to_next_bp'], pair_score_centred=round(float(S[i, j]), 2),
                         identical_columns_of_50=int((X[i] == X[j]).sum())))
    write_tsv(f'{RES}/E71_ARRAY_BEST_BLOCK_2026-11-23.tsv', brow, comments=[
        f'E71_ARRAY_BEST_BLOCK_2026-11-23 ({STAMP}). Best non-overlapping local alignment of the unit string (T = {Tv:.2f}, split after unit {m - 1}); '
        'aligned unit pairs; units skipped by the alignment = missing E copies / gaps.'])
    log('best block', len(pairs), 'pairs', brow[0]['unit_a_genome_start0'] if brow else '', brow[-1]['unit_b_genome_start0'] if brow else '')
    # short spacing row, unchanged
    ss = next(x for x in read_tsv(f'{EPM}/MODULE_TEST_RUNS_2026-11-23.tsv') if x['E_family'] == 'Mac_AC_E71' and x['SAT_run'] == 'Mac_E07536' and x['direct_run_overlap'] == 'yes')
    pv95 = lambda a: round(float(np.percentile(a, 95)), 2)
    call = ('supported' if r['P_array'] <= ALPHA and r['shift_robust_share'] >= ROB_MIN else
            'call, not shift-stable' if r['P_array'] <= ALPHA else 'unsupported')
    trows = [dict(test='short_spacing_test', status='unsupported (kept unchanged)', question='E71 start-to-start spacing regularity within one SAT run (Mac_E07536)',
                  statistic=f"S {ss['S_obs']} (NEG-uniform mean {ss['S_NEG_uniform_mean']}, NEG-phase mean {ss['S_NEG_phase_mean']})",
                  module_or_T=f"{ss['module_length_start_to_start_median']} bp start-to-start; {ss['copies']} copies",
                  P_NEG_shuffle='', P_NEG_phase=ss['P_NEG_phase'], P_NEG_uniform=ss['P_NEG_uniform'], q_or_P_call=f"q {ss['q_BH']}",
                  shift_robust_share=ss['shift_robust_share'], source='../E_period_modules_2026-11-23/RESULTS/MODULE_TEST_RUNS_2026-11-23.tsv (not re-run)'),
             dict(test='array_architecture_test', status=call, question='larger-scale within-array recurring unit order + variant states + tract lengths, gaps allowed, 47-bp junctions as tokens',
                  statistic=f"T {r['T']:.2f} (NEG-shuffle median {np.median(r['Tsh']):.2f}, p95 {pv95(r['Tsh'])}; NEG-phase median {np.median(r['Tph']):.2f}, p95 {pv95(r['Tph'])})",
                  module_or_T=f"{r['n_units']} E71/E320 units + {r['n_J']} junction tokens; best block {len(pairs)} aligned pairs",
                  P_NEG_shuffle=round(r['P_shuffle'], 4), P_NEG_phase=round(r['P_phase'], 4), P_NEG_uniform='', q_or_P_call=f"P_array {r['P_array']:.4f} (single predeclared test)",
                  shift_robust_share=round(r['shift_robust_share'], 3), source='code/eh_e71_test.py; PREDECLARATION_E71_array_test_2026-11-23.txt'),
             dict(test='array_architecture_test_POSTHOC (NEG-phase-insert)', status=('supported (post-hoc)' if r['P_posthoc'] <= ALPHA and r['shift_robust_share_posthoc'] >= ROB_MIN
                  else 'call, not shift-stable (post-hoc)' if r['P_posthoc'] <= ALPHA else 'unsupported (post-hoc)'),
                  question='same statistic; position null replaced after the timing check (addendum): unit bodies re-inserted at phase-matched positions of the E-excised module background',
                  statistic=f"T {r['T']:.2f} (NEG-shuffle median {np.median(r['Tsh']):.2f}; NEG-phase-insert median {np.median(r['Tin']):.2f}, p95 {pv95(r['Tin'])})",
                  module_or_T='as above', P_NEG_shuffle=round(r['P_shuffle'], 4), P_NEG_phase=f"insert {r['P_insert']:.4f}", P_NEG_uniform='',
                  q_or_P_call=f"P {r['P_posthoc']:.4f} (post-hoc, not the official call)", shift_robust_share=round(r['shift_robust_share_posthoc'], 3),
                  source='code/eh_e71_test.py insert_draw; addendum in PREDECLARATION file')]
    sec = [dict(test='secondary: NEG-shuffle-global', status='descriptive', statistic=f"T {r['T']:.2f} vs median {np.median(r['Tglob']):.2f}", P_NEG_shuffle=round(r['P_shuffle_global'], 4))]
    for nm in ('variant_only', 'tract_only', 'no_J'):
        T2, p2, med = r[nm]; sec.append(dict(test=f'secondary: T {nm}', status='descriptive', statistic=f'T {T2:.2f} vs NEG-shuffle median {med:.2f} (200 draws)', P_NEG_shuffle=round(p2, 4)))
    write_tsv(f'{RES}/E71_ARRAY_TEST_2026-11-23.tsv', trows + sec, list(trows[0].keys()), comments=[
        f'E71_ARRAY_TEST_2026-11-23 ({STAMP}). Mac (C. macrocephalus) Mac_SAT01513 block 9607. Rules predeclared in PREDECLARATION_E71_array_test_2026-11-23.txt.',
        'A supported array_architecture_test is local within-array architecture only: NOT a genome-wide E71 HMM validation, no other loci, no mechanism or ancestry.'])
    for x in trows + sec: log(x)
    # controls
    log('controls ...')
    rc_ = np.random.default_rng(7); ctrl = []
    for cname, k in (('NEG-DNA-shuffle-background', 0), ('POS-planted-k6', 6), ('POS-planted-k9', 9), ('POS-planted-k12', 12)):
        done = 0
        while done < CTRL_REP:
            sy = synth(A, mods, juncs, starts, isJ, mod, rc_, plant_k=k)
            if sy is None: continue
            B, nm_, nj_, info = sy
            rr = analyze(B, nm_, nj_, jseq, CTRL_NULL, rc_, do_shift=True)
            called = int(rr['P_array'] <= ALPHA and rr['shift_robust_share'] >= ROB_MIN)
            called_ph = int(rr['P_posthoc'] <= ALPHA and rr['shift_robust_share_posthoc'] >= ROB_MIN)
            ctrl.append(dict(control=cname, replicate=done, units=rr['n_units'], T=round(rr['T'], 2), T_NEG_shuffle_median=round(float(np.median(rr['Tsh'])), 2),
                             T_NEG_phase_median=round(float(np.median(rr['Tph'])), 2), P_NEG_shuffle=round(rr['P_shuffle'], 4), P_NEG_phase=round(rr['P_phase'], 4),
                             shift_robust_share=round(rr['shift_robust_share'], 3), P_array_le_005=int(rr['P_array'] <= ALPHA), called=called,
                             T_NEG_insert_median=round(float(np.median(rr['Tin'])), 2), P_NEG_insert=round(rr['P_insert'], 4),
                             shift_robust_share_posthoc=round(rr['shift_robust_share_posthoc'], 3), called_posthoc=called_ph, plant=info))
            done += 1
        log(cname, 'called', sum(c['called'] for c in ctrl if c['control'] == cname), 'posthoc', sum(c['called_posthoc'] for c in ctrl if c['control'] == cname), '/', CTRL_REP)
    write_tsv(f'{RES}/E71_ARRAY_CONTROLS_2026-11-23.tsv', ctrl, comments=[
        f'E71_ARRAY_CONTROLS_2026-11-23 ({STAMP}). Synthetic arrays from the real module DNA: unit segments permuted within modules (NEG-DNA-shuffle background); '
        'POS-planted = background + duplicated block of k unit segments written into another module (1 segment dropped, 2 % substitutions, one tract +-2 bp). '
        f'Same pipeline, {CTRL_NULL}-draw nulls; called = P_array <= 0.05 and shift-stable (>= 0.95 of {SHIFT_N} shift draws); called_posthoc = same with NEG-phase-insert in place of NEG-phase.'])
    cs = collections.defaultdict(list)
    for c in ctrl: cs[c['control']].append(c)
    summ = [dict(control=k, replicates=len(v), called=sum(c['called'] for c in v), call_rate=round(sum(c['called'] for c in v) / len(v), 3),
                 P_array_le_005=sum(c['P_array_le_005'] for c in v), T_median=float(np.median([c['T'] for c in v])),
                 called_posthoc=sum(c['called_posthoc'] for c in v), call_rate_posthoc=round(sum(c['called_posthoc'] for c in v) / len(v), 3)) for k, v in cs.items()]
    summ.append(dict(control='OBSERVED Mac_SAT01513', replicates=1, called=int(call == 'supported'), call_rate='', P_array_le_005=int(r['P_array'] <= ALPHA), T_median=round(r['T'], 2),
                     called_posthoc=int(r['P_posthoc'] <= ALPHA and r['shift_robust_share_posthoc'] >= ROB_MIN), call_rate_posthoc=''))
    write_tsv(f'{RES}/E71_ARRAY_CONTROLS_SUMMARY_2026-11-23.tsv', summ)
    for x in summ: log(x)
    np.savez_compressed(f'{RES}/_e71_figdata.npz', Tsh=r['Tsh'], Tph=r['Tph'], Tin=r['Tin'], Tglob=r['Tglob'], Tshift=r['Tshift'], T=r['T'],
                        ctrlT=np.array([c['T'] for c in ctrl]), ctrlname=np.array([c['control'] for c in ctrl]))
    log('done')


if __name__ == '__main__':
    main()
