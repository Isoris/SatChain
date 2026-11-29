"""ehmm_build.py (2026-11-22) - E-family inclusive HMM lane, spec v1.1 steps 2-4 (+ step-5 preview on the pilot arrays only).
READ-ONLY outside the lane folder. Inputs: the local-MSA pilot state (extras/E_msa_refinement_2026-11-22/RESULTS/emsa_state.pkl: copy
windows = v4 copy + 40 bp per side in motif reading, flagged junction E-like rows, NEG-shuffle / NEG-motif / NEG-tract windows),
compounds_v4 tables (element copies, catalogue blocks + module boundaries) and the genome FASTA (satutils.io.Fasta, as emsa_refine.py).

Per family (Mac_AC_E90, Mac_AC_E71, Mac_AC_E5, Gar_AC_E28, Gar_AC_E33, Mac_AC_E28):
 1 SPLIT by locus: copies grouped by catalogue block (array); the largest block goes to TRAIN, every other block (seeded random order) to
   the fold with fewer copies so far -> no block in both folds. Junction E-like rows (flagged in the pilot) are reported separately.
 2 CORE from TRAIN copies only: the pilot's refine() (copied verbatim in ehmm_pilotcore.py) is rerun on the training windows; no
   informative anchor / no core -> status no_model_core_not_reproducible (no model forced).
 3 PROFILE trained on the core alignment of the training copies (match = core columns, insert = MSA columns between them); terminal
   states = the training run's ambiguous terminal columns (weight W_TERM = 0.25). Model + score: see ehmm_core.py.
 4 CONTROLS: the pilot's NEG-shuffle / NEG-motif / NEG-tract windows, split at random (seed) into a CALIBRATION half and an EVALUATION half;
   POS-synthetic = training consensus with 1, 2 or 3 edits (substitution 0.5, 1-bp insertion 0.25, 1-bp deletion 0.25) inserted in the
   centre of NEG-tract windows (40 per edit count).
 5 THRESHOLD (bits, full model vs motif-only null) chosen on TRAIN copies + CALIBRATION controls only: the value maximising Youden J
   (train sensitivity - max NEG false-positive share) subject to a false-positive share <= 0.05 in every NEG type, floored at 0 bits.
   Applied once to the held-out copies, the evaluation-half controls and POS-synthetic.
 6 BOUNDARIES: posterior spread (95 % interval width, SD) of core start / end and envelope ends per copy; alternative starts/ends whose
   best (max-marginal) path is within 2 bits of the Viterbi path; agreement of the HMM core with the pilot's refined core (+-1 bp).
 7 FOLD B (robustness): the roles of the folds swapped (needs >= 8 copies in the held-out fold): core re-derived, model, threshold,
   sensitivity on the original training copies; core B vs core A edits.
 8 MODULE ORDER + PREVIEW: every catalogue block of the family in the pilot's emsa_modules.tsv is scanned (both strands, multi-hit
   Viterbi, each segment rescored on core +- 40 bp, kept when >= threshold); HMM calls replace the family's v4 copies; module tokens
   (pilot rule: element per module by copy midpoint) are compared exactly and with repeat counts collapsed. HMM calls overlapping >= 50 %
   of their core with another element's v4 copy are 'conflict' and not added (no double counting).
    BP BOOKKEEPING RULE (preview): every base is counted once: core bases -> E family; envelope-only (terminal) bases -> the adjacent
   primitive tract (they stay listed in the envelope interval); calls overlapping between strands or families -> the higher score keeps
   the bases, the other call is dropped.
NEG-shuffle windows whose shuffled element equals the source element are dropped (not negatives); the count is reported.
STATUS (rules fixed before the run):
   FAIL         if held-out sensitivity < 0.70, or any evaluation NEG false-positive share > 0.10, or POS-synthetic sensitivity < 0.70,
                or train sensitivity at the threshold < 0.70.
   PROVISIONAL  if not FAIL and any of: core 5-11 bp; held-out copies < 10; held-out sensitivity < 0.80; any NEG false-positive share
                > 0.05; POS sensitivity < 0.80; fold-B core differs from the training core or fold B not testable; module order changed
                in a CONFIRMED or CANDIDATE block.
   PASS         otherwise.
Writes RESULTS/ (tables listed in the report) and RESULTS/ehmm_state.pkl. usage: python -I ehmm_build.py (no arguments)."""
import sys, os, site, pickle, random, collections, re, time, math
sys.path.append(site.getusersitepackages())
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
sys.path.insert(0, 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15/code')
import numpy as np, edlib
import ehmm_pilotcore as pc, ehmm_core as H
from satutils import io

V9 = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18'; X = f'{V9}/extras'; C4 = f'{X}/compounds_v4'; PILOT = f'{X}/E_msa_refinement_2026-11-22'
LANE = f'{X}/E_family_HMM_library_2026-11-22'; RES = f'{LANE}/RESULTS'; os.makedirs(RES, exist_ok=True)
FAMS = ['Mac_AC_E90', 'Mac_AC_E71', 'Mac_AC_E5', 'Gar_AC_E28', 'Gar_AC_E33', 'Mac_AC_E28']
SEED = 20261122; NPOS = 40; FP_MAX = 0.05; SCAN_PAD = 60; WFLK = 40
LOG = open(f'{RES}/run.log', 'w')
def say(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); LOG.write(s + '\n'); LOG.flush()


def split_blocks(rows, seed):
    cnt = collections.Counter(r['block'] for r in rows); blocks = sorted(cnt, key=lambda b: (-cnt[b], b))
    train = {blocks[0]}; test = set(); nA = cnt[blocks[0]]; nB = 0; rest = blocks[1:]; random.Random(seed).shuffle(rest)
    for b in rest:
        if nB < nA: test.add(b); nB += cnt[b]
        else: train.add(b); nA += cnt[b]
    return train, test


def core_alignment(R, rows):
    """A2M-style core alignment from a refine() result: match columns upper / '-', insert columns lower / '.'; rows with a missing
    ('.') match column are skipped. Returns mask, list of (rid, aligned string)"""
    main = R['main']; cL, cR = R['cL'], R['cR']; c0, c1 = main[cL], main[cR]; ms = set(main[cL:cR + 1])
    mask = ''.join('M' if c in ms else 'I' for c in range(c0, c1 + 1)); out = []
    for r in rows:
        if r.get('kind') != 'copy' or 'line' not in r: continue
        seg = r['line'][c0:c1 + 1]
        if any(ch == '.' for ch, m in zip(seg, mask) if m == 'M'): continue
        a = ''.join((ch.upper() if ch != '.' else '-') if m == 'M' else (ch.lower() if ch not in '.-' else '.') for ch, m in zip(seg, mask))
        out.append((r['rid'], a))
    return mask, out


def terminals(R):
    cons, cf = R['cons'], R['cfreq']; cL, cR = R['cL'], R['cR']
    tl = [(cons[k], float(cf[k])) for k in range(cL - R.get('ambL', 0), cL)]
    tr = [(cons[k], float(cf[k])) for k in range(cR + 1, cR + 1 + R.get('ambR', 0))]
    return tl, tr


def build_model(train_rows, label):
    rows = [{k: v for k, v in r.items() if k not in ('line', 'wcol', 'seg', 'eLk', 'eRk', 'ah', 'anchored')} for r in train_rows]   # drop pilot-derived fields
    R = pc.refine(rows, label)
    if not R or not R.get('core'): return None, R, None
    mask, aln = core_alignment(R, rows); tl, tr = terminals(R)
    prof = H.train_profile((mask, [a for _, a in aln]), tl, tr)
    return prof, R, (mask, aln)


def choose_threshold(train_scores, calib):
    """calib = {type: scores}; candidates = all observed scores (+ 0); maximise J s.t. FP <= FP_MAX per type, tau >= 0"""
    cand = sorted(set([0.0] + [s + 1e-9 for v in calib.values() for s in v] + list(train_scores)))
    best = None
    for t in cand:
        if t < 0: continue
        fp = max(np.mean(np.array(v) >= t) for v in calib.values())
        if fp > FP_MAX: continue
        sens = float(np.mean(np.array(train_scores) >= t)); J = sens - fp
        if best is None or J > best[0] + 1e-12: best = (J, t, sens, fp)
    return best[1], best[2], best[3]


def mutate(core, n, r):
    s = list(core); kinds = []
    for _ in range(n):
        k = r.random(); p = r.randrange(len(s))
        if k < 0.5: s[p] = r.choice([b for b in 'ACGT' if b != s[p]]); kinds.append('sub')
        elif k < 0.75: s.insert(p, r.choice('ACGT')); kinds.append('ins')
        else: del s[p]; kinds.append('del')
    return ''.join(s), '+'.join(kinds)


def pct(v, q): return float(np.percentile(v, q)) if len(v) else float('nan')


def coords_of(r, i0, i1):
    a, b = int(r['start0']), int(r['end'])
    if r['strand'] == '+': return a - WFLK + i0, a - WFLK + i1
    return b + WFLK - i1, b + WFLK - i0


def evaluate(fam, st, d4, FA, catal):
    G = st['G']; allrows = st['rows']; rows = [r for r in allrows if r['kind'] == 'copy']; jrows = [r for r in allrows if r['kind'] == 'junction']
    tr_b, te_b = split_blocks(rows, SEED)
    train = [r for r in rows if r['block'] in tr_b]; test = [r for r in rows if r['block'] in te_b]
    jtest = [r for r in jrows if r['block'] in te_b and r['block'] not in tr_b]
    split_rows = [dict(genome=G, family=fam, block=b, fold='train' if b in tr_b else 'held-out', copies=sum(r['block'] == b for r in rows),
                       junction_E_like_rows=sum(r['block'] == b for r in jrows)) for b in sorted(set(r['block'] for r in rows), key=int)]
    say(fam, 'copies', len(rows), 'train', len(train), 'in', len(tr_b), 'blocks; held-out', len(test), 'in', len(te_b), 'blocks; junction held-out', len(jtest))
    t0 = time.time(); prof, R, aln = build_model(train, f'{fam} train')
    out = dict(fam=fam, G=G, split=split_rows, n_train=len(train), n_test=len(test), n_jtest=len(jtest), pilot_core=st['R'].get('profile', ''),
               train_R=dict((k, R.get(k)) for k in ('anchor', 'anchor_share', 'profile', 'ext_profile', 'core_len', 'unique', 'motiflike', 'ambL_seq', 'ambR_seq',
                                                   'unitL', 'unitR', 'altL', 'altR')) if R else {}, role=st['role'], ref=st['ref'])
    if prof is None:
        out['status'] = 'no_model_core_not_reproducible'; out['reason'] = 'no informative anchor/core in the training copies (anchor share %.2f)' % (R['anchor_share'] if R else 0)
        say(fam, out['status'], out['reason'], f'{time.time() - t0:.0f}s'); return out
    mask, al = aln
    say(fam, 'train core', R['profile'], 'pilot core', st['R'].get('profile'), 'terminals', R.get('ambL_seq'), '|', R.get('ambR_seq'), 'aln rows', len(al), f'{time.time() - t0:.0f}s')
    S = H.Scorer(prof); out.update(prof=prof, mask=mask, aln=al, train_ids=[r['rid'] for r in train], test_ids=[r['rid'] for r in test])
    # controls: calibration / evaluation halves
    rr = random.Random(SEED + 1); ctrl = {}
    for nm in ('NEG-shuffle', 'NEG-motif', 'NEG-tract'):
        cr = list(st['ctrl'][nm]['rows'])
        if nm == 'NEG-shuffle':                     # a shuffle that returned the source element unchanged is not a negative
            n0 = len(cr); cr = [r for r in cr if r['w'][r['e0']:r['e1']] != r['seq']]; out['neg_shuffle_identical_dropped'] = n0 - len(cr)
            out['neg_shuffle_containing_train_core'] = sum(prof['cons'] in r['w'][r['e0'] - 2:r['e1'] + 2] for r in cr)
        idx = list(range(len(cr))); rr.shuffle(idx); h = len(idx) // 2
        ctrl[nm] = dict(calib=[cr[i] for i in idx[:h]], eval=[cr[i] for i in idx[h:]])
    # POS-synthetic
    rp = random.Random(SEED + 2); tracts = st['ctrl']['NEG-tract']['rows']; pos = []
    for n_ed in (1, 2, 3):
        for k in range(NPOS):
            tw = tracts[rp.randrange(len(tracts))]['w']; mid = len(tw) // 2; m, kinds = mutate(prof['cons'], n_ed, rp)
            pos.append(dict(rid=f'POS{n_ed}_{k}', kind='POS-synthetic', w=tw[:mid] + m + tw[mid:], truth=(mid, mid + len(m)), edits=n_ed, edit_kinds=kinds, ins=m))
    # scores
    T0 = time.time(); score_rows = []
    def cen(r): return r['truth'] if 'truth' in r else (int(r['e0']), int(r['e1']))
    def sc(r, setname, extra=None):
        v = S.score(r['w'], comparator=True, centre=cen(r)); d = dict(family=fam, set=setname, id=r['rid'], block=r.get('block', ''), bits=round(float(v['bits']), 3),
                                                    bits_vs_iid_background=round(float(v['bits_vs_iid_background']), 3))
        if extra: d.update(extra)
        score_rows.append(d); return d
    for r in train: sc(r, 'train')
    for r in test: sc(r, 'held-out')
    for r in jtest: sc(r, 'held-out junction E-like (flagged)')
    for nm, h in ctrl.items():
        for half in ('calib', 'eval'):
            for r in h[half]: sc(r, f'{nm} {half}')
    for r in pos: sc(r, 'POS-synthetic', dict(edits=r['edits'], edit_kinds=r['edit_kinds']))
    say(fam, 'scored', len(score_rows), f'{time.time() - T0:.0f}s')
    say(fam, 'NEG-shuffle identical to source dropped', out['neg_shuffle_identical_dropped'], '; remaining containing the exact training core', out['neg_shuffle_containing_train_core'])
    def get(setname, key='bits'): return [x[key] for x in score_rows if x['set'] == setname]
    tau, tr_sens, cal_fp = choose_threshold(get('train'), {nm: get(f'{nm} calib') for nm in ctrl})
    tau_iid, tr_sens_iid, _ = choose_threshold(get('train', 'bits_vs_iid_background'), {nm: get(f'{nm} calib', 'bits_vs_iid_background') for nm in ctrl})
    for x in score_rows: x['pass_threshold'] = x['bits'] >= tau
    hcb = [x for x, r in zip([y for y in score_rows if y['set'] == 'held-out'], test) if pc.win_hit(prof['cons'], r)[0] >= 80]
    out['heldout_core_bearing'] = dict(n=len(hcb), sens=round(float(np.mean([x['bits'] >= tau for x in hcb])), 3) if hcb else float('nan'))
    ho = get('held-out'); ho_sens = float(np.mean(np.array(ho) >= tau)) if ho else float('nan')
    m = dict(threshold_bits=round(tau, 3), train_sens=round(tr_sens, 3), calib_max_fp=round(cal_fp, 3), heldout_sens=round(ho_sens, 3) if ho else float('nan'),
             heldout_junction_sens=round(float(np.mean(np.array(get('held-out junction E-like (flagged)')) >= tau)), 3) if jtest else float('nan'),
             pos_sens=round(float(np.mean(np.array(get('POS-synthetic')) >= tau)), 3),
             pos_sens_by_edits={k: round(float(np.mean([x['bits'] >= tau for x in score_rows if x['set'] == 'POS-synthetic' and x['edits'] == k])), 3) for k in (1, 2, 3)},
             threshold_iid_bits=round(tau_iid, 3), train_sens_iid=round(tr_sens_iid, 3),
             heldout_sens_iid=round(float(np.mean(np.array(get('held-out', 'bits_vs_iid_background')) >= tau_iid)), 3) if ho else float('nan'))
    for nm in ctrl:
        m[f'fp_{nm}'] = round(float(np.mean(np.array(get(f'{nm} eval')) >= tau)), 3)
        m[f'fp_{nm}_iid'] = round(float(np.mean(np.array(get(f'{nm} eval', 'bits_vs_iid_background')) >= tau_iid)), 3)
        m[f'n_{nm}_eval'] = len(get(f'{nm} eval'))
        # the threshold that the iid comparator would need for the same FP rule, and how the motif null changes NEG separation
    say(fam, 'threshold', m)
    # boundaries on copies (train + held-out) and POS
    T0 = time.time(); bnd = []; pilot_seg = {r['rid']: r.get('seg') for r in allrows}
    for setname, rs in (('train', train), ('held-out', test), ('POS-synthetic', pos)):
        for r in rs:
            b = S.boundaries(r['w'], cen(r)); vb = b['viterbi']
            d = dict(family=fam, set=setname, id=r['rid'], block=r.get('block', ''), bits=round(float(S.score(r['w'], centre=cen(r))['bits']), 3),
                     core_start_map=b['core_start']['map'], core_end_map=b['core_end']['map'], core_start_ci95_bp=b['core_start']['ci_width'],
                     core_end_ci95_bp=b['core_end']['ci_width'], core_start_sd=round(b['core_start']['sd'], 3), core_end_sd=round(b['core_end']['sd'], 3),
                     env_start_map=b['env_start']['map'], env_end_map=b['env_end']['map'], env_start_ci95_bp=b['env_start']['ci_width'], env_end_ci95_bp=b['env_end']['ci_width'],
                     alt_core_starts_within_2bits=len(b['core_start']['alt']), alt_core_ends_within_2bits=len(b['core_end']['alt']),
                     alt_core_start_offsets=';'.join(f'{t - vb["core"][0]:+d}' for t in b['core_start']['alt']),
                     alt_core_end_offsets=';'.join(f'{t - vb["core"][1]:+d}' for t in b['core_end']['alt']),
                     viterbi_core=f'{vb["core"][0]}-{vb["core"][1]}', viterbi_envelope=f'{vb["env"][0]}-{vb["env"][1]}', viterbi_terminal_L=vb['n_termL'],
                     viterbi_terminal_R=vb['n_termR'], viterbi_inserts=vb['n_insert'], window_len=len(r['w']))
            if setname != 'POS-synthetic':
                gs, ge = coords_of(r, *vb['core']) if vb['core'][0] >= 0 else ('', ''); es, ee = coords_of(r, *vb['env']) if vb['env'][0] >= 0 else ('', '')
                ps = pilot_seg.get(r['rid'])
                d.update(chrom=r['chrom'], strand=r['strand'], v4_start0=r['start0'], v4_end=r['end'], hmm_core_start0=gs, hmm_core_end=ge, hmm_env_start0=es, hmm_env_end=ee,
                         pilot_core_window=f'{ps[0]}-{ps[1]}' if ps else '', hmm_vs_pilot_core_within_1bp=(abs(ps[0] - vb['core'][0]) <= 1 and abs(ps[1] - vb['core'][1]) <= 1) if ps else '')
            else:
                d.update(truth=f'{r["truth"][0]}-{r["truth"][1]}', edits=r['edits'], start_err_bp=abs(b['core_start']['map'] - r['truth'][0]), end_err_bp=abs(b['core_end']['map'] - r['truth'][1]))
            bnd.append(d)
    say(fam, 'boundaries', len(bnd), f'{time.time() - T0:.0f}s')
    cp = [x for x in bnd if x['set'] != 'POS-synthetic']; hob = [x for x in bnd if x['set'] == 'held-out']; pb = [x for x in bnd if x['set'] == 'POS-synthetic']
    m.update(core_start_ci95_median_bp=pct([x['core_start_ci95_bp'] for x in cp], 50), core_end_ci95_median_bp=pct([x['core_end_ci95_bp'] for x in cp], 50),
             core_start_ci95_p90_bp=pct([x['core_start_ci95_bp'] for x in cp], 90), core_end_ci95_p90_bp=pct([x['core_end_ci95_bp'] for x in cp], 90),
             env_start_ci95_median_bp=pct([x['env_start_ci95_bp'] for x in cp], 50), env_end_ci95_median_bp=pct([x['env_end_ci95_bp'] for x in cp], 50),
             share_alt_core_start=round(float(np.mean([x['alt_core_starts_within_2bits'] > 1 for x in cp])), 3),
             share_alt_core_end=round(float(np.mean([x['alt_core_ends_within_2bits'] > 1 for x in cp])), 3),
             share_terminal_used=round(float(np.mean([x['viterbi_terminal_L'] + x['viterbi_terminal_R'] > 0 for x in cp])), 3),
             share_hmm_vs_pilot_core_1bp=round(float(np.mean([x['hmm_vs_pilot_core_within_1bp'] for x in cp if x['hmm_vs_pilot_core_within_1bp'] != ''])), 3),
             pos_start_err_median=pct([x['start_err_bp'] for x in pb], 50), pos_end_err_median=pct([x['end_err_bp'] for x in pb], 50),
             pos_boundary_within_1bp=round(float(np.mean([x['start_err_bp'] <= 1 and x['end_err_bp'] <= 1 for x in pb])), 3))
    # fold B
    fb = dict(testable=len(test) >= 8)
    if fb['testable']:
        profB, RB, _ = build_model(test, f'{fam} foldB')
        if profB is None: fb.update(core_B='', edits='no core', sens_on_A=float('nan'), threshold_B=float('nan'))
        else:
            SB = H.Scorer(profB)
            tsc = [float(SB.score(r['w'], centre=cen(r))['bits']) for r in test]
            cal = {nm: [float(SB.score(r['w'], centre=cen(r))['bits']) for r in ctrl[nm]['calib']] for nm in ctrl}
            tB, _, _ = choose_threshold(tsc, cal)
            sA = float(np.mean([SB.score(r['w'], centre=cen(r))['bits'] >= tB for r in train]))
            fb.update(core_B=RB['profile'], edits=edlib.align(RB['profile'], R['profile'], mode='NW')['editDistance'], sens_on_A=round(sA, 3), threshold_B=round(tB, 3))
    else: fb.update(core_B='', edits='not testable (< 8 held-out copies)', sens_on_A=float('nan'), threshold_B=float('nan'))
    say(fam, 'fold B', fb)
    out.update(metrics=m, foldB=fb, scores=score_rows, bounds=bnd, tau=tau, pos=[dict(id=p['rid'], edits=p['edits'], kinds=p['edit_kinds'], seq=p['ins']) for p in pos])
    # module order + preview scan
    T0 = time.time(); out.update(module_scan(fam, G, S, tau, d4, FA, catal)); say(fam, 'module scan', f'{time.time() - T0:.0f}s')
    # status
    fail = []; prov = []
    if not (ho_sens >= 0.70): fail.append(f'held-out sensitivity {ho_sens:.2f} < 0.70')
    mfp = max(m[f'fp_{nm}'] for nm in ctrl)
    if mfp > 0.10: fail.append('NEG false-positive share ' + ', '.join(f'{nm} {m["fp_" + nm]:.2f}' for nm in ctrl if m['fp_' + nm] > 0.10) + ' > 0.10')
    if m['pos_sens'] < 0.70: fail.append(f'POS-synthetic sensitivity {m["pos_sens"]:.2f} < 0.70')
    if tr_sens < 0.70: fail.append(f'train sensitivity at threshold {tr_sens:.2f} < 0.70')
    L = prof['L']
    if 5 <= L <= 11: prov.append(f'core {L} bp (5-11 bp)')
    if len(test) < 10: prov.append(f'held-out copies {len(test)} < 10')
    if 0.70 <= ho_sens < 0.80: prov.append(f'held-out sensitivity {ho_sens:.2f} < 0.80')
    if 0.05 < mfp <= 0.10: prov.append(f'max NEG false-positive share {mfp:.2f} > 0.05')
    if 0.70 <= m['pos_sens'] < 0.80: prov.append(f'POS sensitivity {m["pos_sens"]:.2f} < 0.80')
    if not fb['testable'] or fb['edits'] != 0: prov.append('fold-B core ' + ('not testable' if not fb['testable'] else f'differs ({fb["edits"]} edits: {fb["core_B"] or "no core"})'))
    if out['mod_summary']['confirmed_candidate_blocks_order_changed']: prov.append(f'module order changed in {out["mod_summary"]["confirmed_candidate_blocks_order_changed"]} CONFIRMED/CANDIDATE block(s)')
    out['status'] = 'FAIL' if fail else ('PROVISIONAL' if prov else 'PASS'); out['reason'] = '; '.join(fail + prov) or 'all PASS criteria met'
    say(fam, 'STATUS', out['status'], out['reason'])
    return out


def module_scan(fam, G, S, tau, d4, FA, catal):
    mods = [r for r in pc.read(f'{PILOT}/RESULTS/emsa_modules.tsv') if r['element_v4'] == fam]
    motif = 'AC'; short = lambda e: e.split('_')[-1]; calls = []; mrows = []
    for mr in mods:
        b = mr['block']; cr = catal[(G, b)]; a0, a1 = int(cr['start0']), int(cr['end']); chrom = cr['chrom']
        lo = max(0, a0 - SCAN_PAD); seq = FA[G].get(chrom, lo, a1 + SCAN_PAD); n = len(seq); bc = []
        for strand in ('+', '-'):
            s = seq if strand == '+' else H.rc(seq)
            for es, ee, cs, ce in S.scan_seq(s):
                w0 = max(0, cs - WFLK); w1 = min(n, ce + WFLK); win = s[w0:w1]
                ctr = (cs - w0, ce - w0); bits = float(S.score(win, centre=ctr)['bits'])
                if bits < tau: continue
                bd = S.boundaries(win, ctr); vb = bd['viterbi']
                c0, c1 = w0 + vb['core'][0], w0 + vb['core'][1]; e0, e1 = w0 + vb['env'][0], w0 + vb['env'][1]
                g = (lambda p, q: (lo + p, lo + q)) if strand == '+' else (lambda p, q: (lo + n - q, lo + n - p))
                gc = g(c0, c1); ge = g(e0, e1)
                bc.append(dict(genome=G, family=fam, block=b, chrom=chrom, strand=strand, core_start0=gc[0], core_end=gc[1], env_start0=ge[0], env_end=ge[1],
                               core_bp=gc[1] - gc[0], envelope_bp=ge[1] - ge[0], terminal_bp_to_tract=(ge[1] - ge[0]) - (gc[1] - gc[0]), bits=round(bits, 2),
                               core_start_ci95_bp=bd['core_start']['ci_width'], core_end_ci95_bp=bd['core_end']['ci_width'],
                               alt_starts_2bits=len(bd['core_start']['alt']), alt_ends_2bits=len(bd['core_end']['alt']), hmm_core_seq=s[c0:c1]))
        # strand merge: overlapping cores -> higher score keeps the bases
        bc.sort(key=lambda c: -c['bits']); kept = []
        for c in bc:
            if any(c['core_start0'] < k['core_end'] and k['core_start0'] < c['core_end'] for k in kept): c['bookkeeping'] = 'dropped: overlaps a higher-scoring call'; continue
            c['bookkeeping'] = 'kept'; kept.append(c)
        cps = [c for c in d4[G]['cp'] if c['block'] == b and c['motif'] == motif]
        fam_cp = [(int(c['start0']), int(c['end'])) for c in cps if c['element'] == fam]
        oth = [(int(c['start0']), int(c['end']), short(c['element'])) for c in cps if c['element'] != fam]
        ov = lambda a, bb: max(0, min(a[1], bb[1]) - max(a[0], bb[0]))
        for c in kept:
            iv = (c['core_start0'], c['core_end']); ev = (c['env_start0'], c['env_end'])
            c['v4_family_copy_overlap'] = any(ov(ev, f) > 0 for f in fam_cp)
            conf = [o[2] for o in oth if ov(iv, o) >= 0.5 * (iv[1] - iv[0])]
            c['conflict_other_v4_element'] = ','.join(conf)
            if conf and not c['v4_family_copy_overlap']: c['bookkeeping'] = 'not added: core overlaps another v4 element (no double counting)'
        added = [c for c in kept if c['bookkeeping'] == 'kept']
        lost = [f for f in fam_cp if not any(ov((c['env_start0'], c['env_end']), f) > 0 for c in added)]
        gained = [c for c in added if not c['v4_family_copy_overlap']]
        bounds = [int(x) for x in cr['module_boundaries'].split(' / ') if x.strip()]
        orig = [(int(c['start0']), int(c['end']), short(c['element'])) for c in cps]
        new = oth + [(c['core_start0'], c['core_end'], short(fam)) for c in added]
        to, tn = pc.tokens(orig, bounds, a0, a1), pc.tokens(new, bounds, a0, a1)
        col = lambda t: re.sub(r'x\d+', '', t).split()
        collapse = lambda t: [e for i, e in enumerate(col(t)) if i == 0 or e != col(t)[i - 1]]
        ch_exact = sum(x != y for x, y in zip(to, tn)); ch_order = sum(collapse(x) != collapse(y) for x, y in zip(to, tn))
        mrows.append(dict(genome=G, family=fam, block=b, chrom=chrom, start0=a0, end=a1, catalogue_class=cr['class'], catalogue_promoted_class=cr.get('promoted_class') or 'NOT_PROMOTED', modules=len(to),      # round F1c: promoted view carried beside the class
 v4_family_copies=len(fam_cp),
                          hmm_calls_kept=len(added), v4_copies_without_hmm_call=len(lost), hmm_calls_without_v4_copy=len(gained),
                          hmm_calls_conflicting_other_element=sum(1 for c in kept if c['bookkeeping'].startswith('not added')),
                          modules_changed_exact=ch_exact, modules_changed_order_collapsed=ch_order, element_order_v4=' | '.join(to[:12]), element_order_hmm=' | '.join(tn[:12])))
        calls += bc
    ms = dict(blocks=len(mrows), modules=sum(r['modules'] for r in mrows), v4_copies=sum(r['v4_family_copies'] for r in mrows), hmm_calls=sum(r['hmm_calls_kept'] for r in mrows),
              lost=sum(r['v4_copies_without_hmm_call'] for r in mrows), gained=sum(r['hmm_calls_without_v4_copy'] for r in mrows),
              conflicts=sum(r['hmm_calls_conflicting_other_element'] for r in mrows),
              modules_changed_exact=sum(r['modules_changed_exact'] for r in mrows), modules_changed_order=sum(r['modules_changed_order_collapsed'] for r in mrows),
              confirmed_candidate_blocks_order_changed=sum(1 for r in mrows if r['catalogue_class'] in ('CONFIRMED', 'CANDIDATE') and r['modules_changed_order_collapsed']),
              confirmed_candidate_blocks_exact_changed=sum(1 for r in mrows if r['catalogue_class'] in ('CONFIRMED', 'CANDIDATE') and r['modules_changed_exact']),
              # round F1c (2026-11-29): the same two counts on the PROMOTED view, ADDED. The counts above (observed class CONFIRMED / CANDIDATE) are unchanged and
              # still drive the PROVISIONAL flag of the family (evaluate()): there the class is a caution trigger, and reading the promoted view would switch the
              # caution off while nothing is promoted. Which of the two a report states = open decision (receipt F1c).
              promoted_confirmed_blocks_order_changed=sum(1 for r in mrows if r['catalogue_promoted_class'] == 'CONFIRMED' and r['modules_changed_order_collapsed']),
              promoted_confirmed_blocks_exact_changed=sum(1 for r in mrows if r['catalogue_promoted_class'] == 'CONFIRMED' and r['modules_changed_exact']))
    say(fam, 'modules', ms)
    return dict(calls=calls, mod_rows=mrows, mod_summary=ms)


if __name__ == '__main__':
    T = time.time()
    S = pickle.load(open(f'{PILOT}/RESULTS/emsa_state.pkl', 'rb'))
    d4 = {G: dict(cp=pc.read(f'{C4}/{G}_element_copies.tsv')) for G in ('Gar', 'Mac')}
    catal = {(r['genome'], r['block']): r for r in pc.read(f'{C4}/catalogue/catalogue_all.tsv')}
    FA = {G: io.Fasta(f'F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_{G}/fClaHyb_{G}_genome/fClaHyb_{G}_LG.fa') for G in ('Gar', 'Mac')}
    only = os.environ.get('EHMM_ONLY', '')
    OUT = {}
    for fam in FAMS:
        if only and fam not in only.split(','): continue
        OUT[fam] = evaluate(fam, S[fam], d4, FA, catal)
    # cross-family bookkeeping (released or not, all scanned calls): overlapping kept calls between families -> higher score keeps bases
    allc = sorted([c for o in OUT.values() for c in o.get('calls', []) if c['bookkeeping'] == 'kept'], key=lambda c: -c['bits']); held = []
    for c in allc:
        if any(c['genome'] == k['genome'] and c['chrom'] == k['chrom'] and c['core_start0'] < k['core_end'] and k['core_start0'] < c['core_end'] for k in held):
            c['bookkeeping'] = 'dropped: overlaps a higher-scoring call of another family'
        else: held.append(c)
    pickle.dump(OUT, open(f'{RES}/ehmm_state.pkl' if not only else f'{RES}/ehmm_state_partial.pkl', 'wb'))
    say('done', f'{time.time() - T:.0f}s')
