"""epm_modules.py (2026-11-23) - Task 4: (motif)n-E module test per run, NEG- / POS- controls; writes the final period-aware E table.
Needs RESULTS/_stage1.pkl.gz (epm_build.py) and E_NESTED_PERIODICITY_2026-11-23.tsv (epm_nested.py). usage: python -I epm_modules.py

Tested unit = one E family in one SAT run (same direct / proximity-only status) with >= 3 copies. Positions = copy starts (genome strand).
Statistic S (module regularity): d = consecutive start-to-start distances, M = median(d) (module length, start-to-start),
  tol = max(4 bp, 5 % of M); a distance is a module hit when |d - k*M| <= tol for k = round(d / M) in 1..3 (k = 2, 3 allow skipped slots);
  S = share of distances that are hits.
Null region = [first start - M, last start + M] clipped to the SAT run (proximity-only: not clipped); the same span for every control.
  NEG-uniform  : the same number of starts re-drawn uniformly in the null region (1000 draws).
  NEG-phase    : as NEG-uniform, but each start keeps the residue (start mod p) of a real copy, p = modal host local period (<= 12 bp);
                 tests regularity beyond the motif phase. Not run when the host period is > 12 bp or absent (P_phase = P_uniform then).
  P = (1 + #draws with S >= S_obs) / 1001 per null; P_module = max(P_uniform, P_phase); BH q per species over all tested units.
Shift robustness (as ehmm_architecture.py): 200 draws, each start shifted by U{-2..+2} (boundary) + one of {-2, 0, +2} (phase, one AC
  unit); a draw keeps the call when both P <= 0.05 against the stored null draws. phase_shift_stable = yes when >= 0.95 of draws keep it.
Call: module support = q <= 0.05 and phase_shift_stable; 'module call, not shift-stable' = q <= 0.05 only; else no module support.
POS- controls: 300 tested units (direct, seed fixed); n = copies (3-30), M = observed M clipped to 12-200 bp, starts x0 + j*M + U{-1..1}
  planted inside the real SAT run; POS-planted-full, POS-planted-30pct-slots-missing (>= 3 kept), POS-planted-shifted (+ the robustness
  shift on every planted copy). NEG- controls: the same units with the observed starts replaced by one NEG-uniform / NEG-phase draw.
  Controls use P <= 0.05 + shift-stable (no BH), so their call rates bound the per-unit rule.
"""
import os, sys, pickle, gzip, collections, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from epm_common import *

NULL_N, ROB_N, ALPHA, ROB_MIN = 1000, 200, 0.05, 0.95
t0 = time.time()
def log(*a): print(f'[{time.time() - t0:7.1f}s]', *a, flush=True)


def S_mat(X):
    """X = (N, n) sorted starts -> S per row, M per row"""
    d = np.diff(X, axis=1).astype(float); M = np.median(d, axis=1)
    Mx = np.where(M > 0, M, np.nan)[:, None]; tol = np.maximum(4.0, 0.05 * Mx)
    k = np.rint(d / Mx); hit = (k >= 1) & (k <= 3) & (np.abs(d - k * Mx) <= tol)
    S = np.where(M > 0, hit.mean(axis=1), 0.0)
    return S, M


def draw_uniform(rng, n, lo, hi, N):
    hi = max(hi, lo + n)
    return np.sort(rng.integers(lo, hi, size=(N, n)), axis=1)


def draw_phase(rng, n, lo, hi, N, residues, p):
    U = rng.integers(lo, max(hi, lo + n), size=(N, n))
    R = np.array([rng.permutation(residues) for _ in range(N)])
    return np.sort(U - (U % p) + R, axis=1)


def test_unit(x, lo, hi, p, rng, nulls=None):
    x = np.sort(np.asarray(x)); n = len(x)
    Sobs, Mobs = S_mat(x[None, :]); Sobs = float(Sobs[0])
    if nulls is None:
        Nu, _ = S_mat(draw_uniform(rng, n, lo, hi, NULL_N))
        if p and p <= 12:
            res = np.asarray(x) % p; Np, _ = S_mat(draw_phase(rng, n, lo, hi, NULL_N, res, p))
        else: Np = None
        nulls = (Nu, Np)
    Nu, Np = nulls
    Pu = (1 + int((Nu >= Sobs).sum())) / (NULL_N + 1)
    Pp = (1 + int((Np >= Sobs).sum())) / (NULL_N + 1) if Np is not None else Pu
    # shift robustness
    sh = rng.integers(-2, 3, size=(ROB_N, n)) + rng.choice([-2, 0, 2], size=(ROB_N, n))
    Sr, _ = S_mat(np.sort(x[None, :] + sh, axis=1))
    Pru = (1 + (Nu[None, :] >= Sr[:, None]).sum(axis=1)) / (NULL_N + 1)
    Prp = (1 + (Np[None, :] >= Sr[:, None]).sum(axis=1)) / (NULL_N + 1) if Np is not None else Pru
    rob = float(((Pru <= ALPHA) & (Prp <= ALPHA)).mean())
    return dict(S=Sobs, M=float(Mobs[0]), P_uniform=Pu, P_phase=Pp, P_module=max(Pu, Pp), robust_share=rob,
                S_NEG_uniform_mean=float(Nu.mean()), S_NEG_phase_mean=float(Np.mean()) if Np is not None else float('nan'), nulls=nulls)


def bh(ps):
    ps = np.asarray(ps, float); n = len(ps); o = np.argsort(ps); q = np.empty(n)
    run = 1.0
    for i in range(n - 1, -1, -1):
        run = min(run, ps[o[i]] * n / (i + 1)); q[o[i]] = run
    return q


def modal(vals):
    c = collections.Counter(v for v in vals if v not in ('', None))
    return c.most_common(1)[0][0] if c else ''


def main():
    with gzip.open(f'{RES}/_stage1.pkl.gz', 'rb') as fh: rows = pickle.load(fh)
    nested = {r['E_family']: r for r in read_tsv(f'{RES}/E_NESTED_PERIODICITY_2026-11-23.tsv')}
    grp = collections.defaultdict(list)
    for r in rows: grp[(r['species'], r['SAT_run'], r['E_family'], r['direct_run_overlap'])].append(r)
    units = [(k, sorted(g, key=lambda r: int(r['E_start']))) for k, g in grp.items() if len(g) >= 3]
    log('units with >= 3 copies:', len(units))
    # copy sequences for variant counts
    seqs = {}
    need = collections.defaultdict(list)
    for k, g in units:
        for r in g: need[(r['species'], r['LG'])].append(r)
    for (G, c), lst in sorted(need.items()):
        sb = Fai(G).chrom(c)
        for r in lst:
            s = sb[int(r['E_start']):int(r['E_end'])].decode(); seqs[r['_i']] = s if r['strand'] != '-' else rc(s)
    log('copy sequences loaded')
    rng = np.random.default_rng(20261123); out = []; store = {}
    for (G, run, fam, d), g in units:
        x = np.array([int(r['E_start']) for r in g]); ln = np.array([int(r['E_end']) - int(r['E_start']) for r in g])
        dd = np.diff(x); M0 = float(np.median(dd)) if len(dd) else 0.0
        lo, hi = int(x[0] - max(M0, 1)), int(x[-1] + max(M0, 1)) + 1
        if d == 'yes' and g[0]['SAT_run_start0'] != '':
            lo, hi = max(lo, int(g[0]['SAT_run_start0'])), min(hi, int(g[0]['SAT_run_end']) - int(np.median(ln)))
        hp = modal([r['host_local_period_bp'] for r in g]); hp = int(hp) if hp != '' else None
        t = test_unit(x, lo, hi, hp, rng); store[(G, run, fam, d)] = (x, lo, hi, hp, t['nulls'])
        tracts = [int(r['intervening_tract_bp']) for r in g[1:]]
        ph = collections.Counter(int(v) % hp for v in x) if hp and hp <= 12 else None
        vs = collections.Counter(seqs[r['_i']] for r in g)
        out.append(dict(species=G, SAT_run=run, SAT_array=g[0]['SAT_array'], SAT_family=g[0]['SAT_family'], LG=g[0]['LG'], E_family=fam,
                        direct_run_overlap=d, copies=len(g), span_start0=int(x[0]), span_end=int(max(int(r['E_end']) for r in g)),
                        null_region=f'{lo}-{hi}', host_repeat_class=modal([r['host_repeat_class'] for r in g]),
                        host_primitive_motif=modal([r['host_primitive_motif'] for r in g]), host_local_period_bp=hp or '',
                        host_sat_monomer_period_bp=modal([r['host_sat_monomer_period_bp'] for r in g]),
                        E_length_median=float(np.median(ln)), module_length_start_to_start_median=round(t['M'], 1),
                        intervening_tract_median=float(np.median(tracts)), motif_units_in_tract_median=round(float(np.median(tracts)) / hp, 1) if hp and hp <= 12 else '',
                        spacing_cv=round(float(np.std(dd) / np.mean(dd)), 3) if np.mean(dd) > 0 else '',
                        modal_phase_share=round(ph.most_common(1)[0][1] / len(x), 3) if ph else '', E_variants_distinct=len(vs),
                        E_modal_variant_share=round(vs.most_common(1)[0][1] / len(g), 3),
                        S_obs=round(t['S'], 3), S_NEG_uniform_mean=round(t['S_NEG_uniform_mean'], 3), S_NEG_phase_mean=round(t['S_NEG_phase_mean'], 3) if t['S_NEG_phase_mean'] == t['S_NEG_phase_mean'] else '',
                        P_NEG_uniform=round(t['P_uniform'], 4), P_NEG_phase=round(t['P_phase'], 4), P_module=round(t['P_module'], 4),
                        shift_robust_share=round(t['robust_share'], 3), nested_periodicity_verdict=nested.get(fam, {}).get('nested_periodicity_verdict', ''),
                        E_model_status=g[0]['E_model_status']))
    log('observed tested')
    for G in GENOMES:
        idx = [i for i, r in enumerate(out) if r['species'] == G]
        q = bh([out[i]['P_module'] for i in idx])
        for i, qq in zip(idx, q): out[i]['q_BH'] = round(float(qq), 4)
    for r in out:
        r['phase_shift_stable'] = 'yes' if r['shift_robust_share'] >= ROB_MIN else 'no'
        r['module_call'] = ('module support' if r['q_BH'] <= ALPHA and r['phase_shift_stable'] == 'yes' else
                            'module call, not shift-stable' if r['q_BH'] <= ALPHA else 'no module support')
    out.sort(key=lambda r: (r['species'], r['P_module'], -r['copies']))
    cols = list(out[0].keys())
    write_tsv(f'{RES}/MODULE_TEST_RUNS_2026-11-23.tsv', out, cols, comments=[
        f'MODULE_TEST_RUNS_2026-11-23 ({STAMP}). One row per E family x SAT run (x direct / proximity-only) with >= 3 copies.',
        'S = share of consecutive start-to-start distances within max(4 bp, 5 % M) of k*M (k 1..3, M = median start-to-start = module length). '
        'NEG-uniform / NEG-phase = 1000 re-draws in null_region (copy span +- M, clipped to the run); P_module = max of both; q_BH per species. '
        'shift_robust_share = share of 200 draws (start +-2 bp boundary + {-2,0,+2} phase) still P <= 0.05 vs both nulls; phase_shift_stable = >= 0.95. '
        'module support = q <= 0.05 and phase_shift_stable. Within-run regularity only; no ancestry or mechanism implied.'])
    # controls
    rc_ = np.random.default_rng(7); direct = [k for k in store if k[3] == 'yes']
    pick = [direct[i] for i in rc_.choice(len(direct), size=min(300, len(direct)), replace=False)]
    ctrl = []
    byk = {(r['species'], r['SAT_run'], r['E_family'], r['direct_run_overlap']): r for r in out}
    for k in pick:
        x, lo, hi, hp, nulls = store[k]; r0 = byk[k]; G = k[0]
        runlo = int(grp[k][0]['SAT_run_start0'] or lo); runhi = int(grp[k][0]['SAT_run_end'] or hi)
        M = int(min(200, max(12, r0['module_length_start_to_start_median'] or 40))); n = int(min(30, max(3, len(x))))
        while n >= 3 and (n + 1) * M > runhi - runlo: n -= 1
        cases = []
        if n >= 3:
            x0 = int(rc_.integers(runlo, runhi - (n - 1) * M - 1))
            full = x0 + np.arange(n) * M + rc_.integers(-1, 2, size=n)
            keep = np.sort(rc_.choice(n, size=max(3, int(round(n * 0.7))), replace=False))
            cases += [('POS-planted-full', full), ('POS-planted-30pct-slots-missing', full[keep]),
                      ('POS-planted-shifted', full + rc_.integers(-2, 3, size=n) + rc_.choice([-2, 0, 2], size=n))]
        cases += [('NEG-uniform-redraw', draw_uniform(rc_, len(x), lo, hi, 1)[0])]
        if hp and hp <= 12: cases += [('NEG-phase-redraw', draw_phase(rc_, len(x), lo, hi, 1, x % hp, hp)[0])]
        for name, xx in cases:
            xx = np.sort(xx)
            if name.startswith('POS'):
                Mx = float(np.median(np.diff(xx))); l2, h2 = max(runlo, int(xx[0] - Mx)), min(runhi, int(xx[-1] + Mx) + 1)
                t = test_unit(xx, l2, h2, hp, rc_)
            else: t = test_unit(xx, lo, hi, hp, rc_)
            call = t['P_module'] <= ALPHA and t['robust_share'] >= ROB_MIN
            ctrl.append(dict(control=name, species=G, SAT_run=k[1], E_family=k[2], host_repeat_class=r0['host_repeat_class'], copies=len(xx), module_length=M if name.startswith('POS') else '',
                             S=round(t['S'], 3), P_module=round(t['P_module'], 4), shift_robust_share=round(t['robust_share'], 3), called=int(call)))
    write_tsv(f'{RES}/MODULE_CONTROLS_2026-11-23.tsv', ctrl, comments=[f'MODULE_CONTROLS_2026-11-23 ({STAMP}). 300 real direct units; called = P_module <= 0.05 and shift_robust_share >= 0.95 (no BH).'])
    cs = collections.defaultdict(list)
    for c in ctrl: cs[(c['control'], c['species'])].append(c['called'])
    csum = [dict(control=a, species=b, units=len(v), called=sum(v), call_rate=round(sum(v) / len(v), 3)) for (a, b), v in sorted(cs.items())]
    # observed rule without BH (same as controls), for comparison
    for G in GENOMES:
        v = [int(r['P_module'] <= ALPHA and r['phase_shift_stable'] == 'yes') for r in out if r['species'] == G and r['direct_run_overlap'] == 'yes']
        csum.append(dict(control='OBSERVED (same rule, no BH)', species=G, units=len(v), called=sum(v), call_rate=round(sum(v) / max(1, len(v)), 3)))
    write_tsv(f'{RES}/MODULE_CONTROLS_SUMMARY_2026-11-23.tsv', csum)
    for c in csum: print(c)
    # summary by host class
    sm = collections.defaultdict(lambda: collections.Counter())
    for r in out:
        k = (r['species'], r['direct_run_overlap'], r['host_repeat_class']); sm[k]['units'] += 1; sm[k][r['module_call']] += 1
        sm[k]['copies'] += r['copies']
        if r['module_call'] == 'module support': sm[k]['copies_in_supported'] += r['copies']
    ssum = [dict(species=k[0], direct_run_overlap=k[1], host_repeat_class=k[2], units_tested=v['units'], copies=v['copies'],
                 module_support=v['module support'], module_call_not_shift_stable=v['module call, not shift-stable'],
                 no_module_support=v['no module support'], copies_in_supported_units=v['copies_in_supported']) for k, v in sorted(sm.items())]
    write_tsv(f'{RES}/MODULE_TEST_SUMMARY_2026-11-23.tsv', ssum)
    for s in ssum: print(s)
    fam = collections.defaultdict(lambda: collections.Counter())
    for r in out:
        f = fam[(r['species'], r['E_family'])]; f['units'] += 1; f[r['module_call']] += 1; f['class_' + r['host_repeat_class']] += 1
    fs = [dict(species=k[0], E_family=k[1], units_tested=v['units'], module_support=v['module support'],
               module_call_not_shift_stable=v['module call, not shift-stable'],
               host_classes=';'.join(f'{c[6:]}:{n}' for c, n in v.items() if c.startswith('class_')),
               nested_periodicity_verdict=nested.get(k[1], {}).get('nested_periodicity_verdict', ''))
          for k, v in fam.items() if v['module support'] or v['module call, not shift-stable']]
    fs.sort(key=lambda r: (r['species'], -r['module_support'], -r['units_tested']))
    write_tsv(f'{RES}/MODULE_FAMILIES_2026-11-23.tsv', fs)
    # final per-copy table
    ucall = {(r['species'], r['SAT_run'], r['E_family'], r['direct_run_overlap']): r for r in out}
    for r in rows:
        u = ucall.get((r['species'], r['SAT_run'], r['E_family'], r['direct_run_overlap']))
        if not u: r['phase_shift_stable'] = 'not_tested (<3 copies in run)'; r['module_call'] = 'not_tested'
        else:
            r['phase_shift_stable'] = (u['phase_shift_stable'] if u['q_BH'] <= ALPHA else 'no module call'); r['module_call'] = u['module_call']
        r['nested_periodicity_verdict'] = nested.get(r['E_family'], {}).get('nested_periodicity_verdict', '')
    old = [l for l in open(E_TABLE_IN, encoding='utf-8') if not l.startswith('#')][0].rstrip('\n').split('\t')
    new = ['host_repeat_class', 'host_period_bp', 'host_period_source', 'host_primitive_motif', 'host_local_period_bp', 'host_local_lag_identity',
           'detector_period_bp', 'detector_primitive_bp', 'detector_unit', 'detector_lag_identity', 'host_sat_monomer_period_bp', 'host_sat_monomer_class',
           'SAT_run_start0', 'SAT_run_end', 'SAT_run_unit_bp', 'copies_of_family_in_run', 'E_to_E_spacing_bp', 'intervening_tract_bp',
           'flank_tract_left_bp', 'flank_tract_right_bp', 'flank_tract_lengths', 'E_call_min_informative_shifted', 'E_call_shift_stable',
           'phase_shift_stable', 'module_call', 'direct_run_overlap', 'E_model_status', 'nested_periodicity_verdict']
    oldc = [l.rstrip('\n') for l in open(E_TABLE_IN, encoding='utf-8') if l.startswith('#')]
    write_tsv(f'{RES}/E_PERIOD_TABLE_2026-11-23.tsv.gz', rows, old + new, comments=[c[2:] for c in oldc] + [
        f'E_PERIOD_TABLE_2026-11-23 ({STAMP}): E_GENOME_TABLE_2026-11-22 + period-aware columns (code/epm_build.py, epm_nested.py, epm_modules.py docstrings).',
        'host_local_period_bp: lag identity, window copy +-300 bp with all E copies masked, smallest lag within 0.05 of the best, kept if identity >= 0.50. '
        'host_sat_monomer_period_bp: step-03 monomer of a class >= 100 bp containing the copy midpoint. host_period_bp = monomer >= 100, else local, else detector.',
        'host_repeat_class: microsatellite 1-9 / minisatellite 10-99 / satellite >= 100 bp / no_period_detected. E_to_E_spacing_bp = start - previous start '
        '(same family, same SAT run, same direct status); intervening_tract_bp = start - previous end. flank tracts: <= 2 mismatches / 10 bp at the host period, cap 1000.',
        'E_call_shift_stable: copy keeps >= 4 informative bases under 9 boundary/phase shifts. phase_shift_stable / module_call: unit-level result of MODULE_TEST_RUNS.',
        'direct_run_overlap: proximity-only rows (nearest run within 2.5 kb) are kept but must be reported separately.'])
    log('final table written')


if __name__ == '__main__':
    main()
