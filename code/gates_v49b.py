#!/usr/bin/env python3
"""gates_v49b.py (2026-11-22, SatChain v4.9b production): validation gates after each major stage (RERUN_PLAN.txt GATE 1-5,
RISKS.txt section C). Each gate prints one line per item:  PASS|FAIL|INFO <item id> <text>, writes logs/gate_<gate>[_<set>_<G>].txt
(+ .json), and exits 1 when an item FAILs (the drivers stop). V49B_ACCEPT="id1 id2" turns the named FAIL items into
'FAIL(ACCEPTED)' (logged, no stop) - only on the author's decision.
Read-only on the v4.8 / v4.9 trees (F:). Writes only inside --tree.
gates:
  g03    --set sat|new --genome Gar|Mac   after step 03 of one haplotype (run by wsl_03_v49b.sh, WSL or Windows):
         status complete (0 FAILED / NOT_PROCESSED; non-DECOMPOSED statuses as in v4.9), switches file, decision counts
         (no not_reduced_below_floor; applied < v4.9; set sat: not_reduced_primitive > 0), confinement vs v4.9 (tile sets =
         chrom/start/end/strand/class per array), 4 pilot arrays reproduce pilot_frozen2 (set sat), 03_architecture.tsv present
  g03all after both sets: copies between v4.8 and v4.9, confident bp >= v4.8, all four g03 passed
  gdefs  after famnew famcirc defs0-5: fresh support.tsv, family / subfamily / letter counts, v4.8 names kept, hand decisions,
         family_id filled after defs5, hand review of MacSat06 / MacSat168 (needs V49B_HAND_OK=1)
  gA     after chain stage A: 56 used the fixed v4.9 parameters + continuity evidence, BRIDGE counts, pass-1 runs toward v4.8,
         satellite Mb (unit >= 100 bp) within 1 % of v4.9
  gcat   after B C D E T: catalogue runs toward v4.8, satellite Mb (unit >= 100) within 1 %, satellite Mb within 2 %, gene-array Mb
         within 1 % of v4.9, catalogue families in the definitions (not worse than v4.9), tiled flag present
  gprod  after G H F P: products present, 53b topologies <= v4.9, pair check present
  gfinal after after/arch/compare: candidate-region verdict changes do not grow, known pairs as in v4.9, NUMBERS_v49.tsv present
"""
import sys, os, csv, json, re, argparse, hashlib, collections, time
csv.field_size_limit(1 << 30)

def P(p):
    """Windows path -> /mnt/<drive>/... when running in WSL / Linux"""
    p = p.replace('\\', '/')
    if os.name == 'posix':
        m = re.match(r'^([A-Za-z]):/(.*)$', p)
        if m: return f'/mnt/{m.group(1).lower()}/{m.group(2)}'
    return p

V8 = P('F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15')
V9 = P('F:/data/satellite_FISH/satchain_v4.9_2026-11-18')
PILOT = P('F:/data/satellite_FISH/satchain_v4.9_2026-11-18/pilot_evidence_2026-11-20/pilot_frozen2')
# references (V9/run/compare/v49_vs_v48/summary.txt, 2026-11-20); v4.9 values are also recomputed live where cheap
REF = dict(copies_v48=dict(Gar=1039546, Mac=1704830), copies_v49=dict(Gar=1289860, Mac=2425668),
           confbp_v48=dict(Gar=24658455, Mac=23334661), runs_v48=dict(Gar=4550, Mac=5991), runs_v49=dict(Gar=6737, Mac=10807),
           fam_v48=dict(Gar=2792, Mac=2855), sub_v48=dict(Gar=2814, Mac=2877), let_v48=dict(Gar=3186, Mac=3059),
           verdict_changed_v49=dict(Gar=2, Mac=4))
TILE = ('chrom', 'genomic_start_0based', 'genomic_end', 'strand', 'monomer_class')
ACCEPT = set(os.environ.get('V49B_ACCEPT', '').replace(',', ' ').split())


class Gate:
    def __init__(self, tree, name):
        self.tree, self.name, self.lines, self.fails, self.data = tree, name, [], [], {}
        self.logdir = os.environ.get('V49B_GATE_LOGDIR') or os.path.join(tree, 'logs')   # override only for dry-run self-tests
        os.makedirs(self.logdir, exist_ok=True)
    def say(self, st, item, txt):
        if st == 'FAIL' and item in ACCEPT: st = 'FAIL(ACCEPTED)'
        if st == 'FAIL': self.fails.append(item)
        l = f'{st:<5} {item} {txt}'; print(l, flush=True); self.lines.append(l)
    def check(self, ok, item, txt): self.say('PASS' if ok else 'FAIL', item, txt)
    def done(self):
        st = 'FAIL' if self.fails else 'PASS'
        self.say('INFO', 'gate', f'{self.name}: {st} ({len(self.fails)} failed: {" ".join(self.fails) or "-"}) {time.strftime("%Y-%m-%d %H:%M:%S")}')
        base = os.path.join(self.logdir, f'gate_{self.name}')
        open(base + '.txt', 'w', encoding='utf-8').write('\n'.join(self.lines) + '\n')
        self.data.update(gate=self.name, result=st, fails=self.fails)
        json.dump(self.data, open(base + '.json', 'w'), indent=1)
        sys.exit(1 if self.fails else 0)


def rd(p): return list(csv.DictReader(open(p, newline='', encoding='utf-8'), delimiter='\t'))
def setdir(root, st, G): return os.path.join(root, 'out', f'fClaHyb_{G}_satellites') if st == 'sat' else os.path.join(root, f'new03_{G}')
def ids(p): return [l.strip() for l in open(p) if l.strip()]


def scan_copies(p, want=None):
    """per array: order-free hash of the tile set, copies, confident copies / bp (complete and >= 80 %)"""
    H = collections.defaultdict(int); N = collections.Counter(); CB = collections.Counter(); tot = collections.Counter()
    with open(p, newline='', encoding='utf-8') as fh:
        it = csv.reader(fh, delimiter='\t'); h = next(it); ix = [h.index(c) for c in TILE]
        ia, ii, il, ik = (h.index(c) for c in ('array_id', 'best_alignment_identity', 'observed_length_bp', 'complete_or_truncated'))
        for r in it:
            a = r[ia]
            if want is not None and a not in want: continue
            k = '\t'.join(r[i] for i in ix).encode()
            H[a] = (H[a] + int.from_bytes(hashlib.blake2b(k, digest_size=8).digest(), 'little')) & 0xFFFFFFFFFFFFFFFF
            N[a] += 1; tot['copies'] += 1
            try: v = float(r[ii]); L = int(r[il])
            except ValueError: continue
            if v >= 80 and r[ik] == 'complete': tot['conf'] += 1; tot['conf_bp'] += L; CB[a] += L
    return H, N, CB, tot


def red_sig(p):
    s = collections.defaultdict(list); c = collections.Counter()
    if os.path.exists(p):
        for r in rd(p):
            c[r['decision']] += 1
            s[r['array_id']].append((r['parent_class'], r['decision'], r['n_subunits'], r.get('subunit_bp', '')))
    return {a: tuple(sorted(v)) for a, v in s.items()}, c


def g03(a):
    st, G = a.set, a.genome; g = Gate(a.tree, f'g03_{st}_{G}'); D = setdir(a.tree, st, G); D9 = setdir(V9, st, G)
    arr = [r['array_id'] for r in rd(os.path.join(D, '02_satellite_arrays.tsv'))]
    a9 = [r['array_id'] for r in rd(os.path.join(D9, '02_satellite_arrays.tsv'))]
    g.check(arr == a9, 'g03_input02', f'02 table = v4.9 02 table ({len(arr)} arrays)')
    # switches
    swp = os.path.join(D, 'SWITCHES_v49b.txt'); sw = open(swp).read() if os.path.exists(swp) else ''
    need = ['SATCHAIN_SPLIT_EVIDENCE=1', 'SATCHAIN_SPLIT_MINSUB=0', 'SATCHAIN_F1=0', 'SATCHAIN_F3=0', 'detector_seeds/seeds_v2_<G>.tsv',
            '--pool-low --kmer-rescue all', '--edge-fix --split-multiples clear']
    g.check(all(x in sw for x in need), 'g03_switches', f'switches recorded in {swp}')
    # status
    S = {r['array_id']: r['status'] for r in rd(os.path.join(D, '03_array_status.tsv'))}
    S9 = {r['array_id']: r['status'] for r in rd(os.path.join(D9, '03_array_status.tsv'))}
    miss = [x for x in arr if x not in S]; bad = [x for x in arr if S.get(x, '').startswith(('FAILED', 'NOT_PROCESSED'))]
    odd = [x for x in arr if x in S and S[x] != 'DECOMPOSED' and S[x] != S9.get(x)]
    g.say('INFO', 'g03_status_counts', ' '.join(f'{k}={v}' for k, v in collections.Counter(S.values()).most_common()))
    g.check(not miss and not bad, 'g03_status', f'all arrays have a status, 0 FAILED / NOT_PROCESSED (missing {len(miss)}, failed {len(bad)})')
    g.check(not odd, 'g03_status_vs_v49', f'every array DECOMPOSED or with the same non-DECOMPOSED status as v4.9 (other: {len(odd)} {odd[:5]})')
    # decisions
    sig, dc = red_sig(os.path.join(D, '03_unit_reduction.tsv')); sig9, dc9 = red_sig(os.path.join(D9, '03_unit_reduction.tsv'))
    g.say('INFO', 'g03_decisions', 'v4.9b ' + ' '.join(f'{k}={v}' for k, v in sorted(dc.items())) + ' | v4.9 ' + ' '.join(f'{k}={v}' for k, v in sorted(dc9.items())))
    g.check(dc['not_reduced_below_floor'] == 0, 'g03_no_floor', f'no not_reduced_below_floor rows (MINSUB=0): {dc["not_reduced_below_floor"]}')
    g.check(dc['applied'] <= dc9['applied'], 'g03_applied_le_v49', f'applied {dc["applied"]} <= v4.9 {dc9["applied"]}')
    if st == 'sat': g.check(dc['not_reduced_primitive'] > 0, 'g03_primitive_present', f'not_reduced_primitive {dc["not_reduced_primitive"]} > 0')
    cons = {(r['array_id'], r['monomer_class']) for r in rd(os.path.join(D, '03_array_consensus.tsv'))}
    nop = 0
    if os.path.exists(os.path.join(D, '03_unit_reduction.tsv')):
        nop = sum(1 for r in rd(os.path.join(D, '03_unit_reduction.tsv')) if (r['array_id'], r['parent_class']) not in cons)
    g.say('INFO', 'g03_parent_in_consensus', f'reduced parent classes not in 03_array_consensus.tsv: {nop} (v4.9 behaviour: an applied parent is replaced by its sub-unit classes)')
    # confinement vs v4.9
    rerun = set(ids(os.path.join(a.tree, 'run', 'subunit_floor', f'arrays_to_rerun_{G}.txt')))
    seeds = {r['array_id'] for r in rd(os.path.join(a.tree, 'run', 'detector_seeds', f'seeds_v2_{G}.tsv'))}
    H, N, CB, tot = scan_copies(os.path.join(D, '03_monomer_copies.tsv'))
    H9, N9, CB9, tot9 = scan_copies(os.path.join(D9, '03_monomer_copies.tsv'))
    cat = collections.Counter(); rows = []; unexplained = []
    for x in arr:
        same = H.get(x) == H9.get(x) and N.get(x, 0) == N9.get(x, 0)
        if x in rerun: grp = 'rerun_list'
        elif x in seeds: grp = 'seeded'
        elif sig.get(x) != sig9.get(x): grp = 'decision_changed'
        else: grp = 'strict'
        cat[(grp, same)] += 1
        if grp == 'strict' and not same: unexplained.append(x)
        rows.append((x, grp, int(same), N9.get(x, 0), N.get(x, 0), CB9.get(x, 0), CB.get(x, 0)))
    with open(os.path.join(g.logdir, f'gate_g03_{st}_{G}_arrays.tsv'), 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(['array_id', 'group', 'identical_tiles', 'copies_v49', 'copies_v49b', 'conf_bp_v49', 'conf_bp_v49b']); w.writerows(rows)
    for grp in ('strict', 'decision_changed', 'seeded', 'rerun_list'):
        g.say('INFO', f'g03_tiles_{grp}', f'identical {cat[(grp, True)]} | different {cat[(grp, False)]}')
    g.say('INFO', 'g03_legit_differ', 'may legitimately differ from v4.9: arrays in arrays_to_rerun (evidence rule), arrays with detector seeds '
          '(seeds_v2, new in v4.9b), arrays whose reduction decisions changed (coded rule != audit rule, RISKS B10)')
    g.check(not unexplained, 'g03_confinement', f'arrays outside the rerun list, without seeds and with unchanged decisions have v4.9 tile sets '
            f'(different: {len(unexplained)} {unexplained[:8]})')
    low = [x for x in arr if CB9.get(x, 0) > 0 and CB.get(x, 0) < 0.98 * CB9[x]]
    g.say('INFO', 'g03_confbp_below_098', f'{len(low)} arrays with confident bp < 0.98 x v4.9 (list in gate_g03_{st}_{G}_arrays.tsv; (AC)n arrays expected)')
    g.say('INFO', 'g03_totals', f'copies {tot["copies"]} (v4.9 {tot9["copies"]}), confident {tot["conf"]} (v4.9 {tot9["conf"]}), confident bp {tot["conf_bp"]} (v4.9 {tot9["conf_bp"]})')
    g.data.update(set=st, genome=G, totals=dict(tot), totals_v49=dict(tot9), decisions=dict(dc), decisions_v49=dict(dc9))
    # pilot arrays
    if st == 'sat':
        pd = os.path.join(PILOT, G); pa = [r['array_id'] for r in rd(os.path.join(pd, '02_satellite_arrays.tsv'))]
        Hp, Np, _, _ = scan_copies(os.path.join(pd, '03_monomer_copies.tsv')); sigp, _ = red_sig(os.path.join(pd, '03_unit_reduction.tsv'))
        diff = [x for x in pa if not (H.get(x) == Hp.get(x) and N.get(x) == Np.get(x) and sig.get(x) == sigp.get(x))]
        g.check(not diff, 'g03_pilot_frozen2', f'pilot arrays {",".join(pa)} reproduce pilot_frozen2 (tiles + reduction rows); different: {diff}')
    # 03c
    ap = os.path.join(D, '03_architecture.tsv'); n3c = 0
    if os.path.exists(ap): n3c = len({r['array_id'] for r in rd(ap) if r.get('scope') == 'array'})
    g.check(n3c > 0, 'g03_03c', f'03_architecture.tsv present with {n3c} array rows ({len(arr)} arrays in 02)')
    g.done()


def g03all(a):
    g = Gate(a.tree, 'g03all')
    for G in ('Gar', 'Mac'):
        tot = collections.Counter(); ok = True
        for st in ('sat', 'new'):
            p = os.path.join(g.logdir, f'gate_g03_{st}_{G}.json')
            if not os.path.exists(p): g.check(False, f'g03all_{st}_{G}', f'{p} missing (gate g03 not run)'); ok = False; continue
            j = json.load(open(p)); acc = [f for f in j['fails'] if f not in ACCEPT]
            g.check(not acc, f'g03all_{st}_{G}', f'gate g03 {st} {G}: {j["result"]} {j["fails"]}'); tot.update(j['totals'])
        if not ok: continue
        c48, c49 = REF['copies_v48'][G], REF['copies_v49'][G]
        g.check(c48 <= tot['copies'] <= c49, f'g03all_copies_{G}', f'copies {tot["copies"]} between v4.8 {c48} and v4.9 {c49}')
        g.check(tot['conf_bp'] >= REF['confbp_v48'][G], f'g03all_confbp_{G}', f'confident bp {tot["conf_bp"]} >= v4.8 {REF["confbp_v48"][G]}')
    g.done()


def counts_defs(root, G):
    D = os.path.join(root, 'denovo_final_v49' if root != V8 else 'denovo_final_2026-11-17', G)
    return {k: len(rd(os.path.join(D, f'{k}.tsv'))) for k in ('families', 'subfamilies', 'letters')}


def gdefs(a):
    g = Gate(a.tree, 'gdefs'); T = a.tree
    for G in ('Gar', 'Mac'):
        sp = os.path.join(T, 'denovo_graph_v49', G, 'support.tsv'); ca = os.path.join(T, 'out', f'fClaHyb_{G}_satellites', '03_array_consensus.tsv')
        fresh = os.path.exists(sp) and os.path.getmtime(sp) > os.path.getmtime(ca)
        g.check(fresh, f'gdefs_support_fresh_{G}', f'support.tsv rebuilt after step 03 ({sp})')
        if not fresh: continue
        ns = len(rd(sp)); nc = sum(len(rd(os.path.join(setdir(T, st, G), '03_array_consensus.tsv'))) for st in ('sat', 'new'))
        g.check(ns >= nc, f'gdefs_support_rows_{G}', f'support rows {ns} >= consensus classes {nc} (difference {ns - nc} = sub-unit classes)')
        n, n9 = counts_defs(T, G), counts_defs(V9, G)
        for k, r48 in (('families', REF['fam_v48'][G]), ('subfamilies', REF['sub_v48'][G]), ('letters', REF['let_v48'][G])):
            lo, hi = 0.9 * min(r48, n9[k]), 1.1 * max(r48, n9[k])
            g.check(lo <= n[k] <= hi, f'gdefs_{k}_{G}', f'{k} {n[k]} (v4.8 {r48}, v4.9 {n9[k]}; accepted {lo:.0f}-{hi:.0f})')
        kept = lambda root: sum(1 for r in rd(os.path.join(root, 'denovo_final_v49', G, 'name_crosswalk_v48.tsv')) if r['status'] == 'kept')
        k, k9 = kept(T), kept(V9)
        g.check(k >= 0.95 * k9, f'gdefs_v48_names_{G}', f'v4.8 names kept {k} (v4.9 {k9}; >= 95 %)')
        fam = {(r['array_id'], r['monomer_class']): r['family'] for r in rd(os.path.join(T, 'denovo_final_v49', G, 'classes_families.tsv')) if r['family']}
        empty = 0; tot = 0
        for st in ('sat', 'new'):
            with open(os.path.join(setdir(T, st, G), '03_monomer_copies.tsv'), newline='', encoding='utf-8') as fh:
                it = csv.reader(fh, delimiter='\t'); h = next(it); ia, ic, iff = h.index('array_id'), h.index('monomer_class'), h.index('family_id')
                for r in it:
                    if (r[ia], r[ic]) in fam:
                        tot += 1; empty += r[iff] in ('', 'NA', '.')
        g.check(empty == 0, f'gdefs_family_id_{G}', f'copies with empty family_id whose class has a family: {empty} of {tot}')
    hd = os.path.join(T, 'run_inputs', 'hand_decisions_v49.tsv')
    g.check(os.path.exists(hd), 'gdefs_hand_decisions', f'{hd} written by defs3b')
    l0 = os.path.join(T, 'logs', 'v49_defs0.log'); bad = [l for l in open(l0, encoding='utf-8', errors='replace') if 'no consensus' in l] if os.path.exists(l0) else ['log missing']
    g.check(not bad, 'gdefs_defs0_log', f'no "no consensus" lines in {l0} ({len(bad)})')
    if os.path.exists(hd):
        for r in rd(hd):
            if any(x in '\t'.join(r.values()) for x in ('MacSat06', 'MacSat168')): g.say('INFO', 'gdefs_hand_row', ' | '.join(f'{k}={v}' for k, v in r.items())[:400])
    g.check(os.environ.get('V49B_HAND_OK') == '1', 'gdefs_hand_review', 'author reviewed the MacSat06 / MacSat168 rows of hand_decisions_v49.tsv '
            '(mapping, absorbed_v48_families) before stage C: set V49B_HAND_OK=1 and rerun')
    g.done()


def cat_counts(path):
    if not os.path.exists(path): return None
    cat = rd(path); sat = [r for r in cat if r['element_class'].split(':')[0] == 'satellite']
    c = dict(runs=len(cat), sat_mb=sum(int(r['bp']) for r in sat) / 1e6, gene_mb=sum(int(r['bp']) for r in cat if r['element_class'].startswith('gene_array')) / 1e6,
             fams={r['family'] for r in sat})
    c['sat100_mb'] = sum(int(r['bp']) for r in sat if r.get('unit_class') == 'satellite') / 1e6 if sat and 'unit_class' in sat[0] else None
    return c


def toward(g, item, n, n48, n49):
    g.check(abs(n - n48) < abs(n - n49), item, f'runs {n}: toward v4.8 {n48} (v4.9 {n49})')


def gA(a):
    g = Gate(a.tree, 'gA'); T = a.tree
    log = os.path.join(T, 'logs', 'v49_A.log'); L = open(log, encoding='utf-8', errors='replace').read() if os.path.exists(log) else ''
    g.check(L.count('HMM parameters read from') == 2 and L.count('hmm56_params_v49') >= 2, 'gA_params_used', 'stage A log: both 56 calls read run/hmm56_params_v49/<G>/56_hmm_params.tsv')
    br = [l for l in L.splitlines() if l.startswith('continuity evidence:')]
    g.check(len(br) == 2, 'gA_continuity_evidence', f'stage A log: 2 "continuity evidence" lines ({len(br)})')
    for l in br: g.say('INFO', 'gA_bridge', l[:300])
    for G in ('Gar', 'Mac'):
        keep = lambda p: [l for l in open(p) if l.split('\t')[0].startswith(('P(', 'emission'))] if os.path.exists(p) else None
        pin, pout = keep(os.path.join(T, 'run', 'hmm56_params_v49', G, '56_hmm_params.tsv')), keep(os.path.join(T, 'run', f'hmm56_{G}', '56_hmm_params.tsv'))
        g.check(pin is not None and pin == pout, f'gA_params_equal_{G}', 'transition + emission rows of run/hmm56_<G>/56_hmm_params.tsv = fixed v4.9 parameters')
        n = cat_counts(os.path.join(T, 'run', 'cat59_pass1', f'59_catalogue_{G}.tsv')); n9 = cat_counts(os.path.join(V9, 'run', 'cat59_pass1', f'59_catalogue_{G}.tsv'))
        n8 = cat_counts(os.path.join(V8, 'run', 'cat59_pass1', f'59_catalogue_{G}.tsv'))
        if n is None: g.check(False, f'gA_cat59_pass1_{G}', 'cat59_pass1 missing'); continue
        toward(g, f'gA_runs_{G}', n['runs'], n8['runs'] if n8 else REF['runs_v48'][G], n9['runs'])
        if n['sat100_mb'] is not None and n9['sat100_mb']:
            d = n['sat100_mb'] / n9['sat100_mb'] - 1
            g.check(abs(d) <= 0.01, f'gA_sat100_{G}', f'pass-1 satellite Mb (unit >= 100 bp) {n["sat100_mb"]:.3f} vs v4.9 {n9["sat100_mb"]:.3f} ({d:+.2%}; limit 1 %)')
        else: g.say('INFO', f'gA_sat100_{G}', 'unit_class not in cat59_pass1: checked at gcat')
    g.done()


def gcat(a):
    g = Gate(a.tree, 'gcat'); T = a.tree
    for G in ('Gar', 'Mac'):
        n, n9 = cat_counts(os.path.join(T, 'run', 'cat59', f'59_catalogue_{G}.tsv')), cat_counts(os.path.join(V9, 'run', 'cat59', f'59_catalogue_{G}.tsv'))
        n8 = cat_counts(os.path.join(V8, 'run', 'cat59', f'59_catalogue_{G}.tsv'))
        if n is None: g.check(False, f'gcat_cat59_{G}', 'cat59 missing'); continue
        toward(g, f'gcat_runs_{G}', n['runs'], n8['runs'] if n8 else REF['runs_v48'][G], n9['runs'])
        for k, lim, lab in (('sat100_mb', 0.01, 'satellite Mb, unit >= 100 bp'), ('sat_mb', 0.02, 'satellite Mb'), ('gene_mb', 0.01, 'gene-array Mb')):
            d = n[k] / n9[k] - 1
            g.check(abs(d) <= lim, f'gcat_{k}_{G}', f'{lab} {n[k]:.3f} vs v4.9 {n9[k]:.3f} ({d:+.2%}; limit {lim:.0%})')
        df = {r['family'] for r in rd(os.path.join(T, 'denovo_final_v49', G, 'families.tsv'))}
        df9 = {r['family'] for r in rd(os.path.join(V9, 'denovo_final_v49', G, 'families.tsv'))}
        miss = sorted(f for f in n['fams'] if f and f not in df); miss9 = [f for f in n9['fams'] if f and f not in df9]
        g.check(len(miss) <= 1.1 * len(miss9) + 5, f'gcat_families_in_defs_{G}', f'catalogue satellite families not in the definitions: {len(miss)} (v4.9 {len(miss9)}) {miss[:6]}')
    tf = os.path.join(T, 'run', 'tiled_flag')
    g.check(os.path.isdir(tf) and len(os.listdir(tf)) > 0, 'gcat_tiled_flag', f'{tf} written')
    g.done()


def nrows(p): return sum(1 for _ in open(p, encoding='utf-8', errors='replace')) - 1 if os.path.exists(p) else None


def gprod(a):
    g = Gate(a.tree, 'gprod'); T = a.tree; R = os.path.join(T, 'run')
    for d in ('library_release', 'run_axis', 'metrics59h', 'igv_tracks', 'benchmarks', 'ideograms', 'library_pair_check', os.path.join('cat53', 'o2')):
        p = os.path.join(R, d); g.check(os.path.isdir(p) and len(os.listdir(p)) > 0, f'gprod_{os.path.basename(d)}', f'{p} written')
    for G in ('Gar', 'Mac'):
        n = nrows(os.path.join(R, 'cat53', f'{G}_existing', '53b', '53b_topologies.tsv')); n9 = nrows(os.path.join(V9, 'run', 'cat53', f'{G}_existing', '53b', '53b_topologies.tsv'))
        g.check(n is not None and (n9 is None or n <= n9), f'gprod_53b_{G}', f'53b topologies {n} <= v4.9 {n9}')
    g.done()


def gfinal(a):
    g = Gate(a.tree, 'gfinal'); T = a.tree
    g.check(os.path.exists(os.path.join(T, 'run', 'NUMBERS_v49.tsv')), 'gfinal_numbers', 'run/NUMBERS_v49.tsv written')
    s = os.path.join(T, 'run', 'compare', 'v49_vs_v48', 'summary.txt'); s9 = os.path.join(V9, 'run', 'compare', 'v49_vs_v48', 'summary.txt')
    if not os.path.exists(s): g.check(False, 'gfinal_compare', f'{s} missing'); g.done()
    txt = open(s, encoding='utf-8').read()
    for G in ('Gar', 'Mac'):
        m = re.search(rf'^{G}: synteny-inferred.*verdict changed (\d+)', txt, re.M); v = int(m.group(1)) if m else None
        g.check(v is not None and v <= REF['verdict_changed_v49'][G], f'gfinal_verdicts_{G}', f'candidate-region verdict changed {v} (v4.9 {REF["verdict_changed_v49"][G]})')
    kp = lambda t: re.findall(r'^  \S+ \(.*?\): v4\.8 .*$', t.split('--- known pairs')[-1].split('--- pilot')[0], re.M)
    a1, a9 = kp(txt), kp(open(s9, encoding='utf-8').read())
    g.check(a1 == a9, 'gfinal_known_pairs', f'known pairs identical to v4.9 ({len(a1)} lines; differ {sum(x != y for x, y in zip(a1, a9)) + abs(len(a1) - len(a9))})')
    g.done()


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0]); ap.add_argument('gate', choices=['g03', 'g03all', 'gdefs', 'gA', 'gcat', 'gprod', 'gfinal'])
    ap.add_argument('--tree', default=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); ap.add_argument('--set', choices=['sat', 'new']); ap.add_argument('--genome', choices=['Gar', 'Mac'])
    a = ap.parse_args(); a.tree = P(a.tree)
    if a.gate == 'g03' and not (a.set and a.genome): ap.error('g03 needs --set and --genome')
    globals()[a.gate](a)
