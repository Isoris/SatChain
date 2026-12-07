#!/usr/bin/env python3
"""gates_v50.py (SatChain v5.0, 2026-11-25): the validation gates, genome-parametric. Derived from gates_v49b.py (2026-11-22): the
SAME checks with the SAME thresholds. Since 2026-11-26 the fork has no mode and the satDNA path holds every copy, so every baseline
check is a check again (the nine checks that a 100-bp split had turned into INFO are restored; nothing is loosened). What changed:
  - no species name and no tree path in the code. Genomes come from --genome / SATCHAIN_GENOMES / config; the numbers and trees a
    check compares against come from the genome's [genome.<G>.baseline] table in config/genomes.toml (for Gar and Mac: the v4.8 and
    v4.9 runs, exactly the references gates_v49b.py had as literals).
  - a genome WITHOUT a baseline (a newly added species) gets every structural check (completeness, switches, tables present, family
    ids filled, ...); each regression check is written as INFO 'no baseline' instead of being guessed.
  - folder names come from config/settings.toml [paths] (defs_final, defs_graph, arch), logs from logs/<stage>.<unit>.log of the driver.
  - gdefs_family_id counted 'unassigned' as filled, so it could not fail (review G2 no. 3): 'unassigned' is now counted as empty for
    classes that have a family. This makes the check able to fail, as its text says; it is reported, not accepted silently.
Each gate prints PASS|FAIL|INFO <item> <text>, writes <tree>/logs/gate_<gate>[_<set>_<G>].txt (+ .json) and exits 1 when an item FAILs.
SATCHAIN_GATE_ACCEPT="id1 id2" (or the old V49B_ACCEPT) turns the named FAIL items into FAIL(ACCEPTED): only on the author's decision,
logged. The hand review of the gene-array hand decisions is confirmed with SATCHAIN_HAND_OK=1 (old name V49B_HAND_OK).
g03 v3 (lane L21, 2026-12-02): structural validation (FAIL, exit 1) is separate from the regression comparison with the baseline
(REVIEW_REQUIRED, exit 12, when a difference is not explained by a tested rule; PASS_WITH_WARNINGS, exit 0, when every difference is
explained or exactly the reviewed rows are accepted in config/gate_review_accept.toml by digest). g03all and gfinal: the comparisons
with older runs are regression items too. Module: code/g03_classes.py.
g03, 2026-12-04 (lane WL45 L01; author decision of 4 Dec 2026: "option 1"): g03 calls code/g03_config_rules.py, which calls g03_classes.py
unchanged and adds what a step-03 configuration with a definition the baseline did not have needs: arrays with tract regions leave the
strict group of g03s_reproducible when the baseline ran without the tract scan, the tested rules tracts / tracts_masked, the pilot items
(frozen pilot arrays that are not comparable {definition}; rerun control g03_pilot_rerun from settings.toml [g03_config_rules]).
Round 2 the same day (conditions of the independent verifier, lane WL45 L02): the masked rule also needs equal applied reductions and a
coverage bound; a pilot array without a verdict is a FAIL; a rerun folder must match OPTIONS and the seed md5 and must not have used a
cache of decomposition rows. logs/gate_g03_<set>_<G>_tract_tests.tsv is always written (header only when no tract rule was tested).
Round 3 the same day (author decisions WL45.G03): g03s_reproducible_tracts = a laid-over former strict array that fails the exact splice
test is a structural FAIL; the reduction rule also explains arrays with seed rows in which no seed was admitted {execution version}.
Round 4 the same day (second verifier, N1-N4): every laid-over former strict array goes through the splice test; a rerun folder that records
FASTA_MD5 is compared with the genome FASTA of the run.
HISTORY ITEMS, 2026-12-04 (lane WL45 L13; author decision WL45.GATES.HISTORY_REPORT_ONLY): an item that compares this run with an OLDER
run is written INFO with the word HISTORY and 'inside' / 'OUTSIDE the former bound' (Gate.history); it is never FAIL or REVIEW. Changed:
gdefs_families / _subfamilies / _letters (INFO for every run), gdefs_names_kept (the existence of the crosswalk of THIS run is the new check
gdefs_names_crosswalk), gA_runs, gA_sat100, gcat_runs, gcat_sat100_mb, gcat_sat_mb, gcat_gene_mb, gcat_families_in_defs, gprod_53b (the table
of this run written = check gprod_53b; the comparison = gprod_53b_vs_prev), gfinal_compare, gfinal_verdicts, gfinal_known_pairs_read,
gfinal_known_pairs. NOT changed: g03 and g03all (their regression items stay REVIEW_REQUIRED with digest acceptance), every structural item.
g03 --seeds / gfork, gsplit --s03-root (same lane): the step-03 folder and seed table the driver gives for a patched run ({s03dir}).
gates: g03 --set sat|new --genome G | g03all | gdefs | gA | gcat | gprod | gfinal | gfork | gxsp      (see each function)"""
import sys, os, csv, json, re, argparse, hashlib, collections, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sc5
csv.field_size_limit(1 << 30)
REVIEW_EFFECT = {
    'g03_confinement': 'biological: the tiles (copy positions, unit classes) of the listed arrays differ from v4.9, so copy numbers and later family / subfamily assignment of these arrays can differ. computational: step 03 is not at fault by the structural items; every later stage reads these tables.',
    'g03_input02': 'biological: the listed loci enter, leave or change in the array catalogue. computational: array ids and every per-array table follow.',
    'g03_status_vs_prev': 'biological: the listed arrays have or lack a decomposition that v4.9 had. computational: arrays that are not DECOMPOSED give no copies downstream.',
    '*': 'biological and computational: the number compared with the older run leaves its bound; see the rows for the parts it is made of.'}
REVIEW_ADVICE = {
    'g03_confinement': 'read the rows: seeded arrays without a seed class need a step-03 run of these arrays without seeds to show the cause; a row of an array with tract regions says which part of the tract test did not hold (gate_<gate>_tract_tests.tsv has the numbers); accept only if a change of the copies of these arrays (counts above) is tolerable for the release, otherwise make that run first.',
    'g03_input02': 'do not accept: find why the array differs (rerun 57 / 58 / 58b / 58c at that place).', 'g03_status_vs_prev': 'do not accept: find why the status differs.',
    '*': 'compare the parts named in the row with the g03 tables; accept only when the part that moves the number is identified.'}
REVIEW_EXIT = 12     # gate state REVIEW_REQUIRED (satchain_v5.py stops and says so; FAIL stays 1)


def P(p):
    """Windows path -> /mnt/<drive>/... when running in WSL / Linux"""
    p = str(p).replace('\\', '/')
    if os.name == 'posix':
        m = re.match(r'^([A-Za-z]):/(.*)$', p)
        if m: return f'/mnt/{m.group(1).lower()}/{m.group(2)}'
    return p


TILE = ('chrom', 'genomic_start_0based', 'genomic_end', 'strand', 'monomer_class')
ACCEPT = set((os.environ.get('SATCHAIN_GATE_ACCEPT', '') + ' ' + os.environ.get('V49B_ACCEPT', '')).replace(',', ' ').split())
ACCEPT_WHY = {}


def load_accept(settings=None):
    """items accepted in config/settings.toml [gates] accept = [{item, reason, by, date}] (2026-11-29): an entry without item or without a
    reason is refused, so an acceptance is always written with its reason"""
    try: S = sc5.settings() if settings is None else settings
    except Exception: return
    for e in S.get('gates', {}).get('accept', []):
        if not isinstance(e, dict) or not str(e.get('item', '')).strip() or not str(e.get('reason', '')).strip(): raise ValueError(f'settings.toml [gates] accept: every entry needs item and reason, got {e!r}')
        ACCEPT.add(e['item']); ACCEPT_WHY[e['item']] = '; '.join(f'{k} {e[k]}' for k in ('reason', 'by', 'date') if e.get(k))
SETNAME = {'sat': 'existing', 'new': 'new'}


def review_accepts(path=None):
    """entries of config/gate_review_accept.toml. Not a settings.toml section on purpose: a settings section is part of the fingerprint of
    every gate, so accepting rows of a later gate would make the earlier gates stale. The file is under config/ (freeze + git)."""
    import tomllib
    p = path or os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'config', 'gate_review_accept.toml')
    if not os.path.isfile(p): return []
    E = tomllib.load(open(p, 'rb')).get('accept', [])
    for e in E:
        miss = [k for k in ('gate', 'check', 'digest', 'n_rows', 'reason', 'by', 'date') if not str(e.get(k, '')).strip()]
        if miss: raise ValueError(f'{p}: every accept entry needs gate, check, digest, n_rows, reason, by, date; missing {miss} in {e!r}')
    return E
SPLIT = False     # v5.0 (2026-11-26): the fork mode is removed; the satDNA path always holds every copy, so every baseline check is a check


def base(G):
    """the baseline table of a genome ({} when it has none)"""
    b = sc5.config().get('genome', {}).get(G, {}).get('baseline', {})
    return {k: (P(sc5._expand(v, G)) if isinstance(v, str) else v) for k, v in b.items()}


def layout(T, key, default):
    try: return P(sc5.path(key))
    except KeyError: return os.path.join(T, default)


load_accept()


class Gate:
    def __init__(self, tree, name):
        self.tree, self.name, self.lines, self.fails, self.data = tree, name, [], [], {}; self.reviews, self.warns = [], []
        self.logdir = os.environ.get('SATCHAIN_GATE_LOGDIR') or os.path.join(tree, 'logs'); os.makedirs(self.logdir, exist_ok=True)
    def say(self, st, item, txt):
        if st == 'FAIL' and item in ACCEPT and not item.startswith('g03s_'):      # the structural items of g03 v3 cannot be accepted
            st = 'FAIL(ACCEPTED)'; txt += ' | accepted: ' + ACCEPT_WHY.get(item, 'environment variable SATCHAIN_GATE_ACCEPT (no reason recorded)'); self.data.setdefault('accepted', {})[item] = ACCEPT_WHY.get(item, 'environment variable')
        if st == 'FAIL': self.fails.append(item)
        l = f'{st:<5} {item} {txt}'; print(l, flush=True); self.lines.append(l)
    def check(self, ok, item, txt): self.say('PASS' if ok else 'FAIL', item, txt)
    def whole(self, ok, item, txt):
        """a check against a baseline that counted units of EVERY size. With fork_mode = split the satDNA path holds units >= 100 bp
        only, so the number is another quantity: written as INFO with both values, not as PASS / FAIL. (Checks on units >= 100 bp stay checks.)"""
        if SPLIT: self.say('INFO', item, txt + ' | NOT COMPARABLE: the baseline run had no fork (it counts units < 100 bp); fork_mode = split')
        else: self.check(ok, item, txt)
    def history(self, inside, item, txt):
        """[2026-12-04, lane WL45 L13; author decision WL45.GATES.HISTORY_REPORT_ONLY] an item that compares THIS run with an OLDER run
        (another assembly version, other definitions, another step-03 configuration): the numbers are REPORTED as INFO with the word
        HISTORY and whether they are inside the bound the item used to enforce; it is never a FAIL and never a REVIEW. inside = None:
        the comparison could not be made (the older file is absent). Kept in the gate JSON under 'history'."""
        note = 'comparison not made' if inside is None else ('inside' if inside else 'OUTSIDE') + ' the former bound'
        self.data.setdefault('history', {})[item] = dict(inside=inside, text=txt)
        self.say('INFO', item, f'{txt} | HISTORY, reported only ({note}): a comparison with an older run does not stop this run')
    def warn(self, item, txt): self.warns.append(item); self.say('WARN', item, txt)
    def review(self, item, rows, txt, effect=''):
        """a regression item whose rows are not explained by a tested rule: REVIEW_REQUIRED, unless config/gate_review_accept.toml holds an
        entry for THIS gate and item with the digest and the count of exactly these rows. SATCHAIN_GATE_ACCEPT / [gates] accept do not act here."""
        import g03_classes as GC
        dg = GC.review_digest(rows); e = [x for x in review_accepts() if (x['gate'], x['check'], x['digest'], int(x['n_rows'])) == (self.name, item, dg, len(rows))]
        GC.write_tsv(os.path.join(self.logdir, f'gate_{self.name}_review_{item}.tsv'), GC.DIFF_COLS, rows)
        self.data.setdefault('review', {})[item] = dict(digest=dg, n_rows=len(rows), accepted=e[0] if e else None)
        if e: self.warn(item, f'{txt} | {len(rows)} rows ACCEPTED by {e[0]["by"]} {e[0]["date"]}: {e[0]["reason"]} (digest {dg})')
        else:
            with open(os.path.join(self.logdir, f'gate_{self.name}_review_{item}.txt'), 'w', encoding='utf-8') as fh:
                fh.write(f'gate {self.name}, item {item}: {len(rows)} discrepancies, digest {dg}\n{txt}\n\nDISCREPANCIES\n' + '\n'.join(f'  {r.get("kind", "")} {r.get("array_id_run", "")} = {r.get("array_id_baseline", "")} {r.get("chrom", "")}:{r.get("start_run", "") or r.get("start_baseline", "")}-{r.get("end_run", "") or r.get("end_baseline", "")} {r.get("detail", "")} | {r.get("explanation", "")}' for r in rows)
                         + f'\n\nCONSEQUENCES\n{effect or REVIEW_EFFECT.get(item, REVIEW_EFFECT["*"])}\n\nRECOMMENDATION\n{REVIEW_ADVICE.get(item, REVIEW_ADVICE["*"])}\nNothing is accepted automatically.\n')
            self.reviews.append(item); self.say('REVIEW', item, f'{txt} | {len(rows)} rows need the author: gate_{self.name}_review_{item}.tsv, digest {dg}')
    def nobase(self, item, G, what): self.say('INFO', item, f'{G}: no baseline in config/genomes.toml, regression check not made ({what})')
    def done(self):
        st = 'FAIL' if self.fails else 'REVIEW_REQUIRED' if self.reviews else 'PASS_WITH_WARNINGS' if self.warns else 'PASS'
        self.say('INFO', 'gate', f'{self.name}: {st} ({len(self.fails)} failed: {" ".join(self.fails) or "-"}; review: {" ".join(self.reviews) or "-"}; warnings: {len(self.warns)}) {time.strftime("%Y-%m-%d %H:%M:%S")}')
        b = os.path.join(self.logdir, f'gate_{self.name}')
        open(b + '.txt', 'w', encoding='utf-8').write('\n'.join(self.lines) + '\n')
        self.data.update(gate=self.name, result=st, fails=self.fails, reviews=self.reviews, warnings=self.warns); json.dump(self.data, open(b + '.json', 'w'), indent=1)
        sys.exit(1 if self.fails else REVIEW_EXIT if self.reviews else 0)


def rd(p): return list(csv.DictReader((l for l in open(p, newline='', encoding='utf-8') if not l.startswith('#')), delimiter='\t'))
def md5file(p):
    import hashlib; h = hashlib.md5()
    with open(p, 'rb') as fh:
        for b in iter(lambda: fh.read(1 << 22), b''): h.update(b)
    return h.hexdigest()
def setdir(root, st, G, prefix=None): return os.path.join(root, 'out', f'{prefix or sc5.prefix(G)}_satellites') if st == 'sat' else os.path.join(root, f'new03_{G}')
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
            c[r['decision']] += 1; s[r['array_id']].append((r['parent_class'], r['decision'], r['n_subunits'], r.get('subunit_bp', '')))
    return {a: tuple(sorted(v)) for a, v in s.items()}, c


def g03(a):
    """after step 03 of one genome and set. --dir = the folder to check (default: the run tree's set folder; the driver gives the
    pristine step-03 folder, so the tile sets are the ones step 03 wrote, before any family is written)"""
    st, G = a.set, a.genome; g = Gate(a.tree, f'g03_{st}_{G}'); D = a.dir or setdir(a.tree, st, G); B = base(G)
    arr = [r['array_id'] for r in rd(os.path.join(D, '02_satellite_arrays.tsv'))]
    D9 = setdir(B['prev_tree'], st, G, B.get('prev_prefix')) if B.get('prev_tree') else None
    if not D9: g.nobase('g03_input02', G, '02 table against the previous run')       # v2: with a baseline, g03_input02 is made by coordinates below (classes)
    sws = [f for f in os.listdir(D) if f.startswith('SWITCHES_')]; swp = os.path.join(D, sws[0]) if sws else os.path.join(D, 'SWITCHES_v50.txt')
    sw = open(swp).read() if os.path.exists(swp) else ''
    need = ['SATCHAIN_SPLIT_EVIDENCE=1', 'SATCHAIN_SPLIT_MINSUB=0', 'SATCHAIN_F1=0', 'SATCHAIN_F3=0', 'SATCHAIN_SEED_UNITS=', '--pool-low --kmer-rescue all', '--edge-fix --split-multiples clear']
    import step03_config as SCF; rec_ = SCF.load_toml(SCF.record_path()) if os.path.isfile(SCF.record_path()) else {}
    need += ['CONFIG=' + rec_.get('name', 'NO_RECORD') + chr(10), 'CONFIG_FINGERPRINT=' + rec_.get('fingerprint', 'NO_RECORD')]      # 2026-12-03: step 03 ran with the selected configuration
    g.check(all(x in sw for x in need), 'g03_switches', f'switches recorded in {swp}')
    a_seeds = getattr(a, 'seeds', None)
    seedp0 = a_seeds or sc5.g(G, 'seeds', None)           # v5.0 fix: the seed table of the config must be the one step 03 ran with (md5 recorded by the launcher). 2026-12-04 (WL45 L13): --seeds = the seed table the tables of --dir stand for (the fresh table of a patched step-03 folder; the driver gives it only for a patched run)
    if a_seeds: g.say('INFO', 'g03_seed_table', f'seed table given with --seeds: {a_seeds} (genome key seeds: {sc5.g(G, "seeds", None)}); folder checked: {D}')
    if seedp0:
        m5 = hashlib.md5(open(P(seedp0), 'rb').read()).hexdigest() if os.path.exists(P(seedp0)) else 'missing'
        g.check(f'SEED_MD5={m5}' in sw, 'g03_seed_md5', f'step 03 ran with the configured seed table ({os.path.basename(seedp0)}, md5 {m5[:8]})')
    else: g.check('SATCHAIN_SEED_UNITS=-' in sw or 'SEED_MD5=none' in sw, 'g03_seed_md5', 'no seed table configured for this genome and step 03 ran without one')
    S = {r['array_id']: r['status'] for r in rd(os.path.join(D, '03_array_status.tsv'))}
    miss = [x for x in arr if x not in S]; bad = [x for x in arr if S.get(x, '').startswith(('FAILED', 'NOT_PROCESSED'))]
    g.say('INFO', 'g03_status_counts', ' '.join(f'{k}={v}' for k, v in collections.Counter(S.values()).most_common()))
    g.check(not miss and not bad, 'g03_status', f'all arrays have a status, 0 FAILED / NOT_PROCESSED (missing {len(miss)}, failed {len(bad)})')
    sig, dc = red_sig(os.path.join(D, '03_unit_reduction.tsv'))
    g.check(dc['not_reduced_below_floor'] == 0, 'g03_no_floor', f'no not_reduced_below_floor rows (MINSUB=0): {dc["not_reduced_below_floor"]}')
    cons = {(r['array_id'], r['monomer_class']) for r in rd(os.path.join(D, '03_array_consensus.tsv'))}
    nop = sum(1 for r in rd(os.path.join(D, '03_unit_reduction.tsv')) if (r['array_id'], r['parent_class']) not in cons) if os.path.exists(os.path.join(D, '03_unit_reduction.tsv')) else 0
    g.say('INFO', 'g03_parent_in_consensus', f'reduced parent classes not in 03_array_consensus.tsv: {nop} (an applied parent is replaced by its sub-unit classes)')
    # g03 v3: A structural validation (FAIL) and B regression comparison by coordinates (REVIEW_REQUIRED); see g03_classes.py
    import g03_classes as GC
    K = GC.gate_setup(sc5, G, a.tree, P)
    g.say('INFO', 'g03_v3_setup', 'masked intervals ' + ('; '.join(f'{c}:{s}-{e}' for c, v in sorted(K['mask'].items()) for s, e, n in v) or 'none') + f' | FASTA index {K["fai"]} | counterfactual {a.cf_dir or K["cf_dir"]} | edge_bp {K["edge_bp"]}')
    seedp = seedp0; seeds = {r['array_id'] for r in rd(P(seedp))} if seedp and os.path.exists(P(seedp)) else set()
    seed_alt = P(sc5.g(G, 'seeds', None)) if a_seeds and sc5.g(G, 'seeds', None) else None     # the table the UNPATCHED rows (and the pilot rerun folders) were computed with
    pilot = os.path.join(B['pilot'], G) if D9 and st == 'sat' and B.get('pilot') else None
    if B.get('rerun_list'): g.say('INFO', 'g03_rerun_list', 'a rerun list exempts no array in v3 (its arrays are compared like every other)')
    import g03_config_rules as GR      # 2026-12-04 (WL45 L01): g03_classes.compare_set + group tracts, rules tracts / tracts_masked, pilot items
    KR = GR.gate_setup(sc5, G, P)
    res = GR.compare_set(G, st, D, D9, K['mask'], seeds, pilot, a.cf_dir or K['cf_dir'], K['L'], GC.min_array_bp_of(sw), K['edge_bp'], K['min_rec'], run_root=a.tree, sw=sw, pilot_rerun=KR['pilot_rerun'] if st == 'sat' else [], cov_min=KR['masked_min_covered_ratio'], genome_fasta=K['fai'][:-4] if K['fai'] else None,
                         seed_run=P(seedp) if seed_alt else None, seed_alt=seed_alt)
    for item, txt in res['info']: g.say('INFO', item, txt)
    GC.write_tsv(os.path.join(g.logdir, f'gate_g03_{st}_{G}_tract_tests.tsv'), GR.TRACT_COLS, res['tract_tests'])
    tot, tot9 = res['totals'], res['totals_base']; g.data.update(set=st, genome=G, totals=dict(tot), decisions=dict(dc), copies_delta=res['copies_delta'], totals_base=dict(tot9))
    for item, (ok, txt) in res['structural'].items(): g.check(ok, item, txt)
    if pilot and not os.path.isdir(pilot): g.check(False, 'g03_pilot_frozen2', f'pilot folder {pilot} missing: the pilot check could not be made')
    if st == 'sat' and D9: g.check(dc['not_reduced_primitive'] > 0, 'g03_primitive_present', f'not_reduced_primitive {dc["not_reduced_primitive"]} > 0')
    if D9:
        c, cb, dc9 = res['counts'], res['counts_base'], res['decisions_base']
        GC.write_tsv(os.path.join(g.logdir, f'gate_g03_{st}_{G}_classes.tsv'), GC.CLASS_COLS, res['rows']); GC.write_tsv(os.path.join(g.logdir, f'gate_g03_{st}_{G}_differences.tsv'), GC.DIFF_COLS, res['diffs'])
        with open(os.path.join(g.logdir, f'gate_g03_{st}_{G}_arrays.tsv'), 'w', newline='') as fh:
            w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(['array_id', 'group', 'array_id_baseline', 'class', 'identical_tiles', 'copies_baseline', 'copies_run', 'conf_bp_baseline', 'conf_bp_run']); w.writerows(res['arrays'])
        g.say('INFO', 'g03_classes', f'{res["n_run"]} arrays, baseline {res["n_base"]}: ' + ', '.join(f'{k} {c[k]}' for k in GC.CLASSES) + f' | unchanged with another id {res["id_changed"]} | baseline side: ' + (', '.join(f'{k} {cb[k]}' for k in GC.CLASSES if cb[k]) or 'none'))
        g.say('INFO', 'g03_counterfactual', res['cf_note'])
        g.say('INFO', 'g03_decisions', 'this run ' + ' '.join(f'{k}={v}' for k, v in sorted(dc.items())) + ' | baseline ' + ' '.join(f'{k}={v}' for k, v in sorted(dc9.items())))
        for grp in res['groups']: g.say('INFO', f'g03_tiles_{grp}', f'identical {res["tiles"][(grp, True)]} | different {res["tiles"][(grp, False)]}')
        kinds = dict(g03_input02=('class', 'input02'), g03_status_vs_prev=('status', 'status_unmatched'), g03_confinement=('tiles',), g03_applied_le_prev=('bound',))
        for item, (ok, txt) in res['checks'].items():
            ds = [d for d in res['diffs'] if d['kind'].split(':')[0] in kinds[item]]
            if not ok:
                un = [d for d in ds if d['verdict'] == 'UNEXPLAINED']; U = {d['array_id_run'] for d in un}; M = [x for x in res['arrays'] if x[0] in U]
                eff = REVIEW_EFFECT.get(item, REVIEW_EFFECT['*']) + f' Measured: {len(U)} arrays; copies {sum(x[5] for x in M):,} (baseline) -> {sum(x[6] for x in M):,} (run), {100 * sum(x[6] for x in M) / max(1, tot["copies"]):.2f} % of the copies of the set; confident bp {sum(x[7] for x in M):,} -> {sum(x[8] for x in M):,} (baseline set total {tot9["conf_bp"]:,}).'
                g.review(item, un, txt, eff)
            elif ds: g.warn(item, txt + ' | every difference explained by a tested rule: ' + ', '.join(f'{k} {v}' for k, v in sorted(collections.Counter(d['rule'] for d in ds).items())))
            else: g.say('PASS', item, txt)
        g.say('INFO', 'g03_confbp_below_098', f'{len(res["conf_low"])} arrays with confident bp < 0.98 x baseline (list in gate_g03_{st}_{G}_arrays.tsv)')
        g.say('INFO', 'g03_totals', f'copies {tot["copies"]} (baseline {tot9["copies"]}), confident {tot["conf"]} ({tot9["conf"]}), confident bp {tot["conf_bp"]} ({tot9["conf_bp"]}); copies run - baseline by group: ' + ', '.join(f'{k} {v:+d}' for k, v in res['copies_delta'].items()))
        g.data.update(classes=dict(c), classes_baseline=dict(cb), differences=len(res['diffs']), unexplained=len(res['review']))
    else:
        g.nobase('g03_confinement', G, 'status, decisions, tile sets and pilot arrays against the previous run')
        g.say('INFO', 'g03_totals', f'copies {tot["copies"]}, confident {tot["conf"]}, confident bp {tot["conf_bp"]}; decisions ' + ' '.join(f'{k}={v}' for k, v in sorted(dc.items())))
    ap = os.path.join(D, '03_architecture.tsv'); n3c = len({r['array_id'] for r in rd(ap) if r.get('scope') == 'array'}) if os.path.exists(ap) else 0
    g.check(n3c > 0, 'g03_03c', f'03_architecture.tsv present with {n3c} array rows ({len(arr)} arrays in 02)')
    g.done()


def g03all(a):
    g = Gate(a.tree, 'g03all')
    for G in a.genomes:
        tot = collections.Counter(); delta = {}; ok = True; B = base(G)
        for st in ('sat', 'new'):
            p = os.path.join(g.logdir, f'gate_g03_{st}_{G}.json')
            if not os.path.exists(p): g.check(False, f'g03all_{st}_{G}', f'{p} missing (gate g03 not run)'); ok = False; continue
            j = json.load(open(p)); acc = [f for f in j['fails'] if f not in ACCEPT]
            g.check(not acc and j['result'] != 'REVIEW_REQUIRED', f'g03all_{st}_{G}', f'gate g03 {st} {G}: {j["result"]} fails {j["fails"]} review {j.get("reviews", [])}'); tot.update(j['totals']); delta.update({f'{st}:{k}': v for k, v in j.get('copies_delta', {}).items()})
        if not ok: continue
        if 'copies_old' in B:
            why = 'copies run - baseline by group: ' + (', '.join(f'{k} {v:+d}' for k, v in delta.items()) or 'not in the g03 JSON') + ' (seeded = arrays with detector seeds, which the baseline ran without {definition})'
            for item, good, txt in ((f'g03all_copies_{G}', B['copies_old'] <= tot['copies'] <= B['copies_prev'], f'copies {tot["copies"]} between {B["copies_old"]} and {B["copies_prev"]} (older and previous run)'),
                                    (f'g03all_confbp_{G}', tot['conf_bp'] >= B['confbp_old'], f'confident bp {tot["conf_bp"]} >= older run {B["confbp_old"]}')):
                if good: g.say('PASS', item, txt)
                else: g.review(item, [dict(genome=G, kind='bound:' + item, detail=txt + ' | ' + why, rule='none', verdict='UNEXPLAINED')], txt + ' | ' + why)
        else: g.nobase(f'g03all_copies_{G}', G, f'copies {tot["copies"]}, confident bp {tot["conf_bp"]}')
    g.done()


def gdefs(a):
    g = Gate(a.tree, 'gdefs'); T = a.tree; DF = layout(T, 'defs_final', 'denovo_final_v50'); DG = layout(T, 'defs_graph', 'denovo_graph_v50')
    for G in a.genomes:
        B = base(G); sp = os.path.join(DG, G, 'support.tsv'); ca = os.path.join(setdir(T, 'sat', G), '03_array_consensus.tsv')
        fresh = os.path.exists(sp) and os.path.getmtime(sp) > os.path.getmtime(ca)
        g.check(fresh, f'gdefs_support_fresh_{G}', f'support.tsv rebuilt after step 03 ({sp})')
        if not fresh: continue
        ns = len(rd(sp)); nc = sum(len(rd(os.path.join(setdir(T, st, G), '03_array_consensus.tsv'))) for st in ('sat', 'new') if os.path.exists(os.path.join(setdir(T, st, G), '03_array_consensus.tsv')))
        g.check(ns >= nc, f'gdefs_support_rows_{G}', f'support rows {ns} >= consensus classes {nc} (difference {ns - nc} = sub-unit classes)')
        n = {k: len(rd(os.path.join(DF, G, f'{k}.tsv'))) for k in ('families', 'subfamilies', 'letters')}
        if B.get('prev_tree'):
            D9 = os.path.join(B['prev_tree'], B.get('prev_defs', 'denovo_final_v49'), G)
            n9 = {k: len(rd(os.path.join(D9, f'{k}.tsv'))) if os.path.exists(os.path.join(D9, f'{k}.tsv')) else None for k in n}
            for k, r48 in (('families', B.get('fam_old')), ('subfamilies', B.get('sub_old')), ('letters', B.get('let_old'))):
                if r48 is None or n9[k] is None: g.history(None, f'gdefs_{k}_{G}', f'{k} {n[k]} (older run {r48}, previous run {n9[k]})'); continue
                lo, hi = 0.9 * min(r48, n9[k]), 1.1 * max(r48, n9[k])
                txt_ = f'{k} {n[k]} (older run {r48}, previous run {n9[k]}; accepted {lo:.0f}-{hi:.0f})'
                g.history(lo <= n[k] <= hi, f'gdefs_{k}_{G}', txt_)      # 2026-12-04 (WL45.GATES.HISTORY_REPORT_ONLY): INFO for every run; before, INFO only with config baseline compare_counts = "info", else FAIL
            xw = os.path.join(DF, G, 'name_crosswalk_v48.tsv'); kept = lambda p: sum(1 for r in rd(p) if r['status'] == 'kept')
            if os.path.exists(xw):      # the crosswalk of THIS run must exist (stable names step): that stays a check; how many names it kept against the previous run is history
                xw9 = os.path.join(D9, 'name_crosswalk_v48.tsv'); k = kept(xw)
                g.say('PASS', f'gdefs_names_crosswalk_{G}', f'{xw} written by the stable names step ({k} names of record kept)')
                if os.path.exists(xw9): k9 = kept(xw9); g.history(k >= 0.95 * k9, f'gdefs_names_kept_{G}', f'names of record kept {k} (previous run {k9}; former bound >= 95 %)')
                else: g.history(None, f'gdefs_names_kept_{G}', f'names of record kept {k}; {xw9} of the previous run is absent')
            else: g.check(False, f'gdefs_names_crosswalk_{G}', f'{xw} missing (stable names step)')
        else: g.nobase(f'gdefs_counts_{G}', G, ' '.join(f'{k} {v}' for k, v in n.items()))
        fam = {(r['array_id'], r['monomer_class']): r['family'] for r in rd(os.path.join(DF, G, 'classes_families.tsv')) if r['family']}
        empty = collections.Counter(); tot = collections.Counter()
        for st in ('sat', 'new'):
            p = os.path.join(setdir(T, st, G), '03_monomer_copies.tsv')
            if not os.path.exists(p): continue
            with open(p, newline='', encoding='utf-8') as fh:
                it = csv.reader(fh, delimiter='\t'); h = next(it); ia, ic, iff = h.index('array_id'), h.index('monomer_class'), h.index('family_id')
                for r in it:
                    if (r[ia], r[ic]) in fam: tot[st] += 1; empty[st] += r[iff] in ('', 'NA', '.', 'unassigned')
        g.check(empty['sat'] == 0, f'gdefs_family_id_{G}', f'main set: copies with empty or "unassigned" family_id whose class has a family: {empty["sat"]} of {tot["sat"]}')
        # the new set: denovo_apply_v3.py writes family_id only into the main set (review G2 no. 3; open decision D7). Reported, not a stop.
        g.say('INFO', f'gdefs_family_id_newset_{G}', f'new set: {empty["new"]} of {tot["new"]} copies of classes with a family carry no family_id in 03_monomer_copies.tsv '
              f'(v4.9b behaviour: families of the new set are read from famnew.tsv / classes_families.tsv; decision D7)')
    hd = sc5.path('hand_decisions_mapped', os.path.join(T, 'run_inputs', 'hand_decisions_mapped.tsv')); hd = P(hd)
    g.check(os.path.exists(hd), 'gdefs_hand_decisions', f'{hd} written by the stable-names step')
    bad = []
    for G in a.genomes:
        l0 = os.path.join(T, 'logs', f'defs0_support.{G}.log')
        bad += [l for l in open(l0, encoding='utf-8', errors='replace') if 'no consensus' in l] if os.path.exists(l0) else [f'log missing {l0}']
    g.check(not bad, 'gdefs_defs0_log', f'no "no consensus" lines in the defs0 logs ({len(bad)})')
    review = [x for x in str(sc5.switch('hand_review_families', '')).replace(',', ' ').split()]
    if os.path.exists(hd):
        for r in rd(hd):
            if any(x in '\t'.join(r.values()) for x in review): g.say('INFO', 'gdefs_hand_row', ' | '.join(f'{k}={v}' for k, v in r.items())[:400])
    if review:
        ok = os.environ.get('SATCHAIN_HAND_OK') == '1' or os.environ.get('V49B_HAND_OK') == '1'
        g.check(ok, 'gdefs_hand_review', f'author reviewed the {" / ".join(review)} rows of the mapped hand decisions (mapping, absorbed families) before the catalogue: set SATCHAIN_HAND_OK=1 and rerun')
    g.done()


def cat_counts(path):
    if not os.path.exists(path): return None
    cat = rd(path); sat = [r for r in cat if r['element_class'].split(':')[0] == 'satellite']
    c = dict(runs=len(cat), sat_mb=sum(int(r['bp']) for r in sat) / 1e6, gene_mb=sum(int(r['bp']) for r in cat if r['element_class'].startswith('gene_array')) / 1e6, fams={r['family'] for r in sat})
    c['sat100_mb'] = sum(int(r['bp']) for r in sat if r.get('unit_class') == 'satellite') / 1e6 if sat and 'unit_class' in sat[0] else None
    return c


def toward(g, item, n, n48, n49): g.history(abs(n - n48) < abs(n - n49), item, f'runs {n}: toward the older run {n48} (previous run {n49})')      # 2026-12-04 (WL45.GATES.HISTORY_REPORT_ONLY): was a FAIL


def gA(a):
    g = Gate(a.tree, 'gA'); T = a.tree
    for G in a.genomes:
        B = base(G); log = os.path.join(T, 'logs', f'A_runs.{G}.log'); L = open(log, encoding='utf-8', errors='replace').read() if os.path.exists(log) else ''
        fixed = sc5.g(G, 'hmm56_params', None)
        if fixed:
            g.check('HMM parameters read from' in L, f'gA_params_used_{G}', f'stage A log: step 56 read the fixed parameters ({fixed})')
            keep = lambda p: [l for l in open(p) if l.split('\t')[0].startswith(('P(', 'emission'))] if os.path.exists(p) else None
            pin, pout = keep(P(fixed)), keep(os.path.join(T, 'run', f'hmm56_{G}', '56_hmm_params.tsv'))
            g.check(pin is not None and pin == pout, f'gA_params_equal_{G}', 'transition + emission rows of run/hmm56_<G>/56_hmm_params.tsv = the fixed parameters')
        else: g.say('INFO', f'gA_params_{G}', 'no fixed step-56 parameters configured for this genome: the HMM was trained on this run')
        br = [l for l in L.splitlines() if l.startswith('continuity evidence:')]
        g.check(len(br) >= 1, f'gA_continuity_evidence_{G}', f'stage A log: "continuity evidence" line ({len(br)})')
        for l in br: g.say('INFO', 'gA_bridge', l[:300])
        n = cat_counts(os.path.join(T, 'run', 'cat59_pass1', f'59_catalogue_{G}.tsv'))
        if n is None: g.check(False, f'gA_cat59_pass1_{G}', 'cat59_pass1 missing'); continue
        if B.get('prev_tree'):
            n9 = cat_counts(os.path.join(B['prev_tree'], 'run', 'cat59_pass1', f'59_catalogue_{G}.tsv')); n8 = cat_counts(os.path.join(B['old_tree'], 'run', 'cat59_pass1', f'59_catalogue_{G}.tsv')) if B.get('old_tree') else None
            # 2026-12-04 (WL45.GATES.HISTORY_REPORT_ONLY): gA_runs (toward the older run) and gA_sat100 (within 1 % of the previous run) were FAIL items; now INFO
            if n9 is None: g.history(None, f'gA_runs_{G}', f'pass-1 runs {n["runs"]}; the pass-1 catalogue of the previous run is absent')
            else:
                toward(g, f'gA_runs_{G}', n['runs'], n8['runs'] if n8 else B.get('runs_old', 0), n9['runs'])
                if n['sat100_mb'] is not None and n9['sat100_mb']:
                    d = n['sat100_mb'] / n9['sat100_mb'] - 1
                    g.history(abs(d) <= 0.01, f'gA_sat100_{G}', f'pass-1 satellite Mb (unit >= 100 bp) {n["sat100_mb"]:.3f} vs previous run {n9["sat100_mb"]:.3f} ({d:+.2%}; former limit 1 %)')
                else: g.say('INFO', f'gA_sat100_{G}', 'unit_class not in cat59_pass1: reported at gcat')
        else: g.nobase(f'gA_runs_{G}', G, f'pass-1 runs {n["runs"]}')
    g.done()


def gcat(a):
    g = Gate(a.tree, 'gcat'); T = a.tree; DF = layout(T, 'defs_final', 'denovo_final_v50')
    for G in a.genomes:
        B = base(G); n = cat_counts(os.path.join(T, 'run', 'cat59', f'59_catalogue_{G}.tsv'))
        if n is None: g.check(False, f'gcat_cat59_{G}', 'cat59 missing'); continue
        df = {r['family'] for r in rd(os.path.join(DF, G, 'families.tsv'))}; miss = sorted(f for f in n['fams'] if f and f not in df)
        if B.get('prev_tree'):
            n9 = cat_counts(os.path.join(B['prev_tree'], 'run', 'cat59', f'59_catalogue_{G}.tsv')); n8 = cat_counts(os.path.join(B['old_tree'], 'run', 'cat59', f'59_catalogue_{G}.tsv')) if B.get('old_tree') else None
            # 2026-12-04 (WL45.GATES.HISTORY_REPORT_ONLY): gcat_runs, gcat_sat100_mb (1 %), gcat_sat_mb (2 %), gcat_gene_mb (1 %) and gcat_families_in_defs
            # (bound relative to the previous run) were FAIL items; now INFO. The catalogue of this run (gcat_cat59) and gcat_tiled_flag stay checks.
            if n9 is None:
                g.history(None, f'gcat_runs_{G}', f'runs {n["runs"]}, satellite Mb {n["sat_mb"]:.3f}, gene-array Mb {n["gene_mb"]:.3f}; the catalogue of the previous run is absent')
                g.say('INFO', f'gcat_families_in_defs_{G}', f'catalogue satellite families not in the definitions: {len(miss)} {miss[:6]}')
            else:
                toward(g, f'gcat_runs_{G}', n['runs'], n8['runs'] if n8 else B.get('runs_old', 0), n9['runs'])
                for k, lim, lab in (('sat100_mb', 0.01, 'satellite Mb, unit >= 100 bp'), ('sat_mb', 0.02, 'satellite Mb'), ('gene_mb', 0.01, 'gene-array Mb')):
                    if n[k] is None or not n9[k]: g.history(None, f'gcat_{k}_{G}', f'{lab} {n[k]} vs previous run {n9[k]}: no ratio'); continue
                    d = n[k] / n9[k] - 1
                    g.history(abs(d) <= lim, f'gcat_{k}_{G}', f'{lab} {n[k]:.3f} vs previous run {n9[k]:.3f} ({d:+.2%}; former limit {lim:.0%})')
                p9 = os.path.join(B['prev_tree'], B.get('prev_defs', 'denovo_final_v49'), G, 'families.tsv')
                df9 = {r['family'] for r in rd(p9)} if os.path.exists(p9) else None; miss9 = [f for f in n9['fams'] if f and f not in df9] if df9 is not None else None
                g.history(None if miss9 is None else len(miss) <= 1.1 * len(miss9) + 5, f'gcat_families_in_defs_{G}', f'catalogue satellite families not in the definitions: {len(miss)} (previous run {len(miss9) if miss9 is not None else "absent"}) {miss[:6]}')
        else:
            g.nobase(f'gcat_runs_{G}', G, f'runs {n["runs"]}, satellite Mb {n["sat_mb"]:.3f}, gene-array Mb {n["gene_mb"]:.3f}')
            g.say('INFO', f'gcat_families_in_defs_{G}', f'catalogue satellite families not in the definitions: {len(miss)} {miss[:6]}')
    # 2026-12-04 (lane WL45 L13; author decision WL45.MACSAT06.EVIDENCE): the hand decisions against the evidence of THIS run (59_final_catalogue.py
    # writes run/cat59/59_hand_decision_check_<G>.tsv). agree = applied (PASS). disagree and no-evidence = NOT applied and a FAIL: the author
    # decides, neither the old decision nor the 59g rule wins silently. A decision whose family name no family of this run carries: INFO.
    hdm = sc5.path('hand_decisions_mapped', os.path.join(T, 'run_inputs', 'hand_decisions_mapped.tsv')); hdm = P(hdm)
    for G in a.genomes:
        want = [r for r in rd(hdm) if r.get('haplotype') == G] if os.path.exists(hdm) else []
        p = os.path.join(T, 'run', 'cat59', f'59_hand_decision_check_{G}.tsv')
        if not os.path.exists(p):
            if want: g.check(False, f'gcat_hand_decision_{G}', f'{p} missing although {len(want)} hand decision(s) name this genome: the check of the decisions against this run was not made')
            else: g.say('INFO', f'gcat_hand_decision_{G}', 'no hand decision for this genome')
            continue
        hr = rd(p); seen = {r['family'] for r in hr}; lost = [r['family'] for r in want if r['family'] not in seen]
        if lost: g.check(False, f'gcat_hand_decision_{G}', f'hand decisions without a row in {p}: {lost}')
        if not hr and not lost: g.say('INFO', f'gcat_hand_decision_{G}', 'no hand decision for this genome')
        for r in hr:
            txt = f"hand decision {r['family']} -> {r['hand_decision']}: {r['check']}; applied {r['applied']}; 59g rule of this run {r['unit_content_rule_59g']}; label written {r['element_class_written']}; {r['runs']} runs, {int(r['bp']) / 1e6:.3f} Mb | {r['evidence']}"
            item = f"gcat_hand_decision_{r['family']}_{G}"
            if r['check'] == 'agree': g.say('PASS', item, txt)
            elif r['check'] == 'family-not-in-run': g.say('INFO', item, txt)
            else: g.check(False, item, txt + ' | the decision was NOT applied: the evidence of this run ' + ('contradicts it' if r['check'] == 'disagree' else 'is absent') + '; for the author')
    tf = os.path.join(T, 'run', 'tiled_flag'); g.check(os.path.isdir(tf) and len(os.listdir(tf)) > 0, 'gcat_tiled_flag', f'{tf} written')
    g.done()


def nrows(p): return sum(1 for _ in open(p, encoding='utf-8', errors='replace')) - 1 if os.path.exists(p) else None


def gprod(a):
    g = Gate(a.tree, 'gprod'); T = a.tree; R = os.path.join(T, 'run')
    for d in ('library_release', 'run_axis', 'metrics59h', 'igv_tracks', 'benchmarks', 'ideograms', 'library_pair_check', os.path.join('cat53', 'o2')):
        p = os.path.join(R, d); g.check(os.path.isdir(p) and len(os.listdir(p)) > 0, f'gprod_{os.path.basename(d)}', f'{p} written')
    for G in a.genomes:
        B = base(G); n = nrows(os.path.join(R, 'cat53', f'{G}_existing', '53b', '53b_topologies.tsv'))
        if B.get('prev_tree'):
            n9 = nrows(os.path.join(B['prev_tree'], 'run', 'cat53', f'{G}_existing', '53b', '53b_topologies.tsv'))
            # 2026-12-04 (WL45.GATES.HISTORY_REPORT_ONLY): 'topologies <= previous run' was a FAIL; now INFO. That the table of THIS run is written stays a check.
            g.check(n is not None, f'gprod_53b_{G}', f'53b topologies written ({n})')
            g.history(None if n is None or n9 is None else n <= n9, f'gprod_53b_vs_prev_{G}', f'53b topologies {n} (previous run {n9}; former bound: not more than the previous run)')
        else: g.check(n is not None, f'gprod_53b_{G}', f'53b topologies written ({n}); no baseline')
        # v5.0 (review G3 no. 2): every satellite run given to step 53 must have copies; gap-split runs had 0 before the parent-array fix
        s53 = os.path.join(R, 'cat53', f'{G}_existing', '53_array_summary.tsv')     # one row per run, with n_copies (53_summary.tsv has no such column)
        if os.path.exists(s53) and 'n_copies' in open(s53, encoding='utf-8').readline().rstrip('\r\n').split('\t'):      # 2026-12-04 (WL45 L13): line end stripped; before, n_copies as the LAST column kept its newline and the check 'could not be made' (FAIL)
            rr = rd(s53); z = [r['array_id'] for r in rr if r.get('n_copies') in ('0', '')]
            g.check(not z, f'gprod_53_copies_{G}', f'runs with 0 copies in step 53: {len(z)} of {len(rr)} {z[:5]}')
        else: g.check(False, f'gprod_53_copies_{G}', f'{s53} missing or without the column n_copies: the 0-copy check could not be made')
    g.done()


def gfinal(a):
    g = Gate(a.tree, 'gfinal'); T = a.tree; num = [f for f in os.listdir(os.path.join(T, 'run')) if f.startswith('NUMBERS_')] if os.path.isdir(os.path.join(T, 'run')) else []
    g.check(bool(num), 'gfinal_numbers', f'run/NUMBERS_*.tsv written ({num})')
    # 2026-12-02 (lane L23): the core depends on the ANNOTATION completeness (gate gannot), never on the cross-species layer. Recurrence phase A is
    # named as what it is; a phase that was not run, or whose controls failed, is never read as 'no recurrence'.
    import layer_states as LS
    ga, gf = LS.gate_result(T, 'gannot'); g.check(ga is not None and ga != 'FAIL', 'gfinal_annotation_completeness', f'gate gannot: {ga or "NOT_RUN"} {" ".join(gf)}')
    rs = LS.recurrence_state(T); g.data['recurrence_phase_A'] = rs
    if rs['state'] == 'FAILED': g.check(False, 'gfinal_recurrence_phase_A', rs['text'])
    else: g.say('PASS' if rs['state'] == 'RUN' else rs['state'], 'gfinal_recurrence_phase_A', rs['text'])
    for ph, gn in (('A', 'grec'), ('B', 'grec_B'), ('C', 'grec_C')):      # an absent layer is NOT ASSESSED, never "none found"
        p = os.path.join(T, 'logs', f'gate_{gn}.json'); r_ = json.load(open(p)).get('result') if os.path.exists(p) else None
        g.say('INFO', f'gfinal_recurrence_{ph}', f'recurrence phase {ph}: ' + (f'gate {gn} {r_}' if r_ else 'ABSENT from this release: NOT ASSESSED (no statement about presence or absence of recurrence follows from it)')); g.data.setdefault('recurrence_layers', {})[ph] = r_ or 'NOT_ASSESSED'
    s = os.path.join(T, 'run', 'compare', 'vs_old', 'summary.txt')
    Bs = {G: base(G) for G in a.genomes}; have = [G for G in a.genomes if Bs[G].get('prev_tree')]
    if not have: g.say('INFO', 'gfinal_compare', 'no genome has a baseline: version comparison not made'); g.done()
    # 2026-12-04 (lane WL45 L13; author decision WL45.GATES.HISTORY_REPORT_ONLY): everything below compares with an older run (the summary of
    # stage compare, the verdict count of the previous run, the known pairs of the v4.9 summary). Before: gfinal_compare, gfinal_verdicts
    # (line missing), gfinal_known_pairs_read and gfinal_known_pairs (v4.9 summary missing) were FAIL, gfinal_verdicts (above the previous
    # count) and gfinal_known_pairs (lines differ) were REVIEW_REQUIRED. Now each is INFO with the numbers; the differing lines are still
    # written to logs/gate_gfinal_history_known_pairs.tsv. The checks above (numbers table, annotation completeness, recurrence) are unchanged.
    if not os.path.exists(s): g.history(None, 'gfinal_compare', f'{s} missing (stage compare): the version comparison is not reported'); g.done()
    txt = open(s, encoding='utf-8').read()
    for G in have:
        m = re.search(rf'^{G}: synteny-inferred.*verdict changed (\d+)', txt, re.M); v = int(m.group(1)) if m else None; vp = Bs[G].get('verdict_changed_prev')
        txt_ = f'candidate-region verdict changed {v} (previous run {vp})'
        g.history(None if v is None or vp is None else v <= vp, f'gfinal_verdicts_{G}', txt_ + (': line missing in the summary' if v is None else ''))
    s9 = os.path.join(Bs[have[0]]['prev_tree'], 'run', 'compare', 'v49_vs_v48', 'summary.txt')
    kp = lambda t: re.findall(r'^  \S+ \(.*?\): v4\.8 .*$', t.split('--- known pairs')[-1].split('--- pilot')[0], re.M)
    if os.path.exists(s9):
        a1, a9 = kp(txt), kp(open(s9, encoding='utf-8').read())
        g.history(bool(a1) and bool(a9), 'gfinal_known_pairs_read', f'known-pairs lines read: this run {len(a1)}, previous run {len(a9)}')
        rows = [dict(kind='known_pair:' + w, detail=l) for w, p, q in (('only this run', a1, a9), ('only previous run', a9, a1)) for l in p if l not in q]
        with open(os.path.join(g.logdir, 'gate_gfinal_history_known_pairs.tsv'), 'w', newline='\n', encoding='utf-8') as fh:
            fh.write('kind\tdetail\n'); fh.writelines(f'{r["kind"]}\t{r["detail"]}\n' for r in rows)
        g.history(a1 == a9, 'gfinal_known_pairs', f'known pairs against the previous run: {len(a1)} lines, {len(rows)} lines in one run only (gate_gfinal_history_known_pairs.tsv); '
                  'compare_v49_v48.py joins classes by array id, and ids are renumbered after a masked interval {definition}')
    else: g.history(None, 'gfinal_known_pairs', f'{s9} missing: known pairs not compared')
    g.done()


def s03_root(a):
    """the folder that holds <G>/existing and <G>/new step-03 tables: --s03-root (the driver gives {s03dir}), else <tree>/s03_pristine"""
    return getattr(a, 's03_root', None) or os.path.join(a.tree, 's03_pristine')


def gfork(a, name='gfork', g=None):
    """NEW in v5.0, after the fork: nothing lost. Per genome: copies in the route table = copies of the step-03 tables; every array of
    the 02 tables has at least one row; every unrouted row has a reason; small-repeat seeds exist when small-repeat segments exist."""
    g = g or Gate(a.tree, name); T = a.tree
    for G in a.genomes:
        p = os.path.join(T, 'fork', G, 'route_segments.tsv')
        if not os.path.exists(p): g.check(False, f'gfork_table_{G}', f'{p} missing'); continue
        rows = rd(p); n = sum(int(r['n_copies']) for r in rows); want = 0; arrs = set()
        for st in ('sat', 'new'):
            d = os.path.join(s03_root(a), G, SETNAME[st]) if os.path.isdir(os.path.join(s03_root(a), G, SETNAME[st])) else setdir(T, st, G)
            if os.path.exists(os.path.join(d, '03_monomer_copies.tsv')): want += nrows(os.path.join(d, '03_monomer_copies.tsv')); arrs |= {r['array_id'] for r in rd(os.path.join(d, '02_satellite_arrays.tsv'))}
        g.check(n == want, f'gfork_copies_{G}', f'copies in the route table {n} = copies of step 03 {want}')
        got = {r['array_id'] for r in rows}; g.check(arrs <= got, f'gfork_arrays_{G}', f'arrays without a row: {len(arrs - got)} of {len(arrs)}')
        nr = [r for r in rows if r['route'] == 'unrouted' and not r['reason']]; g.check(not nr, f'gfork_reasons_{G}', f'unrouted segments without a reason: {len(nr)}')
        c = collections.Counter(r['route'] for r in rows); bp = collections.Counter()
        for r in rows: bp[r['route']] += int(r['span_bp']) if int(r['n_copies']) else 0
        ls = os.path.join(T, 'fork', G, 'lane_summary.tsv')
        if os.path.exists(ls):   # written by fork_split (after this gate on a first run): lanes add up to the copies read
            L = rd(ls); lane = sum(int(r['copies']) for r in L if r['lane'] in ('satDNA', 'small')); allc = sum(int(r['copies']) for r in L if r['lane'].startswith('all'))
            g.check(lane == allc == want, f'gfork_lanes_{G}', f'copies in the two lanes {lane} = copies read {allc} = copies of step 03 {want}')
        g.say('INFO', f'gfork_routes_{G}', ' | '.join(f'{k}: {c[k]} segments, {bp[k] / 1e6:.2f} Mb' for k in sorted(c)) + f' | rules disagree on {sum(1 for r in rows if r["rules_disagree"] == "yes")} segments')
    g.done()


def gsplit(a):
    a2 = a; g = Gate(a.tree, 'gsplit'); ok = True
    for G in a.genomes:
        if not os.path.exists(os.path.join(a.tree, 'fork', G, 'lane_summary.tsv')): g.check(False, f'gsplit_table_{G}', 'fork/<G>/lane_summary.tsv missing (stage fork_split)'); ok = False
    if not ok: g.done()
    # 2026-11-29 (lane F1, decision FE3): the planted-control table of the fork evidence must be complete and consistent with its own rule
    # (every check has POS- and NEG- cells; rates and limits follow from the counts). A check that FAILED its validation is a valid table.
    try: import fork_evidence as FE_
    except Exception as e: FE_ = None; g.check(False, 'gsplit_validation_cells', f'fork_evidence.py could not be imported: {e!r}')
    for G in (a.genomes if FE_ else []):
        pv = os.path.join(a.tree, 'fork', G, 'evidence_validation_cells.tsv')
        if not os.path.exists(pv): g.check(False, f'gsplit_validation_cells_{G}', f'{pv} missing (stage fork_evidence, controls per cell)'); continue
        bad = FE_.check_validation_cells(pv); vr = rd(pv); st = collections.Counter(r.get('check_validation', '') for r in vr)
        g.check(not bad, f'gsplit_validation_cells_{G}', f'{len(vr)} control cells; problems {len(bad)} {" ; ".join(bad[:4])}; rows by check validation: ' + ', '.join(f'{k or "(blank)"} {v}' for k, v in sorted(st.items())))
    # v5.0 (2026-11-26, non-exclusive fork): with fork_mode = layers NO copy leaves the satDNA path: the path tables hold every step-03 copy
    for G in a.genomes:
        for st in ('sat', 'new'):
            pr = os.path.join(s03_root(a), G, SETNAME[st], '03_monomer_copies.tsv'); pt = os.path.join(setdir(a.tree, st, G), '03_monomer_copies.tsv')      # 2026-12-04 (WL45 L13): the step-03 folder the fork read (--s03-root; default <tree>/s03_pristine)
            if not os.path.exists(pr): g.check(False, f'gsplit_pristine_{st}_{G}', f'{pr} missing: the path tables cannot be compared with step 03'); ok = False; continue
            same = os.path.exists(pt) and md5file(pt) == md5file(pr)      # review two-ways no. 8: identical, not only the same row count
            g.check(same, f'gsplit_allcopies_{st}_{G}', f'satDNA path table {"identical to" if same else "DIFFERS from (or is missing)"} the step-03 table ({nrows(pr)} copies): no copy leaves the path')
        ev = os.path.join(a.tree, 'fork', G, 'evidence_classes.tsv')
        if not os.path.exists(ev): g.check(False, f'gsplit_evidence_{G}', f'{ev} missing (stage fork_evidence)'); continue
        E = rd(ev); keys = collections.Counter((r['set'], r['array_id'], r['monomer_class']) for r in E); rc = {(r['set'], r['array_id'], r['monomer_class']) for r in rd(os.path.join(a.tree, 'fork', G, 'route_classes.tsv'))}
        g.check(set(keys) == rc and all(v == 1 for v in keys.values()), f'gsplit_evidence_rows_{G}', f'classes with a size-bin row {len(rc)}, with exactly one evidence row {sum(1 for k, v in keys.items() if v == 1 and k in rc)}')
        nr = [r for r in E if r['evidence_label'] == 'unresolved' and not (r.get('label_reason') or '').strip()]; lab = collections.Counter(r['evidence_label'] for r in E)
        g.check(not nr, f'gsplit_evidence_reasons_{G}', f'unresolved classes without a reason: {len(nr)}')
        g.say('INFO', f'gsplit_evidence_labels_{G}', ' | '.join(f'{k} {v}' for k, v in sorted(lab.items())))
    if not ok: g.done()
    gfork(a2, name='gsplit', g=g)


def gxsp(a):
    """cross-species completeness: code/gates_core_xsp.py (2026-12-02, lane L23: one STATE per family, an id is not required; the annotation
    completeness is gate gannot of the same file)"""
    import gates_core_xsp as GX; GX.gxsp(a)


if __name__ == '__main__':
    GATES = ['g03', 'g03all', 'gdefs', 'gA', 'gcat', 'gprod', 'gfinal', 'gfork', 'gsplit', 'gxsp']
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0]); ap.add_argument('gate', choices=GATES)
    ap.add_argument('--tree', default=None); ap.add_argument('--set', choices=['sat', 'new']); ap.add_argument('--genome'); ap.add_argument('--cf-dir', dest='cf_dir', help='g03: folder of the counterfactual tables (default [g03_classes] counterfactual_dir or <run>/g03cf/<G>)'); ap.add_argument('--dir', help='g03: the step-03 folder to check')
    ap.add_argument('--seeds', default='', help='g03: the seed table the tables of --dir stand for (default: genome key seeds); given by the driver for a patched step-03 folder')
    ap.add_argument('--s03-root', dest='s03_root', default='', help='gfork / gsplit: folder with <G>/existing and <G>/new step-03 tables (default <tree>/s03_pristine)')
    a = ap.parse_args(); a.tree = P(a.tree or sc5.run_root()); a.dir = P(a.dir) if a.dir else None; a.seeds = P(a.seeds) if a.seeds else None; a.s03_root = P(a.s03_root) if a.s03_root else None
    a.genomes = [a.genome] if a.genome else sc5.genomes()
    if a.gate == 'g03' and not (a.set and a.genome): ap.error('g03 needs --set and --genome')
    globals()[a.gate](a)
