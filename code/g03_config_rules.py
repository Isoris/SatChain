#!/usr/bin/env python3
"""g03_config_rules.py (SatChain v5.0, gate g03 v3; 2026-12-04, lane WL45 L01; author decision of 4 Dec 2026: "option 1").
What gate g03 needs when the step-03 configuration of the run holds a DEFINITION the baseline run did not have. g03_classes.py is not
edited (stage g03cf loads it, so its fingerprint covers that file): this module calls g03_classes.compare_set() and then re-reads its
result. Without a definition difference the result of g03_classes.compare_set() is returned as it is.

Which definitions differ is read from the DATA of the two runs, never from a genome name or a configuration name:
  tract scan         ON in a run when its 03_array_status.tsv has the column tract_regions with at least one number (step 03 writes the
                     tract columns only with SATCHAIN_TRACTS=1). The rules below act only when it is ON in the run and OFF in the baseline.
  tract region       the T.. (tract) and I00 (interruption) tiles of an array, adjacent tiles merged; an array "has tract regions" when its
                     status row says tract_regions > 0.
  laid over / masked seedfix.tract_regions(): the regions are masked (N) BEFORE the decomposition when tract_region_bp >= share x array
                     length, share = SATCHAIN_TRACT_MASK_MIN_SHARE of the SWITCHES file of the run; below it the array is decomposed as
                     before and the regions are laid over the finished tiling (seedfix.splice()).

1  GROUP tracts. A matched array that is 'strict' in g03_classes (no seed unit, same unit-reduction rows) and has tract regions leaves the
   strict group: g03s_reproducible keeps testing every strict array WITHOUT tract regions, unchanged (same test, same FAIL). The arrays that
   left get regression rows (kind tiles / status) like the arrays of the groups seeded and decision_changed.
2  RULES tracts and tracts_masked for a tile difference of an array with tract regions that no rule of g03_classes explains (rule none; a
   difference that follows a class / input-field difference, or that seeding / reduction explains, keeps that ONE explanation). Each is
   tested on the tiles and the status row of that array:
     for both   (a) the T / I tiles of the run give the tract counts of the status row (regions, region bp, T tiles, I tiles);
                (b) no other tile of the run overlaps a region.
     tracts     regions laid over the tiling (region bp < share x array length):
                (c) the run tiles that are not T / I are EXACTLY the baseline tiles put through seedfix.splice() at the regions of the run:
                    a tile without overlap unchanged; a tile >= 50 % inside the regions dropped; any other tile cut to its longest piece
                    outside the regions, same class and strand (multiset of chrom, start, end, strand, class);
                (d) the numbers of dropped and cut baseline tiles are sd_tiles_dropped_in_regions and sd_tiles_trimmed_at_regions of the status row.
                {definition}: the tract scan; the decomposition itself is reproduced tile by tile.
     tracts_masked   regions masked before the decomposition (region bp >= share x array length): (a), (b) and, since round 2 (verifier
                conditions F1 / F2, 2026-12-04):
                (r) the APPLIED unit reductions of the array are those of the baseline (g03_classes.applied on 03_unit_reduction.tsv). When
                    they differ the row stays UNEXPLAINED: masked tracts and changed reductions cannot be separated {definition} /
                    {execution version};
                (e) the bp the run tiles cover outside the regions are >= ratio x the bp the baseline tiles cover outside the same regions
                    (union of the tiles; ratio = [g03_config_rules] masked_min_covered_ratio, default 0.90): a collapsed tiling is not explained.
                Step 03 decomposed another input sequence, so seed, library and every tile outside the regions can change. {definition}.
                LIMIT, stated in each row: the tiles outside the regions are NOT predicted; a reproducibility fault that keeps the coverage
                is not seen by this gate (the control would be the baseline program on the masked sequence).
     A test that does not hold leaves the row UNEXPLAINED with the reason. SATCHAIN_TRACT_MASK_MIN_SHARE missing in SWITCHES: UNEXPLAINED.
   Round 3, author decisions of 4 Dec 2026 (registered WL45.G03):
     LAIDOVER_STRUCTURAL  g03s_reproducible_tracts (structural, FAIL, cannot be accepted): a former strict array with identical input
                fields whose regions are LAID OVER must pass (a)-(d) and keep its status; one that does not is a FAIL and gets no review
                row. Round 4 (second verifier, N1): EVERY such array goes through (a)-(d), also one whose tile set equals the baseline
                (a status row that claims regions without T / I tiles fails (a)); the item counts the arrays that went through the test. Former strict arrays whose regions were MASKED have no reproduction test and stay regression rows (the item says how many).
     SEEDED_REDUCTION     the reduction rule of g03_classes (the APPLIED unit reductions of the array differ from the baseline) also
                explains a tile difference of an array of the group seeded in which no seed was admitted: no seed class (D..) in its run
                tiles AND no accepted seed in its status row (seeds_accepted NA / none). Cause {execution version}: unit-reduction rules of
                step 03. For an array with tract regions it applies only where the tract test stopped at (c) (laid over; (a), (b) hold) or
                at (r) (masked; (a), (b), (e) hold; (e) is tested before (r)). Labels that differ without a change of the applied
                reductions, a seed class in the run, an accepted seed in the status row: not explained. Round 4 (N3): for a masked
                array the cause names both, {definition} / {execution version}: the gate cannot separate them, the author's decision
                WL45.G03.SEEDED_REDUCTION accepts the row.
   Round 4 (N4): a rerun folder that records FASTA_MD5 must have the md5 of the genome FASTA of the run; a folder that does not record it
   is taken, and the item says 'genome FASTA of the folder not compared'.
3  PILOT. The frozen pilot (config baseline 'pilot') was made under the definitions of the baseline. A frozen pilot array whose run array has
   tract regions (pilot without the tract scan), or seed units under SATCHAIN_SEED_ADMIT=tested (pilot status without the column seeds_tested),
   is NOT COMPARABLE {definition} with the frozen pilot; every other frozen pilot array is tested as before (g03_pilot_frozen2).
   RERUN CONTROL (g03_pilot_rerun, structural): folders of step-03 outputs made with the configuration of the run, listed in settings.toml
   [g03_config_rules] pilot_rerun. A folder counts only when its CODE_MD5.txt equals the FROZEN md5 lines of the SWITCHES file of the run for
   every file both record (03_monomer_copies.py and seedfix.py must be recorded) and its 03.log line 'step-03 switches:' equals every
   SATCHAIN_ value of SWITCHES it records (SATCHAIN_TRACTS and SATCHAIN_SEED_ADMIT must be recorded). Every array of such a folder, matched by
   coordinates, must give the run's tiles (multiset) and reduction rows: a difference is a FAIL. A folder that is missing or was made with
   another configuration is a FAIL too (the entry is then wrong).
   Round 2 (verifier conditions F3 / F4, 2026-12-04). A folder must ALSO: give, in the 'settings:' line of its 03.log, the values of the
   OPTIONS line of the run's SWITCHES (--pool-low, --kmer-rescue, --sd-big-threads, --edge-fix, --split-multiples; --min-array-bp is not in
   that line: every array of the folder must be at least that long, so the option acts the same on them; an option this module does not
   know refuses the folder); have the SEED_MD5 of the run when the folder records a seed md5 or a seed path that can be read (else the item
   text says 'not recorded'); and show NO use of a cache of decomposition rows (03_profile.tsv must exist with the column sd_cache_hits, sum
   0, and no SATCHAIN_SD_CACHE value in the log): a folder that used the cache is refused, and that is a FAIL unless every array of it is in
   another listed folder that qualifies. A frozen pilot array that is NOT COMPARABLE and has no rerun control in a qualifying folder is a
   FAIL of g03_pilot_rerun (also when no folder is listed at all): a pilot array never loses its verdict silently.
   What the control is: a rerun on the same code and switches, not an independent decomposition.
Nothing is switched on or off by configuration: [g03_config_rules] takes pilot_rerun and the numeric bound masked_min_covered_ratio only, any
other key raises."""
import sys, os, re, csv, ast, hashlib, collections
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import g03_classes as GC
csv.field_size_limit(1 << 30)

RULES = GC.RULES + ('tracts', 'tracts_masked')
GROUPS = ('strict', 'tracts', 'decision_changed', 'seeded')
TRACT_CLASS = re.compile(r'^(T\d+|I00)$')
SHARE_KEY = 'SATCHAIN_TRACT_MASK_MIN_SHARE'
TRACT_COLS = ['array_id', 'array_id_baseline', 'group', 'kind', 'mode', 'rule', 'verdict', 'array_bp', 'tract_region_bp', 'share', 'regions', 'tract_tiles', 'interruption_tiles',
              'baseline_tiles', 'run_tiles_not_TI', 'predicted_only', 'run_only', 'baseline_dropped', 'baseline_cut', 'baseline_tiles_outside_regions', 'of_them_in_run',
              'applied_reductions_differ', 'covered_outside_run_bp', 'covered_outside_baseline_bp', 'covered_ratio', 'part', 'why']
COV_MIN = 0.90                                            # default of [g03_config_rules] masked_min_covered_ratio
RERUN_IS = 'a rerun on the same code and switches, not an independent decomposition'
CORE_CODE = tuple(n + '.py' for n in ('03_monomer_copies', 'seedfix'))      # built here: a script NAME in a string constant would put step 03 into the fingerprint of every gate
CAUSE = '{definition}: tract scan of the step-03 configuration of the run; the baseline ran without it'


def _int(v):
    try: return int(float(v))
    except (TypeError, ValueError): return None


def switch_values(text):
    """KEY=VALUE lines of a SWITCHES file"""
    return {m.group(1): m.group(2).strip() for m in re.finditer(r'^([A-Z][A-Z0-9_]*)=(.*)$', text or '', re.M)}


def frozen_md5(text):
    """{file: md5} of the 'md5 *file' lines of a SWITCHES file (block FROZEN) or of a CODE_MD5.txt"""
    return {os.path.basename(m.group(2)): m.group(1) for m in re.finditer(r'^([0-9a-f]{32})\s+\*?(\S+)\s*$', text or '', re.M)}


def status_table(p):
    """-> ({array: row}, tract scan ON, column seeds_tested present)"""
    if not p or not os.path.isfile(p): return {}, False, False
    rows = GC.rd(p); cols = set(rows[0]) if rows else set()
    return {r['array_id']: r for r in rows}, 'tract_regions' in cols and any(_int(r.get('tract_regions')) is not None for r in rows), 'seeds_tested' in cols


def load_tiles(p, keep):
    """ONE streamed pass: {array: [(chrom, start, end, strand, class)]} of the arrays in keep"""
    T = collections.defaultdict(list)
    if not keep or not os.path.isfile(p): return T
    with open(p, newline='', encoding='utf-8') as fh:
        it = csv.reader(fh, delimiter='\t'); h = next(it); ia = h.index('array_id'); i0, i1, i2, i3, i4 = (h.index(c) for c in GC.TILE)
        for r in it:
            if r[ia] in keep: T[r[ia]].append((r[i0], int(r[i1]), int(r[i2]), r[i3], sys.intern(r[i4])))
    return T


def merge(iv):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1]: out[-1][1] = max(out[-1][1], e)
        else: out.append([s, e])
    return [(s, e) for s, e in out]


def _ov(s, e, F): return sum(max(0, min(e, b) - max(s, a)) for a, b in F if a < e and b > s)


def splice_tiles(tiles, F):
    """seedfix.splice() on a tile list, F = merged regions (genomic, end exclusive) -> (tiles, dropped, cut): a tile without overlap stays;
    a tile >= 50 % in the regions is dropped; any other is cut to its longest piece outside the regions (the first one when two are equal)"""
    out = []; nd = nt = 0
    for c, s, e, sd, k in tiles:
        o = _ov(s, e, F)
        if o == 0: out.append((c, s, e, sd, k)); continue
        if o >= 0.5 * (e - s): nd += 1; continue
        free = []; p = s
        for a, b in F:
            if b <= s or a >= e: continue
            if a > p: free.append((p, a))
            p = max(p, b)
        if p < e: free.append((p, e))
        x, y = max(free, key=lambda t: (t[1] - t[0], -t[0])); out.append((c, x, y, sd, k)); nt += 1
    return out, nd, nt


def covered_outside(tiles, F):
    """bp covered by the tiles (their union) outside the regions F"""
    return sum((e - s) - _ov(s, e, F) for s, e in merge((t[1], t[2]) for t in tiles))


def tract_test(run, base, srow, array_bp, share_min, red_differ='', cov_min=COV_MIN):
    """the test of the rules tracts / tracts_masked on ONE array. run, base = tiles (chrom, start, end, strand, class); srow = status row of
    the run; share_min = SATCHAIN_TRACT_MASK_MIN_SHARE of the run (None: not recorded); red_differ = '' or how the applied unit reductions
    of run and baseline differ; cov_min = bound of part (e). -> dict(ok, rule, mode, why, text, + the numbers)"""
    ti = [t for t in run if TRACT_CLASS.match(t[4])]; sd = [t for t in run if not TRACT_CLASS.match(t[4])]
    F = merge((t[1], t[2]) for t in ti); nT = sum(1 for t in ti if t[4][0] == 'T'); rb = _int(srow.get('tract_region_bp'))
    got = (len(F), sum(b - a for a, b in F), nT, len(ti) - nT); want = tuple(_int(srow.get(k)) for k in ('tract_regions', 'tract_region_bp', 'tract_tiles', 'interruption_tiles'))
    bout = [t for t in base if not _ov(t[1], t[2], F)]; rs = collections.Counter(sd)
    o = dict(ok=False, rule='none', mode='', why='', text='', array_bp=array_bp, tract_region_bp=rb, share='', regions=got[0], tract_tiles=got[2], interruption_tiles=got[3], baseline_tiles=len(base),
             run_tiles_not_TI=len(sd), predicted_only='', run_only='', baseline_dropped='', baseline_cut='', baseline_tiles_outside_regions=len(bout), of_them_in_run=sum(1 for t in bout if rs[t]),
             applied_reductions_differ='yes' if red_differ else 'no', covered_outside_run_bp='', covered_outside_baseline_bp='', covered_ratio='', part='')
    if share_min is not None and rb is not None:      # the mode follows from the status row alone (as seedfix.tract_regions decides it)
        o['share'] = f'{rb / max(1, array_bp):.4f}'; o['mode'] = 'masked' if rb >= share_min * max(1, array_bp) else 'laid_over'
    if not ti or got != want:
        o['part'] = 'a'; o['why'] = f'(a) the T / I tiles of the run give regions {got[0]}, region bp {got[1]}, T tiles {got[2]}, I tiles {got[3]}; the status row says {want}'; return o
    inside = sum(1 for t in sd if _ov(t[1], t[2], F))
    if inside: o['part'] = 'b'; o['why'] = f'(b) {inside} run tiles that are not T / I overlap a tract region'; return o
    if share_min is None: o['part'] = 'share'; o['why'] = f'{SHARE_KEY} is not recorded in the SWITCHES file of the run: laid over or masked cannot be told'; return o
    head = f'{got[0]} tract regions, {rb} bp = {100 * rb / max(1, array_bp):.2f} % of the array ({got[2]} T and {got[3]} I tiles; counts = status row; no other run tile overlaps a region)'
    if o['mode'] == 'masked':
        cr, cb = covered_outside(sd, F), covered_outside(base, F); ratio = cr / cb if cb else None
        o.update(covered_outside_run_bp=cr, covered_outside_baseline_bp=cb, covered_ratio='' if ratio is None else f'{ratio:.4f}')
        cov = f'bp covered by tiles outside the regions: run {cr}, baseline {cb}' + ('' if ratio is None else f', ratio {ratio:.3f}')
        if ratio is not None and ratio < cov_min:
            o['part'] = 'e'; o['why'] = f'(e) regions masked before the decomposition ({head}), but the run tiles cover less outside the regions than the bound allows: {cov} < {cov_min:g}'; return o
        if red_differ:
            o['part'] = 'r'; o['why'] = f'(r) masked tracts and changed applied reductions: the cause cannot be separated {{definition}} / {{execution version}} ({head}: >= {100 * share_min:g} %, masked before the decomposition; {red_differ}; {cov})'; return o
        o.update(ok=True, rule='tracts_masked', text=f'{head}: >= {100 * share_min:g} %, so the regions were masked BEFORE the decomposition: step 03 decomposed another input sequence and seed, '
                 f'library and tiles outside the regions can change. Tested: applied unit reductions = baseline; {cov}' + (f' >= {cov_min:g}' if ratio is not None else ' (nothing to cover in the baseline)')
                 + f'. NOT TESTED: the tiles outside the regions themselves (baseline tiles outside the regions {len(bout)}, of them in the run {o["of_them_in_run"]})')
        return o
    pred, nd, nt = splice_tiles(base, F); cp = collections.Counter(pred); po, ro = sum((cp - rs).values()), sum((rs - cp).values())
    o.update(predicted_only=po, run_only=ro, baseline_dropped=nd, baseline_cut=nt)
    if po or ro:
        o['part'] = 'c'; o['why'] = f'(c) regions laid over the tiling ({head}), but the run tiles are not the baseline tiles spliced at the regions: {po} predicted tiles not in the run, {ro} run tiles not predicted'; return o
    st = (_int(srow.get('sd_tiles_dropped_in_regions')), _int(srow.get('sd_tiles_trimmed_at_regions')))
    if st != (nd, nt): o['part'] = 'd'; o['why'] = f'(d) baseline tiles dropped / cut at the regions {nd} / {nt}; the status row says {st[0]} / {st[1]}'; return o
    o.update(ok=True, rule='tracts', text=f'{head}: < {100 * share_min:g} %, so the regions were laid over the finished tiling: the {len(sd)} run tiles that are not T / I are exactly the {len(base)} baseline '
             f'tiles spliced at the regions ({nd} dropped, {nt} cut at a region edge = status row; same class and strand)')
    return o


def _local(p):
    """/mnt/<drive>/... -> <drive>:/... on Windows, so that a path written by a WSL run can be read"""
    m = re.match(r'^/mnt/([a-z])/(.*)$', p)
    return f'{m.group(1).upper()}:/{m.group(2)}' if m and os.name == 'nt' else p


def options_check(options, log_text, rows):
    """OPTIONS line of the run's SWITCHES against the 'settings:' line of a folder's 03.log -> (problems, text)"""
    if not options.strip(): return ['the SWITCHES file of the run has no OPTIONS line'], 'options not comparable'
    line = next((l for l in log_text.splitlines() if l.strip().startswith('settings:')), None)
    try: S = ast.literal_eval(line.split('settings:', 1)[1].strip()) if line else None
    except (ValueError, SyntaxError): S = None
    if not isinstance(S, dict): return ["no readable 'settings:' line in 03.log"], 'options not recorded'
    tk = options.split(); val = {}; flags = set(); unknown = []; i = 0
    while i < len(tk):
        t = tk[i]
        if t in ('--pool-low', '--edge-fix'): flags.add(t)
        elif t in ('--kmer-rescue', '--sd-big-threads', '--split-multiples', '--min-array-bp') and i + 1 < len(tk): val[t] = tk[i + 1]; i += 1
        else: unknown.append(t)
        i += 1
    off = lambda v: None if v == 'off' else v
    want = [('--pool-low', 'POOL_LOW', '--pool-low' in flags, bool(S.get('POOL_LOW', False))), ('--edge-fix', 'EDGE_FIX', '--edge-fix' in flags, bool(S.get('EDGE_FIX', False)))]
    if '--kmer-rescue' in val: want.append(('--kmer-rescue', 'KMER_RESCUE', off(val['--kmer-rescue']), S.get('KMER_RESCUE')))
    if '--split-multiples' in val: want.append(('--split-multiples', 'SPLIT_MULT', off(val['--split-multiples']), S.get('SPLIT_MULT')))
    if '--sd-big-threads' in val: want.append(('--sd-big-threads', 'SD_BIG_T', max(1, _int(val['--sd-big-threads']) or 1), S.get('SD_BIG_T')))
    bad = [f'{o_} run {a_!r} / folder {k_} {b_!r}' for o_, k_, a_, b_ in want if a_ != b_] + [f'option {u} of the run is not known to this check' for u in unknown]
    note = ''
    if '--min-array-bp' in val:
        mb = _int(val['--min-array-bp']) or 0; short = [r['array_id'] for r in rows if (_int(r.get('array_length_bp')) or 0) < mb]
        if short: bad.append(f'--min-array-bp {mb}: not recorded in the folder and arrays {short[:4]} are shorter')
        note = f'; --min-array-bp {mb} is not recorded, every folder array is at least that long'
    return bad, f'options equal {len(want) - sum(1 for o_, k_, a_, b_ in want if a_ != b_)} of {len(want)} in the settings line' + note


def seed_lists(path):
    """{array_id: [(unit, stretch_seq)]} of a seed table as step 03 reads it: rows with a unit of 10-99 bp, file order, upper case"""
    out = collections.defaultdict(list)
    with open(path) as fh:
        h = next(fh).rstrip('\n').split('\t'); ia, iu = h.index('array_id'), h.index('unit'); iq = h.index('stretch_seq') if 'stretch_seq' in h else None
        for l in fh:
            f = l.rstrip('\n').split('\t'); u = f[iu].upper()
            if 10 <= len(u) <= 99: out[f[ia]].append((u, f[iq].upper() if iq is not None else ''))
    return out


def seed_equivalence(seed_run, seed_alt, run_id_at):
    """2026-12-04 (lane WL45 L13; author decision WL45.RESTART.SCOPE). A step-03 folder whose arrays were recomputed for another seed table
    (the step-03 patch stages; their module is not named here, so its settings section stays out of the gate fingerprints) records the md5 of that table, while a rerun-control folder was made with the table step 03 first read (seed_alt).
    The two md5 differ although the seed input of an array can be the same. -> f(rows of the 02 table of the folder, md5 the folder
    records) -> (same seed input, text): True only when the folder records the md5 of seed_alt AND, for EVERY array of the folder, the
    run array at the same coordinates has in seed_run exactly the seed list the folder array has in seed_alt (as step 03 reads it).
    run_id_at = {(chrom, start, end): run array id}. An array that was recomputed with another seed list is not equivalent: the folder
    is then refused as before."""
    if not seed_run or not seed_alt or not os.path.isfile(seed_run) or not os.path.isfile(seed_alt): return None
    cache = {}
    def f(rows02, rec):
        if 'v' not in cache: cache['v'] = (hashlib.md5(open(seed_alt, 'rb').read()).hexdigest(), seed_lists(seed_alt), seed_lists(seed_run))
        m_alt, va, vr = cache['v']
        if rec != m_alt: return False, f'the folder records seed md5 {rec[:8]}, which is neither the seed table of the checked step-03 folder nor the table step 03 first read ({m_alt[:8]})'
        other = []
        for p in rows02:
            x = run_id_at.get((p['chrom'], p['start_0based'], p['end']))
            if x is None or va.get(p['array_id'], []) != vr.get(x, []): other.append(p['array_id'])
        if other: return False, f'the folder was made with the seed table step 03 first read ({m_alt[:8]}) and its arrays {other[:5]} have another seed list in the seed table of the checked step-03 folder'
        return True, (f'the folder records the seed table step 03 first read (md5 {m_alt[:8]}); the checked step-03 folder stands for another table, in which the seed list of each of the '
                      f'{len(rows02)} arrays of the folder is the same (as step 03 reads it): same seed input for these arrays')
    return f


def seed_check(V, texts, rows02=None, equiv=None):
    """SEED_MD5 of the run against what the folder records -> (problems, text). equiv = seed_equivalence() or None."""
    want = V.get('SEED_MD5', ''); rec = None; how = ''
    for t in texts:
        m = re.search(r'SEED_MD5=([0-9a-f]{32}|none)', t)
        if m: rec, how = m.group(1), 'recorded'; break
        m = re.search(r'SATCHAIN_SEED_UNITS=(\S+)', t); p = _local(m.group(1)) if m else ''
        if p and os.path.isfile(p): rec, how = hashlib.md5(open(p, 'rb').read()).hexdigest(), f'computed from the seed table the folder names ({p})'; break
    if rec is None: return [], f'seed table md5 not recorded in the folder (run SEED_MD5 {want[:8] or "not recorded"}): the seed table is NOT checked'
    if not want: return ['the SWITCHES file of the run has no SEED_MD5'], 'seed md5 not comparable'
    if rec != want and equiv is not None and rows02 is not None:
        ok, txt = equiv(rows02, rec)
        if ok: return [], f'seed table md5 {rec[:8]} ({how}) is not the SEED_MD5 of the SWITCHES file ({want[:8]}): {txt}'
        return [f'SEED_MD5 run {want[:8]} / folder {rec[:8]}'], f'seed table md5 {rec[:8]} ({how}) DIFFERENT from the run: {txt}'
    return ([] if rec == want else [f'SEED_MD5 run {want[:8]} / folder {rec[:8]}']), f'seed table md5 {rec[:8]} ({how}) ' + ('= run' if rec == want else 'DIFFERENT from the run')


def cache_check(folder, texts):
    """did the folder use a cache of decomposition rows? -> (state 'no' | 'used' | 'unknown', text)"""
    env = [m.group(1) for t in texts for m in re.finditer(r'SATCHAIN_SD_CACHE=(\S+)', t)]
    p = os.path.join(folder, '03_profile.tsv')
    if not os.path.isfile(p): return ('used' if env else 'unknown'), ('SATCHAIN_SD_CACHE set in the log' if env else '03_profile.tsv missing: a cache of decomposition rows cannot be excluded')
    rows = GC.rd(p)
    if not rows or 'sd_cache_hits' not in rows[0]: return ('used' if env else 'unknown'), '03_profile.tsv without the column sd_cache_hits: a cache of decomposition rows cannot be excluded'
    hits = sum(_int(r.get('sd_cache_hits')) or 0 for r in rows); calls = sum(_int(r.get('sd_calls')) or 0 for r in rows)
    if hits or env: return 'used', f'decomposition rows came from a CACHE ({hits} cache hits in {calls} StringDecomposer calls, 03_profile.tsv' + ('; SATCHAIN_SD_CACHE set in the log' if env else '') + '): refused'
    return 'no', f'no cache of decomposition rows (0 cache hits in {calls} StringDecomposer calls, 03_profile.tsv)'


_MD5 = {}


def file_md5(p):
    """md5 of a file, read in pieces, once per call of the gate"""
    if p not in _MD5:
        h = hashlib.md5()
        with open(p, 'rb') as fh:
            for b in iter(lambda: fh.read(1 << 22), b''): h.update(b)
        _MD5[p] = h.hexdigest()
    return _MD5[p]


def fasta_check(texts, genome_fasta):
    """FASTA_MD5 recorded in the folder against the genome FASTA of the run -> (problems, text)"""
    m = next((m for t in texts for m in [re.search(r'^FASTA_MD5=([0-9a-f]{32})\s*$', t, re.M)] if m), None)
    if not m: return [], 'genome FASTA of the folder not compared (the folder records no FASTA_MD5)'
    if not genome_fasta or not os.path.isfile(genome_fasta): return ['the genome FASTA of the run is not known to the gate'], f'genome FASTA md5 {m.group(1)[:8]} recorded, NOT compared: no genome FASTA of the run'
    now = file_md5(genome_fasta)
    return ([] if now == m.group(1) else [f'FASTA_MD5 run {now[:8]} / folder {m.group(1)[:8]}']), f'genome FASTA md5 {m.group(1)[:8]} (recorded) ' + ('= genome FASTA of the run' if now == m.group(1) else f'DIFFERENT from the genome FASTA of the run ({now[:8]})')


def rerun_folder(folder, sw, genome_fasta=None, seed_equiv=None):
    """is this folder of step-03 outputs made with the configuration of the run, without a cache? -> (ok, text, refused for the cache only)"""
    need = [f for f in ('02_satellite_arrays.tsv', '03_monomer_copies.tsv', 'CODE_MD5.txt', '03.log') if not os.path.isfile(os.path.join(folder, f))]
    if need: return False, f'{folder}: missing {need}', False
    log = open(os.path.join(folder, '03.log'), encoding='utf-8', errors='replace').read()
    texts = [log] + [open(os.path.join(folder, f), encoding='utf-8', errors='replace').read() for f in sorted(os.listdir(folder)) if f.startswith('SWITCHES') and f.endswith('.txt')]
    Vall = switch_values(sw); rows02 = GC.rd(os.path.join(folder, '02_satellite_arrays.tsv'))
    ob, otxt = options_check(Vall.get('OPTIONS', ''), log, rows02); sdb, stxt = seed_check(Vall, texts, rows02, seed_equiv); cst, ctxt = cache_check(folder, texts); fb, ftxt = fasta_check(texts, genome_fasta)
    want = frozen_md5(sw.split('FROZEN:', 1)[1] if 'FROZEN:' in sw else ''); have = frozen_md5(open(os.path.join(folder, 'CODE_MD5.txt'), encoding='utf-8', errors='replace').read())
    both = sorted(set(want) & set(have)); bad = [f for f in both if want[f] != have[f]]; core = [f for f in CORE_CODE if f not in both]
    V = {k: v for k, v in switch_values(sw).items() if k.startswith('SATCHAIN_') and k != 'SATCHAIN_SEED_UNITS'}
    line = next((l for l in log.splitlines() if 'step-03 switches:' in l), '')
    L = dict(t.split('=', 1) for t in line.split('step-03 switches:', 1)[-1].split() if '=' in t)
    sb = sorted(k for k in V if k in L and L[k] != V[k]); sm = [k for k in ('SATCHAIN_TRACTS', 'SATCHAIN_SEED_ADMIT') if k not in L or k not in V]
    txt = (f'{folder}: code md5 equal for {len(both) - len(bad)} of the {len(both)} files both record' + (f' (DIFFERENT {bad})' if bad else '') + (f'; not recorded {core}' if core else '')
           + f' (run files not recorded in the folder: {sorted(set(want) - set(have)) or "none"}); switches equal {sum(1 for k in V if k in L) - len(sb)} of {len(V)}'
           + (f' (DIFFERENT {sb})' if sb else '') + (f'; not recorded {sm}' if sm else '') + f' (not recorded in the folder: {sorted(k for k in V if k not in L) or "none"})'
           + f'; {otxt}' + (f' (DIFFERENT: {"; ".join(ob)})' if ob else '') + f'; {stxt}' + (f' ({"; ".join(sdb)})' if sdb and 'DIFFERENT' not in stxt else '') + f'; {ftxt}; {ctxt}')
    other = bool(bad or core or sb or sm or not both or ob or sdb or fb or cst == 'unknown')
    return not other and cst == 'no', txt, cst == 'used' and not other


def gate_setup(sc5, G, P=lambda p: p):
    """settings.toml [g03_config_rules]: pilot_rerun = { <genome> = [folders] }, masked_min_covered_ratio = number in (0, 1]; nothing else"""
    X = sc5.settings().get('g03_config_rules', {}) or {}
    extra = sorted(set(X) - {'pilot_rerun', 'masked_min_covered_ratio'})
    if extra: raise ValueError(f'settings.toml [g03_config_rules] takes pilot_rerun and masked_min_covered_ratio only (no rule is switched on or off by configuration): {extra}')
    c = X.get('masked_min_covered_ratio', COV_MIN)
    if isinstance(c, bool) or not isinstance(c, (int, float)) or not 0 < c <= 1: raise ValueError(f'settings.toml [g03_config_rules] masked_min_covered_ratio must be a number in (0, 1]: {c!r}')
    return dict(pilot_rerun=[P(sc5._expand(p, G)) for p in (X.get('pilot_rerun') or {}).get(G, [])], masked_min_covered_ratio=float(c))


def compare_set(G, st, D, D9, mask=None, seeds=None, pilot_dir=None, cf_dir=None, fai_len=None, min_array_bp=5000, edge_bp=GC.EDGE_BP, min_rec=0.5, run_root=None, sw='', pilot_rerun=(), cov_min=COV_MIN, genome_fasta=None,
                seed_run=None, seed_alt=None):
    """g03_classes.compare_set() + the group tracts, the rules tracts / tracts_masked and the pilot items (module docstring). sw = text of
    the SWITCHES file of the run; pilot_rerun = folders of step-03 outputs made with the configuration of the run; cov_min = bound of
    part (e) of the masked rule. Added keys: info = [(item, text)] INFO lines for the gate; tract_tests = one row per tested tile difference; groups."""
    seeds = seeds or set()
    res = GC.compare_set(G, st, D, D9, mask, seeds, pilot_dir, cf_dir, fai_len, min_array_bp, edge_bp, min_rec, run_root=run_root)
    res.update(info=[], tract_tests=[], groups=GROUPS)
    if not D9: return res
    rows, diffs, sc, checks = res['rows'], res['diffs'], res['structural'], res['checks']
    V = switch_values(sw); S, scan_run, _ = status_table(os.path.join(D, '03_array_status.tsv')); _, scan_base, _ = status_table(os.path.join(D9, '03_array_status.tsv'))
    try: share_min = float(V[SHARE_KEY])
    except (KeyError, ValueError): share_min = None
    with_regions = {a for a, r in S.items() if (_int(r.get('tract_regions')) or 0) > 0}
    TR = with_regions if scan_run and not scan_base else set()
    byrun = {r['array_id_run']: r for r in rows if r['row_of'] == 'both'}
    bya = collections.defaultdict(list)
    for d in diffs: bya[d['array_id_run']].append(d)

    def tested_strict(r, cls): return r['group'] == 'strict' and cls == 'unchanged' and not r['input_fields_differ']

    def repro():
        n = 0; bad = []
        for x, y, cls in res['pairs']:
            r = byrun[x]
            if tested_strict(r, cls):
                n += 1
                if not r['identical_tiles'] or r['status_run'] != r['status_baseline']: bad.append(f"{x}={y} copies {r['copies_baseline']}->{r['copies_run']} status {r['status_baseline']}->{r['status_run']}")
        return n, bad
    n0, bad0 = repro(); m = re.match(r'strict arrays with identical input fields tested (\d+); with another tile set or status than the baseline: (\d+)', sc['g03s_reproducible'][1])
    if not m or (int(m.group(1)), int(m.group(2))) != (n0, len(bad0)):
        raise RuntimeError(f'g03_config_rules: g03s_reproducible of g03_classes ({sc["g03s_reproducible"][1][:120]}) is not what this module computes from its rows ({n0}, {len(bad0)}): the two modules disagree')

    # ---------------------------------------------------------------- 1 group tracts
    def mk(kind, r, detail):
        d = dict.fromkeys(GC.DIFF_COLS, ''); d.update(genome=G, set=st, kind=kind, group='tracts', detail=detail)
        for k in ('array_id_run', 'array_id_baseline', 'chrom', 'start_run', 'end_run', 'start_baseline', 'end_baseline'): d[k] = r[k]
        diffs.append(d); bya[d['array_id_run']].append(d); return d
    moved = []; tested_moved = set()

    def mode_of(x):
        rb = _int(S[x].get('tract_region_bp')); r = byrun[x]
        return 'unknown' if share_min is None or rb is None else 'masked' if rb >= share_min * max(1, int(r['end_run']) - int(r['start_run'])) else 'laid_over'
    for x, y, cls in res['pairs']:
        r = byrun[x]
        if x not in TR or r['group'] != 'strict': continue
        was_tested = tested_strict(r, cls); r['group'] = 'tracts'; moved.append(x)
        if was_tested:                                    # g03s_reproducible had tested it: it has no difference rows yet
            tested_moved.add(x)
            if r['status_run'] != r['status_baseline']:
                d = mk('status', r, f"status baseline {r['status_baseline']} -> run {r['status_run']}")
                d.update(rule='none', verdict='UNEXPLAINED', cause='not established', explanation='status changed with the same input row')
            if not r['identical_tiles']: mk('tiles', r, f"copies baseline {r['copies_baseline']} -> run {r['copies_run']}; confident bp {r['conf_bp_baseline']} -> {r['conf_bp_run']}")
        else:
            for d in bya[x]:
                if d['group'] == 'strict': d['group'] = 'tracts'
    if moved:
        mv = set(moved); cat, delta = res['tiles'], res['copies_delta']
        for x in moved:
            r = byrun[x]; same = bool(r['identical_tiles']); cat[('strict', same)] -= 1; cat[('tracts', same)] += 1
            dn = r['copies_run'] - r['copies_baseline']; delta['strict'] = delta.get('strict', 0) - dn; delta['tracts'] = delta.get('tracts', 0) + dn
        res['copies_delta'] = {k: delta[k] for k in list(GROUPS) + [k for k in delta if k not in GROUPS] if k in delta}
        res['arrays'] = [(t[0], 'tracts') + tuple(t[2:]) if t[0] in mv else t for t in res['arrays']]
        n1, bad1 = repro()
        sc['g03s_reproducible'] = (not bad1, f'strict arrays with identical input fields tested {n1}; with another tile set or status than the baseline: {len(bad1)} {bad1[:5]} | not in this group: {len(moved)} '
                                   'arrays with tract regions in the run, the baseline ran without the tract scan {definition} (group tracts: their differences are tested by g03s_reproducible_tracts when the regions are laid over, and are regression rows with the rule tracts / tracts_masked)')

    # ---------------------------------------------------------------- 2 rules tracts / tracts_masked (+ the tiles of the pilot arrays, same pass)
    cand = [d for d in diffs if d['kind'] == 'tiles' and d['array_id_run'] in TR and (d['verdict'] == '' or (d['verdict'] == 'UNEXPLAINED' and d['rule'] == 'none'))]
    cand_s = [d for d in diffs if d['kind'] == 'tiles' and d['group'] == 'seeded' and d['array_id_run'] not in TR and d['verdict'] == 'UNEXPLAINED' and d['rule'] == 'none']
    A = GC.rd(os.path.join(D, '02_satellite_arrays.tsv')); kk = collections.defaultdict(list)
    for r in A: kk[(r['chrom'], r['start_0based'], r['end'])].append(r['array_id'])
    ra = {r['array_id']: r for r in A}
    folders = []                                          # (folder, ok, text, rows of its 02 table, refused for the cache only)
    equiv = seed_equivalence(seed_run, seed_alt, {k: v[0] for k, v in kk.items()}) if seed_run and seed_alt and st == 'sat' else None      # 2026-12-04 (WL45 L13): D is a patched step-03 folder
    for f in (pilot_rerun if st == 'sat' else ()):
        ok, txt, cache = rerun_folder(f, sw, genome_fasta, equiv) if os.path.isdir(f) else (False, f'{f}: folder missing', False)
        folders.append((f, ok, txt, GC.rd(os.path.join(f, '02_satellite_arrays.tsv')) if ok or cache else [], cache))
    pil = {(kk.get((p['chrom'], p['start_0based'], p['end'])) or [None])[0] for f, ok, txt, rr, ch in folders if ok for p in rr} - {None}
    in_cand = {d['array_id_run'] for d in cand}           # N1: laid-over former strict arrays WITHOUT a tile difference are tested too
    quiet = sorted(x for x in tested_moved if x not in in_cand and mode_of(x) == 'laid_over')
    T = load_tiles(os.path.join(D, '03_monomer_copies.tsv'), {d['array_id_run'] for d in cand + cand_s} | pil | set(quiet))
    T9 = load_tiles(os.path.join(D9, '03_monomer_copies.tsv'), {d['array_id_baseline'] for d in cand} | {byrun[x]['array_id_baseline'] for x in quiet})
    sig, _ = GC.red_sig(os.path.join(D, '03_unit_reduction.tsv')); sig9, _ = GC.red_sig(os.path.join(D9, '03_unit_reduction.tsv'))
    touched = set(moved); sfail = {}                      # sfail: laid-over former strict arrays that fail the exact test -> g03s_reproducible_tracts

    def seeded_reduction(d, x, y):
        """author decision WL45.G03 SEEDED_REDUCTION (4 Dec 2026): the reduction rule of g03_classes (applied unit reductions differ from the
        baseline) also for an array of the group seeded in which NO seed was admitted: no seed class (D..) in its run tiles and no accepted
        seed in its status row. -> explanation text or ''"""
        ap, ap9 = GC.applied(sig.get(x, ())), GC.applied(sig9.get(y, ())); acc = (S.get(x, {}).get('seeds_accepted') or 'NA').strip()
        if d['group'] != 'seeded' or ap == ap9 or acc not in ('NA', 'none') or any(t[4].startswith('D') for t in T.get(x, ())): return ''
        return (f'seed units for this array in the seed table, but no seed was admitted (no seed class D.. in the run tiles; seeds_accepted={acc} in the status row), so the array is read as an array '
                f'without seeds: its applied unit reductions differ from the baseline ({sorted(ap9)} -> {sorted(ap)}; an applied reduction replaces a class by its sub-unit classes)')

    def by_reduction(d, txt, masked=False):
        d.update(rule='reduction', verdict='EXPLAINED', explanation=txt, cause='{definition} / {execution version}: tract regions masked before the decomposition AND unit-reduction rules of step 03; the gate cannot '
                 'separate the two, accepted by the author decision WL45.G03.SEEDED_REDUCTION (4 Dec 2026)' if masked else '{execution version}: unit-reduction rules of step 03',
                 evidence=f"03_unit_reduction.tsv of run and baseline; tile classes and status row (seeds_accepted) of {d['array_id_run']} in the run")
    for d in cand_s:
        txt = seeded_reduction(d, d['array_id_run'], d['array_id_baseline'])
        if txt: by_reduction(d, txt); touched.add(d['array_id_run'])
    for d in cand:
        x, y = d['array_id_run'], d['array_id_baseline']; r = byrun[x]; ap, ap9 = GC.applied(sig.get(x, ())), GC.applied(sig9.get(y, ()))
        t = tract_test(T.get(x, []), T9.get(y, []), S[x], int(r['end_run']) - int(r['start_run']), share_min,
                       red_differ=f'applied reductions baseline {sorted(ap9)} -> run {sorted(ap)}' if ap != ap9 else '', cov_min=cov_min); touched.add(x)
        d['detail'] += f"; tract regions {t['regions']} ({t['tract_region_bp']} bp of {t['array_bp']}), T tiles {t['tract_tiles']}, I tiles {t['interruption_tiles']}"
        if t['ok']:
            d.update(rule=t['rule'], verdict='EXPLAINED', cause=CAUSE, explanation=t['text'],
                     evidence=f'03_array_status.tsv (tract columns) and T / I tiles of {x} in the run; tiles of {y} in the baseline; {SHARE_KEY}={V.get(SHARE_KEY)} in SWITCHES of the run')
        elif x in tested_moved and t['mode'] == 'laid_over':      # author decision WL45.G03 LAIDOVER_STRUCTURAL: a structural FAIL, not a review row
            sfail[x] = f"{x}={y} part ({t['part']}) copies {r['copies_baseline']}->{r['copies_run']}"; d['verdict'] = 'FAIL'; diffs.remove(d); bya[x].remove(d)
        else:
            txt = seeded_reduction(d, x, y) if t['part'] in ('c', 'r') else ''      # (c): laid over, (a) (b) hold; (r): masked, (a) (b) (e) hold
            if txt:
                by_reduction(d, txt + ' | tract regions in this array; the tract rule alone does not explain it: ' + t['why'] + (' | the author decision WL45.G03.SEEDED_REDUCTION (4 Dec 2026) accepts the reduction rule '
                             'for this masked array although the cause cannot be separated' if t['part'] == 'r' else ''), masked=t['part'] == 'r'); t = dict(t, rule='reduction')
            else: d.update(rule='none', verdict='UNEXPLAINED', cause='not established', explanation=(d['explanation'] + ' | ' if d['explanation'] else '') + 'the tract test does not hold: ' + t['why'])
        res['tract_tests'].append(dict(t, array_id=x, array_id_baseline=y, group=d['group'], kind=d['kind'], verdict=d['verdict'], why=t['why'] or t['text']))
    through = {t['array_id'] for t in res['tract_tests'] if t['array_id'] in tested_moved and t['mode'] == 'laid_over'}
    for x in quiet:
        r = byrun[x]; y = r['array_id_baseline']; t = tract_test(T.get(x, []), T9.get(y, []), S[x], int(r['end_run']) - int(r['start_run']), share_min, cov_min=cov_min); through.add(x); touched.add(x)
        if not t['ok']: sfail[x] = f"{x}={y} part ({t['part']}) copies {r['copies_baseline']}->{r['copies_run']} (tile set equal to the baseline)"
        res['tract_tests'].append(dict(t, array_id=x, array_id_baseline=y, group='tracts', kind='no tile difference', verdict='PASS' if t['ok'] else 'FAIL', why=t['why'] or t['text']))
    for x in tested_moved:                                # a status change of a laid-over former strict array is the same structural fault
        r = byrun[x]
        if mode_of(x) == 'laid_over' and r['status_run'] != r['status_baseline']:
            sfail[x] = sfail.get(x, f"{x}={r['array_id_baseline']}") + f" status {r['status_baseline']}->{r['status_run']}"
            for d in [d for d in bya[x] if d['kind'] == 'status' and d['group'] == 'tracts']: diffs.remove(d); bya[x].remove(d)
    if TR:
        lo = sorted(x for x in tested_moved if mode_of(x) == 'laid_over'); nm = sum(1 for x in tested_moved if mode_of(x) == 'masked'); nu = len(tested_moved) - len(lo) - nm
        item = (not sfail and through >= set(lo), f'former strict arrays with tract regions LAID OVER the finished tiling (region bp < {SHARE_KEY} x array length; identical input fields) {len(lo)}, put through the test (a)-(d) {len(through & set(lo))}; run tiles not exactly the baseline '
                f'tiles spliced at the regions of the run (parts a-d), or another status: {len(sfail)} {[sfail[x] for x in sorted(sfail)][:5]} | LIMIT: {nm} former strict arrays whose regions were MASKED before the '
                'decomposition have no reproduction test; they stay regression rows (rule tracts_masked or UNEXPLAINED)' + (f' | {nu} arrays with an undetermined mode ({SHARE_KEY} not recorded): regression rows' if nu else ''))
        new = collections.OrderedDict()
        for k, v in sc.items():
            new[k] = v
            if k == 'g03s_reproducible': new['g03s_reproducible_tracts'] = item
        sc.clear(); sc.update(new)
    if touched:
        rank = {'UNEXPLAINED': 2, 'EXPLAINED': 1}
        for x in touched:
            r = byrun[x]; ds = [d for d in bya[x] if d['array_id_baseline'] == r['array_id_baseline']]
            if x in sfail: r.update(n_differences=len(ds), rules='g03s_reproducible_tracts', verdict='STRUCTURAL_FAIL'); continue
            r['n_differences'] = len(ds); r['rules'] = ' | '.join(sorted({d['rule'] for d in ds})); r['verdict'] = max((d['verdict'] for d in ds), key=lambda v: rank[v]) if ds else 'NO_DIFFERENCE'
        unexp = lambda kinds: [d for d in diffs if d['verdict'] == 'UNEXPLAINED' and d['kind'].split(':')[0] in kinds]
        checks['g03_status_vs_prev'] = (not unexp(('status', 'status_unmatched')), f"status differences (matched arrays and run arrays without a one-to-one baseline array) {sum(1 for d in diffs if d['kind'] in ('status', 'status_unmatched'))}; UNEXPLAINED {len(unexp(('status', 'status_unmatched')))}")
        checks['g03_confinement'] = (not unexp(('tiles',)), f"tile differences of matched arrays outside g03s_reproducible {sum(1 for d in diffs if d['kind'] == 'tiles')}; UNEXPLAINED {len(unexp(('tiles',)))}")
    tt = collections.Counter((t['group'], t['mode'] or 'not_determined', t['verdict']) for t in res['tract_tests'])
    res['info'].append(('g03_definitions', f'tract scan: run {"ON" if scan_run else "OFF"} (tract columns of 03_array_status.tsv; SWITCHES SATCHAIN_TRACTS={V.get("SATCHAIN_TRACTS", "not recorded")}), baseline {"ON" if scan_base else "OFF"}'
                        + (f' {{definition}}; {SHARE_KEY}={V.get(SHARE_KEY, "not recorded")}; arrays with tract regions {len(with_regions)}, of them matched one-to-one {sum(1 for x in TR if x in byrun)}, '
                           f'out of the strict group {len(moved)}; tile differences tested by the tract rules {len(cand)}: ' + (', '.join(f'{g_} {m_} {v_} {n_}' for (g_, m_, v_), n_ in sorted(tt.items())) or 'none') if TR else
                           '; same definition in both runs or no tract regions: no array leaves the strict group, the tract rules are not used')
                        + f' | seed admission of the run: SATCHAIN_SEED_ADMIT={V.get("SATCHAIN_SEED_ADMIT", "not recorded")}'))

    # ---------------------------------------------------------------- 3 pilot
    if st == 'sat' and (res['pilot'] or folders):
        rerun = {}; lines = []; base_ = lambda f: os.path.basename(f.rstrip('/\\'))
        for f, ok, txt, rr, ch in folders:
            if not ok: continue
            Tp = load_tiles(os.path.join(f, '03_monomer_copies.tsv'), {p['array_id'] for p in rr}); sigp, _ = GC.red_sig(os.path.join(f, '03_unit_reduction.tsv'))
            for p in rr:
                x = (kk.get((p['chrom'], p['start_0based'], p['end'])) or [None])[0]
                why = 'no run array at these coordinates' if x is None else '; '.join(w for w, bad in (
                    ('input fields differ', any(p.get(k) != ra[x].get(k) for k in GC.INPUT_FIELDS)), ('tiles differ', collections.Counter(T.get(x, [])) != collections.Counter(Tp.get(p['array_id'], []))),
                    ('reduction rows differ', sig.get(x) != sigp.get(p['array_id']))) if bad)
                rerun[(p['chrom'], int(p['start_0based']), int(p['end']))] = (not why, base_(f), p['array_id'])
                lines.append(f"{p['array_id']} = {x or 'none'} " + ('reproduces' if not why else f'DIFFERENT ({why})') + (f' ({len(Tp.get(p["array_id"], []))} tiles)' if not why else ''))
        fails = [f'folder {base_(f)} is not usable' for f, ok, txt, rr, ch in folders if not ok and not ch]
        for f, ok, txt, rr, ch in folders:                # refused for the cache: a FAIL unless every array of it is in a folder that qualifies
            lone = [p['array_id'] for p in rr if (p['chrom'], int(p['start_0based']), int(p['end'])) not in rerun] if ch else []
            if lone: fails.append(f'folder {base_(f)} used a cache of decomposition rows and its arrays {lone} are in no other listed folder that qualifies')
        fails += [f'{v[1]}/{v[2]} DIFFERENT' for v in rerun.values() if not v[0]]
        comp, notc, lost = [], [], []
        if res['pilot']:
            _, scan_p, seedcol_p = status_table(os.path.join(pilot_dir, '03_array_status.tsv')) if pilot_dir else ({}, False, False)
            admit = V.get('SATCHAIN_SEED_ADMIT', '')
            for pid, x, c, s, e, ok in res['pilot']:
                why = [w for w, yes in (('tract regions in the run, frozen pilot made without the tract scan', bool(x) and x in with_regions and scan_run and not scan_p),
                                        ('seed units under SATCHAIN_SEED_ADMIT=tested, frozen pilot made without tested seed admission', bool(x) and x in seeds and admit == 'tested' and not seedcol_p)) if yes]
                if not why: comp.append((pid, x, ok)); continue
                rr_ = rerun.get((c, s, e))
                if not rr_: lost.append(f'{pid} = {x}')
                notc.append(f'{pid} = {x} ({"; ".join(why)}; tiles + reduction rows ' + ('equal to' if ok else 'differ from') + ' the frozen pilot; rerun control: '
                            + (f'{"reproduces" if rr_[0] else "DIFFERENT"} {rr_[1]}/{rr_[2]}' if rr_ else 'NONE in a folder that qualifies: FAIL of g03_pilot_rerun') + ')')
            txt = ('frozen pilot arrays comparable under the definitions of the run (baseline id = run id, matched by coordinates; tiles + reduction rows): '
                   + (', '.join(f'{a_} = {x_ or "none"}' + (' reproduces' if ok_ else ' DIFFERENT') for a_, x_, ok_ in comp) or 'none')
                   + (' | NOT COMPARABLE {definition} with the frozen pilot, not part of this verdict: ' + ', '.join(notc) if notc else ''))
            if comp: sc['g03_pilot_frozen2'] = (all(t[2] for t in comp), txt)
            else:
                sc.pop('g03_pilot_frozen2', None); res['info'].append(('g03_pilot_frozen2', txt))
        if lost: fails.append(f'frozen pilot arrays NOT COMPARABLE {{definition}} without a rerun control in a folder that qualifies: {", ".join(lost)} (they have no pilot verdict)')
        if folders and not lines and not fails: fails.append('no array compared')
        if folders or lost:
            nq = sum(1 for f, ok, txt, rr, ch in folders if ok)
            sc['g03_pilot_rerun'] = (not fails, f'rerun control ({RERUN_IS}): step-03 outputs made with the configuration of the run, {nq} of {len(folders)} listed folders qualify; arrays matched by coordinates, tiles + reduction rows: '
                                     + (', '.join(lines) or 'no array compared') + (' | FAILED: ' + '; '.join(fails) if fails else '')
                                     + (' | ' + ' | '.join(txt for f, ok, txt, rr, ch in folders) if folders else ' | no folder is listed in settings.toml [g03_config_rules] pilot_rerun for this genome'))
    review =[d for d in diffs if d['verdict'] == 'UNEXPLAINED']
    res.update(state='FAIL' if not all(v[0] for v in sc.values()) else 'REVIEW_REQUIRED' if review else 'PASS_WITH_WARNINGS' if diffs else 'PASS', review=review, digest=GC.review_digest(review))
    return res
