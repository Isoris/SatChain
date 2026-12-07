#!/usr/bin/env python3
"""s03_patch.py (SatChain v5.0, 2026-12-04, lane WL45 L13; author decision WL45.RESTART.SCOPE of 4 Dec 2026): step 03 recomputed ONLY for
the arrays whose detector seed list was not the one a fresh build gives, and spliced with the untouched rows of every other array.

WHY. Stage seeds_rekey gave each seed stretch of an older table to the SMALLEST array that contains it; the builder (stage seeds_build,
code/seed_build.py) gives it to EVERY containing array {execution version}. In a run that used the re-keyed table, the arrays whose
ordered seed list differs between the two tables were decomposed with another seed list than the rule gives. Step 03 has no state across
arrays (lane WL45 L10: 22 arrays x 11 tables recomputed alone = the rows of the full run), so only those arrays are recomputed.

Three commands (stages s03_patch_plan > s03_patch_run (WSL, code/wsl_03_patch_v50.sh) > s03_patch; gate g03patch = code/g03patch.py):
  plan     (a) the fresh seed table of the genome, built by seed_build.py from the detector scan and the two 02 tables of the RUN, written to
               <work>/seeds_fresh.tsv (a new file: the table step 03 read is never touched);
           (b) the AFFECTED arrays: every array whose seed list AS STEP 03 READS IT (rows with a unit of 10-99 bp, file order, unit and
               stretch sequence in upper case) differs between the table step 03 used and the fresh table. Arrays are joined through
               their coordinates (set, chrom, start, end of the 02 tables), and every seed row must lie inside the array it names in
               BOTH tables, so an identifier that points elsewhere stops the stage;
           (c) the subset 02 tables: affected arrays; a deterministic stratified sample of UNAFFECTED arrays (control, rule in
               select_control); two or three affected arrays that are computed twice (repeat, rule in select_repeat).
  splice   <dest>/<set>/ = the pristine rows of every unaffected array + the recomputed rows of every affected array, for every step-03
           table; the 02 table and every header are the pristine bytes; 03_array_status.tsv keeps the full 02 universe; SWITCHES_v50.txt
           carries the fresh seed table and its md5; MANIFEST_step03.md5 is made again. PATCH_PROVENANCE.tsv and MANIFEST_patch.md5 in
           <dest>. The pristine folder is opened for reading only; the destination must lie below <run>/s03_patched/ and must not be,
           lie inside or contain the pristine folder (dest_refusal; checked before anything is removed or written).
           CHECKS, each a hard stop (exit 1, the destination is not written): see CHECKS below.
  The step-03 tables hold no row that summarises across arrays (every row of every table carries the id of one array; a row whose id is
  not in the 02 table stops the splice), so the only cross-array product is the md5 manifest, which is regenerated.

Settings: config/settings.toml [s03_patch] (every key required, no other key accepted; params_from). The patch is ON for a run root listed
in run_roots: the driver then gives {s03dir} = <run>/s03_patched to every stage after step 03 (else <run>/s03_pristine).

usage:  s03_patch.py plan   --genome G --pristine DIR --seeds-used TSV --detector TSV.gz --arrays SAT NEW --fasta FA --dest WORK
        s03_patch.py splice --genome G --pristine DIR --seeds-used TSV --work WORK --dest DIR --release v5.0 [--logs DIR]
Python API (tests): seed_view, affected_arrays, select_control, select_repeat, splice_table, array_digests, params_from."""
import argparse, collections, csv, hashlib, json, math, os, shutil, sys, time

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
csv.field_size_limit(1 << 30)
SECTION = 's03_patch'
SETS = (('sat', 'existing'), ('new', 'new'))                 # (set name of the launcher and of RUN_ID, folder name)
T02 = '02_satellite_arrays.tsv'
TABLES = ['03_monomer_copies.tsv', '03_array_consensus.tsv', '03_array_status.tsv', '03_decomposition_iterations.tsv', '03_rebuild_ledger.tsv', '03k_candidates.tsv',
          '03k_library.tsv', '03_unit_reduction.tsv', '03_subunit_slots.tsv', '03_architecture.tsv', '03_profile.tsv']
PROFILE_KEEP = ['array_id', 'array_bp', 'operation', 'sd_calls', 'sd_cache_hits']      # 03_profile.tsv: the columns that are not clock times (lane L10)
LABELS = ('affected', 'control', 'repeat')
DONE = 'PATCH_RUN_DONE.txt'
KEYS = {'run_roots': list, 'control_arrays_per_genome': int, 'control_share_main_set': float, 'control_wall_max_s': float, 'control_large_wall_max_s': float,
        'repeat_arrays_per_genome': int, 'repeat_wall_max_s': float}
CHECKS = collections.OrderedDict([
    ('seed_md5_used', 'the seed table named as used has the SEED_MD5 that the pristine SWITCHES file records, for both sets'),
    ('frozen_code', 'the step-03 files in code/ have the md5 of the FROZEN block of the pristine SWITCHES file'),
    ('switches_recomputed', 'the SWITCHES file of every recomputation equals the pristine one line for line, except the seed table and its md5 (same release, configuration, fingerprint, switches, OPTIONS, frozen code)'),
    ('seed_lists_unaffected', 'the seed list of every array that is NOT recomputed is the same in the used and in the fresh seed table (recomputed here from both tables)'),
    ('recomputed_complete', 'every affected array has a status row in the recomputation, none FAILED / NOT_PROCESSED, and its 02 row is the pristine 02 row; every table of the pristine folder is in the recomputation of a set with affected arrays'),
    ('headers', 'every table of the recomputation has the pristine header; the patched tables carry the pristine header bytes'),
    ('ids_in_02', 'every row of every patched table carries an array id of the 02 table (no row summarises across arrays)'),
    ('status_universe', 'every array of the 02 table has exactly one row in the patched 03_array_status.tsv, and no other row exists'),
    ('unique_ids', 'unique identifiers: monomer_id within the copies table (each carries its array id), (array, class) in the consensus table'),
    ('unaffected_identical', 'per array and table: the rows of every unaffected array are byte-identical to the pristine rows after sorting'),
    ('affected_from_recomputation', 'per array and table: the rows of every affected array are the rows of the recomputation after sorting'),
    ('row_accounting', 'per table: rows patched = rows pristine - rows removed + rows recomputed (counted again from the written file)'),
    ('run_id', 'one RUN_ID in the patched status table, <release>_<set>_<genome>, the same as in the pristine table'),
    ('table_02', 'the patched 02 table is the pristine 02 table, byte for byte'),
])


# ------------------------------------------------------------------------------------------------------------------ settings
def params_from(section):
    """the [s03_patch] table -> checked dict. Every key must be there and no other key may be; nan / inf / out-of-range values are refused."""
    if not isinstance(section, dict): raise KeyError(f'config/settings.toml has no [{SECTION}] section')
    miss = [k for k in KEYS if k not in section]; extra = [k for k in section if k not in KEYS]
    if miss: raise KeyError(f'[{SECTION}] lacks: {", ".join(miss)}')
    if extra: raise KeyError(f'[{SECTION}] has unknown key(s): {", ".join(extra)}')
    p = {}
    rr = section['run_roots']
    if not isinstance(rr, list) or any(not isinstance(x, str) or not x.strip() for x in rr): raise ValueError(f'[{SECTION}] run_roots = {rr!r}: a list of run-root paths is needed ([] = the patch is on for no run)')
    p['run_roots'] = [x.replace('\\', '/') for x in rr]
    for k, typ in KEYS.items():
        if k == 'run_roots': continue
        v = section[k]
        if isinstance(v, bool) or not isinstance(v, (int, float)): raise ValueError(f'[{SECTION}] {k} = {v!r}: a number is needed')
        if not math.isfinite(v): raise ValueError(f'[{SECTION}] {k} = {v!r}: nan and inf are refused')
        if typ is int and int(v) != v: raise ValueError(f'[{SECTION}] {k} = {v!r}: a whole number is needed')
        p[k] = typ(v)
    bad = []
    if not 20 <= p['control_arrays_per_genome'] <= 30: bad.append('control_arrays_per_genome must be 20-30 (author decision WL45.RESTART.SCOPE)')
    if not 2 <= p['repeat_arrays_per_genome'] <= 3: bad.append('repeat_arrays_per_genome must be 2 or 3')
    if not 0 < p['control_share_main_set'] < 1: bad.append('control_share_main_set must be > 0 and < 1')
    for k in ('control_wall_max_s', 'control_large_wall_max_s', 'repeat_wall_max_s'):
        if not p[k] > 0: bad.append(f'{k} must be > 0')
    if bad: raise ValueError(f'[{SECTION}]: ' + '; '.join(bad))
    return p


def load_params():
    sys.path.insert(0, HERE); import sc5
    return params_from(sc5.settings().get(SECTION))


# ------------------------------------------------------------------------------------------------------------------ small readers
def md5(p):
    h = hashlib.md5()
    with open(p, 'rb') as fh:
        for b in iter(lambda: fh.read(1 << 22), b''): h.update(b)
    return h.hexdigest()


def rd(p):
    with open(p, newline='', encoding='utf-8') as fh: return list(csv.DictReader(fh, delimiter='\t'))


def num(x):
    try: return float(x)
    except (TypeError, ValueError): return 0.0


def read_02(p):
    """[(array_id, chrom, start, end)] in file order + {array_id: raw line bytes} + header bytes"""
    rows = []; raw = {}
    with open(p, 'rb') as fh:
        head = fh.readline(); h = head.decode('utf-8').rstrip('\r\n').split('\t'); ia, ic, i0, i1 = (h.index(c) for c in ('array_id', 'chrom', 'start_0based', 'end'))
        for l in fh:
            f = l.decode('utf-8').rstrip('\r\n').split('\t')
            if f[ia] in raw: raise ValueError(f'{p}: array id {f[ia]} twice')
            rows.append((f[ia], f[ic], int(f[i0]), int(f[i1]))); raw[f[ia]] = l
    return rows, raw, head


def seed_view(path):
    """the seed table AS STEP 03 READS IT (03_monomer_copies.detector_seeds): {array_id: [(unit, stretch_seq)]}, rows with a unit of 10-99 bp,
    file order, upper case. Also {array_id: [(chrom, stretch_start, stretch_end)]} of the same rows when the table has those columns."""
    view = collections.defaultdict(list); where = collections.defaultdict(list)
    with open(path) as fh:
        h = next(fh).rstrip('\n').split('\t'); ia, iu = h.index('array_id'), h.index('unit'); iq = h.index('stretch_seq') if 'stretch_seq' in h else None
        ipos = [h.index(c) for c in ('chrom', 'stretch_start', 'stretch_end')] if all(c in h for c in ('chrom', 'stretch_start', 'stretch_end')) else None
        for l in fh:
            f = l.rstrip('\n').split('\t'); u = f[iu].upper()
            if not 10 <= len(u) <= 99: continue
            view[f[ia]].append((u, f[iq].upper() if iq is not None else ''))
            if ipos: where[f[ia]].append((f[ipos[0]], int(f[ipos[1]]), int(f[ipos[2]])))
    return view, where


def affected_arrays(view_used, where_used, view_fresh, where_fresh, arrays):
    """arrays = {set folder name: [(array_id, chrom, start, end)]} -> ([dict per affected array], problems).
    An array is affected when its ordered seed list differs. Joined through the coordinates of the 02 tables: a seed row whose array id is in
    no 02 table, an array id in both 02 tables, or a seed stretch outside the coordinates of the array it names, is a problem (the stage stops)."""
    coord = {}; prob = []
    for st, rows in arrays.items():
        for aid, c, s, e in rows:
            if aid in coord: prob.append(f'array id {aid} is in both 02 tables')
            coord[aid] = (st, c, s, e)
    for lab, view, where in (('used', view_used, where_used), ('fresh', view_fresh, where_fresh)):
        for aid in view:
            if aid not in coord: prob.append(f'{lab} seed table: array id {aid} is in no 02 table of the run'); continue
            st, c, s, e = coord[aid]
            for wc, ws, we in where.get(aid, ()):
                if wc != c or ws < s or we > e: prob.append(f'{lab} seed table: stretch {wc}:{ws}-{we} is not inside array {aid} ({c}:{s}-{e})'); break
    out = []
    for st, rows in arrays.items():
        for aid, c, s, e in rows:
            a, b = view_used.get(aid, []), view_fresh.get(aid, [])
            if a == b: continue
            ca, cb = collections.Counter(a), collections.Counter(b); common = sum((ca & cb).values())
            why = []
            if len(b) - common: why.append(f'{len(b) - common} seed row(s) only in the fresh table')
            if len(a) - common: why.append(f'{len(a) - common} seed row(s) only in the used table' + (' (a row twice in the used table)' if any(v > 1 for v in ca.values()) else ''))
            if not why: why.append('same rows in another order')
            out.append(dict(set=st, array_id=aid, chrom=c, start_0based=s, end=e, n_seeds_used=len(a), n_seeds_fresh=len(b), n_seeds_common=common, reason='; '.join(why)))
    return out, prob


# ------------------------------------------------------------------------------------------------------------------ selection rules
STRATA = (('seed_accepted', lambda r: str(r.get('seeds_accepted', 'NA')).strip() not in ('none', 'NA', '', '0')),
          ('seed_tested_none_accepted', lambda r: num(r.get('seeds_tested')) > 0),
          ('tract_regions', lambda r: num(r.get('tract_regions')) > 0),
          ('reduction_applied', lambda r: r.get('reduction') == 'applied'),
          ('pool_classes', lambda r: num(r.get('pool_classes')) > 0),
          ('kmer_accepted', lambda r: str(r.get('kmer_accepted', 'none')).strip() not in ('none', 'NA', '', '0')),      # 2026-12-05 (verifier L14, F6): the column holds class names (K01, 'K01,K02') or none; the numeric test of 4 Dec never matched
          ('plain', lambda r: True))


def stratum_of(r):
    """the FIRST stratum of STRATA the status row matches (so the strata do not overlap)"""
    return next(name for name, f in STRATA if f(r))


def select_control(status, wall, affected, n_total, share_main, wall_max, large_max):
    """the control sample of UNAFFECTED arrays: {set folder: [(array_id, rule)]}. No random draw; the same tables give the same sample.
    Eligible: status DECOMPOSED, a wall time in the pristine 03_profile.tsv (sum over its rows), not affected.
    Quota: round(n_total x share_main) arrays of the main set (existing), the rest of the new set; a set with fewer eligible arrays gives
    what it has and the other set does not make up for it.
    Main set, first pick 'large': the eligible array with the largest wall time <= large_max (ties: array id).
    Then per set: the eligible arrays with wall <= wall_max are put in the strata of STRATA (first match). The quota is dealt one array per
    stratum per round, strata in the order of STRATA, until the quota is reached or the strata are empty. A stratum that gets k arrays
    gives those at k evenly spaced ranks of its arrays sorted by wall time descending, then id (rank i x (m - 1) // (k - 1); k = 1: the
    slowest): the sample spans slow and fast arrays of every stratum."""
    out = {}
    n_main = int(round(n_total * share_main)); quota = {'existing': n_main, 'new': n_total - n_main}
    for st in ('existing', 'new'):
        el = [a for a, r in status.get(st, {}).items() if r.get('status') == 'DECOMPOSED' and a in wall.get(st, {}) and a not in affected]
        key = lambda a, st=st: (-wall[st][a], a)
        picked = []
        if st == 'existing' and quota[st] > 0:
            big = sorted([a for a in el if wall[st][a] <= large_max], key=key)
            if big: picked.append((big[0], 'large'))
        strata = collections.OrderedDict((name, []) for name, _ in STRATA)
        for a in sorted([a for a in el if wall[st][a] <= wall_max and a not in {p[0] for p in picked}], key=key): strata[stratum_of(status[st][a])].append(a)
        k = {name: 0 for name in strata}; left = quota[st] - len(picked)
        while left > 0 and any(k[n_] < len(v) for n_, v in strata.items()):
            for n_, v in strata.items():
                if left > 0 and k[n_] < len(v): k[n_] += 1; left -= 1
        for n_, v in strata.items():
            m = len(v)
            idx = [0] if k[n_] == 1 else [i * (m - 1) // (k[n_] - 1) for i in range(k[n_])]
            for i in (idx if k[n_] else []): picked.append((v[i], n_))
        out[st] = picked
    return out


def select_repeat(status, wall, affected, n_total, wall_max):
    """the affected arrays that are computed twice: {set folder: [array_id]}. Eligible: affected, status DECOMPOSED in the pristine table, wall
    time <= wall_max. Order: arrays with an accepted seed in the pristine run first, then the larger wall time, then the id. The best array of
    the main set, the best of the new set, then the next best of both sets together, until n_total."""
    el = []
    for st in ('existing', 'new'):
        for a in affected.get(st, ()):
            r = status.get(st, {}).get(a)
            if r and r.get('status') == 'DECOMPOSED' and a in wall.get(st, {}) and wall[st][a] <= wall_max:
                el.append((0 if STRATA[0][1](r) else 1, -wall[st][a], a, st))
    el.sort(); out = {'existing': [], 'new': []}; took = []
    for st in ('existing', 'new'):
        c = [x for x in el if x[3] == st]
        if c and len(took) < n_total: took.append(c[0])
    for x in el:
        if len(took) >= n_total: break
        if x not in took: took.append(x)
    for x in sorted(took): out[x[3]].append(x[2])
    return out


# ------------------------------------------------------------------------------------------------------------------ plan
def write_subset(raw, head, ids, path):
    """rows of the pristine 02 table for ids, pristine order and bytes"""
    os.makedirs(os.path.dirname(path), exist_ok=True); ids = set(ids); n = 0
    with open(path, 'wb') as fo:
        fo.write(head)
        for aid, line in raw.items():
            if aid in ids: fo.write(line); n += 1
    return n


def profile_wall(p):
    w = collections.defaultdict(float)
    if os.path.isfile(p):
        for r in rd(p): w[r['array_id']] += num(r['wall_s'])
    return dict(w)


def switches_values(text):
    return {l.split('=', 1)[0]: l.split('=', 1)[1] for l in text.splitlines() if '=' in l and not l.startswith(' ')}


def cmd_plan(a):
    sys.path.insert(0, HERE); import seed_build as SB, sc5
    G = a.genome; P = params_from(sc5.settings().get(SECTION)); SP = SB.params_from(sc5.settings().get(SB.SECTION)); W = a.dest
    np_ = lambda p: os.path.normcase(os.path.abspath(p))
    if np_(W) == np_(a.pristine) or np_(W).startswith(np_(a.pristine) + os.sep): sys.exit('!! s03_patch plan: the work folder is the pristine folder or inside it: refused (nothing written)')
    os.makedirs(W, exist_ok=True)
    fresh = os.path.join(W, 'seeds_fresh.tsv')
    for p in [a.seeds_used, a.detector, a.fasta] + list(a.arrays):
        if not os.path.isfile(p): sys.exit(f'!! s03_patch plan: input {p} is absent (nothing written)')
    if os.path.normcase(os.path.abspath(fresh)) == os.path.normcase(os.path.abspath(a.seeds_used)): sys.exit('!! s03_patch plan: the fresh table would overwrite the used table: refused')
    rows, n = SB.build(a.detector, a.arrays, SP); k = SB.write_v2(rows, a.fasta, fresh, SP)
    arrays = {}; raw = {}; head = {}; status = {}; wall = {}; sw = {}; problems = []
    for (sname, st), src in zip(SETS, a.arrays):
        pd = os.path.join(a.pristine, st); arrays[st], raw[st], head[st] = read_02(os.path.join(pd, T02))
        if md5(os.path.join(pd, T02)) != md5(src): problems.append(f'{st}: the 02 table of the run ({src}) is not the 02 table step 03 read ({pd}/{T02})')
        status[st] = {r['array_id']: r for r in rd(os.path.join(pd, '03_array_status.tsv'))}; wall[st] = profile_wall(os.path.join(pd, '03_profile.tsv'))
        sw[st] = switches_values(open(os.path.join(pd, 'SWITCHES_v50.txt'), encoding='utf-8').read())
    used_md5 = md5(a.seeds_used); fresh_md5 = md5(fresh)
    for st in sw:
        if sw[st].get('SEED_MD5') != used_md5: problems.append(f'{st}: the pristine SWITCHES file records SEED_MD5={sw[st].get("SEED_MD5")}, the table given as used ({a.seeds_used}) has {used_md5}')
    vu, wu = seed_view(a.seeds_used); vf, wf = seed_view(fresh)
    aff, pr2 = affected_arrays(vu, wu, vf, wf, arrays); problems += pr2
    if problems:
        print('!! s03_patch plan STOPPED:\n   ' + '\n   '.join(problems[:20])); sys.exit(1)
    affset = {r['array_id'] for r in aff}; aff_by = {st: [r['array_id'] for r in aff if r['set'] == st] for _, st in SETS}
    ctrl = select_control(status, wall, affset, P['control_arrays_per_genome'], P['control_share_main_set'], P['control_wall_max_s'], P['control_large_wall_max_s'])
    rep = select_repeat(status, wall, aff_by, P['repeat_arrays_per_genome'], P['repeat_wall_max_s'])
    cols = ['genome', 'set', 'array_id', 'chrom', 'start_0based', 'end', 'n_seeds_used', 'n_seeds_fresh', 'n_seeds_common', 'reason', 'status_pristine', 'seeds_tested_pristine', 'seeds_accepted_pristine', 'wall_s_pristine', 'computed_twice']
    with open(os.path.join(W, 'affected_arrays.tsv'), 'w', newline='\n', encoding='utf-8') as fo:
        fo.write('\t'.join(cols) + '\n')
        for r in aff:
            s_ = status[r['set']].get(r['array_id'], {})
            fo.write('\t'.join(str(x) for x in [G, r['set'], r['array_id'], r['chrom'], r['start_0based'], r['end'], r['n_seeds_used'], r['n_seeds_fresh'], r['n_seeds_common'], r['reason'], s_.get('status', 'NA'),
                                                 s_.get('seeds_tested', 'NA'), s_.get('seeds_accepted', 'NA'), round(wall[r['set']].get(r['array_id'], 0.0), 1), int(r['array_id'] in rep[r['set']])]) + '\n')
    with open(os.path.join(W, 'control_arrays.tsv'), 'w', newline='\n', encoding='utf-8') as fo:
        fo.write('genome\tset\tarray_id\trule\twall_s_pristine\tstatus_pristine\tseeds_tested\tseeds_accepted\ttract_regions\treduction\tpool_classes\tkmer_accepted\n')
        for st in ('existing', 'new'):
            for x, rule in ctrl[st]:
                s_ = status[st][x]; fo.write('\t'.join(str(v) for v in [G, st, x, rule, round(wall[st][x], 1)] + [s_.get(c, 'NA') for c in ('status', 'seeds_tested', 'seeds_accepted', 'tract_regions', 'reduction', 'pool_classes', 'kmer_accepted')]) + '\n')
    sub = {}; est = {}
    for sname, st in SETS:
        for lab, ids in (('affected', aff_by[st]), ('control', [x for x, _ in ctrl[st]]), ('repeat', rep[st])):
            p = os.path.join(W, 'subset', f'{lab}_{st}_02.tsv'); nrow = write_subset(raw[st], head[st], ids, p)
            sub[f'{lab}_{st}'] = dict(path=p.replace('\\', '/'), arrays=nrow, md5=md5(p)); est[f'{lab}_{st}'] = round(sum(wall[st].get(x, 0.0) for x in ids), 1)
    plan = dict(genome=G, written=time.strftime('%Y-%m-%d %H:%M:%S'), pristine=a.pristine.replace('\\', '/'), seeds_used=a.seeds_used.replace('\\', '/'), seeds_used_md5=used_md5, seeds_fresh=fresh.replace('\\', '/'),
                seeds_fresh_md5=fresh_md5, seeds_fresh_rows=k, seed_build_params=SP, seed_build_counts=dict(n), detector=a.detector.replace('\\', '/'), detector_md5=md5(a.detector), fasta=a.fasta.replace('\\', '/'),
                arrays_02={st: dict(path=src.replace('\\', '/'), md5=md5(src), arrays=len(arrays[st])) for (_, st), src in zip(SETS, a.arrays)},
                arrays_with_seeds=dict(used=len(vu), fresh=len(vf)), affected={st: len(aff_by[st]) for _, st in SETS}, affected_total=len(aff),
                affected_seeds_accepted_pristine=sum(1 for r in aff if STRATA[0][1](status[r['set']].get(r['array_id'], {}))),
                control={st: len(ctrl[st]) for _, st in SETS}, control_by_rule=dict(collections.Counter(rule for st in ctrl for _, rule in ctrl[st])), repeat=rep, subsets=sub,
                pristine_wall_s_of_the_subsets=est, pristine_wall_s_total=round(sum(est.values()), 1), params={k_: v for k_, v in P.items() if k_ != 'run_roots'})
    with open(os.path.join(W, 'PLAN.json'), 'w', newline='\n', encoding='utf-8') as fo: json.dump(plan, fo, indent=1)
    print(f's03_patch plan {G}: fresh seed table {k} rows md5 {fresh_md5} ({fresh}); used table md5 {used_md5}')
    print(f'   affected arrays {len(aff)} (existing {len(aff_by["existing"])}, new {len(aff_by["new"])}); of them with an accepted seed in the pristine run {plan["affected_seeds_accepted_pristine"]}')
    print(f'   control sample {sum(plan["control"].values())} unaffected arrays (existing {plan["control"]["existing"]}, new {plan["control"]["new"]}); by rule {plan["control_by_rule"]}')
    print(f'   computed twice: {rep}')
    print(f'   wall time of these arrays in the pristine run (03_profile.tsv, sum of the operations; the run used several workers): {est} = {plan["pristine_wall_s_total"]} s')
    return 0


# ------------------------------------------------------------------------------------------------------------------ splice
def _aid(line, ia):
    return line.split(b'\t', ia + 1)[ia].rstrip(b'\r\n').decode('utf-8')


def header_of(p):
    with open(p, 'rb') as fh: head = fh.readline()
    h = head.decode('utf-8').rstrip('\r\n').split('\t')
    return head, h, h.index('array_id')


def _lh(b): return int.from_bytes(hashlib.blake2b(b, digest_size=8).digest(), 'little')


def array_digests(p, keep=None):
    """{array_id: (rows, order-free digest of its lines)} in ONE streamed pass + number of blocks per array + total rows.
    keep = column names: only those columns enter the digest (03_profile.tsv without the clock columns)."""
    head, h, ia = header_of(p); kc = [h.index(c) for c in keep] if keep else None
    D = {}; blocks = collections.Counter(); last = None; n = 0
    with open(p, 'rb') as fh:
        fh.readline()
        for l in fh:
            n += 1; a = _aid(l, ia)
            if a != last: blocks[a] += 1; last = a
            if kc is not None: f = l.rstrip(b'\r\n').split(b'\t'); l = b'\t'.join(f[i] for i in kc)
            c, s = D.get(a, (0, 0)); D[a] = (c + 1, (s + _lh(l)) & 0xFFFFFFFFFFFFFFFF)
    return D, blocks, n


def rows_of(p, want):
    """{array_id: [raw lines]} of the arrays in want, file order"""
    out = collections.defaultdict(list)
    if not p or not os.path.isfile(p): return out
    head, h, ia = header_of(p)
    with open(p, 'rb') as fh:
        fh.readline()
        for l in fh:
            a = _aid(l, ia)
            if a in want: out[a].append(l)
    return out


def splice_table(pristine, recomputed, out, affected, order):
    """ONE table: pristine rows of the arrays not in `affected`, in pristine order; the rows of an affected array are replaced, at the place of
    its first pristine row, by its recomputed rows (file order of the recomputation); an affected array without pristine rows is appended in
    `order` (02 order). recomputed = path or None (no recomputation for this set: nothing affected). The header is the pristine header.
    -> dict(rows_pristine, rows_removed, rows_recomputed, rows_written, header_same)"""
    head, h, ia = header_of(pristine); R = rows_of(recomputed, affected); same = True
    if recomputed and os.path.isfile(recomputed): same = header_of(recomputed)[1] == h
    n = dict(rows_pristine=0, rows_removed=0, rows_recomputed=sum(len(v) for v in R.values()), rows_written=0, header_same=same)
    done = set()
    with open(pristine, 'rb') as fi, open(out, 'wb') as fo:
        fo.write(fi.readline())
        for l in fi:
            n['rows_pristine'] += 1; a = _aid(l, ia)
            if a in affected:
                n['rows_removed'] += 1
                if a not in done:
                    done.add(a)
                    for x in R.get(a, ()): fo.write(x); n['rows_written'] += 1
                continue
            fo.write(l); n['rows_written'] += 1
        for a in order:
            if a in affected and a not in done:
                done.add(a)
                for x in R.get(a, ()): fo.write(x); n['rows_written'] += 1
    return n


def expected_switches(pristine_text, seed_path_line, fresh_md5):
    """the SWITCHES text of the patched folder: the pristine text with the seed table line and its md5 replaced"""
    out = []
    for l in pristine_text.splitlines():
        if l.startswith('SATCHAIN_SEED_UNITS='): out.append(seed_path_line)
        elif l.startswith('SEED_MD5='): out.append('SEED_MD5=' + fresh_md5)
        else: out.append(l)
    return '\n'.join(out) + '\n'


def frozen_block(text):
    out = {}
    for l in (text.split('FROZEN:', 1)[1] if 'FROZEN:' in text else '').splitlines():
        f = l.split()
        if len(f) == 2 and len(f[0]) == 32: out[f[1].lstrip('*')] = f[0]
    return out


def dest_refusal(dest, pristine, G):
    """2026-12-05 (verifier L14, F2). The splice REMOVES an existing destination before it puts the new folder in place, so the destination
    may only be the patched folder of this genome: <run>/s03_patched/<G>, where <run> = the folder that holds s03_pristine (the parent of
    the parent of --pristine). Paths are resolved (links, '..') and compared without case. -> reason text, or '' when the destination is
    allowed. Refused: the pristine folder, a folder inside it, a folder that CONTAINS it (before this fix such a destination was
    removed with the pristine tables in it), a path with a folder named s03_pristine, <run>/s03_patched itself, and every folder that is
    not below <run>/s03_patched/ (the stage gives <run>/s03_patched/<G>; tests use other names below <run>/s03_patched/)."""
    rp = lambda p: os.path.normcase(os.path.realpath(os.path.abspath(p))).lower()
    d, p = rp(dest), rp(pristine); run = os.path.dirname(os.path.dirname(p)); home = os.path.join(run, 's03_patched')
    if d == p: return 'it is the pristine folder'
    if d.startswith(p + os.sep): return 'it lies inside the pristine folder'
    if p.startswith(d + os.sep): return 'it contains the pristine folder'
    if 's03_pristine' in d.replace('\\', '/').split('/'): return 'a folder named s03_pristine is on its path'
    if not d.startswith(home + os.sep): return f'it is not below {home} (the patched tables of a run live in <run>/s03_patched/<genome>)'
    return ''


def cmd_splice(a):
    G = a.genome; W = a.work; dest = a.dest; t0 = time.time()
    why = dest_refusal(dest, a.pristine, G)
    if why: sys.exit(f'!! s03_patch splice: destination {dest} refused: {why} (nothing written; the pristine step-03 tables are never written or removed)')
    plan = json.load(open(os.path.join(W, 'PLAN.json'), encoding='utf-8')); fresh = os.path.join(W, 'seeds_fresh.tsv')
    aff_rows = [r for r in rd(os.path.join(W, 'affected_arrays.tsv'))]
    res = collections.OrderedDict((k, []) for k in CHECKS)      # check -> [problem texts]
    prov = []                                                   # (section, key, value, note)
    used_md5 = md5(a.seeds_used); fresh_md5 = md5(fresh)
    if fresh_md5 != plan['seeds_fresh_md5'] or used_md5 != plan['seeds_used_md5']: res['seed_md5_used'].append('the seed tables changed after the plan was written (md5 of PLAN.json differ)')
    vu, wu = seed_view(a.seeds_used); vf, wf = seed_view(fresh)
    tmp = dest.rstrip('/\\') + '.tmp_splice'
    if os.path.isdir(tmp): shutil.rmtree(tmp)
    tables = []; arrays = {}; psw = {}
    for sname, st in SETS:
        Pd = os.path.join(a.pristine, st); Rd = os.path.join(W, 'recomputed', 'affected', st); Od = os.path.join(tmp, st); os.makedirs(Od)
        arr, raw, head02 = read_02(os.path.join(Pd, T02)); arrays[st] = arr; ids02 = [x[0] for x in arr]; set02 = set(ids02)
        aff = {r['array_id'] for r in aff_rows if r['set'] == st}
        if not aff <= set02: res['recomputed_complete'].append(f'{st}: affected arrays not in the 02 table: {sorted(aff - set02)[:5]}')
        sw_p = open(os.path.join(Pd, 'SWITCHES_v50.txt'), encoding='utf-8').read(); V = switches_values(sw_p)
        if V.get('SEED_MD5') != used_md5: res['seed_md5_used'].append(f'{st}: pristine SEED_MD5 {V.get("SEED_MD5")} / used table {used_md5}')
        fz = frozen_block(sw_p); badc = [f for f, m in fz.items() if not os.path.isfile(os.path.join(HERE, f)) or md5(os.path.join(HERE, f)) != m]
        if badc or not fz: res['frozen_code'].append(f'{st}: {badc or "no FROZEN block"}')
        # the recomputation of this set
        done_p = os.path.join(Rd, DONE); has = bool(aff)
        if has and not os.path.isfile(done_p): res['recomputed_complete'].append(f'{st}: {done_p} absent (stage s03_patch_run did not finish for this set)'); has = False
        seed_line = 'SATCHAIN_SEED_UNITS=' + wslpath(fresh)      # what the launcher records for the fresh table (the driver gives it the path in this form)
        miss_r = [f for f in (T02, '03_array_status.tsv', 'SWITCHES_v50.txt') if has and not os.path.isfile(os.path.join(Rd, f))]
        if miss_r: res['recomputed_complete'].append(f'{st}: the recomputation lacks {miss_r}'); has = False      # 2026-12-05 (L16, verifier N13): before, an exception
        if has:
            sw_r = open(os.path.join(Rd, 'SWITCHES_v50.txt'), encoding='utf-8').read()
            if sw_r != expected_switches(sw_p, seed_line, fresh_md5):
                d = [f'{x!r} / {y!r}' for x, y in zip(sw_r.splitlines(), expected_switches(sw_p, seed_line, fresh_md5).splitlines()) if x != y]
                res['switches_recomputed'].append(f'{st}: SWITCHES of the recomputation differ from the pristine ones: {d[:4] or "another number of lines"}')
            r02, rraw, rhead = read_02(os.path.join(Rd, T02))
            if {x[0] for x in r02} != aff or any(rraw[x] != raw[x] for x in aff if x in rraw) or rhead != head02: res['recomputed_complete'].append(f'{st}: the 02 table of the recomputation is not the pristine 02 rows of the {len(aff)} affected arrays')
            rs = {r['array_id']: r for r in rd(os.path.join(Rd, '03_array_status.tsv'))}
            bad = sorted(x for x in aff if x not in rs or rs[x]['status'].startswith(('FAILED', 'NOT_PROCESSED')))
            if bad or set(rs) != aff: res['recomputed_complete'].append(f'{st}: affected arrays without a final status in the recomputation: {bad[:5]}; status rows {len(rs)} for {len(aff)} arrays')
        # the seed lists of the arrays that keep their pristine rows
        diff = sorted(x for x in ids02 if x not in aff and vu.get(x, []) != vf.get(x, []))
        if diff: res['seed_lists_unaffected'].append(f'{st}: {len(diff)} arrays keep pristine rows but have another seed list in the fresh table: {diff[:5]}')
        shutil.copyfile(os.path.join(Pd, T02), os.path.join(Od, T02))
        if md5(os.path.join(Od, T02)) != md5(os.path.join(Pd, T02)): res['table_02'].append(st)
        prov.append((f'TABLE_{st}', T02, md5(os.path.join(Od, T02)), f'pristine md5 {md5(os.path.join(Pd, T02))}; rows {len(ids02)}; copied'))
        for t in TABLES:
            pp, rp, op = os.path.join(Pd, t), os.path.join(Rd, t), os.path.join(Od, t)
            if not os.path.isfile(pp):
                if has and os.path.isfile(rp): res['headers'].append(f'{st}/{t}: in the recomputation but not in the pristine folder')
                continue
            if aff and not os.path.isfile(rp):      # 2026-12-05 (verifier L14, F1): without this the pristine rows of the affected arrays were removed, nothing was put in their place, and every check held
                res['recomputed_complete'].append(f'{st}/{t}: the table is in the pristine folder but NOT in the recomputation of this set ({len(aff)} affected arrays): their rows would be dropped')
            n = splice_table(pp, rp if has and os.path.isfile(rp) else None, op, aff, ids02)
            if not n['header_same']: res['headers'].append(f'{st}/{t}: header of the recomputation differs from the pristine header')
            if open(op, 'rb').readline() != open(pp, 'rb').readline(): res['headers'].append(f'{st}/{t}: header bytes of the patched table differ')
            keep = PROFILE_KEEP if t == '03_profile.tsv' else None
            Dp, bp, npr = array_digests(pp); Do, bo, nout = array_digests(op); Dr, br, nrec = array_digests(rp) if has and os.path.isfile(rp) else ({}, {}, 0)
            other = sorted(x for x in Dr if x not in aff)
            if other: res['recomputed_complete'].append(f'{st}/{t}: the recomputation holds rows of {len(other)} arrays that are not in the affected list: {other[:5]}')
            if nout != n['rows_pristine'] - n['rows_removed'] + n['rows_recomputed'] or nout != n['rows_written'] or npr != n['rows_pristine'] \
                    or n['rows_removed'] != sum(Dp[x][0] for x in aff if x in Dp) or n['rows_recomputed'] != sum(Dr[x][0] for x in aff if x in Dr):
                res['row_accounting'].append(f'{st}/{t}: pristine {npr}, removed {n["rows_removed"]}, recomputed {n["rows_recomputed"]}, written {n["rows_written"]}, counted again {nout}')
            stray = sorted(x for x in Do if x not in set02)
            if stray: res['ids_in_02'].append(f'{st}/{t}: {len(stray)} array ids not in the 02 table: {stray[:5]}')
            un = sorted(x for x in set(Dp) | set(Do) if x not in aff and Dp.get(x) != Do.get(x))
            if un: res['unaffected_identical'].append(f'{st}/{t}: {len(un)} unaffected arrays differ from the pristine rows: {un[:5]}')
            af = sorted(x for x in aff if Do.get(x) != Dr.get(x))
            if af: res['affected_from_recomputation'].append(f'{st}/{t}: {len(af)} affected arrays do not carry the recomputed rows: {af[:5]}')
            split = sorted(x for x, c in bo.items() if c > 1)
            if split and not any(c > 1 for c in bp.values()): res['unique_ids'].append(f'{st}/{t}: rows of {len(split)} arrays are in more than one block: {split[:5]}')
            if keep: Dp, Do = array_digests(pp, keep)[0], array_digests(op, keep)[0]      # 03_profile.tsv: 'other rows' without the clock columns
            changed = sorted(x for x in aff if Dp.get(x) != Do.get(x))
            tables.append(dict(set=st, table=t, md5_pristine=md5(pp), md5_recomputed=md5(rp) if has and os.path.isfile(rp) else '', md5_patched=md5(op), rows_pristine=npr, rows_removed=n['rows_removed'],
                               rows_recomputed=n['rows_recomputed'], rows_patched=nout, affected_arrays_with_other_rows=len(changed), arrays_changed=changed))
        # status universe, run id, unique ids
        srows = rd(os.path.join(Od, '03_array_status.tsv')); c = collections.Counter(r['array_id'] for r in srows)
        if set(c) != set02 or any(v != 1 for v in c.values()): res['status_universe'].append(f'{st}: 02 arrays {len(set02)}, status rows {len(srows)}, missing {len(set02 - set(c))}, not in 02 {len(set(c) - set02)}, more than once {sum(1 for v in c.values() if v > 1)}')
        rid = {r['run_id'] for r in srows}; rid_p = {r['run_id'] for r in rd(os.path.join(Pd, '03_array_status.tsv'))}; want_rid = f'{a.release}_{sname}_{G}'
        if (rid or rid_p or set02) and (rid != {want_rid} or rid_p != {want_rid}): res['run_id'].append(f'{st}: run ids patched {sorted(rid)}, pristine {sorted(rid_p)}, expected {want_rid}')
        dup = unique_problems(os.path.join(Od, '03_monomer_copies.tsv'), os.path.join(Od, '03_array_consensus.tsv'))
        if dup: res['unique_ids'].append(f'{st}: ' + '; '.join(dup))
        text = expected_switches(sw_p, seed_line, fresh_md5)
        with open(os.path.join(Od, 'SWITCHES_v50.txt'), 'w', newline='\n', encoding='utf-8') as fo: fo.write(text)
        with open(os.path.join(Od, 'MANIFEST_step03.md5'), 'w', newline='\n', encoding='utf-8') as fo:
            for f in sorted(x for x in os.listdir(Od) if x.startswith('0') and x.endswith('.tsv')): fo.write(f'{md5(os.path.join(Od, f))}  {f}\n')
        for k_, v_ in switches_values(text).items(): prov.append((f'SWITCHES_{st}', k_, v_, ''))
        prov.append((f'SWITCHES_{st}', 'RUN_ID', want_rid, 'column run_id of 03_array_status.tsv'))
        psw[st] = md5(os.path.join(Pd, 'SWITCHES_v50.txt')); prov.append((f'PRISTINE_{st}', 'SWITCHES_v50.txt', psw[st], 'md5 of the pristine SWITCHES file read by the splice (it is not in MANIFEST_step03.md5; gate g03patch compares it again)'))
        for f, m in fz.items(): prov.append(('CODE_FROZEN', f, m, f'FROZEN block of the pristine SWITCHES ({st}); file in code/ now: ' + ('same md5' if f not in badc else 'DIFFERENT')))
    try:
        import tomllib
        rec = tomllib.load(open(os.path.join(ROOT, 'config', 'selected_configuration.toml'), 'rb'))
    except OSError: rec = {}
    fails = {k: v for k, v in res.items() if v}
    prov = ([('RUN', 'genome', G, ''), ('RUN', 'written', time.strftime('%Y-%m-%d %H:%M:%S'), ''), ('RUN', 'pristine', a.pristine.replace('\\', '/'), 'read only'), ('RUN', 'work', W.replace('\\', '/'), ''),
             ('RUN', 'destination', dest.replace('\\', '/'), ''), ('RUN', 'result', 'FAIL' if fails else 'PASS', f'{len(CHECKS) - len(fails)} of {len(CHECKS)} checks hold'),
             ('RUN', 'selected_configuration', rec.get('name', 'NO_RECORD'), 'fingerprint of config/selected_configuration.toml: ' + rec.get('fingerprint', 'NO_RECORD')),
             ('SEEDS', 'used', used_md5, a.seeds_used.replace('\\', '/') + ' (the table step 03 read; SEED_MD5 of the pristine SWITCHES)'),
             ('SEEDS', 'fresh', fresh_md5, fresh.replace('\\', '/') + f' ({plan["seeds_fresh_rows"]} rows; built by seed_build.py from the detector scan and the 02 tables of the run)'),
             ('SEEDS', 'detector', plan['detector_md5'], plan['detector']), ('SEEDS', 'seed_build_params', json.dumps(plan['seed_build_params'], sort_keys=True), 'settings.toml [seed_build]')]
            + [('CODE', f, md5(os.path.join(HERE, f)), 'md5 of the file in code/') for f in ('s03_patch.py', 'wsl_03_patch_v50.sh', 'seed_build.py', 'g03patch.py') if os.path.isfile(os.path.join(HERE, f))]
            + prov
            + [('ARRAY', r['array_id'], r['reason'], f"{r['set']} {r['chrom']}:{r['start_0based']}-{r['end']}; seeds used {r['n_seeds_used']} / fresh {r['n_seeds_fresh']}; pristine status {r['status_pristine']}, seeds accepted {r['seeds_accepted_pristine']}; "
                + 'tables with other rows than pristine: ' + (', '.join(t['table'] for t in tables if t['set'] == r['set'] and r['array_id'] in t['arrays_changed'] and t['table'] != '03_profile.tsv') or 'none')) for r in aff_rows]
            + [(f'TABLE_{t["set"]}', t['table'], t['md5_patched'], f'pristine md5 {t["md5_pristine"]}; recomputed md5 {t["md5_recomputed"] or "none"}; rows pristine {t["rows_pristine"]} - removed {t["rows_removed"]} + recomputed {t["rows_recomputed"]} = patched {t["rows_patched"]}; '
                f'affected arrays with other rows than pristine: {t["affected_arrays_with_other_rows"]}' + (' (clock columns left out)' if t['table'] == '03_profile.tsv' else '')) for t in tables]
            + [('CHECK', k, 'FAIL' if res[k] else 'PASS', CHECKS[k] + (' | ' + ' | '.join(res[k][:6]) if res[k] else '')) for k in CHECKS])
    def write_prov(folder):
        with open(os.path.join(folder, 'PATCH_PROVENANCE.tsv'), 'w', newline='\n', encoding='utf-8') as fo:
            fo.write('section\tkey\tvalue\tnote\n'); fo.writelines('\t'.join(str(x).replace('\t', ' ').replace('\n', ' ') for x in r) + '\n' for r in prov)
        summ = dict(genome=G, result='FAIL' if fails else 'PASS', checks={k: dict(ok=not res[k], text=CHECKS[k], problems=res[k][:20]) for k in CHECKS}, seeds_used_md5=used_md5, seeds_fresh_md5=fresh_md5, pristine_switches_md5=psw,
                    affected={st: sum(1 for r in aff_rows if r['set'] == st) for _, st in SETS}, tables=[{k: v for k, v in t.items() if k != 'arrays_changed'} for t in tables],
                    arrays_changed=sorted({x for t in tables if t['table'] != '03_profile.tsv' for x in t['arrays_changed']}),
                    arrays_changed_copies=sorted({x for t in tables if t['table'] == '03_monomer_copies.tsv' for x in t['arrays_changed']}), seconds=round(time.time() - t0, 1))
        with open(os.path.join(folder, 'PATCH_CHECKS.json'), 'w', newline='\n', encoding='utf-8') as fo: json.dump(summ, fo, indent=1)
        return summ
    for k in CHECKS: print(f'{"FAIL" if res[k] else "PASS"}  {k}  {CHECKS[k]}' + (''.join('\n        ' + x for x in res[k][:6]) if res[k] else ''), flush=True)
    if fails:
        os.makedirs(W, exist_ok=True); bad = os.path.join(W, 'splice_failed'); os.makedirs(bad, exist_ok=True); write_prov(bad); shutil.rmtree(tmp, ignore_errors=True)
        print(f'!! s03_patch splice {G}: {len(fails)} check(s) FAILED; nothing was written to {dest} (report: {bad}/PATCH_PROVENANCE.tsv)'); return 1
    summ = write_prov(tmp)
    with open(os.path.join(tmp, 'MANIFEST_patch.md5'), 'w', newline='\n', encoding='utf-8') as fo:
        for dp, dns, fns in sorted(os.walk(tmp)):
            for f in sorted(fns):
                if f != 'MANIFEST_patch.md5': fo.write(f'{md5(os.path.join(dp, f))}  {os.path.relpath(os.path.join(dp, f), tmp).replace(os.sep, "/")}\n')
    why = dest_refusal(dest, a.pristine, G)      # asked again right before the removal (F2)
    if why: shutil.rmtree(tmp, ignore_errors=True); sys.exit(f'!! s03_patch splice: destination {dest} refused: {why} (nothing written)')
    if os.path.isdir(dest): shutil.rmtree(dest)
    os.makedirs(os.path.dirname(os.path.abspath(dest)), exist_ok=True); os.replace(tmp, dest)
    if a.logs and os.path.isdir(a.logs):      # the gate files of the pristine tables are kept: the gates after the patch write the same file names
        keepd = os.path.join(W, 'pristine_gate_logs')
        if not os.path.isdir(keepd):
            os.makedirs(keepd)
            for f in sorted(os.listdir(a.logs)):
                if f.startswith(('gate_g03_', 'gate_g03all', 'gate_gfork', 'gate_gsplit')) and (f'_{G}' in f or f.startswith(('gate_g03all', 'gate_gfork', 'gate_gsplit'))): shutil.copy2(os.path.join(a.logs, f), os.path.join(keepd, f))
    print(f's03_patch splice {G}: PASS, {len(CHECKS)} checks; affected arrays {summ["affected"]}; arrays whose rows differ from the pristine rows (any table but the profile) {len(summ["arrays_changed"])}, '
          f'of them with other copies {len(summ["arrays_changed_copies"])}; wrote {dest} in {time.time() - t0:.0f} s')
    return 0


def wslpath(p):
    """D:/x -> /mnt/d/x, as code/satchain_v5.py gives a path to a WSL stage (the form the launcher records in SWITCHES)"""
    p = (os.path.abspath(p) if os.name == 'nt' else p).replace(os.sep, '/')
    return f'/mnt/{p[0].lower()}/{p[3:]}' if len(p) > 2 and p[1] == ':' and p[2] == '/' else p


def unique_problems(copies, consensus):
    """monomer_id unique (each id starts with its array id, so uniqueness is tested per array block); (array, class) unique in the consensus table"""
    out = []
    head, h, ia = header_of(copies); im = h.index('monomer_id'); cut = max(ia, im) + 1
    seen = set(); last = None; closed = set(); dup = 0; noprefix = 0; reopened = 0
    with open(copies, 'rb') as fh:
        fh.readline()
        for l in fh:
            f = l.split(b'\t', cut); a, m = f[ia], f[im]
            if a != last:
                if a in closed: reopened += 1
                if last is not None: closed.add(last)
                seen = set(); last = a
            if m in seen: dup += 1
            seen.add(m)
            if not m.startswith(a + b'_'): noprefix += 1
    if dup: out.append(f'{dup} monomer_id twice within an array')
    if noprefix: out.append(f'{noprefix} monomer_id that do not start with their array id')
    if reopened: out.append(f'{reopened} arrays whose copy rows are in more than one block')
    c = collections.Counter((r['array_id'], r['monomer_class']) for r in rd(consensus)); d2 = sum(1 for v in c.values() if v > 1)
    if d2: out.append(f'{d2} (array, class) twice in the consensus table')
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('command', choices=['plan', 'splice']); ap.add_argument('--genome', required=True); ap.add_argument('--pristine', required=True); ap.add_argument('--seeds-used', required=True)
    ap.add_argument('--detector'); ap.add_argument('--arrays', nargs=2, metavar=('SAT', 'NEW')); ap.add_argument('--fasta'); ap.add_argument('--dest', required=True)
    ap.add_argument('--work'); ap.add_argument('--release', default='v5.0'); ap.add_argument('--logs', default='')
    a = ap.parse_args()
    if a.command == 'plan':
        if not (a.detector and a.arrays and a.fasta): ap.error('plan needs --detector, --arrays and --fasta')
        return cmd_plan(a)
    if not a.work: ap.error('splice needs --work')
    return cmd_splice(a)


if __name__ == '__main__':
    sys.exit(main())
