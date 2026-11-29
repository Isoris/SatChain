#!/usr/bin/env python3
"""gates_layers.py (SatChain v5.0; NEW; docs/SPEC_fork_evidence_layers_v5.0.md section 7): the gates of the E-way seeds and of the rejoin.
Same convention as gates_v50.py (its Gate class is imported, the file is not edited): each gate prints PASS|FAIL|INFO <item> <text>,
writes <tree>/logs/gate_<gate>.txt and .json and exits 1 when an item FAILs; SATCHAIN_GATE_ACCEPT works as there.

gseeds   every motif_tract segment, every short-period class and every tract inside an array is a seed, or is listed with a reason.
  (1) the four tables exist (e_seeds, e_seed_inputs, e_tracts, e_seed_classes);
  (2) every seed input row lies inside the merged seed it names, same motif;
  (3) every segment labelled motif_tract (without the evidence tables: primitive period <= micro motif max) has its input row;
  (4) every class of e_seed_classes.tsv is seeded or carries a reason, and the table holds every class of the evidence table;
  (5) EVERY exact tract of e_tracts.tsv (the whole table) lies inside a seed of its motif;
  (6) INDEPENDENT re-scan (regular expression per period + extension by hand; own canonical-motif code; nothing shared with
      e_seed_tracts.py or sizerule.py): --sample step-02 intervals, STRATIFIED over the whole size range (ten length classes, fixed
      seed, the largest interval always in), each with its pads. Every tract found is in e_tracts.tsv and every row of e_tracts.tsv
      inside the window is found. A missing 02 table or FASTA is a FAIL (no check = no pass);
  (7) when the compound scan has run: every seed is inside a scanned region of its motif or is listed as not scanned with a reason;
      a listed seed is matched by id AND by motif and coordinates (an old list cannot account for a new seed).
grejoin  feature rows = rows of their sources; the sources are the files the rejoin read; both library md5 match their manifests.
  (1) rows of each layer in feature_layers_<G>.tsv = rows written per sources.tsv = an independent recount of the source file;
  (2) a layer whose only sources are absent has no rows (the counts in sources.tsv are blank);
  (3) md5 of EVERY source file = the md5 recorded in sources.tsv at the time of the rejoin (a source changed afterwards = FAIL);
  (4) field spot check: --spot feature rows per layer (fixed seed) are looked up in their source file by source_row and compared
      (coordinates, id, motif, class, evidence label, array and monomer class, family);
  (5) bp of interval_labels_<G>.tsv = bp covered by the union of the features;
  (6) both libraries have a MANIFEST.tsv and every file has the md5 written there.
gmeasures  (2026-11-27) the three E-line statuses of e_measures.py: no module or periodicity status erases an E element or its copies;
  every unit with >= 3 copies is tested for module recurrence; periodicity only where module recurrence is supported (see the function).
gpromote  (2026-11-29) promotion gate: nothing that is not SUPPORTED by a method VALIDATED in this run's control cells is in a promoted table,
  in the E library of record (promotion_state PROMOTED) or in a promoted catalogue label; every validation is recomputed (see the function).
usage: gates_layers.py gseeds|grejoin|gmeasures|gpromote [--labels <dir>] [--promoted t1,t2] [--elib <dir>] [--tree <run root>] [--genome G] [--fork-root <dir>] [--seeds-root <dir>] [--compounds <dir>] [--sets-root <dir>]
                                      [--rejoin <dir>] [--fasta FA] [--sample 100] [--spot 300]"""
import argparse, collections, csv, json, os, random, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sc5, sizerule
import layers_common as LC
from gates_v50 import Gate, P
TAB = '\t'
_COMP = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A'}


def own_canonical(m):
    """first rotation over both strands (written here again on purpose: the gate shares no motif code with the stage)"""
    r = ''.join(_COMP[c] for c in reversed(m)); return min(x[i:] + x[:i] for x in (m, r) for i in range(len(m)))


def regex_tracts(s, pmax, minbp=12, minper=4):
    """independent tract finder: for each period a regular expression finds whole repeats of any unit, the run is then extended base by
    base; a unit that is itself a whole repeat of a shorter unit is left to the shorter period. -> {(start, end, canonical motif)}"""
    out = set(); L = len(s)
    for p in range(1, pmax + 1):
        mn = max(minbp, minper * p); pat = re.compile(r'([ACGT]{%d})\1{%d}' % (p, max(1, mn // p - 1))); pos = 0
        while True:
            m = pat.search(s, pos)
            if not m: break
            i, j = m.start(), m.end()
            while i > 0 and s[i - 1] in 'ACGT' and s[i - 1] == s[i - 1 + p]: i -= 1
            while j < L and s[j] in 'ACGT' and s[j] == s[j - p]: j += 1
            u = s[i:i + p]
            if j - i >= mn and not any(p % q == 0 and u == u[:q] * (p // q) for q in range(1, p)): out.add((i, j, own_canonical(u)))
            pos = max(j - p + 1, m.start() + 1)
    return out


def stratified(arrays, n, seed=20261126, strata=10):
    """n intervals over the whole size range: sorted by length, cut into `strata` classes of equal count, the same number from each
    (fixed seed); the largest interval is always in"""
    A = sorted(arrays, key=lambda x: (x[3] - x[2], x[0])); r = random.Random(seed); out = {A[-1]} if A else set()
    if len(A) <= n: return sorted(A)
    per = max(1, n // strata)
    for k in range(strata):
        part = A[k * len(A) // strata:(k + 1) * len(A) // strata]; out.update(r.sample(part, min(per, len(part))))
    return sorted(out)


def stream(path):
    with open(path, encoding='utf-8', newline='') as fh:
        yield from csv.DictReader((l for l in fh if not l.startswith('#')), delimiter=TAB)


def gseeds(a):
    g = Gate(a.tree, 'gseeds'); T = a.tree; FR = a.fork_root or os.path.join(T, 'fork'); SR = a.seeds_root or FR; CP = a.compounds or os.path.join(T, 'epath', 'compounds')
    PMAX = sizerule.e_motif_max()      # EW1 (2026-11-29): the one knob of the E way (before: micro_motif_max of the size rule; the seed stage and the scan now ask the same function)
    for G in a.genomes:
        D = os.path.join(SR, G); ps, pi, pt, pk = (os.path.join(D, f) for f in ('e_seeds.tsv', 'e_seed_inputs.tsv', 'e_tracts.tsv', 'e_seed_classes.tsv'))
        miss = [os.path.basename(p) for p in (ps, pi, pt, pk) if not os.path.exists(p)]
        if miss: g.check(False, f'gseeds_tables_{G}', f'{D}: missing {miss} (stage e_seeds)'); continue
        restricted = 'RESTRICTED' in ''.join(open(ps, encoding='utf-8').readline() + open(ps, encoding='utf-8').read(600))
        seeds = LC.rd(ps); byid = {r['seed_id']: r for r in seeds}
        g.check(len(byid) == len(seeds) and seeds, f'gseeds_tables_{G}', f'{len(seeds)} seeds, {len(byid)} distinct ids' + (' (seed stage was RESTRICTED to a test scope)' if restricted else ''))
        nbad = ninp = 0; got = set(); c = collections.Counter()
        for r in stream(pi):
            ninp += 1; s = byid.get(r['seed_id']); c[r['seed_source']] += 1
            if s is None or s['motif'] != r['motif'] or s['chrom'] != r['chrom'] or int(r['start0']) < int(s['start0']) or int(r['end']) > int(s['end']): nbad += 1
            if r['seed_source'] == 'motif_tract_segment': got.add((r['chrom'], r['start0'], r['end']))
        g.check(nbad == 0, f'gseeds_inputs_in_seeds_{G}', f'seed input rows outside their merged seed or with another motif: {nbad} of {ninp}')
        g.say('INFO', f'gseeds_sources_{G}', ' | '.join(f'{k}: {v} input rows' for k, v in sorted(c.items())))
        # (3) the segments that must be seeds
        state, segs = LC.iter_segments(os.path.join(FR, G), G); want = set()
        for r in segs:
            if state == 'evidence': ok = r['evidence_label'] == 'motif_tract'
            else:
                try: ok = bool(r.get('primitive_motif')) and 0 < int(float(r['primitive_period_bp'])) <= PMAX
                except ValueError: ok = False
            if ok: want.add((r['chrom'], str(r['start0']), str(r['end'])))
        miss = want - got
        if restricted: g.say('INFO', f'gseeds_segments_{G}', f'seed stage restricted to a test scope: {len(got)} segment seeds, all expected ones: {got <= want}; completeness not checked')
        else: g.check(not miss, f'gseeds_segments_{G}', f'motif-tract segments ({state} tables{"" if state == "evidence" else ": label not_computed, primitive period <= " + str(PMAX) + " bp"}): {len(want)}; without a seed: {len(miss)}')
        # (4) every class has a row: seeded, or not seeded with a reason
        cls = LC.rd(pk); _, ECL = LC.load_classes(os.path.join(FR, G), G); have = {(r['set'], r['array_id'], r['monomer_class']) for r in cls}
        noreason = [r for r in cls if r['seeded'] != 'yes' and not r['reason_not_seeded'].strip()]; lost = [k for k in ECL if k not in have]
        short = [r for r in cls if r['primitive_period_bp'].isdigit() and 0 < int(r['primitive_period_bp']) <= PMAX]
        g.check(not noreason and not lost, f'gseeds_classes_{G}', f'{len(cls)} classes: seeded {sum(1 for r in cls if r["seeded"] == "yes")}, not seeded with a reason {sum(1 for r in cls if r["seeded"] != "yes") - len(noreason)}, '
                f'without a reason {len(noreason)}; classes of the evidence table without a row: {len(lost)}; short-period classes (<= {PMAX} bp): {len(short)}, seeded {sum(1 for r in short if r["seeded"] == "yes")}')
        # (5) every exact tract inside a seed of its motif
        sidx = collections.defaultdict(LC.Index)
        for r in seeds: sidx[r['motif']].add(r['chrom'], int(r['start0']), int(r['end']))
        tidx = collections.defaultdict(LC.Index); nt = out = 0; ex = []
        for r in stream(pt):
            nt += 1; s, e = int(r['start0']), int(r['end']); tidx[r['chrom']].add(r['chrom'], s, e, r['motif'])
            if not (r['motif'] in sidx and any(x[0] <= s and x[1] >= e for x in sidx[r['motif']].q(r['chrom'], s, e))):
                out += 1
                if len(ex) < 3: ex.append(f"{r['chrom']}:{s}-{e} ({r['motif']})n")
        g.check(out == 0 and nt > 0, f'gseeds_tracts_in_seeds_{G}', f'exact tracts of e_tracts.tsv: {nt}; outside every seed of their motif: {out}' + (': ' + '; '.join(ex) if ex else ''))
        # (6) independent re-scan, stratified over the size range
        arrays = []; nofile = []
        for sname in ('existing', 'new'):
            p2 = os.path.join(a.sets_root or os.path.join(T, 's03_pristine'), G, sname, '02_satellite_arrays.tsv')
            if not os.path.exists(p2): nofile.append(p2); continue
            for r in LC.rd(p2): arrays.append((r['array_id'], r['chrom'], int(r['start_0based']), int(r['end'])))
        try: fa = LC.Fai(a.fasta or sc5.fasta(G))
        except (KeyError, SystemExit): fa = None
        if not arrays or fa is None:
            g.check(False, f'gseeds_rescan_{G}', f'the independent re-scan could NOT run: ' + ('no 02_satellite_arrays.tsv under the sets root (' + '; '.join(nofile) + ')' if not arrays else 'no FASTA with a .fai for this genome'))
        else:
            if nofile: g.say('INFO', f'gseeds_rescan_sets_{G}', 'set without a 02 table (not re-scanned): ' + '; '.join(nofile))
            pool = arrays
            if restricted: pool = [x for x in arrays if any(ix.q(x[1], x[2], x[3]) for ix in sidx.values())]
            smp = stratified(pool, a.sample); nf = nm = nx = 0; ex = []; bp = 0; pad = a.pad
            for aid, ch, s, e in smp:
                w0 = max(0, s - pad); w1 = min(fa.length(ch), e + pad); seq = fa.get(ch, w0, w1); bp += w1 - w0; found = {(w0 + x, w0 + y, m) for x, y, m in regex_tracts(seq, PMAX)}; nf += len(found)
                tab = {(x, y, m) for x, y, m in tidx[ch].q(ch, w0, w1)}
                for x, y, m in found:      # found by the gate: must be a row, or lie inside a longer row (the stage read a wider window)
                    if (x, y, m) not in tab and not any(m == m2 and x2 <= x and y2 >= y for x2, y2, m2 in tab):
                        nm += 1
                        if len(ex) < 4: ex.append(f'{aid} {ch}:{x}-{y} ({m})n not in e_tracts.tsv')
                for x, y, m in tab:        # a row inside the window: the gate must find it too
                    if x >= w0 and y <= w1 and (x, y, m) not in found and not any(m == m2 and x2 <= x and y2 >= y for x2, y2, m2 in found):
                        nx += 1
                        if len(ex) < 4: ex.append(f'{aid} {ch}:{x}-{y} ({m})n in e_tracts.tsv, not found by the gate')
            sizes = sorted(x[3] - x[2] for x in smp)
            g.check(nm == 0 and nx == 0, f'gseeds_rescan_{G}', f'independent re-scan of {len(smp)} of {len(pool)} step-02 intervals with pads (stratified by length, {sizes[0]}-{sizes[-1]} bp, {bp / 1e6:.1f} Mb, fixed seed'
                    + (', only intervals that hold a seed: restricted test' if restricted else '') + f'): {nf} tracts; not in e_tracts.tsv: {nm}; rows of e_tracts.tsv the gate does not find: {nx}' + (': ' + '; '.join(ex) if ex else ''))
        # (7) scan accounting
        pr, pn = os.path.join(CP, f'{G}_regions.tsv'), os.path.join(CP, f'{G}_seeds_not_scanned.tsv')
        if not os.path.exists(pr): g.say('INFO', f'gseeds_scan_{G}', f'{pr} absent: the compound scan has not run; scanned / not-scanned accounting NOT checked'); continue
        ridx = collections.defaultdict(LC.Index)
        for r in LC.rd(pr): ridx[r['motif']].add(r['chrom'], int(r['start0']), int(r['end']))
        listed = {}; noreason = 0; reasons = collections.Counter()
        for r in stream(pn):
            listed[r['seed_id']] = (r['chrom'], r['start0'], r['end']); noreason += not r['reason'].strip(); reasons[r['reason'].split(' (')[0]] += 1
        both = lost = stale = 0
        for r in seeds:
            li = listed.get(r['seed_id'])
            if li is not None and li == (r['chrom'], r['start0'], r['end']): both += 1; continue
            if li is not None: stale += 1
            if not (r['motif'] in ridx and any(x[0] <= int(r['start0']) and x[1] >= int(r['end']) for x in ridx[r['motif']].q(r['chrom'], int(r['start0']), int(r['end'])))): lost += 1
        g.check(not lost and not noreason, f'gseeds_scan_{G}', f'{len(seeds)} seeds = {len(seeds) - both - lost} inside a scanned region of their motif + {both} listed as not scanned (id and coordinates); neither: {lost}; '
                f'listed under the same id with other coordinates (stale list): {stale}; listed without a reason: {noreason}')
        g.say('INFO', f'gseeds_not_scanned_{G}', ' | '.join(f'{v} {k}' for k, v in reasons.most_common()) or 'every seed scanned')
    g.done()


def recount(path, layer, scope, fallback, genome=''):
    """rows of a source file inside the scope, counted without rejoin_layers.py"""
    n = 0
    if layer == 'gap':
        for l in open(path, encoding='utf-8'):
            f = l.rstrip('\n').split('\t')
            if len(f) >= 3 and f[1].strip().isdigit() and scope.has(f[0], int(f[1]), max(int(f[2]), int(f[1]) + 1)): n += 1
        return n
    for r in stream(path):
        if fallback and not int(r.get('n_copies') or 0): continue
        if genome and r.get('genome', genome) != genome: continue      # a joint table (E_modules_tested.tsv) holds every genome
        if scope.has(r['chrom'], int(r['start0']), int(r['end'])): n += 1
    return n


NOCLASS = 'not_classified (motif with < 3 interruptions in the scan)'
# feature column <- what the source row must give (source name of the feature row -> [(feature column, function of the source row)])
FIELDS = {
    'evidence_segments': [('evidence_label', lambda r: r['evidence_label']), ('array_id', lambda r: r['array_id']), ('monomer_class', lambda r: r['monomer_class']), ('set', lambda r: r['set'])],
    'route_segments (fallback)': [('array_id', lambda r: r['array_id']), ('monomer_class', lambda r: r['dominant_class']), ('set', lambda r: r['set'])],
    '59_catalogue': [('feature_id', lambda r: r['run_id']), ('library_id', lambda r: r.get('family') or r.get('family_v46', '')), ('feature_class', lambda r: r.get('element_class', ''))],
    'e_tracts': [('feature_id', lambda r: r['tract_id']), ('motif', lambda r: r['motif']), ('strand', lambda r: r['strand'])],
    'element_copies': [('motif', lambda r: r['motif']), ('feature_id', lambda r: f"{r['element']}|{r['chrom']}:{r['start0']}")],
    'compounds': [('motif', lambda r: r['motif']), ('feature_class', lambda r: r['class'] or NOCLASS)],
    'E_modules_tested': [('feature_id', lambda r: r['module_id']), ('motif', lambda r: r['motif'])],
    'module_boundaries': [('motif', lambda r: r['motif']), ('feature_id', lambda r: f"{r['junction_group']}|{r['chrom']}:{r['start0']}")],
    '59e_interruptions': [('feature_class', lambda r: r.get('class', ''))],
}


def grejoin(a):
    g = Gate(a.tree, 'grejoin'); RJ = a.rejoin or os.path.join(a.tree, 'rejoin'); pp = os.path.join(RJ, 'rejoin_params.json')
    if not os.path.exists(pp): g.check(False, 'grejoin_tables', f'{pp} missing (stage rejoin)'); g.done()
    par = json.load(open(pp, encoding='utf-8')); scope = LC.Scope(par.get('chrom'), par.get('region')); src = LC.rd(os.path.join(RJ, 'sources.tsv'))
    g.say('INFO', 'grejoin_scope', par.get('scope', ''))
    # (3) the sources are still the files the rejoin read
    chk = [r for r in src if r['md5'] and r['state'] != 'absent' and (r['genome'] in a.genomes or r['genome'] == 'all')]
    changed = [f"{r['genome']}:{r['source']}" for r in chk if not os.path.exists(r['path']) or LC.md5(r['path']) != r['md5']]
    nomd5 = [f"{r['genome']}:{r['source']}" for r in src if r['layer'] and r['state'] != 'absent' and not r['md5'] and r['genome'] in a.genomes]
    g.check(not changed and not nomd5, 'grejoin_sources_md5', f'{len(chk)} source files with the md5 recorded at the rejoin; changed or gone since: {changed or "none"}; layer sources without a recorded md5: {nomd5 or "none"}')
    for G in a.genomes:
        pf, pi = os.path.join(RJ, f'feature_layers_{G}.tsv'), os.path.join(RJ, f'interval_labels_{G}.tsv')
        if not (os.path.exists(pf) and os.path.exists(pi)): g.check(False, f'grejoin_tables_{G}', f'{pf} or interval_labels missing'); continue
        have = collections.Counter(); cur = None; iv = []; ub = 0; rs = random.Random(20261126); pick = collections.defaultdict(list); seen = collections.Counter()
        for r in stream(pf):
            ly = r['layer']; have[ly] += 1
            if r['chrom'] != cur: ub += LC.union_bp(iv); iv = []; cur = r['chrom']
            iv.append((int(r['start0']), int(r['end'])))
            seen[ly] += 1                                              # reservoir sample per layer, fixed seed
            if len(pick[ly]) < a.spot: pick[ly].append(r)
            else:
                j = rs.randrange(seen[ly])
                if j < a.spot: pick[ly][j] = r
        ub += LC.union_bp(iv); S = [r for r in src if r['genome'] == G and r['layer']]
        for layer in sorted({r['layer'] for r in S}):
            rows = [r for r in S if r['layer'] == layer]; pres = [r for r in rows if r['state'] != 'absent']
            if not pres:
                g.check(have[layer] == 0 and all(r['rows_written'] == '' for r in rows), f'grejoin_{layer}_{G}', f'source absent ({"; ".join(r["source"] for r in rows)}): {have[layer]} feature rows, counts blank in sources.tsv')
                continue
            wrote = sum(int(r['rows_written'] or 0) for r in pres); again = sum(recount(r['path'], layer, scope, r['state'] == 'fallback', G) for r in pres)
            g.check(have[layer] == wrote == again, f'grejoin_{layer}_{G}', f'feature rows {have[layer]} = rows written {wrote} = rows of the source(s) in scope, recounted {again} ({"; ".join(r["source"] + " [" + r["state"] + "]" for r in pres)})')
        stray = set(have) - {r['layer'] for r in S}
        g.check(not stray, f'grejoin_layers_known_{G}', f'layers in the feature table without a source row: {sorted(stray) or "none"}')
        # (4) field spot check against the source rows
        paths = {'evidence_segments': os.path.join(par['fork_root'], G, 'evidence_segments.tsv'), 'route_segments (fallback)': os.path.join(par['fork_root'], G, 'route_segments.tsv'),
                 '59_catalogue': os.path.join(par['cat'], f'59_catalogue_{G}.tsv'), 'e_tracts': os.path.join(par['seeds_root'], G, 'e_tracts.tsv'), 'element_copies': os.path.join(par['compounds'], f'{G}_element_copies.tsv'),
                 'compounds': os.path.join(par['compounds'], f'{G}_compounds.tsv'), 'E_modules_tested': os.path.join(par['elib'], 'E_modules_tested.tsv'),
                 'module_boundaries': os.path.join(par['compounds'], f'{G}_module_boundaries.tsv'), '59e_interruptions': os.path.join(par['cat'], f'59e_interruptions_{G}.tsv')}
        need = collections.defaultdict(dict); nchk = nbad = 0; ex = []; nolook = collections.Counter()
        for ly, L in pick.items():
            for r in L:
                if r['source'] in FIELDS and r['source_row'].isdigit(): need[r['source']][int(r['source_row'])] = r
                elif r['source'] != 'gap BED': nolook[r['source']] += 1
        for sname, want in sorted(need.items()):
            p = paths[sname]
            if not os.path.exists(p): nbad += len(want); ex.append(f'{sname}: source file gone'); continue
            mx = max(want)
            for i, sr in enumerate(stream(p), 1):
                if i > mx: break
                f = want.get(i)
                if f is None: continue
                nchk += 1; diff = [k for k, v in (('chrom', sr['chrom']), ('start0', sr['start0']), ('end', sr['end'])) if str(f[k]) != str(v)] + [k for k, fn in FIELDS[sname] if f[k] != fn(sr)]
                if diff:
                    nbad += 1
                    if len(ex) < 4: ex.append(f"{sname} row {i} ({f['feature_id']}): {diff} differ")
                want.pop(i)
            if want: nbad += len(want); ex.append(f'{sname}: {len(want)} source rows not found by their row number')
        g.check(nbad == 0 and not nolook and nchk > 0, f'grejoin_fields_{G}', f'{nchk} feature rows (up to {a.spot} per layer, fixed seed) compared with their source rows: {nbad} differ' + (': ' + '; '.join(ex) if ex else '')
                + (f'; rows whose source cannot be looked up: {dict(nolook)}' if nolook else ''))
        ib = sum(int(r['bp']) for r in stream(pi))
        g.check(ub == ib, f'grejoin_intervals_{G}', f'bp of the interval table {ib} = bp covered by the features {ub}')
    for lib, d in (('satDNA', par.get('labels', '')), ('E', par.get('elib', ''))):
        pm = os.path.join(d, 'MANIFEST.tsv')
        if not os.path.exists(pm): g.check(False, f'grejoin_library_{lib}', f'{pm} missing: the {lib} library has no manifest'); continue
        M = LC.rd(pm); bad = [r['file'] for r in M if not os.path.exists(os.path.join(d, r['file'])) or LC.md5(os.path.join(d, r['file'])) != r['md5']]
        g.check(not bad and M, f'grejoin_library_{lib}', f'{len(M)} files of the {lib} library (version {M[0]["version"] if M else "?"}); md5 different from the manifest or file missing: {bad or "none"}')
    lm = LC.rd(os.path.join(RJ, 'library_manifest.tsv'))
    g.check(bool(lm) and not [r for r in lm if r['md5_check'] == 'MISMATCH' or r['state'] == 'absent'], 'grejoin_library_manifest', f'library_manifest.tsv: {len(lm)} files of {len({r["library"] for r in lm})} libraries; absent or mismatching: '
            f'{[r["library"] + ":" + r["file"] for r in lm if r["md5_check"] == "MISMATCH" or r["state"] == "absent"] or "none"}')
    g.done()


MEAS_STATUS = ('SUPPORTED', 'SUPPORTED_PROVISIONAL', 'NOT_DETECTED_WITH_VALIDATED_POWER', 'UNRESOLVED', 'NOT_TESTED')


def gmeasures(a):
    """gmeasures (2026-11-27): the three E-line measurements of e_measures.py stay separate and a later one never erases an earlier one.
    (1) every element of <G>_elements.tsv has ONE family row with the same copies; observed_e_recurrence = yes exactly when copies >= 3,
        whatever the module and periodicity statuses; e_recurrence_status is never NOT_DETECTED (the element call has no power cell);
    (2) every E_element row of E_library.tsv keeps the copies of <G>_elements.tsv and carries the three statuses;
    (3) every block x element unit with >= 3 copies is TESTED for module recurrence (status not NOT_TESTED), whatever its periodic result;
    (4) module_periodicity_status is NOT_TESTED wherever module_recurrence_status is not SUPPORTED / SUPPORTED_PROVISIONAL;
    (5) every status is in the shared vocabulary (evidence_status.py), every non-SUPPORTED status has a reason;
    (6) when the rejoin has run: E_element feature rows per genome = rows of <G>_element_copies.tsv (no copy lost by a status)."""
    g = Gate(a.tree, 'gmeasures'); EL = a.elib or os.path.join(a.tree, 'epath', 'library'); C = a.compounds or os.path.join(a.tree, 'epath', 'compounds')
    fam = LC.rd(os.path.join(EL, 'E_measures_family.tsv')); blk = LC.rd(os.path.join(EL, 'E_measures_block.tsv')); lib = LC.rd(os.path.join(EL, 'E_library.tsv'))
    if not fam or not blk: g.check(False, 'gmeasures_tables', f'E_measures_family.tsv / E_measures_block.tsv missing or empty in {EL} (stage e_measures)'); g.done()
    for G in a.genomes:
        els = LC.rd(os.path.join(C, f'{G}_elements.tsv')); F = [r for r in fam if r['genome'] == G]; B = [r for r in blk if r['genome'] == G]
        if not els: g.check(False, f'gmeasures_elements_{G}', f'{G}_elements.tsv missing: nothing to check against'); continue
        fc = collections.Counter(r['element'] for r in F); byf = {r['element']: r for r in F}
        miss = [e['element'] for e in els if fc[e['element']] != 1]; badc = [e['element'] for e in els if e['element'] in byf and byf[e['element']]['copies'] != e['copies']]
        badobs = [r['element'] for r in F if (r['observed_e_recurrence'] == 'yes') != (int(r['copies']) >= 3)]
        badneg = [r['element'] for r in F if r['e_recurrence_status'] == 'NOT_DETECTED_WITH_VALIDATED_POWER']
        g.check(not miss and not badc and not badobs and not badneg, f'gmeasures_e_recurrence_{G}', f'{len(els)} elements, {len(F)} family rows; missing or doubled {len(miss)} {miss[:3]}; copies changed {len(badc)} {badc[:3]}; '
                f'observed flag wrong {len(badobs)} {badobs[:3]}; e_recurrence written as absence {len(badneg)}; observed with module recurrence not SUPPORTED: '
                f'{sum(1 for r in F if r["observed_e_recurrence"] == "yes" and r["module_recurrence_status"] not in ("SUPPORTED", "SUPPORTED_PROVISIONAL"))} (kept)')
        L = {r['scan_name']: r for r in lib if r['genome'] == G and r['entry_type'] == 'E_element'}
        lmiss = [e['element'] for e in els if e['element'] not in L]; lbad = [e['element'] for e in els if e['element'] in L and (L[e['element']]['copies'] != e['copies'] or not L[e['element']].get('e_recurrence_status'))]
        g.check(not lmiss and not lbad, f'gmeasures_library_{G}', f'E_library E_element rows: {len(L)}; elements without a row {len(lmiss)} {lmiss[:3]}; copies changed or statuses absent {len(lbad)} {lbad[:3]}')
        untested = [f"{r['element']}|b{r['block']}" for r in B if int(r['copies_in_block']) >= 3 and r['module_recurrence_status'] == 'NOT_TESTED']
        g.check(not untested, f'gmeasures_module_tested_{G}', f'{sum(1 for r in B if int(r["copies_in_block"]) >= 3)} units with >= 3 copies; not tested for module recurrence: {len(untested)} {untested[:3]} '
                f'(of them with a negative periodic result: {sum(1 for r in B if int(r["copies_in_block"]) >= 3 and r["module_recurrence_status"] == "NOT_TESTED" and r["periodic_test_result"] == "no_module_support")})')
        gated = [f"{r['element']}|b{r['block']}" for r in B if r['module_recurrence_status'] not in ('SUPPORTED', 'SUPPORTED_PROVISIONAL') and r['module_periodicity_status'] != 'NOT_TESTED']
        g.check(not gated, f'gmeasures_periodicity_gated_{G}', f'units with a periodicity status but no module recurrence: {len(gated)} {gated[:3]}')
        voc = [r.get(k) for r in F + B for k in ('e_recurrence_status', 'module_recurrence_status', 'module_periodicity_status') if r.get(k) not in MEAS_STATUS]
        nor = sum(1 for r in F for k in ('e_recurrence', 'module_recurrence', 'module_periodicity') if r[k + '_status'] != 'SUPPORTED' and not r[k + '_reason'])
        g.check(not voc and not nor, f'gmeasures_vocabulary_{G}', f'statuses outside evidence_status.STATUS: {len(voc)} {sorted(set(voc))[:3]}; non-SUPPORTED family statuses without a reason: {nor}')
        pf = os.path.join(a.rejoin or os.path.join(a.tree, 'rejoin'), f'feature_layers_{G}.tsv')
        if os.path.exists(pf):
            n = sum(1 for r in stream(pf) if r['layer'] == 'E_element'); m = LC.nrows(os.path.join(C, f'{G}_element_copies.tsv'))
            g.check(n == m, f'gmeasures_rejoin_copies_{G}', f'E_element feature rows {n} = copies of {G}_element_copies.tsv {m}')
        else: g.say('INFO', f'gmeasures_rejoin_copies_{G}', f'{pf} absent: rejoin not run after e_measures (checked when it exists)')
    g.done()


# ------------------------------------------------------------------------------------------------ gpromote (2026-11-29)
GP_MIN_POWER, GP_MAX_FALSE = 0.80, 0.05      # written here again on purpose (checked against evidence_status at the start of the gate)
PROMO_COLS = ['genome', 'object_type', 'object_id', 'library_id', 'motif', 'axis', 'evidence_status', 'method', 'method_key', 'method_validation', 'source_table', 'source_status_column']
# status column of fork/<G>/evidence_classes.tsv -> the check of evidence_validation_cells.tsv that validates it; evidence label -> its check
CLASS_STATUS_METHODS = {'module_support_status': 'FE1_module_test', 'compound_rescue_status': 'FE2_rescue_lane'}
LABEL_METHODS = {'compound_module': 'FE1_module_test'}
LIB_ENTRY_TYPES = ('primitive_motif', 'E_element', 'compound_module')
_RANK = {'VALIDATED': 0, 'PROVISIONAL': 1, 'FAILED_VALIDATION': 2}
# round F1f: tolerance of the comparison 'P of record = empirical P' in the tail check. It follows from how the scan WRITES the two values (P of record rounded to
# 4 decimals for the per-element tests and 5 for the joint test, empirical P to 6: half a unit of the 4th decimal = 5e-5, plus float slack). A property of the
# table format, not a statistical threshold and not a decided value: PROPOSAL (it must follow the rounding in e_compound_scan.py if that changes).
GP_P_WRITE_TOL = 5.1e-5


def label_parts(s_):
    """the labels a label cell holds: 'tie:a|b' -> a, b; also split on ';' and ',' (round F1f: a promoted label was matched as a whole, so 'tie:compound_module'
    and 'compound_module|x' passed the library check)"""
    return [x.strip() for x in re.split(r'[|;,]', (s_ or '').replace('tie:', '')) if x.strip()]


GRID_TABLE = 'E_periodicity_validation.tsv'; GRID_METHODS = ('E_MODREC_v1', 'E_MODPER_v1')      # round F1c: methods that are never VALIDATED without their cells in the grid table
# round F1c (review AUTH.F1FU.I010 no. 2): the four axes of the calibrated catalogue and the control cells that validate each one. Order and variant position:
# calibration/axis_validation.tsv of c4_calib_summary.py (axis order / variant_position). Stability (c4_sweep.py: block_stability.tsv) and guided agreement
# (c4_guided.py: guided/summary.tsv) have NO planted control table in the run: sweep = the same blocks under ten junction settings, guided = agreement of two
# reconstructions on priority / held-out loci with NEG- shuffled queries as hit counts; neither holds POS- cells with a known answer. So their method is looked
# up like any other (rows of axis_validation.tsv with axis = stability / guided, should a later calibration write them) and is PROVISIONAL until then: a stored
# SUPPORTED in stability_status / guided_status is never trusted, and no block is promoted on these axes.
CAT_AXES = (('order_status', 'E_ORDER_scan'), ('variant_position_status', 'E_VARIANT_scan'), ('stability_status', 'stability'), ('guided_status', 'guided'))


def revalidate(rows, key):
    """the gate's own per-cell rule on control rows with the columns kind / cell / called / n (key(row) = the method the row belongs to):
    every POS cell alone >= GP_MIN_POWER, every NEG category alone (rows of one label added) <= GP_MAX_FALSE; a missing or empty control
    set = PROVISIONAL. -> {key: (validation, [failing cells])}. A stored validation column is never read."""
    acc = collections.defaultdict(lambda: {'POS': collections.OrderedDict(), 'NEG': collections.OrderedDict()}); broken = collections.defaultdict(list)
    for r in rows:
        kd = r.get('kind')
        if kd not in ('POS', 'NEG'): continue
        k_ = key(r)
        try: c, n = float(r['called']), int(float(r['n']))
        except (ValueError, TypeError, KeyError): broken[k_].append(f'{kd} {r.get("cell")}: called / n not numbers'); acc[k_]; continue
        d = acc[k_][kd].setdefault(r['cell'], [0.0, 0]); d[0] += c; d[1] += n
    out = {}
    for k_, pn in acc.items():
        P_, N_ = pn['POS'], pn['NEG']
        if broken[k_]: out[k_] = ('PROVISIONAL', broken[k_]); continue
        if not P_ or not N_ or any(v[1] <= 0 for v in list(P_.values()) + list(N_.values())): out[k_] = ('PROVISIONAL', ['POS- or NEG- control set missing or empty']); continue
        bad = [f'POS- {c}: {v[0]:g}/{v[1]}' for c, v in P_.items() if v[0] / v[1] < GP_MIN_POWER] + [f'NEG- {c}: {v[0]:g}/{v[1]}' for c, v in N_.items() if v[0] / v[1] > GP_MAX_FALSE]
        out[k_] = ('FAILED_VALIDATION' if bad else 'VALIDATED', bad)
    return out


def _worse(M, k, v):
    """a method with several control tables is validated only when every table validates it: keep the worst"""
    if k not in M or _RANK[v[0]] > _RANK[M[k][0]]: M[k] = v
    elif _RANK[v[0]] == _RANK[M[k][0]] and v[1]: M[k] = (v[0], M[k][1] + v[1])


def run_methods(G, FR, C, EL):
    """{(method, key): (validation, failing)} of genome G, recomputed from EVERY control table of the run that names the method:
    fork/<G>/evidence_validation_cells.tsv (checks of fork_evidence, every micro-motif range); <G>_controls.tsv (E_REC_v1, key = motif);
    E_modrec_controls.tsv (E_MODREC_v1, E_MODPER_v1: the reference cells of e_measures.py); every table in the cell form of layers_common.CELL_COLS:
    E_periodicity_validation.tsv (statistic-level grids of both methods), ext79_validation.tsv (E_EXT79_v1, key = motif length; synthetic, holds for every genome), E_axes_validation.tsv;
    calibration/axis_validation.tsv (E_ORDER_scan, E_VARIANT_scan). Also returns the list of tables read."""
    M = {}; read = []
    p = os.path.join(FR, G, 'evidence_validation_cells.tsv'); rows = LC.rd(p)
    if rows:
        read.append(p)
        for (chk, mr), v in revalidate(rows, lambda r: (r['check'], r.get('micro_motif_range', ''))).items(): _worse(M, (chk, ''), (v[0], [f'range {mr}: {x}' for x in v[1]]))
    p = os.path.join(C, f'{G}_controls.tsv'); rows = LC.rd(p)
    if rows:
        read.append(p)
        for r in rows:
            try:
                pos, ns, nsc = int(r['POS_young_recovered_of_60']), int(r['NEG_shuffled_above_chance']), int(r['NEG_shuffled_clusters'])
                ok = pos / 60 >= GP_MIN_POWER and (nsc == 0 or ns / nsc <= GP_MAX_FALSE); v = ('VALIDATED' if ok else 'FAILED_VALIDATION', [] if ok else [f'POS- young {pos}/60, NEG- shuffled {ns}/{nsc}'])
            except (KeyError, ValueError, TypeError): v = ('PROVISIONAL', ['motif controls absent'])
            _worse(M, ('E_REC_v1', r['motif']), v)
    p = os.path.join(EL, 'E_modrec_controls.tsv'); rows = LC.rd(p)
    if rows:
        read.append(p)
        for meth, col, jit in (('E_MODREC_v1', 'modrec_call', ('0', '2', '5')), ('E_MODPER_v1', 'periodic_call', ('0',))):
            cells = []
            for r in rows:
                if r['control'] == 'POS':
                    if r['planted_copies'] in ('10', '20') and r['jitter_units'] in jit and float(r['loss'] or 0) == 0.0:
                        cells.append(dict(kind='POS', cell=f"n={r['planted_copies']} jitter={r['jitter_units']} elements={r['elements_per_module']}", called=1 if r.get(col) == 'yes' else 0, n=1))
                else: cells.append(dict(kind='NEG', cell=r['control'], called=1 if r.get(col) == 'yes' else 0, n=1))
            for _, v in revalidate(cells, lambda r: meth).items(): _worse(M, (meth, ''), v)
    grid_seen = set()
    for p, gcol in ((os.path.join(EL, GRID_TABLE), False), (os.path.join(C, 'ext79_validation.tsv'), False), (os.path.join(EL, 'E_axes_validation.tsv'), False)):
        rows = [r for r in LC.rd(p) if not gcol or r.get('genome', G) in (G, '')]
        if rows:
            read.append(p)
            for k_, v in revalidate(rows, lambda r: (r['method'], r.get('method_key', ''))).items():
                _worse(M, k_, v)
                if os.path.basename(p) == GRID_TABLE and k_[0] in GRID_METHODS:
                    # round F1e (review round 2, D2): promotion reads key '' of a module method, so the grid result under EVERY method_key goes into key '' (worst over
                    # keys): failing cells filed under another key block the method (before, they left key '' on the sequence-level cells and the module promoted)
                    grid_seen.add(k_[0])
            if os.path.basename(p) == GRID_TABLE:
                # round F1f (review round 3, D2' and D3'). NO pooling across keys and no adding of rows: every row (method, method_key, cell) of a module method is
                # judged ALONE (POS- >= GP_MIN_POWER, NEG- <= GP_MAX_FALSE) and the worst result goes to the method (round F1e added the rows of one cell label over
                # the keys, so a failing row was diluted by the passing key-'' row: 2/20 + 0/20 = 2/40). A (method, method_key, kind, cell) that occurs more than
                # once is a malformed table (the writer writes each once): PROVISIONAL with the reason, never summed.
                for meth in GRID_METHODS:
                    seen_ = collections.Counter(); badrow = []
                    for r in rows:
                        if r.get('method') != meth or r.get('kind') not in ('POS', 'NEG'): continue
                        seen_[(r.get('method_key', ''), r['kind'], r.get('cell', ''))] += 1
                        try: c_, n_ = float(r['called']), int(float(r['n']))
                        except (ValueError, TypeError, KeyError): c_, n_ = 0.0, 0
                        if n_ <= 0: _worse(M, (meth, ''), ('PROVISIONAL', [f"grid row {r['kind']} {r.get('cell')} [key '{r.get('method_key', '')}']: called / n not usable"]))
                        elif (c_ / n_ < GP_MIN_POWER) if r['kind'] == 'POS' else (c_ / n_ > GP_MAX_FALSE): badrow.append(f"{r['kind']}- {r.get('cell')} [key '{r.get('method_key', '')}']: {c_:g}/{n_}")
                    if badrow: _worse(M, (meth, ''), ('FAILED_VALIDATION', [f'grid row alone: {x}' for x in badrow]))
                    dup = [k for k, v in seen_.items() if v > 1]
                    if dup: _worse(M, (meth, ''), ('PROVISIONAL', [f"{GRID_TABLE} is malformed: {len(dup)} (method_key, kind, cell) of {meth} occur more than once, e.g. key '{dup[0][0]}' {dup[0][1]} {dup[0][2]} (rows are never added)"]))
            if os.path.basename(p) == GRID_TABLE:
                # round F1e (D3; PROPOSAL rule, e_measures.grid_design_ok): a grid validates a module method only when the table holds EVERY cell of the default design
                # (e_measures.grid_design_cells: the same kind POS / REPORTED / NEG and the same cell label) with at least GRID_DEFAULT_REPS arrays each. A smaller
                # table (--grid-quick, --grid-reps 1, rows removed, a POS- cell relabelled REPORTED) leaves the method at most PROVISIONAL, with the reason.
                import e_measures as EMS_
                need = EMS_.grid_design_cells(EMS_.GRID_DEFAULT); have = collections.defaultdict(int)
                for r in rows:
                    try: have[(r['method'], r['kind'], r['cell'])] = max(have[(r['method'], r['kind'], r['cell'])], int(float(r['n'])))      # round F1f: the largest single row, never a sum (D3')
                    except (ValueError, TypeError, KeyError): pass
                for meth in GRID_METHODS:
                    miss = [c for c in sorted(need[meth]) if have.get((meth,) + c, 0) < EMS_.GRID_DEFAULT_REPS]
                    if miss: _worse(M, (meth, ''), ('PROVISIONAL', [f"{GRID_TABLE} is not the default grid design '{EMS_.GRID_DEFAULT}' with >= {EMS_.GRID_DEFAULT_REPS} arrays per cell (PROPOSAL rule): {len(miss)} of {len(need[meth])} cells of {meth} absent or with fewer arrays, e.g. {miss[0][0]} {miss[0][1]}"]))
    # round F1c (review AUTH.F1FU.I010 no. 1): the two module methods need BOTH control sets. Without counted cells of the method in the grid table (table
    # absent after e_measures --grid-reps 0, emptied, or holding other methods only) the method is at most PROVISIONAL here, whatever the sequence-level
    # cells say; e_measures.validations_in_force() writes the same, so writer and gate agree and no module is promoted.
    for meth in GRID_METHODS:
        if meth not in grid_seen: _worse(M, (meth, ''), ('PROVISIONAL', [f'{GRID_TABLE} absent or without POS- / NEG- cells of {meth}: the statistic-level grid is required (sequence-level cells alone never validate)']))
    p = os.path.join(C, 'calibration', 'axis_validation.tsv'); rows = [r for r in LC.rd(p) if r.get('calibration_genome') == G]
    if rows:
        read.append(p)
        mk = lambda ax: ('E_ORDER_scan' if ax == 'order' else 'E_VARIANT_scan' if ax == 'variant_position' else ax, '')
        for ax, v in revalidate(rows, lambda r: r['axis']).items(): _worse(M, mk(ax), v)
        # round F1d: the fitted tail P is not conservative, so an axis of the scan is VALIDATED only when its cells ALSO validate counted on empirical P alone
        # (column called_empirical_only of c4_calib_summary.py). No such column, or a blank count: PROVISIONAL (it cannot be shown that the tail does not decide).
        for ax in ('order', 'variant_position'):
            rx = [r for r in rows if r['axis'] == ax]
            if not rx: continue
            if any(r.get('called_empirical_only') in ('', None) for r in rx if r.get('kind') in ('POS', 'NEG')): _worse(M, mk(ax), ('PROVISIONAL', ['axis_validation.tsv has no empirical-only count for every cell of the axis: the validation of record may rest on fitted tail P']))
            else:
                for _, v in revalidate([dict(r, called=r['called_empirical_only']) for r in rx], lambda r: ax).items(): _worse(M, mk(ax), (v[0], [f'on empirical P alone: {x}' for x in v[1]]))
    return M, read


def gpromote(a):
    """gpromote (2026-11-29; author: 'do not promote failed or unvalidated evidence into the authoritative catalogue'). The gate RECOMPUTES
    every validation from the control cells of the run (run_methods / revalidate); a stored flag is compared with it, never trusted.
    (0) the limits written here = evidence_status.MIN_POWER / MAX_FALSE;
    (1) a stored method validation (E_measures_family / _block, promoted tables) that differs from the recomputed one = FAIL;
    (2) every row of a promoted table (E_promoted.tsv and every --promoted table; columns PROMO_COLS): evidence_status is SUPPORTED, its
        method (with its key: motif, motif length) is VALIDATED by recomputation, and the row of its source table carries SUPPORTED in the
        named status column (a row copied in from elsewhere has no such source row);
    (3) E library of record = rows of E_library.tsv with promotion_state PROMOTED: an E_element needs e_recurrence SUPPORTED + E_REC_v1 of its
        motif VALIDATED; a compound_module needs that AND module_recurrence SUPPORTED + E_MODREC_v1 VALIDATED; a 7-9 bp motif needs
        E_EXT79_v1 of its length VALIDATED; entry types outside the three known ones, junction-candidate ids, and a status cell SUPPORTED
        that the measure tables or the controls do not back = FAIL; a library without the promotion_state column = FAIL;
    (4) fork lanes: a class with module_support_status / compound_rescue_status = SUPPORTED while check FE1_module_test / FE2_rescue_lane is
        not VALIDATED = FAIL; a catalogue label (satlib_labels: evidence_label_promoted of class_labels.tsv and families_labelled.tsv) that
        carries a label whose check is not VALIDATED (compound_module <- FE1_module_test) = FAIL; a rescue-lane class in a promoted table = FAIL;
    (5) calibrated catalogue (when present): promoted_class is CONFIRMED only where the class is CONFIRMED, all four axis statuses are SUPPORTED AND the
        method of each axis is VALIDATED by recomputation on its control cells (CAT_AXES; stability and guided agreement have no control table, so they are
        PROVISIONAL and nothing is promoted on them); an axis status cell SUPPORTED without a validated control = FAIL (round F1c);
    (6) readers (round F1c): status_calibrated_promoted of E_library.tsv / status_calibrated_block_promoted of E_modules_tested.tsv say CONFIRMED only for
        blocks that pass (5); when the rejoin has run, its promoted columns equal the gated sources.
    The module methods E_MODREC_v1 / E_MODPER_v1 are at most PROVISIONAL without their cells in E_periodicity_validation.tsv (run_methods).
    (7) tail P (round F1d): the order / variant axes of the scan validate only when their cells also validate on empirical P alone (run_methods); a catalogue axis
        SUPPORTED, or a block promoted, on a call that only the fitted tail P passes (recomputed from <G>_tests.tsv and calibration.tsv) = FAIL (gpromote_catalogue_tail).
    A run with NOTHING promoted passes (that is the honest state while a method fails its controls).
    LIMIT (round F1f): the gate is a CONSISTENCY check of the run's own tables against each other and against its control cells, not a tamper-proof seal: tables
    edited consistently by hand (P and empirical P together, a raised n, edited pooled NEG- tables, edited range constants) are not detected."""
    import evidence_status as ES_
    g = Gate(a.tree, 'gpromote'); T = a.tree; EL = a.elib or os.path.join(T, 'epath', 'library'); C = a.compounds or os.path.join(T, 'epath', 'compounds'); FR = a.fork_root or os.path.join(T, 'fork')
    LB = a.labels or os.path.join(T, 'satlib_labels')
    g.check(GP_MIN_POWER == ES_.MIN_POWER and GP_MAX_FALSE == ES_.MAX_FALSE, 'gpromote_limits', f'POS- cell >= {GP_MIN_POWER}, NEG- category <= {GP_MAX_FALSE} (evidence_status: {ES_.MIN_POWER}, {ES_.MAX_FALSE})')
    import satlib_labels as SL_
    g.check(set(LABEL_METHODS) == set(LC.PROMOTION_CHECKED_LABELS) == set(SL_.LABEL_CHECK) and all(SL_.LABEL_CHECK[k] == v for k, v in LABEL_METHODS.items()), 'gpromote_label_maps',
            f'labels that need a validated check: gate {sorted(LABEL_METHODS.items())}, satlib_labels {sorted(SL_.LABEL_CHECK.items())}, readers (layers_common) {sorted(LC.PROMOTION_CHECKED_LABELS)}')
    ptabs = [os.path.join(EL, 'E_promoted.tsv')] + [p for p in (a.promoted or '').split(',') if p]
    if not os.path.exists(ptabs[0]): g.check(False, 'gpromote_tables', f'{ptabs[0]} missing (stage e_measures writes it, also when nothing is promoted)'); g.done()
    PR = []
    for p in ptabs:
        miss = [c for c in PROMO_COLS if c not in LC.header(p)] if os.path.exists(p) else PROMO_COLS
        g.check(not miss, f'gpromote_columns_{os.path.basename(p)}', f'{p}: columns missing {miss or "none"}')
        if not miss: PR += [dict(r, _table=os.path.basename(p)) for r in LC.rd(p)]
    fam = LC.rd(os.path.join(EL, 'E_measures_family.tsv')); blk = LC.rd(os.path.join(EL, 'E_measures_block.tsv')); lib = LC.rd(os.path.join(EL, 'E_library.tsv'))
    jc = {r['junction_candidate_id'] for r in LC.rd(os.path.join(EL, 'E_junction_candidates.tsv'))} | {r['junction_homology_group'] for r in LC.rd(os.path.join(EL, 'E_junction_groups.tsv'))}
    for G in a.genomes:
        M, read = run_methods(G, FR, C, EL); val = lambda m, k='': M.get((m, k), ('PROVISIONAL', ['no control table of this run names the method']))
        ok_ = lambda m, k='': val(m, k)[0] == 'VALIDATED'
        g.say('INFO', f'gpromote_methods_{G}', f'{len(read)} control tables read; ' + ' | '.join(f"{m}{'[' + k + ']' if k else ''}: {v[0]}" + (f" ({'; '.join(v[1][:2])}{' ...' if len(v[1]) > 2 else ''})" if v[1] else '') for (m, k), v in sorted(M.items())))
        F = {r['element']: r for r in fam if r['genome'] == G}; B = {f"{r['element']}|b{r['block']}": r for r in blk if r['genome'] == G}
        cls = LC.rd(os.path.join(FR, G, 'evidence_classes.tsv')); CL = {f"{r['set']}|{r['array_id']}|{r['monomer_class']}": r for r in cls}
        SRC = {'E_measures_family.tsv': F, 'E_measures_block.tsv': B, 'evidence_classes.tsv': CL}
        # (1) stored validations against the recomputed ones
        dif = []
        for r in list(F.values()) + list(B.values()):
            for col, m, k in (('method_validation_e_recurrence', 'E_REC_v1', r['motif']), ('method_validation_module_recurrence', 'E_MODREC_v1', ''), ('method_validation_module_periodicity', 'E_MODPER_v1', '')):
                if r.get(col) and r[col] != val(m, k)[0] and not (col.endswith('e_recurrence') and int(r.get('copies') or 3) < 3): dif.append(f"{r['element']} {col} {r[col]} / recomputed {val(m, k)[0]}")
        for r in PR:
            if r['genome'] == G and r['method_validation'] != val(r['method'], r['method_key'])[0]: dif.append(f"{r['_table']} {r['object_id']} {r['method']} stored {r['method_validation']} / recomputed {val(r['method'], r['method_key'])[0]}")
        g.check(not dif, f'gpromote_stored_validation_{G}', f'stored method validations that differ from the recomputation on the control cells: {len(dif)} {dif[:3]}')
        # (2) the promoted rows
        bad = []; resc = {k for k, r in CL.items() if r.get('compound_screen') == 'rescue_lane_share_lt_0p50'}
        ext_ok = lambda motif: not (7 <= len(motif or '') <= 9) or ok_('E_EXT79_v1', str(len(motif)))
        for r in PR:
            if r['genome'] != G: continue
            why = []
            if r['evidence_status'] != 'SUPPORTED': why.append(f"status {r['evidence_status']}")
            if not ok_(r['method'], r['method_key']): why.append(f"method {r['method']}{'[' + r['method_key'] + ']' if r['method_key'] else ''} {val(r['method'], r['method_key'])[0]}")
            s = SRC.get(r['source_table'], {}).get(r['object_id'])
            if s is None: why.append(f"no row {r['object_id']} in {r['source_table'] or '(no source table named)'}")
            elif s.get(r['source_status_column']) != 'SUPPORTED': why.append(f"source {r['source_table']}.{r['source_status_column']} = {s.get(r['source_status_column'])}")
            if not ext_ok(r.get('motif', '')): why.append(f"motif of {len(r['motif'])} bp: extension E_EXT79_v1[{len(r['motif'])}] {val('E_EXT79_v1', str(len(r['motif'])))[0]}")
            if r['object_id'] in jc or r['library_id'] in jc: why.append('junction candidate (never an E family without its own recurrence validation)')
            if r['object_id'] in resc: why.append('class of the low-share rescue lane (never promoted)')
            if why: bad.append(f"{r['_table']} {r['object_id']} {r['axis']}: " + ', '.join(why))
        n = sum(1 for r in PR if r['genome'] == G)
        g.check(not bad, f'gpromote_rows_{G}', f'{n} promoted rows; not SUPPORTED, method not VALIDATED by recomputation, without a SUPPORTED source row, or of a candidate lane: {len(bad)}' + (': ' + ' || '.join(bad[:4]) if bad else ''))
        # (3) the E library of record
        L = [r for r in lib if r['genome'] == G]; bad = []; nprom = 0
        if L and 'promotion_state' not in L[0]: g.check(False, f'gpromote_library_{G}', 'E_library.tsv has no promotion_state column (stage e_measures)'); L = []
        for r in L:
            e = r.get('scan_name', ''); f = F.get(e, {}); t = r['entry_type']; mot = r.get('motif', '')
            if t not in LIB_ENTRY_TYPES: bad.append(f"{r['library_id']}: entry type {t}"); continue
            if r['library_id'] in jc: bad.append(f"{r['library_id']}: junction candidate id in the library")
            sup_e = f.get('e_recurrence_status') == 'SUPPORTED' and ok_('E_REC_v1', mot); sup_m = f.get('module_recurrence_status') == 'SUPPORTED' and ok_('E_MODREC_v1'); sup_p = f.get('module_periodicity_status') == 'SUPPORTED' and ok_('E_MODPER_v1')
            for col, s in (('e_recurrence_status', sup_e), ('module_recurrence_status', sup_m), ('module_periodicity_status', sup_p)):
                if r.get(col) == 'SUPPORTED' and not s: bad.append(f"{r['library_id']}: {col} SUPPORTED, not backed (measure table {f.get(col, 'no row')}, controls recomputed)")
            if r['promotion_state'] == 'PROMOTED':
                nprom += 1; need = t != 'primitive_motif' and sup_e and (t == 'E_element' or sup_m) and ext_ok(mot)
                if not need: bad.append(f"{r['library_id']} ({t}): PROMOTED, but e_recurrence {f.get('e_recurrence_status', 'no row')} / E_REC_v1[{mot}] {val('E_REC_v1', mot)[0]}" + (f", module_recurrence {f.get('module_recurrence_status')} / E_MODREC_v1 {val('E_MODREC_v1')[0]}" if t == 'compound_module' else '')
                                         + ('' if ext_ok(mot) else f", E_EXT79_v1[{len(mot)}] {val('E_EXT79_v1', str(len(mot)))[0]}"))
        if L or not lib: g.check(not bad, f'gpromote_library_{G}', f'{len(L)} rows of E_library.tsv, {nprom} PROMOTED (the library of record); rows that are promoted or SUPPORTED without backing, or of a candidate type: {len(bad)}' + (': ' + ' || '.join(bad[:4]) if bad else ''))
        # (4) fork lanes and catalogue labels
        bad = [f"{k}: {col} SUPPORTED, check {m} {val(m)[0]}" for k, r in CL.items() for col, m in CLASS_STATUS_METHODS.items() if r.get(col) == 'SUPPORTED' and not ok_(m)]
        g.check(not bad, f'gpromote_fork_status_{G}', f'{len(CL)} classes of evidence_classes.tsv; SUPPORTED in a lane whose check is not VALIDATED ({", ".join(f"{m} {val(m)[0]}" for m in sorted(set(CLASS_STATUS_METHODS.values())))}): {len(bad)} {bad[:3]}')
        bad = []; nlab = 0; nocol = []
        for f_ in ('class_labels.tsv', 'families_labelled.tsv'):
            rows = LC.rd(os.path.join(LB, G, f_))
            if rows and 'evidence_label_promoted' not in rows[0]: nocol.append(f_); continue
            for r in rows:
                nlab += 1
                for lab in r['evidence_label_promoted'].replace('tie:', '').split('|'):
                    if lab in LABEL_METHODS and not ok_(LABEL_METHODS[lab]): bad.append(f"{f_} {r.get('family', '')} {r.get('monomer_class', '')}: label {lab}, check {LABEL_METHODS[lab]} {val(LABEL_METHODS[lab])[0]}")
        if nlab or nocol: g.check(not bad and not nocol, f'gpromote_labels_{G}', f'{nlab} catalogue label rows (satlib_labels); tables without the column evidence_label_promoted: {nocol or "none"}; promoted labels whose check is not VALIDATED: {len(bad)} {bad[:3]}')
        else: g.say('INFO', f'gpromote_labels_{G}', f'{LB}/{G}: no label table (stage satlib_labels not run): checked when it exists')
        # (5) calibrated catalogue
        cat = [r for r in LC.rd(os.path.join(C, 'catalogue', 'catalogue_all.tsv')) if r['genome'] == G]
        if cat and 'promoted_class' in cat[0]:
            # every axis is recomputed from its control cells (CAT_AXES); a stored status word alone never promotes, and a stored SUPPORTED that no validated control backs is itself a FAIL
            axv = '; '.join(f"{c[:-7]}: {val(m)[0]}" + (f" ({val(m)[1][0]})" if val(m)[0] != 'VALIDATED' and val(m)[1] else '') for c, m in CAT_AXES)
            bad = [f"{r['motif']} block {r['block']}" for r in cat if r['promoted_class'] == 'CONFIRMED' and not (r['class'] == 'CONFIRMED' and all(r.get(c) == 'SUPPORTED' and ok_(m) for c, m in CAT_AXES))]
            unb = [f"{r['motif']} block {r['block']} {c}" for r in cat for c, m in CAT_AXES if r.get(c) == 'SUPPORTED' and not ok_(m)]
            # round F1d: a call that holds only through a fitted tail P is never SUPPORTED and never promoted. Recomputed here from the scan table: the P kind and
            # the empirical P of the test the block used (<G>_tests.tsv: joint test, else the per-element one) against the calibrated cut of record
            # (calibration/calibration.tsv). The stored column tail_P_decides is compared, never trusted: a block that says 'no' while its tail P passes and its
            # empirical P does not = FAIL. A SUPPORTED axis whose test row, kind or empirical P cannot be read = FAIL (not shown that the tail does not decide).
            # round F1e (review round 2): D4 the gate applies the WRITER's rule (c4_calib_summary.py): the call of record = P <= the cut of record, the call on the
            # empirical P alone = empirical P <= the cut recomputed on the EMPIRICAL P of the NEG- tests; the tail decides when the two calls differ. Both cuts are
            # recomputed here from the pooled NEG- tables (calibration/neg_files_used.tsv; _tau = the rule of the writer, written again); a stored cut that differs
            # = FAIL. D1 the stored kind is not trusted: a P that is not read from a tail must EQUAL its empirical P, and a tail P must not exceed it.
            tst = {(r['motif'], r['block']): r for r in LC.rd(os.path.join(C, f'{G}_tests.tsv'))}; ccut = {r['test']: r.get('calibrated_cut_rawP', '') for r in LC.rd(os.path.join(C, 'calibration', 'calibration.tsv')) if r.get('genome') == G}
            TCOL = {'order_status': ('order', 'P_joint_order', 'P_order'), 'variant_position_status': ('variant', 'P_joint_variant_order', 'P_variant_order')}
            negr = [r for u in LC.rd(os.path.join(C, 'calibration', 'neg_files_used.tsv')) if u.get('genome') == G and u.get('decision') == 'pooled' for r in LC.rd(os.path.join(C, 'calibration', u['file']))]
            def _num(x):
                try: return float(x)
                except (TypeError, ValueError): return None
            def _tau(vals):
                v = sorted(vals); best = 0.0
                for t_ in sorted(set(v + [0.05, 0.04, 0.03, 0.025, 0.02, 0.015, 0.01, 0.005, 0.002, 0.001])):
                    if t_ <= 0.05 and v and sum(1 for x in v if x <= t_) / len(v) <= 0.05: best = max(best, t_)
                return best
            CUT = {}; cutbad = []
            for nm, pc_ in (('order', 'P_joint_order'), ('variant', 'P_joint_variant')):
                pr_ = [(_num(r.get(pc_)), _num(r.get(pc_ + '_empirical'))) for r in negr]; pr_ = [x for x in pr_ if x[0] is not None]
                cr_ = _tau([x[0] for x in pr_]) if pr_ else None; ce_ = _tau([x[1] for x in pr_]) if pr_ and all(x[1] is not None for x in pr_) else None; CUT[nm] = (cr_, ce_)
                if cr_ is not None and (_num(ccut.get(nm)) is None or abs(_num(ccut.get(nm)) - cr_) > 5.1e-6): cutbad.append(f"{nm}: calibration.tsv {ccut.get(nm, 'absent')} / recomputed on the pooled NEG- tests {cr_:.5f}")
            TOL = GP_P_WRITE_TOL
            def tail_state(r, c):
                nm, pj, pp = TCOL[c]; t = tst.get((r['motif'], r['block'])); cr_, ce_ = CUT[nm]
                if t is None: return 'unknown: no row in the tests table'
                if cr_ is None or ce_ is None: return 'unknown: no pooled NEG- table with an empirical P for every test (the empirical-only cut cannot be recomputed)'
                col = pj if t.get(pj) else pp; kind, pe, p = t.get(col + '_how', ''), _num(t.get(col + '_empirical', '')), _num(t.get(col, ''))
                if not kind or pe is None or p is None: return 'unknown: no P, kind or empirical P for the test'
                if not kind.startswith(LC.TAIL_KIND) and abs(p - pe) > TOL: return f'kind {kind} but P {p:g} differs from the empirical P {pe:g} (a P that is not a tail P equals its empirical P)'
                if kind.startswith(LC.TAIL_KIND) and p > pe + TOL: return f'tail P {p:g} above the empirical P {pe:g}'
                return 'no' if (p <= cr_) == (pe <= ce_) else f'yes: P {p:g} against the cut of record {cr_:g} and empirical P {pe:g} against the empirical-only cut {ce_:g} give different calls'
            tailb = []
            for r in cat:
                for c in TCOL:
                    if r.get(c) != 'SUPPORTED' and r['promoted_class'] != 'CONFIRMED': continue
                    ts = tail_state(r, c); stored = r.get('tail_P_decides')
                    if ts != 'no': tailb.append(f"{r['motif']} block {r['block']} {c[:-7]}: tail P decides ({ts}, recomputed from {G}_tests.tsv)")
                    elif not (_num(tst[(r['motif'], r['block'])].get((TCOL[c][1] if tst[(r['motif'], r['block'])].get(TCOL[c][1]) else TCOL[c][2]) + '_empirical')) <= CUT[TCOL[c][0]][1]): tailb.append(f"{r['motif']} block {r['block']} {c[:-7]}: SUPPORTED / promoted although neither P passes its cut")
                    elif stored is None or c[:-7] in stored.replace('unknown:', '').split(';'): tailb.append(f"{r['motif']} block {r['block']} {c[:-7]}: tail_P_decides = {stored if stored is not None else 'column absent'} in the catalogue")
            tailb += [f'calibrated cut {x}' for x in cutbad]
            g.check(not tailb, f'gpromote_catalogue_tail_{G}', f'axes SUPPORTED or blocks promoted on a call that a fitted tail P decides, or whose P kind / empirical P cannot be read: {len(tailb)} {tailb[:3]} '
                    f'(blocks with tail_P_decides other than no, kept as SUPPORTED_PROVISIONAL or lower: {sum(1 for r in cat if r.get("tail_P_decides") not in ("no", None))})')
            g.check(not bad and not unb, f'gpromote_catalogue_{G}', f'{len(cat)} catalogue blocks, promoted_class CONFIRMED {sum(1 for r in cat if r["promoted_class"] == "CONFIRMED")}; promoted without four SUPPORTED axes of methods VALIDATED by recomputation: {len(bad)} {bad[:3]}; '
                    f'axis status cells SUPPORTED without a validated control: {len(unb)} {unb[:3]}; axis methods recomputed: {axv}')
        elif cat: g.check(False, f'gpromote_catalogue_{G}', 'catalogue_all.tsv has no promoted_class column (stage e_catalogue)')
        else: g.say('INFO', f'gpromote_catalogue_{G}', 'no calibrated catalogue for this genome: checked when it exists')
        # (6) readers of the promoted view (round F1c): what e_library.py and rejoin_layers.py carry as PROMOTED must be backed by what (3), (4) and (5) accept
        okb = {(r['motif'], r['block']) for r in cat if r.get('promoted_class') == 'CONFIRMED' and r['class'] == 'CONFIRMED' and all(r.get(c) == 'SUPPORTED' and ok_(m) for c, m in CAT_AXES)}
        mods = [r for r in LC.rd(os.path.join(EL, 'E_modules_tested.tsv')) if r['genome'] == G]; blocks_of = collections.defaultdict(set)
        for r in mods: blocks_of[r['E_scan_name']].add((r['motif'], r['block']))
        bad = [f"E_modules_tested {r['module_id']}" for r in mods if r.get('status_calibrated_block_promoted') == 'CONFIRMED' and (r['motif'], r['block']) not in okb]
        bad += [f"E_library {r['library_id']}" for r in lib if r['genome'] == G and r.get('status_calibrated_promoted') == 'CONFIRMED' and not (blocks_of.get(r.get('scan_name', ''), set()) & okb)]
        nocol = [f_ for f_, rows_, c in (('E_library.tsv', [r for r in lib if r['genome'] == G], 'status_calibrated_promoted'), ('E_modules_tested.tsv', mods, 'status_calibrated_block_promoted')) if rows_ and c not in rows_[0]]
        # round F1e (review round 2: e_library.py L256 / L277): the library label compound_module comes from the raw result of the regular-spacing test. The observed
        # label stays; the PROMOTED label (column evidence_label_promoted of e_measures.py, and the tokens of the FASTA headers) may say compound_module only for a
        # PROMOTED entry whose periodicity is SUPPORTED by E_MODPER_v1 VALIDATED by recomputation; the FASTA header of every entry repeats the table.
        LG = [r for r in lib if r['genome'] == G]
        if LG and 'evidence_label' in LG[0] and 'evidence_label_promoted' not in LG[0]: nocol.append('E_library.tsv (evidence_label_promoted; stage e_measures older than round F1e)')
        for r in LG:
            if any(x in LABEL_METHODS for x in label_parts(r.get('evidence_label_promoted'))):      # round F1f: every part of the cell (tie:a|b, a|b, a;b)
                f_ = F.get(r.get('scan_name', ''), {})
                if not (r.get('promotion_state') == 'PROMOTED' and f_.get('module_periodicity_status') == 'SUPPORTED' and ok_('E_MODPER_v1')):
                    bad.append(f"E_library {r['library_id']}: promoted label {r['evidence_label_promoted']}, entry {r.get('promotion_state')}, periodicity {f_.get('module_periodicity_status', 'no row')}, E_MODPER_v1 {val('E_MODPER_v1')[0]}")
        pfa = os.path.join(EL, 'E_library.fa')
        if os.path.exists(pfa):
            hd_ = {}
            for l in open(pfa, encoding='utf-8'):
                if l.startswith('>'): x_ = l[1:].rstrip('\n').split(' '); hd_[x_[0]] = dict(t.split('=', 1) for t in x_[1:] if '=' in t)
            for r in LG:
                h_ = hd_.get(r['library_id'])
                if h_ is None: continue      # an entry without a sequence has no FASTA record
                want_ = (r.get('promotion_state', ''), (r.get('evidence_label_promoted', '') or '').replace(' ', '_'))
                if (h_.get('promotion_state'), h_.get('evidence_label_promoted')) != want_: bad.append(f"E_library.fa {r['library_id']}: header says promotion_state={h_.get('promotion_state')} evidence_label_promoted={h_.get('evidence_label_promoted')}, the table {want_}")
        elif any(r.get('sequence') for r in LG): bad.append('E_library.fa absent although the library table holds sequences')
        g.check(not bad and not nocol, f'gpromote_readers_library_{G}', f'{len(mods)} tested module rows, {sum(1 for r in lib if r["genome"] == G)} library rows; tables without their promoted catalogue column (stage e_library older than round F1c): {nocol or "none"}; '
                f'CONFIRMED in a promoted column without a catalogue block that passes the catalogue check: {len(bad)} {bad[:3]}')
        pf = os.path.join(a.rejoin or os.path.join(T, 'rejoin'), f'feature_layers_{G}.tsv')
        if os.path.exists(pf):
            hd = LC.header(pf); PL = {r['library_id'] for r in lib if r['genome'] == G and r.get('promotion_state') == 'PROMOTED'}; okid = {f'{G}_{m}_b{b}' for m, b in okb}; bad = []; n = collections.Counter()
            if 'evidence_label_promoted' not in hd or 'promotion_state' not in hd: g.check(False, f'gpromote_readers_rejoin_{G}', f'{pf} has no promoted columns (stage rejoin older than round F1c): rerun the rejoin')
            else:
                for r in stream(pf):
                    ly = r['layer']
                    if ly in ('class_segment', 'monomer_run'):
                        for lab in r['evidence_label_promoted'].replace('tie:', '').split('|'):
                            if lab in LABEL_METHODS:
                                n['promoted checked labels'] += 1
                                if not ok_(LABEL_METHODS[lab]): bad.append(f"{ly} {r['feature_id']}: label {lab}, check {LABEL_METHODS[lab]} {val(LABEL_METHODS[lab])[0]}")
                    elif r['promotion_state'] == 'PROMOTED':
                        n['PROMOTED E rows'] += 1
                        if ly not in ('E_element', 'compound_module') or r['library_id'] not in PL: bad.append(f"{ly} {r['feature_id']}: PROMOTED, library entry {r['library_id'] or '(none)'} is not PROMOTED in E_library.tsv")
                    elif r['promotion_state'] == 'CONFIRMED':
                        n['CONFIRMED blocks'] += 1
                        if ly != 'compound_block' or r['feature_id'] not in okid: bad.append(f"{ly} {r['feature_id']}: promoted_class CONFIRMED, block does not pass the catalogue check")
                g.check(not bad, f'gpromote_readers_rejoin_{G}', f'feature_layers_{G}.tsv: {dict(n) or "nothing carried as promoted"}; promoted values not backed by the gated sources: {len(bad)} {bad[:3]}')
        else: g.say('INFO', f'gpromote_readers_rejoin_{G}', f'{pf} absent: stage rejoin runs after this gate; its promoted columns are checked when the gate runs again (stage gfinal)')
    g.done()


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0]); ap.add_argument('gate', choices=['gseeds', 'grejoin', 'gmeasures', 'gpromote']); ap.add_argument('--elib', default='')
    ap.add_argument('--labels', default='', help='gpromote: folder of satlib_labels (default <tree>/satlib_labels)'); ap.add_argument('--promoted', default='', help='gpromote: more promoted tables (comma-separated; columns PROMO_COLS)')
    ap.add_argument('--tree', default=None); ap.add_argument('--genome')
    for k in ('fork-root', 'seeds-root', 'compounds', 'sets-root', 'rejoin', 'fasta'): ap.add_argument('--' + k, default='')
    ap.add_argument('--sample', type=int, default=100); ap.add_argument('--spot', type=int, default=300); ap.add_argument('--pad', type=int, default=500)
    a = ap.parse_args(); a.tree = P(a.tree or sc5.run_root()); a.genomes = [a.genome] if a.genome else sc5.genomes()
    globals()[a.gate](a)
