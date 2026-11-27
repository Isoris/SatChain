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
usage: gates_layers.py gseeds|grejoin|gmeasures [--elib <dir>] [--tree <run root>] [--genome G] [--fork-root <dir>] [--seeds-root <dir>] [--compounds <dir>] [--sets-root <dir>]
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
    PMAX = sizerule.micro_motif_max()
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


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0]); ap.add_argument('gate', choices=['gseeds', 'grejoin', 'gmeasures']); ap.add_argument('--elib', default='')
    ap.add_argument('--tree', default=None); ap.add_argument('--genome')
    for k in ('fork-root', 'seeds-root', 'compounds', 'sets-root', 'rejoin', 'fasta'): ap.add_argument('--' + k, default='')
    ap.add_argument('--sample', type=int, default=100); ap.add_argument('--spot', type=int, default=300); ap.add_argument('--pad', type=int, default=500)
    a = ap.parse_args(); a.tree = P(a.tree or sc5.run_root()); a.genomes = [a.genome] if a.genome else sc5.genomes()
    globals()[a.gate](a)
