#!/usr/bin/env python3
"""locus_join.py (SatChain v5.0; NEW 2026-11-30, lane WIRING; recheck S2: "no locus ids anywhere in the run x family and E tables"):
the locus ids of the merge (merge/locus_objects.tsv, written by locus_table.py) joined into the run x satDNA and E tables of
run_family_tables.py. Nothing is recomputed and no table of another stage is rewritten: every joined table is a NEW file with the rows
of its source in the same order and two columns added at the end (locus_id, locus_join).

KEY  genome + layer + object id of locus_objects.tsv (object_id = feature_id of the rejoin table, which run_family_tables.py carries as
     run_id / E_copy_id / span_id). Coordinates are never re-clustered here: the locus of an object is the one locus_table.py gave it.
  run_id     layer monomer_run       (a forming layer: every run has a locus)
  E_copy_id  layer E_element         (attached to the ONE locus it overlaps most, or 'none')
  span_id    layer compound_module   (the same rule)
locus_join  joined | object_has_no_locus (locus 'none' in the merge: no forming object overlaps) | not_in_locus_objects (the id is
            absent from the merge: reported, the row is kept with a blank locus_id) | ambiguous_in_locus_objects (one id, several loci:
            all listed, ';'-separated; never one chosen)
TABLES <out>/<G>/ (out default <run>/run_family_loci)
  <table>.locus.tsv for run_satDNA_links, run_composition_summary, run_feature_profiles, satDNA_E_family_locus_counts,
      satDNA_E_composition_by_locus, satDNA_E_order_profiles (key run_id); satDNA_E_instances (key E_copy_id; + parent_run_locus_ids);
      candidate_module_spans (key span_id; + run_locus_ids)
  satDNA_by_locus_summary.tsv   CR5 View A: per satDNA family the DISTINCT loci, runs, runs without a locus, union bp summed over runs
  locus_satDNA_E_summary.tsv    CR2 / CR7 key: per locus: runs, satDNA families, unique E copies and module spans by span_class
  locus_join_audit.tsv          per table: rows in = rows out, rows per locus_join state
  DONE.json                     written last
STOPS (exit 2, nothing written) when locus_objects.tsv or a run-family table is absent, when rows would be lost, or when a genome has
runs but NOT ONE run id is found in the merge (the two tables are not of the same run).
usage: locus_join.py --genomes G [G ...] [--run <root>] [--objects <locus_objects.tsv>] [--run-family <dir>] [--out <dir>]"""
import argparse, collections, json, os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import layers_common as LC
TAB = '\t'
RUN_TABLES = ['run_satDNA_links.tsv', 'run_composition_summary.tsv', 'run_feature_profiles.tsv', 'satDNA_E_family_locus_counts.tsv', 'satDNA_E_composition_by_locus.tsv', 'satDNA_E_order_profiles.tsv']
E_TABLE, SPAN_TABLE = 'satDNA_E_instances.tsv', 'candidate_module_spans.tsv'
LAYER_OF = {'run_id': 'monomer_run', 'E_copy_id': 'E_element', 'span_id': 'compound_module'}
STATES = ('joined', 'object_has_no_locus', 'not_in_locus_objects', 'ambiguous_in_locus_objects')


def die(msg): print('!! locus_join: ' + msg, file=sys.stderr); sys.exit(2)


def read_objects(path, genomes):
    """{genome: {layer: {object_id: set(locus ids)}}} for the three keyed layers; the table is streamed (it holds every tract)"""
    if not os.path.isfile(path): die(f'{path} is absent: the locus ids come from stage merge (locus_table.py). Nothing was written.')
    M = {g: {l: collections.defaultdict(set) for l in LAYER_OF.values()} for g in genomes}; n = 0
    with open(path, encoding='utf-8', newline='') as fh:
        ix = None
        for line in fh:
            if line.startswith('#'): continue
            f = line.rstrip('\n').rstrip('\r').split(TAB)
            if ix is None:
                ix = {c: i for i, c in enumerate(f)}; miss = [c for c in ('genome', 'locus_id', 'layer', 'object_id') if c not in ix]
                if miss: die(f'{path}: columns missing {miss}')
                continue
            g = f[ix['genome']]; ly = f[ix['layer']]
            if g in M and ly in M[g]: M[g][ly][f[ix['object_id']]].add(f[ix['locus_id']]); n += 1
    if ix is None: die(f'{path} has no header')
    return M, n


def locus_of(M, key, oid):
    """-> (locus_id text, state)"""
    s = M[LAYER_OF[key]].get(oid)
    if not s: return '', 'not_in_locus_objects'
    if len(s) > 1: return ';'.join(sorted(s)), 'ambiguous_in_locus_objects'
    l = next(iter(s))
    return ('', 'object_has_no_locus') if l in ('none', '') else (l, 'joined')


def read_table(path):
    """(comment lines, header, rows as lists): the source is copied as it stands"""
    if not os.path.isfile(path): die(f'{path} is absent: stage run_family writes it. Nothing was written.')
    com = []; head = None; rows = []
    with open(path, encoding='utf-8', newline='') as fh:
        for line in fh:
            line = line.rstrip('\n').rstrip('\r')
            if line.startswith('#'): com.append(line); continue
            if head is None: head = line.split(TAB); continue
            rows.append(line.split(TAB))
    if head is None: die(f'{path} has no header')
    return com, head, rows


def write(path, com, head, rows):
    with open(path + '.tmp', 'w', encoding='utf-8', newline='\n') as fh:
        for c in com: fh.write(c + '\n')
        fh.write(TAB.join(head) + '\n')
        for r in rows: fh.write(TAB.join('' if x is None else str(x) for x in r) + '\n')
    return path


def one_genome(G, M, RF, OUT):
    t0 = time.time(); src = os.path.join(RF, G); D = os.path.join(OUT, G); T = {}; AUD = []; made = []
    for name in RUN_TABLES + [E_TABLE, SPAN_TABLE]: T[name] = read_table(os.path.join(src, name))
    note = '# + locus_id, locus_join (locus_join.py, lane WIRING 2026-11-30): the locus of merge/locus_objects.tsv; a blank locus_id is never a locus'
    def col(head, name, table):
        if name not in head: die(f'{G} {table}: column {name} missing')
        return head.index(name)
    def lst(key, text): return ';'.join(locus_of(M, key, x)[0] or 'NA' for x in text.split(';') if x) if text else ''
    run_locus = {}
    for name in RUN_TABLES:
        com, head, rows = T[name]; i = col(head, 'run_id', name); cnt = collections.Counter(); out = []
        for r in rows:
            r = r + [''] * (len(head) - len(r)); l, st = locus_of(M, 'run_id', r[i]); cnt[st] += 1; out.append(r + [l, st])
            if name == RUN_TABLES[1]: run_locus[r[i]] = (l, st)
        write(os.path.join(D, name[:-4] + '.locus.tsv'), com + [note], head + ['locus_id', 'locus_join'], out); made.append(name[:-4] + '.locus.tsv')
        AUD.append(dict(genome=G, table=name, key='run_id', rows_in=len(rows), rows_out=len(out), **{s: cnt.get(s, 0) for s in STATES}))
    nrun = len(T[RUN_TABLES[1]][2]); nj = sum(1 for v in run_locus.values() if v[1] == 'joined')
    if nrun and not nj: die(f'{G}: {nrun} runs in {RUN_TABLES[1]} and not one run id is in the merge: locus_objects.tsv and the run-family tables are not of the same run. Nothing was written.')
    for name, key, extra, pcol in ((E_TABLE, 'E_copy_id', 'parent_run_locus_ids', 'parent_run_ids'), (SPAN_TABLE, 'span_id', 'run_locus_ids', 'run_ids')):
        com, head, rows = T[name]; i = col(head, key, name); j = col(head, pcol, name); cnt = collections.Counter(); out = []
        for r in rows:
            r = r + [''] * (len(head) - len(r)); l, st = locus_of(M, key, r[i]); cnt[st] += 1; out.append(r + [l, st, lst('run_id', r[j])])
        write(os.path.join(D, name[:-4] + '.locus.tsv'), com + [note, f'# {extra}: the loci of the parent runs, in the order of {pcol} (NA = that run has no locus); a second view, never used to fill locus_id'],
              head + ['locus_id', 'locus_join', extra], out); made.append(name[:-4] + '.locus.tsv')
        AUD.append(dict(genome=G, table=name, key=key, rows_in=len(rows), rows_out=len(out), **{s: cnt.get(s, 0) for s in STATES}))
        T[name + '#out'] = (head + ['locus_id', 'locus_join', extra], out)
    # ---- CR5 View A: distinct loci per satDNA family (from the link rows; a run without a locus is counted apart, never as a locus)
    com, head, rows = T[RUN_TABLES[0]]; ir, ifm, ib = col(head, 'run_id', RUN_TABLES[0]), col(head, 'family_id', RUN_TABLES[0]), col(head, 'within_run_family_union_bp', RUN_TABLES[0])
    F = collections.defaultdict(lambda: dict(loci=set(), runs=set(), nol=set(), bp=0))
    for r in rows:
        a = F[r[ifm]]; l, st = run_locus.get(r[ir], locus_of(M, 'run_id', r[ir])); a['runs'].add(r[ir]); a['bp'] += int(float(r[ib] or 0))
        if st == 'joined': a['loci'].add(l)
        else: a['nol'].add(r[ir])
    FS = [[G, f, len(a['loci']), len(a['runs']), len(a['nol']), a['bp'], round(len(a['runs']) / len(a['loci']), 3) if a['loci'] else '', 'distinct locus ids of the merge that hold >= 1 run with this family; runs_without_locus are not in n_loci']
          for f, a in sorted(F.items(), key=lambda kv: (-len(kv[1]['loci']), kv[0]))]
    write(os.path.join(D, 'satDNA_by_locus_summary.tsv'), [f'# {G}: VIEW A by locus (decision CR5): one row per satDNA family; counting unit of n_loci = locus of merge/locus_table.tsv'],
          ['genome', 'family_id', 'n_loci', 'n_runs', 'runs_without_locus', 'sum_within_run_family_union_bp', 'runs_per_locus', 'note'], FS); made.append('satDNA_by_locus_summary.tsv')
    # ---- per locus: runs, families, unique E copies, module spans per class (CR2 key, CR7 span join)
    L = collections.defaultdict(lambda: dict(runs=set(), fams=set(), E=set(), Efam=collections.Counter(), spans=collections.Counter()))
    for r in rows:
        l, st = run_locus.get(r[ir], ('', ''))
        if st == 'joined': L[l]['runs'].add(r[ir]); L[l]['fams'].add(r[ifm])
    for rid, (l, st) in run_locus.items():
        if st == 'joined': L[l]['runs'].add(rid)
    eh, eo = T[E_TABLE + '#out']; ie, il, ist, ilib = eh.index('E_copy_id'), eh.index('locus_id'), eh.index('locus_join'), eh.index('E_library_id')
    for r in eo:
        if r[ist] == 'joined': L[r[il]]['E'].add(r[ie]); L[r[il]]['Efam'][r[ilib]] += 1
    sh, so = T[SPAN_TABLE + '#out']; il, ist, isc = sh.index('locus_id'), sh.index('locus_join'), sh.index('span_class')
    for r in so:
        if r[ist] == 'joined': L[r[il]]['spans'][r[isc]] += 1
    classes = sorted({k for a in L.values() for k in a['spans']})
    LS = [[G, l, len(a['runs']), len(a['fams']), ';'.join(sorted(a['fams'])), len(a['E']), ';'.join(f'{k}:{n}' for k, n in sorted(a['Efam'].items(), key=lambda kv: (-kv[1], kv[0])))] + [a['spans'].get(c, 0) for c in classes] for l, a in sorted(L.items())]
    write(os.path.join(D, 'locus_satDNA_E_summary.tsv'), [f'# {G}: one row per locus that holds a run, an E copy or a module span of the run-family tables; E copies counted once (their own locus); span classes as written by run_family_tables.py (a candidate span is not a supported one)',
                                                         '# a locus absent from this table holds none of these objects: this is not a tested absence'],
          ['genome', 'locus_id', 'n_runs', 'n_satDNA_families', 'satDNA_family_ids', 'n_E_copies', 'E_family_composition'] + ['n_' + c for c in classes], LS); made.append('locus_satDNA_E_summary.tsv')
    bad = [a for a in AUD if a['rows_in'] != a['rows_out']]
    if bad: die(f'{G}: rows lost in {[a["table"] for a in bad]}. Nothing was finalised.')
    write(os.path.join(D, 'locus_join_audit.tsv'), [f'# {G}: rows of every joined table by join state; rows_in = rows_out always'], ['genome', 'table', 'key', 'rows_in', 'rows_out'] + list(STATES),
          [[a[k] for k in ['genome', 'table', 'key', 'rows_in', 'rows_out'] + list(STATES)] for a in AUD]); made.append('locus_join_audit.tsv')
    for f in made: os.replace(os.path.join(D, f + '.tmp'), os.path.join(D, f))
    summ = dict(runs=nrun, runs_joined=nj, loci=len(L), families=len(F), tables=len(made), seconds=round(time.time() - t0, 1))
    with open(os.path.join(D, 'DONE.json.tmp'), 'w', encoding='utf-8') as fh: json.dump(dict(stage='run_family_loci', genome=G, finished=time.strftime('%Y-%m-%d %H:%M:%S'), files=made, summary=summ, audit=AUD), fh, indent=1)
    os.replace(os.path.join(D, 'DONE.json.tmp'), os.path.join(D, 'DONE.json'))
    print(f'{G}: {nj} of {nrun} runs with a locus id, {len(L)} loci, {len(F)} families, {len(made)} tables; {summ["seconds"]} s', flush=True)
    return summ


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0]); ap.add_argument('--genomes', nargs='+', required=True)
    for k in ('run', 'objects', 'run-family', 'out'): ap.add_argument('--' + k, default='')
    a = ap.parse_args(argv); run = a.run or os.environ.get('SATCHAIN_ROOT', '')
    if not run and not (a.objects and a.run_family and a.out): die('give --run (or SATCHAIN_ROOT), or all of --objects --run-family --out')
    obj = a.objects or os.path.join(run, 'merge', 'locus_objects.tsv'); RF = a.run_family or os.path.join(run, 'run_family'); OUT = a.out or os.path.join(run, 'run_family_loci')
    M, n = read_objects(obj, a.genomes)
    for G in a.genomes:
        if not os.path.isdir(os.path.join(RF, G)): die(f'{os.path.join(RF, G)} is absent: stage run_family has not written this genome. Nothing was written.')
    for G in a.genomes: os.makedirs(os.path.join(OUT, G), exist_ok=True); one_genome(G, M[G], RF, OUT)


if __name__ == '__main__':
    main()
