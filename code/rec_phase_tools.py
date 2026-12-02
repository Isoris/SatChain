#!/usr/bin/env python3
"""rec_phase_tools.py (SatChain v5.0; NEW 2026-11-30, lane WIRING; decisions RC4, RC5, RC9; recheck S8): the small producers and the
start gate that the recurrence stages of phases A, B and C need. No statistic is computed here and no schedule or power option is
chosen: the token step stays rec03_tokens.py with the schedule of record.

  gate       --phase A|B|C --acceptance <file> [--need <file> ...]
             The token step of a phase starts only when the author's benchmark-acceptance file exists and names the phase (decision
             RC9: "do not start rec_tokens before the benchmark is accepted", item SAT.RC9.I009; RC4: phases B and C are required,
             never started quietly). The file is plain text, one `key: value` per line:
                 accepted_by: <who>          date: <yyyy-mm-dd>          phases: A  (or A,B or A,B,C)
                 benchmark: <the benchmark tables that were read>        note: <free text, e.g. the budget accepted for phase B>
             Exit 4 with the reason when the file is absent, lacks a key, or does not list the phase; exit 4 when a --need file is
             absent or empty (e.g. the crosswalk of phase C: never "blocked, continue"). Exit 0 prints what was accepted.
  crosswalk  --global-ids <xsp global_ids.tsv> --genomes X Y --out <tsv>
             the table rec03_tokens.py --crosswalk reads (local_id, global_id) for the cross-genome pairs of phase C: family level,
             no successor rows, status assigned or new; a local id that is ambiguous in the library, or that would map to two
             global ids, is left out and listed (<out stem>_excluded.tsv): without a joint id a label can never match across genomes.
             STOPS (exit 2) when the library table is absent, a genome has no row, or no global family has members in both genomes.
  units      --composite-units <architecture composite_units.tsv> --out <tsv>
             the units table rec07_order_groups.py --units reads (locus_id, unit_id, start0, end; 0-based half-open) for the
             within_locus stratum (decision RC5), from the composite-unit table of the architecture layer: every unit row, none
             selected on a class or a status (genome, family, has_gap and the locus class are carried as columns).
             STOPS (exit 2) when the table is absent, lacks a column, or holds a unit with end <= start. A table without any unit row
             is written with its header and says so in <out stem>_summary.tsv (the stratum then has no group: a stated result).
usage: rec_phase_tools.py gate|crosswalk|units ..."""
import argparse, collections, csv, os, sys
csv.field_size_limit(1 << 30)
TAB = '\t'
ACC_KEYS = ('accepted_by', 'date', 'phases', 'benchmark')
WHAT = {'A': 'phase A: token indices between the loci of the architecture table, within genome (projected about 30 min at 425 loci, 6 workers, schedule sequential_ci; receipt F8)',
        'B': 'phase B: every eligible locus, within genome. PROJECTED about 25 hours at 1,500 loci per genome under sequential_ci (13 h under tail499; receipt F8, A2.6); the stage has a wall-time budget, '
             'pairs not finished are flagged budget_censored and stay UNRESOLVED / NOT_TESTED, and the step resumes from its checkpoint. The power procedure for a family of this size is NOT decided (AUTHOR_F8_POWER_OPTIONS_2026-11-29.md)',
        'C': 'phase C: cross-genome pairs through the cross-species family crosswalk (own BH families; validation of this scope stays PROVISIONAL until cross-genome controls are accepted)'}


def die(msg, code=2): print('!! rec_phase_tools: ' + msg, file=sys.stderr); sys.exit(code)


def rd(path):
    with open(path, encoding='utf-8', newline='') as fh: return list(csv.DictReader((l for l in fh if not l.startswith('#')), delimiter=TAB))


def write(path, cols, rows, comments=()):
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path + '.tmp', 'w', encoding='utf-8', newline='\n') as fh:
        for c in comments: fh.write('# ' + c + '\n')
        fh.write(TAB.join(cols) + '\n')
        for r in rows: fh.write(TAB.join('' if r.get(c) is None else str(r.get(c)) for c in cols) + '\n')
    os.replace(path + '.tmp', path)


def read_acceptance(path):
    d = {}
    for l in open(path, encoding='utf-8-sig'):
        l = l.strip()
        if not l or l.startswith('#') or ':' not in l: continue
        k, v = l.split(':', 1); d[k.strip().lower()] = v.strip()
    return d


def cmd_gate(a):
    ph = a.phase; head = f'recurrence token step, {WHAT[ph]}'
    if not a.acceptance or not os.path.isfile(a.acceptance):
        die(f'NOT STARTED: {head}.\n   The benchmark-acceptance file is absent: {a.acceptance or "(settings key rec_benchmark_acceptance is empty)"}\n'
            f'   Decision RC9: the token step runs only after the author has read the benchmark (projected time, budget, pair scope) and accepted it.\n'
            f'   To accept: write that file with the lines  accepted_by: / date: / phases: (must list {ph}) / benchmark: / note:', 4)
    d = read_acceptance(a.acceptance); miss = [k for k in ACC_KEYS if not d.get(k)]
    if miss: die(f'NOT STARTED: {head}.\n   {a.acceptance} lacks the key(s) {miss} (plain lines `key: value`).', 4)
    phases = {x.strip().upper() for x in d['phases'].replace(';', ',').replace(' ', ',').split(',') if x.strip()}
    if phases - set('ABC'): die(f'NOT STARTED: {a.acceptance}: phases "{d["phases"]}" names something other than A, B, C.', 4)
    if ph not in phases: die(f'NOT STARTED: {head}.\n   {a.acceptance} accepts the phase(s) {",".join(sorted(phases))} and not {ph}: phase {ph} stays REQUIRED and open (decision RC4); it is not started without its own acceptance.', 4)
    for p in a.need or []:
        if not os.path.isfile(p) or os.path.getsize(p) == 0: die(f'NOT STARTED: {head}.\n   A needed input is absent or empty: {p}', 4)
    print(f'recurrence gate, phase {ph}: accepted by {d["accepted_by"]} on {d["date"]} (phases {",".join(sorted(phases))}); benchmark: {d["benchmark"]}' + (f'; note: {d["note"]}' if d.get('note') else ''), flush=True)


def cmd_crosswalk(a):
    if not os.path.isfile(a.global_ids): die(f'{a.global_ids} is absent (the global ids of the cross-species library, stage xsp_update). Nothing was written.')
    rows = rd(a.global_ids); miss = [c for c in ('global_id', 'genome', 'local_id', 'level', 'status') if rows and c not in rows[0]]
    if not rows or miss: die(f'{a.global_ids}: ' + ('no row' if not rows else f'columns missing {miss}') + '. Nothing was written.')
    X = set(a.genomes); keep = {}; out = []; exc = []
    def drop(r, why): exc.append(dict(genome=r['genome'], local_id=r['local_id'], level=r['level'], global_id=r.get('global_id', ''), status=r['status'], reason=why))
    for r in rows:
        if r['genome'] not in X: continue
        if r['level'] != 'family': drop(r, 'level is not family (the token labels of the coarse level are families)'); continue
        if (r.get('successor') or '').strip(): drop(r, 'superseded row (successor set)'); continue
        if r['status'] not in ('assigned', 'new', 'ASSIGNED_PROVISIONAL') or not r['global_id']: drop(r, f'status {r["status"] or "(blank)"}: no single global family'); continue      # ASSIGNED_PROVISIONAL: decision 13 (2026-12-02)
        keep.setdefault(r['local_id'], []).append(r)
    for lid, rs in sorted(keep.items()):
        if len({r['global_id'] for r in rs}) > 1:
            for r in rs: drop(r, 'the local id has two global ids: the label -> joint id map of rec03 would not be a function')
            continue
        r = rs[0]; out.append(dict(local_id=lid, global_id=r['global_id'], genome=';'.join(sorted({x['genome'] for x in rs})), level='family', status=';'.join(sorted({x['status'] for x in rs}))))
    per = collections.Counter(g for r in out for g in r['genome'].split(';'))
    for g in a.genomes:
        if not any(r['genome'] == g and r['level'] == 'family' for r in rows) or not per.get(g): die(f'{a.global_ids}: genome {g} has no usable family row. Nothing was written.')
    byg = collections.defaultdict(set)
    for r in out: byg[r['global_id']].update(r['genome'].split(';'))
    shared = sum(1 for v in byg.values() if len(v) >= 2)
    if not shared: die(f'{a.global_ids}: no global family has members in both {a.genomes[0]} and {a.genomes[1]}: no label could match across the genomes, the cross-genome test would be empty. Nothing was written.')
    stem = a.out[:-4] if a.out.endswith('.tsv') else a.out
    write(stem + '_excluded.tsv', ['genome', 'local_id', 'level', 'global_id', 'status', 'reason'], exc, ['rows of the library left out of the crosswalk of phase C, with the reason'])
    # NO comment line in this table: rec03_tokens.py reads it with pandas and no comment character (its first line must be the header).
    # The status of the library is carried as it stands (assigned / new / ASSIGNED_PROVISIONAL): a global id is a library assignment, not a validated homology (contract v1, C5).
    write(a.out, ['local_id', 'global_id', 'genome', 'level', 'status'], out)
    print(f'crosswalk: {len(out)} local families ({dict(per)}), {shared} global families in both genomes, {len(exc)} rows left out -> {a.out}', flush=True)


def cmd_units(a):
    if not os.path.isfile(a.composite_units): die(f'{a.composite_units} is absent (composite-unit table of the architecture layer, stage arch_tables). Nothing was written.')
    with open(a.composite_units, encoding='utf-8', newline='') as fh:
        rdr = csv.DictReader((l for l in fh if not l.startswith('#')), delimiter=TAB); cols = rdr.fieldnames or []
        miss = [c for c in ('locus_id', 'unit_index', 'unit_start0', 'unit_end') if c not in cols]
        if miss: die(f'{a.composite_units}: columns missing {miss}. Nothing was written.')
        rows = list(rdr)
    out = []; seen = set()
    for r in rows:
        s, e = int(r['unit_start0']), int(r['unit_end'])
        if e <= s: die(f'{a.composite_units}: unit {r["locus_id"]} #{r["unit_index"]} has end <= start ({s}-{e}). Nothing was written.')
        k = (r['locus_id'], r['unit_index'])
        if k in seen: die(f'{a.composite_units}: unit {k} listed twice. Nothing was written.')
        seen.add(k); out.append(dict(locus_id=r['locus_id'], unit_id=f'u{r["unit_index"]}', start0=s, end=e, genome=r.get('genome', ''), family=r.get('family', ''), locus_class=r.get('locus_class', ''), has_gap=r.get('has_gap', '')))
    nl = collections.Counter(r['locus_id'] for r in out); stem = a.out[:-4] if a.out.endswith('.tsv') else a.out
    S = [dict(item='unit_rows', n=len(out)), dict(item='loci_with_units', n=len(nl)), dict(item='loci_with_2_or_more_units', n=sum(1 for v in nl.values() if v >= 2)), dict(item='units_with_gap', n=sum(1 for r in out if str(r['has_gap']).lower() in ('1', 'true', 'yes')))]
    if not out: S.append(dict(item='NOTE', n=0, note='the composite-unit table of this run holds no unit: the within_locus stratum of the order-group test has no group (a stated result, not a skipped step)'))
    write(stem + '_summary.tsv', ['item', 'n', 'note'], S, [f'units table of the within_locus stratum, from {os.path.basename(a.composite_units)}'])
    # NO comment line in this table: rec07_order_groups.py reads it with pandas and no comment character. 0-based half-open; no row selected on a class or a status.
    write(a.out, ['locus_id', 'unit_id', 'start0', 'end', 'genome', 'family', 'locus_class', 'has_gap'], out)
    print(f'units: {len(out)} units in {len(nl)} loci ({S[2]["n"]} loci with >= 2 units) -> {a.out}', flush=True)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0]); sp = ap.add_subparsers(dest='cmd', required=True)
    g = sp.add_parser('gate'); g.add_argument('--phase', required=True, choices=['A', 'B', 'C']); g.add_argument('--acceptance', default=''); g.add_argument('--need', nargs='*')
    c = sp.add_parser('crosswalk'); c.add_argument('--global-ids', required=True); c.add_argument('--genomes', nargs=2, required=True); c.add_argument('--out', required=True)
    u = sp.add_parser('units'); u.add_argument('--composite-units', required=True); u.add_argument('--out', required=True)
    a = ap.parse_args(argv)
    {'gate': cmd_gate, 'crosswalk': cmd_crosswalk, 'units': cmd_units}[a.cmd](a)


if __name__ == '__main__':
    main()
