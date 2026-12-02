#!/usr/bin/env python3
"""release_manifest.py (SatChain v5.0; NEW 2026-12-02, lane L23): what a run folder holds, layer by layer. It reads the run folder and
dag/stages.toml, computes nothing else, and writes three files:
  RELEASE_LAYERS.tsv        one row per layer: state (RUN | NOT_RUN | FAILED | PARTIAL_BUDGET), gate results, counts of unfinished work, text
  RELEASE_COMPLETENESS.tsv  the TWO completeness values, separate: annotation (gate gannot) and cross-species classification (gate gxsp),
                            each with its own numerator and denominator; one never enters the other
  RELEASE_MANIFEST.json     both, with the time and the gate files read (path, size, date)
A layer that did not run is NOT_RUN: it is not a failure of the annotation core and not a negative result. Run again by hand after a later
layer has finished (the files describe the run folder at the time they were written: column as_of).
usage: release_manifest.py --run <run root> --out <dir> [--genomes G ...]"""
import argparse, glob, json, os, sys, time, tomllib
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sc5
import layer_states as LS
# layer -> (part, stages, gates). Pinned here; a stage that is not in the DAG is reported, never ignored.
LAYERS = [('annotation_core', 'core', ['gdefs', 'gcat', 'gprod', 'gannot', 'gfinal'], ['gdefs', 'gcat', 'gprod', 'gannot', 'gfinal']),
          ('combined_library', 'core', ['xsp_export', 'combined_library'], []),
          ('merge_and_reports', 'core', ['merge', 'satdna_report', 'run_family', 'run_family_loci'], ['greport', 'grunfam']),
          ('profiles', 'core', ['sat_profiles', 'sat_profiles_pairs'], ['gprof']),
          ('recurrence_phase_A', 'core', ['rec_tokens', 'rec_assemble', 'grec'], ['grec']),
          ('cross_species_classification', 'cross_species', ['xsp_update', 'gxsp'], ['gxsp']),
          ('cross_species_evidence', 'cross_species', ['xsp_evidence'], []),
          ('cross_species_profile_pairs', 'cross_species', ['xsp_profile_pairs'], []),
          ('cross_species_annotation', 'cross_species', ['xsp_annotate'], []),
          ('cross_species_te_link', 'cross_species', ['xsp_te_link'], []),
          ('recurrence_phase_B', 'recurrence_BC', ['rec_tokens_B', 'rec_assemble_B', 'grec_B'], ['grec_B']),
          ('recurrence_phase_C', 'recurrence_BC', ['rec_crosswalk_C', 'rec_tokens_C', 'rec_assemble_C', 'grec_C'], []),
          ('nonB', 'optional', ['nonb_scan', 'nonb_ends'], [])]
COLS = ['layer', 'part', 'state', 'stages', 'gates', 'pairs_budget_censored', 'planted_pairs_not_finished', 'text', 'as_of']
CCOLS = ['completeness_of', 'value', 'items', 'items_accounted_for', 'detail', 'gate', 'as_of']


def units_of(s, genomes, pairs):
    if s['scope'] == 'genome':
        return genomes
    if s['scope'] == 'pair': return [f'{a}-{b}' for a, b in pairs.get(s.get('pairs', 'rearrangement'), []) if a in genomes and b in genomes]
    return ['all']


def build(T, genomes, dag, pairs, now):
    by = {s['id']: s for s in dag}; rows = []
    for name, part, sids, gates in LAYERS:
        st, tx = [], []
        for sid in sids:
            if sid not in by: st.append('NOT_RUN'); tx.append(f'{sid}: not a stage of this DAG'); continue
            s, t = LS.stage_state(T, sid, units_of(by[sid], genomes, pairs)); st.append(s); tx.append(t)
        gr = {g: LS.gate_result(T, g) for g in gates}; state = 'FAILED' if 'FAILED' in st or any(v[0] == 'FAIL' for v in gr.values()) else 'RUN' if set(st) == {'RUN'} else 'NOT_RUN'
        row = dict(layer=name, part=part, state=state, stages='; '.join(tx), gates='; '.join(f'{g} {v[0] or "NOT_RUN"}' + (f' ({" ".join(v[1])})' if v[1] else '') for g, v in gr.items()), as_of=now, text='')
        if name.startswith('recurrence_phase'):
            ph = name[-1]; R = []
            for fo, ga in ([('recurrence', 'grec')] if ph == 'A' else [('recurrence_phaseB', 'grec_B')] if ph == 'B' else [(f'recurrence_phaseC/{a}_{b}', f'grec_C_{a}_{b}') for a, b in pairs.get('rearrangement', []) if a in genomes and b in genomes]):
                R.append(LS.recurrence_state(T, fo, ga))
            order = ('FAILED', 'NOT_RUN', 'PARTIAL_BUDGET', 'RUN'); w = min((r['state'] for r in R), key=order.index, default='NOT_RUN'); row['state'] = min(state, w, key=order.index)
            # a token step that a budget stopped is done for the driver: the row still says PARTIAL_BUDGET
            row.update(text=' || '.join(r['text'] for r in R), pairs_budget_censored=sum(r['pairs_budget_censored'] or 0 for r in R) if any(r['pairs_budget_censored'] != '' for r in R) else '',
                       planted_pairs_not_finished=sum(r['planted_pairs_not_finished'] or 0 for r in R) if any(r['planted_pairs_not_finished'] != '' for r in R) else '')
        rows.append(row)
    comp = []
    for what, gate, key, n, k in (('annotation (every local family, subfamily and letter of every genome)', 'gannot', 'annotation_completeness', 'families', 'families_in_combined_library'),
                                  ('cross-species classification (every local family has exactly one state; no id is required)', 'gxsp', 'cross_species_completeness', 'families', 'families_with_a_state')):
        j = LS.jload(os.path.join(T, 'logs', f'gate_{gate}.json')); d = (j or {}).get(key)
        if not d: comp.append(dict(completeness_of=what, value='NOT_RUN', detail=f'gate {gate}: ' + ('result ' + str(j.get('result')) if j else 'not run'), gate=gate, as_of=now)); continue
        det = '; '.join(f'{a} {b}' for a, b in d.get('states', {}).items()) if 'states' in d else '; '.join(f'{a} {d[a]}' for a in ('subfamilies', 'letters') if a in d)
        if gate == 'gannot': det = '; '.join([det, d.get('configuration', 'configuration: NOT RECORDED')] + ['WARNING: ' + w for w in d.get('warnings', [])])
        comp.append(dict(completeness_of=what, value=d['value'], items=d.get(n, ''), items_accounted_for=d.get(k, ''), detail=det or d.get('reason', ''), gate=f'{gate} {j.get("result")}', as_of=now))
    return rows, comp


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0]); ap.add_argument('--run', default=None); ap.add_argument('--out', required=True); ap.add_argument('--genomes', nargs='*'); a = ap.parse_args(argv)
    T = a.run or sc5.run_root(); G = a.genomes or sc5.genomes(); now = time.strftime('%Y-%m-%d %H:%M:%S')
    with open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'dag', 'stages.toml'), 'rb') as fh: dag = tomllib.load(fh)['stage']
    conf = LS.selected_configuration()[1]; rows, comp = build(T, G, dag, {k: [tuple(p) for p in v] for k, v in sc5.config().get('pairs', {}).items()}, now); LS.wr(os.path.join(a.out, 'RELEASE_LAYERS.tsv'), COLS, rows); LS.wr(os.path.join(a.out, 'RELEASE_COMPLETENESS.tsv'), CCOLS, comp)
    src = [dict(path=p.replace('\\', '/'), bytes=os.path.getsize(p), mtime=int(os.path.getmtime(p))) for p in sorted(glob.glob(os.path.join(T, 'logs', 'gate_*.json')))]
    with open(os.path.join(a.out, 'RELEASE_MANIFEST.json'), 'w', encoding='utf-8') as fh: json.dump(dict(as_of=now, configuration=conf, run=T, genomes=G, layers=rows, completeness=comp, gate_files=src), fh, indent=1)
    print(conf)
    for r in rows: print(f'{r["state"]:<15}{r["layer"]}')
    for r in comp: print(f'{r["value"]:<15}{r["completeness_of"]} {r.get("items_accounted_for", "")}/{r.get("items", "")}')


if __name__ == '__main__':
    main()
