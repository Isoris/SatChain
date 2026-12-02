#!/usr/bin/env python3
"""layer_states.py (SatChain v5.0; NEW 2026-12-02, lane L23): THE ONE PLACE where the states of the two layers of a run are named, and the
readers that turn the files of a run folder into those states. No analysis here; nothing is written to the run.

Author, 2 Dec 2026: SatChain first detects the elements, classifies them locally and produces the per-genome libraries and annotations;
the cross-species classification is a downstream layer; no family is required to have a global family; a tau that cannot be measured, a
short-unit comparison that is not validated and an unresolved relationship stay named as such; the two completeness values are separate;
a budget stop never turns an unfinished comparison into a negative result.

  LAYER        state of a layer (RUN | NOT_RUN | FAILED | PARTIAL_BUDGET)
  FAMILY       cross-species state of ONE local family; exactly one per family; only ASSIGNED_PROVISIONAL carries a global id
  RELATION     class of ONE pair of families (an edge of the cross-species library)
  CELL         what a cross-species column holds when there is no id to write (never a blank that could be read as an absence)
  COMPLETENESS value of a completeness statement
usage: layer_states.py vocabulary --out STATE_VOCABULARY.tsv"""
import argparse, csv, json, os, sys
csv.field_size_limit(1 << 30); TAB = '\t'

LAYER = dict(
    RUN='every stage of the layer has finished and its gate (when it has one) did not fail',
    NOT_RUN='no stage of the layer has finished (not started, not reached, switched off, or its start acceptance is absent): no statement of any kind follows',
    FAILED='a stage or the gate of the layer stopped with an error or a FAIL: its tables are not read by any other layer',
    PARTIAL_BUDGET='the layer ended at its wall-time budget: finished comparisons are kept, unfinished ones are UNRESOLVED / NOT_TESTED and are counted; none is a negative result')
FAMILY = dict(
    ASSIGNED_PROVISIONAL='the family shares a provisional global id with a family of another genome (decision 13: collinear reading, both units >= short_unit_bp, tau measured, not ambiguous, founder rule). Never a validated id',
    NOT_ASSIGNED_SHORT_UNIT_UNVALIDATED='unit shorter than short_unit_bp: the collinear reading failed its planted set of short units, so no id is given whatever the links are',
    CANDIDATE_TAU_NOT_MEASURABLE='the only family-level links are pairs whose Kendall tau cannot be measured (fewer than 4 unique shared anchors, or motif identity without an alignment): candidate only, no id',
    NOT_ASSIGNED_AMBIGUOUS='family-level links to two or more families of one genome (or two groups) that the rule cannot rank: unresolved, no id',
    NOT_ASSIGNED_UNRESOLVED='a family-level link exists that gives no id: the two readings disagree, the founder rule is not met, the only partner is a short unit, or the only partner is itself without a group: unresolved, no id',
    NOT_ASSIGNED_NO_FAMILY_LEVEL_LINK='no family-level link was found by the retrieval and the readings; the retrieval has no validated power, so this is NOT a statement that the family is absent in the other genome',
    NOT_ASSIGNED_NO_SEQUENCE='the definitions hold no sequence for the family: nothing could be compared')
RELATION = dict(
    ID_GIVING_PROVISIONAL='collinear reading gives homologous_family or closer, both units >= short_unit_bp, tau measured, not ambiguous',
    SHORT_UNIT_PAIR_UNVALIDATED='at least one unit is shorter than short_unit_bp: never gives an id',
    CANDIDATE_TAU_NOT_MEASURABLE='a family-level reading, but Kendall tau could not be measured: never gives an id',
    AMBIGUOUS='another unit of that genome links at the same tier: never gives an id',
    READINGS_DISAGREE='the standard reading gives homologous_family or closer, the collinear reading does not: never gives an id',
    LOWER_TIER='below homologous_family in both readings: never gives an id')
CELL = dict(
    NOT_RUN='the cross-species layer was not run when this table was written',
    NOT_APPLICABLE='the object carries no local family: there is nothing to classify',
    NOT_CLASSIFIED='the layer was run but holds no row for this family (the gate of the layer fails on it)')
COMPLETENESS = dict(
    COMPLETE='every item is accounted for', INCOMPLETE='at least one item is not accounted for (listed)', NOT_RUN='the check was not made')
VALIDATION = dict(
    PROVISIONAL='the only status a global id can have under decision 13',
    PLANTED_SET_WITHIN_LIMITS='the complete rule met the limits of evidence_status on the fresh planted 225-bp set: this is the planted set only',
    PLANTED_SET_OUTSIDE_LIMITS='the complete rule did not meet the limits on that set',
    NOT_TESTED='the test does not exist yet (hard negatives; leave one species out)',
    NOT_RUN='the test exists and was not made when the ids were assigned (held-out copies: stage xsp_evidence runs after the assignment)')
VOCAB = dict(LAYER=LAYER, FAMILY=FAMILY, RELATION=RELATION, CELL=CELL, COMPLETENESS=COMPLETENESS, VALIDATION=VALIDATION)
ID_STATES = ('ASSIGNED_PROVISIONAL',)      # the family states that carry a global id


def rd(p):
    if not os.path.exists(p): return []
    with open(p, encoding='utf-8', newline='') as fh: return list(csv.DictReader((l for l in fh if not l.startswith('#')), delimiter=TAB))


def wr(p, cols, rows):
    os.makedirs(os.path.dirname(os.path.abspath(p)), exist_ok=True)
    with open(p + '.tmp', 'w', encoding='utf-8', newline='\n') as fh:
        fh.write(TAB.join(cols) + '\n')
        for r in rows: fh.write(TAB.join('' if r.get(c) is None else str(r.get(c, '')) for c in cols) + '\n')
    os.replace(p + '.tmp', p)


def jload(p):
    try:
        with open(p, encoding='utf-8') as fh: return json.load(fh)
    except (OSError, ValueError): return None


# ------------------------------------------------------------------------------------------------ state of a stage / layer of a run folder
def stage_state(T, sid, units):
    """(state, text) of a stage from the files the driver writes: logs/done/<stage>.<unit>.json, logs/<stage>.<unit>.log"""
    st = []
    for u in units:
        if os.path.exists(os.path.join(T, 'logs', 'done', f'{sid}.{u}.json')): st.append((u, 'RUN')); continue
        lp = os.path.join(T, 'logs', f'{sid}.{u}.log')
        if not os.path.exists(lp): st.append((u, 'NOT_RUN')); continue
        with open(lp, 'rb') as fh: tail = fh.read()[-20000:].decode('utf-8', 'replace')
        st.append((u, 'NOT_RUN' if '!! rec_phase_tools: NOT STARTED' in tail else 'FAILED'))
    have = {s for _, s in st}
    if not st: return 'NOT_RUN', f'{sid}: no unit'
    s = 'FAILED' if 'FAILED' in have else 'RUN' if have == {'RUN'} else 'NOT_RUN'
    return s, f'{sid}: ' + ', '.join(f'{u} {x}' for u, x in st)


def gate_result(T, gate):
    j = jload(os.path.join(T, 'logs', f'gate_{gate}.json'))
    return (None, []) if j is None else (j.get('result', ''), j.get('fails', []) or [])


def selected_configuration(path=None):
    """the step-03 configuration of the run as RECORDED in config/selected_configuration.toml (3 Dec 2026; the file and its schema are those of
    lane L25). Nothing is guessed and no configuration is named here: every scalar of the file is carried as key = value, in file order.
    -> (recorded: bool, text)"""
    import tomllib
    p = path or os.environ.get('SATCHAIN_SELECTED_CONFIGURATION') or os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'config', 'selected_configuration.toml')
    if not os.path.isfile(p): return False, 'configuration: NOT RECORDED'
    try:
        with open(p, 'rb') as fh: d = tomllib.load(fh)
    except (OSError, tomllib.TOMLDecodeError) as e: return False, f'configuration: NOT RECORDED ({os.path.basename(p)} is not readable: {type(e).__name__})'
    out = []
    def walk(x, pre):
        for k, v in x.items():
            if isinstance(v, dict): walk(v, pre + k + '.')
            elif not isinstance(v, list) or all(not isinstance(i, (dict, list)) for i in v): out.append(f'{pre}{k} = {v}')
            else: out.append(f'{pre}{k} = {len(v)} entries')
    walk(d, '')
    return (True, 'configuration: ' + '; '.join(out)) if out else (False, f'configuration: NOT RECORDED ({os.path.basename(p)} is empty)')


def _n(v):
    try: return int(float(v))
    except (TypeError, ValueError): return 0


def recurrence_state(T, folder='recurrence', gate='grec'):
    """dict(state, text, failed, not_validated) of a recurrence phase, from its gate file and its own tables. It never says 'no recurrence':
    a phase that was not run, whose controls failed, or that a budget stopped is named as that."""
    D = os.path.join(T, folder); res, fails = gate_result(T, gate); out = dict(state='NOT_RUN', text='', failed=[], not_validated=[], pairs_budget_censored='', planted_pairs_not_finished='')
    mv = []
    for f in sorted(os.listdir(D)) if os.path.isdir(D) else []:
        if f.startswith('METHOD_VALIDATION_') and f.endswith('.tsv'):
            for r in rd(os.path.join(D, f)):
                v = r.get('method_validation', '')
                if v and v != 'VALIDATED': mv.append(f'{f[:-4]}:{r.get("index") or r.get("level") or r.get("measure") or ""}{("/" + r["n_components"]) if r.get("n_components") else ""}={v}')
    out['not_validated'] = mv
    if res is None:
        out['text'] = f'recurrence ({folder}) NOT_RUN: logs/gate_{gate}.json is absent. No recurrence result of any sign exists for this run'; return out
    if res == 'FAIL':
        out.update(state='FAILED', failed=list(fails), text=f'recurrence ({folder}) FAILED: gate {gate} failed {" ".join(fails) or "(no item named)"}. Nothing in its tables is a result of any sign'); return out
    rep = (rd(os.path.join(D, 'RUN_REPORT_tokens.tsv')) or [{}])[0]; nc, np_ = _n(rep.get('pairs_budget_censored')), _n(rep.get('planted_pairs_not_finished'))
    out.update(pairs_budget_censored=nc if rep else '', planted_pairs_not_finished=np_ if rep else '')
    gs = next((r for r in rd(os.path.join(D, 'GRAPH_summary_v2.tsv')) if r.get('scope') == 'all'), {})
    cnt = '; '.join(f'{k} {gs[k]}' for k in ('pairs', 'edges', 'pairs_undecided_not_absent', 'pairs_unresolved_untested_index', 'pairs_budget_censored', 'pairs_decided_without_edge') if gs.get(k, '') != '')
    if nc or np_ or str(rep.get('status', '')).startswith('BUDGET'):
        out.update(state='PARTIAL_BUDGET', text=f'recurrence ({folder}) PARTIAL_BUDGET: {nc} pairs and {np_} planted pairs not finished at the wall-time budget; they are UNRESOLVED / NOT_TESTED, never negative' + (f' | {cnt}' if cnt else ''))
    else: out.update(state='RUN', text=f'recurrence ({folder}) RUN, gate {gate} {res}' + (f' | {cnt}' if cnt else ''))
    if not rep: out['text'] += ' | RUN_REPORT_tokens.tsv absent: the budget state of the token step is not known'
    if mv: out['text'] += f' | measures not VALIDATED in this run ({len(mv)}; nothing of them is promoted and they state no absence): ' + ', '.join(mv[:8]) + (' ...' if len(mv) > 8 else '')
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0]); sp = ap.add_subparsers(dest='cmd', required=True); p = sp.add_parser('vocabulary'); p.add_argument('--out', required=True); a = ap.parse_args(argv)
    wr(a.out, ['kind', 'state', 'carries_a_global_id', 'meaning'], [dict(kind=k, state=s, carries_a_global_id='yes (provisional)' if k == 'FAMILY' and s in ID_STATES else 'no', meaning=m) for k, d in VOCAB.items() for s, m in d.items()])
    print(f'{sum(len(d) for d in VOCAB.values())} states -> {a.out}')


if __name__ == '__main__':
    main()
