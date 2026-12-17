"""n_series.contract (2026-12-17): the result contract of the N-series (07_RESULT_CONTRACT of the N-series spec v0.7) as code.
Why here and not the ResearchOS resolver: ROS has NULL_RESOLVER / NULL_CONTRACT (engine/production/null_resolver.py, contracts/null_contract.yaml),
but it materialises a contract from a checked question ledger inside a ROS capsule (analysis.universal.yaml) and lives in another, private
tree; a SatChain stage may not import from outside this tree (claim C21). So this module only EMITS the fields; the null block uses the
field names of the ROS contract (claim / primary_null.intervention.break + preserve / randomization_unit / finite_null_resolution /
status), so that a ROS capsule can take the JSON as it is. Nothing here chooses a null or computes a P value.
  FIELDS            the columns of analysis_registry.tsv and results.tsv (results.tsv has result_id first)
  row(...)          one row; unknown keys are refused; a value that was not measured stays empty (never 0)
  null_contract()   one entry of null_contracts.json
  write_stage()     <stage folder>/analysis_registry.tsv + results.tsv + null_contracts.json
  collect           CLI: merge the stage folders into a lane RESULTS folder (rows of the same analysis_id are replaced, others kept)
usage: python -B -P -X utf8 code/n_series/contract.py collect --from <stage folder> [...] --to <RESULTS folder> [--status COMPUTED]"""
import argparse, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from n_series.common import read_tsv, write_tsv

STATUS = ('PROPOSED', 'REVIEW_REQUIRED', 'NOT_RUN', 'BUILT', 'COMPUTED', 'VERIFIED', 'UNASSESSABLE', 'INELIGIBLE', 'FAILED', 'DISCORDANT', 'DEFERRED')
FIELDS = ['analysis_id', 'question_id', 'estimand_id', 'null_id', 'null_version', 'method_version', 'commit', 'input_manifest_hash', 'object_id', 'grain', 'eligibility', 'eligibility_reason',
          'denominator_id', 'denominator_value', 'conditioning', 'preserved_features', 'destroyed_features', 'exchangeability_unit', 'score', 'tail', 'observed', 'expected', 'effect',
          'uncertainty', 'exact_support_or_B', 'seed', 'tie_policy', 'p', 'q', 'test_family', 'selection_replay', 'power_calibration', 'status', 'limitations', 'evidence_path', 'checker_status']
RFIELDS = ['result_id'] + FIELDS


def row(**kw):
    bad = [k for k in kw if k not in RFIELDS]
    if bad: raise KeyError(f'not a result-contract field: {bad}')
    if kw.get('status') not in STATUS: raise ValueError(f"status {kw.get('status')!r} is not in the vocabulary {STATUS}")
    return {k: kw.get(k) for k in RFIELDS}


def null_contract(null_id, analysis_id, statement, statistic, null_type, breaks, preserves, randomization_unit, n_replicates=None, min_p=None, tail=None, status='proposed', note='', version=1):
    """one null (or reference-model) contract in the shape of the ROS NULL_CONTRACT. n_replicates None + min_p None = analytic (closed form)."""
    return {null_id: dict(identity=dict(null_id=null_id, analysis_id=analysis_id, version=version, status=status),
                          claim=dict(statement=statement, statistic=statistic, direction=tail),
                          primary_null=dict(control_type='null', null_type=null_type, intervention={'break': list(breaks), 'preserve': list(preserves)}, randomization_unit=randomization_unit,
                                            number_replicates=n_replicates, tail_definition=tail, finite_null_resolution=dict(n_replicates=n_replicates, min_p=min_p)), note=note)}


def write_stage(folder, registry_rows, result_rows, nulls):
    os.makedirs(folder, exist_ok=True)
    write_tsv(f'{folder}/analysis_registry.tsv', registry_rows, FIELDS); write_tsv(f'{folder}/results.tsv', result_rows, RFIELDS)
    with open(f'{folder}/null_contracts.json', 'w', encoding='utf-8', newline='\n') as fh: json.dump(nulls, fh, indent=1, sort_keys=True)


def collect(src, dest, status_only=''):
    """merge <src>/analysis_registry.tsv, results.tsv, null_contracts.json of each stage folder into <dest>. A row already in <dest> with an
    analysis_id of the incoming set is replaced; every other row is kept as it is (another lane agent may own it)."""
    os.makedirs(dest, exist_ok=True); n = {}
    for name, cols in (('analysis_registry.tsv', FIELDS), ('results.tsv', RFIELDS)):
        new = [r for d in src if os.path.exists(f'{d}/{name}') for r in read_tsv(f'{d}/{name}')]
        if status_only:
            bad = [r['analysis_id'] for r in new if r['status'] != status_only]
            if bad: raise ValueError(f'{name}: rows with a status other than {status_only}: {sorted(set(bad))}')
        ids = {r['analysis_id'] for r in new}; p = f'{dest}/{name}'; old = read_tsv(p) if os.path.exists(p) else []
        extra = [c for c in (old[0].keys() if old else []) if c not in cols]
        write_tsv(p, [r for r in old if r.get('analysis_id') not in ids] + new, cols + extra); n[name] = (len(new), len([r for r in old if r.get('analysis_id') not in ids]))
    p = f'{dest}/null_contracts.json'; J = json.load(open(p, encoding='utf-8')) if os.path.exists(p) else {}
    for d in src:
        if os.path.exists(f'{d}/null_contracts.json'): J.update(json.load(open(f'{d}/null_contracts.json', encoding='utf-8')))
    with open(p, 'w', encoding='utf-8', newline='\n') as fh: json.dump(J, fh, indent=1, sort_keys=True)
    return n


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); sub = ap.add_subparsers(dest='cmd', required=True)
    p = sub.add_parser('collect'); p.add_argument('--from', dest='src', nargs='+', required=True); p.add_argument('--to', required=True); p.add_argument('--status', default='', help='refuse rows with another status')
    a = ap.parse_args(argv); n = collect([s.replace('\\', '/') for s in a.src], a.to.replace('\\', '/'), a.status)
    for k, (new, kept) in n.items(): print(f'{k}: {new} rows written, {kept} rows of other analyses kept -> {a.to}')


if __name__ == '__main__':
    main()
