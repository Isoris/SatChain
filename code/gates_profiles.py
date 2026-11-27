#!/usr/bin/env python3
"""gates_profiles.py (SatChain v5.0; NEW 2026-11-27): gate `gprof` of sat_profiles.py (conservation / variability profiles).
Same convention as gates_v50.py (its Gate class is imported, the file is not edited): each item prints PASS|FAIL|INFO <item> <text>,
<tree>/logs/gate_gprof.txt and .json are written, exit 1 when an item FAILs.

Everything is recomputed from the written files with code of its own:
  (1) files      per genome: units / family / blocks / partition / siblings / landscape tables, positions + copies (.gz), consensus FASTA,
                 RUN json, checkpoint .complete; no .tmp left
  (2) controls   sat_profiles_controls.tsv: every POS- / NEG- control PASS; method_validation of every unit row agrees with it
  (3) status     every unit row has an allowed evidence_status; NOT_TESTED rows carry a reason; with --defs, every family of
                 classes_families.tsv (not 'unsupported') in scope has a row (units are never dropped)
  (4) columns    position rows: frequencies of A C G T N gap add up to 1; divergence = 1 - frequency of the consensus state; values in
                 [0, 1]; own rows per tested unit = unit_bp
  (5) copies     copy rows per tested unit = sampled_copies <= cap; median K2P-CpG to consensus recomputed from the copies = unit row
  (6) landscape  family scope: sampled copies over the bins = sampled_copies of the family row
  (7) partition  share_between + share_within = 1 (when variability > 0); defining_columns = number of listed positions
  (8) pairs      sat_profiles_pairs.tsv: allowed levels; column classes add up to aligned_columns; the named pairs are present
usage: gates_profiles.py gprof --dest <sat_profiles folder> [--genomes Gar Mac] [--tree <run root>] [--defs-dirs DEF_G DEF_M]"""
import argparse, collections, csv, gzip, json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gates_v50 import Gate
csv.field_size_limit(1 << 30)
TAB = '\t'
STATUS = ('SUPPORTED', 'SUPPORTED_PROVISIONAL', 'NOT_DETECTED_WITH_VALIDATED_POWER', 'UNRESOLVED', 'NOT_TESTED')
LEVELS = ('family_cross_species', 'family_within_genome', 'subfamily_within_family', 'letter_within_subfamily')
NAMED = [('GarSat03', 'MacSat03'), ('GarSat04', 'MacSat06'), ('GarSat04', 'MacSat20001'), ('MacSat03', 'GarSat115')]
CAPMAX = 300


def rd(p):
    with open(p, encoding='utf-8', newline='') as fh: return list(csv.DictReader(fh, delimiter=TAB))


def gz_rows(p):
    with gzip.open(p, 'rt', encoding='utf-8', newline='') as fh:
        for r in csv.DictReader(fh, delimiter=TAB): yield r


def gprof(a):
    g = Gate(a.tree or a.dest, 'gprof'); D = a.dest
    ctl = os.path.join(D, 'sat_profiles_controls.tsv')
    if os.path.exists(ctl):
        c = rd(ctl); bad = [r['control'] for r in c if r['result'] != 'PASS']
        g.check(not bad and len(c) >= 10, 'controls', f'{len(c)} controls, failed: {bad or "-"}'); mv = 'VALIDATED' if not bad else 'FAILED_VALIDATION'
    else: g.check(False, 'controls', 'sat_profiles_controls.tsv missing'); mv = 'PROVISIONAL'
    for i, G in enumerate(a.genomes):
        need = [f'sat_profiles_{x}_{G}.tsv' for x in ('units', 'family', 'blocks', 'partition', 'siblings', 'landscape')] + \
               [f'sat_profiles_positions_{G}.tsv.gz', f'sat_profiles_copies_{G}.tsv.gz', f'sat_profiles_consensus_{G}.fa', f'RUN_{G}.json',
                os.path.join('_checkpoint', f'sat_profiles_{G}.complete')]
        miss = [x for x in need if not os.path.exists(os.path.join(D, x))]
        tmp = [x for x in os.listdir(D) if x.endswith('.tmp')]
        g.check(not miss and not tmp, f'files_{G}', f'missing {miss or "-"}; .tmp left {tmp or "-"}')
        if miss: continue
        units = rd(os.path.join(D, f'sat_profiles_units_{G}.tsv'))
        badst = [r['unit_id'] for r in units if r['evidence_status'] not in STATUS]
        noreason = [r['unit_id'] for r in units if r['evidence_status'] == 'NOT_TESTED' and not r['status_reason']]
        g.check(not badst and not noreason, f'status_{G}', f'{len(units)} rows {dict(collections.Counter(r["evidence_status"] for r in units))}; bad status {badst[:5]}; NOT_TESTED without reason {noreason[:5]}')
        badmv = [r['unit_id'] for r in units if r['evidence_status'] != 'NOT_TESTED' and r['method_validation'] != mv]
        g.check(not badmv, f'method_validation_{G}', f'rows whose method_validation differs from the controls ({mv}): {len(badmv)}')
        if a.defs_dirs and i < len(a.defs_dirs):
            fams = {r['family'] for r in rd(os.path.join(a.defs_dirs[i], 'classes_families.tsv')) if r['family'] not in ('', 'unsupported')}
            run = json.load(open(os.path.join(D, f'RUN_{G}.json')))
            have = {r['unit_id'] for r in units if r['level'] == 'family'}
            if run.get('scope_rule') == 'all families': g.check(fams <= have, f'all_families_{G}', f'{len(fams)} families in the definitions, {len(fams - have)} without a row')
            else: g.say('INFO', f'all_families_{G}', f'scope = {run.get("scope_rule")}; {len(have)} family rows of {len(fams)} families')
        tested = {(r['level'], r['unit_id']): r for r in units if r['evidence_status'] != 'NOT_TESTED' and not r['level'].startswith('pooled') and not r.get('same_as')}
        # (4) positions
        nown = collections.Counter(); bad_sum = bad_div = bad_rng = 0; n = 0
        for r in gz_rows(os.path.join(D, f'sat_profiles_positions_{G}.tsv.gz')):
            n += 1
            if r['coords'] == 'own': nown[(r['level'], r['unit_id'])] += 1
            fr = [float(r[k]) for k in ('freq_A', 'freq_C', 'freq_G', 'freq_T', 'freq_N', 'freq_gap')]
            if abs(sum(fr) - 1) > 0.003: bad_sum += 1
            st = r['consensus_state']; f = fr['ACGT-'.index(st) if st != '-' else 5] if st in 'ACGT-' else None
            if f is None or abs(float(r['divergence']) - (1 - f)) > 0.0002: bad_div += 1
            if not all(0 <= float(r[k]) <= 1 for k in ('divergence', 'gap_freq', 'insertion_after_freq')): bad_rng += 1
        badlen = [k for k, r in tested.items() if nown.get(k, 0) != int(r['unit_bp'])]
        g.check(not (bad_sum or bad_div or bad_rng or badlen), f'columns_{G}', f'{n} position rows; frequency sums off {bad_sum}, divergence off {bad_div}, out of range {bad_rng}; units whose own rows != unit_bp {len(badlen)} {badlen[:3]}')
        # (5) copies
        ks = collections.defaultdict(list); nc = collections.Counter()
        for r in gz_rows(os.path.join(D, f'sat_profiles_copies_{G}.tsv.gz')):
            k = (r['level'], r['unit_id']); nc[k] += 1
            if r['k2p_cpg_to_consensus'] != '': ks[k].append(float(r['k2p_cpg_to_consensus']))
        badn = [k for k, r in tested.items() if nc.get(k, 0) != int(r['sampled_copies']) or int(r['sampled_copies']) > CAPMAX]
        badm = [k for k, r in tested.items() if ks.get(k) and r['k2p_cpg_to_consensus_median'] != '' and abs(float(np.median(ks[k])) - float(r['k2p_cpg_to_consensus_median'])) > 1e-4]
        g.check(not badn and not badm, f'copies_{G}', f'{sum(nc.values())} copy rows, {len(tested)} tested units; count mismatches {len(badn)} {badn[:3]}; median mismatches {len(badm)} {badm[:3]}')
        # (6) landscape
        land = collections.Counter()
        for r in rd(os.path.join(D, f'sat_profiles_landscape_{G}.tsv')):
            if r['scope'] == 'family': land[r['scope_id']] += int(r['copies_sampled'])
        badl = [k[1] for k, r in tested.items() if k[0] == 'family' and land.get(k[1], 0) != int(r['sampled_copies'])]
        g.check(not badl, f'landscape_{G}', f'{len(land)} families in the landscape; sampled-copy mismatches {badl[:5]}')
        # (7) partition
        badp = []
        for r in rd(os.path.join(D, f'sat_profiles_partition_{G}.tsv')):
            if r['share_between'] != '' and abs(float(r['share_between']) + float(r['share_within']) - 1) > 0.002: badp.append(r['parent_id'])
            if int(r['defining_columns']) != (len(r['defining_positions'].split(';')) if r['defining_positions'] else 0): badp.append(r['parent_id'])
        g.check(not badp, f'partition_{G}', f'parents with share or count mismatches: {badp[:5] or "-"}')
    p = os.path.join(D, 'sat_profiles_pairs.tsv')
    if os.path.exists(p):
        import re
        okl = re.compile(r'^(family|subfamily|letter)(_(family|subfamily|letter))?_(cross_species|within_genome)$')
        rows = rd(p); badlev = [r['level'] for r in rows if r['level'] not in LEVELS and not okl.match(r['level'])]; badc = []
        for r in rows:
            if r['aligned_columns'] in ('', None): continue
            s = sum(int(r[f'cols_{k}']) for k in ('both_conserved', 'fixed_difference', 'variable_one', 'both_variable', 'intermediate'))
            if s != int(r['aligned_columns']): badc.append((r['unit_a'], r['unit_b']))
        have = {(r['unit_a'], r['unit_b']) for r in rows} | {(r['unit_b'], r['unit_a']) for r in rows}
        missn = [x for x in NAMED if x not in have]
        g.check(not badlev and not badc and not missn, 'pairs', f'{len(rows)} rows {dict(collections.Counter(r["level"] for r in rows))}; bad level {badlev[:3]}; class sums off {badc[:3]}; named pairs missing {missn or "-"}')
    else: g.say('INFO', 'pairs', 'sat_profiles_pairs.tsv not written yet (joint stage)')
    g.done()


def main():
    ap = argparse.ArgumentParser(); sp = ap.add_subparsers(dest='cmd', required=True); x = sp.add_parser('gprof')
    x.add_argument('--dest', required=True); x.add_argument('--genomes', nargs='+', default=['Gar', 'Mac']); x.add_argument('--tree', default='')
    x.add_argument('--defs-dirs', nargs='*')
    a = ap.parse_args(); gprof(a)


if __name__ == '__main__':
    main()
