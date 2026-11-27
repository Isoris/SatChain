"""ehmm_tables.py (2026-11-22) - RESULTS tables of the E-family HMM lane from RESULTS/ehmm_state.pkl (written by ehmm_build.py).
Writes RESULTS/: EHMM_FAMILY_VALIDATION_2026-11-22.tsv (one row per family), ehmm_scores.tsv (every scored window), ehmm_boundaries.tsv
(per copy / POS window), ehmm_split.tsv (block -> fold), ehmm_module_order.tsv (per block), ehmm_preview_calls.tsv (preview recognition on
the pilot arrays, all calls with their bookkeeping), models_not_released/<FAM>_trained_<status>.ehmm (documentation of FAIL models).
usage: python -I ehmm_tables.py (no arguments)"""
import sys, os, site, pickle
sys.path.append(site.getusersitepackages()); HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import ehmm_core as H
LANE = os.path.dirname(HERE); RES = f'{LANE}/RESULTS'
TE_REPORT = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18/extras/TE_identity_check_2026-11-22/REPORT_TE_identity_check_2026-11-22.txt'


def write(path, rows):
    if not rows: open(path, 'w').write(''); return
    keys = []
    for r in rows:
        for k in r:
            if k not in keys: keys.append(k)
    with open(path, 'w', newline='\n') as fh:
        fh.write('\t'.join(keys) + '\n')
        for r in rows: fh.write('\t'.join(str(r.get(k, '')) for k in keys) + '\n')


def origin(o):
    """provisional origin axis (spec 6). The TE identity check (2026-11-22) examined TE_00002102_LTR, TE_00000306, TE_00000235 and the
    LG08/LG25 word; none of the six pilot families is among its items -> no TE evidence either way. Rule of the lane prompt: default
    tandem-repeat-associated only if the core was discovered between primitive tracts (compounds_v4 interruption of an (AC)n compound,
    neighbour tract unit AC/CA on both sides in the training MSA) and there is no other evidence; otherwise unresolved."""
    te = open(TE_REPORT).read() if os.path.exists(TE_REPORT) else ''
    fam = o['fam']; mentioned = fam in te
    tr = o.get('train_R') or {}
    between = bool(tr.get('profile')) and (tr.get('unitL') or '') in ('AC', 'CA') and (tr.get('unitR') or '') in ('AC', 'CA')
    if mentioned: return 'unresolved', 'named in the TE identity check report: read it before assigning'
    if between: return 'tandem-repeat-associated', f'core discovered as an interruption between (AC)n tracts (flank units {tr.get("unitL")}/{tr.get("unitR")}); TE identity check 2026-11-22 did not examine this family; no EDTA-overlap use'
    return 'unresolved', 'no reproducible core' if not tr.get('profile') else 'flank units not primitive AC/CA on both sides'


if __name__ == '__main__':
    O = pickle.load(open(f'{RES}/ehmm_state.pkl', 'rb'))
    fam_rows, scores, bnds, split, mods, calls = [], [], [], [], [], []
    os.makedirs(f'{RES}/models_not_released', exist_ok=True)
    for fam, o in O.items():
        m = o.get('metrics', {}); fb = o.get('foldB', {}); ms = o.get('mod_summary', {}); tr = o.get('train_R') or {}
        og, oe = origin(o)
        row = dict(genome=o['G'], family=fam, family_role=o['role'], status=o['status'], status_reason=o['reason'], v4_reference=o['ref'],
                   pilot_core_all_copies=o['pilot_core'], train_core=tr.get('profile', ''), core_bp=len(tr.get('profile') or ''),
                   core_unique_bases=tr.get('unique', ''), anchor_train=tr.get('anchor', ''), anchor_share_train=tr.get('anchor_share', ''),
                   terminal_L=tr.get('ambL_seq', ''), terminal_R=tr.get('ambR_seq', ''), flank_unit_L=tr.get('unitL', ''), flank_unit_R=tr.get('unitR', ''),
                   provisional_core_5_11bp=5 <= len(tr.get('profile') or '') <= 11, n_train=o['n_train'], n_heldout=o['n_test'],
                   blocks_train=sum(1 for s in o['split'] if s['fold'] == 'train'), blocks_heldout=sum(1 for s in o['split'] if s['fold'] == 'held-out'),
                   heldout_core_bearing_n=(o.get('heldout_core_bearing') or {}).get('n', ''), heldout_core_bearing_sens=(o.get('heldout_core_bearing') or {}).get('sens', ''),
                   neg_shuffle_identical_dropped=o.get('neg_shuffle_identical_dropped', ''), origin_provisional=og, origin_evidence=oe)
        row.update({k: (v if not isinstance(v, dict) else ';'.join(f'{a}:{b}' for a, b in v.items())) for k, v in m.items()})
        row.update({f'foldB_{k}': v for k, v in fb.items()}); row.update({f'modules_{k}': v for k, v in ms.items()})
        fam_rows.append(row)
        for x in o.get('scores', []): scores.append(dict(genome=o['G'], **x))
        for x in o.get('bounds', []): bnds.append(dict(genome=o['G'], **x))
        split += o['split']; mods += o.get('mod_rows', []); calls += o.get('calls', [])
        if 'prof' in o and o['status'] == 'FAIL':
            H.write_model(f'{RES}/models_not_released/{fam}_trained_FAIL.ehmm', o['prof'], dict(family=fam, status='FAIL - NOT RELEASED, documentation only', reason=o['reason']))
    write(f'{RES}/EHMM_FAMILY_VALIDATION_2026-11-22.tsv', fam_rows); write(f'{RES}/ehmm_scores.tsv', scores); write(f'{RES}/ehmm_boundaries.tsv', bnds)
    write(f'{RES}/ehmm_split.tsv', split); write(f'{RES}/ehmm_module_order.tsv', mods)
    rel = {f: o['status'] for f, o in O.items()}
    for c in calls: c['family_status'] = rel[c['family']]; c['preview_counted'] = c['bookkeeping'] == 'kept' and rel[c['family']] in ('PASS', 'PROVISIONAL')
    write(f'{RES}/ehmm_preview_calls.tsv', calls)
    print('tables written', len(fam_rows), len(scores), len(bnds), len(mods), len(calls))
