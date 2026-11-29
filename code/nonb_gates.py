#!/usr/bin/env python3
"""nonb_gates.py (SatChain v5.0, lane F6, NEW 2026-11-30; round F6b the same day): CHECK gnonb of the non-B lane. Same convention as
gates_v50.py (its Gate class is imported, that file is not edited): PASS | FAIL | INFO <item> <text>, logs/gate_gnonb.json / .txt,
exit 1 on a FAIL.

WHAT IT IS: a CONSISTENCY CHECK OF THE RUN'S OWN TABLES against the code and the settings. Everything that can be recomputed is
recomputed (validation per cell, parameter-set id, unions, feature overlaps, BH and calls of the chromosome-end family); a stored flag
is compared, never trusted. WHAT IT IS NOT: a tamper-proof seal. A consistent hand edit of RAW values (a candidate's coordinates, the
counts of a control cell, a permutation P) cannot be seen here: that is out of scope. Only a rerun of the stage answers it.
The check belongs to the lane only: it is NOT one of the mandatory classification gates of the chain and no other stage waits for it.
The driver stops a run at any stage that exits non-zero, so a FAIL here stops the run at gnonb: see the stage text in dag/stages.toml
for the stages that come after it.

gnonb checks:
  schema        the tables of spec section 4 and the lane's own tables exist with their columns; every header states its claim tier
  coverage      every scanned sequence has one coverage row per implemented track; n_candidates = its candidate rows; a tool of the
                survey that is not implemented has a track_status row (NOT_IMPLEMENTED), never a zero
  no_double     candidate_union_bp of a coverage row = the interval union of its candidate rows, <= the sequence length; bp_by_feature and
                junction_spanning of every candidate are RECOMPUTED from its coordinates and the unit's features (nonB_unit_features.tsv);
                crosses_boundary and the bp on each side of a junction candidate are recomputed from its coordinates and the boundary; in
                the locus table candidate_union_bp <= analysed_bp and equals the union recomputed from the genomic candidates
  parameter_set the id is RECOMPUTED from the settings (nonb_common.parameter_set) and must be the one id on every row, cell and manifest
  control_design the REQUIRED control cells (track x category x n) are regenerated from the code (nonb_controls.required_cells): every
                required cell is in nonB_validation_cells.tsv EXACTLY ONCE with at least the required n, and no other cell row exists;
                the design hash of nonB_manifest.json equals the regenerated one. So cells cannot be removed, diluted or erased unseen.
  validation    each cell is judged ALONE on its own counts (never summed across rows); the result per track must equal
                method_validation of nonB_tracks.tsv and of every row
  ceiling       status values are of the evidence vocabulary; nothing above SUPPORTED_PROVISIONAL while the reference check of the track is
                outstanding; and NO row of a track whose cells do not give VALIDATED carries SUPPORTED_PROVISIONAL (failed evidence is
                never promoted: such rows are UNRESOLVED)
  ends          the BH family of the chromosome-end table holds only primary tracks that pass their cells; q_BH and the calls are
                recomputed from the per-test P of the family rows; no row outside the family is called; no P is below 1 / (draws + 1);
                the matched-window table is descriptive (no row above UNRESOLVED) and its interval verdicts agree with its numbers
  wording       every row carries the caption `predicted, not confirmed`; no table says that a structure "forms"
  scale         slipped-strand tracks are not aggregated per locus / family; compounds carry no slipped-strand candidate
usage: nonb_gates.py gnonb --tree <run root> [--nonb DIR] [--control-n N]     (--control-n: the n per control cell the run was asked for;
       default = nonb_controls.N_PER_CELL, the value a real run must have; tests state their smaller n)"""
import argparse, collections, json, os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import layers_common as LC, evidence_status as ES, nonb_common as NB, nonb_controls as CT
from gates_v50 import Gate

ABOVE = ('SUPPORTED', 'NOT_DETECTED_WITH_VALIDATED_POWER'); Q = 0.05
FORBIDDEN = re.compile(r'\b(forms|formed in vivo|folds into|adopts the structure in|proves|confirmed structure)\b', re.I)


def head_lines(path):
    out = []
    with open(path, encoding='utf-8') as fh:
        for l in fh:
            if not l.startswith('#'): break
            out.append(l)
    return out


def bh(ps):
    m = len(ps); order = sorted(range(m), key=lambda i: ps[i]); out = [1.0] * m; prev = 1.0
    for r in range(m - 1, -1, -1):
        i = order[r]; prev = min(prev, ps[i] * m / (r + 1)); out[i] = prev
    return out


def gnonb(a):
    g = Gate(a.tree, 'gnonb'); D = a.nonb or os.path.join(a.tree, 'epath', 'nonb'); P = lambda f: os.path.join(D, f); p = NB.params(); checked = set(p.get('reference_checked_tracks') or ()); PS = NB.parameter_set(p)
    need = {'E_module_nonB_representative_predictions.tsv': NB.PRED_COLS[:20], 'E_module_nonB_junction_candidates.tsv': NB.JUNC_COLS[:15], 'nonB_tracks.tsv': NB.TRACK_COLS, 'nonB_validation_cells.tsv': LC.CELL_COLS,
            'nonB_occurrences.tsv': NB.OCC_COLS, 'nonB_genomic_candidates.tsv': ['genome', 'chrom', 'start0', 'end', 'track'], 'nonB_analysed_intervals.tsv': ['genome', 'chrom', 'start0', 'end'],
            'nonB_unit_features.tsv': ['genome', 'entity_id', 'view', 'representative_kind', 'sequence_hash', 'feature_start0', 'feature_end0', 'feature_id']}
    opt = {'E_module_nonB_variant_support.tsv': ['family_id', 'row_type', 'track', 'eligible_copies', 'sampled_copies', 'fraction_retaining', 'status'],
           'satDNA_nonB_composition_by_locus.tsv': ['run_id', 'track', 'n_candidates', 'candidate_union_bp', 'analysed_bp', 'candidate_bp_per_analysed_bp', 'overlap_bp_with_other_tracks', 'status'],
           'satDNA_nonB_composition_by_family.tsv': ['catalogue_family', 'track', 'n_loci', 'candidate_union_bp', 'analysed_bp', 'abundance_weighted_bp_per_analysed_bp', 'status'],
           'nonB_chromosome_end_association.tsv': ['scope', 'track', 'statistic', 'label_basis', 'bh_family', 'family_membership', 'P_empirical_two_sided', 'q_BH', 'call', 'status'],
           'nonB_chromosome_end_matched_windows.tsv': ['track', 'unit_density', 'window_density_q025', 'window_density_q975', 'unit_against_windows', 'status'],
           'E_module_nonB_deep_thermodynamics.tsv': ['id', 'model', 'temperature_c', 'sodium_molar', 'status']}
    miss = [f for f in list(need) + ['nonB_manifest.json'] if not os.path.exists(P(f))]
    if miss: g.check(False, 'gnonb_tables', f'missing in {D}: {miss} (stage nonb_scan)'); g.done()
    bad = []; noclaim = []; present = list(need) + [f for f in opt if os.path.exists(P(f))]; TAB = {}
    def rows(f):
        if f not in TAB: TAB[f] = LC.rd(P(f))
        return TAB[f]
    for f in present:
        h = LC.header(P(f)); want = need.get(f) or opt[f]; m = [c for c in want if c not in h]
        if m: bad.append(f'{f}: {m}')
        if not any('claim tier' in l for l in head_lines(P(f))): noclaim.append(f)
    g.check(not bad and not noclaim, 'gnonb_schema', f'{len(present)} tables ({len(present) - len(need)} of the later stages present); columns missing: {bad or "none"}; tables without a claim tier in the header: {noclaim or "none"}')
    if bad: g.done()
    T = rows('nonB_tracks.tsv'); impl = [t['track'] for t in T if t['implementation_state'] == 'IMPLEMENTED']; notimpl = [t['track'] for t in T if t['implementation_state'] == 'NOT_IMPLEMENTED']
    PR = rows('E_module_nonB_representative_predictions.tsv'); JU = rows('E_module_nonB_junction_candidates.tsv'); man = json.load(open(P('nonB_manifest.json'), encoding='utf-8'))
    # ---- coverage
    cov = {}; cand = collections.defaultdict(list); untested = 0
    for r in PR:
        k = (r['genome'], r['entity_id'], r['view'], r['representative_kind'], r['sequence_hash'], r['track'])
        if r['row_type'] == 'coverage':
            if r['track'] == 'ALL': untested += 1
            else: cov[k] = r
        elif r['row_type'] == 'candidate': cand[k].append(r)
    units = {k[:5] for k in cov}; lack = [u for u in units if any(u + (t,) not in cov for t in impl)]; orphan = [k for k in cand if k not in cov]
    wrongn = [k for k, r in cov.items() if r['status'] != 'NOT_TESTED' and int(r['n_candidates'] or 0) != len(cand.get(k, []))] + [k for k, r in cov.items() if r['status'] == 'NOT_TESTED' and cand.get(k)]
    ts = {r['track'] for r in PR if r['row_type'] == 'track_status' and r['implementation_state'] == 'NOT_IMPLEMENTED'}
    g.check(not lack and not orphan and not wrongn and set(notimpl) <= ts and bool(units) and set(impl) == set(NB.track_names(p)), 'gnonb_coverage',
            f'{len(units)} scanned sequences x {len(impl)} tracks (registry of the code: {len(NB.track_names(p))}); sequences lacking a coverage row: {len(lack)}; candidates without a coverage row: {len(orphan)}; n_candidates differing from the candidate rows: {len(wrongn)}; '
            f'{untested} entities NOT_TESTED as a whole (with a reason); NOT_IMPLEMENTED track rows {len(ts)} of {len(notimpl)}')
    # ---- no base twice; junction_spanning recomputed from coordinates
    feats = collections.defaultdict(list)
    for r in rows('nonB_unit_features.tsv'): feats[(r['genome'], r['entity_id'], r['view'], r['representative_kind'], r['sequence_hash'])].append((int(r['feature_start0']), int(r['feature_end0']), r['feature_id']))
    badu = []; badf = []; nof = 0
    for k, r in cov.items():
        if r['status'] == 'NOT_TESTED': continue
        u = NB.union_bp([(int(c['candidate_start0']), int(c['candidate_end0'])) for c in cand.get(k, [])])
        if u != int(r['candidate_union_bp'] or 0) or u > int(r['sequence_bp']): badu.append(k[1:4] + (k[5], u, r['candidate_union_bp']))
    for k, v in cand.items():
        fl = sorted(feats.get(k[:5], []))
        if not fl: nof += len(v); continue
        for c in v:
            s, e = int(c['candidate_start0']), int(c['candidate_end0']); parts = [(fid, min(e, b) - max(s, a_)) for a_, b, fid in fl if min(e, b) > max(s, a_)]
            if ';'.join(f'{i}:{b}' for i, b in parts) != c['bp_by_feature'] or (c['junction_spanning'] == 'true') != (len(parts) > 1) or int(c['spans_features'] or 0) != len(parts) or sum(b for _, b in parts) != int(c['candidate_bp']): badf.append((k[1], k[5], c['candidate_start0'], c['bp_by_feature']))
    jbad = []
    win = {r['junction_id']: r for r in JU if r['row_type'] == 'window'}
    for r in JU:
        if r['row_type'] != 'candidate': continue
        w = win.get(r['junction_id'])
        if not w: jbad.append(r['junction_id']); continue
        b = str(w['boundary0']).split('-'); lo = int(w['window_start0']); b0 = int(b[0]) - lo; b1 = int(b[-1]) - lo; s, e = int(r['candidate_start0']), int(r['candidate_end0'])
        if (r['crosses_boundary'] == 'true') != (s < b0 and e > b1) or int(r['bp_left_of_boundary']) != max(0, min(e, b0) - s) or int(r['bp_right_of_boundary']) != max(0, e - max(s, b1)) or int(r['candidate_genome_start0']) != lo + s or int(r['candidate_bp']) != e - s: jbad.append(r['junction_id'])
    msg = (f'coverage unions recomputed: {len(cov)} rows, {len(badu)} differ {badu[:2]}; bp_by_feature / junction_spanning recomputed from the unit features: {sum(map(len, cand.values())) - nof} candidates, {len(badf)} differ {badf[:2]}, {nof} candidates of units without a feature row; '
           f'junction candidates recomputed from coordinates and boundary: {len(jbad)} differ {jbad[:2]}')
    lp = P('satDNA_nonB_composition_by_locus.tsv'); lbad = []
    if os.path.exists(lp):
        import nonb_compose as NC
        loc = rows('satDNA_nonB_composition_by_locus.tsv'); layers = {}
        for r in loc:
            if r['status'] == 'NOT_TESTED': continue
            if int(r['candidate_union_bp']) > int(r['analysed_bp']): lbad.append((r['run_id'], r['track'], 'union above analysed bp')); continue
            if r['genome'] not in layers: layers[r['genome']] = NC.Layer(r['genome'], D)      # the candidate tables are read once per genome
            L = layers[r['genome']]; s, e = int(r['start0']), int(r['end'])
            seen = {(x['start0'], x['end'], x['strand']) for x in L.within(L.cand, r['chrom'], s, e) if x['track'] == r['track']}; u = NB.union_bp([(max(x[0], s), min(x[1], e)) for x in seen])
            if u != int(r['candidate_union_bp']) or len(seen) != int(r['n_candidates']): lbad.append((r['run_id'], r['track'], u, r['candidate_union_bp']))
        msg += f'; locus table: {sum(1 for r in loc if r["status"] != "NOT_TESTED")} rows recomputed from the genomic candidates, {len(lbad)} differ {lbad[:2]}'
    g.check(not badu and not badf and not jbad and not lbad and not nof, 'gnonb_no_double_count', msg)
    # ---- parameter set: recomputed from the settings
    allps = collections.Counter(); files = [f for f in present if f not in ('nonB_validation_cells.tsv', 'nonB_occurrences.tsv', 'nonB_analysed_intervals.tsv', 'E_module_nonB_deep_thermodynamics.tsv', 'nonB_unit_features.tsv', 'nonB_chromosome_end_matched_windows.tsv')]
    for f in files:
        for r in rows(f):
            if 'parameter_set' in r: allps[r['parameter_set']] += 1
    cells = rows('nonB_validation_cells.tsv'); cps = {r['method_key'] for r in cells}
    g.check(set(allps) == {PS} and cps <= {PS} and man.get('parameter_set') == PS, 'gnonb_parameter_set', f'id recomputed from the settings: {PS}; in the rows of {len(files)} tables {dict(allps)}; in the control cells {sorted(cps)}; in the manifest {man.get("parameter_set")}')
    # ---- required control design, regenerated from the code
    nreq = a.control_n or CT.N_PER_CELL; req = {(t, kd, c): n for t, kd, c, n in CT.required_cells(p, nreq)}; have = collections.Counter((r['method'], r['kind'], r['cell']) for r in cells)
    missing = [k for k in req if have[k] == 0]; dup = [k for k, n in have.items() if n > 1]; extra = [k for k in have if k not in req]
    small = [(r['method'], r['cell'], r['n'], req[(r['method'], r['kind'], r['cell'])]) for r in cells if (r['method'], r['kind'], r['cell']) in req and int(float(r['n'] or 0)) < req[(r['method'], r['kind'], r['cell'])]]
    hsh = CT.design_hash(p, nreq); hok = man.get('control_design_hash') == hsh and int(man.get('control_n') or 0) == nreq
    g.check(not missing and not dup and not extra and not small and hok, 'gnonb_control_design',
            f'required design regenerated from the code: {len(req)} cells (n per cell {nreq}); missing {len(missing)} {missing[:2]}; present more than once {len(dup)} {dup[:2]}; rows that are not required cells {len(extra)} {extra[:2]}; '
            f'below the required n {len(small)} {small[:2]}; design hash of the manifest {man.get("control_design_hash")} (n {man.get("control_n")}) against {hsh} (n {nreq})')
    # ---- validation recomputed, each cell alone
    rec = {t: v[0] for t, v in CT.judge(cells).items()} if cells else {}
    for t in impl:
        if any(k[0] == t for k in missing) or t not in rec: rec[t] = 'PROVISIONAL'      # a track without its required cells is never VALIDATED here
    diff = [(t['track'], t['method_validation'], rec.get(t['track'], 'PROVISIONAL')) for t in T if t['implementation_state'] == 'IMPLEMENTED' and t['method_validation'] != rec.get(t['track'], 'PROVISIONAL')]
    rowdiff = collections.Counter()
    for f in present:
        for r in rows(f):
            if r.get('track') in rec and r.get('method_validation') and r['method_validation'] != rec[r['track']]: rowdiff[(f, r['track'], r['method_validation'])] += 1
    g.check(not diff and not rowdiff, 'gnonb_validation_recomputed', f'{len(cells)} control cells, {len(rec)} tracks, each cell judged alone ({dict(collections.Counter(rec.values()))}); registry differs: {diff[:4]}; rows differ: {dict(list(rowdiff.items())[:4])}')
    failing = sorted(t for t, v in rec.items() if v == 'FAILED_VALIDATION')
    if failing: g.say('INFO', 'gnonb_tracks_failing_cells', f'{len(failing)} tracks fail a fixture control cell ({NB.FAILS_TEXT}): their rows are UNRESOLVED, recorded and never promoted: {", ".join(failing)}')
    # ---- ceiling and vocabulary; failed evidence is never promoted
    voc = collections.Counter(); above = []; promoted = collections.Counter(); allrows = 0
    for f in present:
        for r in rows(f):
            st = r.get('status')
            if st is None: continue
            allrows += 1; t = r.get('track')
            if st not in ES.STATUS: voc[(f, st)] += 1
            elif st in ABOVE and not (t in checked and rec.get(t) == 'VALIDATED'): above.append((f, t, st))
            elif st == 'SUPPORTED_PROVISIONAL' and t in impl and rec.get(t) != 'VALIDATED': promoted[(f, t, rec.get(t))] += 1
    g.check(not voc and not above and not promoted, 'gnonb_ceiling', f'{allrows} status values; outside the evidence vocabulary: {dict(voc)}; above SUPPORTED_PROVISIONAL while the reference check is outstanding: {len(above)} {above[:3]}; '
            f'SUPPORTED_PROVISIONAL rows of tracks whose cells do not give VALIDATED: {sum(promoted.values())} {dict(list(promoted.items())[:3])}; tracks marked reference-checked: {sorted(checked) or "none"}')
    # ---- chromosome-end family, BH and calls recomputed; matched windows descriptive
    if 'nonB_chromosome_end_association.tsv' in present:
        AS = rows('nonB_chromosome_end_association.tsv'); prim, _ = NB.family_tracks(p); okfam = {t for t in prim if rec.get(t) == 'VALIDATED'}; fam = collections.defaultdict(list); ebad = []
        for r in AS:
            Pv = r.get('P_empirical_two_sided')
            if Pv and r.get('permutations') and float(Pv) < 1 / (int(r['permutations']) + 1) - 1e-9: ebad.append((r['track'], 'P below 1 / (draws + 1)'))
            if r.get('bh_family'):
                if r['track'] not in okfam: ebad.append((r['track'], 'in the BH family although it is not a primary track that passes its cells'))
                elif not Pv: ebad.append((r['track'], 'family row without P'))
                else: fam[r['bh_family']].append(r)
            elif r.get('call') == 'association_called' or r.get('q_BH') or (r.get('status') == 'SUPPORTED_PROVISIONAL'): ebad.append((r['track'], 'called, q or SUPPORTED_PROVISIONAL outside the BH family'))
        nt = 0
        for name, rs in fam.items():
            for r, qv in zip(rs, bh([float(r['P_empirical_two_sided']) for r in rs])):
                nt += 1; called = qv <= Q
                if abs(qv - float(r['q_BH'] or -1)) > 2e-4 or (r['call'] == 'association_called') != called or (r['status'] == 'SUPPORTED_PROVISIONAL') != called: ebad.append((r['track'], f'q {r["q_BH"]} call {r["call"]} status {r["status"]}; recomputed q {qv:.4f}'))
        mwbad = []
        for r in (rows('nonB_chromosome_end_matched_windows.tsv') if 'nonB_chromosome_end_matched_windows.tsv' in present else []):
            if r['status'] not in ('UNRESOLVED', 'NOT_TESTED'): mwbad.append((r['track'], r['status'])); continue
            if r['status'] == 'UNRESOLVED':
                v, lo, hi = float(r['unit_density']), float(r['window_density_q025']), float(r['window_density_q975']); want = 'above_the_interval' if v > hi else 'below_the_interval' if v < lo else 'within_the_interval'
                if r['unit_against_windows'] != want: mwbad.append((r['track'], r['unit_against_windows'], want))
        g.check(not ebad and not mwbad, 'gnonb_ends', f'{len(AS)} rows; BH families {len(fam)} with {nt} tests of tracks {sorted(okfam) or "none"}: q and calls recomputed from the per-test P, {len(ebad)} differ {ebad[:3]}; '
                f'matched-window rows above UNRESOLVED or with a verdict that contradicts their numbers: {len(mwbad)} {mwbad[:2]}')
    # ---- wording
    nocap = collections.Counter(); forb = []
    for f in present:
        if f in ('nonB_validation_cells.tsv', 'nonB_occurrences.tsv', 'nonB_analysed_intervals.tsv', 'nonB_tracks.tsv', 'nonB_genomic_candidates.tsv', 'nonB_unit_features.tsv'): continue
        for r in rows(f):
            if NB.CAPTION not in (r.get('caption') or ''): nocap[f] += 1
    for f in present:
        with open(P(f), encoding='utf-8') as fh:
            for i, l in enumerate(fh):
                if l.startswith('#') or i < 3:
                    m = FORBIDDEN.search(l)
                    if m: forb.append((f, m.group(0)))
    wd = collections.Counter(bool(FORBIDDEN.search(r.get('wording') or '')) for r in PR)
    g.check(not nocap and not forb and not wd[True], 'gnonb_wording', f'rows without the caption "{NB.CAPTION}": {dict(nocap) or 0}; claim words in headers: {forb or "none"}; in the wording column: {wd[True]}')
    # ---- scale
    sl = [r for r in PR if r['row_type'] == 'candidate' and r['entity_type'] == 'compound' and r['structure_class'] == 'slipped_strand']; agg = []
    for f in ('satDNA_nonB_composition_by_locus.tsv', 'satDNA_nonB_composition_by_family.tsv'):
        if f in present: agg += [(f, r['track']) for r in rows(f) if r['structure_class'] == 'slipped_strand' and (r['status'] != 'NOT_TESTED' or r.get('n_candidates'))]
    g.check(not sl and not agg, 'gnonb_slipped_scale', f'slipped-strand candidates on compounds (array scale): {len(sl)}; slipped-strand tracks aggregated per locus / family: {len(agg)}')
    g.data.update(parameter_set=PS, validation=rec, tables=present, scope='consistency check of the run tables against code and settings; not a tamper-proof seal'); g.done()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); ap.add_argument('gate', choices=['gnonb']); ap.add_argument('--tree', required=True); ap.add_argument('--nonb', default='')
    ap.add_argument('--control-n', type=int, default=0); gnonb(ap.parse_args())


if __name__ == '__main__':
    main()
