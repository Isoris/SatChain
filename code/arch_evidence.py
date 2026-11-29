#!/usr/bin/env python3
"""arch_evidence.py (SatChain v5.0, 2026-11-26; NEW): evidence status of the structures the architecture layer calls by rule.

Reads the architecture tables of a run (loci.tsv, composite_units.tsv, level5_loci.tsv, unit_period.tsv, level4_type_order.tsv,
level1_runs.tsv, multi_family_units.tsv, assoc_edges_fine.tsv, assoc_edges_per_locus_fine.tsv; optional: the run-pair table) and
writes NEW tables only. No class, threshold or legacy column is changed: arch_class is copied next to every row for the join
(keys: genome + locus_id; edges: genome + edge).

  arch_evidence_controls.tsv   per method and size: POS- recovery, NEG- call rates, VALIDATED / PROVISIONAL / FAILED_VALIDATION
  arch_evidence_power.tsv      per method, planted case and cell (units x divergence x jitter x spacer length): call rate and
                               the measured value (5th percentile, median, 95th) next to the criterion
  arch_evidence_loci.tsv       one row per locus and structure type: observed, measured values, evidence_status, status_reason,
                               method, method_validation (at the size of the locus), the power of the locus's own cell
  arch_evidence_edges.tsv      the genome-wide edges of the association graph with the correction columns (BH on the normal p of z,
                               BH on the permutation p, Bonferroni) and an evidence status per edge
  arch_evidence_confusion.tsv  existing class x structure x evidence status (counts per genome)
  arch_evidence_promoted.tsv   the SUPPORTED rows: the only rows a later stage may copy
  arch_evidence_block_pairs.tsv  (decision AR2) one row per pair of units (adjacent, and two apart): interruption identity and
                               extent, junction phases, orientation, unit length ratio, testable flag; keyed genome + locus_id + unit_i + unit_j
  arch_evidence_assoc_real_null.tsv  NEG-real-composition-shuffled-order (with --assoc-null N): edges called when every locus string
                               is shuffled once; and the check that the copied test reproduces the stored edge table
  arch_evidence_copy_check.tsv (with --fasta-check N) the copied 13-mer measurement against the stored same_sequence_share
  arch_evidence_MANIFEST.json  inputs with md5, thresholds fingerprint, seeds, counts

Controls: computed in this run (arch_planted.run_controls) or read from --controls <dir> when their thresholds fingerprint equals
the one of the code in use (otherwise the run stops: controls of other thresholds are not the controls of this run).
Statuses: evidence_status.py. A structure that failed its test is NOT_DETECTED_WITH_VALIDATED_POWER only when the method is
validated at the size of the locus and planted POS- cases of the locus's own cell are recovered at >= MIN_POWER.
usage: python -B -P -X utf8 arch_evidence.py --arch <architecture dir> --out <dir> [--controls <dir>] [--reps 20] [--seed 1]
                                             [--runpair <RUN_PAIR_CONCORDANCE_ALL tsv>] [--assoc-null 3] [--fasta-check 40] [--quick]"""
import os, sys, csv, json, math, random, hashlib, argparse, collections, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import evidence_status as ES
import arch_planted as AP
import array_architecture as AA
import array_levels as AL
import arch_block_homology as BH
import module_order as MO
csv.field_size_limit(1 << 30)
MIN_EDGE_LOCI = 3   # an adjacency is given a status only when it is seen in at least as many loci as the planted adjacency (3): one array repeating a unit is one observation
MIN_CELL_N = 20     # planted POS- cases a cell needs before its recovery is used for an absence statement (the gate checks the same number)
STRUCTURES = ['recurrent_spacer_sequence', 'regular_unit_length', 'recurrent_composite_unit', 'recurrent_spacer_flag', 'unit_period_vs_random_positions', 'unit_period_given_interruption_lengths',
              'spacer_orientation_coupled', 'unit_composition_similarity', 'alternating_unit_types', 'multi_block_unit', 'multi_family_motif', 'over_represented_adjacency', 'adjacent_runs_one_array', 'architecture_order_recurrence',
              'adjacent_interruptions_same_extent', 'shared_junction_architecture', 'repeated_composite_unit_sequence']   # the last three: decisions AR2 / AR3 (arch_block_homology.py)
LEGACY_STRUCTURE = {'unit_composition_similarity': 'unit_grammar'}      # decision AR5: renamed structures keep their old name in a column
LOC_COLS = ['genome', 'locus_id', 'chrom', 'arch_class', 'class_subtype', 'structure', 'observed', 'measured', 'tested', 'test_passed', 'evidence_status', 'status_reason', 'method', 'method_validation', 'validation_size',
            'cell', 'cell_power', 'cell_power_n', 'structure_legacy_name']


def rd(p): return list(csv.DictReader(open(p, newline='', encoding='utf-8'), delimiter='\t'))
def md5(p):
    h = hashlib.md5()
    with open(p, 'rb') as fh:
        for b in iter(lambda: fh.read(1 << 22), b''): h.update(b)
    return h.hexdigest()
def fnum(x, d=None):
    try: return float(x)
    except (TypeError, ValueError): return d
def log(*a): print(time.strftime('%H:%M:%S'), *a, flush=True)


# ------------------------------------------------------------------------------------------------ controls
def load_controls(a):
    fp = AP.fingerprint()
    if a.controls:
        mf = os.path.join(a.controls, 'arch_evidence_controls_manifest.json')
        if not os.path.exists(mf): sys.exit(f'{mf} missing: no controls there')
        M = json.load(open(mf))
        if M['fingerprint'] != fp: sys.exit(f'controls in {a.controls} were computed with other thresholds (fingerprint {M["fingerprint"]}, code {fp}): rerun arch_planted.py')
        pnc = os.path.join(a.controls, 'arch_evidence_neg_categories.tsv'); NEGCAT[:] = rd(pnc) if os.path.exists(pnc) else []
        CT = rd(os.path.join(a.controls, 'arch_evidence_controls.tsv')); PW = rd(os.path.join(a.controls, 'arch_evidence_power.tsv')); src = dict(M, source=os.path.abspath(a.controls))
        for r in PW:
            for k in ('units', 'divergence_pct', 'jitter_pct', 'spacer_bp', 'n', 'called'): r[k] = int(r[k]) if r[k] not in ('', None) else ''
        for r in CT:
            if 'weakest_pos_cell_n' not in r: sys.exit(f'controls in {a.controls} predate the per-cell validation rule (2026-11-29): rerun arch_planted.py')
            for k in ('pos_n', 'pos_recovered', 'worst_neg_n', 'worst_neg_called', 'weakest_pos_cell_n', 'weakest_pos_cell_recovered'): r[k] = int(float(r[k] or 0))
    else:
        REC, PW, CT, AS = AP.run_controls(a.reps, a.seed, a.quick, log); NEGCAT[:] = AP.neg_category_table(REC, AS); src = dict(fingerprint=fp, reps=a.reps, seed=a.seed, quick=a.quick, planted_loci=len(REC), source='computed in this call')
    return CT + AP.missing_control_rows(CT), PW, src


class Power:
    """recovery of planted POS- cases in the cell of a locus"""
    def __init__(self, PW):
        self.rows = collections.defaultdict(list)
        for r in PW:
            if r['role'] == 'POS': self.rows[r['method']].append(r)
    def cell(self, method, units=None, spacer_bp=None, div_max=None, jit_max=None, variant=None, sizes=AP.UNIT_BINS):
        """the LOWEST call rate among the planted POS- cells of the method that match (an absence is stated for a whole range of
        divergence / jitter, so the weakest cell of that range is the power of the statement; a pooled rate would hide it).
        Returns (rate or None, planted cases of that cell, text)"""
        rows = self.rows.get(method, []); txt = []
        if units is not None:
            have = sorted({r['units'] for r in rows if r['units'] != ''}); b = [x for x in have if x <= units]
            if not b: return None, 0, f'no planted case with <= {units} units'
            rows = [r for r in rows if r['units'] == b[-1]]; txt.append(f'units {b[-1]}')
        if spacer_bp is not None and any(r['spacer_bp'] != '' for r in rows):
            sb = AP.spacer_bin(spacer_bp, sorted({r['spacer_bp'] for r in rows if r['spacer_bp'] != ''})); rows = [r for r in rows if r['spacer_bp'] == sb]; txt.append(f'interruption about {sb} bp')
        if div_max is not None: rows = [r for r in rows if r['divergence_pct'] == '' or r['divergence_pct'] <= div_max]; txt.append(f'divergence <= {div_max} %')
        if jit_max is not None: rows = [r for r in rows if r['jitter_pct'] == '' or r['jitter_pct'] <= jit_max]; txt.append(f'unit-length jitter <= {jit_max} %')
        if variant is not None: rows = [r for r in rows if variant(r['variant'])]
        rows = [r for r in rows if r['n']]
        if not rows: return None, 0, '; '.join(txt)
        w = min(rows, key=lambda r: r['called'] / r['n']); txt.append(f'weakest of {len(rows)} planted cell(s)')
        return w['called'] / w['n'], w['n'], '; '.join(txt)


def effective_validation(CT, method, n=None, genome=None):
    """validation of the method at the size of the object; the worse of it and of the genome's real-composition NEG- row (if any)"""
    v, size = AP.validation_of(CT, method, n); extra = [r for r in CT if r['method'] == method and str(r['size']) == f'NEG-real-composition-shuffled-order:{genome}']
    if extra and extra[0]['method_validation'] == 'FAILED_VALIDATION' and v == 'VALIDATED': return 'FAILED_VALIDATION', f'{size} + real composition of {genome}'
    if v == 'VALIDATED' and any(r['method'] == method and str(r['size']).startswith('MISSING-CONTROL') for r in CT): return 'PROVISIONAL', f'{size} + a missing control set'
    return v, size


# ------------------------------------------------------------------------------------------------ per-locus evidence
def evidence_rows(D, CT, PW, runpair=None, rng=None, seqget=None, seq_reason=''):
    """seqget = {genome: get(chrom, a, b)} for the sequence evidence of arch_block_homology.py; None (or a genome missing) = those three
    structures are NOT_TESTED with seq_reason: the observation needs the genome sequence, a missing input is never a negative."""
    T = AA.TH; LT = AL.TH; P = Power(PW); rng = rng or np.random.default_rng(1); dmax = AP.DESIGN['div_max']; jmax = AP.DESIGN['jit_max']
    LOC = rd(os.path.join(D, 'loci.tsv')); opt = lambda f: rd(os.path.join(D, f)) if os.path.exists(os.path.join(D, f)) else None
    L5 = {(r['genome'], r['locus_id']): r for r in (opt('level5_loci.tsv') or [])}; PER = {(r['genome'], r['locus_id']): r for r in (opt('unit_period.tsv') or [])}
    L4 = {(r['genome'], r['locus_id']): r for r in (opt('level4_type_order.tsv') or [])}; CU = collections.defaultdict(list); HO = collections.Counter(); have = {f: os.path.exists(os.path.join(D, f)) for f in
          ('level5_loci.tsv', 'unit_period.tsv', 'level4_type_order.tsv', 'composite_units.tsv', 'level1_runs.tsv', 'multi_family_units.tsv', 'assoc_edges_fine.tsv', 'assoc_edges_per_locus_fine.tsv')}
    for r in (opt('composite_units.tsv') or []): CU[(r['genome'], r['locus_id'])].append(r)
    for r in (opt('level1_runs.tsv') or []):
        if 'higher-order' in r.get('level1_call', ''): HO[(r['genome'], r['locus_id'])] += 1
    MF = collections.defaultdict(list)
    for r in (opt('multi_family_units.tsv') or []):
        if 'locus_id' in r: MF[(r['genome'], r['locus_id'])].append(r)
    EDG = edge_rows(D, CT) if have['assoc_edges_fine.tsv'] else []; ekey = {(r['genome'], r['edge']): r for r in EDG}; LE = collections.defaultdict(list)
    for r in (opt('assoc_edges_per_locus_fine.tsv') or []):
        e = ekey.get((r['genome'], r['edge']))
        if e: LE[(r['genome'], r['locus_id'])].append(e)
    RP = collections.defaultdict(list)
    for r in (runpair or []): RP[(r['genome'], r['locus_id'])].append(r)
    FEAT = collections.defaultdict(list); PAIRS = []
    if os.path.exists(os.path.join(D, 'features.tsv')):          # CHANGED 2026-11-29: read with or without the genome sequence (the order test of 13b needs no sequence; 14-16 stay behind the sequence getter)
        for r in rd(os.path.join(D, 'features.tsv')): FEAT[(r['genome'], r['locus_id'])].append(r)
    out = []
    def add(m, structure, method, observed, measured, tested, passed, n_size, cell, why_not_tested='', genome=None, extra_reason=''):
        val, vsize = effective_validation(CT, method, n_size, genome or m['genome']); rate, n, ctxt = cell if cell else (None, 0, '')
        if rate is not None: rate = round(rate, 3)
        if rate is not None and n < MIN_CELL_N: ctxt += f'; only {n} planted cases (< {MIN_CELL_N}): power not stated'; rate = None
        st = ES.status(bool(tested), bool(passed), val, rate)
        if st == 'NOT_TESTED': why = why_not_tested or 'below the minimum of the method'
        elif st == 'SUPPORTED': why = f'test passed; method {val} at size {vsize}'
        elif st == 'SUPPORTED_PROVISIONAL': why = f'test passed, but the method is {val} at size {vsize or "(no control of this size)"}: not promoted'
        elif st == 'NOT_DETECTED_WITH_VALIDATED_POWER': why = f'test not passed; planted POS- cases of the same cell ({ctxt}) recovered >= {rate:.2f} (n {n} in the weakest cell): absent at that power, for a structure inside that cell'
        else:
            why = 'test not passed; ' + (f'method {val} at size {vsize or "(no control of this size)"}' if val != 'VALIDATED' else (f'power of the cell ({ctxt}) {rate:.2f} < {ES.MIN_POWER} (n {n})' if rate is not None else f'no planted case for this cell ({ctxt})'))
        if extra_reason: why += '; ' + extra_reason
        out.append(dict(genome=m['genome'], locus_id=m['locus_id'], chrom=m['chrom'], arch_class=m['arch_class'], class_subtype=(L5.get((m['genome'], m['locus_id'])) or {}).get('class_subtype', ''), structure=structure,
                        observed='yes' if observed else 'no', measured=measured, tested='yes' if tested else 'no', test_passed=('yes' if passed else 'no') if tested else '', evidence_status=st, status_reason=why, method=method,
                        method_validation=val, validation_size=vsize, cell=ctxt, cell_power='' if rate is None else round(rate, 3), cell_power_n=n or '', structure_legacy_name=LEGACY_STRUCTURE.get(structure, '')))
    for m in LOC:
        k = (m['genome'], m['locus_id']); n = int(fnum(m.get('n_units'), 0) or 0); ss = fnum(m.get('same_sequence_share'), 0.0); ur = fnum(m.get('unit_regularity'), 0.0); ir = fnum(m.get('interruption_regularity'), 0.0)
        ib = fnum(m.get('interruption_bp_median'), 0) or 0; t4 = n >= T['P_MIN_UNITS']; few = f'{n} units without gap < P_MIN_UNITS ({T["P_MIN_UNITS"]})'
        cont = fnum(m.get('seq_containment_median')); dv = (100 * (1 - cont ** (1.0 / T['SEQ_K']))) if cont and cont > 0 else None
        base = f'n_units={n}; interruption_bp_median={int(ib)}'
        # 1 same sequence in the interruptions
        add(m, 'recurrent_spacer_sequence', 'arch.same_sequence_share', ss >= T['P_MIN_SAME'], f'{base}; same_sequence_share={ss}; seq_containment_median={m.get("seq_containment_median", "")}' + (f'; implied_divergence_pct={dv:.1f}' if dv is not None else ''),
            t4, ss >= T['P_MIN_SAME'], n, P.cell('arch.same_sequence_share', n, ib, div_max=dmax), few)
        # 2 regular unit length
        add(m, 'regular_unit_length', 'arch.unit_regularity', ur >= T['P_MIN_REG'], f'{base}; unit_bp_median={m.get("unit_bp_median", "")}; unit_regularity={ur}; unit_bp_cv={m.get("unit_bp_cv", "")}', t4, ur >= T['P_MIN_REG'], n,
            P.cell('arch.unit_regularity', n, ib, jit_max=jmax), few)
        # 3 the three class-P criteria together (class gates not applied; the class is not changed)
        pc = t4 and ur >= T['P_MIN_REG'] and ss >= T['P_MIN_SAME']
        add(m, 'recurrent_composite_unit', 'arch.P_criteria', ur >= T['P_MIN_REG'] and ss >= T['P_MIN_SAME'], f'{base}; unit_regularity={ur}; same_sequence_share={ss}; rel_span={m.get("rel_span", "")}', t4, pc, n,
            P.cell('arch.P_criteria', n, ib, div_max=dmax, jit_max=jmax), few)
        # 4 the recurrent_spacer flag as written
        rs = m.get('recurrent_spacer') == '1'
        add(m, 'recurrent_spacer_flag', 'arch.recurrent_spacer_flag', rs, f'{base}; interruption_regularity={ir}; same_sequence_share={ss}; recurrent_spacer={m.get("recurrent_spacer", "")}', t4, rs, n,
            P.cell('arch.recurrent_spacer_flag', n, ib, div_max=dmax), few)
        # 5 unit period against random positions (array_levels.py)
        pr = PER.get(k); ns = int(fnum((pr or {}).get('n_unit_starts'), 0) or 0); R = fnum((pr or {}).get('unit_period_strength_R')); z = fnum((pr or {}).get('z'))
        tp = pr is not None and R is not None and z is not None and ns >= LT['PERIOD_MIN_N']; pp = tp and R >= LT['PERIOD_MIN_R'] and z >= AP.PERIOD_Z
        add(m, 'unit_period_vs_random_positions', 'levels.unit_period', pp, f'n_unit_starts={ns}; unit_period_bp={(pr or {}).get("unit_period_bp", "")}; R={(pr or {}).get("unit_period_strength_R", "")}; z={(pr or {}).get("z", "")}', tp, pp, max(0, ns - 1),
            P.cell('levels.unit_period', max(0, ns - 1), ib, jit_max=jmax), 'unit_period.tsv absent' if pr is None else f'{ns} unit starts < PERIOD_MIN_N ({LT["PERIOD_MIN_N"]}) or no period value')
        # 6 (decision AR3: adopted as a call, with its own planted controls): unit lengths against random insertion positions given the interruption lengths
        cu = [u for u in CU.get(k, []) if u.get('has_gap') in ('0', 0) and (fnum(u.get('interruption_bp'), 0) or 0) > 0]
        pg = AP.period_given_spacers([float(u['sat_bp']) for u in cu], [float(u['interruption_bp']) for u in cu], rng, 2000) if len(cu) >= 4 else None
        add(m, 'unit_period_given_interruption_lengths', 'arch.period_given_spacers', bool(pg) and pg['p'] <= AP.PGS_ALPHA, (f'units={len(cu)}; unit_cv={pg["cv"]:.3f}; null_cv_median={pg["null_cv_median"]:.3f}; p={pg["p"]:.4f}' if pg else f'units={len(cu)}'),
            pg is not None, bool(pg) and pg['p'] <= AP.PGS_ALPHA, len(cu), P.cell('arch.period_given_spacers', len(cu), ib, jit_max=jmax),
            'composite_units.tsv absent' if not have['composite_units.tsv'] else f'{len(cu)} units without gap < 4')
        # 7 (decision AR3: adopted as a call): orientation of the shared interruption sequence
        op = AP.orientation_p(cu, T) if cu else None; nsh = sum(1 for u in cu if str(u.get('is_reference_interruption', '')) != '1' and (fnum(u.get('seq_containment'), 0) or 0) >= T['SEQ_MIN_CONT'])
        add(m, 'spacer_orientation_coupled', 'arch.orientation_binomial', bool(op) and op['p'] <= AP.ORI_ALPHA, (f'sharing_interruptions={op["n"]}; same_orientation={op["same"]}; p={op["p"]:.2e}' if op else f'sharing_interruptions={nsh}'),
            op is not None, bool(op) and op['p'] <= AP.ORI_ALPHA, (op['n'] + 1) if op else len(cu), P.cell('arch.orientation_binomial', (op['n'] + 1) if op else len(cu), ib, div_max=dmax),
            f'{nsh} interruptions share the reference sequence (reference left out) < {AP.ORI_MIN_N}')
        # 8 unit grammar (array_levels.py; nominal criterion)
        l5 = L5.get(k); ng = int(fnum((l5 or {}).get('L3_units_without_gap'), 0) or 0); gz = fnum((l5 or {}).get('grammar_z')); ge = fnum((l5 or {}).get('grammar_mean_edit_distance')); gn = fnum((l5 or {}).get('grammar_null_edit_distance'))
        deg = gz is not None and ge is not None and gn is not None and gz == 0 and ge == gn; tg = l5 is not None and ng >= LT['MIN_UNITS'] and gz is not None and not deg; ppu = fnum((l5 or {}).get('L2_parts_per_unit_median'), 0) or 0
        vfn = (lambda v: v.startswith('4 part') and '30 %' not in v) if ppu >= 3 else (lambda v: v.startswith('2 part') and '30 %' not in v)
        add(m, 'unit_composition_similarity', 'levels.grammar_z', tg and gz <= AP.GRAMMAR_Z, f'units={ng}; parts_per_unit_median={(l5 or {}).get("L2_parts_per_unit_median", "")}; edit={(l5 or {}).get("grammar_mean_edit_distance", "")}; null={(l5 or {}).get("grammar_null_edit_distance", "")}; z={(l5 or {}).get("grammar_z", "")}',
            tg, tg and gz <= AP.GRAMMAR_Z, ng, P.cell('levels.grammar_z', ng, variant=vfn),
            'level5_loci.tsv absent' if l5 is None else ('degenerate null: shuffling the parts among the units changes nothing (uninformative, not H0)' if deg else f'{ng} units without gap < MIN_UNITS ({LT["MIN_UNITS"]}) or no z'),
            extra_reason='criterion z <= %g is nominal (no threshold in array_levels.py); this statistic compares the COMPOSITION of the units (parts shuffled among units), not their order (decision AR5; legacy name unit_grammar)' % AP.GRAMMAR_Z)
        # 9 alternating unit types (second-order period)
        l4 = L4.get(k); nt = int(fnum((l4 or {}).get('n_types'), 0) or 0); p2 = (l4 or {}).get('second_order_period_units', ''); p2p = fnum((l4 or {}).get('second_order_p')); t9 = l4 is not None and nt >= 2 and ng >= 6
        add(m, 'alternating_unit_types', 'levels.second_order_period', p2 != '', f'units={ng}; unit_types={nt}; second_order_period_units={p2}; second_order_p={(l4 or {}).get("second_order_p", "")}', t9, p2 != '' and p2p is not None and p2p <= AP.P2_ALPHA, ng,
            P.cell('levels.second_order_period', ng), 'level4_type_order.tsv absent' if l4 is None else f'{nt} unit type(s), {ng} units: needs >= 2 types and >= 6 units',
            extra_reason='unit types are built from annotation tokens: two spacers without annotated parts are one token and cannot be seen by this test')
        # 10 multi-block unit (subtype mb)
        st = (l5 or {}).get('subtype', ''); nf = int(fnum((l5 or {}).get('L1_run_families'), 0) or 0); t10 = l5 is not None and ng >= LT['MIN_UNITS'] and nf >= 2
        add(m, 'multi_block_unit', 'levels.subtype_mb', st == 'mb', f'units={ng}; tandem_run_families={nf}; modal_run_sequence={(l5 or {}).get("modal_run_sequence", "")}; modal_run_sequence_share={(l5 or {}).get("modal_run_sequence_share", "")}; subtype={st}', t10, st == 'mb', ng,
            P.cell('levels.subtype_mb', ng), 'level5_loci.tsv absent' if l5 is None else f'{nf} tandem run famil{"y" if nf == 1 else "ies"}, {ng} units: needs >= 2 families and >= {LT["MIN_UNITS"]} units')
        # 11 multi-family motif of a higher-order run
        mf = MF.get(k, []); cps = max([int(fnum(r.get('confident_copies'), 0) or 0) for r in mf] or [0]); anyp = any(r.get('motif_period_copies', '') != '' for r in mf)
        add(m, 'multi_family_motif', 'mfu.motif_period', anyp, f'higher_order_runs={HO.get(k, 0)}; runs_described={len(mf)}; runs_with_motif={sum(1 for r in mf if r.get("motif_period_copies", "") != "")}; max_confident_copies={cps}', bool(mf), anyp, cps,
            P.cell('mfu.motif_period', cps, variant=lambda v: '20 %' not in v),
            ('multi_family_units.tsv absent in this architecture folder (input absent)' if not have['multi_family_units.tsv'] else 'no run of the locus is described in multi_family_units.tsv') if HO.get(k, 0) else 'no run labelled higher-order unit at level 1')
        # 12 adjacency over-represented genome-wide (edge-level test; per locus = does the locus carry such an edge)
        le = LE.get(k, []); tested_e = [e for e in le if e['tested'] == 1 and e['evidence_status'] != 'NOT_TESTED']; ov = [e for e in tested_e if e['call_script_order'] == 1]; bhn = [e for e in tested_e if e['call_BH_normal'] == 1]
        add(m, 'over_represented_adjacency', 'assoc.edge_z_script', bool(ov), f'edges_in_locus={len(le)}; edges_tested={len(tested_e)}; over_represented_order_script={len(ov)}; of_these_BH_normal={sum(1 for e in ov if e["call_BH_normal"] == 1)}; BH_normal_all={len(bhn)}; '
            f'over_represented_strand_script={sum(1 for e in tested_e if e["call_script_strand"] == 1)}', bool(tested_e), bool(ov), None, (None, 0, 'edge-level test: no per-locus power cell'),
            'assoc_edges tables absent' if not have['assoc_edges_fine.tsv'] else f'no edge of the locus has >= 5 genome-wide occurrences in >= {MIN_EDGE_LOCI} loci with a non-degenerate null', extra_reason='edge-level results: arch_evidence_edges.tsv')
        # 13 adjacent same-family runs = one array (run-pair lane, read only)
        rp = RP.get(k, []); tr = [r for r in rp if r.get('combined_call') not in ('NOT_TESTED', '', None)]; cc = collections.Counter(r['combined_call'] for r in tr)
        add(m, 'adjacent_runs_one_array', 'runpair.combined', bool(tr) and cc.get('within-array-like', 0) == len(tr), f'pairs={len(rp)}; tested={len(tr)}; ' + '; '.join(f'{c}={v}' for c, v in cc.most_common()), bool(tr),
            bool(tr) and cc.get('within-array-like', 0) == len(tr), None, (None, 0, 'no power cell: the planted run pairs do not carry S5'),
            'run-pair table not given' if runpair is None else ('no adjacent same-family run pair in the locus' if not rp else 'both runs of every pair must be >= 1,500 bp'), extra_reason='run-pair table of this run (stage runpair); passed = every tested pair within-array-like')
        # 13b order recurrence of the token string of the locus (decisions AR4 / AR5; module_order.py): a block of features repeated in the same
        #     relative order, against orders of the same composition. Order only: no homology of the blocks is claimed here (that is 14-16).
        orr = MO.measure_segments(MO.tokens_from_features(FEAT.get(k, [])), random.Random(f'order|{m["genome"]}|{m["locus_id"]}')) if FEAT.get(k) else None
        if orr is None: add(m, MO.STRUCTURE, MO.METHOD, False, '', False, False, None, (None, 0, ''), 'features.tsv has no row of this locus')
        else:
            nb = (orr['copy1'][1] - orr['copy1'][0] + 1) if orr['copy1'] != '' else 0; per = (orr['copy2'][0] - orr['copy1'][0]) if nb else 0
            # CHANGED 2026-11-29: block copies = tokens of the repeated region / offset between the two aligned copies (the self-alignment of n copies
            # of a block pairs copies 1..n-1 with 2..n, so the aligned block is not one copy; the earlier tokens / (2 x block tokens) gave 2 for six copies)
            ncp = max(2, round((orr['copy2'][1] - orr['copy1'][0] + 1) / per)) if (nb and per > 0) else None
            add(m, MO.STRUCTURE, MO.METHOD, orr['n_pairs'] >= MO.TH['MIN_PAIRS'], f"tokens={orr['n_tokens']}; labels={orr['n_labels']}; segments_between_gaps={orr['segments']}; score={orr['score']}; null_median={orr['null_median']}; p={orr['p']}; "
                f"draws={orr['n_draws']}; null={orr['null']}; aligned_pairs={orr['n_pairs']}; pair_labels={orr['n_pair_labels']}; block_tokens={nb}; copy_offset_tokens={per}; block_copies_estimated={ncp or ''}; lost={orr['lost1']}/{orr['lost2']}", orr['tested'], orr['passed'], ncp,
                P.cell(MO.METHOD, ncp) if (orr['tested'] and ncp) else (None, 0, ''), orr['reason'] or 'not tested',
                extra_reason='order of the features only (longest gap-free segment of the locus); block copies estimated as tokens of the repeated region / offset between the two aligned copies; no sequence homology and no mechanism is claimed')
        # 14-16 sequence evidence of a repeated composite unit (decisions AR2 / AR3): same interruption end to end, shared junction
        #       architecture, and both together; measured on the genome sequence, never from feature labels
        get = (seqget or {}).get(m['genome']); br = None; why_seq = seq_reason or 'genome sequence not given'
        if get is not None and FEAT.get(k):
            try:
                prs, br = BH.measure(BH.locus_from_features(m, FEAT[k], get)); bt, bclaim = BH.tests(br, rng=rng)
                for x in prs: PAIRS.append(dict(genome=m['genome'], locus_id=m['locus_id'], chrom=m['chrom'], arch_class=m['arch_class'], **{kk: ('' if vv is None else (round(vv, 6) if isinstance(vv, float) else vv)) for kk, vv in x.items()}))
            except Exception as e: br = None; why_seq = f'sequence evidence not computed: {e!r}'
        elif get is not None: why_seq = 'no feature rows of this locus in features.tsv'
        if br is not None:
            nu = br['n_units_testable']; isp = br['int_bp_median'] or 0; sh = br['share_same_extent']; few2 = bclaim['reason'] or bt['ABH1']['reason'] or bt['ABH2']['reason']
            ms = (f"units={br['n_units']}; testable_units={nu}; adjacent_pairs={br['n_adjacent_pairs']}; matching_sequence={br['pairs_matching_interruption_sequence']}; same_extent={br['pairs_same_interruption_extent']}; "
                  f"pairs_with_phase={br['pairs_with_phase']}; shared_junction_phase={br['pairs_shared_junction_phase']}; monomer_bp={br['monomer_bp']}; p0={br['p0_phase']:.4f}; "
                  f"P_junction_phase={'' if br['P_junction_phase'] is None else format(br['P_junction_phase'], '.3g')}; lag2_same_extent={br['lag2_same_extent']}/{br['lag2_pairs']}")
            add(m, 'adjacent_interruptions_same_extent', 'abh.same_extent', sh is not None and sh >= BH.TH['SHARE_MIN'], ms, bt['ABH1']['tested'], bt['ABH1']['passed'], nu, P.cell('abh.same_extent', nu, isp, div_max=dmax, jit_max=jmax), bt['ABH1']['reason'],
                extra_reason='an observation of sequence: independent insertions of one element family also give it')
            add(m, 'shared_junction_architecture', 'abh.junction_phase', br['pairs_shared_junction_phase'] >= 1, ms, bt['ABH2']['tested'], bt['ABH2']['passed'], nu, P.cell('abh.junction_phase', nu, isp, div_max=dmax, jit_max=jmax), bt['ABH2']['reason'])
            add(m, 'repeated_composite_unit_sequence', 'abh.claim', bool(bt['ABH1']['passed'] and bt['ABH2']['passed']) or (sh is not None and sh >= BH.TH['SHARE_MIN'] and br['pairs_shared_junction_phase'] >= 1), ms, bclaim['tested'], bclaim['passed'], nu,
                P.cell('abh.claim', nu, isp, div_max=dmax, jit_max=jmax), few2, extra_reason='rule = same extent AND junction architecture; no mechanism is inferred')
        else:
            for s_, m_ in (('adjacent_interruptions_same_extent', 'abh.same_extent'), ('shared_junction_architecture', 'abh.junction_phase'), ('repeated_composite_unit_sequence', 'abh.claim')):
                add(m, s_, m_, False, '', False, False, None, (None, 0, ''), why_seq)
    return LOC, out, EDG, PAIRS


NEGCAT = []        # rows of arch_evidence_neg_categories.tsv of the controls in use (decision AR1)


def edge_rows(D, CT):
    """the stored genome-wide edges (scope all) with the correction columns and a status per edge; nothing is recomputed"""
    E = [r for r in rd(os.path.join(D, 'assoc_edges_fine.tsv')) if r['scope'] == 'all']; out = []
    PL = collections.defaultdict(list); ppl = os.path.join(D, 'assoc_edges_per_locus_fine.tsv')          # decision AR7: every observed edge is kept, with the loci it was seen in
    if os.path.exists(ppl):
        for r in rd(ppl): PL[(r['genome'], r['edge'])].append((r['locus_id'], int(r['observed'])))
    for G in sorted({r['genome'] for r in E}):
        rows = []
        for r in E:
            if r['genome'] != G: continue
            zo = float('inf') if r['z_order'] == 'inf' else float(r['z_order']); zs = float('inf') if r['z_strand'] == 'inf' else float(r['z_strand'])
            rows.append(dict(genome=G, edge=r['edge'], from_kind=r.get('from_kind', ''), to_kind=r.get('to_kind', ''), observed=int(r['observed']), n_loci=int(r['n_loci']), loci_scope='one locus' if int(r['n_loci']) == 1 else ('two loci' if int(r['n_loci']) == 2 else '>= 3 loci'), locus_ids=';'.join(sorted(l for l, _ in PL.get((G, r['edge']), []))) if os.path.exists(ppl) else '',
                             n_within_locus_occurrences_max=max((n for _, n in PL.get((G, r['edge']), [])), default='') if os.path.exists(ppl) else '', null_order_mean=r['null_order_mean'], null_order_sd=float(r['null_order_sd']), z_order=zo, p_order=float(r['p_order']), null_strand_sd=float(r['null_strand_sd']),
                             z_strand=zs, p_strand=float(r['p_strand']), over_represented_script=r['over_represented']))
        AP.edge_calls(rows); v1, _ = effective_validation(CT, 'assoc.edge_z_script', None, G); v2, _ = effective_validation(CT, 'assoc.edge_BH_normal', None, G)
        for r in rows:
            deg = r['null_order_sd'] == 0; tested = r['tested'] == 1 and not deg and r['n_loci'] >= MIN_EDGE_LOCI
            r['null_degenerate'] = int(deg); r['evidence_status'] = ES.status(tested, r['call_script_order'] == 1, v1); r['method'] = 'assoc.edge_z_script'; r['method_validation'] = v1
            r['evidence_status_BH_normal'] = ES.status(tested, r['call_BH_normal'] == 1, v2); r['method_validation_BH_normal'] = v2
            r['status_reason'] = ('observed < 5' if r['tested'] != 1 else ('degenerate order null (sd 0): the shuffle cannot change this edge; uninformative, not H0' if deg else
                                  f'insufficient cross-locus replication: {r["n_loci"]} locus / loci < {MIN_EDGE_LOCI}: outside the planted range (adjacency planted in >= {MIN_EDGE_LOCI} loci); the units of one array are not independent observations of an adjacency')) if not tested else (
                'no power cell per edge (count and composition differ per edge)' if r['evidence_status'] == 'UNRESOLVED' else f'script call; method {v1}')
            r['z_order'] = 'inf' if not math.isfinite(r['z_order']) else r['z_order']; r['z_strand'] = 'inf' if not math.isfinite(r['z_strand']) else r['z_strand']
        out += rows
    return out


# ------------------------------------------------------------------------------------------------ real-table controls
def assoc_real_null(D, n_shuffle, perm, seed):
    """(1) the copied association test on the stored features.tsv with the script's seed must reproduce assoc_edges_fine.tsv
    (scope all); (2) NEG-real-composition-shuffled-order: every locus string shuffled once (as the order null does, strands of the
    non-run tokens flipped at random), then the same test: the edges called there are false calls at the real composition."""
    LOC = {(r['genome'], r['locus_id']): r for r in rd(os.path.join(D, 'loci.tsv'))}; F = collections.defaultdict(list)
    for r in rd(os.path.join(D, 'features.tsv')): F[(r['genome'], r['locus_id'])].append(r)
    rows, T = AP.assoc_test(LOC, F, 'fine', perm, seed); AP.edge_calls_by_genome(rows); out = []
    st = {(r['genome'], r['from_kind'], r['from_feature'], r['from_strand'], r['to_kind'], r['to_feature'], r['to_strand']): r for r in rd(os.path.join(D, 'assoc_edges_fine.tsv')) if r['scope'] == 'all'}
    for G in sorted({r['genome'] for r in rows}):
        g = [r for r in rows if r['genome'] == G]; same_n = same_z = 0
        for r in g:
            s = st.get((G,) + tuple(r['key']))
            if s is None: continue
            same_n += int(s['observed']) == r['observed']; zs = s['z_order']; zr = 'inf' if not math.isfinite(r['z_order']) else round(r['z_order'], 2)
            same_z += (zs == 'inf' and zr == 'inf') or (zs != 'inf' and zr != 'inf' and abs(float(zs) - zr) < 0.011)
        out.append(dict(genome=G, kind='copy check: copied test vs stored assoc_edges_fine.tsv (scope all, same seed)', edges=len(g), edges_in_stored_table=sum(1 for k in st if k[0] == G), same_observed=same_n, same_z_order=same_z,
                        tested_edges=sum(r['tested'] for r in g), called_script_order=sum(r['call_script_order'] for r in g), called_script_strand=sum(r['call_script_strand'] for r in g), called_BH_normal=sum(r['call_BH_normal'] for r in g),
                        called_BH_perm=sum(r['call_BH_perm'] for r in g), called_bonferroni=sum(r['call_bonferroni'] for r in g)))
    prng = random.Random(seed + 7)
    for i in range(n_shuffle):
        S = AP.shuffle_tokens_like_null(T, prng); r2 = AP.assoc_test_tokens(S, perm, seed + 1 + i); AP.edge_calls_by_genome(r2)
        for G in sorted({r['genome'] for r in r2}):
            g = [r for r in r2 if r['genome'] == G]
            out.append(dict(genome=G, kind=f'NEG-real-composition-shuffled-order, draw {i + 1}', edges=len(g), edges_in_stored_table='', same_observed='', same_z_order='', tested_edges=sum(r['tested'] for r in g),
                            called_script_order=sum(r['call_script_order'] for r in g), called_script_strand=sum(r['call_script_strand'] for r in g), called_BH_normal=sum(r['call_BH_normal'] for r in g), called_BH_perm=sum(r['call_BH_perm'] for r in g),
                            called_bonferroni=sum(r['call_bonferroni'] for r in g)))
        log(f'association NEG- draw {i + 1} done')
    return out


def real_null_control_rows(RN, CT):
    """controls rows of the real-composition NEG-: estimated share of false calls among the called edges of the genome =
    mean edges called in the shuffled draws / edges called in the stored table"""
    out = []
    for meth, col in (('assoc.edge_z_script', 'called_script_order'), ('assoc.edge_BH_normal', 'called_BH_normal')):
        base = [r for r in CT if r['method'] == meth and str(r['size']) == 'all']
        for G in sorted({r['genome'] for r in RN}):
            obs = [r for r in RN if r['genome'] == G and r['kind'].startswith('copy check')]; neg = [r for r in RN if r['genome'] == G and r['kind'].startswith('NEG-')]
            if not obs or not neg: continue
            called = obs[0][col]; fc = round(float(np.mean([r[col] for r in neg])), 2); pn = int(base[0]['pos_n']) if base else 0; pr = int(base[0]['pos_recovered']) if base else 0
            wn = int(base[0].get('weakest_pos_cell_n') or 0) if base else 0; wr = int(base[0].get('weakest_pos_cell_recovered') or 0) if base else 0
            val = ES.method_validation(wr, wn, fc, called) if called else 'PROVISIONAL'                       # weakest POS- cell of the row all + this one NEG- category
            out.append(dict(method=meth, structure=AP.STRUCTURE.get(meth, meth), size=f'NEG-real-composition-shuffled-order:{G}', criterion=AP.CRITERION.get(meth, ''), design_range='the stored features.tsv of the run', pos_n=pn, pos_recovered=pr, weakest_pos_cell=base[0].get('weakest_pos_cell', '') if base else '', weakest_pos_cell_n=wn, weakest_pos_cell_recovered=wr,
                            sensitivity=round(pr / pn, 4) if pn else '', neg_cases=len(neg), worst_neg_case=f'edges called in {len(neg)} shuffled draws: ' + ', '.join(str(r[col]) for r in neg), worst_neg_n=called, worst_neg_called=round(fc, 2),
                            worst_neg_call_rate=round(fc / called, 4) if called else '', min_power=ES.MIN_POWER, max_false=ES.MAX_FALSE, method_validation=val,
                            note='NEG- unit = a called edge: worst_neg_call_rate = mean edges called under the shuffled real composition / edges called in the stored table = the estimated share of false calls among the called edges; POS- from the row all'))
    return out


def fasta_check(D, n_per_genome, seed):
    """the copied 13-mer measurement (arch_planted.unit_similarity) on the genome against the stored same_sequence_share"""
    import sc5, satpaths
    LOC = [m for m in rd(os.path.join(D, 'loci.tsv')) if int(fnum(m['n_units'], 0) or 0) >= 4]; CU = collections.defaultdict(list); out = []; prng = random.Random(seed)
    for r in rd(os.path.join(D, 'composite_units.tsv')): CU[(r['genome'], r['locus_id'])].append(r)
    for G in sorted({m['genome'] for m in LOC}):
        try: fa = AA.Fasta(satpaths.genome_fasta(sc5.path('func_root', ''), G))
        except Exception as e: out.append(dict(genome=G, locus_id='', note=f'FASTA not opened: {e!r}')); continue
        sel = [m for m in LOC if m['genome'] == G]; prng.shuffle(sel)
        for m in sel[:n_per_genome]:
            us = []
            for u in CU[(G, m['locus_id'])]:
                if u['has_gap'] != '0' or int(u['interruption_bp']) <= 0: continue
                us.append(dict(unit_start0=int(u['unit_start0']), unit_end=int(u['unit_end']), interruption_bp=int(u['interruption_bp']), sat_strand=u['sat_strand'], stored=u['seq_containment']))
            sim = AP.unit_similarity(us, fa.get, m['chrom']); sh = round(AA.same_share(sim, AA.TH), 3)
            dmax = max([abs(float(u['seq_containment']) - float(u['stored'])) for u in us if u['stored'] not in ('', None) and u.get('seq_containment') not in ('', None)] or [0.0])
            out.append(dict(genome=G, locus_id=m['locus_id'], arch_class=m['arch_class'], units=len(us), same_sequence_share_stored=m['same_sequence_share'], same_sequence_share_copy=sh, equal=int(abs(sh - float(m['same_sequence_share'])) < 1e-9),
                            max_abs_difference_of_unit_containment=round(dmax, 4), note=''))
    return out


def confusion(LOC, rows):
    c = collections.defaultdict(collections.Counter)
    for r in rows: c[(r['genome'], r['structure'], r['arch_class'])][r['evidence_status']] += 1
    out = []
    for (G, s, cl), v in sorted(c.items(), key=lambda z: (z[0][0], STRUCTURES.index(z[0][1]), 'PCVISRG-'.index(z[0][2]) if z[0][2] in 'PCVISRG-' else 9)):
        out.append(dict(genome=G, structure=s, arch_class=cl, n_loci=sum(v.values()), **{k: v.get(k, 0) for k in ES.STATUS}))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0]); ap.add_argument('--arch', required=True); ap.add_argument('--out', required=True); ap.add_argument('--controls', default=''); ap.add_argument('--reps', type=int, default=20)
    ap.add_argument('--seed', type=int, default=1); ap.add_argument('--runpair', default=''); ap.add_argument('--assoc-null', type=int, default=0); ap.add_argument('--perm', type=int, default=300); ap.add_argument('--fasta-check', type=int, default=0)
    ap.add_argument('--no-block-homology', action='store_true', help='skip the sequence evidence of arch_block_homology.py (its three structures become NOT_TESTED)')
    ap.add_argument('--quick', action='store_true', help='small control grid (unit tests only)'); a = ap.parse_args(); D = a.arch; O = a.out; os.makedirs(O, exist_ok=True)
    CT, PW, src = load_controls(a); log('controls:', src.get('source'), 'fingerprint', src['fingerprint'])
    RN = []
    if a.assoc_null and os.path.exists(os.path.join(D, 'features.tsv')) and os.path.exists(os.path.join(D, 'assoc_edges_fine.tsv')):
        RN = assoc_real_null(D, a.assoc_null, a.perm, 1); CT = CT + real_null_control_rows(RN, CT); AP.wr(os.path.join(O, 'arch_evidence_assoc_real_null.tsv'), RN)
    rp = rd(a.runpair) if a.runpair else None
    seqget = {}; seq_reason = 'skipped (--no-block-homology)' if a.no_block_homology else ''
    if not a.no_block_homology:
        try:
            import sc5, satpaths
            for G in sorted({m['genome'] for m in rd(os.path.join(D, 'loci.tsv'))}):
                try: seqget[G] = AA.Fasta(satpaths.genome_fasta(sc5.path('func_root', ''), G)).get
                except Exception as e: log(f'block homology: FASTA of {G} not opened ({e!r}): its loci are NOT_TESTED for the sequence evidence'); seq_reason = 'genome FASTA not available'
        except Exception as e: log(f'block homology: configuration not available ({e!r})'); seq_reason = 'genome FASTA not available'
    LOC, rows, EDG, PAIRS = evidence_rows(D, CT, PW, rp, np.random.default_rng(a.seed), seqget, seq_reason)
    if PAIRS:
        pc = []
        for r in PAIRS:
            for kk in r:
                if kk not in pc: pc.append(kk)
        AP.wr(os.path.join(O, 'arch_evidence_block_pairs.tsv'), PAIRS, pc)
    ccols = []
    for r in CT:
        for k in r:
            if k not in ccols: ccols.append(k)
    AP.wr(os.path.join(O, 'arch_evidence_neg_categories.tsv'), NEGCAT, AP.NEGCAT_COLS)
    AP.wr(os.path.join(O, 'arch_evidence_controls.tsv'), CT, ccols); AP.wr(os.path.join(O, 'arch_evidence_power.tsv'), PW); AP.wr(os.path.join(O, 'arch_evidence_loci.tsv'), rows, LOC_COLS)
    AP.wr(os.path.join(O, 'arch_evidence_promoted.tsv'), [r for r in rows if ES.promotable(r)], LOC_COLS); CF = confusion(LOC, rows); AP.wr(os.path.join(O, 'arch_evidence_confusion.tsv'), CF)
    if EDG: AP.wr(os.path.join(O, 'arch_evidence_edges.tsv'), EDG, [c for c in EDG[0].keys() if c != 'key'])
    if a.fasta_check: AP.wr(os.path.join(O, 'arch_evidence_copy_check.tsv'), fasta_check(D, a.fasta_check, a.seed))
    inputs = {}
    for f in ('loci.tsv', 'features.tsv', 'composite_units.tsv', 'level5_loci.tsv', 'unit_period.tsv', 'level4_type_order.tsv', 'level1_runs.tsv', 'multi_family_units.tsv', 'assoc_edges_fine.tsv', 'assoc_edges_per_locus_fine.tsv'):
        p = os.path.join(D, f); inputs[f] = md5(p) if os.path.exists(p) else 'ABSENT'
    if a.runpair: inputs['runpair:' + os.path.basename(a.runpair)] = md5(a.runpair)
    json.dump(dict(written=time.strftime('%Y-%m-%d %H:%M:%S'), arch=os.path.abspath(D), inputs=inputs, controls=src, loci=len(LOC), structures=STRUCTURES, rows=len(rows), promoted=sum(1 for r in rows if ES.promotable(r)),
                   class_counts=dict(collections.Counter(m['genome'] + ':' + m['arch_class'] for m in LOC)), claim_control_inventory=AP.claim_control_inventory(), min_power=ES.MIN_POWER, max_false=ES.MAX_FALSE, seed=a.seed,
                   methods={f"{r['method']}@{r['size']}": r['method_validation'] for r in CT}), open(os.path.join(O, 'arch_evidence_MANIFEST.json'), 'w'), indent=1)
    c = collections.Counter((r['structure'], r['evidence_status']) for r in rows)
    for s in STRUCTURES: log(s, ' | '.join(f'{k} {c[(s, k)]}' for k in ES.STATUS if c[(s, k)]))
    log('done ->', O)


if __name__ == '__main__':
    main()
