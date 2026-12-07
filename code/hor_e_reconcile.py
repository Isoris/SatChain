#!/usr/bin/env python3
"""hor_e_reconcile.py (SatChain v5.0, 2026-11-29; decision HOR5): a reconciliation VIEW of the HOR calls and the E layers. Both lanes
stay as they are: no coordinate and no evidence of either is changed or deleted; this script only reads hor_calls_<G>.tsv and the
feature layers of the rejoin (rejoin/feature_layers_<G>.tsv: motif_tract, E_element, compound_block, compound_module) and writes
one row per HOR call that says how the two descriptions of the same stretch relate, so that one repeated organisation is not counted
twice as higher-order structure.

Why: a (CA)n-E1 module repeated many times gives strong lags at multiples of the module, and a short 'HOR' of the primitive repeat is
the same structure under a larger period. A large coordinate overlap alone is NOT equivalence; a harmonically related period, the
same span or the presence of an E element alone never proves a HOR either.

PER CALL (every row of hor_calls with an order; unit tier S is the case of the decision, the other tiers are joined too):
  overlap      bp and share of the call span covered by each E layer and by their union
  periods      HOR unit bp (genomic distance), copy bp, order; primitive motif length; E-module period(s) of the overlapping tested
               modules (detail module_period_bp); number of distinct E elements in the span and E elements per HOR unit
  relation     same_structure_as    union cover >= E_MIN_COVER, ONE E element name (or one module period), the HOR unit equals the
                                    module period or a whole multiple of it, and the slot test of the call FAILS (tested, slots
                                    not differentiated): the HOR signal is the module repeated
               contained_in         (when not same_structure_as) the exact primitive-motif tracts cover >= E_TRACT_COVER of the span, the HOR
                                    unit is a whole multiple of the motif and the slot test fails: a harmonic of the primitive repeat
               higher_order_of      union cover >= E_MIN_COVER, >= 2 distinct E elements, and the slot test passes: an ordered
                                    arrangement of distinct E modules or of differentiated slots; stays a candidate
               overlaps             some cover, none of the above with a passed slot test, or cover below E_MIN_COVER
               unresolved_relation  cover >= E_MIN_COVER but the periods and the slot test do not decide
               none                 no E feature in the call span
  e_reconciliation   E_MODULE_EXPLAINED (same_structure_as, contained_in) | HIGHER_ORDER_OF_E_MODULES_CANDIDATE | OVERLAP_NOT_EQUIVALENT |
               UNRESOLVED_RELATION | NO_E_OVERLAP. It is a column of this view, not an evidence status (the vocabulary of
               evidence_status.py is unchanged; the status of the call is copied as hor_evidence_status).
  counted_as_independent_structure   yes only for a SUPPORTED call that is not E_MODULE_EXPLAINED and not UNRESOLVED_RELATION: the
               non-redundant count of higher-order structures (hor_e_counts_<G>.tsv, per array type and unit tier). A held call
               (tier S, no slot evidence, short array) is never counted, whatever its relation.
  links        linked_E_ids (the E features of the relation, capped), link_type = the relation.
The limits are PROPOSALS (one block below). The rule is tested on planted relations (tests/test_hor_e_reconcile.py: the three
examples of the decision and their negatives); its calibration on planted SEQUENCES needs the E scan of lane F1 on synthetic arrays
and is not done here.

usage: hor_e_reconcile.py --genome <G> --calls <hor_calls_<G>.tsv> --layers <rejoin/feature_layers_<G>.tsv> --dest <dir>
outputs <dest>/: hor_e_reconcile_<G>.tsv  hor_e_counts_<G>.tsv
"""
import argparse, bisect, collections, csv, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
csv.field_size_limit(1 << 30)

METHOD = 'hor_e_reconcile_v50'
# ---- ONE block; every value is a PROPOSAL (decision HOR5 item 6: the gate is to be calibrated, no fixed threshold was approved)
E_MIN_COVER = 0.5        # PROPOSAL: share of the call span the E layers must cover before the two descriptions can be the same structure
E_PERIOD_TOL = 0.02      # PROPOSAL: two periods agree within this share (as UNIT_BP_TOL of the HOR stage)
E_MAX_MULTIPLE = 40      # PROPOSAL: largest whole multiple of a module period accepted as 'the module repeated'
E_TRACT_COVER = 0.9      # PROPOSAL: share of the call span the exact primitive-motif tracts must cover before the HOR period is read as a harmonic of the primitive repeat
E_LAYERS = ('motif_tract', 'E_element', 'compound_block', 'compound_module')
RELATIONS = ('same_structure_as', 'contained_in', 'higher_order_of', 'overlaps', 'unresolved_relation', 'none')
RECONCILIATION = {'same_structure_as': 'E_MODULE_EXPLAINED', 'contained_in': 'E_MODULE_EXPLAINED', 'higher_order_of': 'HIGHER_ORDER_OF_E_MODULES_CANDIDATE', 'overlaps': 'OVERLAP_NOT_EQUIVALENT',
                  'unresolved_relation': 'UNRESOLVED_RELATION', 'none': 'NO_E_OVERLAP'}
COLS = ['run_id', 'genome', 'chrom', 'call_start0', 'call_end', 'call_bp', 'array_type', 'unit_tier', 'hor_order', 'hor_unit_bp', 'copy_bp', 'hor_evidence_status', 'hor_decision_label', 'hor_promotion_hold', 'slot_evidence',
        'unit_bp_agree', 'E_cover_bp', 'E_cover_share', 'motif_tract_share', 'E_element_share', 'compound_block_share', 'compound_module_share', 'E_features', 'E_elements_distinct', 'E_elements_per_hor_unit',
        'primitive_motifs', 'module_periods_bp', 'period_relation', 'relation', 'e_reconciliation', 'counted_as_independent_structure', 'link_type', 'linked_E_ids', 'reason', 'method']


def union_bp(iv):
    t = 0; cur = None
    for s, e in sorted(iv):
        if cur and s <= cur[1]: cur[1] = max(cur[1], e)
        else:
            if cur: t += cur[1] - cur[0]
            cur = [s, e]
    return t + (cur[1] - cur[0] if cur else 0)


def multiple_of(a, b, tol=E_PERIOD_TOL):
    """k >= 1 when a is k x b within tol, else 0"""
    if not a or not b or b <= 0: return 0
    k = round(a / b)
    return int(k) if (1 <= k <= E_MAX_MULTIPLE and abs(a - k * b) <= tol * a) else 0


def unit_tier(bp):
    return 'S' if 20 <= bp <= 59 else 'M' if 60 <= bp <= 400 else 'L' if 401 <= bp <= 2000 else 'outside'


def relate(call, feats):
    """one HOR call (dict: call_start0, call_end, hor_order, unit_bp_genomic_median, median_copy_bp, slot_evidence, evidence_status ...) and
    the E features overlapping its span (dicts: layer, start0, end, feature_id, motif, name, module_period_bp) -> the row of the view"""
    a, b = int(call['call_start0']), int(call['call_end']); span = max(1, b - a); ub = int(float(call.get('unit_bp_genomic_median') or 0)); cb = int(float(call.get('median_copy_bp') or 0))
    clip = lambda f: (max(a, int(f['start0'])), min(b, int(f['end'])))
    F = [f for f in feats if f['layer'] in E_LAYERS and min(b, int(f['end'])) > max(a, int(f['start0']))]
    share = {l: union_bp([clip(f) for f in F if f['layer'] == l]) / span for l in E_LAYERS}; cov = union_bp([clip(f) for f in F])
    names = sorted({f.get('name') or f['feature_id'].split('|')[0] for f in F if f['layer'] == 'E_element'}); nel = sum(1 for f in F if f['layer'] == 'E_element')
    motifs = sorted({f['motif'] for f in F if f.get('motif')}); periods = sorted({int(float(f['module_period_bp'])) for f in F if f.get('module_period_bp') not in (None, '', 'NA')})
    units = span / ub if ub else 0; slot = call.get('slot_evidence', '') or 'not_testable'; cs = cov / span
    km = [(p, multiple_of(ub, p)) for p in periods]; km = [x for x in km if x[1]]; kmot = [(m, multiple_of(ub, len(m))) for m in motifs if len(m) > 0]; kmot = [x for x in kmot if x[1]]
    prel = ('hor_unit_equals_module_period' if any(k == 1 for _, k in km) else f'hor_unit_is_{km[0][1]}x_module_period_{km[0][0]}bp' if km else
            f'hor_unit_is_{kmot[0][1]}x_primitive_motif_{kmot[0][0]}' if kmot else 'no_module_period' if not periods else 'not_a_multiple_of_a_module_period')
    if not F: rel = 'none'; why = 'no E feature overlaps the call span'
    elif cs < E_MIN_COVER: rel = 'overlaps'; why = f'the E layers cover {cs:.2f} of the call span (< {E_MIN_COVER}): a coordinate overlap, not the same structure'
    elif slot == 'passes' and len(names) >= 2:
        rel = 'higher_order_of'; why = f'{len(names)} distinct E elements in the span and the slots of the call are differentiated: an ordered arrangement above the E modules (candidate)'
    elif slot == 'fails' and km and len(names) <= 1:
        rel = 'same_structure_as'; why = f'one E module ({names[0] if names else "module span"}), {prel}, slot test {slot}: the lag signal is the module repeated'
    elif slot == 'fails' and share['motif_tract'] >= E_TRACT_COVER and kmot:
        rel = 'contained_in'; why = f"exact tracts of the primitive motif cover {share['motif_tract']:.2f} of the span and the slot test is {slot}: the HOR period is a harmonic of the primitive repeat"
    elif slot == 'passes': rel = 'overlaps'; why = f'the slots of the call are differentiated and the span holds {len(names)} distinct E element(s): the HOR call is not explained by the E description'
    else: rel = 'unresolved_relation'; why = f'the E layers cover {cs:.2f} of the span, {prel}, {len(names)} distinct E elements, slot test {slot}: neither the same structure nor a separate one is shown'
    rec = RECONCILIATION[rel]; st = call.get('evidence_status', '')
    ind = 'yes' if (st == 'SUPPORTED' and rec not in ('E_MODULE_EXPLAINED', 'UNRESOLVED_RELATION')) else 'no'
    ids = [f['feature_id'] for f in sorted(F, key=lambda f: (E_LAYERS.index(f['layer']), int(f['start0'])))]
    return dict(run_id=call['run_id'], genome=call.get('genome', ''), chrom=call.get('chrom', ''), call_start0=a, call_end=b, call_bp=b - a, array_type=call.get('array_type', ''), unit_tier=unit_tier(cb), hor_order=call.get('hor_order', ''),
                hor_unit_bp=ub or '', copy_bp=cb or '', hor_evidence_status=st, hor_decision_label=call.get('decision_label', ''), hor_promotion_hold=call.get('promotion_hold', ''), slot_evidence=slot,
                unit_bp_agree=call.get('unit_bp_agree', ''), E_cover_bp=cov, E_cover_share=round(cs, 4), motif_tract_share=round(share['motif_tract'], 4), E_element_share=round(share['E_element'], 4),
                compound_block_share=round(share['compound_block'], 4), compound_module_share=round(share['compound_module'], 4), E_features=len(F), E_elements_distinct=len(names),
                E_elements_per_hor_unit=round(nel / units, 2) if units else '', primitive_motifs=';'.join(motifs[:6]), module_periods_bp=';'.join(map(str, periods[:6])), period_relation=prel, relation=rel,
                e_reconciliation=rec, counted_as_independent_structure=ind, link_type=rel if rel != 'none' else '', linked_E_ids=';'.join(ids[:12]) + (f';... {len(ids)} features' if len(ids) > 12 else ''), reason=why, method=METHOD)


def read_layers(path, spans):
    """E features overlapping any call span. spans: {chrom: sorted [(start0, end, run_id)]}. Streams the feature table."""
    hit = collections.defaultdict(list)
    if not path or not os.path.exists(path): return None
    st = {c: [x[0] for x in v] for c, v in spans.items()}; mx = {c: max(x[1] - x[0] for x in v) for c, v in spans.items()}
    with open(path, newline='', encoding='utf-8') as fh:
        hl = fh.readline()
        while hl.startswith('#'): hl = fh.readline()   # 6 Dec 2026: rejoin_layers.py writes '#' comment lines above the header
        h = hl.rstrip('\r\n').split('\t'); ix = {k: i for i, k in enumerate(h)}; iL, iC, iS, iE, iF, iM, iD = (ix[k] for k in ('layer', 'chrom', 'start0', 'end', 'feature_id', 'motif', 'detail'))
        for line in fh:
            f = line.rstrip('\r\n').split('\t')
            if f[iL] not in E_LAYERS or f[iC] not in spans: continue
            s, e = int(f[iS]), int(f[iE]); c = f[iC]; j = bisect.bisect_left(st[c], e) - 1
            while j >= 0 and st[c][j] >= s - mx[c]:
                a, b, rid = spans[c][j]
                if min(b, e) > max(a, s):
                    d = dict(x.split('=', 1) for x in f[iD].split(';') if '=' in x)
                    hit[rid].append(dict(layer=f[iL], start0=s, end=e, feature_id=f[iF], motif=f[iM], name=d.get('scan_name', ''), module_period_bp=d.get('module_period_bp', '')))
                j -= 1
    return hit


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0]); ap.add_argument('--genome', required=True); ap.add_argument('--calls', required=True); ap.add_argument('--layers', required=True); ap.add_argument('--dest', required=True)
    a = ap.parse_args(); G = a.genome; os.makedirs(a.dest, exist_ok=True)
    calls = [r for r in csv.DictReader(open(a.calls, newline='', encoding='utf-8'), delimiter='\t') if r.get('hor_order') and r.get('call_start0')]
    spans = collections.defaultdict(list)
    for r in calls: spans[r['chrom']].append((int(r['call_start0']), int(r['call_end']), r['run_id']))
    for v in spans.values(): v.sort()
    hit = read_layers(a.layers, spans) if calls else {}
    if hit is None: sys.exit(f'feature layers not found: {a.layers} (stage rejoin must run before this view)')
    out = [relate(dict(r, genome=G), hit.get(r['run_id'], [])) for r in sorted(calls, key=lambda r: r['run_id'])]
    def write(p, rows, cols):
        with open(p, 'w', newline='', encoding='utf-8') as fh:
            w = csv.DictWriter(fh, fieldnames=cols, delimiter='\t', lineterminator='\n', extrasaction='ignore', restval=''); w.writeheader(); w.writerows(rows)
    write(os.path.join(a.dest, f'hor_e_reconcile_{G}.tsv'), out, COLS)
    S = collections.Counter((r['array_type'], r['unit_tier'], r['hor_evidence_status'], r['e_reconciliation'], r['counted_as_independent_structure']) for r in out)
    write(os.path.join(a.dest, f'hor_e_counts_{G}.tsv'), [dict(genome=G, array_type=k[0], unit_tier=k[1], hor_evidence_status=k[2], e_reconciliation=k[3], counted_as_independent_structure=k[4], calls=v,
                                                             counting_unit='HOR calls (one per catalogue run); independent = SUPPORTED and not explained by an E module') for k, v in sorted(S.items())],
          ['genome', 'array_type', 'unit_tier', 'hor_evidence_status', 'e_reconciliation', 'counted_as_independent_structure', 'calls', 'counting_unit'])
    print(f'{G}: HOR calls {len(out)} | {dict(collections.Counter(r["e_reconciliation"] for r in out))} | counted as independent structures {sum(r["counted_as_independent_structure"] == "yes" for r in out)}')


if __name__ == '__main__':
    main()
