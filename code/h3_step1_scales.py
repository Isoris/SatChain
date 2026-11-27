"""h3_step1_scales.py (2026-11-21, lane H3_grape_modules, step 1). Scale of variation between module copies of compound (motif)n.
Compounds = blocks of the compound scan with an order test and >= 3 module copies (anchor cut of compound_scan; v3 junction modules
when the block has >= 2 recurring-junction boundaries) in Gar and Mac, plus the two Mac_SAT01513 ground-truth blocks from the v3 test run
(E1 junction array 369.0-373.5 kb; module compound 423.9-426.7 kb with all v3 joint candidates >= 2 copies in the block).
Each module copy = units (element copy + following (motif)n tract). Module copies aligned by element order (global token alignment with
traceback); events per aligned pair by parsimony on the alignment (one event per changed tract, per element swap, per gap run):
 tract  (scale i)  : matched element, following tract differs by >= 1 motif unit
 unit1  (scale ii) : one E-bearing unit gained/lost, or element swap
 unitk  (ii, multi): gap run of >= 2 units, < half of the shorter module
 module (scale iii): gap run >= 3 units and >= half of the shorter module (module-sized gain/loss inside an aligned pair)
 edge              : end gap against a truncated (open) first/last module copy: not counted
bp partition = absolute bp each scale contributes (tract |delta|, bp of gapped units). Pairs: adjacent module copies (primary), all pairs.
Whole-module copy number (scale iii between arrays): per-compound module count; Var(log array length) = Var(log module count) +
Var(log mean module length) + 2 Cov over compounds per genome.
Controls (same code on synthetic module copies built from each compound's first full module):
 POS-tract (only tract changes, 40 % of tracts +-1..3 units), POS-unit (15 % of units lost or duplicated, tracts kept),
 POS-module (one copy loses its second half), NEG-shuffled (real module copies, unit order shuffled within each copy).
Env (sensitivity runs only): H3_SRC=v3, H3_GENOMES=Gar, H3_TAG=_v3Gar (suffix of the output names).
Outputs RESULTS/step1_compounds.tsv, step1_pairs.tsv, step1_controls.tsv, step1_summary.tsv, step1_modules.tsv (module copies, for steps 2-3)."""
import sys, os, collections, random, math, statistics as st
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import h3_common as C
rng = random.Random(20261121)
SC = ['tract', 'unit1', 'unitk', 'module']


def pair_rows(G, key, mods, p, which):
    out = []
    idx = [(a, a + 1) for a in range(len(mods) - 1)] if which == 'adjacent' else [(a, b) for a in range(len(mods)) for b in range(a + 1, len(mods))]
    for a, b in idx:
        r = C.compare_modules(mods[a]['units'], mods[b]['units'], p, a_open=(mods[a].get('open_start', False), mods[a].get('open_end', False)),
                              b_open=(mods[b].get('open_start', False), mods[b].get('open_end', False)))
        out.append(dict(r, a=a, b=b))
    return out


def summarise(prs):
    ev = collections.Counter(); bp = collections.Counter(); td = []
    for r in prs: ev.update(r['events']); bp.update(r['bp']); td += r['tract_diffs']
    te = sum(ev[s] for s in SC); tb = sum(bp[s] for s in SC)
    return ev, bp, te, tb, td


def synth(mods, kind, p):
    base = next((m for m in mods if not m['open_end']), mods[0])['units']
    base = [dict(u) for u in base]
    out = []
    n = len(mods)
    for k in range(n):
        us = [dict(u) for u in base]
        if kind == 'POS-tract':
            for u in us:
                if u['tract_bp'] is not None and rng.random() < 0.4: u['tract_bp'] = max(0, u['tract_bp'] + p * rng.choice([-3, -2, -1, 1, 2, 3]))
        elif kind == 'POS-unit':
            nu = []
            for u in us:
                r = rng.random()
                if r < 0.075: continue
                nu.append(u)
                if r > 0.925: nu.append(dict(u))
            us = nu or us
        elif kind == 'POS-module' and k == n // 2 and len(us) >= 4:
            us = us[:len(us) // 2]
        out.append(dict(units=us))
    return out


def main():
    os.makedirs(C.RES, exist_ok=True)
    CMP, PRS, CTL, MODS = [], [], [], []
    sets = []
    TAG = os.environ.get('H3_TAG', '')
    for G in os.environ.get('H3_GENOMES', 'Gar,Mac').split(','):
        D = C.load_genome(G)
        for t in D['tests']:
            nm = int(t.get('module_copies') or 0)
            if nm < 3: continue
            k_ = t['motif'] + ':' + t['block']
            sets.append((G, D['src'], t['motif'], k_, t['chrom'], int(t['start0']), int(t['end']), D['copies'][k_], D['bounds'].get(k_), t.get('anchor'), t.get('P_order'), t.get('q_order_BH', '')))
    # ground truth (v3 test run)
    D3 = C.load_genome('Mac', src=C.V3T, status_only=False)
    for bid in ['AC:15', 'AC:72']:
        cp = D3['copies'][bid]; cnt = collections.Counter(c['el'] for c in cp); cp = [c for c in cp if cnt[c['el']] >= 2]
        b = D3['blocks'][bid]; t3 = next((t for t in D3['tests'] if 'AC:' + t['block'] == bid), {})
        sets.append(('Mac', 'v3 test Mac_SAT01513 (ground truth)', 'AC', 'GT' + bid.split(':')[1], b['chrom'], int(b['start0']), int(b['end']), cp, D3['bounds'].get(bid), None, t3.get('P_order', ''), ''))
    for (G, src, motif, bid, chrom, s0, e0, copies, bounds, anc_t, P, q) in sets:
        p = C.period(motif)
        res = C.build_modules(copies, e0, bounds)
        if res is None: continue
        method, anc, mods = res
        if len(mods) < 3: continue
        for k, m in enumerate(mods):
            MODS.append((G, motif, bid, chrom, k, m['start0'], m['end'], m['length'], len(m['units']), ' '.join(m['labels']), ' '.join('' if u['tract_bp'] is None else str(u['tract_bp']) for u in m['units']),
                         ' '.join(str(u['start0']) for u in m['units']), ' '.join(str(u['el_bp']) for u in m['units']), int(m['open_end']), method, anc))
        out = {}
        for which in ['adjacent', 'all']:
            prs = pair_rows(G, bid, mods, p, which); ev, bp, te, tb, td = summarise(prs); out[which] = (ev, bp, te, tb, td)
            if which == 'adjacent':
                for r in prs:
                    PRS.append((G, motif, bid, r['a'], r['b'], len(mods[r['a']]['units']), len(mods[r['b']]['units']), mods[r['a']]['length'], mods[r['b']]['length'], r['matched'], r['columns'],
                                *[r['events'][s] for s in SC], *[r['bp'][s] for s in SC], r['bp']['element_length']))
        ev, bp, te, tb, td = out['adjacent']; eva, bpa, tea, tba, _ = out['all']
        L = [m['length'] for m in mods if not m['open_end']] or [m['length'] for m in mods]
        nu = [len(m['units']) for m in mods]
        dom_e = max(SC, key=lambda s: ev[s]) if te else 'none'; dom_b = max(SC, key=lambda s: bp[s]) if tb else 'none'
        absd = [abs(x) for x in td]
        CMP.append((G, src, motif, bid, chrom, s0, e0, method, anc, len(mods), round(st.median(L)), min(L), max(L), round(st.median(nu), 1), min(nu), max(nu), P, q,
                    *[ev[s] for s in SC], *[round(ev[s] / te, 3) if te else '' for s in SC], *[bp[s] for s in SC], *[round(bp[s] / tb, 3) if tb else '' for s in SC], dom_e, dom_b,
                    round(st.median(absd), 2) if absd else '', round(sum(1 for x in absd if x >= 1) / len(absd), 3) if absd else '', len(absd),
                    *[round(eva[s] / tea, 3) if tea else '' for s in SC], *[round(bpa[s] / tba, 3) if tba else '' for s in SC]))
        # paired NEG-: matched-unit fraction real vs unit order shuffled within module copies (10 shuffles)
        def mfrac(ms):
            pr = pair_rows(G, bid, ms, p, 'adjacent'); return sum(r['matched'] for r in pr) / max(1, sum(r['columns'] for r in pr))
        mf_real = mfrac(mods); mf_neg = []
        for _ in range(10):
            sm = []
            for m in mods:
                us = [dict(u) for u in m['units']]; rng.shuffle(us); sm.append(dict(units=us, open_start=m.get('open_start', False), open_end=m['open_end']))
            mf_neg.append(mfrac(sm))
        CMP[-1] = CMP[-1] + (round(mf_real, 3), round(st.mean(mf_neg), 3), round(sum(1 for v in mf_neg if v >= mf_real) / 10, 2))
        # controls
        for kind in ['POS-tract', 'POS-unit', 'POS-module', 'NEG-shuffled']:
            if kind == 'NEG-shuffled':
                sm = []
                for m in mods:
                    us = [dict(u) for u in m['units']]; rng.shuffle(us); sm.append(dict(units=us))
            else: sm = synth(mods, kind, p)
            prs = pair_rows(G, bid, sm, p, 'adjacent'); ev2, bp2, te2, tb2, _ = summarise(prs)
            CTL.append((G, motif, bid, kind, len(sm), *[round(ev2[s] / te2, 3) if te2 else '' for s in SC], *[round(bp2[s] / tb2, 3) if tb2 else '' for s in SC], te2))
    H = ['genome', 'source', 'motif', 'block', 'chrom', 'start0', 'end', 'module_method', 'anchor', 'module_copies', 'module_bp_median_closed', 'module_bp_min', 'module_bp_max',
         'units_per_module_median', 'units_min', 'units_max', 'P_order', 'q_order_BH'] + [f'events_{s}' for s in SC] + [f'event_share_{s}' for s in SC] + [f'bp_{s}' for s in SC] + \
        [f'bp_share_{s}' for s in SC] + ['dominant_scale_events', 'dominant_scale_bp', 'abs_tract_diff_units_median', 'share_matched_tracts_differing', 'matched_tracts_compared'] + \
        [f'allpairs_event_share_{s}' for s in SC] + [f'allpairs_bp_share_{s}' for s in SC] + ['matched_unit_fraction', 'NEG_shuffled_matched_unit_fraction_mean10', 'NEG_share_ge_real']
    C.io.write_table(f'{C.RES}/step1_compounds{TAG}.tsv', CMP, C.TAB.join(H))
    C.io.write_table(f'{C.RES}/step1_pairs{TAG}.tsv', PRS, C.TAB.join(['genome', 'motif', 'block', 'module_a', 'module_b', 'units_a', 'units_b', 'bp_a', 'bp_b', 'matched_units', 'alignment_columns'] +
                                                                     [f'events_{s}' for s in SC] + [f'bp_{s}' for s in SC] + ['bp_element_length']))
    C.io.write_table(f'{C.RES}/step1_controls{TAG}.tsv', CTL, C.TAB.join(['genome', 'motif', 'block', 'control', 'module_copies'] + [f'event_share_{s}' for s in SC] + [f'bp_share_{s}' for s in SC] + ['events']))
    C.io.write_table(f'{C.RES}/step1_modules{TAG}.tsv', MODS, C.TAB.join(['genome', 'motif', 'block', 'chrom', 'module', 'start0', 'end', 'length_bp', 'units', 'element_order', 'tract_bp_after_each_unit',
                                                                      'unit_start0', 'element_bp', 'open_end', 'module_method', 'anchor']))
    # summary
    SUM = []; TAG = os.environ.get('H3_TAG', '')
    def q3(v):
        v = sorted(v);
        if not v: return ('', '', '')
        return (round(st.median(v), 3), round(v[len(v) // 4], 3), round(v[(3 * len(v)) // 4], 3))
    idx = {h: i for i, h in enumerate(H)}
    for G in ['Gar', 'Mac', 'both']:
        for sub in ['all', 'P_order<0.05', 'units>=6', 'P_order<0.05 & units>=6']:
            sig = lambda r: r[idx['P_order']] not in ('', None) and float(r[idx['P_order']]) < 0.05
            big = lambda r: r[idx['units_per_module_median']] >= 6
            rs = [r for r in CMP if (G == 'both' or r[0] == G) and not str(r[3]).startswith('GT') and (sub == 'all' or (sub == 'P_order<0.05' and sig(r)) or (sub == 'units>=6' and big(r)) or (sub.startswith('P_order<0.05 &') and sig(r) and big(r)))]
            if not rs: continue
            row = [G, sub, len(rs)]
            for s in SC: row += [*q3([r[idx[f'event_share_{s}']] for r in rs if r[idx[f'event_share_{s}']] != ''])]
            for s in SC: row += [*q3([r[idx[f'bp_share_{s}']] for r in rs if r[idx[f'bp_share_{s}']] != ''])]
            ev = collections.Counter(r[idx['dominant_scale_events']] for r in rs); bb = collections.Counter(r[idx['dominant_scale_bp']] for r in rs)
            pe = {s: sum(r[idx[f'events_{s}']] for r in rs) for s in SC}; pb = {s: sum(r[idx[f'bp_{s}']] for r in rs) for s in SC}
            row += [';'.join(f'{k}:{v}' for k, v in ev.most_common()), ';'.join(f'{k}:{v}' for k, v in bb.most_common()),
                    ';'.join(f'{s}:{pe[s] / max(1, sum(pe.values())):.3f}' for s in SC), ';'.join(f'{s}:{pb[s] / max(1, sum(pb.values())):.3f}' for s in SC)]
            # log-variance decomposition of array length into module count x mean module length
            lnn = [math.log(r[idx['module_copies']]) for r in rs]; lnm = [math.log(max(1, (r[idx['end']] - r[idx['start0']]) / r[idx['module_copies']])) for r in rs]
            if len(rs) >= 3:
                vn, vm = st.pvariance(lnn), st.pvariance(lnm); mn, mm = st.mean(lnn), st.mean(lnm); cv = sum((a - mn) * (b - mm) for a, b in zip(lnn, lnm)) / len(rs); vt = vn + vm + 2 * cv
                row += [round(vn / vt, 3), round(vm / vt, 3), round(2 * cv / vt, 3)]
            else: row += ['', '', '']
            nm = [r[idx['module_copies']] for r in rs]; row += [st.median(nm), min(nm), max(nm)]
            mr = [r[idx['matched_unit_fraction']] for r in rs]; mn_ = [r[idx['NEG_shuffled_matched_unit_fraction_mean10']] for r in rs]
            row += [round(st.median(mr), 3), round(st.median(mn_), 3), sum(1 for a, b in zip(mr, mn_) if a > b), sum(1 for a, b in zip(mr, mn_) if a < b)]
            SUM.append(row)
    for kind in ['POS-tract', 'POS-unit', 'POS-module', 'NEG-shuffled']:
        rs = [r for r in CTL if r[3] == kind]
        row = ['controls', kind, len(rs)]
        for s in SC: row += [*q3([r[5 + SC.index(s)] for r in rs if r[5 + SC.index(s)] != ''])]
        for s in SC: row += [*q3([r[9 + SC.index(s)] for r in rs if r[9 + SC.index(s)] != ''])]
        row += [''] * 14
        SUM.append(row)
    HS = ['genome', 'subset', 'compounds'] + [f'event_share_{s}_{x}' for s in SC for x in ('median', 'q1', 'q3')] + [f'bp_share_{s}_{x}' for s in SC for x in ('median', 'q1', 'q3')] + \
         ['dominant_scale_by_events_counts', 'dominant_scale_by_bp_counts', 'pooled_event_shares', 'pooled_bp_shares', 'var_log_array_length_share_module_count', 'share_mean_module_length', 'share_2cov',
          'module_copies_median', 'module_copies_min', 'module_copies_max', 'matched_unit_fraction_median', 'NEG_shuffled_matched_unit_fraction_median', 'compounds_real_gt_NEG', 'compounds_real_lt_NEG']
    C.io.write_table(f'{C.RES}/step1_summary{TAG}.tsv', SUM, C.TAB.join(HS))
    for r in SUM: print(r[:3], r[-14:])
    for r in CMP:
        if str(r[3]).startswith('GT'): print(r)


if __name__ == '__main__':
    main()
