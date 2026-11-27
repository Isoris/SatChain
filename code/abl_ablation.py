"""abl_ablation.py (SatChain v5.0, 2026-11-25): structural ablation (leave one component out) on a finished architecture folder.
REPORT-ONLY: reads loci.tsv, features.tsv, thresholds.tsv (+ axes_loci.tsv for one check); writes three tables and one report into
--out. No class is reassigned and nothing in the architecture folder is changed. Spec: docs/SPEC_ambiguity_ablation_v5.0.md, part C.

The ordered, oriented feature string of each locus is built with the production functions, IMPORTED from
feature_association_graph.py (tokens, orient, edges; level 'fine'). A unit = the tokens from one run of the dominant family (the
anchor) to the next. A component f = one feature (kind + name, strand ignored) with >= MIN_OCC occurrences in the locus.

EXPERIMENT 1, feature hidden from the ANALYSIS (the sequence is unchanged). The tokens of f are hidden in every locus; the tokens
on each side of a hidden token are NOT treated as neighbours (no A-C edge is made). Recomputed per locus:
  order_conservation   mean similarity of the unit strings to the modal unit string (1 - token edit distance / longer length)
  unit_recurrence      share of the units whose string equals the modal string
  connectivity         share of the distinct features of the locus in the largest connected piece of its association graph
  similarity_class     mean Jaccard similarity of the edge fingerprint to the other loci of the same genome and class
  nearest_locus        the locus with the most similar fingerprint (a proxy for subclass membership; class_subtype itself is
                       assigned by array_levels.py and is not recomputed here)
  organisation         axis-A class from run coordinates (only a hidden satellite family changes it; proxy, see the report)
  delta S_f = S_original - S_without_f for each measure.
CONTROL (NEG-random matched): the same number of token occurrences is hidden at random among the non-anchor tokens that are not f
(frequency-matched), N_CTRL times, seed keyed by locus and component. POS-anchor: the anchor itself is hidden (no unit is left:
order conservation must fall to 0).
Component class UNDER THE SELECTED MEASUREMENT (order_conservation; not a statement about biological necessity):
  core        delta >= D_MIN and delta > the 95th percentile of the control (hiding f lowers the measure more than random tokens)
  accessory   delta <= -D_MIN and delta < the 5th percentile of the control (f is present in some units only; hiding it raises it)
  redundant   |delta| < D_MIN, f present in >= REC_MIN of the units, connectivity delta < D_MIN
  unresolved  everything else (including loci with < MIN_UNITS units)
Limit: a feature that sits identically in every unit gives delta near 0 (the units stay as similar as before), so this measurement
calls it redundant, not core; see delta_similarity_class and delta_connectivity for what the similarity between loci depends on.
EXPERIMENT 2, simulated deletion (in silico). The intervals of f are removed from the coordinates: span, run share of the span,
unit lengths and the organisation proxy are recomputed. Each removal creates a new junction A-C: these are listed and counted as
SIMULATED, never as observed associations (the fingerprint after deletion excludes them, so the fingerprint measures of experiment
2 equal those of experiment 1 by construction and are not repeated). For each simulated junction the table says whether the same
junction is observed somewhere in the genome. The full class (P needs the spacer-sequence test, the subtypes need array_levels) is
NOT recomputed: that needs array_architecture.classify() on re-measured loci, i.e. the locus sequences (specified only).
Thresholds (proposals): MIN_OCC 2, MIN_UNITS 4, N_CTRL 100, D_MIN 0.10, REC_MIN 0.50.
usage: python -B -P -X utf8 abl_ablation.py --arch <architecture folder> --out <dir> [--n-ctrl 100] [--genome G ...]"""
import os, sys, csv, argparse, collections, datetime, hashlib, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
csv.field_size_limit(1 << 30)
MIN_OCC = 2; MIN_UNITS = 4; N_CTRL = 100; D_MIN = 0.10; REC_MIN = 0.50
rd = lambda p: csv.DictReader(open(p, newline=''), delimiter='\t')
tid = lambda t: f'{t[0]}:{t[1]}{t[2]}'             # oriented token (kind : name + strand); a gene-array run and an ncRNA gene of the same name stay apart
fid = lambda t: (t[0], t[1])                       # feature (kind, name), strand ignored


def edit(a, b):
    """token edit distance"""
    if a == b: return 0
    prev = list(range(len(b) + 1))
    for i, x in enumerate(a, 1):
        cur = [i] + [0] * len(b)
        for j, y in enumerate(b, 1): cur[j] = min(prev[j] + 1, cur[j - 1] + 1, prev[j - 1] + (x != y))
        prev = cur
    return prev[-1]


def measures(tok, anchor, hidden=frozenset()):
    """tok = oriented tokens of one locus; anchor = indices of the anchor runs; hidden = indices hidden from the analysis.
    Returns dict(n_units, order_conservation, unit_recurrence, connectivity, edges (set of visible neighbour pairs))."""
    vis = [i for i in range(len(tok)) if i not in hidden]; E = set(); par = {}
    def find(x):
        while par[x] != x: par[x] = par[par[x]]; x = par[x]
        return x
    for i in vis: par.setdefault(tid(tok[i]), tid(tok[i]))
    for i, j in zip(range(len(tok)), range(1, len(tok))):
        if i in hidden or j in hidden: continue                       # neighbours across a hidden token are not neighbours
        a, b = tid(tok[i]), tid(tok[j]); E.add((a, b)); par[find(a)] = find(b)
    comp = collections.Counter(find(x) for x in par); conn = max(comp.values()) / len(par) if par else 0.0
    an = [i for i in anchor if i not in hidden]; units = [tuple(tid(tok[i]) for i in range(a, b) if i not in hidden) for a, b in zip(an, an[1:])]
    out = dict(n_units=len(units), order_conservation=float('nan'), unit_recurrence=float('nan'), connectivity=conn, edges=E)
    if len(anchor) >= 2 and not an: out.update(order_conservation=0.0, unit_recurrence=0.0)          # anchor hidden: no unit is left
    if len(units) >= 2:
        modal, n = collections.Counter(units).most_common(1)[0]; out['unit_recurrence'] = n / len(units); memo = {}
        for u in units:
            if u not in memo: memo[u] = 1 - edit(u, modal) / max(len(u), len(modal), 1)
        out['order_conservation'] = float(np.mean([memo[u] for u in units]))
    return out


def organisation(runs, span, TH):
    """axis-A class from run coordinates. runs = [(start, end, is_anchor)]; rule of array_axes.py (thresholds read from the folder)"""
    if not runs: return 'no run', 0.0, 0, float('nan')
    rel = sum(e - s for s, e, _ in runs) / max(1, span); st = sorted(s for s, e, a in runs if a); ul = np.diff(st) if len(st) > 1 else np.array([])
    reg = float((np.abs(ul - np.median(ul)) <= TH['P_TOL'] * np.median(ul)).mean()) if len(ul) else 0.0
    if len(runs) == 1: c = 'single run'
    elif rel >= TH['R_COLINEAR']: c = 'continuous'
    elif len(ul) >= TH['P_MIN_UNITS'] and reg >= TH['P_MIN_REG']: c = 'periodic units'
    elif rel >= TH['S_MAX']: c = 'blocks'
    elif len(runs) >= 3: c = 'scattered'
    else: c = 'unclassified'
    return c, rel, len(ul), reg


def jacc(a, b):
    u = len(a | b); return len(a & b) / u if u else float('nan')


def main():
    ap = argparse.ArgumentParser(description='structural ablation on the feature strings (report only)')
    ap.add_argument('--arch', required=True); ap.add_argument('--out', required=True); ap.add_argument('--n-ctrl', type=int, default=N_CTRL); ap.add_argument('--genome', nargs='*', default=None)
    a = ap.parse_args(); A = a.arch; os.makedirs(a.out, exist_ok=True); t0 = time.time()
    import feature_association_graph as FAG                 # tokens(), orient(): the production token rules (imported, not copied)
    TH = dict(R_COLINEAR=0.8, S_MAX=0.3, P_MIN_UNITS=4, P_TOL=0.25, P_MIN_REG=0.7)
    if os.path.exists(f'{A}/thresholds.tsv'): TH.update({r['threshold']: float(r['value']) for r in rd(f'{A}/thresholds.tsv') if r['threshold'] in TH})
    LOC = {(r['genome'], r['locus_id']): r for r in rd(f'{A}/loci.tsv') if not a.genome or r['genome'] in a.genome}; F = collections.defaultdict(list)
    for r in rd(f'{A}/features.tsv'):
        if (r['genome'], r['locus_id']) in LOC: F[(r['genome'], r['locus_id'])].append(r)
    AX = {(r['genome'], r['locus_id']): r['axis_A_organisation'] for r in rd(f'{A}/axes_loci.tsv')} if os.path.exists(f'{A}/axes_loci.tsv') else {}
    T = {}; ROW = {}; ANC = {}
    for k, rows in F.items():
        rows.sort(key=lambda r: int(r['order'])); tok = []; trow = []; i = 0
        while i < len(rows):                                  # one group = a run row, or an interruption row with its fine rows; FAG.tokens gives the tokens of the group
            j = i + 1
            while rows[i]['kind'] == 'INT' and j < len(rows) and rows[j]['level'] == 'fine': j += 1
            if rows[i]['level'] != 'fine':
                g = rows[i:j]; t = FAG.tokens(g, 'fine'); tok += t; trow += (g[1:] if len(g) > 1 else g)[:len(t)] if t else []
            i = j
        if LOC[k]['strand_major'] == '-': trow = trow[::-1]
        tok = FAG.orient(tok, LOC[k]['strand_major']); dom = LOC[k]['dominant_family']
        if len(tok) < 2: continue
        T[k] = tok; ROW[k] = trow          # anchor = runs of the dominant family (run rows carry the family in `sublabel`; gene-array runs are named by gene type)
        ANC[k] = [i for i, (t, r) in enumerate(zip(tok, trow)) if t[3] and (r['sublabel'] == dom or t[1] == dom or t[1].startswith(dom + '.'))]
    BASE = {k: measures(T[k], ANC[k]) for k in T}
    touch = {k: collections.defaultdict(set) for k in T}      # feature -> the edges of the locus that touch it
    for k, tok in T.items():
        for x, y in zip(tok, tok[1:]): e = (tid(x), tid(y)); touch[k][fid(x)].add(e); touch[k][fid(y)].add(e)
    byg = collections.defaultdict(list)
    for k in T: byg[k[0]].append(k)
    OBS = {G: set().union(*(BASE[k]['edges'] for k in ks)) for G, ks in byg.items()}
    def sims(k, f=None, own=None):
        """mean Jaccard to the other loci of the same genome and class, and the nearest locus (f hidden in every locus)"""
        mine = own if own is not None else BASE[k]['edges']; best = (-1.0, ''); same = []
        for m in byg[k[0]]:
            if m == k: continue
            s = jacc(mine, BASE[m]['edges'] - touch[m].get(f, set()) if f else BASE[m]['edges'])
            if s != s: continue
            if s > best[0]: best = (s, m[1])
            if LOC[m]['arch_class'] == LOC[k]['arch_class']: same.append(s)
        return (float(np.mean(same)) if same else float('nan')), best
    def runs_of(k, drop=frozenset()):
        return [(int(r['start0']), int(r['end']), i in set(ANC[k])) for i, (t, r) in enumerate(zip(T[k], ROW[k])) if t[3] and i not in drop]
    # check of the organisation proxy against the table
    agree = [organisation(runs_of(k), int(LOC[k]['span_bp']), TH)[0] == AX[k] for k in T if k in AX]
    PL = collections.defaultdict(collections.Counter)        # check of the rebuilt strings: their edges must equal assoc_edges_per_locus_fine.tsv
    if os.path.exists(f'{A}/assoc_edges_per_locus_fine.tsv'):    # (that table names an edge without the kind, so rows with the same text are summed)
        for r in rd(f'{A}/assoc_edges_per_locus_fine.tsv'): PL[(r['genome'], r['locus_id'])][r['edge']] += int(r['observed'])
    same_string = [collections.Counter(f'{x[1]}{x[2]} -> {y[1]}{y[2]}' for x, y in zip(T[k], T[k][1:])) == PL[k] for k in T if k in PL]
    comp_rows = []; del_rows = []; type_acc = collections.defaultdict(list); f2 = lambda x: 'NA' if x != x else f'{round(float(x), 2) + 0.0:.2f}'
    for k in sorted(T):
        tok = T[k]; anc = set(ANC[k]); b = BASE[k]; G, lid = k; cl = LOC[k]['arch_class']; nonanc = [i for i in range(len(tok)) if i not in anc]
        occ = collections.defaultdict(list)
        for i in nonanc: occ[fid(tok[i])].append(i)
        comps = [(f, ix, '') for f, ix in sorted(occ.items(), key=lambda x: (-len(x[1]), x[0])) if len(ix) >= MIN_OCC]
        if len(anc) >= 2: comps.append((('sat', LOC[k]['dominant_family']), sorted(anc), 'POS-anchor'))
        sim0, near0 = sims(k); org0 = organisation(runs_of(k), int(LOC[k]['span_bp']), TH); span = int(LOC[k]['span_bp'])
        nu_with = lambda ix: len({sum(1 for x in sorted(anc) if x <= i) for i in ix if any(x <= i for x in anc) and any(x > i for x in anc)})
        for f, ix, ctl in comps:
            hid = frozenset(ix); m = measures(tok, ANC[k], hid); d = {x: b[x] - m[x] for x in ('order_conservation', 'unit_recurrence', 'connectivity')}
            sim1, near1 = sims(k, f, m['edges']) if not ctl else (float('nan'), ('', '')); org1 = organisation(runs_of(k, hid), span, TH) if f[0] in ('sat', 'array') else org0
            pool = [i for i in nonanc if i not in hid]; cd = []; rng = np.random.default_rng(int(hashlib.md5(f'{lid}|{f[1]}'.encode()).hexdigest()[:8], 16))
            if not ctl and len(pool) >= len(ix) and b['n_units'] >= 2:
                for _ in range(a.n_ctrl if len(tok) <= 3000 else max(20, a.n_ctrl // 5)):
                    c = measures(tok, ANC[k], frozenset(rng.choice(pool, len(ix), replace=False).tolist())); cd.append(b['order_conservation'] - c['order_conservation'])
            cd = np.array(cd, float); q = np.percentile(cd, [5, 50, 95]) if len(cd) else [float('nan')] * 3; do = d['order_conservation']; share = nu_with(ix) / b['n_units'] if b['n_units'] else float('nan')
            if ctl: cls = 'POS- control (anchor)'
            elif b['n_units'] < MIN_UNITS or do != do or not len(cd): cls = 'unresolved'
            elif do >= D_MIN and do > q[2]: cls = 'core'
            elif do <= -D_MIN and do < q[0]: cls = 'accessory'
            elif abs(do) < D_MIN and share >= REC_MIN and d['connectivity'] < D_MIN: cls = 'redundant'
            else: cls = 'unresolved'
            comp_rows.append(collections.OrderedDict(genome=G, locus_id=lid, arch_class=cl, dominant_family=LOC[k]['dominant_family'], n_units=b['n_units'], n_tokens=len(tok), component_kind=f[0], component=f[1], control=ctl or 'none',
                occurrences=len(ix), share_of_units_with_component=f2(share), order_conservation=f2(b['order_conservation']), order_conservation_without=f2(m['order_conservation']), delta_order_conservation=f2(do),
                NEG_random_matched_delta_median=f2(q[1]), NEG_random_matched_delta_p05=f2(q[0]), NEG_random_matched_delta_p95=f2(q[2]), n_control_draws=len(cd),
                unit_recurrence=f2(b['unit_recurrence']), delta_unit_recurrence=f2(d['unit_recurrence']), delta_connectivity=f2(d['connectivity']), similarity_class=f2(sim0), delta_similarity_class=f2(sim0 - sim1),
                nearest_locus=near0[1], nearest_locus_without=near1[1], nearest_locus_changes='NA' if ctl else ('yes' if near1[1] != near0[1] else 'no'),
                organisation=org0[0], organisation_without=org1[0], organisation_changes='yes' if org1[0] != org0[0] else 'no', measurement='order_conservation', component_class_under_measurement=cls))
            if ctl: continue
            # ---- experiment 2: simulated deletion of the intervals of f
            iv = sorted((int(ROW[k][i]['start0']), int(ROW[k][i]['end'])) for i in ix); mg = []
            for s, e in iv:
                if mg and s <= mg[-1][1]: mg[-1][1] = max(mg[-1][1], e)
                else: mg.append([s, e])
            shift = lambda p: p - sum(min(p, e) - s for s, e in mg if s < p); dbp = sum(e - s for s, e in mg)
            r2 = [(shift(s), shift(e), an) for s, e, an in runs_of(k, hid if f[0] in ('sat', 'array') else frozenset())]; org2 = organisation(r2, span - dbp, TH)
            keep = [i for i in range(len(tok)) if i not in hid]; jn = [(tid(tok[x]), tid(tok[y])) for x, y in zip(keep, keep[1:]) if y - x > 1]
            del_rows.append(collections.OrderedDict(genome=G, locus_id=lid, arch_class=cl, component_kind=f[0], component=f[1], occurrences=len(ix), deleted_bp=dbp, span_bp=span, span_after_bp=span - dbp,
                run_share_of_span=f2(org0[1]), run_share_after=f2(org2[1]), unit_length_regularity=f2(org0[3]), unit_length_regularity_after=f2(org2[3]), organisation=org0[0], organisation_after=org2[0],
                organisation_changes='yes' if org2[0] != org0[0] else 'no', simulated_junctions=len(jn), distinct_simulated_junctions=len(set(jn)), simulated_junctions_also_observed_in_genome=sum(1 for j in set(jn) if j in OBS[G]),
                simulated_junctions_counted_as_observed=0, examples='; '.join(f'{x} -> {y} (simulated)' for x, y in list(dict.fromkeys(jn))[:3])))
        # ---- class level: hide a whole feature kind
        for kind in sorted({t[0] for i, t in enumerate(tok) if i not in anc}):
            ix = [i for i in nonanc if tok[i][0] == kind]
            if b['n_units'] < MIN_UNITS or not ix: continue
            m = measures(tok, ANC[k], frozenset(ix)); pool = [i for i in nonanc if tok[i][0] != kind]; rng = np.random.default_rng(int(hashlib.md5(f'{lid}|kind|{kind}'.encode()).hexdigest()[:8], 16)); cd = []
            if len(pool) >= len(ix):
                for _ in range(min(a.n_ctrl, 30)): cd.append(b['order_conservation'] - measures(tok, ANC[k], frozenset(rng.choice(pool, len(ix), replace=False).tolist()))['order_conservation'])
            type_acc[(G, cl, kind)].append((b['order_conservation'] - m['order_conservation'], float(np.mean(cd)) if cd else float('nan'), b['connectivity'] - m['connectivity']))
    def write(name, rows):
        if not rows: return
        with open(f'{a.out}/{name}', 'w', newline='') as fh:
            w = csv.DictWriter(fh, list(rows[0]), delimiter='\t', lineterminator='\n'); w.writeheader(); w.writerows(rows)
    iq = lambda v: 'NA' if not len(v) else f'{f2(np.median(v))} ({f2(np.percentile(v, 25))} to {f2(np.percentile(v, 75))})'
    type_rows = []
    for (G, cl, kind), v in sorted(type_acc.items()):
        d = np.array([x[0] for x in v]); c = np.array([x[1] for x in v]); c = c[~np.isnan(c)]; cn = np.array([x[2] for x in v])
        type_rows.append(collections.OrderedDict(genome=G, arch_class=cl, hidden_kind=kind, hidden_kind_name=FAG.KNAME.get(kind, kind), n_loci=len(v), delta_order_conservation_median_IQR=iq(d),
            NEG_random_matched_delta_median_IQR=iq(c), loci_with_delta_ge_D_MIN=int((d >= D_MIN).sum()), loci_with_delta_le_minus_D_MIN=int((d <= -D_MIN).sum()), delta_connectivity_median_IQR=iq(cn)))
    write('abl_ablation_components.tsv', comp_rows); write('abl_ablation_by_type.tsv', type_rows); write('abl_ablation_deletion.tsv', del_rows)
    with open(f'{a.out}/REPORT_abl_ablation_{datetime.date.today()}.txt', 'w', newline='\n') as fh:
        def say(s): print(s); fh.write(s + '\n')
        say(f'abl_ablation.py {datetime.date.today()}  architecture {A}  (report only; no class reassigned)')
        say(f'thresholds (proposals): MIN_OCC={MIN_OCC}, MIN_UNITS={MIN_UNITS}, N_CTRL={a.n_ctrl}, D_MIN={D_MIN}, REC_MIN={REC_MIN}; measurement = order_conservation')
        say(f'wiring check: the edges of the feature strings rebuilt here equal assoc_edges_per_locus_fine.tsv in {sum(same_string)} of {len(same_string)} loci')
        say(f'loci with a feature string: {len(T)}; with >= {MIN_UNITS} units: {sum(1 for k in T if BASE[k]["n_units"] >= MIN_UNITS)}; organisation proxy equals axis A of the table in {sum(agree)} of {len(agree)} loci')
        real = [r for r in comp_rows if r['control'] == 'none']; pos = [r for r in comp_rows if r['control'] != 'none' and int(r['n_units']) >= 2]
        say(f'EXPERIMENT 1: {len(real)} components (locus x feature, >= {MIN_OCC} occurrences) in {len({(r["genome"], r["locus_id"]) for r in real})} loci')
        say(f'  POS-anchor control: order conservation falls to 0 in {sum(1 for r in pos if r["order_conservation_without"] == "0.00")} of {len(pos)} loci with >= 2 units')
        for G in sorted(byg):
            for cl in 'PCVISRG':
                x = [r for r in real if r['genome'] == G and r['arch_class'] == cl]
                if not x: continue
                c = collections.Counter(r['component_class_under_measurement'] for r in x); t = [r for r in x if int(r['n_units']) >= MIN_UNITS and r['delta_order_conservation'] != 'NA']
                d = np.array([float(r['delta_order_conservation']) for r in t]); n = np.array([float(r['NEG_random_matched_delta_median']) for r in t if r['NEG_random_matched_delta_median'] != 'NA'])
                say(f"  {G} {cl}: {len(x)} components in {len({r['locus_id'] for r in x})} loci; core {c['core']}, accessory {c['accessory']}, redundant {c['redundant']}, unresolved {c['unresolved']}; "
                    f"delta order conservation median (IQR) {iq(d)} in {len(t)} testable components; NEG-random matched {iq(n)}; connectivity delta >= {D_MIN}: {sum(1 for r in x if r['delta_connectivity'] != 'NA' and float(r['delta_connectivity']) >= D_MIN)}; "
                    f"similarity-to-class delta >= {D_MIN}: {sum(1 for r in x if r['delta_similarity_class'] != 'NA' and float(r['delta_similarity_class']) >= D_MIN)}; nearest locus changes {sum(1 for r in x if r['nearest_locus_changes'] == 'yes')}; organisation changes {sum(1 for r in x if r['organisation_changes'] == 'yes')}")
        say('  class level, a whole feature kind hidden: see abl_ablation_by_type.tsv')
        for r in type_rows:
            if r['arch_class'] in 'PIS' and r['n_loci'] >= 3: say(f"    {r['genome']} {r['arch_class']} hide {r['hidden_kind']}: {r['n_loci']} loci, delta {r['delta_order_conservation_median_IQR']}, NEG-random matched {r['NEG_random_matched_delta_median_IQR']}")
        say(f'EXPERIMENT 2 (simulated deletion): {len(del_rows)} components; organisation proxy changes in {sum(1 for r in del_rows if r["organisation_changes"] == "yes")}; '
            f'simulated junctions {sum(r["simulated_junctions"] for r in del_rows)} ({sum(r["distinct_simulated_junctions"] for r in del_rows)} distinct per component, {sum(r["simulated_junctions_also_observed_in_genome"] for r in del_rows)} also observed somewhere in the genome); counted as observed associations: 0')
        ch = collections.Counter((r['organisation'], r['organisation_after']) for r in del_rows if r['organisation_changes'] == 'yes')
        say('  organisation changes after deletion: ' + ('; '.join(f'{x} -> {y}: {n}' for (x, y), n in ch.most_common()) or 'none'))
        say('NOT computed: the full architecture class and the class subtype after ablation (need array_architecture.classify and array_levels on re-measured loci)')
        say(f'done in {(time.time() - t0) / 60:.1f} min')


if __name__ == '__main__':
    main()
