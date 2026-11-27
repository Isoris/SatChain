"""amb_subfamily.py (SatChain v5.0, 2026-11-25): ambiguity report for the number of subfamilies (k) of every family that has a
candidate split. REPORT-ONLY: reads a finished definitions folder, writes one table, one PDF gallery and one report into --out;
no definition table is changed and no name is reassigned. Rule: code/amb_rule.py; spec: docs/SPEC_ambiguity_ablation_v5.0.md.

For each family with a silhouette-by-k curve in families.tsv:
  1. the copy matrix is rebuilt from sampled_copies.tsv (same copies, same order) with the functions of the production code,
     IMPORTED, not copied: denovo_final.project / diag and lengthfirst_utils.prepare_restricted / subunits / phase_pair. The
     clustering lines (average linkage on the share of differing linked positions, k = 2..12, silhouette) are a nested function in
     denovo_final.subfam and cannot be imported: they are repeated in tree() below, and the rebuilt curve is compared with the
     silhouette_by_k column of families.tsv (column curve_max_abs_difference; 0.00 = the production curve is reproduced).
  2. independent half-samples: the copies are divided N_SPLITS times into two disjoint halves (inside every array), with a
     deterministic seed keyed by the family name (md5), so one family's result never depends on the other families. Each half is
     clustered on its own linked positions; the production rule is applied to each half (k chosen); for every k the groups of one
     half are predicted from the group consensuses of the other half and compared with its own groups (adjusted Rand index).
  3. amb_rule.decide(): ambiguity, failure mode, and the test of the competing k against the second evidence:
       resampling (required)   median ARI between independent half-samples
       length / indel events   called events that were NOT used as clustering characters; each event is ONE character
       linked substitutions    the linked positions are divided in two halves; groups built on one half must show a fixed
                               difference on the other half (both directions)
       arrays                  every new group holds >= MIN_IN_UNIT copies in >= ARR_MIN arrays
       unit phase (veto)       two groups that are one sequence read k sub-units later (lengthfirst_utils.phase_pair)
       class nesting (veto)    groups that cut across the monomer classes (rule MINPUR of denovo_final)
Controls on every gallery page: NEG-shuffled labels (agreement expected near 0) and POS-planted groups (three groups planted in a
synthetic matrix of the same size and array layout; the rule must return k = 3 and every test must support it).
usage: python -B -P -X utf8 amb_subfamily.py --genome G --defs <definitions folder of G> --out <dir> [--families A,B] [--splits 10]
       [--lengthfirst 2] [--no-gallery]"""
import os, sys, csv, argparse, hashlib, collections, datetime, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
import amb_rule as AR
csv.field_size_limit(1 << 30)
N_SPLITS = 10; KMAX = 12; POS_N = 600
COL = dict(full='#1F4E79', half='#9AA5B1', prod='#B22222', rec='#2E8B57', neg='#6B7280', pos='#B8860B', cand='#1b8a8f', band='#F2C14E')


def seed_of(family):
    """deterministic seed keyed by the family name (independent of every other family and of the order of the table)"""
    return int(hashlib.md5(family.encode()).hexdigest()[:8], 16)


def tree(M, idx, DNF):
    """the clustering step of denovo_final.subfam (top level) on the copies idx: linked positions (DNF.diag), permuted-column null,
    average linkage, silhouette for k = 2..KMAX. Returns dict(keep, null, variable, scores {k: silhouette}, labels {k: array})."""
    from scipy.cluster.hierarchy import linkage, fcluster
    from scipy.spatial.distance import squareform
    from sklearn.metrics import silhouette_score
    Ms = M[idx]; cand, keep = DNF.diag(Ms); rg = np.random.default_rng(11); Mp = Ms.copy()
    for c in range(Ms.shape[1]): Mp[:, c] = rg.permutation(Mp[:, c])
    out = dict(keep=keep, null=len(DNF.diag(Mp)[1]), variable=len(cand), scores={}, labels={})
    if len(keep) < 3 or len(keep) <= 2 * out['null']: return out
    D, Z = dist_tree(Ms[:, keep])
    for k in range(2, KMAX + 1):
        lab = fcluster(Z, k, 'maxclust')
        if len(set(lab)) < 2: continue
        out['scores'][k] = float(silhouette_score(D, lab, metric='precomputed')); out['labels'][k] = lab
    return out


def dist_tree(K):
    from scipy.cluster.hierarchy import linkage
    from scipy.spatial.distance import squareform
    ok = K < 4; m = len(K); D = np.zeros((m, m), np.float32)
    for i in range(m):
        both = ok[i] & ok; D[i] = ((K[i] != K) & both).sum(1) / np.maximum(both.sum(1), 1)
    D = (D + D.T) / 2; np.fill_diagonal(D, 0)
    return D, linkage(squareform(D, checks=False), 'average')


def production_pick(t, DNF, n_all=None):
    """k chosen by the production rule on one tree: finest k within KTOL of the best silhouette; 1 when the best silhouette is
    below MINSIL or fewer than two groups hold >= MINORF of the copies (>= 5 copies)."""
    if not t['scores']: return 1
    b = max(t['scores'].values()); k = max(k for k, v in t['scores'].items() if v >= b - DNF.KTOL)
    if t['scores'][k] < DNF.MINSIL: return 1
    lab = t['labels'][k]; n = n_all or len(lab)
    return k if sum(1 for v in collections.Counter(lab.tolist()).values() if v >= max(DNF.MINORF * n, 5)) >= 2 else 1


def predict(KX, labX, KY):
    """group of every copy of Y = the group of X whose consensus (on X's linked positions) is nearest"""
    gs = sorted(set(labX.tolist())); d = np.zeros((len(KY), len(gs)), np.float32); okY = KY < 4
    for j, g in enumerate(gs):
        rows = KX[labX == g]; c = np.array([np.bincount(col[col < 4], minlength=4).argmax() if (col < 4).any() else 4 for col in rows.T])
        both = okY & (c < 4); d[:, j] = ((KY != c) & both).sum(1) / np.maximum(both.sum(1), 1)
    return np.array(gs)[d.argmin(1)]


def halves(arrays, seed, r):
    """two disjoint halves of the copies, drawn inside every array"""
    rng = np.random.default_rng([seed, r]); A = []; B = []; by = collections.defaultdict(list)
    for i, a in enumerate(arrays): by[a].append(i)
    for a in sorted(by):
        ix = rng.permutation(by[a]); h = len(ix) // 2 + (int(rng.integers(0, 2)) if len(ix) % 2 else 0); A += ix[:h].tolist(); B += ix[h:].tolist()
    return np.array(sorted(A)), np.array(sorted(B))


def analyse(M, L, E, enames, arrays, lower, DNF, seed, p, n_splits=N_SPLITS, phase=None, start=None):
    """one family (or one planted control): tree on all copies, half-sample trees, the rule. M = copies x columns (substitution
    columns 0..L-1, then event characters), E = copies x independent events (bool), arrays / lower = array and class of each copy."""
    from scipy.cluster.hierarchy import fcluster
    n = len(M); arrays = np.asarray(arrays); full = tree(M, np.arange(n), DNF); kprod = production_pick(full, DNF)
    stab = collections.defaultdict(list); neg = []; choices = []; curves = []; rng = np.random.default_rng([seed, 999])
    for r in range(n_splits):
        A, B = halves(arrays, seed, r); tA = tree(M, A, DNF); tB = tree(M, B, DNF)
        for t in (tA, tB): choices.append(production_pick(t, DNF)); curves.append(dict(t['scores']))
        for (X, tX), (Y, tY) in (((A, tA), (B, tB)), ((B, tB), (A, tA))):
            for k in sorted(set(tX['labels']) & set(tY['labels'])):
                pr = predict(M[X][:, tX['keep']], tX['labels'][k], M[Y][:, tX['keep']]); stab[k].append(AR.ari(pr, tY['labels'][k]))
                if k == (kprod if kprod > 1 else 2): neg.append(AR.ari(pr, rng.permutation(tY['labels'][k])))
    sub = sorted(c for c in full['keep'] if c < L); hz = {}
    def half_positions(bk, fk):
        if len(sub) < 6: return dict(state='not_computable', detail=f'{len(sub)} linked substitution positions (6 needed)')
        res = []
        for a, b in ((0, 1), (1, 0)):
            X = sub[a::2]; Y = sub[b::2]
            if a not in hz: hz[a] = dist_tree(M[:, X])[1]
            fine = fcluster(hz[a], fk, 'maxclust'); broad = fcluster(hz[a], bk, 'maxclust') if bk > 1 else None
            Ky = M[:, Y]; C = np.zeros(Ky.shape, float)
            for j in range(Ky.shape[1]):
                col = Ky[:, j]; okc = col < 4; C[:, j] = (col != np.bincount(col[okc], minlength=4).argmax()) & okc
            res.append(AR.ev_characters(broad, fine, C, [str(c + 1) for c in Y], p, seed))
        ok = all(x['state'] == 'support' for x in res)
        return dict(state='support' if ok else 'no_support', detail='; '.join(f"{x['separated']}/{x['pairs']} sister pairs with a fixed position on the other half" for x in res), neg_share=max((x['neg_share'] for x in res if x['neg_share'] == x['neg_share']), default=float('nan')))
    lab = lambda k: None if k == 1 else full['labels'][k]
    def evaluate(bk, fk):
        fine = full['labels'][fk]; ev = collections.OrderedDict()
        ev['resampling'] = AR.ev_stability(stab.get(fk, []), p)
        e = AR.ev_characters(lab(bk), fine, E, enames, p, seed); e['detail'] = f"{e['separated']}/{e['pairs']} sister pairs with a fixed event; {e['detail']}" if e['state'] != 'not_computable' else e['detail']
        ev['length_indel_events'] = e; ev['linked_substitutions'] = half_positions(bk, fk); ev['arrays'] = AR.ev_recurrence(lab(bk), fine, arrays, p)
        ev['arrays']['detail'] = 'arrays with >= %d copies per new group: %s' % (p['MIN_IN_UNIT'], ev['arrays']['detail'])
        ev['unit_phase'] = phase(fine, AR.new_splits(lab(bk), fine, p)) if phase else dict(state='not_applicable', detail='no internal sub-unit')
        ev['class_nesting'] = AR.ev_nesting(fine, lower, p)
        return ev
    d = AR.decide(full['scores'], kprod, evaluate, choices, required=('resampling',), unsplit=1, p=p, start=start)
    if not d['steps'] and kprod > 1: d['info'] = dict(broad=1, fine=kprod, evidence=evaluate(1, kprod))
    d.update(full=full, kprod=kprod, stab=dict(stab), neg=neg, choices=choices, curves=curves, n=n, evaluate=evaluate)
    return d


def planted(arrays, seed, DNF, p):
    """POS- control: three planted groups in a synthetic matrix with the array layout of the family (<= POS_N copies): every group in
    every array, six fixed substitution columns and one event character per planted group, 1 % random substitutions."""
    rng = np.random.default_rng([seed, 7]); arrays = np.asarray(arrays); ix = np.sort(rng.choice(len(arrays), min(POS_N, len(arrays)), replace=False)); arr = arrays[ix]; n = len(arr); L = 120
    g = np.zeros(n, int)
    for a in set(arr.tolist()):
        w = np.where(arr == a)[0]; g[w] = rng.permutation(len(w)) % 3
    base = rng.integers(0, 4, L); M = np.tile(base, (n, 1)).astype(np.int8); noise = rng.random((n, L)) < 0.01; M[noise] = (M[noise] + 1) % 4
    for grp, cols in ((1, range(0, 6)), (2, range(10, 16))):
        for c in cols: M[g == grp, c] = (base[c] + 2) % 4
    E = np.stack([g == 1, g == 2], 1); lower = [f'{a}|{x}' for a, x in zip(arr.tolist(), g.tolist())]
    d = analyse(M, L, E, ['planted_event_1', 'planted_event_2'], arr, lower, DNF, seed + 1, p, n_splits=3)
    ev = d['evaluate'](1, 3) if 3 in d['full']['labels'] else {}
    return dict(k=d['recommended'], states={k: v['state'] for k, v in ev.items()}, stab=d['stab'].get(3, []))


def fmt_steps(d, key):
    st = d['steps'] or ([d['info']] if 'info' in d else [])
    pre = '' if d['steps'] else 'info '
    return ' | '.join(f"{pre}{s['broad']}->{s['fine']}: {s['evidence'][key]['state']} ({s['evidence'][key].get('detail', '')})" for s in st) or 'not tested'


def page(pdf, plt, G, F, row, d, pos, p, DNF):
    import textwrap
    from matplotlib.ticker import MaxNLocator
    fig = plt.figure(figsize=(11, 8.5)); gs = fig.add_gridspec(2, 3, height_ratios=[0.8, 1.3], hspace=0.5, wspace=0.34, left=0.07, right=0.98, top=0.85, bottom=0.03)
    sc = d['full']['scores']; ks = sorted(sc); ax = fig.add_subplot(gs[0, 0])
    for c in d['curves']:
        if c: ax.plot(sorted(c), [c[k] for k in sorted(c)], color=COL['half'], lw=0.8, alpha=0.7)
    ax.plot(ks, [sc[k] for k in ks], '-o', color=COL['full'], lw=2, ms=5); b = max(sc.values())
    ax.axhspan(b - p['TOL_EQ'], b, color=COL['band'], alpha=0.35, lw=0); ax.axhline(p['SEP_MIN'], color='#444444', ls='--', lw=1)
    ax.text(KMAX + 0.2, p['SEP_MIN'], f"SEP_MIN {p['SEP_MIN']:.2f}", fontsize=9, va='bottom', ha='right', color='#444444')
    if d['kprod'] in sc: ax.plot([d['kprod']], [sc[d['kprod']]], 's', ms=13, mfc='none', mec=COL['prod'], mew=2.2)
    if d['recommended'] in sc: ax.plot([d['recommended']], [sc[d['recommended']]], 'D', ms=9, color=COL['rec'])
    ax.set_xlabel('number of groups k', fontsize=11); ax.set_ylabel('silhouette', fontsize=11); ax.set_xticks(range(2, KMAX + 1)); ax.set_ylim(min(0, min(sc.values()) - 0.05), 1.05)
    ax.set_title('A  silhouette by k', loc='left', fontsize=12, fontweight='bold'); ax.tick_params(labelsize=10)
    ax.text(0.02, 0.97 if b < 0.6 else 0.03, f"dark line: all sampled copies\ngrey lines: half-samples\nyellow band: within TOL_EQ {p['TOL_EQ']:.2f} of the best\nred square: production k\ngreen diamond: k of the rule", transform=ax.transAxes, fontsize=8.5, va='top' if b < 0.6 else 'bottom', bbox=dict(fc='white', ec='none', alpha=0.8))
    bx = fig.add_subplot(gs[0, 1]); c = collections.Counter(d['choices']); xs = sorted(c)
    bx.bar([str(x) if x > 1 else '1\n(no split)' for x in xs], [c[x] for x in xs], color=COL['half'], width=0.6)
    for i, x in enumerate(xs): bx.text(i, c[x] + 0.2, str(c[x]), ha='center', fontsize=10)
    bx.set_xlabel('k chosen by the production rule', fontsize=11); bx.set_ylabel(f'half-samples (of {len(d["choices"])})', fontsize=11); bx.set_ylim(0, len(d['choices']) * 1.12)
    bx.set_title('B  choice in half-samples', loc='left', fontsize=12, fontweight='bold'); bx.tick_params(labelsize=10); bx.yaxis.set_major_locator(MaxNLocator(integer=True))
    cx = fig.add_subplot(gs[0, 2]); cats = [(f'k = {k}', d['stab'].get(k, []), COL['cand']) for k in [k for k in d['candidates'] if k > 1][:6]]
    cats += [('NEG-shuffled\nlabels', d['neg'], COL['neg']), ('POS-planted\n3 groups', pos['stab'], COL['pos'])]; rng = np.random.default_rng(1)
    for i, (nm, v, col) in enumerate(cats):
        if len(v): cx.plot(i + rng.uniform(-0.16, 0.16, len(v)), v, 'o', ms=4, color=col, alpha=0.75); cx.plot([i - 0.28, i + 0.28], [np.median(v)] * 2, color='black', lw=2)
        else: cx.text(i, 0.5, 'not\ncomputable', ha='center', fontsize=8, color='#666666')
    cx.axhline(p['STAB_MIN'], color='#444444', ls='--', lw=1); cx.text(len(cats) - 0.5, p['STAB_MIN'], f"STAB_MIN {p['STAB_MIN']:.2f}", fontsize=9, va='bottom', ha='right', color='#444444')
    cx.set_xticks(range(len(cats))); cx.set_xticklabels([x[0] for x in cats], fontsize=8.5, rotation=40, ha='right'); cx.set_ylim(-0.15, 1.08); cx.set_xlim(-0.6, len(cats) - 0.4)
    cx.set_ylabel('agreement between halves (ARI)', fontsize=11); cx.set_title('C  independent half-samples', loc='left', fontsize=12, fontweight='bold'); cx.tick_params(axis='y', labelsize=10)
    cx.text(0.02, 0.02, 'dot: one comparison; bar: median', transform=cx.transAxes, fontsize=8.5)
    tx = fig.add_subplot(gs[1, :]); tx.axis('off'); lines = []
    def sh(s, k, w=112):
        t = str(s['evidence'][k].get('detail', '')); return f"    {k.replace('_', ' ') + ':':<22}{s['evidence'][k]['state']:<15}{t[:w] + (' ...' if len(t) > w else '')}"
    for s in d['steps'][:3]:
        lines.append(f"refinement {s['broad']} -> {s['fine']}: {'ACCEPTED' if s['accepted'] else 'not accepted'} ({s['why']})")
        lines += [sh(s, k) for k in s['evidence']]
    if len(d['steps']) > 3: lines += textwrap.wrap(f"... {len(d['steps']) - 3} more refinement(s), all in the table: " + '; '.join(f"{s['broad']} -> {s['fine']} {'accepted' if s['accepted'] else 'not accepted'}" for s in d['steps'][3:]), 160)[:2]
    head = [f"ambiguity: {d['trigger']}.   Failure mode: {d['failure_mode']}.   Candidates k: {', '.join(map(str, d['candidates']))}.",
            f"production: k = {d['kprod']} on the curve, {row['n_subfamilies']} subfamilies in the tables ({row['positional_status']}).   Rule: k = {d['recommended']}, decision {d['decision']}"
            + (f"; finer structure not resolved at k = {', '.join(map(str, d['unresolved']))}." if d['unresolved'] else '.'),
            f"POS-planted 3 groups: rule returns k = {pos['k']}; tests: {', '.join(k.replace('_', ' ') + ' ' + v for k, v in pos['states'].items() if k in ('resampling', 'length_indel_events', 'linked_substitutions', 'arrays'))}."]
    head = '\n'.join(x for h in head for x in textwrap.wrap(h, 150))
    tx.text(0, 1.0, 'D  second evidence, from broad to fine', fontsize=12, fontweight='bold', va='top'); tx.text(0, 0.94, head, fontsize=9.5, va='top'); tx.text(0, 0.92 - 0.042 * (head.count('\n') + 2), '\n'.join(lines), fontsize=7.4, va='top', family='DejaVu Sans Mono')
    fig.suptitle(f"{F} ({G}): number of subfamilies, {d['n']:,} sampled copies in {len(set(row['_arrays']))} arrays, {len(d['full']['keep'])} linked positions", fontsize=14, fontweight='bold', x=0.02, ha='left', y=0.975)
    fig.text(0.02, 0.905, 'Report only: no definition is changed. Thresholds are proposals (amb_rule.DEFAULTS).\n"not accepted" = no second evidence for the finer groups; it is not evidence that the groups are absent.', fontsize=9, color='#444444')
    fig.text(0.98, 0.905, f'code/amb_subfamily.py, {datetime.date.today()}\nhalf-sample seed = md5 of the family name', fontsize=7.5, color='#666666', ha='right')
    pdf.savefig(fig); plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description='ambiguity report for the number of subfamilies (report only)')
    ap.add_argument('--genome', required=True); ap.add_argument('--defs', required=True); ap.add_argument('--out', required=True)
    ap.add_argument('--families', default=''); ap.add_argument('--splits', type=int, default=N_SPLITS); ap.add_argument('--lengthfirst', default=None, choices=['0', '1', '2'])
    ap.add_argument('--no-gallery', action='store_true'); a = ap.parse_args(); G = a.genome; D = a.defs; os.makedirs(a.out, exist_ok=True); t0 = time.time(); p = AR.pars()
    fam = list(csv.DictReader(open(f'{D}/families.tsv'), delimiter='\t')); lfcol = 'indel_events_called' in fam[0]
    lf = a.lengthfirst or os.environ.get('SATCHAIN_LENGTHFIRST') or ('2' if lfcol else '0'); os.environ['SATCHAIN_LENGTHFIRST'] = lf
    import denovo_final as DNF                      # functions only (its main block is guarded); reads SATCHAIN_LENGTHFIRST at import
    from satutils_contrib import lengthfirst_utils as LFU
    rep = {}
    for l in open(f'{D}/family_representatives.fa'):
        if l[0] == '>': k = l[1:].split()[0]
        else: rep[k] = l.strip()
    todo = [r for r in fam if r['silhouette_by_k'] not in ('NA', '')]
    if a.families: todo = [r for r in todo if r['family'] in set(a.families.split(','))]
    want = {r['family'] for r in todo}; cop = collections.defaultdict(list)
    for r in csv.DictReader(open(f'{D}/sampled_copies.tsv'), delimiter='\t'):
        if r['family'] in want: cop[r['family']].append((r['array_id'], r['monomer_class'], r['sequence'], r.get('class_subfamily', 'V1')))
    rows = []; pages = []
    for r in todo:
        F = r['family']; c = cop.get(F, [])
        if not c: continue
        t1 = time.time(); seqs = [x[2] for x in c]; arrays = [x[0] for x in c]; lower = [x[0] + '|' + x[1] for x in c]; seed = seed_of(F); phase = None
        if lf == '0': M = np.array([DNF.project(rep[F], s) for s in seqs]); L = M.shape[1]; E = np.zeros((len(c), 0), bool); en = []; ref = rep[F]; Mraw = M
        else:
            P = LFU.prepare_restricted(rep[F], seqs, DNF.project, DNF.LFW, DNF.LFMINCAR, DNF.LFMINSHARE) if lf == '2' else LFU.prepare(rep[F], seqs, DNF.LFW, DNF.LFMINCAR, DNF.LFMINSHARE)
            M = P['Mx']; L = P['L']; ref = P['ref']; Mraw = P['M']
        nsub, bnd = LFU.subunits(ref)
        if nsub > 1:
            def phase(fine, splits, Mraw=Mraw, ref=ref, bnd=bnd, nsub=nsub):
                hit = []; n = 0
                for _, ch in splits:
                    for i, x in enumerate(ch):
                        for y in ch[i + 1:]:
                            ia = np.where(fine == x)[0]; ib = np.where(fine == y)[0]
                            if min(len(ia), len(ib)) < LFU.MING: continue
                            n += 1; ph = LFU.phase_pair(ref, bnd, Mraw[ia], Mraw[ib])
                            if ph['artefact']: hit.append(f'{x}|{y} shift {ph["k"]}')
                return dict(state='against' if hit else 'no_conflict', detail=f'{nsub} sub-units; {len(hit)}/{n} sister pairs are one sequence read shifted' + (': ' + ', '.join(hit[:3]) if hit else ''))
        if lf != '0':
            used = set(); full_keep = DNF.diag(M)[1]
            used = {P['length_events'][x - L] for x in full_keep if x >= L}; ind = [j for j in range(len(P['events'])) if j not in used]
            E = P['E'][:, ind]; en = [P['events'][j]['name'] for j in ind]
        # production outcome 'one subfamily (...)': the production's own later checks left the family unsplit, so the rule starts from the unsplit family
        d = analyse(M, L, E, en, arrays, lower, DNF, seed, p, a.splits, phase, start=None if r['positional_status'] in ('clear', 'weak') else 1)
        tab = {int(x.split(':')[0]): float(x.split(':')[1]) for x in r['silhouette_by_k'].split(';')}; sc = d['full']['scores']
        diff = max([abs(sc.get(k, 9) - v) for k, v in tab.items()] + [0 if set(tab) == set(sc) else 9]) if sc else 9
        pos = planted(arrays, seed, DNF, p) if d['ambiguous'] else dict(k='NA', states={}, stab=[])
        # production outcome = the subfamily of each copy's class in the tables (after class assignment and joins), compared with the groups of the rule
        psub = np.array([x[3] for x in c]); pg = len(set(psub.tolist())); rl = d['full']['labels'][d['recommended']] if d['recommended'] > 1 else np.zeros(len(c), int)
        mj = set(AR.major_groups(rl, p)); rg = max(1, len(mj)); inmj = np.array([x in mj for x in rl.tolist()]) if rg > 1 else np.ones(len(c), bool)
        agree = 1.0 if pg == 1 and rg == 1 else (0.0 if 1 in (pg, rg) else AR.ari(psub[inmj], rl[inmj]))
        change = 'no' if d['decision'] == 'resolved_primary' or pg == rg else f'yes ({pg} -> {rg} groups)'      # same number: see agreement_rule_vs_production_ARI
        cc = collections.Counter(d['choices'])
        row = collections.OrderedDict(genome=G, family=F, confident_bp=r['confident_bp'], copies_sampled=d['n'], arrays_sampled=len(set(arrays)), linked_positions=len(d['full']['keep']), permuted_null=d['full']['null'],
            independent_events=len(en), production_status=r['positional_status'], n_subfamilies_production=r['n_subfamilies'], k_production_rule=d['kprod'],
            silhouette_by_k=';'.join(f'{k}:{sc[k]:.2f}' for k in sorted(sc)), curve_max_abs_difference=f'{diff:.2f}' if diff < 9 else 'curve not reproduced',
            near_equivalent_k=';'.join(map(str, d['near_equivalent'])), k_in_half_samples=';'.join(f'{k}:{v}' for k, v in sorted(cc.items())), modal_choice_share=f"{d['modal_share']:.2f}",
            ambiguous='yes' if d['ambiguous'] else 'no', trigger=d['trigger'], failure_mode=d['failure_mode'], selection_changes_with_sample='yes' if d['selection_changes_with_sample'] else 'no',
            candidate_k=';'.join(map(str, d['candidates'])))
        for key in ('resampling', 'length_indel_events', 'linked_substitutions', 'arrays', 'unit_phase', 'class_nesting'): row['evidence_' + key] = fmt_steps(d, key)
        row.update(steps='; '.join(f"{s['broad']}->{s['fine']}: {'accepted' if s['accepted'] else 'not accepted'} ({s['why']})" for s in d['steps']) or 'none (not ambiguous)',
                   k_rule=d['recommended'], decision=d['decision'], unresolved_k=';'.join(map(str, d['unresolved'])) or 'none', subfamilies_of_sampled_copies_production=pg, major_groups_rule=rg,
                   agreement_rule_vs_production_ARI=f'{agree:.2f}', production_choice_would_change=change,
                   NEG_shuffled_labels_median_ARI=f"{np.median(d['neg']):.2f}" if d['neg'] else 'NA', POS_planted_3_groups_k_returned=pos['k'],
                   POS_planted_tests=';'.join(f'{k}:{v}' for k, v in pos['states'].items()) or 'NA')
        rows.append(row); r['_arrays'] = arrays
        if d['ambiguous']: pages.append((F, r, d, pos))
        print(f"  {F}: n {d['n']}, k production {d['kprod']}, ambiguous {row['ambiguous']} ({d['failure_mode']}), rule k {d['recommended']} {d['decision']}, curve diff {row['curve_max_abs_difference']} ({time.time() - t1:.0f} s)", flush=True)
    tsv = f'{a.out}/amb_subfamily_{G}.tsv'
    with open(tsv, 'w', newline='') as fh:
        w = csv.DictWriter(fh, list(rows[0]), delimiter='\t', lineterminator='\n'); w.writeheader(); w.writerows(rows)
    if pages and not a.no_gallery:
        import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
        from matplotlib.backends.backend_pdf import PdfPages
        plt.rcParams.update({'pdf.fonttype': 42, 'ps.fonttype': 42, 'font.family': 'DejaVu Sans', 'axes.spines.top': False, 'axes.spines.right': False})
        with PdfPages(f'{a.out}/amb_subfamily_{G}_gallery.pdf') as pdf:
            for F, r, d, pos in pages: page(pdf, plt, G, F, r, d, pos, p, DNF)
    amb = [x for x in rows if x['ambiguous'] == 'yes']; fm = collections.Counter(x['failure_mode'] for x in amb); dc = collections.Counter(x['decision'] for x in rows)
    with open(f'{a.out}/REPORT_amb_subfamily_{G}_{datetime.date.today()}.txt', 'w', newline='\n') as fh:
        def say(s): print(s); fh.write(s + '\n')
        say(f'amb_subfamily.py {datetime.date.today()}  genome {G}  definitions {D}  (report only; SATCHAIN_LENGTHFIRST={lf}; {a.splits} x 2 half-samples per family)')
        say(f'thresholds (proposals): ' + ', '.join(f'{k}={v}' for k, v in p.items()))
        say(f'families with a silhouette-by-k curve: {len(rows)}; curve reproduced (difference 0.00): {sum(1 for x in rows if x["curve_max_abs_difference"] == "0.00")}')
        say(f'ambiguous: {len(amb)} ({"; ".join(f"{k}: {v}" for k, v in fm.most_common()) or "none"}); triggers: ' + '; '.join(f'{k}: {v}' for k, v in collections.Counter(x['trigger'] for x in amb).most_common()))
        say(f'production k at the upper limit of the scan (k = {KMAX}): {sum(1 for x in rows if x["k_production_rule"] == KMAX)} families')
        say('decisions: ' + '; '.join(f'{k}: {v}' for k, v in dc.most_common()) + f'; production choice would change: {sum(1 for x in rows if x["production_choice_would_change"].startswith("yes"))}')
        for x in rows: say(f"  {x['family']}\tk production {x['k_production_rule']} ({x['n_subfamilies_production']} subfamilies in the tables)\t{x['failure_mode']}\tcandidates {x['candidate_k']}\thalf-samples {x['k_in_half_samples']}\trule k {x['k_rule']}\t{x['decision']}\tchange {x['production_choice_would_change']}")
        say(f'done in {(time.time() - t0) / 60:.1f} min; table {tsv}')


if __name__ == '__main__':
    main()
