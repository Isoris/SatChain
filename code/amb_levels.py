"""amb_levels.py (SatChain v5.0, 2026-11-25): the ambiguity rule (code/amb_rule.py) at the levels other than the subfamily, as far
as the existing tables allow. REPORT-ONLY: no definition table is changed. Spec: docs/SPEC_ambiguity_ablation_v5.0.md.

COMPUTED HERE (one long table, column `level`)
  letter        the cut max(90, chance threshold) inside each subfamily (denovo_final.py:337-338). The tree of the class consensuses
                is rebuilt with the production function famtest.pair_id (imported) and the production linkage; the number of letters
                at the cut is checked against the table (column reproduced). Candidates: the partitions at cut - LET_BAND, cut and
                cut + LET_BAND. Ambiguous when a join of the tree lies within LET_BAND points of the cut. Failure mode:
                poor_separation when no join-free stretch >= LET_GAP_MIN points exists within LET_WIN points of the cut (identities
                form a continuum), else unstable_selection (a flat stretch exists, the fixed cut is not inside it).
                Second evidence, from the tables: (a) length events carried by the sampled copies (sampled_copies.tsv, one event =
                one character; only for families with sampled copies), (b) arrays (every new letter in >= ARR_MIN arrays).
  family_gap    the per-family gap cut (family_gap_cut.py:50-51; needs --gapcut): candidates = the flat stretches of the family tree;
                primary score = stretch width. Ambiguous when the widest stretch is within GAP_TOL points of the next one or of the
                3-point limit MINW. poor_separation when the widest stretch is < MINW, else unstable_selection. Second evidence from
                the tables: arrays per piece only -> the rule cannot promote; its outcome is given with evidence_complete = no.
  family_75     the 75 % family cut (denovo_v3.py:28,121): per family the share of confident bp in classes whose own and second
                family representatives are within 3 identity points (column flexible of classes_families.tsv). Ambiguous when that
                share is >= FLEX_MIN. Evidence: none in the tables (needs the copies of both families) -> flag only.
  sequence_cluster  step 55 K (55c_cluster_kmer.py:100-109; needs --k55 <55_K_choice.tsv>): scores = mean silhouette per K; second
                evidence in that table = ARI between restart seeds and across k (resampling); no other test -> evidence_complete = no.
SPECIFIED ONLY (see the spec): architecture classes are reported by abl_evidence_state.py (class margin + threshold sweep);
cross-species links are kept as ambiguous by xsp_library.py:230-262 and no cross-species run exists yet.
Thresholds introduced here (proposals): LET_BAND 2.0, LET_WIN 5.0, LET_GAP_MIN 3.0, GAP_TOL 1.0, FLEX_MIN 0.10.
usage: python -B -P -X utf8 amb_levels.py --genome G --defs <definitions folder of G> --out <dir> [--gapcut <gap-cut folder of G>]
       python -B -P -X utf8 amb_levels.py --k55 <55_K_choice.tsv> --out <dir>        (sequence clusters only; table amb_levels_joint.tsv)"""
import os, sys, csv, argparse, collections, datetime, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
import amb_rule as AR
csv.field_size_limit(1 << 30)
LET_BAND = 2.0; LET_WIN = 5.0; LET_GAP_MIN = 3.0; GAP_TOL = 1.0; FLEX_MIN = 0.10; MINW = 3.0     # MINW = family_gap_cut.py:21
COLS = ['genome', 'level', 'object', 'family', 'n_items', 'production_choice', 'candidates', 'primary_score', 'margin', 'ambiguous', 'failure_mode', 'evidence_length_events', 'evidence_arrays',
        'evidence_other', 'evidence_complete', 'steps', 'rule_outcome', 'decision_if_rule_applied', 'production_choice_would_change', 'reproduced', 'note']
rd = lambda p: csv.DictReader(open(p, newline=''), delimiter='\t')


def letters(G, D, p):
    import famtest as ft
    from scipy.cluster.hierarchy import linkage, fcluster
    T = {r['length_stratum']: float(r['family_threshold']) for r in rd(f'{D}/thresholds.tsv')}; Tof = lambda L: T.get(ft.stratum(L), 75.0)
    seq = {(r['array_id'], r['monomer_class']): r['sequence'] for r in rd(f'{D}/support.tsv')}
    mem = collections.defaultdict(list); let = {}
    for r in rd(f'{D}/classes_families.tsv'):
        if r['family'] == 'unsupported' or r['sequence_type'] != 'complex': continue
        k = (r['array_id'], r['monomer_class']); mem[r['subfamily']].append(k); let[k] = r['letter']
    multi = {s: sorted(m) for s, m in mem.items() if len(m) > 1}; fams = {s.rsplit('.', 1)[0] for s in multi}; cop = collections.defaultdict(list)
    for r in rd(f'{D}/sampled_copies.tsv'):
        if r['family'] in fams: cop[r['family']].append(((r['array_id'], r['monomer_class']), r.get('length_events_carried', 'none')))
    out = []; pc = AR.pars(MINOR=0.0, MIN_GROUP=1, MIN_IN_UNIT=1)       # class-level array test: one class in an array counts
    for s, m in sorted(multi.items()):
        F = s.rsplit('.', 1)[0]; n = len(m); Dm = np.zeros((n, n))
        for i in range(n):
            for j in range(i + 1, n): Dm[i, j] = Dm[j, i] = max(0.0, ft.pair_id(seq[m[i]], seq[m[j]], 0))
        cut = max(90.0, float(np.median([Tof(len(seq[k])) for k in m]))); Z = linkage((100 - Dm)[np.triu_indices(n, 1)], method='average'); joins = np.sort(100 - Z[:, 2])
        part = lambda c: fcluster(Z, 100 - c, 'distance'); cs = [cut - LET_BAND, cut, min(100.0, cut + LET_BAND)]; P = [part(c) for c in cs]; nl = [len(set(x.tolist())) for x in P]
        margin = float(np.min(np.abs(joins - cut))); amb = margin < LET_BAND
        pts = np.concatenate([[cut - LET_WIN], joins[(joins > cut - LET_WIN) & (joins < cut + LET_WIN)], [cut + LET_WIN]]); flat = float(np.max(np.diff(pts)))
        mode = 'none' if not amb else ('poor_separation' if flat < LET_GAP_MIN else 'unstable_selection')
        cc = [(k, e) for k, e in cop.get(F, []) if k in set(m)]; steps = []; acc = 0; ev_e = []; ev_a = []; complete = True; promoted = False
        if amb:
            ix = {k: i for i, k in enumerate(m)}
            if cc:
                names = sorted({x for _, e in cc for x in e.split(';') if x != 'none'}); C = np.array([[x in e.split(';') for x in names] for _, e in cc], float).reshape(len(cc), len(names))
                units = [k[0] for k, _ in cc]; lab = lambda t: np.array([P[t][ix[k]] for k, _ in cc])
            for t in (1, 2):
                if nl[t] == nl[acc]: continue
                if cc: e1 = AR.ev_characters(lab(acc), lab(t), C, names, p); e2 = AR.ev_recurrence(lab(acc), lab(t), units, p)
                else: e1 = dict(state='not_computable', detail='no sampled copies for this family'); e2 = AR.ev_recurrence(P[acc], P[t], [k[0] for k in m], pc)
                if e1['state'] == 'not_computable' or e2['state'] == 'not_computable': complete = False
                ok, why = AR.combine(dict(length_events=e1, arrays=e2), (), p); steps.append(f"{nl[acc]}->{nl[t]} letters: {'accepted' if ok else 'not accepted'} ({why})")
                ev_e.append(f"{nl[acc]}->{nl[t]}: {e1['state']} ({e1.get('detail', '')})"); ev_a.append(f"{nl[acc]}->{nl[t]}: {e2['state']} ({e2.get('detail', '')})")
                if ok: acc = t; promoted = True
        rec = nl[acc] if amb else nl[1]; dec = 'resolved_primary' if not amb else ('resolved_second_evidence' if promoted else 'unresolved_kept_broad')
        out.append(dict(genome=G, level='letter', object=s, family=F, n_items=n, production_choice=f'{nl[1]} letters at {cut:.0f} %', candidates=';'.join(f'{c:.0f} %: {x}' for c, x in zip(cs, nl)),
                        primary_score=f'widest join-free stretch within {LET_WIN:.0f} points: {flat:.1f}', margin=f'{margin:.1f}', ambiguous='yes' if amb else 'no', failure_mode=mode,
                        evidence_length_events=' | '.join(ev_e) or 'not tested', evidence_arrays=' | '.join(ev_a) or 'not tested', evidence_other='copy-level linked substitutions and resampling: not computed at this level',
                        evidence_complete='not needed' if not amb else ('yes' if complete else 'no'), steps='; '.join(steps) or 'none', rule_outcome=f'{rec} letters', decision_if_rule_applied=dec,
                        production_choice_would_change=('yes' if complete else 'yes (evidence incomplete)') if rec != nl[1] else 'no', reproduced='yes' if nl[1] == len({let[k] for k in m}) else f'no (table {len({let[k] for k in m})})',
                        note='' if cc or not amb else 'class-level array test only'))
    return out


def gapcut(G, D, GC, p):
    out = []; arr = collections.defaultdict(lambda: collections.defaultdict(set)); bp = collections.defaultdict(collections.Counter)
    for r in rd(f'{GC}/class_pieces.tsv'): arr[r['family_75']][r['piece']].add(r['array_id']); bp[r['family_75']][r['piece']] += int(r['good_bp'])
    for r in rd(f'{GC}/family_gap_cut.tsv'):
        F = r['family']; st = []
        for x in r['widest_stretches'].split(';'):
            if x: a, b = map(float, x.split('-')); st.append((b - a, a, b))
        st.sort(reverse=True); w1 = float(r['stretch_width']); w2 = st[1][0] if len(st) > 1 else 0.0; split = r['decision'] == 'split'
        amb = w1 >= MINW - GAP_TOL and ((w1 - w2) <= GAP_TOL or abs(w1 - MINW) <= GAP_TOL)
        mode = 'none' if not amb else ('poor_separation' if w1 < MINW else 'unstable_selection')
        tot = sum(bp[F].values()) or 1; big = [q for q, v in bp[F].items() if v / tot >= p['MINOR']]; na = {q: len(arr[F][q]) for q in big}
        ea = 'not tested' if not split else (('support' if min(na.values()) >= p['ARR_MIN'] else 'no_support') + ' (arrays per piece: ' + '; '.join(f"{q.split('.')[-1]}: {v}" for q, v in sorted(na.items())) + ')')
        out.append(dict(genome=G, level='family_gap', object=F, family=F, n_items=r['n_classes'], production_choice=f"{r['decision']}" + (f" at {r['cut']} % ({r['pieces']} pieces)" if split else ''),
                        candidates='stretches ' + r['widest_stretches'], primary_score=f'widest stretch {w1:.1f} points; next {w2:.1f}', margin=r['margin'], ambiguous='yes' if amb else 'no', failure_mode=mode,
                        evidence_length_events='not computed (needs the copies of each piece)', evidence_arrays=ea, evidence_other='jackknife over classes and copy-level characters: specified only',
                        evidence_complete='not needed' if not amb else 'no', steps='none', rule_outcome='whole' if amb else r['decision'],
                        decision_if_rule_applied='resolved_primary' if not amb else 'unresolved_kept_broad', production_choice_would_change='yes (evidence incomplete)' if amb and split else 'no', reproduced='read from the gap-cut table',
                        note='' if not amb else 'one test only (arrays): the rule cannot promote; outcome = the broad choice until the other tests exist'))
    return out


def family75(G, D, p):
    out = []; fb = collections.Counter(); tb = collections.Counter(); nf = collections.Counter(); nc = collections.Counter(); sec = collections.defaultdict(collections.Counter)
    for r in rd(f'{D}/classes_families.tsv'):
        if r['family'] == 'unsupported' or r['sequence_type'] != 'complex': continue
        F = r['family']; b = int(r['good_bp']); tb[F] += b; nc[F] += 1
        if r['flexible'] == '1': fb[F] += b; nf[F] += 1; sec[F][r['second_family']] += b
    fam = {r['family']: r for r in rd(f'{D}/families.tsv')}
    family75.n_complex = len(tb)                                       # rows are written only for families with >= 1 flexible class
    for F in sorted(tb, key=lambda f: -tb[f]):
        sh = fb[F] / max(1, tb[F]); amb = sh >= FLEX_MIN; r = fam.get(F, {})
        if not nf[F]: continue
        out.append(dict(genome=G, level='family_75', object=F, family=F, n_items=nc[F], production_choice=f"family at threshold {r.get('family_threshold', 'NA')} %", candidates=f"{F} alone; {F} + " + ', '.join(f'{k} ({v} bp)' for k, v in sec[F].most_common(3)),
                        primary_score=f'{nf[F]} of {nc[F]} classes flexible; {sh:.2f} of the confident bp', margin=f"cohesion min {r.get('cohesion_min_identity', 'NA')} vs threshold {r.get('family_threshold', 'NA')}",
                        ambiguous='yes' if amb else 'no', failure_mode='poor_separation' if amb else 'none', evidence_length_events='not computed', evidence_arrays='not computed',
                        evidence_other='needs the copies of both families (linked positions, events): specified only', evidence_complete='not needed' if not amb else 'no', steps='none',
                        rule_outcome='not decided (flag only)', decision_if_rule_applied='resolved_primary' if not amb else 'not decided (no second evidence in the tables)', production_choice_would_change='not decided' if amb else 'no',
                        reproduced='read from classes_families.tsv', note='flexible = second family representative within 3 identity points (denovo_v3.py:16)'))
    return out


def k55(path, p):
    rows = [r for r in rd(path) if not r['K'].startswith('#')]; sc = {int(r['K']): float(r['mean_silhouette']) for r in rows}; prim = next(int(r['K']) for r in rows if r['chosen'] == 'yes')
    def ev(b, f):
        r = next(x for x in rows if int(x['K']) == f); v = min(float(r['min_ARI_across_k']), float(r['min_ARI_restarts']))
        return dict(resampling=dict(state='support' if v >= p['STAB_MIN'] else 'no_support', detail=f"min ARI across k {r['min_ARI_across_k']}, between restart seeds {r['min_ARI_restarts']}"))
    d = AR.decide(sc, prim, ev, None, required=('resampling',), unsplit=1, p=p)
    return [dict(genome='joint', level='sequence_cluster', object='step 55 K', family='', n_items=len(rows), production_choice=f'K = {prim}', candidates=';'.join(map(str, d['candidates'])),
                 primary_score=';'.join(f'{k}:{v:.2f}' for k, v in sorted(sc.items())), margin=f"{sorted(sc.values())[-1] - sorted(sc.values())[-2]:.2f}", ambiguous='yes' if d['ambiguous'] else 'no', failure_mode=d['failure_mode'],
                 evidence_length_events='not computed', evidence_arrays='not computed', evidence_other=' | '.join(f"{s['broad']}->{s['fine']}: resampling {s['evidence']['resampling']['state']} ({s['evidence']['resampling']['detail']})" for s in d['steps']) or 'not tested',
                 evidence_complete='not needed' if not d['ambiguous'] else 'no', steps='; '.join(f"{s['broad']}->{s['fine']}: {'accepted' if s['accepted'] else 'not accepted'} ({s['why']})" for s in d['steps']) or 'none',
                 rule_outcome=f"K = {d['recommended']}" + (' (1 = one cluster)' if d['recommended'] == 1 else ''), decision_if_rule_applied=d['decision'], production_choice_would_change='not decided (evidence incomplete)' if d['ambiguous'] else 'no',
                 reproduced='read from 55_K_choice.tsv', note='only the resampling test exists in the step-55 tables; independent sequence characters per cluster are specified only')]


def main():
    ap = argparse.ArgumentParser(description='ambiguity report at the letter, family and sequence-cluster levels (report only)')
    ap.add_argument('--genome', default='joint'); ap.add_argument('--defs', default=''); ap.add_argument('--out', required=True); ap.add_argument('--gapcut', default=''); ap.add_argument('--k55', default='')
    a = ap.parse_args(); G = a.genome; os.makedirs(a.out, exist_ok=True); p = AR.pars(); t0 = time.time(); family75.n_complex = 0
    if not (a.defs or a.k55): ap.error('give --genome with --defs (letter, family levels) and / or --k55 (sequence clusters)')
    rows = letters(G, a.defs, p) + family75(G, a.defs, p) if a.defs else []
    if a.gapcut and a.defs: rows += gapcut(G, a.defs, a.gapcut, p)
    if a.k55: rows += k55(a.k55, p)
    tsv = f'{a.out}/amb_levels_{G}.tsv'
    with open(tsv, 'w', newline='') as fh:
        w = csv.DictWriter(fh, COLS, delimiter='\t', lineterminator='\n'); w.writeheader(); w.writerows(rows)
    with open(f'{a.out}/REPORT_amb_levels_{G}_{datetime.date.today()}.txt', 'w', newline='\n') as fh:
        def say(s): print(s); fh.write(s + '\n')
        say(f'amb_levels.py {datetime.date.today()}  genome {G}  definitions {a.defs}  (report only)')
        say(f'thresholds (proposals): LET_BAND={LET_BAND}, LET_WIN={LET_WIN}, LET_GAP_MIN={LET_GAP_MIN}, GAP_TOL={GAP_TOL}, FLEX_MIN={FLEX_MIN}; from amb_rule: FIX={p["FIX"]}, ARR_MIN={p["ARR_MIN"]}, MIN_IN_UNIT={p["MIN_IN_UNIT"]}, N_EVID_MIN={p["N_EVID_MIN"]}, STAB_MIN={p["STAB_MIN"]}')
        for lv in ('letter', 'family_gap', 'family_75', 'sequence_cluster'):
            x = [r for r in rows if r['level'] == lv]
            if not x: say(f'{lv}: not run (input not given)'); continue
            am = [r for r in x if r['ambiguous'] == 'yes']
            head = f'{family75.n_complex} complex families, {len(x)} with >= 1 flexible class (rows of the table)' if lv == 'family_75' else f'{len(x)} objects'
            say(f"{lv}: {head}; ambiguous {len(am)} ({'; '.join(f'{k}: {v}' for k, v in collections.Counter(r['failure_mode'] for r in am).most_common()) or 'none'}); "
                f"decisions: {'; '.join(f'{k}: {v}' for k, v in collections.Counter(r['decision_if_rule_applied'] for r in x).most_common())}; evidence complete among ambiguous: {sum(1 for r in am if r['evidence_complete'] == 'yes')}; "
                f"production choice would change: {sum(1 for r in x if r['production_choice_would_change'] == 'yes')} with complete evidence, {sum(1 for r in x if r['production_choice_would_change'] == 'yes (evidence incomplete)')} with incomplete evidence" + (f"; table reproduced: {sum(1 for r in x if r['reproduced'] == 'yes')} of {len(x)}" if lv == 'letter' else ''))
        say('specified only: architecture classes (see abl_evidence_state.py), cross-species links (xsp_library.py keeps them as ambiguous; no run yet)')
        say(f'done in {(time.time() - t0) / 60:.1f} min; table {tsv}')


if __name__ == '__main__':
    main()
