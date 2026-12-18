"""net_results.py (2026-12-18): result rows of the N01 / N02 / network stages in the fields of the result contract (spec v0.7, 07_RESULT_CONTRACT).
One row per test family (stratum x test x grain) with its call counts and power state, plus one row per called object (the strongest TOP per family),
plus the reused N02a / N02b rows and one BUILT row per graph layer. Status: COMPUTED (data) at most; checker NOT_CHECKED.
usage: python -B -X utf8 code/n_series/graphs/net_results.py --out <root holding n_series/> --results <results_net.tsv> [--commit <sha>]"""
import argparse, json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [HERE]
from net_common import read_tsv, write_tsv, RESULT_COLUMNS

TOP = 5


def call_rules(inf, path):
    """the two multiplicity rules on the same Monte Carlo draws: number of tests called by max-T, by BH, by both; per test, grain, genome and tail"""
    src = (('pair association', 'block', 'n01_pair_association.tsv.gz'), ('pair association', 'locus', 'n01_pair_association_locus.tsv.gz'),
           ('transition', 'oriented segment', 'n01_transition_tests.tsv'), ('self-transition', 'oriented segment', 'n01_transition_tests.tsv'), ('triplet', 'oriented segment', 'n01_triplet_tests.tsv'))
    out = []
    for test, grain, f in src:
        rows = [r for r in read_tsv(f'{inf}/{f}') if r.get('p_upper') and r.get('family', test) == test]
        for G in sorted({r['haplotype'] for r in rows}):
            R = [r for r in rows if r['haplotype'] == G]; fam = {}
            for r in R: fam[r['host_motif']] = fam.get(r['host_motif'], 0) + 1
            for tail, pm, q in (('upper', 'p_maxT_search_replay', 'q_upper'), ('lower', 'p_maxT_lower', 'q_lower')):
                a = [float(r[pm]) <= 0.05 for r in R]; b = [float(r[q]) <= 0.05 for r in R]
                out.append(dict(test=test, grain=grain, haplotype=G, tail=tail, families=len(fam), tests=len(R), largest_family=max(fam.values()), min_attainable_p=R[0]['min_attainable_p'],
                                called_maxT=sum(a), called_BH=sum(b), called_both=sum(x and y for x, y in zip(a, b)), maxT_only=sum(x and not y for x, y in zip(a, b)), BH_only=sum(y and not x for x, y in zip(a, b))))
    write_tsv(path, out, list(out[0]), ['call rule in use: single-step max-T, family-wise error 0.05 per family (one genome x host motif x test x grain) and per tail; BH = false discovery rate 0.05 on the Monte Carlo P of the same draws, same families',
                                        'neither rule is corrected across families or across the two tails'])
    return out


def build(root, path, commit, label='', prefix='WL139.NET'):
    n1 = f'{root}/n_series/n01'; inf = f'{n1}/inference'; n2 = f'{root}/n_series/n02'; g = f'{root}/n_series/graphs'
    call_rules(inf, f'{inf}/n01_call_rule_comparison.tsv')
    nc = json.load(open(f'{inf}/n01_null_contracts.json', encoding='utf-8')); nulls = nc['nulls']; h = nc['input_manifest_hash']
    nc2 = json.load(open(f'{n2}/n02_null_contracts.json', encoding='utf-8')); rows = []; k = [0]
    eset = label or nc.get('entry_set')            # what an entry id is: the library entries, or the groups of a copy-to-token table
    if not eset: raise SystemExit('the inference contract names no entry set: give --entry-set')

    def add(**kw):
        k[0] += 1; r = dict(result_id=f'{prefix}.R{k[0]:04d}', method_version=f'SatChain branch n-series-net-2026-12-17 @ {commit}', input_manifest_hash=h,
                            status='COMPUTED', checker_status='NOT_CHECKED'); r.update(kw); r['limitations'] = f'{eset}; ' + r.get('limitations', ''); rows.append(r)

    def nullf(nid):
        n = nulls.get(nid, {}); return dict(null_id=nid, null_version=n.get('version', ''), preserved_features='; '.join(n.get('preserves', [])),
                                            destroyed_features='; '.join(n.get('destroys', [])), exchangeability_unit=n.get('exchangeability_unit', ''))
    est = {('pair association', 'block'): ('N01a', 'N01a_pair_cooccurrence_block'), ('pair association', 'locus'): ('N01a', 'N01a_pair_cooccurrence_locus'),
           ('transition', ''): ('N01b', 'N01b_directed_transition'), ('self-transition', ''): ('N01b', 'N01b_self_transition'),
           ('direction', ''): ('N01b', 'N01b_direction'), ('triplet', ''): ('N01c', 'N01c_triplet_beyond_first_order')}
    for s in read_tsv(f'{inf}/n01_strata_support.tsv'):
        grain = s['grain'] if s['test'] == 'pair association' else ''; q, e = est[(s['test'], grain)]
        lim = ('calls = BH on the exact P inside the family' if s['test'] == 'direction' else 'calls = single-step max-T (FWER 0.05 per tail) inside the family, not corrected across families; BH q reported beside it') + '; not called + power < 0.8 = insufficient power'
        add(analysis_id=f'N01.{s["test"]}.{s["haplotype"]}.{s["host_motif"]}.{s["grain"]}', question_id=q, estimand_id=e, object_id=f'{s["haplotype"]}|{s["host_motif"]}', grain=s['grain'],
            eligibility=s['eligibility'], eligibility_reason=s.get('reason', ''), denominator_id=f'{s["grain"]}s of the stratum / tests in the family', denominator_value=f'{s["units"]} / {s["family_size"]}',
            conditioning='haplotype x host motif (entries exist in one stratum)', score='-log10 reference tail (hypergeometric for pairs, Poisson at the null mean otherwise); max over the family',
            tail='upper and lower separately' if s['test'] != 'direction' else 'two-sided', observed=('' if s['eligibility'] != 'ELIGIBLE' else f'called (BH on the exact P) {s["called_upper"]}' if s['test'] == 'direction' else f'called by max-T: upper {s["called_upper"]}, lower {s["called_lower"]}; by BH on the same draws: upper {s["called_bh_mc"]}, lower {s["called_bh_mc_lower"]}'),
            exact_support_or_B=s['B'], seed=s['seed'], tie_policy='ties counted against the claim', test_family=s.get('family_id', ''),
            selection_replay='yes: max-T over every test of the family in every null table' if s['test'] != 'direction' else 'none needed (fixed family, exact test)',
            power_calibration=f'declared effect: {s.get("declared_effect", "")}; powered but not called {s.get("not_called_powered", "")}; insufficient power {s.get("insufficient_power", "")}; smallest attainable P {s.get("min_attainable_p", "")}',
            limitations=lim + ('; WL04 power surfaces do not cover this estimand (pair / transition association): power is analytic at the max-T critical score' if s['test'] != 'direction' else ''),
            evidence_path=f'{inf}/n01_strata_support.tsv', **nullf(s['null_id']))
    # called objects
    pa = read_tsv(f'{inf}/n01_pair_association.tsv.gz')
    for G in sorted({r['haplotype'] for r in pa}):
        called = [r for r in pa if r['haplotype'] == G and r['call'].endswith('(called)')]
        for r in sorted(called, key=lambda r: (float(r['p_maxT_search_replay']) if r['call'].startswith('assoc') else float(r['p_maxT_lower']), -float(r['hg_score_observed'])))[:2 * TOP]:
            add(analysis_id=f'N01a.pair.{G}', question_id='N01a', estimand_id='N01a_pair_cooccurrence_block', object_id=f'{r["entry_a"]} + {r["entry_b"]}', grain='block', eligibility='ELIGIBLE',
                denominator_id='D_blocks_E', denominator_value=r['denominator_units'], conditioning=f'{r["haplotype"]} x {r["host_motif"]}; occupancies {r["units_a"]} / {r["units_b"]}; block sizes fixed',
                score='-log10 hypergeometric tail', tail='upper' if r['call'].startswith('assoc') else 'lower', observed=r['units_both'], expected=r['expected_null'], effect=f'obs/exp {r["obs_over_exp"]}',
                uncertainty=f'null sd {r["null_sd"]}', exact_support_or_B=nc['B'], seed=nc['seed'], tie_policy='ties against the claim', p=r['p_upper'] if r['call'].startswith('assoc') else r['p_lower'],
                q=f'max-T P {r["p_maxT_search_replay"] if r["call"].startswith("assoc") else r["p_maxT_lower"]}; BH q {r["q_upper"] if r["call"].startswith("assoc") else r["q_lower"]}',
                test_family=f'{r["haplotype"]}|{r["host_motif"]}|block|pair', selection_replay='max-T over the family', power_calibration=f'power (half shared) {r["power_half_shared"]}',
                limitations=f'{r["call"]}; locus-grain sensitivity in n01_pair_association_called.tsv', evidence_path=f'{inf}/n01_pair_association.tsv.gz', **nullf('N01A_CURVEBALL_v1'))
    for fn, q, e, nid, objf in (('n01_transition_tests.tsv', 'N01b', 'N01b_directed_transition', 'N01B_SEGMENT_MULTISET_PERM_v1', lambda r: f'{r["from_entry"]} -> {r["to_entry"]}'),
                                ('n01_triplet_tests.tsv', 'N01c', 'N01c_triplet_beyond_first_order', 'N01C_EULER_FIRST_ORDER_v1', lambda r: f'{r["entry_1"]} -> {r["entry_2"]} -> {r["entry_3"]}')):
        if not os.path.exists(f'{inf}/{fn}'): continue
        tr = [r for r in read_tsv(f'{inf}/{fn}') if r['call'].endswith('(called)')]
        for G in sorted({r['haplotype'] for r in tr}):
            for r in sorted([r for r in tr if r['haplotype'] == G], key=lambda r: -float(r.get('observed') or 0))[:2 * TOP]:
                up = r['call'].startswith('enriched')
                add(analysis_id=f'{q}.{fn[4:-10]}.{G}', question_id=q, estimand_id=e + ('_self' if r.get('family') == 'self-transition' else ''), object_id=objf(r), grain='oriented segment',
                    eligibility='ELIGIBLE', denominator_id='attainable places (max_attainable)', denominator_value=r['max_attainable'], conditioning=f'{r["haplotype"]} x {r["host_motif"]}',
                    score='-log10 Poisson tail at the null mean', tail='upper' if up else 'lower', observed=r['observed'], expected=r.get('expected_analytic') or r.get('expected_null'),
                    effect=f'obs/exp {r.get("obs_over_exp", "")}', uncertainty=f'null sd {r["null_sd"]}', exact_support_or_B=nc['B'] if 'transition' in fn else nc['B_triplet'], seed=nc['seed'],
                    tie_policy='ties against the claim', p=r['p_upper'] if up else r['p_lower'], q=f'max-T P {r["p_maxT_search_replay"] if up else r["p_maxT_lower"]}; BH q {r["q_upper"] if up else r["q_lower"]}',
                    test_family=f'{r["haplotype"]}|{r["host_motif"]}', selection_replay='max-T over the family', power_calibration=f'power {r.get("power_half_adjacent") or r.get("power_half")}',
                    limitations=r['call'], evidence_path=f'{inf}/{fn}', **nullf(nid))
    rec = read_tsv(f'{inf}/n01_composition_recurrence.tsv')
    for r in rec:
        if r['statistic'] != 'units_in_recurrent_set_all' or r['grain'] != 'block': continue
        add(analysis_id=f'N01e.recurrence.{r["haplotype"]}.{r["host_motif"]}', question_id='N01e', estimand_id='N01e_entry_set_recurrence_beyond_frequencies', object_id=f'{r["haplotype"]}|{r["host_motif"]}',
            grain='block', eligibility='ELIGIBLE', denominator_id='blocks with >= 2 entries', conditioning='block sizes and entry occupancies (curveball)', score=r['statistic'], tail='upper and lower',
            observed=r['observed'], expected=r['expected_null'], uncertainty=f'null 95 % {r["null_q025"]}-{r["null_q975"]}', exact_support_or_B=r['B'], seed=nc['seed'], tie_policy='ties against the claim',
            p=f'upper {r["p_upper"]}; lower {r["p_lower"]}', test_family='one statistic per stratum, not corrected across strata', selection_replay='not applicable (predeclared statistic)',
            limitations='the null does not preserve pairwise association: an excess is not evidence of subsets beyond pairs (that conditional test is REVIEW_REQUIRED, N04)',
            evidence_path=f'{inf}/n01_composition_recurrence.tsv', **nullf('N01A_CURVEBALL_v1'))
    # N02
    for r in read_tsv(f'{n2}/n02_reused_terminal.tsv'):
        add(analysis_id='N02ab.reused', question_id='N02a/N02b', estimand_id='N02b_compound_terminal_enrichment_host_matched', object_id=r.get('genome', r.get('haplotype', '')),
            grain='compound block', eligibility='ANSWERED', null_id='REUSED_cmc_terminal', null_version='cmc_terminal.py v5.0.2', observed='; '.join(f'{k}={v}' for k, v in r.items() if k not in ('n02_part', 'status')),
            status='COMPUTED', limitations='REUSED from the final run, not recomputed (spec: do not rerun answered host enrichment)', evidence_path=f'{n2}/n02_reused_terminal.tsv')
    ec = read_tsv(f'{n2}/n02_entry_context.tsv')
    for G in sorted({r['haplotype'] for r in ec}):
        el = [r for r in ec if r['haplotype'] == G and r['eligibility'] == 'ELIGIBLE']
        for key, nid, word in (('label_call', 'N02C_LABEL_REDRAW_HOSTCLASS_v1', 'label redraw'), ('locus_label_call', 'N02C_LABEL_REDRAW_HOSTCLASS_v1', 'locus-grain label redraw'), ('position_call', 'N02C_POSITION_REDRAW_SLOTS_v1', 'position redraw')):
            calls = [r for r in el if r[key].endswith('(called)')]; ip = sum(1 for r in el if r[key].startswith('insufficient'))
            n = nc2['nulls'][nid]
            add(analysis_id=f'N02c.{key[:-5]}.{G}', question_id='N02c', estimand_id=f'N02c_entry_terminal_share_{key[:-5]}_redraw', object_id=G, grain='entry (its occupied loci)' if key.startswith('locus') else 'entry (its occupied blocks)',
                eligibility='ELIGIBLE', denominator_id='eligible entries (above chance, >= 5 blocks)', denominator_value=len(el), conditioning='haplotype x host motif',
                null_id=nid, null_version=n['version'], preserved_features='; '.join(n['preserves']), destroyed_features='; '.join(n['destroys']), exchangeability_unit=n['exchangeability_unit'],
                score='terminal blocks (midpoint in the first or last tenth)', tail='two-sided', observed=f'called {len(calls)}; insufficient power {ip}', exact_support_or_B=n['support'], seed=nc2['seed'],
                test_family=f'eligible entries of {G}, {word}', selection_replay='none (every eligible entry tested)', power_calibration=f'declared effect {nc2["declared_effect"]}',
                limitations='BH inside the family; label and position redraws are separate families, never combined' + ('; PRIMARY (locus grain)' if key.startswith('locus') else '; secondary: blocks of one locus share their position, read the locus-grain row'),
                evidence_path=f'{n2}/n02_entry_context.tsv' + (f'; called: {", ".join(r["entry_id"] for r in calls[:8])}' if calls else ''))
    sh = read_tsv(f'{n2}/n02_chromosome_sharing_summary.tsv')
    for G in sorted({r['haplotype'] for r in sh}):
        c = {}
        for r in sh:
            if r['haplotype'] == G: c[r['sharing_class']] = c.get(r['sharing_class'], 0) + 1
        add(analysis_id=f'N02g.sharing.{G}', question_id='N02g', estimand_id='N02g_chromosome_sharing', object_id=G, grain='entry', eligibility='ELIGIBLE', denominator_id='entries',
            denominator_value=sum(c.values()), observed='; '.join(f'{k}: {v}' for k, v in sorted(c.items())), status='COMPUTED', limitations='descriptive; chromosome-specific = all copies on one chromosome, >= 10 copies',
            evidence_path=f'{n2}/n02_chromosome_sharing_summary.tsv')
    for f, q, what in (('n02_pair_context.tsv', 'N02d', 'pairs together in >= 5 blocks'), ('n02_composition_context.tsv', 'N02d', 'entry sets in >= 5 blocks')):
        rr = read_tsv(f'{n2}/{f}')
        for G in sorted({r['haplotype'] for r in rr}):
            el = [r for r in rr if r['haplotype'] == G and not r['label_call'].startswith('INEL')]; n = nc2['nulls']['N02C_LABEL_REDRAW_HOSTCLASS_v1']
            for pre, gr in (('label', 'block'), ('locus_label', 'locus')):
                add(analysis_id=f'N02d.{f[4:-12]}.{pre}.{G}', question_id=q, estimand_id=f'N02d_{f[4:-12]}_terminal_share_{pre}_redraw', object_id=G, grain=gr, eligibility='ELIGIBLE', denominator_id=what, denominator_value=len(el),
                    null_id='N02C_LABEL_REDRAW_HOSTCLASS_v1', null_version=n['version'], exact_support_or_B=n['support'], tail='two-sided', conditioning='haplotype x host motif',
                    observed=f'called {sum(1 for r in el if r[pre + "_call"].endswith("(called)"))}; insufficient power {sum(1 for r in el if r[pre + "_call"].startswith("insufficient"))}',
                    test_family=f'{what}, {G}, {gr} grain', selection_replay='no: pairs listed from n01 (association and placement are different questions, same data)', power_calibration=f'declared effect {nc2["declared_effect"]}',
                    limitations='BH inside the family; pairs share entries and blocks', evidence_path=f'{n2}/{f}')
    for r in read_tsv(f'{g}/graph_inventory.tsv'):
        add(analysis_id=f'NET.{r["layer"]}.{r["haplotype"]}', question_id='N01/N02 graph', estimand_id=f'{r["layer"]}_graph', object_id=r['haplotype'], grain='layer', eligibility='ELIGIBLE',
            observed=f'nodes {r["nodes"]}, edges {r["edges"]}, isolated {r["isolated_nodes"]}, components {r["components"]}', status='BUILT (implementation) / COMPUTED (data)',
            limitations='index layer; network metrics descriptive only, no clustering claim', evidence_path=f'{g}/{r["layer"]}.graphml')
    write_tsv(path, rows, RESULT_COLUMNS, [f'WL139 NET results (07_RESULT_CONTRACT fields); entry ids = {eset}; empty = not measured; status never above COMPUTED'])
    print(f'{len(rows)} result rows -> {path}')


if __name__ == '__main__':
    ap = argparse.ArgumentParser(); ap.add_argument('--out', required=True); ap.add_argument('--results', required=True); ap.add_argument('--commit', default=''); ap.add_argument('--entry-set', default='', help='label of the entry ids (default: the one the outputs carry)'); ap.add_argument('--id-prefix', default='WL139.NET')
    A = ap.parse_args(); build(A.out.replace('\\', '/'), A.results, A.commit, A.entry_set, A.id_prefix)
