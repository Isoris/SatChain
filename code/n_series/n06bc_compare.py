"""n06bc_compare.py (2026-12-18, lane WL139): N06b and N06c on two annotations of the same copies, side by side. No new test: every number is
read from the two finished folders; the copies link a token of the second annotation to the library entry most of its copies came from.
  N06b_compare_tokens.tsv   one row per token of the second set: class and loci of its reading, and of the reading of its parent entry
  N06b_compare_summary.tsv  classes at >= 3 loci per haplotype, both sets, entries accepted above chance only (state 'element'); among the
                            readings not reached: pure repeats of a 1-6 bp unit, and readings on one chromosome (description added after the result)
  N06c_compare.tsv          effect, interval, q of every property x haplotype in both sets
usage: python -B -P -X utf8 code/n_series/n06bc_compare.py --inventory <n00_inventory> --copy-groups TSV --first <n06bc> --second <folder> --out-dir <dir>"""
import argparse, collections, os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from n_series import copy_groups as CG
from n_series.common import CHECK_COLUMNS, check_row, read_tsv, write_tsv
from n_series.n06bc_origin_properties import CLASSES


def parents(C):
    """token -> (entry with most of its copies, share of the copies)"""
    by = collections.defaultdict(collections.Counter)
    for c in C:
        if c['token']: by[c['token']][c['entry_id']] += 1
    return {t: (min(v, key=lambda e: (-v[e], e)), max(v.values()) / sum(v.values())) for t, v in by.items()}


def pure_repeat(s, longest=6):
    """a perfect tandem repeat of a 1-6 bp unit: another microsatellite, which arises by slippage and not by point changes of the host"""
    return any(s[k:] == s[:-k] for k in range(1, min(longest, len(s) - 1) + 1))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for x in ('inventory', 'copy-groups', 'first', 'second', 'out-dir'): ap.add_argument('--' + x, required=True)
    a = ap.parse_args(argv); o = a.out_dir; A = {r['entry_id']: r for r in read_tsv(f'{a.first}/N06b_emergence.tsv')}; B = read_tsv(f'{a.second}/N06b_emergence.tsv'); par = parents(CG.load_copies(a.inventory, a.copy_groups)); T = []
    for r in B:
        e, sh = par[r['entry_id']]; p = A[e]
        T.append(dict(token=r['entry_id'], haplotype=r['haplotype'], host_motif=r['host_motif'], copies=r['copies'], reading=r['reading'], reading_bp=r['reading_bp'], loci=r['loci_observed'], chromosomes=r['chromosomes_observed'], model_class=r['model_class'], parent_entry=e, share_from_parent=round(sh, 4),
                      parent_state=p['entry_state'], parent_copies=p['copies'], parent_reading=p['reading'], parent_loci=p['loci_observed'], parent_class=p['model_class'], same_reading=int(p['reading'] == r['reading']), same_class=int(p['model_class'] == r['model_class'])))
    write_tsv(f'{o}/N06b_compare_tokens.tsv', T, list(T[0])); S = []; la, lb = next(iter(A.values()))['annotation'], B[0]['annotation']
    for lab, rows in ((la, list(A.values())), (lb, B)):
        for h in ('Gar', 'Mac', 'all'):
            v = [r for r in rows if h in ('all', r['haplotype']) and r['entry_state'] == 'element']; m = [r for r in v if r['loci_observed']]; w = [r for r in m if int(r['loci_observed']) >= 3]; c = collections.Counter(r['model_class'] for r in w)
            S.append(dict(annotation=lab, haplotype=h, entries=len(v), copies=sum(int(r['copies']) for r in v), copies_length_ok=sum(int(r['copies_length_ok']) for r in v), entries_in_model=len(m), reading_at_one_locus=sum(r['loci_observed'] == '1' for r in m), reading_at_3_loci=len(w), **{x: c[x] for x in CLASSES}, share_not_reached=round(c[CLASSES[3]] / len(w), 4) if w else '',
                          not_reached_pure_microsatellite=sum(r['model_class'] == CLASSES[3] and pure_repeat(r['reading']) for r in w), not_reached_one_chromosome=sum(r['model_class'] == CLASSES[3] and r['chromosomes_observed'] == '1' for r in w),
                          fewer_chromosomes_than_expected=sum(float(r['chromosomes_observed']) < float(r['chromosomes_expected_by_opportunity']) - .5 for r in w)))
    write_tsv(f'{o}/N06b_compare_summary.tsv', S, list(S[0])); P = {(r['haplotype'], r['property']): r for r in read_tsv(f'{a.first}/N06c_properties.tsv')}; Q = {(r['haplotype'], r['property']): r for r in read_tsv(f'{a.second}/N06c_properties.tsv')}; R = []
    for k, x in P.items():
        y = Q[k]; d = dict(haplotype=k[0], property=k[1])
        for n, r in (('first', x), ('second', y)): d.update({f'{f}_{n}': r[f] for f in ('entries_tested', 'effect', 'ci95_low', 'ci95_high', 'P', 'q', 'reading', 'power_at_effect', 'effect_loci_sensitivity')})
        d.update(same_reading=int(x['reading'] == y['reading']), same_sign=int(float(x['effect']) * float(y['effect']) > 0) if x['effect'] and y['effect'] else '', first=la, second=lb); R.append(d)
    write_tsv(f'{o}/N06c_compare.tsv', R, list(R[0]))
    CK = [check_row('every_token_has_a_parent', 'all', len(T), sum(not t['parent_entry'] for t in T), ''), check_row('parent_is_one_entry', 'all', len(T), sum(t['share_from_parent'] < 1 for t in T), 'all copies of a token come from one library entry'), check_row('same_properties_in_both_sets', 'all', len(P), len(set(P) ^ set(Q)), ''),
          check_row('files_reopened_row_counts', 'all', 3, sum(len(read_tsv(f'{o}/{f}')) != n for f, n in (('N06b_compare_tokens.tsv', len(T)), ('N06b_compare_summary.tsv', len(S)), ('N06c_compare.tsv', len(R)))), '')]
    write_tsv(f'{o}/CHECKS_compare.tsv', CK, CHECK_COLUMNS)
    for c in CK: print(c['check'], c['n_tested'], c['n_fail'], c['result'])
    return int(any(c['result'] == 'FAIL' for c in CK))


if __name__ == '__main__':
    sys.exit(main())
