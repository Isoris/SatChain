"""h3_step3_paired.py (2026-11-21, lane H3_grape_modules). Paired comparison of step-3 levels: real adjacent module-copy pair vs its own
NEG- (unit-shuffle, genome window); counts real > NEG, real < NEG, Wilcoxon signed-rank P (scipy). Output RESULTS/step3_paired_tests.tsv."""
import sys, os, csv, collections, statistics as st
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import h3_common as C
from scipy.stats import wilcoxon
P = C.rows(f'{C.RES}/step3_pairs.tsv'); d = collections.defaultdict(dict)
for r in P: d[(r['genome'], r['block'], r['module_a'], r['module_b'], r['pair'])][r['comparison']] = r
OUT = []
for G in ['Gar', 'Mac']:
    for m in ['exact_AC', 'w95_AC', 'exact_E', 'w95_E', 'w95_any']:
        for neg in ['NEG-unit-shuffle', 'NEG-genome']:
            a = [(float(v['real'][m]), float(v[neg][m])) for k, v in d.items() if k[0] == G and not k[1].startswith('GT') and neg in v]
            OUT.append((G, m, neg, len(a), st.median(x for x, _ in a), st.median(y for _, y in a), sum(x > y for x, y in a), sum(x < y for x, y in a), '%.2g' % wilcoxon([x - y for x, y in a]).pvalue))
C.io.write_table(f'{C.RES}/step3_paired_tests.tsv', OUT, C.TAB.join(['genome', 'level', 'control', 'pairs', 'real_median_bp', 'NEG_median_bp', 'real_gt_NEG', 'real_lt_NEG', 'P_wilcoxon']))
for o in OUT: print(o)
