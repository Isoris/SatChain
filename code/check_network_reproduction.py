"""check_network_reproduction.py (2026-11-23): genome-scope network edges of multiscale_fig.py vs architecture_v49/assoc_edges_<level>.tsv
(scope 'all'): observed counts, z (order / strand) and calls. Writes RESULTS/NETWORK_REPRODUCTION_2026-11-23.tsv. usage: python -I check_network_reproduction.py"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from mst_common import *
out = []
for G in ('Gar', 'Mac'):
    for lev in ('coarse', 'fine'):
        ref = {r['edge']: r for r in read_tsv(f'{ARCH}/assoc_edges_{lev}.tsv') if r['genome'] == G and r['scope'] == 'all'}
        new = {r['edge']: r for r in read_tsv(f'{FIG}/multiscale/{G}_genome_all/{G}_genome_all_network_{lev}_edges.tsv')}
        same_e = set(ref) == set(new); obs = sum(ref[e]['observed'] == new[e]['observed'] for e in ref if e in new)
        z = sum(ref[e]['z_order'] == new[e]['z_order'] and ref[e]['z_strand'] == new[e]['z_strand'] for e in ref if e in new)
        call = sum(ref[e]['over_represented'] == new[e]['over_represented'] for e in ref if e in new)
        out.append(dict(species=G, level=lev, edges_ref=len(ref), edges_new=len(new), same_edge_set=same_e, observed_identical=obs, z_identical=z, calls_identical=call))
        print(out[-1])
write_tsv(f'{RES}/NETWORK_REPRODUCTION_2026-11-23.tsv', out, comments=[f'{STAMP}; genome scope of multiscale_fig.py vs assoc_edges_*.tsv (feature_association_graph.py --perm 300 --min-count 5, seed 1)'])
