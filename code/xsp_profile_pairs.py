#!/usr/bin/env python3
"""xsp_profile_pairs.py (SatChain v5.0; NEW 2026-12-02, lane L23): the profile comparisons of the pairs LINKED BY THE CROSS-SPECIES LIBRARY,
in a folder of the cross-species layer. Same code, same columns as stage sat_profiles_pairs (sat_profiles.cmd_pairs), with the edges of the
library; the core tables in <run>/sat_profiles are read and never written. The table holds the pairs of the core (named pairs, siblings,
pairs inside a genome, recomputed) plus the pairs whose column link names an edge (xsp:<edge type>). sat_profiles.py is not edited: it
belongs to finished stages. A pair of this table is a comparison of two profiles; it gives no id and is not evidence of one.
usage: xsp_profile_pairs.py --profiles <run>/sat_profiles --out <run>/xsp/profiles --genomes G H --defs-dirs D_G D_H --edges <lib>/edges.tsv"""
import argparse, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sat_profiles as SP


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0]); ap.add_argument('--profiles', required=True); ap.add_argument('--out', required=True)
    ap.add_argument('--genomes', nargs='+', required=True); ap.add_argument('--defs-dirs', nargs='+', required=True); ap.add_argument('--edges', required=True); a = ap.parse_args(argv)
    if not os.path.isfile(a.edges): print(f'!! xsp_profile_pairs: {a.edges} is absent. Nothing was written.', file=sys.stderr); sys.exit(2)
    os.makedirs(a.out, exist_ok=True); write = SP.atomic_tsv
    SP.atomic_tsv = lambda p, cols, rows, gz=False: write(os.path.join(a.out, os.path.basename(p)), cols, rows, gz=gz)
    try: SP.cmd_pairs(argparse.Namespace(dest=a.profiles, genomes=a.genomes, defs_dirs=a.defs_dirs, edges=a.edges, extra=[]))
    finally: SP.atomic_tsv = write


if __name__ == '__main__':
    main()
