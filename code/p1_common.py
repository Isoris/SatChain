"""p1_common.py (2026-11-17, pattern 1 'hidden multiples'): project paths and loaders of the p1_* scripts. The functions themselves
live in code/satutils_contrib/p1_utils.py (reusable, no project paths) and are re-exported here. Read-only on the run.
Terms: UNIT = a step-03 class consensus (what the pipeline calls the monomer); SUB-UNIT = one of the n pieces of a unit that is
n x a shorter period p; SLOT = position of a sub-unit in the unit (1..n)."""
import os, sys, csv
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'satutils_contrib'))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from p1_utils import *                      # noqa: F401,F403
from p1_utils import shuffle_mono as shuffle1, shuffle_dinuc as shuffle2, internal_tract as tract
csv.field_size_limit(1 << 30)
V = (os.environ.get('SATCHAIN_ROOT') or os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = f'{V}/patterns_2026-11-17/P1_hidden_multiples'
DEF = f'{V}/denovo_final_2026-11-17'
def load_classes(G):
    """supported classes of one genome: list of dicts (classes_families.tsv row + sequence, key = array|class)"""
    seq = {(r['array_id'], r['monomer_class']): r['sequence'] for r in csv.DictReader(open(f'{DEF}/{G}/support.tsv'), delimiter='\t')}
    out = []
    for r in csv.DictReader(open(f'{DEF}/{G}/classes_families.tsv'), delimiter='\t'):
        if r['family'] == 'unsupported': continue
        r['sequence'] = seq[(r['array_id'], r['monomer_class'])]; r['good_bp'] = int(r['good_bp']); r['key'] = r['array_id'] + '|' + r['monomer_class']; out.append(r)
    return out
