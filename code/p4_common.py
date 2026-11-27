"""p4_common.py (2026-11-17, pattern 4 'unit-length variants'): project side of the p4_ scripts (paths, reading the definitions).
All reusable functions (insertion-keeping alignment, left-normalised gaps, indel events and their types, length classes, detector
rows) live in code/satutils_contrib/p4_utils.py and are re-exported here."""
import sys, os, csv, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from satutils_contrib.p4_utils import *
from satutils_contrib import p4_utils as U
from satutils.seq import rc, B
csv.field_size_limit(1 << 30)
V = (os.environ.get('SATCHAIN_ROOT') or os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(V, 'patterns_2026-11-17', 'P4_length_variants')
MINCAR, MINSHARE = U.MINCAR, U.MINSHARE
etype = U.event_type; ename = U.event_name
TAB = chr(9); NL = chr(10)
def load_defs(D):
    """families.tsv rows, class consensus sequences, sampled copies per family, copy -> variant letter (a, b, a|b, minor)"""
    fams = {r['family']: r for r in csv.DictReader(open(f'{D}/families.tsv'), delimiter=TAB)}
    seqs = {r['array_id'] + '|' + r['monomer_class']: r['sequence'] for r in csv.DictReader(open(f'{D}/support.tsv'), delimiter=TAB)}
    cop = collections.defaultdict(list)
    for r in csv.DictReader(open(f'{D}/sampled_copies.tsv'), delimiter=TAB): cop[r['family']].append(r)
    var = {}
    if os.path.exists(f'{D}/copy_variants.tsv'):
        for r in csv.DictReader(open(f'{D}/copy_variants.tsv'), delimiter=TAB): var[(r['chrom'], r['start0'])] = r['variant'].split('.')[-1]
    return fams, seqs, cop, var
def rd(p):
    """a tab-separated table as a list of dicts (empty when missing)"""
    return list(csv.DictReader(open(p), delimiter=TAB)) if os.path.exists(p) else []
def wr(p, rows, cols=None):
    cols = cols or (list(rows[0]) if rows else [])
    with open(p, 'w', newline=NL) as fh:
        fh.write(TAB.join(cols) + NL)
        for r in rows: fh.write(TAB.join(str(r.get(c, '')) for c in cols) + NL)
