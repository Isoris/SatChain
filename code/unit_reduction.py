"""unit_reduction.py (SatChain v4.9, 2026-11-19): read the hidden-multiple tables of step 03 (--split-multiples; v49_fixes.py) for the
downstream steps, so that a reduced array is measured with the length of the SUB-UNIT class that actually tiles its copies (C01s1 ...)
and not with the 02 period (the parent unit), and so that the higher-order unit stays visible (author's naming 2026-11-18: the family
is named by the shorter monomer; a higher-order unit is written as an n-mer of it).

Nothing happens without the tables: load() returns an EMPTY Reductions when no 03_unit_reduction.tsv (or no row with decision
'applied') exists in the given step-03 folders, and every caller then keeps its v4.8 code path (v4.8 tables: byte-identical outputs).

Reductions (dict-like, empty when nothing is reduced):
  .of[(array, class)]  = row of the reduction that made this sub-unit class (when several parents give the same sub-unit class, e.g.
                         a higher-order unit C01 -> C01s1..s3 and a plain multiple C02 -> '0>C01s1', the parent with most copies wins):
                         dict(parent_class, parent_unit_bp, n_subunits, hor_order, unit_label)
  .clen[(array, class)] = consensus length (bp) of the classes of the reduced arrays (03_array_consensus.tsv)
  .arrays               = reduced arrays
  .array_period(a)      = consensus length of the sub-unit class with most copies in array a (None if a is not reduced)
  .unit(a, cls, dflt)   = consensus length of cls when cls is a sub-unit class of array a, else dflt
  .columns(a, cls, u02) = the catalogue columns COLS of one run (u02 = the 02 period that v4.8 wrote as unit_bp)"""
import csv, os
csv.field_size_limit(1 << 30)
COLS = ['unit_bp_02', 'hor_n', 'hor_slots', 'hor_label', 'parent_class', 'parent_unit_bp']


class Reductions:
    def __init__(self):
        self.of = {}; self.clen = {}; self.ncop = {}; self.arrays = set()
    def __bool__(self): return bool(self.of)
    def __len__(self): return len(self.of)
    def array_period(self, a):
        if a not in self.arrays: return None
        sub = [(self.ncop.get(k, 0), self.clen[k]) for k in self.of if k[0] == a and k in self.clen]
        return max(sub)[1] if sub else None
    def unit(self, a, cls, dflt):
        k = (a, cls)
        return self.clen[k] if k in self.of and k in self.clen else dflt
    def columns(self, a, cls, u02):
        r = self.of.get((a, cls))
        if r is None: return dict(unit_bp_02=int(u02), hor_n=1, hor_slots=1, hor_label='none', parent_class='', parent_unit_bp='')
        return dict(unit_bp_02=int(u02), hor_n=r['n_subunits'], hor_slots=r['hor_order'], hor_label=r['unit_label'], parent_class=r['parent_class'], parent_unit_bp=r['parent_unit_bp'])


def _int(x, d=0):
    try: return int(float(x))
    except (TypeError, ValueError): return d


def load(dirs):
    """dirs: step-03 folders (those holding 03_monomer_copies.tsv). Empty Reductions when none holds an applied reduction."""
    R = Reductions(); best = {}
    for d in dirs:
        p = os.path.join(d, '03_unit_reduction.tsv') if d else ''
        if not p or not os.path.exists(p): continue
        for r in csv.DictReader(open(p, newline=''), delimiter='\t'):
            if r.get('decision') != 'applied': continue
            info = dict(parent_class=r['parent_class'], parent_unit_bp=_int(r['parent_unit_bp']), n_subunits=_int(r['n_subunits'], 1),
                        hor_order=_int(r['hor_order'], 1), unit_label=r['unit_label'])
            for t in r['subunit_classes'].split(','):
                t = t.split('>')[-1].strip()
                if not t: continue
                k = (r['array_id'], t); pc = _int(r['parent_copies'])
                if k not in best or pc > best[k]: best[k] = pc; R.of[k] = info
            R.arrays.add(r['array_id'])
    if not R.of: return R
    for d in dirs:
        p = os.path.join(d, '03_array_consensus.tsv') if d else ''
        if not p or not os.path.exists(p): continue
        for r in csv.DictReader(open(p, newline=''), delimiter='\t'):
            if r['array_id'] in R.arrays:
                k = (r['array_id'], r['monomer_class']); R.clen[k] = _int(r['consensus_length_bp']) or len(r['consensus_sequence']); R.ncop[k] = _int(r.get('n_copies_in_class'))
    return R
