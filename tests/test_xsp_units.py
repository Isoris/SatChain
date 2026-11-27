"""unit tests of the new v5.0 modules (no pipeline data needed): python -B -P -X utf8 tests/test_xsp_units.py"""
import os, random, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'code'))
import xsp_library as x, sizerule

rng = random.Random(1)
def brute(s):
    r = x.rc(s); return min(t[i:] + t[:i] for t in (s, r) for i in range(len(s)))
for n in (1, 2, 3, 7, 30, 214):
    for _ in range(200):
        s = ''.join(rng.choice('ACGT') for _ in range(n)); assert x.canon(s) == brute(s), (s, x.canon(s), brute(s))
for s in ('AAAA', 'ACACAC', 'ACGACG', 'TTTTA'): assert x.canon(s) == brute(s)
# rotation and strand must not matter
s = ''.join(rng.choice('ACGT') for _ in range(200)); r = x.rc(s[77:] + s[:77]); assert x.canon(s) == x.canon(r)
S = dict(x.DEF)
u = dict(genome='A', local_id='a', length_bp=200, sequence=x.canon(s)); v = dict(genome='B', local_id='b', length_bp=200, sequence=x.canon(r))
e = x.pair(u, v, S); assert e and e['edge_type'] == 'near_identical' and e['identity'] == 100.0, e
m = list(s)
for i in rng.sample(range(200), 20): m[i] = rng.choice('ACGT'.replace(m[i], ''))
v2 = dict(genome='B', local_id='b', length_bp=200, sequence=x.canon(''.join(m))); e = x.pair(u, v2, S); assert e and e['edge_type'] == 'related_variant', e
tri = s + ''.join(m) + s; v3 = dict(genome='B', local_id='b3', length_bp=600, sequence=x.canon(tri)); e = x.pair(u, v3, S)
assert e and e['length_multiple'] == 3 and e['edge_type'] in ('near_identical', 'related_variant'), e
w = dict(genome='B', local_id='w', length_bp=200, sequence=x.canon(''.join(rng.choice('ACGT') for _ in range(200)))); assert x.pair(u, w, S) is None
# 2026-11-27: the collinear reading adds keys and never changes the standard ones
e0 = x.pair(u, v2, S, added=False); e1 = x.pair(u, v2, S)
assert {k: e1[k] for k in e0} == e0 and set(e0) == {'edge_type', 'identity', 'reciprocal_coverage', 'coverage_of_shorter', 'strand', 'rotation_bp', 'length_multiple', 'shorter'}, (e0, e1)
assert e1['edge_type_collinear'] == 'related_variant' and e1['collinear_rule_pass'] == 'yes' and e1['gap_events'] <= 2 and e1['kendall_tau'] == 1.0, e1
assert x._inversions([3, 1, 2]) == 2 and x._inversions([1, 2, 3]) == 0
assert sizerule.unit_class(6, 'legacy_v49') == 'micro' and sizerule.unit_class(7, 'legacy_v49') == 'mini' and sizerule.unit_class(9, 'design') == 'micro'
assert sizerule.unit_class(99.5, 'design') == 'mini' and sizerule.unit_class(100, 'design') == 'satellite'
assert sizerule.primitive('ACACAC') == 'AC' and sizerule.canonical('GT') == 'AC' and sizerule.primitive('ACGT') == 'ACGT'
assert sizerule.tandem_floor(4, 900, 'legacy_v49')[0] and not sizerule.tandem_floor(4, 900, 'design')[0]
print('test_xsp_units: all passed')
