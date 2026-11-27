"""tests of satutils on made-up sequences with a known answer. usage: python -E -P code/satutils/test_satutils.py"""
import sys, os, random
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from satutils import seq, positions, versions, trees, paint
rng = random.Random(1); ok = 0
def check(name, cond):
    global ok
    if not cond: raise AssertionError(name)
    ok += 1; print('ok  ', name)
def rand(n): return ''.join(rng.choice('ACGT') for _ in range(n))
def mut(s, pos, base=None):
    s = list(s)
    for p in pos: s[p] = base or {'A': 'C', 'C': 'G', 'G': 'T', 'T': 'A'}[s[p]]
    return ''.join(s)
ref = rand(200)
# seq
check('rc twice', seq.rc(seq.rc(ref)) == ref)
check('circular identity of a rotated unit is 100', seq.circular_identity(ref, ref[70:] + ref[:70]) == 100.0)
check('circular identity on the other strand is 100', seq.circular_identity(ref, seq.rc(ref[30:] + ref[:30])) == 100.0)
check('ten substitutions give 95 %', abs(seq.circular_identity(ref, mut(ref, range(5, 105, 10))) - 95.0) < 1e-9)
check('length ratio below the band is not compared', seq.circular_identity(ref, ref[:100]) == -1.0)
row = seq.project(ref, seq.rc(mut(ref, [50])[120:] + mut(ref, [50])[:120]))
check('project: rotated, reversed copy with one change differs at that position only', list(np.where(row != np.array([seq.B[c] for c in ref]))[0]) == [50])
row = seq.project(ref, ref[:80] + ref[81:])
check('project: a deleted base is a position without a base', row[80] == 4 or (row == 4).sum() == 1)
u1, u2 = mut(ref, [10]), mut(ref, [150]); copy = u1[60:] + u2[:60]                     # a copy cut 60 bases into the unit; next unit follows
r, unit, st, anch = seq.project_anchored(ref, copy, nxt=u2[60:] + u1[:60])
check('project_anchored: the unit is cut by the reference from the copy and its neighbour', anch == 1 and st == 140 and unit == u2)
check('project_anchored: without a neighbour it falls back', seq.project_anchored(ref, copy)[3] == 0)
check('rotate_onto', seq.rotate_onto(ref, seq.rc(ref[33:] + ref[:33])) == ref)
sub = rand(60); tri = sub + mut(sub, [5, 20, 40]) + mut(sub, [7, 30])
check('self_period finds three sub-units', seq.self_period(tri)[0] == 3 and seq.self_period(ref)[0] == 1)
# positions
A = mut(ref, [20, 90, 160]); copies = [ref] * 60 + [A] * 40; copies[3] = mut(copies[3], [120]); M = np.array([seq.project(ref, c) for c in copies])
var, link = positions.linked_positions(M)
check('variable and linked positions', var == [20, 90, 160] and link == [20, 90, 160])
check('permuted columns have no linked positions', positions.permuted_null(M, lambda X: len(positions.linked_positions(X)[1])) == 0)
cnt, read, mark = positions.single_copy_changes(M)
check('single-copy change found at its position', cnt[120] == 1 and cnt.sum() == 1 and mark[3, 120])
check('consensus is the majority version', positions.differences_from(M, positions.consensus(M)).tolist()[:2] == [0, 0] and positions.differences_from(M, positions.consensus(M))[60] == 3)
# versions
Bv = mut(ref, [40, 41]); Cv = mut(ref, [100, 130]); arr = ([ref, Bv, Cv] * 30) + [ref] * 10; Ma = np.array([seq.project(ref, c) for c in arr])
lab, V, pos = versions.call_versions(Ma); s = versions.to_string(lab)
check('three versions called', len(V) == 3 and len(set(s)) == 3)
prof, chance, best, sh95 = versions.lag_profile(s)
check('the order repeats every 3 copies', best % 3 == 0 and prof[3] > sh95 and prof[1] < chance)
mot, cov = versions.tandem_motifs(s)
check('tandem motif of three versions found', mot and mot[0][1] == 3 and mot[0][2] >= 29 and cov > 0.8)
check('canonical rotation', versions.canonical_rotation('CAB') == 'ABC')
check('block repeats of 3 copies', versions.block_repeats(Ma).get(3, 0) > 20)
# trees
anc = rand(150); x = mut(anc, [10, 20]); y1 = mut(x, [30]); y2 = mut(x, [40, 50]); z = mut(anc, [60, 70, 80]); og = mut(anc, [100])
T = np.array([[seq.B[c] for c in q] for q in (y1, y2, z, og)]); ch, root = trees.neighbour_joining(trees.p_distance(T)); ch, root = trees.reroot(ch, root, 3)
subs, depth = trees.fitch(T, ch, root, outgroup=3)
check('tree: y1 and y2 are sisters', any(set(k) == {0, 1} for k in ch.values()))
# the root takes the outgroup's bases, so the outgroup's own change (position 100) is counted on the stem of the ingroup: +1 for every tip
check('tree: substitutions from the root (the stem carries the outgroup difference)', depth[0] == 4 and depth[1] == 5 and depth[2] == 4)
check('tree: direction of a change', (30, seq.B[anc[30]], seq.B[y1[30]]) in subs[0])
check('newick', trees.newick(ch, root, ['y1', 'y2', 'z', 'out']).endswith(';'))
# paint
S1 = ref; S2 = mut(ref, [15, 35, 55, 75, 95, 115, 135, 155, 175]); src = np.array([[seq.B[c] for c in q] for q in (S1, S2)]); info = paint.informative_positions(src)
mosaic = S1[:100] + S2[100:]; st = paint.paint_copy(seq.project(ref, mosaic), src, info)
check('paint: nine informative positions', len(info) == 9)
check('paint: left part source 1, right part source 2, one switch', st.tolist() == [0] * 5 + [1] * 4)
check('paint: a pure copy with one error is not split', paint.paint_copy(seq.project(ref, mut(S1, [35])), src, info).tolist() == [0] * 9)
check('paint: fragments', paint.fragments(st, info, ['one', 'two']) == [('one', 16, 96), ('two', 116, 176)])
print(f'\n{ok} checks passed')
