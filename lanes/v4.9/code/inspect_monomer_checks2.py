"""inspect_monomer_checks2.py (plot inspection 2026-11-17, read-only on inputs).
J  families whose unit is a multiple of a shorter period: are the sub-units copies of a known (large) family?
K  dissection of start/end clusters of linked positions: subfamily / variant consensus against the family representative
L  phase test (GarSat273 and similar), GC-rich 36/37-bp group, Gar vs Mac main families, MacSat06 intermediate, MacSat168 rows."""
import csv, os, collections, sys
import numpy as np, edlib
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from inspect_monomer_checks import project, V, O
comp = str.maketrans('ACGT', 'TGCA'); rc = lambda s: s.translate(comp)[::-1]
def circ_id(a, b):
    best = (0, '+')
    for st, q in (('+', b), ('-', rc(b))):
        d = edlib.align(a, q + q, mode='HW', task='distance')['editDistance']
        d2 = edlib.align(q, a + a, mode='HW', task='distance')['editDistance']
        i = 1 - min(d, d2) / max(len(a), len(q))
        if i > best[0]: best = (i, st)
    return best
out = open(O + '/JKL_report.txt', 'w', newline='\n')
def say(*a):
    s = ' '.join(str(x) for x in a); print(s); out.write(s + '\n')
T = {}
for G in ('Gar', 'Mac'):
    D = f'{V}/denovo_final_2026-11-17/{G}'
    fams = {r['family']: r for r in csv.DictReader(open(f'{D}/families.tsv'), delimiter='\t')}
    seqs = {r['array_id'] + '|' + r['monomer_class']: r['sequence'] for r in csv.DictReader(open(f'{D}/support.tsv'), delimiter='\t')}
    subs = list(csv.DictReader(open(f'{D}/subfamilies.tsv'), delimiter='\t'))
    cls = list(csv.DictReader(open(f'{D}/classes_families.tsv'), delimiter='\t'))
    cop = collections.defaultdict(list)
    for r in csv.DictReader(open(f'{D}/sampled_copies.tsv'), delimiter='\t'): cop[r['family']].append(r)
    var = {}
    for r in csv.DictReader(open(f'{D}/copy_variants.tsv'), delimiter='\t'): var[(r['chrom'], r['start0'])] = r['variant']
    T[G] = dict(fams=fams, seqs=seqs, subs=subs, cop=cop, var=var, cls=cls)
    rep = lambda f: seqs[fams[f]['representative']]
    big = [f for f, F in fams.items() if F['sequence_type'] == 'complex' and int(F['confident_bp']) >= 100000 and F['representative'] in seqs]
    arr_of = collections.defaultdict(set)
    for r in cls: arr_of[r['family']].add(r['array_id'])
    # ---- J
    say(f'\n=== J {G}: multiple-period families (>= 20 kb or gallery) and their sub-units against the large families (>= 100 kb)')
    with open(f'{O}/J_multiple_period_families_{G}.tsv', 'w', newline='\n') as fh:
        fh.write('family\tunit_bp\tconfident_bp\tn_arrays\tdivision\tsubunit_bp\tself_identity_at_shift\tbest_large_family\tbest_subunit_identity\tmean_subunit_identity\tlarge_family_unit_bp\tshares_array_with_it\n')
        for r in csv.DictReader(open(f'{O}/C_subperiod_scan_{G}.tsv'), delimiter='\t'):
            if float(r['identity_at_shift']) < 0.80: continue
            f = r['family']; s = rep(f); k = int(r['best_division']); L = len(s)
            parts = [s[round(i * L / k):round((i + 1) * L / k)] for i in range(k)]
            best = None
            for g in big:
                if g == f: continue
                t = rep(g)
                if not 0.7 <= len(t) / len(parts[0]) <= 1.43: continue
                ids = [circ_id(t, p)[0] for p in parts]
                if best is None or max(ids) > best[1]: best = (g, max(ids), float(np.mean(ids)), len(t))
            if best is None: best = ('none in length range', 0, 0, 0)
            sh = int(bool(arr_of[f] & arr_of.get(best[0], set())))
            fh.write(f"{f}\t{L}\t{r['confident_bp']}\t{len(arr_of[f])}\t{k}\t{r['subunit_bp']}\t{r['identity_at_shift']}\t{best[0]}\t{best[1]:.3f}\t{best[2]:.3f}\t{best[3]}\t{sh}\n")
            if int(r['confident_bp']) >= 20000 or best[1] >= 0.75:
                say(f"  {f}\t{L} bp = {k} x {r['subunit_bp']}\tself {r['identity_at_shift']}\t{int(r['confident_bp'])/1e3:.0f} kb\tbest {best[0]} ({best[3]} bp) {best[1]:.2f} max / {best[2]:.2f} mean\tsame array {sh}")
    # ---- K
    say(f'\n=== K {G}: subfamily / variant consensus vs family representative (mismatch positions; gaps; where)')
    flag = dict(Gar=['GarSat154', 'GarSat10012', 'GarSat62', 'GarSat277', 'GarSat20001', 'GarSat29', 'GarSat15', 'GarSat10004', 'GarSat37', 'GarSat10032'],
                Mac=['MacSat10005', 'MacSat169', 'MacSat170', 'MacSat161', 'MacSat1272', 'MacSat108', 'MacSat167', 'MacSat20002', 'MacSat1261'])[G]
    for f in flag:
        rows = cop[f]; ref = rep(f); L = len(ref)
        lab = []
        for r in rows:
            v = var.get((r['chrom'], r['start0']))
            lab.append(r['class_subfamily'] + ('.' + v.split('.')[-1] if v else ''))
        lens = collections.defaultdict(list)
        for r, l_ in zip(rows, lab): lens[l_].append(len(r['sequence']))
        M = np.array([project(ref, r['sequence']) for r in rows]); lab = np.array(lab)
        say(f'  {f} unit {L}: groups ' + '; '.join(f'{g} n{len(v)} len {int(np.median(v))}' for g, v in sorted(lens.items()) if len(v) >= 5))
        cons = {}
        for g in sorted(set(lab)):
            X = M[lab == g]
            if len(X) < 5: continue
            cons[g] = np.array([np.bincount(X[:, c], minlength=5).argmax() for c in range(L)])
        gs = sorted(cons, key=lambda g: -(lab == g).sum()); base = gs[0]
        for g in gs[1:5]:
            d = np.where(cons[g] != cons[base])[0] + 1; gp = np.where((cons[g] == 4) != (cons[base] == 4))[0] + 1
            if len(d) == 0: continue
            q10 = np.bincount(np.minimum((d - 1) * 10 // L, 9), minlength=10)
            # consensus strings of the two groups over the region spanned by the differences: realign freely
            a = ''.join('ACGT'[x] for x in cons[base] if x < 4); b = ''.join('ACGT'[x] for x in cons[g] if x < 4)
            lo, hi = max(0, d.min() - 6), min(L, d.max() + 5)
            sa = ''.join('ACGT'[x] for x in cons[base][lo:hi] if x < 4); sb = ''.join('ACGT'[x] for x in cons[g][lo:hi] if x < 4)
            ed = edlib.align(sa, sb, mode='NW', task='distance')['editDistance'] if sa and sb else -1
            # best shift of sb against sa (ungapped): does a shifted frame explain the mismatches?
            bs = (None, -1)
            for sft in range(-12, 13):
                x, y = (sa[sft:], sb) if sft >= 0 else (sa, sb[-sft:])
                n = min(len(x), len(y))
                if n < 10: continue
                m = sum(1 for i in range(n) if x[i] == y[i]) / n
                if m > bs[1]: bs = (sft, m)
            say(f'    {g} vs {base}: {len(d)} consensus differences ({len(gp)} gap), positions {d.min()}-{d.max()}, per tenth of unit {list(q10)}; region {lo + 1}-{hi} ({hi - lo} bp): '
                f'edit distance {ed} ({100 * ed / max(1, hi - lo):.0f} %), ungapped identity at shift 0: {sum(1 for i in range(min(len(sa), len(sb))) if sa[i] == sb[i]) / max(1, min(len(sa), len(sb))):.2f}, best shift {bs[0]}: {bs[1]:.2f}')
G = 'Gar'; t = T[G]; rep = lambda f: t['seqs'][t['fams'][f]['representative']]
say('\n=== L1 phase test: subfamily representatives as rotations of each other (half-unit families)')
for G, f in (('Gar', 'GarSat273'), ('Gar', 'GarSat36'), ('Gar', 'GarSat10056'), ('Gar', 'GarSat10038'), ('Mac', 'MacSat1261'), ('Mac', 'MacSat76')):
    t = T[G]; sb = [r for r in t['subs'] if r['family'] == f]
    if len(sb) < 2: say(f'  {f}: one subfamily'); continue
    a = t['seqs'][sb[0]['representative']]
    for r in sb[1:]:
        b = t['seqs'][r['representative']]; res = []
        best = None
        for q in (b, rc(b)):
            al = edlib.align(a, q + q, mode='HW', task='locations'); k = al['locations'][0][0] % len(q)
            if best is None or al['editDistance'] < best[0]: best = (al['editDistance'], k)
        # identity without rotation freedom beyond +-3 bp, and with rotation by half a unit
        def idat(sh):
            m = 0
            for q in (b, rc(b)):
                for d in range(-3, 4):
                    s_ = (sh + d) % len(q); x = q[s_:] + q[:s_]
                    m = max(m, 1 - edlib.align(a, x, mode='NW', task='distance')['editDistance'] / max(len(a), len(x)))
            return m
        say(f"  {f} {sb[0]['subfamily']} ({len(a)} bp) vs {r['subfamily']} ({len(b)} bp): best free rotation {best[1]} bp, edit {best[0]}; identity in same phase {idat(best[1]):.3f}, shifted by half a unit {idat(best[1] + len(b) // 2):.3f}")
        say(f'     {a}\n     {b}')
say('\n=== L2 GC-rich 36/37-bp group and other same-length groups (Gar): circular identity of representatives (halves for 72 / 74 bp units)')
t = T['Gar']; rep = lambda f: t['seqs'][t['fams'][f]['representative']]
grp = {'GarSat233': rep('GarSat233'), 'GarSat10033': rep('GarSat10033'), 'GarSat10039': rep('GarSat10039'), 'GarSat36 half': rep('GarSat36')[:36], 'GarSat48 half': rep('GarSat48')[:37], 'GarSat10131': rep('GarSat10131'), 'GarSat811 half': rep('GarSat811')[:36]}
ks = list(grp)
say('   ' + '\t'.join(ks))
for a in ks: say('   ' + a + '\t' + '\t'.join(f'{circ_id(grp[a], grp[b])[0]:.2f}' for b in ks))
for a in ks: say(f'   {a}: {grp[a]}')
say('\n=== L3 Gar vs Mac large families: circular identity of representatives (>= 0.60 listed)')
tm = T['Mac']
bg = [f for f, F in T['Gar']['fams'].items() if F['sequence_type'] == 'complex' and int(F['confident_bp']) >= 50000 and F['representative'] in T['Gar']['seqs']]
bm = [f for f, F in tm['fams'].items() if F['sequence_type'] == 'complex' and int(F['confident_bp']) >= 50000 and F['representative'] in tm['seqs']]
for a in bg:
    sa = T['Gar']['seqs'][T['Gar']['fams'][a]['representative']]
    for b in bm:
        sb_ = tm['seqs'][tm['fams'][b]['representative']]
        if not 0.7 <= len(sa) / len(sb_) <= 1.43: continue
        i, st = circ_id(sa, sb_)
        if i >= 0.60: say(f'   {a} ({len(sa)} bp) vs {b} ({len(sb_)} bp): {i:.3f} strand {st}')
for G, f in (('Gar', 'GarSat03'), ('Mac', 'MacSat03'), ('Gar', 'GarSat04'), ('Mac', 'MacSat06')):
    t = T[G]
    for r in t['subs']:
        if r['family'] != f: continue
        s = t['seqs'][r['representative']]
        o = [(g2, f2) for g2, f2 in (('Gar', 'GarSat03'), ('Mac', 'MacSat03'), ('Gar', 'GarSat04'), ('Mac', 'MacSat06'), ('Gar', 'GarSat49'))]
        say(f"   {r['subfamily']}: " + '  '.join(f"{f2} {circ_id(T[g2]['seqs'][T[g2]['fams'][f2]['representative']], s)[0]:.2f}" for g2, f2 in o))
say('\n=== L4 MacSat06: variant consensus at the 9 linked positions')
t = T['Mac']; f = 'MacSat06'; ref = t['seqs'][t['fams'][f]['representative']]; rows = t['cop'][f]
M = np.array([project(ref, r['sequence']) for r in rows])
lab = np.array([(t['var'].get((r['chrom'], r['start0'])) or (f + '.' + r['class_subfamily'] + '.' + r['letter'] + '.-')) for r in rows])
P = [10, 22, 82, 103, 104, 165, 195, 203, 204]
for g, n in collections.Counter(lab).most_common(8):
    X = M[lab == g]; say(f'   {g}\tn {n}\t' + ' '.join('ACGT-'[np.bincount(X[:, p - 1], minlength=5).argmax()] for p in P))
say('\n=== L5 MacSat168 copies in genome order: differences from the family consensus along the array')
R = list(csv.DictReader(open(f'{V}/exploratory_context_2026-11-17/array_view/MacSat168_copies_in_order.tsv'), delimiter='\t'))
d = np.array([float(r['differences_from_family_consensus']) for r in R]); n = len(d)
say(f'   copies {n}; median differences {np.median(d):.0f}; first 5 {d[:5].tolist()}; last 12 {d[-12:].tolist()}')
say(f'   mean differences: first 10 copies {d[:10].mean():.1f}, middle {d[10:-12].mean():.1f}, last 12 {d[-12:].mean():.1f}')
hi = np.where(d >= np.percentile(d, 90))[0] + 1; say(f'   copies in the top tenth of differences (order): {hi.tolist()}')
st = collections.Counter(r['strand'] for r in R); say(f'   strands {dict(st)}')
out.close()
