"""p3_06_structure.py (2026-11-17, pattern 3): from parts to MODULES, presence / absence, and the insertion / deletion events between
spacers with their site test (bases duplicated or missing at the site).
Input: part_occurrences.tsv, parts.tsv, locus_forms.tsv, spacer_consensus.fa (p3_02, p3_03).
Solid forms = length forms of a locus with >= 3 units (their consensus is a majority vote).
MODULES: two parts are tied when, among the solid forms that carry either of them, >= 80 % carry both as direct neighbours (<= 150 bp
  apart, same relative orientation) and at least 3 forms do; tied parts form a module (M001, ...; single parts stay single-part
  modules). A module is present in a form when >= 50 % of its bp are found. Label of a module = where its parts fall in the
  earlier references (RTE body 3,110 bp; EDTA entry TE_00003409 8,164 bp; 6-kb insert) + satellite-like / low-complexity flags.
  Frequency class per genome over the loci (main forms): core >= 90 %, common 50-90 %, variable 10-50 %, rare < 10 %.
EVENTS: for two forms f, g of one genome: two parts A, B (single-copy in both) that are direct neighbours in g (<= 150 bp) and lie
  in the same order and orientation in f with 200-15,000 bp between them = a segment present in f (filled) and absent in g (empty).
  Events are grouped by (A, B, the parts in between); up to 4 filled / empty pairs per group go through the site test
  (satutils_contrib.p3_utils.insertion_site_overlap): overlap > 0 = bases of the empty site on both sides of the segment
  (target-site duplication candidate), < 0 = bases missing at the filled site.
  scope = 'between_loci' or 'within_locus' (two length forms of one locus = the youngest changes).
Outputs: modules.tsv, module_presence.tsv, module_strings.tsv, events.tsv (one row per event group), event_sites.tsv (one row per
tested pair).   usage: p3_06_structure.py"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'satutils_contrib'))
from p3_common import *
import p3_utils as U
cons = read_fa(f'{OUT}/spacer_consensus.fa'); LF = {f"{r['locus']}|{r['form']}": r for r in rd(f'{OUT}/locus_forms.tsv')}
PI = {r['part']: r for r in rd(f'{OUT}/parts.tsv')}; OCC = rd(f'{OUT}/part_occurrences.tsv')
occ = collections.defaultdict(list)
for o in OCC: o['q_start'] = int(o['q_start']); o['q_end'] = int(o['q_end']); occ[o['locus_form']].append(o)
for n in occ: occ[n].sort(key=lambda o: o['q_start'])
solid = [n for n in cons if n in LF and int(LF[n]['n_units']) >= 3 and LF[n]['status'] == 'ok']
main = [n for n in solid if LF[n]['main_form'] == '1']
print('forms', len(cons), 'solid', len(solid), 'main solid', len(main), flush=True)
# ---- modules
carry = collections.defaultdict(set); nb = collections.Counter()
for n in solid:
    L = occ[n]
    for o in L: carry[o['part']].add(n)
    for a, b in zip(L, L[1:]):
        if b['q_start'] - a['q_end'] <= 150 and a['part'] != b['part']:
            key = (a['part'], b['part'], '=') if a['strand'] == '+' and b['strand'] == '+' else ((b['part'], a['part'], '=') if a['strand'] == '-' and b['strand'] == '-' else None)
            if key: nb[(key, n)] = 1
pairc = collections.Counter(k for (k, n) in nb)
par = {p: p for p in PI}
def find(x):
    while par[x] != x: par[x] = par[par[x]]; x = par[x]
    return x
for (a, b, _), c in pairc.items():
    either = len(carry[a] | carry[b])
    if c >= 3 and c >= 0.8 * either: par[find(a)] = find(b)
groups = collections.defaultdict(list)
for p in PI: groups[find(p)].append(p)
mods = {}; pm = {}
for i, (root, ps) in enumerate(sorted(groups.items(), key=lambda kv: min(kv[1]))):
    mid = f'M{i + 1:03d}'; mods[mid] = sorted(ps)
    for p in ps: pm[p] = mid
def rng_label(ps, col):
    xs = []
    for p in ps:
        v = PI[p][col]
        if v: a, b = v.split(':')[0][:-1].split('-'); xs.append((int(a), int(b), v.split(':')[0][-1], float(v.split(':')[1])))
    if not xs: return ''
    return f"{min(x[0] for x in xs)}-{max(x[1] for x in xs)}{collections.Counter(x[2] for x in xs).most_common(1)[0][0]} ({sum(x[1] - x[0] for x in xs)} bp, id {np.mean([x[3] for x in xs]):.2f})"
loci_main = {G: [n for n in main if LF[n]['genome'] == G] for G in GEN}
def present(n, mid):
    have = {o['part'] for o in occ[n]}; tot = sum(int(PI[p]['bp']) for p in mods[mid]); got = sum(int(PI[p]['bp']) for p in mods[mid] if p in have)
    return got / tot
MR = []; PRES = {}
for mid, ps in mods.items():
    bp = sum(int(PI[p]['bp']) for p in ps); row = dict(module=mid, bp=bp, n_parts=len(ps), parts=','.join(ps), source_locus=PI[ps[0]]['source_locus'])
    for G in GEN:
        pr = [n for n in loci_main[G] if present(n, mid) >= 0.5]; fr = len(pr) / max(1, len(loci_main[G])); row[f'loci_{G}'] = len(pr); row[f'share_{G}'] = round(fr, 3)
        row[f'class_{G}'] = 'core' if fr >= 0.9 else 'common' if fr >= 0.5 else 'variable' if fr >= 0.1 else 'rare' if fr > 0 else 'absent'
        row[f'subfamilies_{G}'] = ';'.join(f'{k.split(".", 1)[-1] if k else "x"}:{v}' for k, v in sorted(collections.Counter(LF[n]['subfamily'] for n in pr).items()))
        st = collections.Counter(o['strand'] for n in pr for o in occ[n] if o['part'] in ps); row[f'strand_{G}'] = f"+{st.get('+', 0)}/-{st.get('-', 0)}"
        ids = [float(o['identity']) for n in pr for o in occ[n] if o['part'] in ps]; row[f'identity_to_source_median_{G}'] = round(float(np.median(ids)), 4) if ids else ''
    row['RTE_body'] = rng_label(ps, 'RTE_body'); row['TE_00003409'] = rng_label(ps, 'TE_00003409'); row['insert6kb'] = rng_label(ps, 'insert6kb')
    row['satellite_like'] = int(np.mean([float(PI[p]['satellite_monomer_identity']) for p in ps]) >= 0.70); row['low_complexity_share'] = round(float(np.mean([float(PI[p]['low_complexity_share']) for p in ps])), 3)
    MR.append(row)
wr(f'{OUT}/modules.tsv', MR)
rows = []; ST = []
for n in cons:
    if n not in LF: continue
    r = LF[n]; d = dict(genome=r['genome'], locus=r['locus'], chrom=r['chrom'], form=r['form'], main_form=r['main_form'], n_units=r['n_units'], subfamily=r['subfamily'], nonsat_bp=len(cons[n]))
    d.update({mid: (round(present(n, mid), 2) if present(n, mid) > 0 else '') for mid in mods}); rows.append(d)
    s = []; last = None; p = 0
    for o in occ[n]:
        if o['q_start'] - p >= 150: s.append(f"[{o['q_start'] - p}]"); last = None
        m = pm[o['part']] + o['strand']
        if m != last: s.append(m)
        last = m; p = max(p, o['q_end'])
    if len(cons[n]) - p >= 150: s.append(f'[{len(cons[n]) - p}]')
    ST.append(dict(genome=r['genome'], locus=r['locus'], chrom=r['chrom'], form=r['form'], main_form=r['main_form'], n_units=r['n_units'], subfamily=r['subfamily'], nonsat_bp=len(cons[n]), module_string=' '.join(s)))
wr(f'{OUT}/module_presence.tsv', rows); wr(f'{OUT}/module_strings.tsv', ST)
print('modules', len(mods), 'multi-part', sum(1 for m in mods.values() if len(m) > 1), flush=True)
for G in GEN:
    print(G, 'module classes (bp):', {c: (sum(1 for r in MR if r[f'class_{G}'] == c), sum(r['bp'] for r in MR if r[f'class_{G}'] == c)) for c in ('core', 'common', 'variable', 'rare')}, flush=True)
# ---- events
EV = collections.defaultdict(list)
for G in GEN:
    fs = [n for n in solid if LF[n]['genome'] == G]
    single = {n: {p for p, c in collections.Counter(o['part'] for o in occ[n]).items() if c == 1} for n in fs}
    pos = {n: {o['part']: (i, o) for i, o in enumerate(occ[n])} for n in fs}
    for g in fs:
        Lg = occ[g]
        for x, y in zip(Lg, Lg[1:]):
            if y['q_start'] - x['q_end'] > 150 or x['part'] not in single[g] or y['part'] not in single[g]: continue
            for f in fs:
                if f == g or x['part'] not in single[f] or y['part'] not in single[f]: continue
                (i, a), (j, b) = pos[f][x['part']], pos[f][y['part']]
                same = a['strand'] == x['strand'] and b['strand'] == y['strand'] and i < j; flip = a['strand'] != x['strand'] and b['strand'] != y['strand'] and j < i
                if not (same or flip): continue
                lo, hi = (a, b) if same else (b, a); seg = hi['q_start'] - lo['q_end']
                if not 200 <= seg <= 15000: continue
                between = tuple(o['part'] + (o['strand'] if same else ('-' if o['strand'] == '+' else '+')) for o in (occ[f][min(i, j) + 1:max(i, j)] if same else occ[f][min(i, j) + 1:max(i, j)][::-1]))
                if any(q[:-1] in {o['part'] for o in Lg} for q in between) and len(between) > 0 and sum(1 for q in between if q[:-1] in {o['part'] for o in Lg}) > 0.3 * len(between): continue
                EV[(G, x['part'] + x['strand'], y['part'] + y['strand'], between)].append((f, g, lo['q_end'], hi['q_start'], x['q_end'], y['q_start'], same))
print('event groups', len(EV), 'pairs', sum(map(len, EV.values())), flush=True)
ER = []; SR = []
for k, (key, lst) in enumerate(sorted(EV.items(), key=lambda kv: -len(kv[1]))):
    G, A, B, between = key; filled = sorted({f for f, *_ in lst}); empty = sorted({g for _, g, *_ in lst})
    within = [t for t in lst if LF[t[0]]['locus'] == LF[t[1]]['locus']]; betw = [t for t in lst if LF[t[0]]['locus'] != LF[t[1]]['locus']]
    pick = sorted(betw, key=lambda t: (-(LF[t[0]]['main_form'] == '1') - (LF[t[1]]['main_form'] == '1')))[:3] + within[:2]; ovs = []
    for f, g, xs, xe, ge, gs, same in pick:
        W = cons[g][max(0, ge - 200):gs + 200]
        if not same: W = rc(W)
        d = U.insertion_site_overlap(W, cons[f], xs, xe)
        SR.append(dict(event=f'E{k + 1:04d}', genome=G, filled=f, empty=g, scope='within_locus' if LF[f]['locus'] == LF[g]['locus'] else 'between_loci', filled_start=d['start0'], filled_end=d['end'], insert_bp=d['insert_bp'], overlap=d['overlap'],
                       confidence=d['confidence'], tsd=d['tsd'], empty_left_reach=d['empty_left_reach'], empty_right_reach=d['empty_right_reach'], insert_first20=cons[f][d['start0']:d['start0'] + 20], insert_last20=cons[f][max(0, d['end'] - 20):d['end']]))
        if d['confidence'] == 'clear': ovs.append(d['overlap'])
    segs = [t[3] - t[2] for t in lst]; ms = collections.Counter(pm[q[:-1]] for q in between)
    ER.append(dict(event=f'E{k + 1:04d}', genome=G, left_part=A, right_part=B, left_module=pm[A[:-1]], right_module=pm[B[:-1]], same_module_host=int(pm[A[:-1]] == pm[B[:-1]]), segment_parts=' '.join(between), segment_modules=' '.join(sorted(ms)),
                   segment_bp_median=int(np.median(segs)), n_filled_forms=len(filled), n_empty_forms=len(empty), n_filled_loci=len({LF[f]['locus'] for f in filled}), n_empty_loci=len({LF[g]['locus'] for g in empty}),
                   scope='within_locus_only' if not betw else ('both' if within else 'between_loci'), filled_loci=';'.join(sorted({LF[f]['chrom'][-4:] + ':' + LF[f]['subfamily'].split('.', 1)[-1] for f in filled})),
                   empty_loci=';'.join(sorted({LF[g]['chrom'][-4:] + ':' + LF[g]['subfamily'].split('.', 1)[-1] for g in empty})), sites_tested=len(pick), sites_clear=len(ovs), overlap_values=','.join(map(str, ovs)),
                   overlap_median=int(np.median(ovs)) if ovs else '', site_reading=('' if not ovs else 'duplication at the site (TSD candidate)' if 2 <= np.median(ovs) <= 30 else 'clean' if abs(np.median(ovs)) < 2 else 'bases missing at the filled site' if np.median(ovs) < 0 else 'long shared stretch (repeat at the site)')))
wr(f'{OUT}/events.tsv', ER); wr(f'{OUT}/event_sites.tsv', SR)
print('site readings:', collections.Counter((r['genome'], r['site_reading']) for r in ER), flush=True)
