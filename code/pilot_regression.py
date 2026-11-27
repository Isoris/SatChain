"""pilot_regression.py (2026-11-21): regression table of the step-03 evidence rule + step-56 continuity pilot against v4.8 and v4.9 on the
four pilot arrays (Mac_SAT01513, Mac_SAT01280, Mac_SAT01422 = MacSat168, Gar_SAT01022). All versions are scored by step 56 with the SAME
HMM of record (v4.9 run/hmm56_<G>/56_hmm_params.tsv, --params), posterior 0.95 (the cut the chain uses), assembly gaps as in the chain.
Versions: v4.8 (tiles of record), v4.9 (tiles of record), pilot + 56 unit (evidence rule in step 03 only), pilot + 56 evidence (both fixes).
Per window: confidently explained bp (tiles >= 80 %), run bp, runs, bridged bp (run bp not in a confident tile), UNSUPPORTED bridged bp (run
bp in no repeat layer: no confident tile, no compound-layer block, no independent-detector stretch; Mac_SAT01513 only), mean identity of
confident tiles, classes tiling the window (consensus length, predicted family type by the denovo_v3.py rules: micro = tandem of a <= 6 bp
motif keeping >= 85 % on rotation; lowC = < 80 bp with >= 85 % in two letters; else complex), split decisions of the classes.
Outputs pilot_evidence_2026-11-20/REGRESSION.tsv (pass/fail), WINDOWS.tsv (all numbers), REPORT.txt. usage: pilot_regression.py (no arguments)"""
import sys, os, csv, collections
import numpy as np
V9 = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18'; P = f'{V9}/pilot_evidence_2026-11-20'; TAB = chr(9); NL = chr(10)
csv.field_size_limit(10 ** 9)
VERS = [('v4.8', 'v48_subset', 'hmm_v48'), ('v4.9', 'v49_subset', 'hmm_v49'), ('pilot (step 03 rule)', 'pilot', 'hmm_pilot_unit'), ('pilot (03 rule + 56 continuity)', 'pilot', 'hmm_pilot_ev'),
        ('pilot + F1 F3 (03 rule, out-of-band classes, rebuild guard, 56 continuity)', 'pilot_f13', 'hmm_pilot_f13_ev'),
        ('pilot + detector seeds (03 rule, D classes, 56 continuity)', 'pilot_seed', 'hmm_pilot_seed_ev'),
        ('FROZEN step 03 (rule + seeds with sub-unit skip) + 56 continuity', 'pilot_frozen', 'hmm_pilot_frozen_ev'),
        ('FREEZE 2 step 03 (seeds 10-99 bp, periodicity containment) + 56 continuity', 'pilot_frozen2', 'hmm_pilot_frozen2_ev')]
WIN = [('Mac', 'Mac_SAT01513', 'E1 modules', 'C_mac_LG22', 368900, 373600), ('Mac', 'Mac_SAT01513', '424-kb compound', 'C_mac_LG22', 423900, 426700),
       ('Mac', 'Mac_SAT01513', '449-kb compound', 'C_mac_LG22', 448900, 452700), ('Mac', 'Mac_SAT01513', '21-bp tandem (F1)', 'C_mac_LG22', 490900, 493100),
       ('Mac', 'Mac_SAT01513', '26-bp tandem (F1)', 'C_mac_LG22', 497200, 500400), ('Mac', 'Mac_SAT01513', 'whole array', 'C_mac_LG22', 365000, 525000)]
for G, aid in (('Mac', 'Mac_SAT01280'), ('Mac', 'Mac_SAT01422'), ('Gar', 'Gar_SAT01022')):
    r = [x for x in csv.DictReader(open(f'{P}/inputs/02_arrays_{G}.tsv'), delimiter=TAB) if x['array_id'] == aid][0]
    WIN.append((G, aid, 'whole array', r['chrom'], int(r['start_0based']), int(r['end'])))


def ftype(c):
    c = c.upper()
    for p in range(1, 7):
        if len(c) > p and sum(1 for i in range(len(c)) if c[i] == (c[p:] + c[:p])[i]) / len(c) >= 0.85: return 'micro'
    if len(c) < 80 and max(sum(c.count(a) + c.count(b) for _ in [0]) for a in 'ACGT' for b in 'ACGT' if a < b) / max(1, len(c)) >= 0.85: return 'lowC'
    return 'complex'


def load(G, folder):
    d = f'{P}/{folder}/{G}'; T = collections.defaultdict(list); cons = {}; red = {}
    with open(f'{d}/03_monomer_copies.tsv') as fh:
        h = next(fh).rstrip(NL).split(TAB); ix = {k: i for i, k in enumerate(h)}
        for l in fh:
            f = l.rstrip(NL).split(TAB)
            try: idt = float(f[ix['best_alignment_identity']])
            except ValueError: idt = 0.0
            T[f[ix['array_id']]].append((int(f[ix['genomic_start_0based']]), int(f[ix['genomic_end']]), idt, f[ix['monomer_class']]))
    for r in csv.DictReader(open(f'{d}/03_array_consensus.tsv'), delimiter=TAB): cons[(r['array_id'], r['monomer_class'])] = r['consensus_sequence']
    p = f'{d}/03_unit_reduction.tsv'
    for r in (csv.DictReader(open(p), delimiter=TAB) if os.path.exists(p) else []): red[(r['array_id'], r['parent_class'])] = (r['decision'], r['parent_unit_bp'], r['n_subunits'], r['subunit_bp'], r['unit_label'])
    return T, cons, red


def runs(G, hdir):
    p = f'{P}/{hdir}_{G}/56_runs_post0.95.bed'
    return [(l.split(TAB)[0], int(l.split(TAB)[1]), int(l.split(TAB)[2])) for l in open(p)] if os.path.exists(p) else None


def mask(iv, a, b):
    m = np.zeros(b - a, bool)
    for s, e in iv:
        s, e = max(s, a), min(e, b)
        if e > s: m[s - a:e - a] = True
    return m


# repeat layers for unsupported bridging (Mac_SAT01513): compound blocks + detector stretches
lay = [(int(r['start0']), int(r['end'])) for r in csv.DictReader(open(f'{V9}/extras/ACn_split_check/Mac_SAT01513_seqint_blocks.tsv'), delimiter=TAB)]
lay += [(int(r['start']), int(r['end'])) for r in csv.DictReader(open(f'{V9}/extras/underdetected_2026-11-20/detector_stretches_Mac_SAT01513.tsv'), delimiter=TAB)]
DATA = {}; rows = []
for vn, folder, hdir in VERS:
    for G in ('Gar', 'Mac'):
        if not os.path.exists(f'{P}/{folder}/{G}/03_monomer_copies.tsv'): continue
        DATA[(vn, G)] = load(G, folder) + (runs(G, hdir),)
for G, aid, wn, ch, a, b in WIN:
    for vn, folder, hdir in VERS:
        if (vn, G) not in DATA: continue
        T, cons, red, R = DATA[(vn, G)]; ts = [t for t in T[aid] if t[1] > a and t[0] < b]
        conf = mask([(s, e) for s, e, i, c in ts if i >= 80], a, b)
        rr = [(s, e) for c, s, e in (R or []) if c == ch and e > a and s < b]; rm = mask(rr, a, b)
        br = rm & ~conf; uns = (br & ~mask(lay, a, b)).sum() if aid == 'Mac_SAT01513' else ''
        bp = collections.Counter()
        for s, e, i, c in ts:
            if i >= 80: bp[c] += min(e, b) - max(s, a)
        top = [c for c, _ in bp.most_common(3)]
        cl = '; '.join(f"{c} {len(cons.get((aid, c), ''))} bp {ftype(cons.get((aid, c), ''))}" for c in top)
        ids = [i for s, e, i, c in ts if i >= 80]
        rows.append(dict(genome=G, array=aid, window=wn, version=vn, bp=b - a, confident_bp=int(conf.sum()), run_bp=int(rm.sum()), runs=len(rr), bridged_bp=int(br.sum()),
                         unsupported_bridged_bp=uns, mean_conf_identity=round(float(np.mean(ids)), 1) if ids else '', classes=cl))
io_rows = [list(r.values()) for r in rows]
with open(f'{P}/WINDOWS.tsv', 'w') as fh: fh.write(TAB.join(rows[0]) + NL + NL.join(TAB.join(map(str, r)) for r in io_rows) + NL)
get = lambda G, aid, wn, vn: next((r for r in rows if r['genome'] == G and r['array'] == aid and r['window'] == wn and r['version'] == vn), None)
PI, PE = 'pilot (step 03 rule)', 'pilot (03 rule + 56 continuity)'
def red_of(vn, G, aid, cls): return DATA[(vn, G)][2].get((aid, cls)) if (vn, G) in DATA else None
REG = []
def add(test, expect, obs, ok): REG.append((test, expect, obs, 'PASS' if ok is True else 'FAIL' if ok is False else ok))
d = red_of(PI, 'Mac', 'Mac_SAT01513', 'C02'); add('Mac_SAT01513 C02 ((AC)n 35 bp) not split into 8.8-bp pieces', 'not_reduced_primitive', d[0] if d else 'no row', bool(d) and d[0] == 'not_reduced_primitive')
d = red_of(PI, 'Mac', 'Mac_SAT01513', 'K01'); add('Mac_SAT01513 K01 (10-bp CACCACTACA unit) promoted', 'applied', d[0] if d else 'no row', bool(d) and d[0] == 'applied')
for aid, cls, sub in (('Mac_SAT01280', 'K03', '225'), ('Mac_SAT01422', 'C01', '214'), ('Gar_SAT01022', 'C02', '213')):
    G = aid[:3]; d = red_of(PI, G, aid, cls); add(f'{aid} {cls} reduced to ~{sub} bp sub-units', f'applied, ~{sub} bp', f'{d[0]}, {d[2]} x {d[3]} ({d[4]})' if d else 'no row', bool(d) and d[0] == 'applied')
for wn in ('E1 modules', '424-kb compound', '449-kb compound'):
    v8, v9, pe = get('Mac', 'Mac_SAT01513', wn, 'v4.8'), get('Mac', 'Mac_SAT01513', wn, 'v4.9'), get('Mac', 'Mac_SAT01513', wn, PE)
    if not pe: add(f'{wn}: continuity', '', 'pilot missing', 'NOT RUN'); continue
    add(f'{wn}: runs (continuity, no artificial fragmentation)', f'<= v4.8 + 2 ({v8["runs"]} + 2); v4.9 had {v9["runs"]}', pe['runs'], pe['runs'] <= v8['runs'] + 2)
    add(f'{wn}: confidently explained bp', f'>= 0.95 x max(v4.8, v4.9) = {int(0.95 * max(v8["confident_bp"], v9["confident_bp"]))}', pe['confident_bp'], pe['confident_bp'] >= 0.95 * max(v8['confident_bp'], v9['confident_bp']))
    add(f'{wn}: unsupported bridging', '<= 5 % of the window', f'{pe["unsupported_bridged_bp"]} bp of {pe["bp"]}', pe['unsupported_bridged_bp'] <= 0.05 * pe['bp'])
pw = get('Mac', 'Mac_SAT01513', 'whole array', PE); v9w = get('Mac', 'Mac_SAT01513', 'whole array', 'v4.9')
if pw: add('Mac_SAT01513 whole array: no bridging into ordinary sequence', 'unsupported bridged bp <= v4.9', f'{pw["unsupported_bridged_bp"]} (v4.9 {v9w["unsupported_bridged_bp"]})', pw['unsupported_bridged_bp'] <= v9w['unsupported_bridged_bp'])
for G, aid in (('Mac', 'Mac_SAT01280'), ('Mac', 'Mac_SAT01422'), ('Gar', 'Gar_SAT01022'), ('Mac', 'Mac_SAT01513')):
    v9, pe = get(G, aid, 'whole array', 'v4.9'), get(G, aid, 'whole array', PE)
    if pe: add(f'{aid}: no loss of confidently explained bp', f'>= 0.98 x v4.9 ({int(0.98 * v9["confident_bp"])})', pe['confident_bp'], pe['confident_bp'] >= 0.98 * v9['confident_bp'])
for wn in ('21-bp tandem (F1)', '26-bp tandem (F1)'):
    pe = get('Mac', 'Mac_SAT01513', wn, PE)
    if pe: add(f'{wn}: recorded, not expected from this fix', 'separate recovery problem (F1)', f'confident {pe["confident_bp"]} / {pe["bp"]} bp, runs {pe["runs"]}', 'RECORDED')
    pf = get('Mac', 'Mac_SAT01513', wn, VERS[4][0])
    if pf: add(f'{wn}: recovered with F1 + F3', '>= 50 % confidently explained and >= 1 run', f'confident {pf["confident_bp"]} / {pf["bp"]} bp, runs {pf["runs"]}', pf['confident_bp'] >= 0.5 * pf['bp'] and pf['runs'] >= 1)
PS = VERS[-1][0]
for wn in ('21-bp tandem (F1)', '26-bp tandem (F1)'):
    pf = get('Mac', 'Mac_SAT01513', wn, PS)
    if pf: add(f'{wn}: recovered with detector seeds', '>= 50 % confidently explained and >= 1 run', f'confident {pf["confident_bp"]} / {pf["bp"]} bp, runs {pf["runs"]}; {pf["classes"]}', pf['confident_bp'] >= 0.5 * pf['bp'] and pf['runs'] >= 1)
for wn in ('E1 modules', '424-kb compound', '449-kb compound'):
    pf = get('Mac', 'Mac_SAT01513', wn, PS)
    if pf: add(f'{wn}: detector seeds keep continuity', '<= 3 runs, unsupported bridging <= 5 %', f'runs {pf["runs"]}, unsupported {pf["unsupported_bridged_bp"]} bp', pf['runs'] <= 3 and pf['unsupported_bridged_bp'] <= 0.05 * pf['bp'])
for G, aid in (('Mac', 'Mac_SAT01280'), ('Mac', 'Mac_SAT01422'), ('Gar', 'Gar_SAT01022'), ('Mac', 'Mac_SAT01513')):
    v9, pf = get(G, aid, 'whole array', 'v4.9'), get(G, aid, 'whole array', PS)
    if pf: add(f'{aid}: detector seeds, no loss of confidently explained bp', f'>= 0.98 x v4.9 ({int(0.98 * v9["confident_bp"])})', pf['confident_bp'], pf['confident_bp'] >= 0.98 * v9['confident_bp'])
pw = get('Mac', 'Mac_SAT01513', 'whole array', PS)
if pw: add('Mac_SAT01513 detector seeds: no bridging into ordinary sequence', f'unsupported bridged bp <= v4.9 ({v9w["unsupported_bridged_bp"]})', pw['unsupported_bridged_bp'], pw['unsupported_bridged_bp'] <= v9w['unsupported_bridged_bp'])
# 2026-11-21 (review package finding 3): split / unit tests on the version under test (frozen), not the pre-seed pilot
d = red_of(PS, 'Mac', 'Mac_SAT01513', 'C02'); add('FROZEN: Mac_SAT01513 C02 ((AC)n 35 bp) not split', 'not_reduced_primitive', d[0] if d else 'no row', bool(d) and d[0] == 'not_reduced_primitive')
for aid, cls, sub in (('Mac_SAT01280', 'K03', '225'), ('Mac_SAT01422', 'C01', '214'), ('Gar_SAT01022', 'C02', '213')):
    G = aid[:3]; d = red_of(PS, G, aid, cls); add(f'FROZEN: {aid} {cls} reduced to ~{sub} bp', f'applied, ~{sub} bp', f'{d[0]}, {d[2]} x {d[3]} ({d[4]})' if d else 'no row', bool(d) and d[0] == 'applied')
def _cov(vn, G, aid, a, b):
    T_ = DATA[(vn, G)][0]; m = mask([(s, e) for s, e, i, c in T_[aid] if i >= 80 and e > a and s < b], a, b); return int(m.sum())
c9, cf = _cov('v4.9', 'Mac', 'Mac_SAT01513', 377300, 386200), _cov(PS, 'Mac', 'Mac_SAT01513', 377300, 386200)
add('FROZEN: CACCACTACA region 377.3-386.2 kb has a dedicated unit (replaces the K01-promoted test)', f'confident bp >= v4.9 ({c9})', f'{cf} bp (20-bp D01 in the frozen run)', cf >= c9)
with open(f'{P}/REGRESSION.tsv', 'w') as fh: fh.write(TAB.join(['test', 'expected', 'observed', 'result']) + NL + NL.join(TAB.join(map(str, r)) for r in REG) + NL)
for r in REG: print(' | '.join(map(str, r)))
print()
for r in rows:
    if r['array'] == 'Mac_SAT01513' and r['window'] != 'whole array' or r['window'] == 'whole array':
        print(f"{r['array']:13s} {r['window']:18s} {r['version']:32s} conf {r['confident_bp']:>6} run {r['run_bp']:>6} runs {r['runs']:>3} bridged {r['bridged_bp']:>5} unsupported {r['unsupported_bridged_bp']!s:>5} id {r['mean_conf_identity']} | {r['classes']}")
