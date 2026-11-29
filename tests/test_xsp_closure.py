#!/usr/bin/env python3
"""test_xsp_closure.py (2026-11-29, dispatch F-C01, lane F9): fixtures for the decisions XS1-XS7, RUN1 and the cross-species evidence spec
in code/xsp_library.py. Synthetic units only (temporary folder; no real table is read). POS- and NEG- cases per decision.
  X01 XS1   id_edge_reading = collinear on libraries WITH simple-motif families (was a KeyError); both groupings side by side
  X02 RUN1  successor map old global id -> new global id after a rebuild, members matched by sequence (never by id or name)
  X03 XS3   observed phase kept (canon_strand, canon_rotation_bp); signed shift, shortest offset fraction, 10 % / 20 % flags; ambiguity
  X04 XS7   candidate relation: standard broad_lineage + collinear homologous_family -> candidate_related_to, no merge; same_as, subunit_of
  X05 RUN1  two assemblies of one species + one other species: comparison labels, per-species matrix, evidence ledger
  X06 XS4   lower-rank link -> family_review.tsv, never a merge; optional global subfamily ids inside one global family
  X07 XS5   rescue retrieval pass (off by default); per-k share profile; retrieval benchmark with per-cell validation
  X08 XS2   both representations: units_consensus.tsv, edges_consensus.tsv (representative edge + consensus-only candidate + NOT_TESTED)
  X09 XS6   metric definitions; planted sets unchanged at 225 bp; short-unit stratum; held-out copy controls, per-cell rule
  X10 XS2   order audit: the chain family depends on the order of addition, the shared and private families do not
  X11 XS3   sparse copy links from profile copy tables
  X12       JOINT_REPEAT_CROSSWALK_v1: typed, separate crosswalk of satellite families, E modules and TE families in four genomes
usage: python -B -P -X utf8 tests/test_xsp_closure.py"""
import argparse, collections, contextlib, csv, gzip, hashlib, io, os, random, shutil, sys, tempfile
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..', 'code')); sys.path.insert(0, HERE)
import xsp_library as x, sizerule
BASE = dict(x.DEF); RES = []


def ok(name, cond, txt=''):
    RES.append((name, bool(cond))); print(('PASS ' if cond else 'FAIL ') + name + (': ' + txt if txt else ''), flush=True)


def rand(n, rng, gc=0.4): return ''.join(rng.choice('GC') if rng.random() < gc else rng.choice('AT') for _ in range(n))
def mut(s, d, rng):
    L = list(s)
    for p in rng.sample(range(len(s)), round(d * len(s))): L[p] = rng.choice([b for b in 'ACGT' if b != L[p]])
    return ''.join(L)
def rot(s, r): return s[r:] + s[:r]


def U(g, lid, seq, level='family', parent='', family=None, conf=1000, species=''):
    c, cs, ck = x.canon_info(seq); p = sizerule.primitive(c); m = sizerule.canonical(p) if len(p) <= BASE['motif_max'] else ''
    return dict(genome=g, local_id=lid, level=level, parent=parent, family=family or lid, sequence_type='complex', length_bp=len(c), confident_bp=conf, n_arrays=1,
                representative='x|C01', motif=m, sequence_md5=hashlib.md5(c.encode()).hexdigest(), sequence=c, species=species or g, canon_strand=cs, canon_rotation_bp=ck, representation='representative')


def wg(gdir, G, rows): os.makedirs(os.path.join(gdir, G), exist_ok=True); x.wr(os.path.join(gdir, G, 'units.tsv'), x.UCOLS, rows)
def rd(p): return list(csv.DictReader(open(p, encoding='utf-8'), delimiter='\t')) if os.path.exists(p) else []


def upd(lib, gdir, *add, rebuild=False, **st):
    old = x.settings; x.settings = lambda: dict(BASE, **st)
    try:
        with contextlib.redirect_stdout(io.StringIO()) as f: x.cmd_update(argparse.Namespace(lib=lib, genomes_dir=gdir, add=list(add), rebuild_if_changed=rebuild, previous=''))
    finally: x.settings = old
    return f.getvalue()


def part(lib, col='global_id'):
    p = collections.defaultdict(set)
    for r in rd(os.path.join(lib, 'global_ids.tsv')):
        if r['level'] == 'family': p[r[col]].add((r['genome'], r['local_id']))
    return {frozenset(v) for v in p.values()}


def edges(lib): return {(r['id_a'], r['id_b']): r for r in rd(os.path.join(lib, 'edges.tsv'))}


def x01(d):
    rng = random.Random(1); s = rand(225, rng); g = os.path.join(d, 'g')
    wg(g, 'A', [U('A', 'A_f1', s), U('A', 'A_AC', 'AC' * 20), U('A', 'A_AAT', 'AAT' * 12), U('A', 'A_p', rand(225, rng))])
    wg(g, 'B', [U('B', 'B_f1', mut(s, 0.05, rng)), U('B', 'B_CA', 'CA' * 15), U('B', 'B_TTA', 'TTA' * 10), U('B', 'B_p', rand(225, rng))])
    l1, l2 = os.path.join(d, 'std'), os.path.join(d, 'col'); err = ''
    for G in 'AB': upd(l1, g, G)
    try:
        for G in 'AB': upd(l2, g, G, id_edge_reading='collinear')
    except KeyError as e: err = f'KeyError {e}'
    G1 = {r['local_id']: r for r in rd(os.path.join(l1, 'global_ids.tsv'))}; G2 = {r['local_id']: r for r in rd(os.path.join(l2, 'global_ids.tsv'))} if not err else {}
    pos = not err and G2['A_AC']['global_id'] == G2['B_CA']['global_id'] and G2['A_f1']['global_id'] == G2['B_f1']['global_id'] and G2['A_AAT']['global_id'] == G2['B_TTA']['global_id']
    neg = not err and G2['A_p']['global_id'] != G2['B_p']['global_id'] and G2['A_AC']['global_id'] != G2['A_AAT']['global_id']
    side = not err and part(l2, 'global_id') == part(l1, 'global_id_if_collinear') and part(l2, 'global_id_if_standard') == part(l1, 'global_id') and \
        all(r['global_id_if_standard'] == r['global_id'] and r['id_edge_reading'] == 'standard' for r in G1.values()) and \
        all(r['global_id_if_collinear'] == r['global_id'] and r['id_edge_reading'] == 'collinear' and r['global_id_if_standard'].startswith('SATD') for r in G2.values() if r['level'] == 'family')
    ok('X01 XS1 collinear switch with motif families', pos and neg and side, err or f"POS- motif and family pairs share an id: {pos}; NEG- private / other motif apart: {neg}; both groupings side by side: {side}")


def x02(d):
    rng = random.Random(2); g = os.path.join(d, 'g'); lib = os.path.join(d, 'lib'); S = [rand(225, rng) for _ in range(5)]; T = [mut(s, 0.05, rng) for s in S]
    wg(g, 'A', [U('A', f'A_f{i}', s) for i, s in enumerate(S)]); wg(g, 'B', [U('B', f'B_f{i}', s) for i, s in enumerate(T[:4])])
    for G in 'AB': upd(lib, g, G, rebuild=True)
    old = {r['local_id']: r['global_id'] for r in rd(os.path.join(lib, 'global_ids.tsv'))}
    # new definitions of A: f0 renamed (same sequence), f1 slightly changed (2 %), f2 unchanged, f3 dropped, f4 unchanged, one new family
    wg(g, 'A', [U('A', 'A_new_name', S[0]), U('A', 'A_f1', mut(S[1], 0.02, rng)), U('A', 'A_f2', S[2]), U('A', 'A_f4', S[4]), U('A', 'A_extra', rand(225, rng))])
    out = ''
    for G in 'AB': out += upd(lib, g, G, rebuild=True)
    M = {r['old_local_id']: r for r in rd(os.path.join(lib, 'successors_members.tsv'))}; SM = rd(os.path.join(lib, 'successors_from_previous_library.tsv'))
    new = {r['local_id']: r['global_id'] for r in rd(os.path.join(lib, 'global_ids.tsv'))}; by = {r['old_global_id']: r for r in SM if r['old_global_id']}
    pos = (M['A_f0']['match'] == 'exact_sequence' and M['A_f0']['new_local_id'] == 'A_new_name' and M['A_f0']['name_kept'] == 'no' and M['A_f1']['match'] in ('near_identical', 'related_variant')
           and M['A_f1']['new_local_id'] == 'A_f1' and by[old['A_f0']]['kind'] == 'same' and by[old['A_f0']]['new_global_id'].split(':')[0] == new['A_new_name'])
    neg = M['A_f3']['match'] == 'none' and 'gone' in by[old['A_f3']]['kind'] and any(r['kind'] == 'new' and r['new_global_id'] == new['A_extra'] for r in SM) and 'REBUILT' in out
    ok('X02 RUN1 successor map by sequence', pos and neg and os.path.isdir(next(iter({r['previous_library'] for r in SM}))),
       f"POS- renamed family followed by sequence, changed family by alignment, old id -> new id 'same': {pos}; NEG- dropped family 'gone', added family 'new': {neg}; {len(SM)} rows")


def x03(d):
    rng = random.Random(3); S = dict(BASE); a = rand(220, rng); res = []
    def P(sa, sb): return x.pair(U('A', 'a', sa), U('B', 'b', sb), S)
    for r in (30, 11, 209, 60, 100):
        e = P(a, rot(a, r)); exp = -r if r <= 110 else 220 - r     # the start of a lies r bp before the start of b = rot(a, r)
        f = min(r, 220 - r) / 220; res.append(e['shift_bp_signed'] == exp and abs(e['shortest_offset_fraction'] - round(f, 4)) < 1e-9 and e['offset_flag_10'] == ('yes' if f >= 0.10 else 'no')
                                              and e['offset_flag_20'] == ('yes' if f >= 0.20 else 'no') and e['strand_observed'] == '+' and e['phase_status'] == 'resolved_sequence_only')
    e = P(a, mut(rot(a, 30), 0.08, rng)); res.append(abs(e['shift_bp_signed']) == 30 and e['offset_flag_10'] == 'yes')
    e = P(a, x.rc(rot(a, 44))); res.append(e['strand_observed'] == '-' and abs(e['shift_bp_signed']) == 44 and e['offset_flag_20'] == 'yes')
    u = U('A', 'a', a); back = x.unit_original(u) == a and x.unit_original(U('A', 'a', x.rc(rot(a, 7)))) == x.rc(rot(a, 7))
    per = rand(22, rng) * 10; e1 = P(per, rot(per, 5))            # NEG- a 22-bp period in a 220-bp unit: 10 equivalent phases, no flag
    e2 = P(a, a[:180])                                           # NEG- different lengths: no shared denominator
    e3 = x.pair(dict(genome='A', local_id='a', length_bp=220, sequence=x.canon(a)), dict(genome='B', local_id='b', length_bp=220, sequence=x.canon(rot(a, 30))), S)   # units without the phase columns
    neg = e1['n_equivalent_rotations'] >= 10 and e1['phase_status'] == 'ambiguous' and e1['offset_flag_10'] == '' and e2['phase_status'] == 'different_lengths' and e2['shortest_offset_fraction'] == '' \
        and e3['phase_status'] == 'not_recorded' and e3['shift_bp_signed'] == ''
    ok('X03 XS3 observed phase and offset', all(res) and back and neg, f'POS- planted rotations {res}; original sequence recovered {back}; NEG- periodic unit ambiguous ({e1["n_equivalent_rotations"]} phases), '
       f'different lengths without a fraction, units without recorded phase: {neg}')


def x04(d):
    rng = random.Random(4); g = os.path.join(d, 'g'); lib = os.path.join(d, 'lib'); S = dict(BASE); cand = None
    for _ in range(400):      # a pair the standard reading leaves at broad_lineage and the collinear reading joins (the GarSat03 / MacSat03 pattern)
        s = rand(225, rng); t = mut(s, rng.choice((0.14, 0.16, 0.18)), rng); at = rng.randrange(60, 160); t = t[:at] + rand(rng.choice((25, 35)), rng) + t[at:]; e = x.pair(U('A', 'a', s), U('B', 'b', t), S)
        k8 = len(x.kmers(x.canon(s), 8) & x.kmers(x.canon(t), 8)) / 225      # the pair must also pass the k = 8 prefilter of the library
        if e and k8 >= 0.17 and e['edge_type'] == 'broad_lineage' and e['edge_type_collinear'] == 'homologous_family': cand = (s, t); break
    n = rand(225, rng); tri = rand(70, rng)
    wg(g, 'A', [U('A', 'A_03', cand[0]), U('A', 'A_near', n), U('A', 'A_mono', tri), U('A', 'A_AC', 'AC' * 20)])
    wg(g, 'B', [U('B', 'B_03', cand[1]), U('B', 'B_near', rot(mut(n, 0.01, rng), 40)), U('B', 'B_tri', mut(tri * 3, 0.02, rng)), U('B', 'B_CA', 'CA' * 20), U('B', 'B_p', rand(225, rng))])
    for G in 'AB': upd(lib, g, G)
    E = edges(lib); G1 = {r['local_id']: r for r in rd(os.path.join(lib, 'global_ids.tsv'))}; e = E[('A_03', 'B_03')]
    pos = e['relation'] == 'candidate_related_to' and e['relation_status'] == 'UNRESOLVED' and G1['A_03']['global_id'] != G1['B_03']['global_id'] and G1['A_03']['global_id_if_collinear'] == G1['B_03']['global_id_if_collinear']
    more = E[('A_near', 'B_near')]['relation'] == 'same_as' and E[('A_near', 'B_near')]['relation_status'].startswith('SUPPORTED') and E[('A_mono', 'B_tri')]['relation'] == 'subunit_of' \
        and E[('A_mono', 'B_tri')]['relation_direction'] == 'a_subunit_of_b' and E[('A_AC', 'B_CA')]['relation_status'] == 'NOT_TESTED'
    V = x.validation_by_stratum(S); l2 = os.path.join(d, 'col')
    for G in 'AB': upd(l2, g, G, id_edge_reading='collinear')
    e2 = edges(l2)[('A_03', 'B_03')]; G2 = {r['local_id']: r for r in rd(os.path.join(l2, 'global_ids.tsv'))}
    want = 'SUPPORTED' if V[('collinear', 'long')] == 'VALIDATED' else 'SUPPORTED_PROVISIONAL'
    sw = e2['relation'] == 'candidate_related_to' and e2['relation_status'] == want and 'other reading gives broad_lineage' in e2['relation_reason'] and G2['A_03']['global_id'] == G2['B_03']['global_id']
    neg = not any('B_p' in k for k in E) and set(r['relation_status'] for r in E.values()) <= {'SUPPORTED', 'SUPPORTED_PROVISIONAL', 'UNRESOLVED', 'NOT_TESTED'}
    ok('X04 XS7 candidate relation, no automatic merge', pos and more and sw and neg, f"POS- standard broad_lineage + collinear homologous_family = candidate_related_to / {e['relation_status']}, two global ids, one collinear side id: {pos}; "
       f"same_as / subunit_of / motif NOT_TESTED: {more}; collinear switch -> {e2['relation_status']} (validation long: {V[('collinear', 'long')]}): {sw}; NEG- private family without edge, status vocabulary: {neg}")


def x05(d):
    rng = random.Random(5); g = os.path.join(d, 'g'); lib = os.path.join(d, 'lib'); s = rand(225, rng); q = rand(225, rng)
    wg(g, 'A1', [U('A1', 'A1_f', s, species='Sp. one'), U('A1', 'A1_q', q, species='Sp. one')]); wg(g, 'A2', [U('A2', 'A2_f', mut(s, 0.02, rng), species='Sp. one'), U('A2', 'A2_p', rand(225, rng), species='Sp. one')])
    wg(g, 'B', [U('B', 'B_f', mut(s, 0.10, rng), species='Sp. two'), U('B', 'B_p', rand(225, rng), species='Sp. two')])
    for G in ('A1', 'A2', 'B'): upd(lib, g, G)
    E = edges(lib); M = rd(os.path.join(lib, 'family_x_species_by_species.tsv')); fam = next(r for r in M if 'A1:A1_f' in r['Sp. one|families'])
    pos = E[('A1_f', 'A2_f')]['comparison'] == 'within_species' and E[('A1_f', 'B_f')]['comparison'] == 'between_species' and E[('A2_f', 'B_f')]['species_a'] == 'Sp. one' \
        and fam['n_species'] == '2' and fam['n_genomes'] == '3' and fam['Sp. one|genomes_with_family'] == '2' and fam['distribution'] == 'shared by all species'
    with contextlib.redirect_stdout(io.StringIO()): x.cmd_ledger(argparse.Namespace(lib=lib, profiles=''))
    with contextlib.redirect_stdout(io.StringIO()): x.cmd_ledger(argparse.Namespace(lib=lib, profiles=''))      # append-only: the same release is written once
    L = {r['local_id']: r for r in rd(os.path.join(lib, 'evidence_ledger.tsv'))}; n = len(rd(os.path.join(lib, 'evidence_ledger.tsv')))
    led = L['A1_f']['cross_species_support'].startswith('SUPPORTED') and L['A1_f']['other_assembly_support'].startswith('SUPPORTED') and L['A1_f']['cross_species_partner'] == 'B:B_f' \
        and all(r['status_after'] == r['status_before'] == r['within_species_evidence'] == 'NOT_TESTED' for r in L.values()) and n == 6
    neg = L['A1_q']['cross_species_support'] == 'NOT_TESTED' and 'power_not_validated' in L['A1_q']['combined_interpretation'] and L['A2_p']['other_assembly_support'] == 'NOT_TESTED' \
        and not any(r['n_species'] == '2' and 'A2:A2_p' in r['Sp. one|families'] for r in M)
    ok('X05 RUN1 two assemblies of one species + another species', pos and led and neg, f'POS- within_species / between_species labels and the per-species matrix: {pos}; ledger keeps three fields apart, no status change: {led}; '
       f'NEG- no link = NOT_TESTED (not absence), private families restricted: {neg}')


def x06(d):
    rng = random.Random(6); g = os.path.join(d, 'g'); fa, fb = rand(225, rng), rand(225, rng); sv = rand(225, rng); sh = rand(225, rng)
    A = [U('A', 'A_f', fa), U('A', 'A_f.V1', fa, 'subfamily', 'A_f', 'A_f'), U('A', 'A_f.V2', sv, 'subfamily', 'A_f', 'A_f'), U('A', 'A_s', sh), U('A', 'A_s.V1', sh, 'subfamily', 'A_s', 'A_s'),
         U('A', 'A_s.V2', mut(sh, 0.12, rng), 'subfamily', 'A_s', 'A_s')]
    sh2 = mut(sh, 0.03, rng)
    B = [U('B', 'B_f', fb), U('B', 'B_f.V1', fb, 'subfamily', 'B_f', 'B_f'), U('B', 'B_f.V2', mut(sv, 0.03, rng), 'subfamily', 'B_f', 'B_f'), U('B', 'B_s', sh2), U('B', 'B_s.V1', sh2, 'subfamily', 'B_s', 'B_s'),
         U('B', 'B_s.V1.L01', sh2, 'letter', 'B_s.V1', 'B_s')]
    wg(g, 'A', A); wg(g, 'B', B); l1, l2 = os.path.join(d, 'off'), os.path.join(d, 'on')
    for G in 'AB': upd(l1, g, G)
    for G in 'AB': upd(l2, g, G, subfamily_global_ids=True)
    R = rd(os.path.join(l1, 'family_review.tsv')); G1 = {r['local_id']: r for r in rd(os.path.join(l1, 'global_ids.tsv'))}; G2 = {r['local_id']: r for r in rd(os.path.join(l2, 'global_ids.tsv'))}
    pos = any(r['family_a'] == 'A_f' and r['family_b'] == 'B_f' and 'A_f.V2' in r['best_link'] for r in R) and G1['A_f']['global_id'] != G1['B_f']['global_id']
    neg = not any({r['family_a'], r['family_b']} == {'A_s', 'B_s'} for r in R) and all(r['global_subfamily_id'] == '' for r in G1.values())
    sub = G2['A_s.V1']['global_subfamily_id'] == G2['B_s.V1']['global_subfamily_id'] != '' and G2['B_s.V1']['global_subfamily_status'] == 'assigned' and G2['A_s.V2']['global_subfamily_id'] != G2['A_s.V1']['global_subfamily_id'] \
        and G2['B_f.V2']['global_subfamily_id'] != G2['A_f.V2']['global_subfamily_id'] and G2['B_s.V1.L01']['global_subfamily_id'] == G2['B_s.V1']['global_subfamily_id'] \
        and part(l1) == part(l2) and G2['A_s.V1']['global_subfamily_id'].startswith('SATS')
    ok('X06 XS4 lower-rank links: review, never a merge', pos and neg and sub, f'POS- shared subfamily of two unrelated families is listed for review, family ids stay apart: {pos}; NEG- families of one global id not listed, no SATS id by default: {neg}; '
       f'optional SATS ids only inside one global family, family ids unchanged: {sub}')


def x07(d):
    rng = random.Random(7); g = os.path.join(d, 'g'); cand = None; S = dict(BASE)
    for _ in range(500):      # a pair the alignment accepts and the k = 8 prefilter loses
        s = rand(225, rng); t = mut(s, 0.24, rng); k8 = len(x.kmers(x.canon(s), 8) & x.kmers(x.canon(t), 8)) / 225; e = x.pair(U('A', 'a', s), U('B', 'b', t), S)
        if e and k8 < 0.15 and x.RANK[e['edge_type']] >= 2: cand = (s, t); break
    s2 = rand(225, rng)
    wg(g, 'A', [U('A', 'A_div', cand[0]), U('A', 'A_n', s2), U('A', 'A_p', rand(225, rng))]); wg(g, 'B', [U('B', 'B_div', cand[1]), U('B', 'B_n', mut(s2, 0.05, rng)), U('B', 'B_p', rand(225, rng))])
    l1, l2 = os.path.join(d, 'k8'), os.path.join(d, 'resc')
    for G in 'AB': upd(l1, g, G)
    for G in 'AB': upd(l2, g, G, rescue_k=(6, 4))
    E1, E2 = edges(l1), edges(l2)
    base = ('A_div', 'B_div') not in E1 and E1[('A_n', 'B_n')]['prefilter_pass'] == 'k8' and E1[('A_n', 'B_n')]['kmer_shares'].startswith('k4:') and E1[('A_n', 'B_n')]['method'] == 'k8 prefilter + edlib circular'
    pos = ('A_div', 'B_div') in E2 and E2[('A_div', 'B_div')]['prefilter_pass'].startswith('rescue_k') and E2[('A_n', 'B_n')]['prefilter_pass'] == 'k8'
    neg = not any('A_p' in k or 'B_p' in k for k in E2) and {k: v['edge_type'] for k, v in E1.items()} == {k: E2[k]['edge_type'] for k in E1}
    rows = x.retrieval_benchmark(S, reps=6, lengths=(30, 225), divs=(5, 15, 25)); sm = {r['schedule']: r['note'] for r in rows if r['kind'] == 'summary'}
    k8 = next(r for r in rows if r['schedule'] == 'k8 share >= 0.15' and r['control'] == 'POS- 225 bp, 5 % substitutions')
    bench = k8['recall_of_verified'] == 1.0 and all('retrieval validation = ' in v for v in sm.values()) and any('then rescue k6' in k for k in sm) and any(r['kind'] == 'NEG' for r in rows)
    ok('X07 XS5 rescue retrieval and benchmark', base and pos and neg and bench, f'default unchanged (k8 only, pair lost, profile written): {base}; POS- rescue pass retrieves the diverged pair ({E2.get(("A_div", "B_div"), {}).get("prefilter_pass")}): {pos}; '
       f'NEG- unrelated units get no edge, other edges unchanged: {neg}; benchmark per cell: {bench}')


def x08(d):
    rng = random.Random(8); defs = {}; gen = os.path.join(d, 'g'); full = rand(213, rng); ins = rand(12, rng); cons_full = full[:100] + ins + full[100:]; other = rand(180, rng); extra = rand(200, rng)
    spec = {'A': dict(F1=(cons_full, cons_full), F2=(other, other), F3=(rand(150, rng), '')), 'B': dict(F1=(full, mut(cons_full, 0.02, rng)), F2=(rand(200, rng), mut(other, 0.03, rng)), F4=(extra, extra))}
    for G, fams in spec.items():       # representative of B_F1 lacks 12 bp that its copy consensus carries (the MacSat03.V1.L06 pattern)
        D = os.path.join(d, 'defs', G); os.makedirs(D); defs[G] = D
        def wt(name, cols, rows):
            with open(os.path.join(D, name), 'w', newline='') as fh: w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(cols); [w.writerow(r) for r in rows]
        wt('families.tsv', ['family', 'confident_bp', 'representative', 'sequence_type', 'n_arrays'], [[f'{G}_{f}', 1000, f'{G}_SAT{i}|C01', 'complex', 1] for i, f in enumerate(fams)])
        wt('subfamilies.tsv', ['subfamily', 'family', 'representative', 'confident_bp'], []); wt('letters.tsv', ['letter', 'subfamily', 'family', 'representative', 'confident_bp'], [])
        wt('support.tsv', ['array_id', 'monomer_class', 'sequence'], [])
        open(os.path.join(D, 'family_representatives.fa'), 'w').write(''.join(f'>{G}_{f}\n{v[0]}\n' for f, v in fams.items())); open(os.path.join(D, 'letters_book.fa'), 'w').write('')
        open(os.path.join(D, 'cons.fa'), 'w').write(''.join(f'>{G}_{f} level=family copies=100\n{v[1]}\n' for f, v in fams.items() if v[1]))
        with contextlib.redirect_stdout(io.StringIO()): x.cmd_export(argparse.Namespace(genome=G, defs=D, dest=os.path.join(gen, G), species='', consensus=os.path.join(D, 'cons.fa')))
    lib = os.path.join(d, 'lib')
    for G in 'AB': upd(lib, gen, G)
    with contextlib.redirect_stdout(io.StringIO()): x.cmd_consensus(argparse.Namespace(lib=lib, genomes_dir=gen))
    C = {(r['id_a'], r['id_b']): r for r in rd(os.path.join(lib, 'edges_consensus.tsv'))}; UA = rd(os.path.join(gen, 'A', 'units.tsv')); st = {r['local_id']: r for r in rd(os.path.join(gen, 'A', 'units_consensus_status.tsv'))}
    e = C.get(('A_F1', 'B_F1'), {})
    pos = e.get('source') == 'representative_edge' and float(e.get('identity_consensus') or 0) > float(e.get('identity') or 100) and e.get('representation_agreement') in ('same_type', 'consensus_closer') \
        and UA[0]['representation'] == 'representative' and UA[0]['canon_strand'] in '+-' and len(rd(os.path.join(gen, 'A', 'units_consensus.tsv'))) == 2
    only = C.get(('A_F2', 'B_F2'), {}).get('source') == 'consensus_only_candidate' and C[('A_F2', 'B_F2')]['representation_agreement'] == 'consensus_only'
    G_ = {r['local_id']: r['global_id'] for r in rd(os.path.join(lib, 'global_ids.tsv'))}
    neg = st['A_F3']['consensus_status'] == 'NOT_TESTED' and G_['A_F2'] != G_['B_F2'] and not any('F4' in k[1] or 'F3' in k[0] for k in C)
    ok('X08 XS2 / PR1 both representations', pos and only and neg, f"POS- representative edge with consensus evidence beside it (identity {e.get('identity')} -> consensus {e.get('identity_consensus')}; {e.get('representation_agreement')}): {pos}; "
       f'consensus-only candidate listed: {only}; NEG- no consensus = NOT_TESTED, a consensus-only pair gives no shared global id, unrelated units no row: {neg}')


def x09(d):
    S = dict(BASE); lib = os.path.join(d, 'lib'); os.makedirs(lib); rng = random.Random(9)
    P, N = x.planted_set(31337, reps=2); sig = hashlib.md5(repr((P, N)).encode()).hexdigest(); P30, N30 = x.planted_set(31337, reps=2, L=30)
    same = sig == '79a9c6006be6dfee8a289631d45f1f09' and all(len(a) == 30 for _, _, a, _ in P30) and all(len(a) == 30 and len(b) == 30 for _, a, b in N30)
    V = x.validation_by_stratum(S); rows = x.method_validation_rows(S); sets = {r['set'] for r in rows}
    strat = set(V) == {('collinear', 'long'), ('standard', 'long'), ('collinear', 'short'), ('standard', 'short')} and len(sets) == 3 and V[('standard', 'long')] == 'FAILED_VALIDATION' and V[('collinear', 'long')] == 'VALIDATED'
    fams = {}; hp = os.path.join(d, 'sat_profiles_heldout_T.tsv.gz')
    for i in range(12): fams[f'T_L{i}'] = rand(225, rng)
    for i in range(12): fams[f'T_S{i}'] = rand(30, rng)
    with gzip.open(hp, 'wt', encoding='utf-8', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(['genome', 'level', 'unit_id', 'set', 'monomer_id', 'array_id', 'chrom', 'sequence'])
        for f, s in fams.items():
            for j in range(4): w.writerow(['T', 'family', f, 'existing', f'{f}_m{j}', f'{f}_arr{j % 2}', 'chr1', rot(mut(s, 0.05, rng), rng.randrange(len(s)))])
    x.wr(os.path.join(lib, 'global_ids.tsv'), x.GCOLS, [dict(global_id=f'SATF{i:06d}', genome='T', local_id=f, level='family', successor='') for i, f in enumerate(fams)])
    with contextlib.redirect_stdout(io.StringIO()): x.cmd_validate(argparse.Namespace(lib=lib, heldout=[hp], per_family=4))
    H = rd(os.path.join(lib, 'xsp_method_validation_heldout.tsv')); summ = {(r['stratum'], r['control']): r['note'].split(' (')[0] for r in H if r['kind'] == 'summary'}
    pos = summ[('mid', 'SUMMARY edge_type_collinear')] == 'method_validation = VALIDATED' and any(r['stratum'] == 'short' and r['kind'] == 'POS' for r in H) and summ[('long', 'SUMMARY edge_type_collinear')] == 'method_validation = PROVISIONAL'
    defs = {r['metric']: r for r in rd(os.path.join(lib, 'xsp_metric_definitions.tsv'))}
    import evidence_status as ES
    cell = ES.validate_cells([('a', 10, 10), ('b', 7, 10)], [('n', 0, 20)])['validation'] == 'FAILED_VALIDATION' and ES.validate_cells([('a', 10, 10), ('b', 8, 10)], [('n', 1, 20)])['validation'] == 'VALIDATED'
    ok('X09 XS6 definitions, strata, held-out copy controls', same and strat and pos and cell and 'kendall_tau' in defs and 'NOT TESTED' in defs['kendall_tau']['definition'],
       f"225-bp planted sets unchanged, 30-bp sets made: {same}; validation per stratum {dict((k[0] + '/' + k[1], v) for k, v in V.items())}: {strat}; held-out: mid {summ[('mid', 'SUMMARY edge_type_collinear')]}, "
       f"short {summ[('short', 'SUMMARY edge_type_collinear')]}, long (no pairs) PROVISIONAL: {pos}; NEG- one failing cell fails the method: {cell}")


def x10(d):
    import test_xsp_stress as ts
    rows = ts.three_genomes(random.Random(606)); g = os.path.join(d, 'g')
    for G in 'ABC': ts.write_genome(g, G, rows[G])
    with contextlib.redirect_stdout(io.StringIO()): x.cmd_order_audit(argparse.Namespace(genomes_dir=g, work=os.path.join(d, 'w'), out=os.path.join(d, 'o'), genomes=None, max_orders=24, keep=False))
    R = rd(os.path.join(d, 'o', 'order_audit.tsv')); s = rd(os.path.join(d, 'o', 'order_audit_summary.tsv'))[0]
    ok('X10 XS2 order audit', {r['local_id'] for r in R} == {'A_ch', 'B_ch', 'C_ch'} and s['orders_tested'] == '6' and s['families'] == '63',
       f"POS- order-dependent families {sorted(r['local_id'] for r in R)} (the planted chain); NEG- the {int(s['families']) - len(R)} shared and private families do not move; {s['orders_tested']} orders")


def x11(d):
    rng = random.Random(11); g = os.path.join(d, 'g'); lib = os.path.join(d, 'lib'); s = rand(225, rng); prof = os.path.join(d, 'prof'); os.makedirs(prof)
    wg(g, 'A', [U('A', 'A_f', s), U('A', 'A_p', rand(225, rng))]); wg(g, 'B', [U('B', 'B_f', rot(mut(s, 0.05, rng), 50))])
    for G in 'AB': upd(lib, g, G)
    for G, uid in (('A', 'A_f'), ('B', 'B_f'), ('A', 'A_p')):
        with gzip.open(os.path.join(prof, f'sat_profiles_copies_{G}.tsv.gz'), 'at', encoding='utf-8', newline='') as fh:
            w = csv.writer(fh, delimiter='\t', lineterminator='\n')
            if uid != 'A_p': w.writerow(['genome', 'level', 'unit_id', 'set', 'monomer_id', 'array_id', 'chrom', 'monomer_class', 'copy_bp', 'strand_vs_rep', 'rotation_bp', 'n_equivalent_rotations', 'phase_source'])
            for j in range(8): w.writerow([G, 'family', uid, 'existing', f'{uid}_m{j}', f'{uid}_arr', 'chr1', 'C01', 225, '+', j * 3, 1, 'sequence_only'])
    with contextlib.redirect_stdout(io.StringIO()): x.cmd_copy_links(argparse.Namespace(lib=lib, profiles=prof, per_unit=5, between_only=True))
    R = rd(os.path.join(lib, 'copy_links.tsv'))
    ok('X11 XS3 sparse copy links', len(R) == 10 and {r['unit'] for r in R} == {'A_f', 'B_f'} and all(r['unit_shift_bp_signed'] != '' and r['copy_phase_source'] == 'sequence_only' for r in R),
       f'POS- 5 copies per unit of the linked pair with unit-level shift {R[0]["unit_shift_bp_signed"] if R else ""}; NEG- the copies of the unlinked family A_p are not written: {len(R)} rows')


def x12(d):
    """JOINT_REPEAT_CROSSWALK_v1: synthetic units of the three classes in four genomes"""
    rng = random.Random(12); g = os.path.join(d, 'g'); lib = os.path.join(d, 'lib'); sat = rand(225, rng); te = rand(900, rng); em = rand(140, rng); satte = te[300:500]; arr = rand(120, rng)
    for G in 'ABCD': wg(g, G, ([U(G, f'{G}_sat', mut(sat, 0.04, rng))] if G != 'D' else []) + [U(G, f'{G}_p', rand(225, rng))] + ([U(G, 'A_fromTE', satte), U(G, 'A_5S', arr)] if G == 'A' else []))
    for G in 'ABCD': upd(lib, g, G)
    ent = os.path.join(d, 'ent.tsv'); rows = []
    for G in 'ABC':
        rows.append(['TE', G, f'{G}_TE1', 'family', '', mut(te, 0.05, rng), 'pooled TE library', 'v1']); rows.append(['E_MODULE', G, f'{G}_E1', 'family', '', mut(em, 0.03, rng), 'E library', 'v0'])
    rows.append(['TE', 'A', 'A_TE2', 'family', '', rand(700, rng), 'pooled TE library', 'v1']); rows.append(['E_MODULE', 'B', 'B_E2', 'family', '', rand(140, rng), 'E library', 'v0'])
    rows.append(['E_MODULE', 'A', 'A_E1.a', 'subfamily', 'A_E1', mut(em, 0.02, rng), 'E library', 'v0'])
    with open(ent, 'w', newline='') as fh: w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(['entity_class', 'genome', 'original_id', 'rank', 'parent', 'sequence', 'source_library', 'source_version']); [w.writerow(r) for r in rows]
    srcs = os.path.join(d, 'src.tsv'); ga = os.path.join(d, 'ga.tsv'); open(ga, 'w').write('genome\tfamily\nA\tA_5S\n')
    with open(srcs, 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(['entity_class', 'genome', 'path', 'version', 'screened', 'sensitivity_documented'])
        for G in 'ABC': w.writerow(['TE', G, ent, 'v1', 'yes', 'yes' if G != 'C' else 'no']); w.writerow(['E_MODULE', G, ent, 'v0', 'yes', 'no'])
        w.writerow(['TE', 'D', os.path.join(d, 'absent_TE_library.fa'), '', 'no', 'no'])
    out = os.path.join(d, 'joint'); before = open(os.path.join(lib, 'global_ids.tsv'), 'rb').read()
    with contextlib.redirect_stdout(io.StringIO()): x.cmd_joint(argparse.Namespace(lib=lib, out=out, entities=[ent], sources=srcs, gene_arrays=ga, order=None))
    X = rd(os.path.join(out, 'JOINT_REPEAT_FAMILY_CROSSWALK.tsv')); M = rd(os.path.join(out, 'JOINT_REPEAT_FAMILY_MATRIX.tsv')); L = rd(os.path.join(out, 'JOINT_CLASS_LINKS.tsv')); SM = rd(os.path.join(out, 'SOURCE_MANIFEST.tsv'))
    mem = {(r['entity_class'], r['original_id']): r['joint_id'] for r in X if not r['match_original_id']}
    te1 = next(r for r in M if r['entity_class'] == 'TE' and 'A_TE1' in r['A_source_ids']); te2 = next(r for r in M if r['entity_class'] == 'TE' and 'A_TE2' in r['A_source_ids']); e2 = next(r for r in M if 'B_E2' in r['B_source_ids'])
    pos = mem[('TE', 'A_TE1')] == mem[('TE', 'B_TE1')] == mem[('TE', 'C_TE1')] and mem[('TE', 'A_TE1')].startswith('TEJ') and mem[('E_MODULE', 'A_E1')] == mem[('E_MODULE', 'C_E1')] and mem[('E_MODULE', 'A_E1')].startswith('EMJ') \
        and mem[('SATDNA', 'A_sat')] == mem[('SATDNA', 'C_sat')] and mem[('SATDNA', 'A_sat')].startswith('SATF') and te1['A'] == te1['B'] == 'PRESENT' and any(r['rank'] == 'subfamily' and r['parent_joint_id'] == mem[('E_MODULE', 'A_E1')] for r in M)
    link = [r for r in L if r['original_id'] == 'A_fromTE']
    sep = len(link) >= 1 and all(r['match_entity_class'] == 'TE' and r['relation'] == 'sequence_similarity_across_classes' for r in link) and mem[('SATDNA', 'A_fromTE')].startswith('SATF') \
        and open(os.path.join(lib, 'global_ids.tsv'), 'rb').read() == before and len({mem[('SATDNA', 'A_sat')], mem[('TE', 'A_TE1')], mem[('E_MODULE', 'A_E1')]}) == 3
    neg = te2['B'] == 'NOT_DETECTED_WITHIN_SCOPE' and te2['C'] == 'UNCERTAIN' and te2['D'] == 'NOT_ASSESSED' and e2['A'] == 'UNCERTAIN' and any(m['status'] == 'MISSING' and m['genome'] == 'D' for m in SM) \
        and ('GENE_ARRAY', 'A_5S') in mem and not any(r['entity_class'] == 'SATDNA' and 'A_5S' in r.get('A_source_ids', '') for r in M) and not any(r['original_id'] == 'A_p' for r in L)
    files = all(os.path.exists(os.path.join(out, f)) for f in ('JOINT_REPEAT_LIBRARY.fa', 'JOINT_REPEAT_ALIAS_PARENT.tsv', 'JOINT_REPEAT_LIBRARY_README.md', 'JOINT_MATRIX_TE.tsv', 'JOINT_MATRIX_E_MODULE.tsv', 'JOINT_MATRIX_SATDNA.tsv'))
    rdme = open(os.path.join(out, 'JOINT_REPEAT_LIBRARY_README.md'), encoding='utf-8').read(); rule = '| TE | (95, 0.9) | (90, 0.8) | (80, 0.8)' in rdme and '| SATDNA | (95, 0.9) | (85, 0.8) | (75, 0.7)' in rdme
    ok('X12 joint typed crosswalk (satellite, E module, TE)', pos and sep and neg and files and rule, f'POS- one joint id per class across genomes, each in its own namespace, subfamily nested: {pos}; a satellite family cut from a TE gets a typed link '
       f'({len(link)} rows) and keeps its SATF id, the satellite library is byte-identical: {sep}; NEG- absence statuses (screened with / without documented sensitivity, no source), missing source MISSING, gene array apart, private family no link: {neg}; '
       f'outputs {files}; one rule per class in the README {rule}')


def main():
    only = set(sys.argv[1:]); root = tempfile.mkdtemp(prefix='test_xspc_')
    try:
        for fn in (x01, x02, x03, x04, x05, x06, x07, x08, x09, x10, x11, x12):
            if only and fn.__name__ not in only: continue
            d = os.path.join(root, fn.__name__); os.makedirs(d); fn(d)
    finally: shutil.rmtree(root, ignore_errors=True)
    n = sum(1 for _, c in RES if c); print(f'test_xsp_closure: {n}/{len(RES)} PASS'); sys.exit(0 if n == len(RES) else 1)


if __name__ == '__main__':
    main()
