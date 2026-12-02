#!/usr/bin/env python3
"""xsp_classify.py (SatChain v5.0; NEW 2026-12-02, lane L23): decision 13 as a NAMED, PROVISIONAL reading of the cross-species library
(xsp_library.py update --id-reading decision13; stage xsp_update passes settings.toml [switches] xsp_id_reading; without the argument xsp_library.py gives the tables
it gave before).

Decision 13 (coordinator, 1 Dec 2026, implemented provisionally by the author's decision of 2 Dec): collinear reading for units of 50 bp or
more, no global id for shorter units, until hard negatives and leave-one-species-out pass; a pair whose tau cannot be measured is a candidate.

  edge_class     one class per family-family edge (layer_states.RELATION). An id-giving edge needs ALL of: both units >= short_unit_bp;
                 edge_type_collinear homologous_family or closer; Kendall tau measured; the edge not flagged ambiguous; no motif identity.
  classify       the founder rule of xsp_library (founder, or more than half of the members and at least two; no chaining), applied to the
                 id-giving edges only, genomes in the order of the library; then ONE state per local family (layer_states.FAMILY).
                 An id (SATP...) is published only for a group with families of two or more genomes; a group of one genome is internal.
                 The same library gives the same ids: the groups are recomputed from the edges, never carried over.
  apply          writes the result into the rows of global_ids.tsv (columns global_id, status, and XCOLS after the existing columns); the
                 groupings under the standard and the collinear reading stay beside it unchanged (global_id_if_standard / _if_collinear).
Files of the library: family_states.tsv (one row per local family, the table every consumer reads), family_relations.tsv (one row per
family-family edge with its class). Status of every id: PROVISIONAL; validation columns say what was and was not tested.
Descriptive: an id is similarity of consensus sequences under a provisional rule; it is not a statement about ancestry or about absence."""
import collections, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import layer_states as LS

READING = 'decision13'; PREFIX = 'SATP'
XCOLS = ['family_state', 'state_reason', 'id_status', 'validation_stratum', 'planted_set', 'held_out', 'hard_negatives', 'leave_one_species_out', 'group_size', 'multiplicity']
SCOLS = ['genome', 'species', 'local_family', 'length_bp', 'family_state', 'state_reason', 'global_id'] + XCOLS[2:] + ['links_id_giving', 'links_tau_not_measurable', 'links_short_unit', 'links_ambiguous', 'links_readings_disagree', 'links_lower_tier', 'linked_families', 'id_reading']
RCOLS = ['genome_a', 'family_a', 'species_a', 'length_a', 'genome_b', 'family_b', 'species_b', 'length_b', 'comparison', 'relation_class', 'class_reason', 'edge_type', 'edge_type_collinear', 'identity', 'identity_gap_compressed', 'kendall_tau', 'ambiguous', 'length_multiple']
CNT = dict(ID_GIVING_PROVISIONAL='links_id_giving', CANDIDATE_TAU_NOT_MEASURABLE='links_tau_not_measurable', SHORT_UNIT_PAIR_UNVALIDATED='links_short_unit', AMBIGUOUS='links_ambiguous', READINGS_DISAGREE='links_readings_disagree', LOWER_TIER='links_lower_tier')


def check_reading(S):
    """True under decision 13; an unknown name stops (never silently the default)"""
    r = S.get('id_reading', '') or ''
    if r in ('', 'none'): S.pop('id_reading', None); return False
    if r != READING: sys.exit(f'!! id_reading "{r}" is unknown: "{READING}", or "none" (id_edge_reading of [xsp] alone)')
    return r == READING


def edge_class(e, S, RANK):
    """(class, reason) of a family-family edge"""
    fam = RANK['homologous_family']; std = RANK.get(e.get('edge_type', ''), 0); col = RANK.get(e.get('edge_type_collinear', ''), 0); cut = int(S.get('short_unit_bp', 50)); la, lb = int(e['length_a']), int(e['length_b'])
    tau = e.get('kendall_tau', ''); tau = '' if tau is None else str(tau).strip()
    if min(la, lb) < cut: return 'SHORT_UNIT_PAIR_UNVALIDATED', f'units of {la} and {lb} bp: at least one is shorter than {cut} bp'
    if e.get('edge_type') == 'same_motif': return 'CANDIDATE_TAU_NOT_MEASURABLE', 'same primitive motif: no alignment, tau not measured'
    if max(std, col) < fam: return 'LOWER_TIER', f'standard {e.get("edge_type", "") or "none"}, collinear {e.get("edge_type_collinear", "") or "none"}'
    if tau == '': return 'CANDIDATE_TAU_NOT_MEASURABLE', 'fewer than 4 anchors present once in each unit: Kendall tau not measurable'
    if col < fam: return 'READINGS_DISAGREE', f'standard {e.get("edge_type")}, collinear {e.get("edge_type_collinear", "") or "none"}'
    if e.get('ambiguous') == 'yes': return 'AMBIGUOUS', 'another unit of that genome links at the same tier'
    return 'ID_GIVING_PROVISIONAL', f'collinear {e.get("edge_type_collinear")}, tau {tau}'


_PC = {}
def planted_set(S):
    """the COMPLETE rule (edge_class) on the fresh planted 225-bp set -> (layer_states.VALIDATION name, text); per cell (evidence_status.validate_cells)"""
    import hashlib, json, xsp_library as X, evidence_status as ES
    key = hashlib.md5(json.dumps({k: v for k, v in sorted(S.items())}, sort_keys=True, default=str).encode()).hexdigest()
    if key in _PC: return _PC[key]
    P, N = X.planted_set(918273645, L=225); cells = {'P': collections.defaultdict(lambda: [0, 0]), 'N': collections.defaultdict(lambda: [0, 0])}
    def hit(a, b):
        v = X.pair(dict(genome='A', local_id='a', length_bp=len(a), sequence=X.canon(a)), dict(genome='B', local_id='b', length_bp=len(b), sequence=X.canon(b)), S)
        return bool(v) and edge_class(dict(v, length_a=len(a), length_b=len(b), ambiguous='no'), S, X.RANK)[0] == 'ID_GIVING_PROVISIONAL'
    for n, fam, a, b in P:
        if fam: c = cells['P'][n]; c[0] += hit(a, b); c[1] += 1
    for n, a, b in N: c = cells['N'][n]; c[0] += hit(a, b); c[1] += 1
    V = ES.validate_cells([(n, *v) for n, v in cells['P'].items()], [(n, *v) for n, v in cells['N'].items()])
    pos, neg = [sum(v[i] for v in cells['P'].values()) for i in (0, 1)], [sum(v[i] for v in cells['N'].values()) for i in (0, 1)]
    _PC[key] = ('PLANTED_SET_WITHIN_LIMITS' if V['validation'] == 'VALIDATED' else 'PLANTED_SET_OUTSIDE_LIMITS', f'joined POS- {pos[0]}/{pos[1]}, NEG- {neg[0]}/{neg[1]} ({V["text"]}); pair() and the complete rule, retrieval not part of it')
    return _PC[key]


def classify(families, edges, order, S, RANK, identity, noseq=()):
    """families = family rows of the library (genome, local_id, length_bp, confident_bp, species); edges = family-family edges (side b = the
    genome added later); order = genomes in the order of the library; identity = xsp_library.edge_identity; noseq = [(genome, family)].
    -> (state rows, relation rows)"""
    cut = int(S.get('short_unit_bp', 50)); F = {(r['genome'], r['local_id']): r for r in families}; sp = lambda k: F[k].get('species') or k[0]
    E = []; by = collections.defaultdict(list)
    for e in edges:
        c, why = edge_class(e, S, RANK); a, b = (e['genome_a'], e['id_a']), (e['genome_b'], e['id_b'])
        if a not in F or b not in F: continue
        E.append((a, b, c, why, e)); by[a].append((b, c, e)); by[b].append((a, c, e))
    group = {}; members = collections.defaultdict(list); founder = {}; amb = {}; partial = {}; pub = {}; n = 0
    for G in order:
        for k in sorted((k for k in F if k[0] == G and int(F[k]['length_bp']) >= cut), key=lambda k: (-int(float(F[k].get('confident_bp') or 0)), k[1])):
            gs = collections.defaultdict(dict)
            for o, c, e in by[k]:
                if c == 'ID_GIVING_PROVISIONAL' and (e['genome_b'], e['id_b']) == k and o in group:
                    v = (RANK[e['edge_type_collinear']], identity(e, 'identity_gap_compressed')); gs[group[o]][o] = max(gs[group[o]].get(o, (0, 0.0)), v)
            ok = []
            for g, d in gs.items():
                if founder[g] in d or (len(d) >= 2 and len(d) > S['min_link_share'] * len(members[g])): ok.append((*max(d.values()), len(d), g))
            ok.sort(key=lambda x: (-x[0], -x[1], -x[2], x[3]))
            if len(ok) > 1 and ok[1][0] == ok[0][0] and ok[0][1] - ok[1][1] < S['ambig_margin']:
                amb[k] = 'two groups as good within ambig_margin'; continue      # no group: an ambiguous family never becomes a member and never a founder
            if ok: g = ok[0][3]
            elif gs: partial[k] = 'links to members of a group that do not meet the founder rule'; continue
            else: g = k; founder[g] = k      # internal group of one genome: never published as an id
            group[k] = g; members[g].append(k)
            if g not in pub and len({m[0] for m in members[g]}) > 1: n += 1; pub[g] = f'{PREFIX}{n:06d}'
    pv, ptxt = planted_set(S); rows = []
    for k in sorted(F):
        r = F[k]; L = by[k]; c = collections.Counter(x[1] for x in L); short = int(r['length_bp']) < cut; gid = '' if short else pub.get(group.get(k), '')
        if short: st, why = 'NOT_ASSIGNED_SHORT_UNIT_UNVALIDATED', f'unit of {r["length_bp"]} bp < {cut} bp: the collinear reading failed its planted set of short units'
        elif gid: st, why = 'ASSIGNED_PROVISIONAL', f'provisional id under {READING}; {c["ID_GIVING_PROVISIONAL"]} id-giving link(s)'
        elif k in amb: st, why = 'NOT_ASSIGNED_AMBIGUOUS', amb[k]
        elif k in partial: st, why = 'NOT_ASSIGNED_UNRESOLVED', partial[k]
        elif c['ID_GIVING_PROVISIONAL']: st, why = 'NOT_ASSIGNED_UNRESOLVED', 'an id-giving link, but the partner is in another group or in none (one to many, ambiguous, or below the founder rule)'
        elif c['AMBIGUOUS']: st, why = 'NOT_ASSIGNED_AMBIGUOUS', 'its family-level links are ambiguous (another unit of that genome links at the same tier)'
        elif c['CANDIDATE_TAU_NOT_MEASURABLE']: st, why = 'CANDIDATE_TAU_NOT_MEASURABLE', f'{c["CANDIDATE_TAU_NOT_MEASURABLE"]} candidate link(s) without a measurable tau' + (f'; {c["READINGS_DISAGREE"]} more on which the readings disagree' if c['READINGS_DISAGREE'] else '')
        elif c['READINGS_DISAGREE']: st, why = 'NOT_ASSIGNED_UNRESOLVED', 'the standard reading links it at family level, the collinear reading does not'
        elif any(x[1] == 'SHORT_UNIT_PAIR_UNVALIDATED' and max(RANK.get(x[2].get('edge_type', ''), 0), RANK.get(x[2].get('edge_type_collinear', ''), 0)) >= RANK['homologous_family'] for x in L): st, why = 'NOT_ASSIGNED_UNRESOLVED', 'its only family-level partner is a short unit'
        else: st, why = 'NOT_ASSIGNED_NO_FAMILY_LEVEL_LINK', 'no family-level link found (' + (f'{c["LOWER_TIER"]} lower-tier link(s)' if c['LOWER_TIER'] else 'no link at all') + '); retrieval without validated power: not an absence'
        ms = members[group[k]] if gid else []; per = collections.Counter(m[0] for m in ms)
        rows.append(dict(genome=k[0], species=sp(k), local_family=k[1], length_bp=r['length_bp'], family_state=st, state_reason=why, global_id=gid, id_status='PROVISIONAL' if gid else '', validation_stratum='short' if short else 'long',
                         planted_set=f'{pv}: {ptxt}' if gid else '', held_out='NOT_RUN' if gid else '', hard_negatives='NOT_TESTED' if gid else '', leave_one_species_out='NOT_TESTED' if gid else '',
                         group_size=len(ms) if gid else '', multiplicity=('one family per genome' if max(per.values()) == 1 else 'more than one family of a genome: ' + ', '.join(f'{g} {v}' for g, v in sorted(per.items()) if v > 1)) if gid else '',
                         linked_families=';'.join(sorted({f'{x[0][0]}:{x[0][1]}[{x[1]}]' for x in L if x[1] != 'LOWER_TIER'})), id_reading=READING, **{v: c[q] for q, v in CNT.items()}))
    for g, f in sorted(set(noseq)):
        if (g, f) not in F: rows.append(dict(genome=g, species='', local_family=f, length_bp='', family_state='NOT_ASSIGNED_NO_SEQUENCE', state_reason='no sequence in the definitions: nothing compared', global_id='', validation_stratum='', id_reading=READING, **{v: 0 for v in CNT.values()}))
    rel = [dict(genome_a=a[0], family_a=a[1], species_a=sp(a), length_a=e['length_a'], genome_b=b[0], family_b=b[1], species_b=sp(b), length_b=e['length_b'], comparison=e.get('comparison', ''), relation_class=c, class_reason=w,
                **{x: e.get(x, '') for x in ('edge_type', 'edge_type_collinear', 'identity', 'identity_gap_compressed', 'kendall_tau', 'ambiguous', 'length_multiple')}) for a, b, c, w, e in E]
    return rows, rel


def undo(gids):
    """rows of a library written under decision 13 -> the ids of the reading that the founder rule of xsp_library carries on (id_edge_reading)"""
    for g in gids:
        if g.get('family_state', '') or g.get('id_reading', ''):
            col = 'collinear' if g.get('id_edge_reading') == 'collinear' else 'standard'; g['global_id'] = g.get('global_id_if_' + col, ''); g['status'] = g.get('status_if_' + col, '')
            for c in XCOLS + ['id_reading']: g.pop(c, None)
    return gids


def apply(gids, states):
    """write the states into the rows of global_ids.tsv (family rows; subfamilies and letters follow their family)"""
    S = {(r['genome'], r['local_family']): r for r in states}
    for g in gids:
        s = S.get((g['genome'], g['local_family']))
        if s is None or g.get('successor'): continue
        g['global_id'] = s['global_id']; g['id_reading'] = READING
        g['status'] = s['family_state'] if g['level'] == 'family' else 'under family'
        for c in XCOLS: g[c] = s.get(c, '') if g['level'] == 'family' or c == 'family_state' else ''
    return gids


def noseq_families(genomes_dir, genomes):
    out = []
    for G in genomes: out += [(G, r['local_id']) for r in LS.rd(os.path.join(genomes_dir, G, 'units_without_sequence.tsv')) if r.get('level') == 'family']
    return out
