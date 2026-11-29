#!/usr/bin/env python3
"""run_family_tables.py (SatChain v5.0; NEW 2026-11-29; decisions CR2, CR5, CR6, CR7 and the addendum 'bidirectional run x satDNA
composition'): the run x satDNA-family crosswalk and the tables that follow from it, in BOTH directions, from ONE set of reconciled
intersections. Author, 2026-11-28: "We do by run but then by satDNA inside of the run. We need both."
Nothing is decided here and no reporting priority is used: every table is a count with its counting unit and its denominator.

SOURCE OF TRUTH  rejoin/feature_layers_<G>.tsv (coordinates only; 0-based, half-open), the .fai and the gap BED.
  run             a row of layer monomer_run (catalogue run of record)
  family in a run the class segments (layer class_segment) under the run, by their family (library_id); a base can carry two families
                  (multi-label bp are counted once in the union of the run and reported). A run with NO class segment that has a
                  family takes the family of the catalogue run for its whole length (assignment_source catalogue_run_family).
  N               bp of the gap BED. run_nonN_bp = run bp minus its bp on N (the primary denominator, decision CR3); run_total_bp kept.
                  A zero-length contig join inside a run is counted (n_joins_inside; meaning of the rows: code/gaps.py, read only).

TABLES per genome (<out>/<G>/)
  run_satDNA_links.tsv              one row per run x family: union bp, raw (summed) bp, non-N bp, both fractions of the run, the share
                                    of the family's genome-wide union that lies in this run, multi-label bp, copies
  satDNA_by_run_summary.tsv         VIEW A, one row per family: runs, arrays, chromosomes, copies, raw / union / non-N bp, % of the
                                    non-N genome and of the assembly, share of the eligible runs
  run_composition_summary.tsv       VIEW B, one row per run (every run, also without a family): composition vector, dominant and minor
                                    families, unassigned bp, nested motif tracts / E copies / module spans, E scan state
  run_feature_profiles.tsv          VIEW C, run x family x nested feature (motif tract by motif, E copy by E family, module span by
                                    support class, compound block): relation to the family segments, count, raw and union bp
  overlap_audit.tsv                 reconciliation: links against the summaries, layer x layer intersections, features outside every
                                    run, runs on N or over a join, duplicated rows, segments crossing a run border (state OK / FLAG / INFO)
  satDNA_E_instances.tsv            CR2: every E copy ONCE with its parent runs, families, module spans (cross-object incidence is a
                                    column, never a second row)
  satDNA_E_family_locus_counts.tsv  CR2: run x E family: copies, raw and union bp, share of the run's E copies
  satDNA_E_composition_by_locus.tsv CR2: one row per run, zeros included, with E_state: not_scanned (E layer absent) /
                                    no_E_detected / E_detected; a zero is never a validated absence (scan_power_status NOT_TESTED)
  satDNA_E_composition_by_family.tsv CR2: per catalogue family: equal-locus statistics and the abundance-weighted rate, side by side
  satDNA_E_overlaps.tsv             CR2: E union bp inside each other layer
  satDNA_E_order_profiles.tsv       CR2: neighbouring E copies inside a run (pair, strands, spacing): a description, NOT_TESTED
  candidate_module_spans.tsv        CR7: EVERY tested module span and recurring junction with its span_class (supported_module_span /
                                    candidate_module_span / recurring_junction), test result, reason, statuses, runs, families, E copies
  module_span_counts.tsv            CR7: spans, raw and union bp per span_class, and the bp candidates share with supported spans
  DONE.json                         written last (inputs with md5); a genome whose DONE.json matches its inputs is skipped (--fresh redoes it)
Evidence statuses are carried as they stand in the layer (vocabulary of evidence_status.py); a status that the layer does not give
is NOT_TESTED. Copies: n_copies of fork/<G>/evidence_segments.tsv when present (a segment crossing a run border is counted whole and
flagged); for the catalogue fallback the n_conf of the run.
usage: run_family_tables.py [--genomes G ...] [--run <root>] [--rejoin <dir>] [--fork-root <dir>] [--out <dir>] [--fai <path {g}>] [--gaps <path {g}>] [--fresh]
       (defaults under the run root: rejoin, fork, run_family; .fai and gap BED from the genome config)"""
import argparse, bisect, collections, csv, json, os, statistics, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sc5
import layers_common as LC
import gaps as GAPS                                    # lane F3 module, read only: the meaning of gap and join rows
from satdna_report import merge, intersect, subtract, bp, depth_bp, read_fai, read_bed, pct, NO_SUPPORT
csv.field_size_limit(1 << 30)
TAB = '\t'
NT = 'NOT_TESTED'
NESTED = ('motif_tract', 'E_element', 'compound_module', 'compound_block')
SPAN_SUP, SPAN_CAND, SPAN_JUN = 'supported_module_span', 'candidate_module_span', 'recurring_junction'
FILES = ['run_satDNA_links.tsv', 'satDNA_by_run_summary.tsv', 'run_composition_summary.tsv', 'run_feature_profiles.tsv', 'overlap_audit.tsv', 'satDNA_E_instances.tsv', 'satDNA_E_family_locus_counts.tsv',
         'satDNA_E_composition_by_locus.tsv', 'satDNA_E_composition_by_family.tsv', 'satDNA_E_overlaps.tsv', 'satDNA_E_order_profiles.tsv', 'candidate_module_spans.tsv', 'module_span_counts.tsv']


class Ix:
    """features of one layer on one chromosome, queried by overlap"""
    def __init__(self, rows):
        self.r = sorted(rows, key=lambda r: (r['s'], r['e'], r['id'])); self.st = [r['s'] for r in self.r]; self.mx = max((r['e'] - r['s'] for r in self.r), default=0)

    def q(self, a, b):
        if b <= a: return []
        return [r for r in self.r[bisect.bisect_left(self.st, a - self.mx):bisect.bisect_left(self.st, b)] if r['e'] > a and r['e'] > r['s']]


def span_class(r):
    if r['fc'] == 'recurring_junction': return SPAN_JUN
    return SPAN_SUP if r['status'].split(';')[0] == 'test=module_support' else SPAN_CAND


def stat_of(text, key, default=NT):
    for x in text.split(';'):
        if x.startswith(key + '='): return x[len(key) + 1:]
    return default


def chroms(path):
    """the rejoin table one chromosome at a time -> (chrom, {layer: [row]})"""
    cur = None; by = None; ix = None
    with open(path, encoding='utf-8', newline='') as fh:
        for l in fh:
            if l.startswith('#'): continue
            f = l.rstrip('\n').rstrip('\r').split(TAB)
            if ix is None:
                ix = {c: i for i, c in enumerate(f)}; g = lambda f, c: f[ix[c]] if c in ix and ix[c] < len(f) else ''
                continue
            ch = g(f, 'chrom')
            if ch != cur:
                if cur is not None: yield cur, by
                cur = ch; by = collections.defaultdict(list)
            by[g(f, 'layer')].append(dict(id=g(f, 'feature_id'), s=int(g(f, 'start0')), e=int(g(f, 'end')), lib=g(f, 'library_id'), fc=g(f, 'feature_class'), status=g(f, 'status'), motif=g(f, 'motif'), strand=g(f, 'strand'),
                                          array=g(f, 'array_id'), label=g(f, 'evidence_label'), detail=g(f, 'detail'), unit=g(f, 'unit_bp')))
    if cur is not None: yield cur, by


def one_genome(G, P, OUT, fresh):
    t0 = time.time(); D = os.path.join(OUT, G); os.makedirs(D, exist_ok=True); pdone = os.path.join(D, 'DONE.json'); pfe = P['layers']
    if not os.path.exists(pfe): sys.exit(f'!! {pfe}: the rejoin feature table is the required input (stage rejoin)')
    ins = {k: (LC.md5(v) if v and os.path.isfile(v) else 'absent') for k, v in P.items()}; ins['code'] = LC.md5(os.path.abspath(__file__))
    if not fresh and os.path.exists(pdone):
        try: old = json.load(open(pdone, encoding='utf-8'))
        except Exception: old = {}
        if old.get('inputs_md5') == ins and all(os.path.exists(os.path.join(D, f)) for f in FILES): print(f'{G}: taken from the checkpoint (inputs and code unchanged, {len(FILES)} tables on disk)', flush=True); return old.get('summary', {})
    if os.path.exists(pdone): os.remove(pdone)
    lens = read_fai(P['fai']); GL = sum(lens.values())
    if P['gaps'] and os.path.exists(P['gaps']):
        NIV, _ = read_bed(P['gaps'], lens); NB = sum(bp(v) for v in NIV.values()); GJ = GAPS.Gaps(P['gaps'])
    else: NIV = {}; NB = None; GJ = None
    GN = GL - NB if NB is not None else None; DEN = 'assembly_without_N' if GN else 'assembly'
    absent = set()
    for r in LC.rd(P['sources']) if P['sources'] and os.path.exists(P['sources']) else []:
        if r.get('genome') in (G, 'all') and r.get('layer') and r['state'] == 'absent': absent.add(r['layer'])
    for r in LC.rd(P['sources']) if P['sources'] and os.path.exists(P['sources']) else []:
        if r.get('genome') in (G, 'all') and r.get('layer') and r['state'] != 'absent': absent.discard(r['layer'])
    ncop = {}
    if P['segments'] and os.path.exists(P['segments']):
        with open(P['segments'], encoding='utf-8', newline='') as fh:
            for r in csv.DictReader((l for l in fh if not l.startswith('#')), delimiter=TAB):
                if r.get('segment_id') and (r.get('n_copies') or '').isdigit(): ncop[r['segment_id']] = int(r['n_copies'])
    copies_basis = 'n_copies of evidence_segments.tsv (a segment crossing the run border counted whole)' if ncop else ''
    LINKS = []; RUNS = []; PROF = collections.defaultdict(lambda: [0, 0, []]); AUD = []; EINST = []; ELOC = []; EFL = []; EORD = collections.defaultdict(list); SPANS = []
    FAM = collections.defaultdict(lambda: dict(runs=set(), arrays=set(), chroms=set(), copies=0, copies_known=False, raw=0, sumrun=0, union=0, nonN=0, perrun=[]))
    LAYU = collections.Counter(); PAIRS = collections.Counter(); OUTSIDE = collections.defaultdict(lambda: [0, 0]); EOV = collections.defaultdict(lambda: [0, 0]); SC = collections.defaultdict(lambda: [0, 0, 0, 0]); cand_sup = 0
    ETOT = [0, 0, 0]; dup = collections.Counter(); nseg_cross = 0; e_scanned = 'E_element' not in absent
    def audit(check, scope, id_, value, bound, state, note): AUD.append(dict(genome=G, check=check, scope=scope, id=id_, value=value, expected_or_bound=bound, state=state, note=note))
    for ch, by in chroms(pfe):
        if ch not in lens: audit('chromosome_in_fai', 'chromosome', ch, sum(len(v) for v in by.values()), '', 'FLAG', 'features on a chromosome that is not in the .fai: not counted'); continue
        CL = lens[ch]; gp = NIV.get(ch, [])
        for lay, rows in by.items():
            for r in rows: r['s'] = max(0, r['s']); r['e'] = min(r['e'], CL)
            seen = collections.Counter((r['s'], r['e'], r['lib'], r['motif']) for r in rows if r['e'] > r['s']); dup[lay] += sum(n - 1 for n in seen.values() if n > 1)
        IX = {lay: Ix(by.get(lay, [])) for lay in ('monomer_run', 'class_segment') + NESTED}
        runs = IX['monomer_run'].r; runs_u = merge((r['s'], r['e']) for r in runs)
        U = {lay: merge((r['s'], r['e']) for r in by.get(lay, [])) for lay in ('monomer_run', 'class_segment') + NESTED}
        for lay, m in U.items(): LAYU[lay] += bp(m)
        lays = list(U)
        for i, a in enumerate(lays):
            for b in lays[i + 1:]: PAIRS[(a, b)] += bp(intersect(U[a], U[b]))
        for lay in ('class_segment',) + NESTED:
            for r in by.get(lay, []):
                if r['e'] > r['s'] and not bp(intersect([(r['s'], r['e'])], runs_u)): OUTSIDE[lay][0] += 1; OUTSIDE[lay][1] += r['e'] - r['s']
        famiv = collections.defaultdict(list); eparents = collections.defaultdict(list)
        for R in runs:
            s, e = R['s'], R['e']
            if e <= s: continue
            run = [(s, e)]; nN = bp(intersect(run, gp)); tot = e - s; nonN = tot - nN; joins = sum(1 for a, b in GJ.gaps_in(ch, s, e) if a == b) if GJ else ''
            segs = IX['class_segment'].q(s, e); cov = collections.defaultdict(list); nsg = collections.Counter(); cps = collections.Counter(); labs = collections.defaultdict(set); nofam = []
            for sg in segs:
                a, b = max(s, sg['s']), min(e, sg['e'])
                if sg['s'] < s or sg['e'] > e: nseg_cross += 1
                if not sg['lib']: nofam.append((a, b)); continue
                cov[sg['lib']].append((a, b)); nsg[sg['lib']] += 1; labs[sg['lib']].add(sg['label'])
                if sg['id'] in ncop: cps[sg['lib']] += ncop[sg['id']]
            src = 'class_segments'
            if not cov and R['lib']:
                src = 'catalogue_run_family'; cov[R['lib']].append((s, e)); nc = stat_of(R['detail'], 'n_conf', '')
                if nc.isdigit(): cps[R['lib']] = int(nc)
            elif not cov: src = 'no_family'
            M = {f: merge(v) for f, v in cov.items()}; allu = merge(x for m in M.values() for x in m); au = bp(allu); auN = bp(intersect(allu, gp))
            dp = depth_bp(list(M.values())); multi = sum(n for d, n in dp.items() if d >= 2)
            if au - auN > nonN: sys.exit(f'!! {G} {R["id"]}: union of the family intervals off N ({au - auN}) above the non-N bp of the run ({nonN})')
            comp = sorted(((f, bp(m)) for f, m in M.items()), key=lambda x: (-x[1], x[0]))
            for f, m in M.items():
                u = bp(m); un = u - bp(intersect(m, gp)); raw = sum(b - a for a, b in cov[f]); others = merge(x for g_, mm in M.items() if g_ != f for x in mm)
                have_c = (src == 'class_segments' and bool(ncop)) or (src == 'catalogue_run_family' and f in cps)
                LINKS.append(dict(genome=G, chrom=ch, run_id=R['id'], array_id=R['array'], run_start0=s, run_end=e, family_id=f, assignment_source=src, n_class_segments=nsg[f] if src == 'class_segments' else '',
                                  n_monomer_copies=cps[f] if have_c else '', copies_basis=(copies_basis if src == 'class_segments' else 'n_conf of the catalogue run') if have_c else 'not available (no evidence_segments table)',
                                  within_run_family_union_bp=u, within_run_family_raw_bp=raw, within_run_family_nonN_bp=un, run_total_bp=tot, run_nonN_bp=nonN, frac_run_nonN=round(un / nonN, 6) if nonN else '',
                                  frac_run_total=round(u / tot, 6), multi_label_bp=bp(intersect(m, others)), evidence_labels=';'.join(sorted(x for x in labs[f] if x)), catalogue_family_of_run=R['lib'], is_catalogue_family='yes' if f == R['lib'] else 'no',
                                  provenance='rejoin feature_layers: class_segment x monomer_run by coordinate' if src == 'class_segments' else 'rejoin feature_layers: family of the monomer_run row (no class segment with a family under the run)'))
                F = FAM[f]; F['runs'].add(R['id']); F['arrays'].add(R['array']); F['chroms'].add(ch); F['raw'] += raw; F['sumrun'] += u; F['perrun'].append(u); famiv[f].extend(m)
                if have_c: F['copies'] += cps[f]; F['copies_known'] = True
            # nested features of the run
            nest = {}
            for lay in NESTED:
                fs = IX[lay].q(s, e); groups = collections.defaultdict(list)
                for x in fs:
                    a, b = max(s, x['s']), min(e, x['e']); key = lay if lay != 'compound_module' else span_class(x); groups[key].append((a, b))
                    hit = [f for f, m in M.items() if bp(intersect(m, [(a, b)]))]
                    if x['s'] < s or x['e'] > e: rel = 'crosses_run_border'
                    elif not hit: rel = 'outside_family_segments'
                    elif len(hit) > 1: rel = 'spans_two_or_more_families'
                    else: rel = 'inside_one_family' if bp(intersect(M[hit[0]], [(a, b)])) == b - a else 'partly_in_one_family'
                    sub = {'motif_tract': f"({x['motif']})n" if x['motif'] else x['lib'], 'E_element': x['lib'] or x['id'].split('|')[0], 'compound_module': x['lib'] or x['id'].split('|')[0], 'compound_block': x['fc']}[lay]
                    p = PROF[(ch, s, R['id'], ';'.join(sorted(hit)), key, sub, rel)]; p[0] += 1; p[1] += b - a; p[2].append((a, b))
                    if lay == 'E_element': eparents[x['id']].append(R['id'])
                nest[lay] = groups
            st = lambda key, lay: (len(nest[lay].get(key, [])), sum(b - a for a, b in nest[lay].get(key, [])), bp(merge(nest[lay].get(key, []))))
            mt, ee, ms, mc, mj, cb = st('motif_tract', 'motif_tract'), st('E_element', 'E_element'), st(SPAN_SUP, 'compound_module'), st(SPAN_CAND, 'compound_module'), st(SPAN_JUN, 'compound_module'), st('compound_block', 'compound_block')
            ecs = sorted(IX['E_element'].q(s, e), key=lambda x: (x['s'], x['e'])); efam = collections.Counter(); ebp = collections.defaultdict(list)
            for x in ecs: k = x['lib'] or x['id'].split('|')[0]; efam[k] += 1; ebp[k].append((max(s, x['s']), min(e, x['e'])))
            for k, n in sorted(efam.items()): EFL.append(dict(genome=G, chrom=ch, run_id=R['id'], array_id=R['array'], catalogue_family=R['lib'], E_library_id=k, n_copies=n, bp_raw=sum(b - a for a, b in ebp[k]), bp_union=bp(merge(ebp[k])),
                                                              proportion_of_run_E_copies=round(n / len(ecs), 6), counting_unit='E copy overlapping the run (a copy over two runs is one row per run; genome totals: satDNA_E_instances.tsv)'))
            for x, y in zip(ecs, ecs[1:]):
                EORD[(R['id'], R['lib'], x['lib'] or x['id'].split('|')[0], x['strand'] or '.', y['lib'] or y['id'].split('|')[0], y['strand'] or '.')].append(y['s'] - x['e'])
            est = 'not_scanned' if not e_scanned else ('E_detected' if ecs else 'no_E_detected')
            ELOC.append(dict(genome=G, chrom=ch, run_id=R['id'], array_id=R['array'], start0=s, end=e, catalogue_family=R['lib'], run_total_bp=tot, run_nonN_bp=nonN, E_state=est, scan_power_status=NT,
                             n_E_instances=len(ecs) if e_scanned else '', n_E_families=len(efam) if e_scanned else '', E_raw_bp=ee[1] if e_scanned else '', E_union_bp=ee[2] if e_scanned else '',
                             E_union_bp_per_nonN_bp=round(ee[2] / nonN, 6) if e_scanned and nonN else '', E_instances_per_kb_nonN=round(1000.0 * len(ecs) / nonN, 4) if e_scanned and nonN else '',
                             E_family_composition=';'.join(f'{k}:{n}' for k, n in sorted(efam.items(), key=lambda kv: (-kv[1], kv[0]))), E_bp_inside_motif_tracts=bp(intersect(merge(x for v in ebp.values() for x in v), merge(nest['motif_tract'].get('motif_tract', [])))) if e_scanned else '',
                             supported_module_spans=ms[0], candidate_module_spans=mc[0], note='' if e_scanned else 'E layer absent in the rejoin (sources.tsv): not zero'))
            RUNS.append(dict(genome=G, chrom=ch, run_id=R['id'], array_id=R['array'], start0=s, end=e, run_total_bp=tot, run_nonN_bp=nonN, run_N_bp=nN if NB is not None else '', n_joins_inside=joins, catalogue_family=R['lib'], element_class=R['fc'],
                             assignment_source=src, n_families=len(M), family_composition=';'.join(f'{f}:{n}' for f, n in comp), dominant_family=comp[0][0] if comp else '', dominant_frac_run_nonN=round((comp[0][1] - bp(intersect(M[comp[0][0]], gp))) / nonN, 6) if comp and nonN else '',
                             minor_families=';'.join(f for f, _ in comp[1:]), satDNA_union_bp=au, satDNA_union_nonN_bp=au - auN, multi_label_bp=multi, class_segment_without_family_bp=bp(merge(nofam)), unassigned_bp=tot - au, unassigned_nonN_bp=nonN - (au - auN),
                             motif_tracts=mt[0], motif_raw_bp=mt[1], motif_union_bp=mt[2], E_copies=ee[0] if e_scanned else '', E_raw_bp=ee[1] if e_scanned else '', E_union_bp=ee[2] if e_scanned else '', E_state=est,
                             supported_module_spans=ms[0], supported_module_union_bp=ms[2], candidate_module_spans=mc[0], candidate_module_raw_bp=mc[1], candidate_module_union_bp=mc[2], recurring_junctions=mj[0], compound_blocks=cb[0], compound_block_union_bp=cb[2],
                             denominator='run_nonN_bp (primary), run_total_bp (secondary)'))
            if nN: audit('run_on_N', 'run', R['id'], nN, 0, 'FLAG', 'bp of the run on N: outside run_nonN_bp')
            if joins: audit('run_over_contig_join', 'run', R['id'], joins, 0, 'FLAG', 'zero-length contig joins inside the run')
            if multi: audit('run_multi_label_bp', 'run', R['id'], multi, 0, 'FLAG', 'bp of the run that carry two or more families: once in satDNA_union_bp, once per family in the links')
            if src == 'no_family': audit('run_without_family', 'run', R['id'], tot, '', 'FLAG', 'no class segment with a family and no family on the catalogue run: no link row')
        for f, v in famiv.items(): m = merge(v); FAM[f]['union'] += bp(m); FAM[f]['nonN'] += bp(m) - bp(intersect(m, gp))
        # E copies of the chromosome, each once
        eu = U['E_element']; ETOT[0] += len([1 for x in by.get('E_element', []) if x['e'] > x['s']]); ETOT[1] += sum(x['e'] - x['s'] for x in by.get('E_element', []) if x['e'] > x['s']); ETOT[2] += bp(eu)
        for lay in ('monomer_run', 'class_segment', 'motif_tract', 'compound_block'): EOV[lay][0] += bp(intersect(eu, U[lay]))
        sup_u = merge((x['s'], x['e']) for x in by.get('compound_module', []) if span_class(x) == SPAN_SUP); cand_u = merge((x['s'], x['e']) for x in by.get('compound_module', []) if span_class(x) == SPAN_CAND)
        EOV[SPAN_SUP][0] += bp(intersect(eu, sup_u)); EOV[SPAN_CAND][0] += bp(intersect(eu, cand_u)); EOV['N'][0] += bp(intersect(eu, gp)); cand_sup += bp(intersect(sup_u, cand_u))
        for x in sorted(by.get('E_element', []), key=lambda x: (x['s'], x['e'], x['id'])):
            if x['e'] <= x['s']: continue
            a, b = x['s'], x['e']; pr = eparents.get(x['id'], []); rr = IX['monomer_run'].q(a, b); inside = any(r['s'] <= a and r['e'] >= b for r in rr)
            sp = IX['compound_module'].q(a, b)
            EINST.append(dict(genome=G, E_copy_id=x['id'], E_library_id=x['lib'], chrom=ch, start0=a, end=b, bp=b - a, strand=x['strand'], motif=x['motif'], status=x['status'], n_parent_runs=len(rr), parent_run_ids=';'.join(r['id'] for r in rr),
                              relation_to_runs='outside_runs' if not rr else ('inside_run' if inside else 'crosses_run_border'), satDNA_family_ids=';'.join(sorted({sg['lib'] for sg in IX['class_segment'].q(a, b) if sg['lib']})),
                              supported_module_span_ids=';'.join(r['id'] for r in sp if span_class(r) == SPAN_SUP), candidate_module_span_ids=';'.join(r['id'] for r in sp if span_class(r) == SPAN_CAND),
                              bp_inside_motif_tracts=bp(intersect([(a, b)], U['motif_tract'])), bp_on_N=bp(intersect([(a, b)], gp)) if NB is not None else '', counting_state='candidate E copy of the compound scan (status as given by the layer)'))
        # module spans of the chromosome, every one (CR7)
        for x in sorted(by.get('compound_module', []), key=lambda x: (x['s'], x['e'], x['id'])):
            if x['e'] <= x['s']: continue
            a, b = x['s'], x['e']; k = span_class(x); rr = IX['monomer_run'].q(a, b); es = IX['E_element'].q(a, b); efc = collections.Counter(r['lib'] or r['id'].split('|')[0] for r in es)
            others = [r for r in IX['compound_module'].q(a, b) if r is not x]; c = SC[k]; c[0] += 1; c[1] += b - a
            SPANS.append(dict(genome=G, span_id=x['id'], span_class=k, chrom=ch, start0=a, end=b, bp=b - a, bp_on_N=bp(intersect([(a, b)], gp)) if NB is not None else '', module_library_id=x['lib'], motif=x['motif'], feature_class=x['fc'],
                              test_result=stat_of(x['status'], 'test', '' if k == SPAN_JUN else NT), reason_not_promoted=stat_of(x['status'], 'reason', '') if k == SPAN_CAND else '', e_recurrence_status=stat_of(x['status'], 'e_recurrence'),
                              module_recurrence_status=stat_of(x['status'], 'module_recurrence'), module_periodicity_status=stat_of(x['status'], 'module_periodicity'), status_text=x['status'], n_runs=len(rr), run_ids=';'.join(r['id'] for r in rr),
                              array_ids=';'.join(sorted({r['array'] for r in rr if r['array']})), catalogue_families=';'.join(sorted({r['lib'] for r in rr if r['lib']})),
                              satDNA_family_ids=';'.join(sorted({sg['lib'] for sg in IX['class_segment'].q(a, b) if sg['lib']})), n_E_copies=len(es), E_copy_ids=';'.join(r['id'] for r in es), E_composition=';'.join(f'{f}:{n}' for f, n in sorted(efc.items())),
                              overlapping_supported_span_ids=';'.join(r['id'] for r in others if span_class(r) == SPAN_SUP), overlapping_candidate_span_ids=';'.join(r['id'] for r in others if span_class(r) == SPAN_CAND),
                              cross_species_status=NT, detail=x['detail']))
        for k in (SPAN_SUP, SPAN_CAND, SPAN_JUN):
            m = merge((x['s'], x['e']) for x in by.get('compound_module', []) if span_class(x) == k); SC[k][2] += bp(m); SC[k][3] += bp(intersect(m, gp))
    # ---- family summary (VIEW A) and the share of each family that lies in each run
    eligible = len(RUNS); FS = []; lsum = collections.Counter()
    for r in LINKS: lsum[r['family_id']] += r['within_run_family_union_bp']
    for r in LINKS: r['frac_of_family_union_in_run'] = round(r['within_run_family_union_bp'] / FAM[r['family_id']]['union'], 6) if FAM[r['family_id']]['union'] else ''
    for f, F in sorted(FAM.items(), key=lambda kv: (-kv[1]['union'], kv[0])):
        pr = sorted(F['perrun'])
        FS.append(dict(genome=G, family_id=f, n_distinct_runs=len(F['runs']), n_distinct_arrays=len(F['arrays'] - {''}), n_distinct_chromosomes=len(F['chroms']), copy_count=F['copies'] if F['copies_known'] else '', assigned_raw_bp=F['raw'],
                       sum_of_within_run_union_bp=F['sumrun'], assigned_union_bp=F['union'], assigned_union_nonN_bp=F['nonN'] if NB is not None else '', pct_nonN_genome=pct(F['nonN'], GN) if GN else '', pct_total_genome=pct(F['union'], GL),
                       headline_denominator=DEN, eligible_runs=eligible, pct_of_eligible_runs=pct(len(F['runs']), eligible), bp_per_run_min=pr[0], bp_per_run_median=statistics.median(pr), bp_per_run_max=pr[-1],
                       largest_run_share_of_family=round(pr[-1] / F['union'], 6) if F['union'] else '', assembly_bp=GL, assembly_nonN_bp=GN if GN is not None else '',
                       note='a family percentage is not an exclusive genome-composition percentage: families can share bases (multi-label bp)'))
        ok = F['sumrun'] == lsum[f]
        if F['union'] != F['sumrun']: audit('family_union_vs_sum_of_runs', 'family', f, F['sumrun'], F['union'], 'FLAG', 'sum of the per-run intersections above the genome-wide union: runs of the catalogue overlap; the union counts each base once')
        if not ok: sys.exit(f'!! {G} {f}: links do not add up to the family summary')
    audit('links_reproduce_family_summary', 'genome', G, sum(r['within_run_family_union_bp'] for r in LINKS), sum(F['sumrun'] for F in FAM.values()), 'OK' if sum(r['within_run_family_union_bp'] for r in LINKS) == sum(F['sumrun'] for F in FAM.values()) else 'FLAG', 'sum of the link rows = sum over the family rows')
    audit('links_reproduce_run_summary', 'genome', G, len({r['run_id'] for r in LINKS}), sum(1 for r in RUNS if r['n_families']), 'OK' if len({r['run_id'] for r in LINKS}) == sum(1 for r in RUNS if r['n_families']) else 'FLAG', 'runs with a link row = runs with >= 1 family')
    audit('class_segments_crossing_a_run_border', 'genome', G, nseg_cross, 0, 'FLAG' if nseg_cross else 'OK', 'segment x run pairs where the segment is not inside the run: bp clipped to the run; copies counted whole')
    for lay, n in sorted(dup.items()):
        if n: audit('duplicated_rows', 'layer', lay, n, 0, 'FLAG', 'rows with the same coordinates, library id and motif as another row of the layer: counted each time in raw bp, once in union bp')
    for lay, (n, b_) in sorted(OUTSIDE.items()): audit('features_outside_every_run', 'layer', lay, n, '', 'INFO', f'{b_} bp; these features have no parent run and enter no run table')
    for (a, b_), n in sorted(PAIRS.items()): audit('layer_pair_intersection_bp', 'layer_pair', f'{a} x {b_}', n, f'{LAYU[a]} / {LAYU[b_]}', 'INFO', 'bp in both layer unions; expected_or_bound = union bp of each layer')
    for lay in sorted(absent): audit('layer_absent_in_rejoin', 'layer', lay, '', '', 'INFO', 'source absent (sources.tsv): its counts are blank, not zero')
    # ---- E composition per catalogue family (equal-locus and abundance-weighted, side by side)
    EF = []; byf = collections.defaultdict(list)
    for r in ELOC: byf[r['catalogue_family']].append(r)
    for f, rows in sorted(byf.items(), key=lambda kv: (-len(kv[1]), kv[0])):
        sc_ = [r for r in rows if r['E_state'] != 'not_scanned']; rates = [r['E_instances_per_kb_nonN'] for r in sc_ if r['E_instances_per_kb_nonN'] != '']; vec = collections.Counter()
        for r in rows:
            for x in r['E_family_composition'].split(';'):
                if ':' in x: k, n = x.rsplit(':', 1); vec[k] += int(n)
        tn = sum(r['run_nonN_bp'] for r in sc_); tu = sum(r['E_union_bp'] for r in sc_ if r['E_union_bp'] != ''); ti = sum(r['n_E_instances'] for r in sc_ if r['n_E_instances'] != '')
        EF.append(dict(genome=G, catalogue_family=f, n_runs=len(rows), n_runs_scanned=len(sc_), n_runs_with_E=sum(1 for r in sc_ if r['E_state'] == 'E_detected'), E_state='not_scanned' if not sc_ else ('E_detected' if ti else 'no_E_detected'), scan_power_status=NT,
                       equal_locus_mean_E_per_kb_nonN=round(statistics.mean(rates), 4) if rates else '', equal_locus_median_E_per_kb_nonN=round(statistics.median(rates), 4) if rates else '', equal_locus_sd_E_per_kb_nonN=round(statistics.pstdev(rates), 4) if len(rates) > 1 else '',
                       equal_locus_min=min(rates) if rates else '', equal_locus_max=max(rates) if rates else '', abundance_weighted_E_per_kb_nonN=round(1000.0 * ti / tn, 4) if sc_ and tn else '', abundance_weighted_E_union_bp_per_nonN_bp=round(tu / tn, 6) if sc_ and tn else '',
                       sum_E_instance_incidences=ti if sc_ else '', sum_run_nonN_bp=tn, E_family_incidence_vector=';'.join(f'{k}:{n}' for k, n in sorted(vec.items(), key=lambda kv: (-kv[1], kv[0]))),
                       note='family = family of the catalogue run; incidences count a copy once per run it overlaps (unique copies: satDNA_E_instances.tsv); equal-locus and abundance-weighted values are different summaries'))
    EOVR = [dict(genome=G, layer=lay, E_union_bp_in_layer=v[0], E_union_bp=ETOT[2], pct_of_E_union=pct(v[0], ETOT[2]) if ETOT[2] else '') for lay, v in sorted(EOV.items())] if e_scanned else [dict(genome=G, layer='E_element', note='E layer absent in the rejoin: not zero')]
    if e_scanned: EOVR.insert(0, dict(genome=G, layer='E_element (the register itself)', E_union_bp_in_layer=ETOT[2], E_union_bp=ETOT[2], pct_of_E_union=100.0 if ETOT[2] else '', note=f'{ETOT[0]} copies, {ETOT[1]} bp summed over the copies, {ETOT[2]} bp covered'))
    EO = [dict(genome=G, run_id=k[0], catalogue_family=k[1], E_left=k[2], strand_left=k[3], E_right=k[4], strand_right=k[5], n_adjacent_pairs=len(v), spacing_bp_median=statistics.median(v), spacing_bp_min=min(v), spacing_bp_max=max(v), evidence_status=NT,
               note='neighbouring E copies in genome order inside the run: a description; no order test was made here') for k, v in sorted(EORD.items())]
    PR = [dict(genome=G, chrom=k[0], run_id=k[2], family_ids=k[3], feature=k[4], sub_id=k[5], relation=k[6], n_features=v[0], bp_raw=v[1], bp_union=bp(merge(v[2]))) for k, v in sorted(PROF.items())]
    MC = [dict(genome=G, span_class=k, spans=SC[k][0], bp_raw_summed=SC[k][1], bp_union=SC[k][2], covered_nonN_bp=SC[k][2] - SC[k][3] if NB is not None else '', coverage_pct_nonN=pct(SC[k][2] - SC[k][3], GN) if GN else '', pct_of_assembly=pct(SC[k][2], GL),
               headline_denominator=DEN, note={SPAN_SUP: 'tested span with module support', SPAN_CAND: f'tested span without module support: a candidate, never counted as a supported module ({cand_sup} bp shared with supported spans)',
                                               SPAN_JUN: 'recurring junction that passed the module guard of the scan'}[k]) for k in (SPAN_SUP, SPAN_CAND, SPAN_JUN)] if 'compound_module' not in absent else \
         [dict(genome=G, span_class=k, note='compound_module layer absent in the rejoin: not zero') for k in (SPAN_SUP, SPAN_CAND, SPAN_JUN)]
    head = lambda t: [f'{G}: {t} (run_family_tables.py, SatChain v5.0). Coordinates 0-based, half-open. assembly {GL} bp; N {NB if NB is not None else "not given"} bp; non-N {GN if GN is not None else "not given"} bp',
                      'counts, not a reporting choice (decision CR1 is open): no priority is used; a blank cell = input absent, never zero']
    def out(name, rows, title, cols=None):
        cols = cols or (list(rows[0]) if rows else ['genome']); p = os.path.join(D, name); LC.wr(p + '.tmp', cols, rows, head(title))
    LK = ['genome', 'chrom', 'run_id', 'array_id', 'run_start0', 'run_end', 'family_id', 'assignment_source', 'n_class_segments', 'n_monomer_copies', 'copies_basis', 'within_run_family_union_bp', 'within_run_family_raw_bp', 'within_run_family_nonN_bp',
          'run_total_bp', 'run_nonN_bp', 'frac_run_nonN', 'frac_run_total', 'frac_of_family_union_in_run', 'multi_label_bp', 'evidence_labels', 'catalogue_family_of_run', 'is_catalogue_family', 'provenance']
    corder = {c: i for i, c in enumerate(lens)}
    LINKS.sort(key=lambda r: (corder[r['chrom']], r['run_start0'], r['run_id'], -r['within_run_family_union_bp'], r['family_id']))
    out(FILES[0], LINKS, 'one row per run x satDNA family; frac_run_nonN = family non-N bp / run non-N bp; frac_of_family_union_in_run = family bp in this run / genome-wide union of the family', LK)
    out(FILES[1], FS, 'VIEW A, one row per satDNA family across runs'); out(FILES[2], RUNS, 'VIEW B, one row per catalogue run with the satDNA composition inside it')
    out(FILES[3], PR, 'VIEW C, nested features per run and family (relation of the feature to the family segments of the run)', ['genome', 'chrom', 'run_id', 'family_ids', 'feature', 'sub_id', 'relation', 'n_features', 'bp_raw', 'bp_union'])
    out(FILES[4], AUD, 'reconciliation and overlap audit', ['genome', 'check', 'scope', 'id', 'value', 'expected_or_bound', 'state', 'note'])
    out(FILES[5], EINST, 'every E copy once, with its parents', ['genome', 'E_copy_id', 'E_library_id', 'chrom', 'start0', 'end', 'bp', 'strand', 'motif', 'status', 'n_parent_runs', 'parent_run_ids', 'relation_to_runs', 'satDNA_family_ids',
                                                                     'supported_module_span_ids', 'candidate_module_span_ids', 'bp_inside_motif_tracts', 'bp_on_N', 'counting_state'])
    out(FILES[6], EFL, 'run x E family', ['genome', 'chrom', 'run_id', 'array_id', 'catalogue_family', 'E_library_id', 'n_copies', 'bp_raw', 'bp_union', 'proportion_of_run_E_copies', 'counting_unit'])
    out(FILES[7], ELOC, 'E composition per run, zeros included'); out(FILES[8], EF, 'E composition per catalogue family'); out(FILES[9], EOVR, 'E union bp inside each other layer', ['genome', 'layer', 'E_union_bp_in_layer', 'E_union_bp', 'pct_of_E_union', 'note'])
    out(FILES[10], EO, 'neighbouring E copies inside a run', ['genome', 'run_id', 'catalogue_family', 'E_left', 'strand_left', 'E_right', 'strand_right', 'n_adjacent_pairs', 'spacing_bp_median', 'spacing_bp_min', 'spacing_bp_max', 'evidence_status', 'note'])
    SPC = ['genome', 'span_id', 'span_class', 'chrom', 'start0', 'end', 'bp', 'bp_on_N', 'module_library_id', 'motif', 'feature_class', 'test_result', 'reason_not_promoted', 'e_recurrence_status', 'module_recurrence_status', 'module_periodicity_status', 'status_text',
           'n_runs', 'run_ids', 'array_ids', 'catalogue_families', 'satDNA_family_ids', 'n_E_copies', 'E_copy_ids', 'E_composition', 'overlapping_supported_span_ids', 'overlapping_candidate_span_ids', 'cross_species_status', 'detail']
    out(FILES[11], SPANS, 'every tested module span and recurring junction; a candidate span is kept and never promoted here', SPC)
    out(FILES[12], MC, 'module spans per span_class', ['genome', 'span_class', 'spans', 'bp_raw_summed', 'bp_union', 'covered_nonN_bp', 'coverage_pct_nonN', 'pct_of_assembly', 'headline_denominator', 'note'])
    for f in FILES: os.replace(os.path.join(D, f + '.tmp'), os.path.join(D, f))
    summ = dict(runs=len(RUNS), links=len(LINKS), families=len(FAM), E_copies=ETOT[0], module_spans={k: SC[k][0] for k in SC}, audit_flags=sum(1 for r in AUD if r['state'] == 'FLAG'), seconds=round(time.time() - t0))
    with open(pdone + '.tmp', 'w', encoding='utf-8') as fh: json.dump(dict(stage='run_family', genome=G, finished=time.strftime('%Y-%m-%d %H:%M:%S'), inputs={k: LC.norm(v) for k, v in P.items()}, inputs_md5=ins, files=FILES, outputs=[dict(file=f, bytes=os.path.getsize(os.path.join(D, f)), md5=LC.md5(os.path.join(D, f))) for f in FILES], summary=summ), fh, indent=1)
    os.replace(pdone + '.tmp', pdone)
    print(f'{G}: {summ["runs"]} runs, {summ["links"]} run x family links, {summ["families"]} families, {summ["E_copies"]} E copies, module spans {summ["module_spans"]}; audit rows flagged {summ["audit_flags"]}; {summ["seconds"]} s', flush=True)
    return summ


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--genomes', nargs='*'); ap.add_argument('--fresh', action='store_true')
    for k in ('run', 'rejoin', 'fork-root', 'out', 'fai', 'gaps'): ap.add_argument('--' + k, default='')
    a = ap.parse_args(); GEN = a.genomes or sc5.genomes(); R = lambda: LC.norm(a.run or sc5.run_root()); t = lambda s, G: LC.norm(str(s).replace('{g}', G)) if s else ''
    RJ = LC.norm(a.rejoin or f'{R()}/rejoin'); FR = LC.norm(a.fork_root or f'{R()}/fork'); OUT = LC.norm(a.out or f'{R()}/run_family'); os.makedirs(OUT, exist_ok=True)
    for G in GEN:
        P = dict(layers=f'{RJ}/feature_layers_{G}.tsv', sources=f'{RJ}/sources.tsv', segments=f'{FR}/{G}/evidence_segments.tsv', fai=t(a.fai, G) or sc5.fasta(G) + '.fai', gaps=t(a.gaps, G) or sc5.g(G, 'gaps', ''))
        one_genome(G, P, OUT, a.fresh)
    print(f'-> {OUT}/<G>/: ' + ', '.join(FILES), flush=True)


if __name__ == '__main__':
    main()
