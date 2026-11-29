#!/usr/bin/env python3
"""rejoin_layers.py (SatChain v5.0; NEW; docs/SPEC_fork_evidence_layers_v5.0.md section 5, 'Rejoin'): the two ways of the chain meet again
as TWO LIBRARIES (satDNA families; E elements) and ONE COORDINATE TABLE of feature layers that the architecture layer and the locus
table read. The layers are complementary descriptions of the same coordinates: OVERLAP IS EXPECTED AND KEPT.
Nothing is decided here; no label is made or changed; sources are joined by coordinate only (never by a family name or an old id).

feature_layers_<G>.tsv   one row per feature occurrence. layer / source / id in its library:
  monomer_run      catalogue runs (cat59/59_catalogue_<G>.tsv)                         satDNA library: family
  class_segment    class segments with their evidence label (fork/<G>/evidence_segments.tsv; fallback, said aloud:
                   route_segments.tsv with evidence_label = not_computed)              satDNA library: family of the class (when the definitions exist)
  motif_tract      the EXACT (motif)n tracts of the direct scan (fork/<G>/e_tracts.tsv; e_seed_tracts.py). NOT the seeds: a seed is a
                   region the scan must read and can be a whole class segment (review finding 2). The seeds are not a layer of this
                   table; they stay in fork/<G>/e_seeds.tsv.                           E library: <G>_M_<motif>
  E_element        E element copies of the compound scan (<G>_element_copies.tsv)      E library: <G>_E_<motif>_<hash>
  compound_block   blocks of the compound scan (<G>_compounds.tsv; ALL blocks, feature_class = compound | interrupted (motif)n |
                   plain (motif)n | not_classified ...)                                E library: its elements, or the motif
  compound_module  tested block x element spans (epath/library/E_modules_tested.tsv, feature_class E_module_span) and recurring
                   junctions that passed the module guard of the scan (<G>_module_boundaries.tsv, feature_class recurring_junction)
  interruption     step-59e interruptions between runs (cat59/59e_interruptions_<G>.tsv), when present
  gap              assembly gaps (the genome's gap BED). A row with N: feature_class assembly_gap. A zero-length row keeps
                   start0 = end (bp 0): feature_class contig_join_zero_length, or zero_length_row_at_chromosome_start for a 0-0 row
                   (2026-11-29; before, it was written as 1 bp; --joins-as-1bp gives the old rows)
  Columns: the shared key (genome, set, array_id, monomer_class, chrom, start0, end), layer, feature_id, bp, strand, feature_class, library,
  library_id, evidence_label (the feature's OWN label: a segment's label, a run's family label), evidence_label_overlap (labels of the
  class segments under the feature, '<label>:<union bp>;...'), status, motif, unit_bp, size_bin_legacy_v49, size_bin_design, source,
  source_row (row number of the feature in its SOURCE FILE, 1 = first data row), detail.
interval_labels_<G>.tsv  the genome cut at every feature boundary; one row per interval that carries >= 1 feature, with every layer
  present, the labels, library ids, motifs; neighbouring intervals with the same content are one row.
library_manifest.tsv     both libraries, read the same way from their own MANIFEST.tsv: file, rows, md5 (recomputed), version.
sources.tsv              every source per genome: state (present / fallback / absent / present_outside_run_root), md5 at the time of the
                         rejoin, rows in the file, rows in scope, rows written. A missing optional source is a row with state 'absent' and
                         BLANK counts, never zeros. A call for some genomes keeps the rows of the other genomes when the scope is the same.
rejoin_params.json       scope and paths of the call (read by gate grejoin), peak memory.

MEMORY (review finding 4): the sources are read one row at a time and spooled per chromosome (<out>/_spool_<G>/); one chromosome is
then sorted, joined and written at a time, so the peak is one chromosome of features, not a genome.

usage: rejoin_layers.py [--genomes G ...] [--run <root>] [--out <dir>] [--cat <dir>] [--fork-root <dir>] [--seeds-root <dir>] [--compounds <dir>]
                        [--elib <dir>] [--labels <dir>] [--defs <dir>] [--chrom C ...] [--region chrom:start-end ...]
       (defaults under the run root: run/cat59, fork, fork, epath/compounds, epath/library, satlib_labels, settings defs_final, rejoin)"""
import argparse, collections, csv, json, os, shutil, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sc5
import layers_common as LC
import checkpoint as CK          # v5.0 checkpoint (2026-11-27): unit = genome; --fresh = start again
TAB = '\t'
LAYERS = ['monomer_run', 'class_segment', 'motif_tract', 'E_element', 'compound_block', 'compound_module', 'interruption', 'gap']
FC = LC.KEY + ['layer', 'feature_id', 'bp', 'strand', 'feature_class', 'library', 'library_id', 'evidence_label', 'evidence_label_overlap', 'status', 'motif', 'unit_bp', 'size_bin_legacy_v49',
               'size_bin_design', 'source', 'source_row', 'detail',
               'evidence_label_promoted', 'promotion_state']      # round F1c (2026-11-29): the PROMOTED view carried beside the observed one (added at the end; no column above changed)
IC = ['genome', 'chrom', 'start0', 'end', 'bp', 'n_layers', 'layers', 'n_features', 'evidence_labels', 'satDNA_library_ids', 'motifs', 'E_library_ids', 'module_ids', 'feature_classes', 'array_ids',
      'evidence_labels_promoted']      # round F1c
# PROMOTED VIEW (round F1c; author: failed or unvalidated evidence is never promoted; an observation is never erased). This stage decides nothing, so the
# observed columns stay what they were (evidence_label, feature_class, status) and two columns are ADDED for the readers downstream:
#   evidence_label_promoted   class_segment: the promoted label of the class (satlib_labels/<G>/class_labels.tsv; LC.promoted_label_fallback when the class has
#                             no row there); monomer_run: the promoted label of the family (families_labelled.tsv), else of the dominant class
#   promotion_state           E_element / compound_module (tested span): promotion_state of its E-library entry (PROMOTED = library of record);
#                             compound_block: promoted_class of the calibrated catalogue (CONFIRMED | NOT_PROMOTED; NOT_PROMOTED when the block is not in it)
# Reports and consumers that state a result use these two columns; gate gpromote checks them against the gated sources (stage rejoin runs after gpromote).
NOCLASS = 'not_classified (motif with < 3 interruptions in the scan)'
# ---- zero-length rows of the gap BED (2026-11-29; F0 inventory, decision HOR10 context). Before, such a row was written as a 1-bp gap
# (end = start + 1), so the gap layer held one base per contig join that is not an N. Now the row keeps start = end (bp 0) and its
# feature_class says what it is; rows with N keep feature_class assembly_gap. The meaning of the rows is that of code/gaps.py (lane F3).
# Way back: --joins-as-1bp (or JOINS_AS_1BP = True) writes the old 1-bp rows with feature_class assembly_gap.
GAP_JOIN = 'contig_join_zero_length'; GAP_START_ROW = 'zero_length_row_at_chromosome_start'; JOINS_AS_1BP = False


def lgkey(c):
    d = ''.join(x for x in c.rsplit('LG', 1)[-1] if x.isdigit())
    return (0, int(d), c) if 'LG' in c and d else (1, 0, c)


def stream(path):
    """rows of a table one at a time (comment lines skipped); nothing when the file is missing"""
    if not path or not os.path.exists(path): return
    with open(path, encoding='utf-8', newline='') as fh:
        yield from csv.DictReader((l for l in fh if not l.startswith('#')), delimiter=TAB)


def intervals(G, feats):
    """sweep over the features of ONE chromosome -> rows of interval_labels"""
    ev = []
    for i, f in enumerate(feats):
        if f['end'] > f['start0']: ev.append((f['start0'], 1, i)); ev.append((f['end'], 0, i))
    ev.sort(); active = set(); prev = None; cur = None; k = 0; out = []
    while k < len(ev):
        pos = ev[k][0]
        if active and prev is not None and pos > prev:
            A = [feats[i] for i in active]
            sig = (tuple(l for l in LAYERS if any(f['layer'] == l for f in A)),
                   tuple(sorted({x for f in A if f['layer'] in ('class_segment', 'monomer_run') for x in f['evidence_label'].split(';') if x})),
                   tuple(sorted({f['library_id'] for f in A if f['library'] == 'satDNA' and f['library_id']})),
                   tuple(sorted({f['motif'] for f in A if f['motif']})),
                   tuple(sorted({x for f in A if f['layer'] in ('E_element', 'compound_block') and f['library_id'] for x in f['library_id'].split(';') if '_E_' in x})),
                   tuple(sorted({f['library_id'] for f in A if f['layer'] == 'compound_module' and f['library_id']})),
                   tuple(sorted({f"{f['layer']}:{f['feature_class']}" for f in A if f['feature_class']})),
                   tuple(sorted({x for f in A for x in str(f['array_id']).split(';') if x and not x.startswith('...')})),
                   tuple(sorted({f.get('evidence_label_promoted') for f in A if f['layer'] in ('class_segment', 'monomer_run') and f.get('evidence_label_promoted')})))
            if cur and cur['sig'] == sig and cur['end'] == prev: cur['end'] = pos; cur['ids'] |= active
            else: cur = dict(sig=sig, start0=prev, end=pos, ids=set(active)); out.append(cur)
        while k < len(ev) and ev[k][0] == pos:
            if ev[k][1]: active.add(ev[k][2])
            else: active.discard(ev[k][2])
            k += 1
        prev = pos
    J = lambda v: ';'.join(v); ch = feats[0]['chrom'] if feats else ''
    return [dict(genome=G, chrom=ch, start0=c['start0'], end=c['end'], bp=c['end'] - c['start0'], n_layers=len(c['sig'][0]), layers=J(c['sig'][0]), n_features=len(c['ids']), evidence_labels=J(c['sig'][1]),
                 satDNA_library_ids=J(c['sig'][2]), motifs=J(c['sig'][3]), E_library_ids=J(c['sig'][4]), module_ids=J(c['sig'][5]), feature_classes=J(c['sig'][6]), array_ids=J(c['sig'][7]), evidence_labels_promoted=J(c['sig'][8])) for c in out]


class Spool:
    """feature rows spooled to one file per chromosome (rows are written as they come; at most `cap` rows wait in memory)"""
    def __init__(self, d, cap=100000):
        self.d = d; self.buf = collections.defaultdict(list); self.n = 0; self.cap = cap; self.chroms = set()
        shutil.rmtree(d, ignore_errors=True); os.makedirs(d)

    def path(self, ch): return os.path.join(self.d, ''.join(c if c.isalnum() or c in '._-' else '_' for c in ch) + '.tsv')

    def add(self, r):
        self.buf[r['chrom']].append(TAB.join('' if r.get(c) is None else str(r.get(c)) for c in FC)); self.n += 1; self.chroms.add(r['chrom'])
        if self.n >= self.cap: self.flush()

    def flush(self):
        for ch, L in self.buf.items():
            with open(self.path(ch), 'a', encoding='utf-8', newline='\n') as fh: fh.write('\n'.join(L) + '\n')
        self.buf.clear(); self.n = 0

    def read(self, ch):
        with open(self.path(ch), encoding='utf-8') as fh:
            for l in fh:
                f = l.rstrip('\n').split(TAB); r = dict(zip(FC, f)); r['start0'] = int(r['start0']); r['end'] = int(r['end']); yield r


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--genomes', nargs='*'); ap.add_argument('--run', default=''); ap.add_argument('--out', default='')
    for k in ('cat', 'fork-root', 'seeds-root', 'compounds', 'elib', 'labels', 'defs'): ap.add_argument('--' + k, default='')
    ap.add_argument('--joins-as-1bp', action='store_true', help='old behaviour: a zero-length row of the gap BED is written as a 1-bp assembly_gap row')
    global JOINS_AS_1BP
    CK.add_args(ap); LC.add_scope_args(ap); a = ap.parse_args(); JOINS_AS_1BP = JOINS_AS_1BP or a.joins_as_1bp; R = LC.norm(a.run or sc5.run_root()); GEN = a.genomes or sc5.genomes(); scope = LC.Scope(a.chrom, a.region); t00 = time.time()
    OUT = a.out or f'{R}/rejoin'; CAT = a.cat or f'{R}/run/cat59'; FR = a.fork_root or f'{R}/fork'; SR = a.seeds_root or FR; CP = a.compounds or f'{R}/epath/compounds'; EL = a.elib or f'{R}/epath/library'
    LB = a.labels or f'{R}/satlib_labels'
    try: DF = a.defs or sc5.path('defs_final')
    except KeyError: DF = ''
    os.makedirs(OUT, exist_ok=True); SRC = LC.Sources(R); MAN = []; TIMES = {}
    print(f'rejoin: scope {scope.text()}; out {OUT}', flush=True)
    # ---- E library (joint)
    elib = LC.rd(os.path.join(EL, 'E_library.tsv')); SRC.add('all', 'E library', os.path.join(EL, 'E_library.tsv'), rows_in_file=len(elib), note='' if elib else 'library_id of the E-path layers stays blank')
    e_id = {(r['genome'], r['scan_name']): r['library_id'] for r in elib if r['entry_type'] == 'E_element'}; e_st = {r['library_id']: r for r in elib}
    # v5.0 checkpoint (2026-11-27): UNIT = genome (4-8 min each genome-wide). When a genome's two tables are written, their md5, its rows of
    # sources.tsv and its time are saved (<out>/_checkpoint/rejoin.jsonl); a restart skips that genome when both tables are still on disk
    # with the saved md5. Params = code md5, arguments, scope, size/date of every source file of every genome. Deterministic: same bytes.
    def _inputs(G):
        P_ = lambda nm: os.path.join(CP, f'{G}_{nm}.tsv')
        ps = [os.path.join(LB, G, 'class_labels.tsv'), os.path.join(LB, G, 'families_labelled.tsv'), os.path.join(DF, G, 'classes_families.tsv') if DF else '',
              os.path.join(FR, G, 'evidence_segments.tsv'), os.path.join(FR, G, 'evidence_classes.tsv'), os.path.join(FR, G, 'route_segments.tsv'), os.path.join(FR, G, 'route_classes.tsv'),
              os.path.join(CAT, f'59_catalogue_{G}.tsv'), os.path.join(SR, G, 'e_tracts.tsv'), os.path.join(SR, G, 'e_seeds.tsv'), P_('element_copies'), P_('compounds'), P_('module_boundaries'),
              os.path.join(CP, 'catalogue', 'catalogue_all.tsv'), os.path.join(EL, 'E_modules_tested.tsv'), os.path.join(EL, 'E_library.tsv'), os.path.join(CAT, f'59e_interruptions_{G}.tsv')]
        try: ps.append(sc5.gaps(G))
        except KeyError: pass
        return {LC.norm(p): (CK.stat_of(p) if p and os.path.exists(p) else 'absent') for p in ps if p}
    _here = os.path.dirname(os.path.abspath(__file__))
    CPR = CK.Checkpoint(OUT, 'rejoin', dict(step='rejoin_layers', scope=scope.text(), args={k: v for k, v in vars(a).items() if k != 'fresh'}, inputs={G: _inputs(G) for G in GEN},
                                            code={f: CK.md5_of(os.path.join(_here, f)) for f in ('rejoin_layers.py', 'layers_common.py', 'checkpoint.py', 'sc5.py')}), fresh=True if a.fresh else None)
    for G in GEN:
        if CPR.done(G):
            v = CPR.get(G)
            if all(os.path.exists(p) and LC.md5(p) == m for p, m in v['files'].items()):
                SRC.rows.extend(v['sources']); TIMES[G] = v['seconds']
                print(f'{G}: taken from the checkpoint (both tables on disk with the saved md5): {v["summary"]}', flush=True); continue
            print(f'{G}: checkpoint entry not used: a table is missing or changed since; the genome is done again', flush=True)
        n_src0 = len(SRC.rows)
        t0 = time.time(); SP = Spool(os.path.join(OUT, f'_spool_{G}')); NW = collections.Counter()
        def add(layer, fid, chrom, s, e, scope_end=None, **kw):
            s, e = int(s), int(e)
            if not scope.has(chrom, s, e if scope_end is None else scope_end): return False      # scope_end: a zero-length row is tested as the 1-bp point it sits on (same rule as gate grejoin)
            r = dict(genome=G, layer=layer, feature_id=fid, chrom=chrom, start0=s, end=e, bp=e - s); r.update(kw); SP.add(r); return True
        # ---- class labels and families
        state, ECL = LC.load_classes(os.path.join(FR, G), G)
        fam_of = {}; fam_lab = {}; cls_plab = {}; fam_plab = {}      # round F1c: the promoted labels of satlib_labels, carried beside the observed ones
        plab = lambda k, lab: cls_plab[k] if k in cls_plab else LC.promoted_label_fallback(lab)
        pl = os.path.join(LB, G, 'class_labels.tsv'); pfl = os.path.join(LB, G, 'families_labelled.tsv'); pcf = os.path.join(DF, G, 'classes_families.tsv') if DF else ''
        if os.path.exists(pl):
            for r in stream(pl):
                fam_of[(r['set'], r['array_id'], r['monomer_class'])] = r['family']
                if r.get('evidence_label_promoted'): cls_plab[(r['set'], r['array_id'], r['monomer_class'])] = r['evidence_label_promoted']
            for r in stream(pfl):
                fam_lab[r['family']] = r['evidence_label']
                if r.get('evidence_label_promoted'): fam_plab[r['family']] = r['evidence_label_promoted']
            SRC.add(G, 'satDNA library: families_labelled', pfl, rows_in_file=len(fam_lab)); SRC.add(G, 'satDNA library: class_labels', pl, rows_in_file=len(fam_of))
        else:
            SRC.add(G, 'satDNA library: families_labelled', pfl, note='stage satlib_labels not run: a run has no family evidence label (class label used when the class is found)')
            if pcf and os.path.exists(pcf):
                for r in stream(pcf): fam_of[(r['set'], r['array_id'], r['monomer_class'])] = r['family']
                SRC.add(G, 'definitions: classes_families (class -> family)', pcf, rows_in_file=len(fam_of))
            else: SRC.add(G, 'definitions: classes_families (class -> family)', pcf, note='class segments carry no family id')
        # ---- class segments (streamed)
        _, segs = LC.iter_segments(os.path.join(FR, G), G); n = nf = 0
        for r in segs:
            nf += 1; k = (r['set'], r['array_id'], r['monomer_class']); pm = r.get('primitive_motif') or ''
            n += add('class_segment', r.get('segment_id') or f"{G}_CSEG{r['file_row']:07d}", r['chrom'], r['start0'], r['end'], set=r['set'], array_id=r['array_id'], monomer_class=r['monomer_class'], library='satDNA',
                     library_id=fam_of.get(k, ''), evidence_label=r['evidence_label'], evidence_label_promoted=plab(k, r['evidence_label']), motif=pm if len(pm) <= 12 else '', unit_bp=r.get('unit_bp', ''),
                     size_bin_legacy_v49=r.get('size_bin_legacy_v49', ''), size_bin_design=r.get('size_bin_design', ''), source='evidence_segments' if state == 'evidence' else 'route_segments (fallback)', source_row=r['file_row'],
                     detail=f"primitive_period_bp={r.get('primitive_period_bp', '')}" + (f";n_classes={r['n_classes']}" if r.get('n_classes') else '') + (f";label_reason={r['label_reason']}" if r.get('label_reason') else ''))
        ps = os.path.join(FR, G, 'evidence_segments.tsv' if state == 'evidence' else 'route_segments.tsv')
        if state != 'evidence': SRC.add(G, 'evidence_segments', os.path.join(FR, G, 'evidence_segments.tsv'), layer='class_segment', state='absent', note='fork_evidence.py not run; fallback row below')
        SRC.add(G, 'evidence_segments' if state == 'evidence' else 'route_segments (fallback for evidence_segments; rows with copies)', ps, layer='class_segment', rows_in_file=nf, rows_in_scope=n, rows_written=n,
                state=None if state == 'evidence' else 'fallback', note='' if state == 'evidence' else f'evidence_label = {LC.NOT_COMPUTED}')
        # ---- catalogue runs
        pc = os.path.join(CAT, f'59_catalogue_{G}.tsv'); n = nf = 0
        for i, r in enumerate(stream(pc), 1):
            nf += 1; fam = r.get('family') or r.get('family_v46', ''); aid = (r.get('array_id') or '').split('~')[0]; st = r.get('source', '')
            ev = ECL.get((st, aid, r.get('dominant_class', '')))
            if fam in fam_lab: lab, how = fam_lab[fam], 'family (satlib_labels)'; labp = fam_plab.get(fam) or LC.promoted_label_fallback(lab)
            elif ev: lab, how = ev['evidence_label'], 'dominant class of the run'; labp = plab((st, aid, r.get('dominant_class', '')), lab)
            else: lab, how = '', 'no label: family not in the labelled library and class not in the evidence table'; labp = ''
            bl, bd = (ev.get('size_bin_legacy_v49', ''), ev.get('size_bin_design', '')) if ev else LC.size_bins(r.get('unit_bp'))
            n += add('monomer_run', r['run_id'], r['chrom'], r['start0'], r['end'], set=st, array_id=aid, monomer_class=r.get('dominant_class', ''), feature_class=r.get('element_class', ''), library='satDNA', library_id=fam,
                     evidence_label=lab, evidence_label_promoted=labp, unit_bp=r.get('unit_bp', ''), size_bin_legacy_v49=bl, size_bin_design=bd, source='59_catalogue', source_row=i,
                     detail=f"tier={r.get('tier', '')};n_conf={r.get('n_conf', '')};label_source={how};size_bin_basis={'primitive period of the dominant class' if ev else 'catalogue unit_bp'}")
        SRC.add(G, '59_catalogue', pc, layer='monomer_run', rows_in_file=nf, rows_in_scope=n, rows_written=n, note='' if os.path.exists(pc) else 'catalogue stage not run: no monomer_run rows')
        # ---- motif tracts = the exact tracts of the direct scan (never the seeds)
        pt = os.path.join(SR, G, 'e_tracts.tsv'); n = nf = 0
        for i, r in enumerate(stream(pt), 1):
            nf += 1; bl, bd = LC.size_bins(r['period_bp'])
            n += add('motif_tract', r['tract_id'], r['chrom'], r['start0'], r['end'], set=r['set'], array_id=r['array_id'], monomer_class=r['monomer_class'], strand=r['strand'], feature_class='exact_tract', library='E',
                     library_id=f"{G}_M_{r['motif']}", motif=r['motif'], unit_bp=r['period_bp'], size_bin_legacy_v49=bl, size_bin_design=bd, source='e_tracts', source_row=i,
                     detail=f"context={r['context']};seed_id={r['seed_id']}" + (';cut_by_window_border' if r['at_window_edge'] == 'yes' else ''))
        SRC.add(G, 'e_tracts (exact tracts of the direct scan)', pt, layer='motif_tract', rows_in_file=nf, rows_in_scope=n, rows_written=n, note='' if os.path.exists(pt) else 'stage e_seeds not run: no motif_tract rows')
        pse = os.path.join(SR, G, 'e_seeds.tsv')
        SRC.add(G, 'e_seeds (regions to read; NOT a layer of the feature table)', pse, rows_in_file=LC.nrows(pse) if os.path.exists(pse) else '', note='a seed is not a tract: it gives no bp of motif')
        # ---- E path: element copies, blocks, modules, junctions
        P = lambda nm: os.path.join(CP, f'{G}_{nm}.tsv'); pcat = os.path.join(CP, 'catalogue', 'catalogue_all.tsv')
        cls = {}; pcls = {}; have_cat = os.path.exists(pcat)
        for r in stream(pcat): cls[(r['genome'], r['motif'], r['block'])] = r['class']; pcls[(r['genome'], r['motif'], r['block'])] = r.get('promoted_class') or 'NOT_PROMOTED'      # round F1c: promoted_class carried beside the class
        n = nf = 0
        # e_measures.py (2026-11-27): the three E-line statuses as layer attributes (status field), when the E library carries them:
        # e_recurrence of the family; module_recurrence and module_periodicity of the copy's block x element unit (E_modules_tested.tsv)
        unit_st = {(r['E_scan_name'], r['block']): r for r in stream(os.path.join(EL, 'E_modules_tested.tsv')) if r['genome'] == G and r.get('module_recurrence_status')}
        def e3(L_, u_):
            if not L_.get('e_recurrence_status'): return ''
            return (f";e_recurrence={L_['e_recurrence_status']};module_recurrence={(u_ or {}).get('module_recurrence_status', 'NOT_TESTED')}"
                    f";module_periodicity={(u_ or {}).get('module_periodicity_status', 'NOT_TESTED')}")
        for i, r in enumerate(stream(P('element_copies')), 1):
            nf += 1; lid = e_id.get((G, r['element']), ''); L = e_st.get(lid, {})
            n += add('E_element', f"{r['element']}|{r['chrom']}:{r['start0']}", r['chrom'], r['start0'], r['end'], strand=r['flank_strand'], feature_class=L.get('status_scan', ''), library='E', library_id=lid, motif=r['motif'],
                     status=f"scan={L.get('status_scan', 'not in the E library')};calibrated={L.get('status_calibrated', 'not in the E library')}" + e3(L, unit_st.get((r['element'], r['block']))), promotion_state=L.get('promotion_state', ''), source='element_copies', source_row=i,
                     detail=f"scan_name={r['element']};block={r['block']};divergence_pct={r['divergence_pct']}")
        SRC.add(G, 'compound scan: element_copies', P('element_copies'), layer='E_element', rows_in_file=nf, rows_in_scope=n, rows_written=n, note='' if os.path.exists(P('element_copies')) else 'stage e_scan not run: no E_element rows')
        n = nf = 0
        for i, r in enumerate(stream(P('compounds')), 1):
            nf += 1; ids = [e_id.get((G, f"{G}_{r['motif']}_{x}"), '') for x in r['compound_type'].split('+') if x]
            n += add('compound_block', f"{G}_{r['motif']}_b{r['block']}", r['chrom'], r['start0'], r['end'], feature_class=r['class'] or NOCLASS, library='E', library_id=';'.join(x for x in ids if x) or f"{G}_M_{r['motif']}", motif=r['motif'],
                     status=('calibrated=' + cls.get((G, r['motif'], r['block']), 'not_in_catalogue' if r['class'] == 'compound' else 'not_a_compound_block')) if have_cat else 'calibrated=not_calibrated',
                     promotion_state=pcls.get((G, r['motif'], r['block']), 'NOT_PROMOTED'), source='compounds', source_row=i, detail=f"tracts={r['tracts']};point_changes={r['point_changes']};short_interruptions={r['short_interruptions']};modules={r['modules']};compound_type={r['compound_type']}")
        SRC.add(G, 'compound scan: compounds (blocks)', P('compounds'), layer='compound_block', rows_in_file=nf, rows_in_scope=n, rows_written=n, note='' if os.path.exists(P('compounds')) else 'stage e_scan not run: no compound_block rows')
        n = nf = 0; pm = os.path.join(EL, 'E_modules_tested.tsv')
        for i, r in enumerate(stream(pm), 1):
            if r['genome'] != G: continue
            nf += 1
            n += add('compound_module', r['module_id'], r['chrom'], r['start0'], r['end'], feature_class='E_module_span', library='E', library_id=r['E_library_id'].replace('_E_', '_CM_', 1), motif=r['motif'],
                     status=f"test={r['test_result']}" + (f";reason={r['reason']}" if r['reason'] else '') + (f";e_recurrence={r['e_recurrence_status']};module_recurrence={r['module_recurrence_status']};module_periodicity={r['module_periodicity_status']}"
                                                                                                         if r.get('module_recurrence_status') else ''),
                     promotion_state=e_st.get(r['E_library_id'].replace('_E_', '_CM_', 1), {}).get('promotion_state', ''), source='E_modules_tested', source_row=i,
                     detail=f"E={r['E_library_id']};copies={r['copies']};module_period_bp={r['module_period_bp']};q_BH_genome={r['q_BH_genome']};shift_robust_share={r['shift_robust_share']};block={r['block']}")
        SRC.add(G, 'E library: E_modules_tested', pm, layer='compound_module', rows_in_file=nf, rows_in_scope=n, rows_written=n, note='rows of this genome' if os.path.exists(pm) else 'stage e_library not run: no tested module spans')
        n = nf = 0
        for i, r in enumerate(stream(P('module_boundaries')), 1):
            nf += 1
            n += add('compound_module', f"{r['junction_group']}|{r['chrom']}:{r['start0']}", r['chrom'], r['start0'], r['end'], feature_class='recurring_junction', library='', library_id='', motif=r['motif'],
                     status=f"copies_in_group={r['copies_in_group']}", source='module_boundaries', source_row=i, detail=f"junction_group={r['junction_group']};block={r['block']};inverted_match={r['inverted_match']}")
        SRC.add(G, 'compound scan: module_boundaries (recurring junctions)', P('module_boundaries'), layer='compound_module', rows_in_file=nf, rows_in_scope=n, rows_written=n,
                note='not an E library entry (no id); ' + ('' if os.path.exists(P('module_boundaries')) else 'stage e_scan not run'))
        # ---- interruptions (59e), gaps
        pi = os.path.join(CAT, f'59e_interruptions_{G}.tsv'); n = nf = 0
        for i, r in enumerate(stream(pi), 1):
            nf += 1
            n += add('interruption', f"{G}_INT_{r['chrom']}:{r['start0']}-{r['end']}", r['chrom'], r['start0'], r['end'], array_id=r.get('array_left', ''), feature_class=r.get('class', ''), library='satDNA', library_id=r.get('family', ''),
                     source='59e_interruptions', source_row=i, detail=f"run_left={r.get('run_left', '')};run_right={r.get('run_right', '')};array_relation={r.get('array_relation', '')};TE_frac={r.get('TE_frac', '')};top_TE_label={r.get('top_TE_label', '')}")
        SRC.add(G, '59e_interruptions', pi, layer='interruption', rows_in_file=nf, rows_in_scope=n, rows_written=n, note='' if os.path.exists(pi) else 'optional: no interruption rows')
        try: pg = sc5.gaps(G)
        except KeyError: pg = ''
        n = ng = 0
        if pg and os.path.exists(pg):
            for i, l in enumerate(open(pg, encoding='utf-8'), 1):
                f = l.rstrip('\n').split('\t')
                if len(f) >= 3 and f[1].strip().isdigit():
                    ng += 1; gs, ge = int(f[1]), int(f[2])
                    if ge > gs or JOINS_AS_1BP: n += add('gap', f'{G}_GAP_{f[0]}:{f[1]}', f[0], gs, max(ge, gs + 1), feature_class='assembly_gap', source='gap BED', source_row=i)
                    else:               # a zero-length row carries no N base: it stays zero-length and says what it is (code/gaps.py: a 0-0 row is the chromosome start, any other one a contig join)
                        n += add('gap', f'{G}_GAP_{f[0]}:{f[1]}', f[0], gs, gs, scope_end=gs + 1, feature_class=GAP_START_ROW if gs == 0 else GAP_JOIN, source='gap BED', source_row=i, detail='zero_length=yes;N_bp=0')
        SRC.add(G, 'assembly gaps (gap BED)', pg, layer='gap', rows_in_file=ng, rows_in_scope=n, rows_written=n, note='' if pg and os.path.exists(pg) else 'no gap BED configured for this genome: no gap rows')
        SP.flush()
        # ---- one chromosome at a time: sort, labels of the class segments under each feature, intervals
        pF, pI = os.path.join(OUT, f'feature_layers_{G}.tsv'), os.path.join(OUT, f'interval_labels_{G}.tsv'); c = collections.Counter(); nI = tot = multi = 0
        head = [f'feature_layers_{G}.tsv (rejoin_layers.py): one row per feature occurrence; layers overlap by design; motif_tract = exact tracts, never seeds; scope: {scope.text()}',
                f'evidence tables: {state}' + ('' if state == 'evidence' else f' (evidence_label = {LC.NOT_COMPUTED})') + '; a layer without rows: see sources.tsv (state absent is not zero)']
        with open(pF, 'w', encoding='utf-8', newline='\n') as fF, open(pI, 'w', encoding='utf-8', newline='\n') as fI:
            for h in head: fF.write('# ' + h + '\n')
            fF.write(TAB.join(FC) + '\n')
            fI.write(f'# interval_labels_{G}.tsv (rejoin_layers.py): the genome cut at every feature boundary; every layer present per interval; scope: {scope.text()}\n' + TAB.join(IC) + '\n')
            for ch in sorted(SP.chroms, key=lgkey):
                F = list(SP.read(ch)); segidx = LC.Index()
                for f in F:
                    if f['layer'] == 'class_segment': segidx.add(ch, f['start0'], f['end'], f['evidence_label'])
                segidx.finish()
                for f in F:
                    by = collections.defaultdict(list)
                    for s, e, lab in segidx.q(ch, f['start0'], f['end']): by[lab].append((max(s, f['start0']), min(e, f['end'])))
                    f['evidence_label_overlap'] = ';'.join(f'{k}:{v}' for k, v in sorted(((k, LC.union_bp(v)) for k, v in by.items()), key=lambda kv: (-kv[1], kv[0])))
                F.sort(key=lambda f: (f['start0'], f['end'], LAYERS.index(f['layer']), f['feature_id']))
                for f in F: fF.write(TAB.join(str(f.get(k, '')) for k in FC) + '\n'); c[f['layer']] += 1
                for r in intervals(G, F):
                    fI.write(TAB.join(str(r[k]) for k in IC) + '\n'); nI += 1; tot += r['bp']; multi += r['bp'] if r['n_layers'] >= 2 else 0
        shutil.rmtree(SP.d, ignore_errors=True); TIMES[G] = round(time.time() - t0)
        summ = f'{sum(c.values())} feature rows (' + ', '.join(f'{l} {c[l]}' for l in LAYERS) + f'); {nI} intervals, {tot} bp with a feature, {multi} bp with >= 2 layers'
        print(f'{G}: {summ}; {TIMES[G]} s; peak memory so far {LC.peak_mb()} MB', flush=True)
        CPR.save(G, dict(files={pF: LC.md5(pF), pI: LC.md5(pI)}, sources=SRC.rows[n_src0:], seconds=TIMES[G], summary=summ))
    # ---- the two libraries, read the same way: each has its own MANIFEST.tsv (layers_common.MANIFEST_COLS); the md5 is recomputed here
    for lib, d, stage in (('satDNA', LB, 'satlib_labels'), ('E', EL, 'e_library')):
        pm = os.path.join(d, 'MANIFEST.tsv')
        if not os.path.exists(pm):
            MAN.append(dict(library=lib, file='MANIFEST.tsv', path=LC.norm(pm), state='absent', rows='', md5='', md5_in_own_manifest='', md5_check='', version='', source_stage=stage)); continue
        for r in LC.rd(pm):
            p = os.path.join(d, r['file']); ex = os.path.exists(p); m = LC.md5(p) if ex else ''
            MAN.append(dict(library=lib, file=r['file'], path=LC.norm(p), state='present' if ex else 'absent', rows=r['rows'], md5=m, md5_in_own_manifest=r['md5'],
                            md5_check=('match' if m == r['md5'] else 'MISMATCH') if ex else '', version=r.get('version', ''), source_stage=r.get('source_stage', '')))
    LC.wr(os.path.join(OUT, 'library_manifest.tsv'), ['library', 'file', 'path', 'state', 'rows', 'md5', 'md5_in_own_manifest', 'md5_check', 'version', 'source_stage'], MAN)
    # a call for some genomes keeps the source rows of the others when the scope is the same (review finding 20); otherwise it says so
    pp = os.path.join(OUT, 'rejoin_params.json'); old = json.load(open(pp, encoding='utf-8')) if os.path.exists(pp) else {}; kept = []
    if old and old.get('scope') == scope.text():
        kept = [r for r in LC.rd(os.path.join(OUT, 'sources.tsv')) if r['genome'] not in GEN and r['genome'] != 'all']
        if kept: print(f'sources.tsv: rows of {sorted({r["genome"] for r in kept})} kept from the earlier call (same scope)', flush=True)
    elif old and set(old.get('genomes', [])) - set(GEN): print(f'NOTE: the earlier rejoin of {sorted(set(old["genomes"]) - set(GEN))} had another scope ({old.get("scope")}): its rows in sources.tsv are NOT kept; rerun those genomes', flush=True)
    SRC.rows = kept + SRC.rows; SRC.write(os.path.join(OUT, 'sources.tsv'))
    json.dump(dict(genomes=sorted({r['genome'] for r in kept}) + GEN, chrom=a.chrom, region=a.region, scope=scope.text(), run=R, out=LC.norm(OUT), cat=LC.norm(CAT), fork_root=LC.norm(FR), seeds_root=LC.norm(SR), compounds=LC.norm(CP),
                   elib=LC.norm(EL), labels=LC.norm(LB), defs=LC.norm(DF), seconds_per_genome=TIMES, peak_memory_mb=LC.peak_mb()), open(pp, 'w', encoding='utf-8'), indent=1)
    CPR.finish()
    bad = [r for r in MAN if r['md5_check'] == 'MISMATCH']
    # the tables are written first on purpose: a mismatch can then be inspected; the exit code stops the driver
    if bad: print('!! library files differ from their MANIFEST.tsv: ' + ', '.join(r['file'] for r in bad), flush=True); sys.exit(3)
    print(f'-> {OUT}: feature_layers_<G>.tsv, interval_labels_<G>.tsv, library_manifest.tsv, sources.tsv; {round(time.time() - t00)} s; peak memory {LC.peak_mb()} MB', flush=True)


if __name__ == '__main__':
    main()
