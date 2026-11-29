#!/usr/bin/env python3
"""nonb_scan.py (SatChain v5.0, lane F6, NEW 2026-11-30; spec E_MODULE_NONB_DNA_STRUCTURE_PREDICTION_SPEC_2026-11-28.md sections 2-4, 6):
the FAST tier of the non-B lane. CLAIM TIER of every table it writes: PREDICTED SEQUENCE MOTIF (sequence motifs compatible with a
non-B class, predicted by a published rule; predicted, not confirmed; no structure, no 3D organisation, no function is claimed).

Read-only downstream of the E way: no table of another stage is changed. Inputs (all written by wired stages):
  <library>/E_library.tsv            E elements and compound modules, with promotion_state / evidence_label_promoted (stage e_measures)
  <compounds>/<G>_element_copies.tsv every genomic copy of every E element (stage e_scan)
  <compounds>/<G>_compounds.tsv      the (motif)n blocks; class compound = a block with a recurring element
  <modules>/module_inventory.tsv     observed modules with real coordinates and their homology groups (stage cmc_run; optional)
  the genome FASTA (+ .fai) and its assembly-gap BED
REPRESENTATIVES (spec 2.1; the E-library entry's promotion_state is carried beside every entity, so an unpromoted one is visible):
  E_element   (a) the reference sequence of the library entry (the scan's consensus; no genomic coordinates), (b) its representative
              instance = the genomic copy with the lowest divergence (ties: first by chromosome and position).
              The library holds no copy-derived consensus in the sense of decision PR1 for E elements (request to the coordinator).
  module      (a) the compound_module entry of the library: the ACTUAL sequence of one observed module copy (E start to the next E
              start, true intervening tract). It is VALIDATED against the genome at its instance coordinates before it is scanned; a
              sequence that differs, or an entry without coordinates, is NOT_TESTED (never a sequence joined from token labels).
              (b) per homology group of module_inventory.tsv, the full module of median length, read from the FASTA in the genome's + reading
              (the inventory's motif reading is in its own column read_on_minus_strand; every track is strand-aware or strand-free).
  compound    per genome, motif and compound type: the block of median length, read from the FASTA. Array scale: the slipped-strand
              tracks are NOT_TESTED there (the class saturates in tandem arrays), and the pairwise tracks have a length limit.
THREE VIEWS (spec 2.3): element_only; whole_module (features = the E copies inside it and the tracts between them); junction windows
around the representative instances: E-primitive tract (both edges of the E copy) and module-flank; E-E for EVERY pair of consecutive
E copies at most ee_max_gap_bp apart (rare: the scan puts a tract between two interruptions);
flanks 50 / 100 / 200 bp (setting flanks). A window never crosses an assembly gap or a contig
end: it is clipped there and the reason is written (clip_reason); a boundary inside a gap is NOT_TESTED.
A candidate that crosses a feature boundary is junction_spanning = true; its bases are split by feature in bp_by_feature and are counted
ONCE (candidate_union_bp is an interval union; the genomic tables are unions too), never attributed to one E element.
DEDUP AND CACHE (spec 2.2, 6): identical sequences are scanned once (sha1 of the sequence); every genomic occurrence keeps its link
(nonB_occurrences.tsv). Cache = <out>/_cache/nonb_cache_<parameter set>.jsonl, appended per sequence: a stopped run resumes from it.
STATUS (evidence_status vocabulary; round F6b). A candidate of a track whose fixture control cells give VALIDATED is
SUPPORTED_PROVISIONAL at most (no track is checked against its reference tool yet). A candidate of a track whose cells give
FAILED_VALIDATION ("rule fails its chance control") or were not run is UNRESOLVED with the reason: it is RECORDED (coordinates and
score stay in the row: a failed test never erases an observation) and is never read as a finding. A tested sequence with no candidate
is UNRESOLVED (no absence is stated); untested = NOT_TESTED with the reason; a tool of the survey that is not implemented =
implementation_state NOT_IMPLEMENTED rows. Zero candidates and untested are different rows.
REPRESENTATIVE KEYS (spec 2.1): sequence_identity (to the genome, and for an E copy to its library reference) and phase (where the
sequence starts and in which reading) are columns of every row. E-element instances are compared with the genome as modules are.

Outputs (<out>, default <run>/epath/nonb):
  E_module_nonB_representative_predictions.tsv   spec 4: one row per candidate + coverage rows per sequence and track + track_status rows
  E_module_nonB_junction_candidates.tsv          spec 4: one row per candidate of a junction window + coverage rows; both directions of the window sequence
  nonB_occurrences.tsv            every genomic occurrence of every analysed entity with its sequence hash (links kept after dedup)
  nonB_genomic_candidates.tsv     candidates of sequences with genomic coordinates, in genome coordinates (input of the aggregates)
  nonB_analysed_intervals.tsv     the genomic intervals that were scanned (the observable denominator)
  nonB_tracks.tsv                 the track registry of this run: rule, source, caveat, validation of the fixture cells, reference check
  nonB_validation_cells.tsv       planted control cells per track (layers_common.CELL_COLS; nonb_controls.py)
  nonB_scan_stats.tsv             sequences, unique sequences, cache hits, seconds
  nonB_unit_features.tsv          the features (E copies, tracts) of every scanned unit in unit coordinates (gate gnonb recomputes junction_spanning from them)
  nonB_manifest.json              parameter set, detector settings, tool version, hash and n of the REQUIRED control-cell design (nonb_controls.required_cells)
usage: nonb_scan.py [--genomes Gar Mac] [--library DIR] [--compounds DIR] [--modules DIR] [--out DIR] [--fasta G=FA ...] [--gaps G=BED ...]
                    [--flanks 50 100 200] [--no-controls] [--control-n N] [--fresh]"""
import argparse, bisect, collections, hashlib, json, os, statistics, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import layers_common as LC, evidence_status as ES, nonb_common as NB, nonb_detect as D

CLAIM = 'claim tier: PREDICTED SEQUENCE MOTIF (sequence motifs compatible with a non-B DNA class, predicted from the sequence; predicted, not confirmed; no structure, 3D organisation or function is claimed)'
GC_COLS = ['genome', 'chrom', 'start0', 'end', 'strand', 'track', 'structure_class', 'candidate_score', 'source_tier', 'view', 'entity_type', 'entity_id', 'family_id', 'block', 'occurrence_id', 'junction_spanning',
           'telomeric_repeat_overlap_bp', 'parameter_set']
AI_COLS = ['genome', 'chrom', 'start0', 'end', 'source_tier', 'view', 'entity_type', 'entity_id', 'family_id', 'block', 'occurrence_id', 'n_bp_N', 'tracks_not_tested']


class Genome:
    """FASTA access and assembly gaps of one genome"""
    def __init__(self, G, fasta, gaps):
        self.G = G; self.fa = LC.Fai(fasta); self.gaps = collections.defaultdict(list)
        if gaps and os.path.exists(gaps):
            for ln in open(gaps, encoding='utf-8'):
                f = ln.rstrip('\n').split('\t')
                if len(f) >= 3 and not ln.startswith('#') and int(f[2]) > int(f[1]): self.gaps[f[0]].append((int(f[1]), int(f[2])))
        for c in self.gaps: self.gaps[c] = NB.merge_iv(self.gaps[c])
        self.gs = {c: [a for a, _ in v] for c, v in self.gaps.items()}

    def has(self, c): return c in self.fa.idx
    def length(self, c): return self.fa.length(c)
    def get(self, c, s, e): return self.fa.get(c, s, e)

    def gap_at(self, c, pos):
        """the assembly gap holding base pos, or None"""
        v = self.gaps.get(c)
        if not v: return None
        i = bisect.bisect_right(self.gs[c], pos) - 1
        return v[i] if i >= 0 and v[i][0] <= pos < v[i][1] else None

    def clip(self, c, lo, hi, a, b):
        """clip the window [lo, hi) around the kept part [a, b) (a <= b; a == b = a boundary) at contig ends and at the nearest assembly gap on
        each side. -> (lo, hi, [reasons]) or None when the kept part itself touches a gap or lies outside the contig"""
        L = self.length(c); why = []
        if a < 0 or b > L or (a < b and any(s < b and e > a for s, e in self.gaps.get(c, ()))) or (a == b and (self.gap_at(c, a) or (a > 0 and self.gap_at(c, a - 1)))): return None
        if lo < 0: lo = 0; why.append('contig_start')
        if hi > L: hi = L; why.append('contig_end')
        for s, e in self.gaps.get(c, ()):
            if e <= a and e > lo: lo = e; why = [w for w in why if w != 'contig_start'] + ['assembly_gap_left']
            if s >= b and s < hi: hi = s; why = [w for w in why if w != 'contig_end'] + ['assembly_gap_right']; break
        return lo, hi, why


def genome_args(ap):
    ap.add_argument('--genomes', nargs='*'); ap.add_argument('--fasta', nargs='*', default=[], help='G=path: a FASTA other than the configured one (tests)'); ap.add_argument('--gaps', nargs='*', default=[], help='G=path')


def open_genomes(a):
    import sc5
    fa = dict(x.split('=', 1) for x in a.fasta); gp = dict(x.split('=', 1) for x in a.gaps); GEN = a.genomes or sc5.genomes(); out = {}; sp = {}
    for G in GEN:
        out[G] = Genome(G, fa.get(G) or sc5.fasta(G), gp.get(G) or sc5.gaps(G))
        try: sp[G] = sc5.species(G)
        except Exception: sp[G] = G
    return GEN, out, sp


def to_genome(u, s, e):
    """sequence interval [s, e) of a unit with genomic coordinates -> genomic interval"""
    return (u['start0'] + s, u['start0'] + e) if u.get('strand', '+') != '-' else (u['end'] - e, u['end'] - s)


def flip(d, strand): return d if strand != '-' or d == '.' else ('-' if d == '+' else '+')


class Scanner:
    """scan through the cache; turns a scan result into table rows with status and wording"""
    def __init__(self, cache_dir, p=None, fresh=False, validation=None):
        self.p = p or NB.params(); self.ps = NB.parameter_set(self.p); self.cache = NB.Cache(cache_dir, self.ps, fresh); self.T = {t['track']: t for t in NB.tracks(self.p)}
        self.impl = [t for t in self.T if self.T[t]['implementation_state'] == 'IMPLEMENTED']; self.validation = validation or {}; self.checked = set(self.p.get('reference_checked_tracks') or ())
        self.seconds = 0.0

    def scan(self, seq):
        t = time.time(); r = self.cache.get(seq.upper(), lambda s: D.scan(s, self.p)); self.seconds += time.time() - t; return r

    def mv(self, track): return self.validation.get(track, 'PROVISIONAL')

    def method_validation_for_status(self, track):
        """the validation that may enter a status: VALIDATED only when the fixture cells pass AND the track was compared with its reference tool"""
        return 'VALIDATED' if self.mv(track) == 'VALIDATED' and track in self.checked else 'PROVISIONAL'

    def ref(self, track): return 'checked against the reference tool (setting reference_checked_tracks)' if track in self.checked else NB.REFERENCE_CHECK_OUTSTANDING

    def cand_status(self, track):
        """status of a row that holds candidates of the track. Only a track that passes its fixture cells can be SUPPORTED_PROVISIONAL
        (SUPPORTED needs the reference check too); a failing or uncontrolled track is UNRESOLVED: recorded, never a finding."""
        mv = self.mv(track)
        if mv == 'VALIDATED': return ES.status(True, True, self.method_validation_for_status(track)), f'fixture control cells of the track: VALIDATED; {self.ref(track)}'
        if mv == 'FAILED_VALIDATION': return 'UNRESOLVED', f'{NB.FAILS_TEXT} (fixture control cells of the track: FAILED_VALIDATION): the candidate is recorded with its coordinates and score, it is not supported evidence; {self.ref(track)}'
        return 'UNRESOLVED', f'the control cells of the track were not run in this call (PROVISIONAL): the candidate is recorded, not supported; {self.ref(track)}'

    def supported(self, track): return self.mv(track) == 'VALIDATED'

    def cov_status(self, track, state, reason, n):
        if state != 'TESTED': return 'NOT_TESTED', reason
        if n: return self.cand_status(track)
        return ES.status(True, False, self.method_validation_for_status(track)), '0 candidates by this rule; absence is not stated (no validated power: ' + self.ref(track) + ')' + (f'; {reason}' if reason else '')

    def base(self, track):
        t = self.T[track]
        return dict(structure_class=t['structure_class'], tool=NB.TOOL, tool_version=NB.TOOL_VERSION, parameter_set=self.ps, score_definition=t['score_definition'], score_direction=t['score_direction'], method_source=t['method_source'],
                    track=track, subset_of_track=t['subset'], implementation_state=t['implementation_state'], method_validation=self.mv(track), reference_check=self.ref(track), class_caveat=t['class_caveat'],
                    family_role=t['family_role'], second_score_definition=t['second_score_definition'],
                    wording=NB.wording(t['structure_class'], track, self.ps), caption=NB.CAPTION)


def load_validation(out_dir):
    """{track: VALIDATED | FAILED_VALIDATION | PROVISIONAL} from nonB_validation_cells.tsv of a run, each cell judged alone (nonb_controls.judge)"""
    import nonb_controls as CT
    cells = LC.rd(os.path.join(out_dir, 'nonB_validation_cells.tsv')); return {t: v[0] for t, v in CT.judge(cells).items()} if cells else {}


def rng_text(v): return '' if v in ('', None) else f'{v[0]}-{v[1]}'
def npairs(cl): return sum(int(c.get('k') or 1) for c in cl)


def split_features(feats, s, e):
    """bp of [s, e) in each feature -> ('fid:bp;...', number of features touched)"""
    parts = [(f[2], min(e, f[1]) - max(s, f[0])) for f in feats if min(e, f[1]) > max(s, f[0])]
    return ';'.join(f'{i}:{b}' for i, b in parts), len(parts)


def unit_rows(S, u, slipped_ok=True):
    """rows of E_module_nonB_representative_predictions.tsv for one scanned unit (candidate rows + one coverage row per track), and its
    genomic candidates when the unit has coordinates"""
    res = S.scan(u['sequence']); n = res['n']; rows = []; gc = []; bt = D.by_track(res); nt = []
    ident = dict(species=u['species'], genome=u['genome'], entity_type=u['entity_type'], entity_id=u['entity_id'], family_id=u['family_id'], representative_id=u['representative_id'], sequence_hash=NB.seq_hash(u['sequence']),
                 sequence_bp=n, source_locus=u.get('source_locus', ''), view=u['view'], representative_kind=u.get('representative_kind', ''), sequence_validation=u.get('sequence_validation', ''),
                 promotion_state=u.get('promotion_state', ''), evidence_label_promoted=u.get('evidence_label_promoted', ''), n_genomic_occurrences_same_sequence=u.get('n_occ', ''), observable_bp=n - res['n_N'],
                 sequence_identity=u.get('sequence_identity', ''), phase=u.get('phase', ''))
    feats = u.get('features') or [(0, n, u['entity_id'], u['entity_type'])]; has_g = bool(u.get('chrom'))
    for track in S.impl:
        b = S.base(track); state, reason, val = res['cov'].get(track, ['NOT_TESTED', 'track not in the cached record', '']); cl = bt.get(track, [])
        if not slipped_ok and b['structure_class'] == 'slipped_strand': state, reason, cl = 'NOT_TESTED', NB.SLIPPED_SCALE_NOTE, []
        if state != 'TESTED': nt.append(track)
        for c in cl:
            st, why = S.cand_status(track); bpf, nf = split_features(feats, c['s'], c['e'])
            rows.append(dict(ident, **b, row_type='candidate', candidate_start0=c['s'], candidate_end0=c['e'], strand=c['d'], candidate_score=NB.fmt(c['v']), status=st, status_reason=why, junction_spanning='true' if nf > 1 else 'false',
                             prediction_basis=f"{b['wording']}; {u.get('representative_kind', '')}", candidate_bp=c['e'] - c['s'], arm_bp=c['a'], spacer_bp=c['g'], detail=c['x'], spans_features=nf, bp_by_feature=bpf,
                             telomeric_repeat_overlap='true' if c['tb'] else 'false', telomeric_repeat_overlap_bp=c['tb'], complementary_strand_G4_overlap=('' if c['c'] == '' else f"{c['c']} bp; not independent evidence" if c['c'] else '0 bp'),
                             within_shorter_period_tandem=('' if c['w'] == '' else 'true' if c['w'] else 'false'), second_score=NB.fmt(c.get('u', '')), n_maximal_pairs_collapsed=c.get('k', ''),
                             arm_bp_range=rng_text(c.get('ar')), spacer_bp_range=rng_text(c.get('gr'))))
            if has_g:
                a, e = to_genome(u, c['s'], c['e'])
                gc.append(dict(genome=u['genome'], chrom=u['chrom'], start0=a, end=e, strand=flip(c['d'], u.get('strand', '+')), track=track, structure_class=b['structure_class'], candidate_score=NB.fmt(c['v']), source_tier=u.get('tier', 'FAST'),
                               view=u['view'], entity_type=u['entity_type'], entity_id=u['entity_id'], family_id=u['family_id'], block=u.get('block', ''), occurrence_id=u.get('occurrence_id', ''), junction_spanning='true' if nf > 1 else 'false',
                               telomeric_repeat_overlap_bp=c['tb'], parameter_set=S.ps))
        st, why = S.cov_status(track, state, reason, len(cl))
        rows.append(dict(ident, **b, row_type='coverage', status=st, status_reason=why, junction_spanning='', prediction_basis=f"{b['wording']}; {u.get('representative_kind', '')}", n_candidates=len(cl) if state == 'TESTED' else '',
                         candidate_union_bp=NB.union_bp([(c['s'], c['e']) for c in cl]) if state == 'TESTED' else '', n_maximal_pairs=npairs(cl) if state == 'TESTED' else '', track_value=val, telomeric_repeat_overlap='true' if res['telo'] else 'false',
                         telomeric_repeat_overlap_bp=NB.union_bp(res['telo'])))
    return rows, gc, res, nt


def junction_rows(S, G, sp, gen, j):
    """rows of E_module_nonB_junction_candidates.tsv for one junction window j (dict: chrom, lo, hi = kept part, flank, ids ...)"""
    c = j['chrom']; rows = []; gc = []
    head = dict(junction_id=j['junction_id'], left_feature_id=j['left'], right_feature_id=j['right'], parent_array_id=j.get('block', ''), parent_module_id=j.get('module', ''), genome=G, species=sp, chrom=c, boundary0=j['label_boundary'],
                junction_type=j['type'], requested_flank_bp=j['flank'], entity_type=j['entity_type'], entity_id=j['entity_id'], family_id=j['family_id'], promotion_state=j.get('promotion_state', ''), parameter_set=S.ps, tool=NB.TOOL,
                tool_version=NB.TOOL_VERSION, caption=NB.CAPTION, window_strand='+')
    cl = gen.clip(c, j['lo'] - j['flank'], j['hi'] + j['flank'], j['lo'], j['hi']) if gen.has(c) else None
    if cl is None:
        rows.append(dict(head, row_type='coverage', track='ALL', status='NOT_TESTED', status_reason='the boundary lies in or next to an assembly gap, or outside the sequence: no window', clipped_by_gap='true', clip_reason='boundary_in_assembly_gap_or_outside'))
        return rows, gc, None
    lo, hi, why = cl; seq = gen.get(c, lo, hi); res = S.scan(seq); bt = D.by_track(res); b0 = j['lo'] - lo; b1 = j['hi'] - lo      # the boundary (or the short gap between two E copies) in window coordinates
    head.update(window_start0=lo, window_end0=hi, left_flank_bp=j['lo'] - lo, right_flank_bp=hi - j['hi'], clipped_by_gap='true' if any('gap' in w for w in why) else 'false', clip_reason=';'.join(why), sequence_hash=NB.seq_hash(seq),
                observable_bp=len(seq) - res['n_N'])
    rows.append(dict(head, row_type='window', track='ALL', candidate_class='ALL', status='NOT_TESTED' if res['n_N'] == len(seq) else 'UNRESOLVED', status_reason='the window itself: its sequence in both directions; the tracks follow, one coverage row each',
                     window_sequence=seq, window_sequence_reverse_complement=NB.rc(seq)))
    for track in S.impl:
        b = S.base(track); state, reason, val = res['cov'].get(track, ['NOT_TESTED', '', '']); cs = bt.get(track, [])
        common = dict(head, track=track, candidate_class=b['structure_class'], score_definition=b['score_definition'], method_validation=b['method_validation'], reference_check=b['reference_check'], class_caveat=b['class_caveat'])
        for x in cs:
            st, whyc = S.cand_status(track); cross = x['s'] < b0 and x['e'] > b1      # bases on both sides of the boundary (of the short gap between two E copies)
            rows.append(dict(common, row_type='candidate', crosses_boundary='true' if cross else 'false', candidate_start0=x['s'], candidate_end0=x['e'], candidate_score=NB.fmt(x['v']), strand=x['d'], candidate_genome_start0=lo + x['s'],
                             candidate_genome_end0=lo + x['e'], candidate_bp=x['e'] - x['s'], bp_left_of_boundary=max(0, min(x['e'], b0) - x['s']), bp_right_of_boundary=max(0, x['e'] - max(x['s'], b1)), status=st, status_reason=whyc,
                             telomeric_repeat_overlap='true' if x['tb'] else 'false', second_score=NB.fmt(x.get('u', '')), n_maximal_pairs_collapsed=x.get('k', ''), arm_bp=x['a'], spacer_bp=x['g'],
                             arm_bp_range=rng_text(x.get('ar')), spacer_bp_range=rng_text(x.get('gr'))))
            gc.append(dict(genome=G, chrom=c, start0=lo + x['s'], end=lo + x['e'], strand=x['d'], track=track, structure_class=b['structure_class'], candidate_score=NB.fmt(x['v']), source_tier=j.get('tier', 'FAST'), view=f"junction_window_f{j['flank']}",
                           entity_type=j['entity_type'], entity_id=j['entity_id'], family_id=j['family_id'], block=j.get('block', ''), occurrence_id=j.get('occurrence_id', ''), junction_spanning='true' if cross else 'false',
                           telomeric_repeat_overlap_bp=x['tb'], parameter_set=S.ps))
        st, whyc = S.cov_status(track, state, reason, len(cs))
        rows.append(dict(common, row_type='coverage', status=st, status_reason=whyc, n_candidates=len(cs) if state == 'TESTED' else '', candidate_union_bp=NB.union_bp([(x['s'], x['e']) for x in cs]) if state == 'TESTED' else '', n_maximal_pairs=npairs(cs) if state == 'TESTED' else '',
                         telomeric_repeat_overlap='true' if res['telo'] else 'false'))
    return rows, gc, (lo, hi, res)


def parse_locus(s):
    """'chrom:start-end' -> (chrom, start0, end) or None"""
    try:
        c, se = s.rsplit(':', 1); a, b = se.replace(',', '').split('-'); return c, int(a), int(b)
    except Exception: return None


def load_copies(path):
    """E copies of one genome: dicts with chrom, start0, end, strand, element, block, motif, divergence, sequence (motif reading), sorted"""
    out = []
    for r in LC.rd(path):
        try: d = float(r.get('divergence_pct') or 'nan')
        except ValueError: d = float('nan')
        out.append(dict(chrom=r['chrom'], start0=int(r['start0']), end=int(r['end']), strand='-' if r.get('flank_strand') == '-' else '+', element=r['element'], block=r.get('block', ''), motif=r.get('motif', ''), divergence=d,
                        sequence=(r.get('sequence_motif_reading') or '').upper()))
    out.sort(key=lambda r: (r['chrom'], r['start0'], r['end'])); return out


def copy_sequence(gen, cp):
    """sequence of an E copy in the motif reading: the scan's own column, else from the FASTA"""
    if cp['sequence']: return cp['sequence']
    s = gen.get(cp['chrom'], cp['start0'], cp['end']); return NB.rc(s) if cp['strand'] == '-' else s


def build_units(G, sp, gen, lib, copies, compounds, modules, p, notes):
    """the representatives of one genome and their junctions. -> (units, junctions, occurrences)"""
    units = []; junc = []; occ = []; bye = collections.defaultdict(list)
    for cp in copies: bye[(cp['motif'], cp['element'])].append(cp)
    pos = collections.defaultdict(list)
    for cp in copies: pos[cp['chrom']].append(cp)
    starts = {c: [x['start0'] for x in v] for c, v in pos.items()}

    def copies_in(c, a, b):
        v = pos.get(c, []); i = bisect.bisect_left(starts.get(c, []), a); out = []
        while i < len(v) and v[i]['start0'] < b:
            if v[i]['end'] <= b: out.append(v[i])
            i += 1
        return out

    def add_junctions(base, c, lo, hi, typ, left, right, extra):
        for f in p['flanks']:
            junc.append(dict(base, chrom=c, lo=lo, hi=hi, flank=int(f), type=typ, left=left, right=right, label_boundary=lo if lo == hi else f'{lo}-{hi}', junction_id=f'{G}|{c}:{lo}{"" if lo == hi else "-" + str(hi)}|{typ}|f{f}', **extra))
    # ---- E elements
    for r in lib:
        if r['genome'] != G or r['entry_type'] != 'E_element': continue
        lid = r['library_id']; ps = r.get('promotion_state') or 'not_available (stage e_measures has not written promotion_state)'; ident = dict(genome=G, species=sp, entity_type='E_element', entity_id=lid, family_id=lid, representative_id=lid,
                                                                                                                            promotion_state=ps, evidence_label_promoted=r.get('evidence_label_promoted', ''))
        cps = bye.get((r.get('motif', ''), r.get('scan_name', '')), []); seqs = [copy_sequence(gen, cp) for cp in cps]; ref = (r.get('sequence') or '').upper(); hc = collections.Counter(NB.seq_hash(s) for s in seqs)
        if ref: units.append(dict(ident, view='element_only', sequence=ref, representative_kind='E_library reference sequence (consensus of the scan; no genomic coordinates)', sequence_validation='library sequence (a consensus: nothing to compare in the genome)', n_occ=hc.get(NB.seq_hash(ref), 0),
                                  sequence_identity='reference of its family (100 by definition); not a genomic sequence', phase='motif reading of the scan: the element from its first to its last base, tract excluded'))
        else: notes.append(f'{G} {lid}: no sequence in E_library.tsv')
        inst = None
        if cps:
            k = min(range(len(cps)), key=lambda i: (cps[i]['divergence'] if cps[i]['divergence'] == cps[i]['divergence'] else 1e9, cps[i]['chrom'], cps[i]['start0'])); inst = cps[k]
        def ident_text(cp, gv): return (f"{100 - cp['divergence']:.1f} % to the library reference (100 - divergence of the scan)" if cp['divergence'] == cp['divergence'] else 'identity to the reference not given by the scan') + f'; genome: {gv}'
        gval = {}
        for i, cp in enumerate(cps):
            oid = f"{G}|{cp['chrom']}:{cp['start0']}-{cp['end']}|{lid}"; s = seqs[i]; usable = bool(s) and 'N' not in s and len(s) == cp['end'] - cp['start0']
            gs = gen.get(cp['chrom'], cp['start0'], cp['end']) if gen.has(cp['chrom']) else ''; gs = NB.rc(gs) if cp['strand'] == '-' else gs      # the copy is compared with the genome, as modules are
            gv = 'identical_to_genome' if s and gs == s else f'MISMATCH ({sum(1 for x_, y_ in zip(gs, s) if x_ != y_) + abs(len(gs) - len(s))} differences against the genome)'; gval[i] = gv; usable = usable and gv == 'identical_to_genome'
            occ.append(dict(occurrence_id=oid, genome=G, species=sp, chrom=cp['chrom'], start0=cp['start0'], end=cp['end'], strand=cp['strand'], entity_type='E_element', entity_id=lid, family_id=lid, role='representative_instance' if cp is inst else 'copy',
                            view='element_only', sequence_hash=NB.seq_hash(s) if s else '', sequence_bp=len(s), block=cp['block'], motif=cp['motif'], divergence_pct=NB.fmt(cp['divergence'], 2), n_bp_N=s.count('N'), usable='yes' if usable else 'no',
                            unusable_reason='' if usable else 'no sequence' if not s else 'unknown bases' if 'N' in s else 'sequence length differs from the coordinates' if len(s) != cp['end'] - cp['start0'] else 'the copy sequence of the scan differs from the genome',
                            promotion_state=ps, sequence_identity=ident_text(cp, gv), phase=f"motif reading of the scan (flank strand {cp['strand']})", sequence_validation=gv, _seq=s, _cp=cp))
        if inst is not None:
            s = copy_sequence(gen, inst); oid = f"{G}|{inst['chrom']}:{inst['start0']}-{inst['end']}|{lid}"; gv = gval[cps.index(inst)]
            if gv != 'identical_to_genome':
                units.append(dict(ident, view='element_only', sequence='', not_tested=f"the copy sequence of the scan differs from the genome at {inst['chrom']}:{inst['start0']}-{inst['end']}: not scanned", representative_kind='representative instance: the genomic copy with the lowest divergence',
                                  sequence_validation=gv, source_locus=f"{inst['chrom']}:{inst['start0']}-{inst['end']}")); continue
            units.append(dict(ident, view='element_only', sequence=s, representative_kind='representative instance: the genomic copy with the lowest divergence', sequence_validation=gv + ' (sequence of the scan in the motif reading, compared with the FASTA)',
                              sequence_identity=ident_text(inst, gv), phase=f"motif reading of the scan (flank strand {inst['strand']})",
                              source_locus=f"{inst['chrom']}:{inst['start0']}-{inst['end']}", chrom=inst['chrom'], start0=inst['start0'], end=inst['end'], strand=inst['strand'], block=inst['block'], occurrence_id=oid, n_occ=hc.get(NB.seq_hash(s), 0)))
            jb = dict(entity_type='E_element', entity_id=lid, family_id=lid, promotion_state=ps, block=inst['block'], occurrence_id=oid)
            add_junctions(jb, inst['chrom'], inst['start0'], inst['start0'], 'E_primitive_tract', 'primitive_tract_or_flank', oid, {})
            add_junctions(jb, inst['chrom'], inst['end'], inst['end'], 'E_primitive_tract', oid, 'primitive_tract_or_flank', {})
    # ---- E-E junctions: EVERY pair of consecutive E copies at most ee_max_gap_bp apart (rare by the design of the scan: a tract lies between two interruptions), not only around the representative instances
    lid_of = {(r.get('motif', ''), r.get('scan_name', '')): (r['library_id'], r.get('promotion_state', '')) for r in lib if r['genome'] == G and r['entry_type'] == 'E_element'}
    for c, v in pos.items():
        for x, y in zip(v, v[1:]):
            if 0 <= y['start0'] - x['end'] <= p['ee_max_gap_bp']:
                lx, px = lid_of.get((x['motif'], x['element']), (x['element'], '')); ly = lid_of.get((y['motif'], y['element']), (y['element'], ''))[0]; ox = f"{G}|{c}:{x['start0']}-{x['end']}|{lx}"
                add_junctions(dict(entity_type='E_element', entity_id=lx, family_id=lx, promotion_state=px, block=x['block'], occurrence_id=ox), c, x['end'], y['start0'], 'E_E', ox, f"{G}|{c}:{y['start0']}-{y['end']}|{ly}", {})
    # ---- modules of the library: validated against the genome
    def module_feats(c, a, b, strand='+'):
        feats = []; cur = 0; n = b - a; k = 0
        for cp in copies_in(c, a, b):
            s, e = (cp['start0'] - a, cp['end'] - a) if strand != '-' else (b - cp['end'], b - cp['start0'])
            feats.append((s, e, f"E:{cp['element']}@{cp['chrom']}:{cp['start0']}-{cp['end']}", 'E_copy'))
        feats.sort(); full = []
        for s, e, fid, ft in feats:
            if s > cur: full.append((cur, s, f'tract_or_other_{k}', 'primitive_tract_or_other')); k += 1
            full.append((s, e, fid, ft)); cur = max(cur, e)
        if cur < n: full.append((cur, n, f'tract_or_other_{k}', 'primitive_tract_or_other'))
        return full

    def module_unit(ident, c, a, b, seq, kind, valid, strand='+', block='', module='', phase=''):
        full = module_feats(c, a, b, strand); oid = f'{G}|{c}:{a}-{b}|{ident["entity_id"]}'
        units.append(dict(ident, view='whole_module', sequence=seq, representative_kind=kind, sequence_validation=valid, source_locus=f'{c}:{a}-{b}', chrom=c, start0=a, end=b, strand=strand, features=full, block=block, occurrence_id=oid,
                          sequence_identity='100 % to the genome (' + valid + ')', phase=phase))
        jb = dict(entity_type='module', entity_id=ident['entity_id'], family_id=ident['family_id'], promotion_state=ident['promotion_state'], block=block, module=module or ident['entity_id'], occurrence_id=oid)
        add_junctions(jb, c, a, a, 'module_flank', 'flank', oid, {}); add_junctions(jb, c, b, b, 'module_flank', oid, 'flank', {})
        return oid
    for r in lib:
        if r['genome'] != G or r['entry_type'] != 'compound_module': continue
        lid = r['library_id']; ps = r.get('promotion_state') or 'not_available (stage e_measures has not written promotion_state)'; seq = (r.get('sequence') or '').upper(); loc = parse_locus(r.get('instance', ''))
        ident = dict(genome=G, species=sp, entity_type='module', entity_id=lid, family_id=r.get('E_library_id', '') or lid, representative_id=lid, promotion_state=ps, evidence_label_promoted=r.get('evidence_label_promoted', ''))
        if not seq or loc is None or not gen.has(loc[0]):
            units.append(dict(ident, view='whole_module', sequence='', not_tested='the library entry has no sequence with genomic coordinates: a module is never assembled from token labels', representative_kind='E_library compound_module entry', sequence_validation='NOT_VALIDATED (no instance coordinates)')); continue
        g = gen.get(*loc)
        if g == seq: valid, strand = 'identical_to_genome', '+'
        elif NB.rc(g) == seq: valid, strand = 'identical_to_genome_reverse_complement', '-'
        else:
            nd = sum(1 for x, y in zip(g, seq) if x != y) + abs(len(g) - len(seq))
            units.append(dict(ident, view='whole_module', sequence='', not_tested=f'the module sequence differs from the genome at {r.get("instance")} ({nd} differences): not scanned', representative_kind='E_library compound_module entry', sequence_validation=f'MISMATCH ({nd} differences against the genome)', source_locus=r.get('instance', ''))); continue
        oid = module_unit(ident, loc[0], loc[1], loc[2], seq, 'E_library compound_module entry: one observed module copy (E start to the next E start)', valid, strand, phase='E start to the next E start (library module period); strand ' + strand)
        occ.append(dict(occurrence_id=oid, genome=G, species=sp, chrom=loc[0], start0=loc[1], end=loc[2], strand=strand, entity_type='module', entity_id=lid, family_id=ident['family_id'], role='representative_instance', view='whole_module',
                        sequence_hash=NB.seq_hash(seq), sequence_bp=len(seq), motif=r.get('motif', ''), n_bp_N=seq.count('N'), usable='yes' if 'N' not in seq else 'no', unusable_reason='' if 'N' not in seq else 'unknown bases', promotion_state=ps, _seq=seq,
                        sequence_identity='100 % to the genome (' + valid + ')', phase='E start to the next E start (library module period); strand ' + strand, sequence_validation=valid, _feats=module_feats(loc[0], loc[1], loc[2], strand)))
    # ---- modules of the inventory: one representative per homology group; every module is an occurrence
    byg = collections.defaultdict(list)
    for m in modules:
        if m.get('genome') != G or not gen.has(m['chrom']): continue
        a, b = int(m['start0']), int(m['end']); seq = gen.get(m['chrom'], a, b); grp = m.get('homology_group') or ''; fam = f'module_homology_group:{grp}' if grp else 'module_without_homology_group'
        usable = 'N' not in seq and len(seq) == b - a and b > a; oid = f"{G}|{m['chrom']}:{a}-{b}|{m['module']}"
        o = dict(occurrence_id=oid, genome=G, species=sp, chrom=m['chrom'], start0=a, end=b, strand='+', entity_type='module', entity_id=m['module'], family_id=fam,
                 role='copy', view='whole_module', sequence_hash=NB.seq_hash(seq), sequence_bp=len(seq), block=m.get('block', ''), motif=m.get('motif', ''), arrangement=m.get('element_path', ''), n_bp_N=seq.count('N'), usable='yes' if usable else 'no',
                 unusable_reason='' if usable else 'unknown bases or coordinates outside the sequence', promotion_state='not_applicable (module of the inventory, not a library entry)', _seq=seq, _full=m.get('full_module') == 'yes',
                 sequence_identity='100 % to the genome (read_from_genome)', phase=f"unit_source {m.get('unit_source', '')}; genome + reading (inventory read_on_minus_strand = {m.get('read_on_minus_strand', '')})", sequence_validation='read_from_genome',
                 _feats=module_feats(m['chrom'], a, b))
        occ.append(o)
        if grp and usable and o['_full']: byg[grp].append(o)
    for grp, v in sorted(byg.items()):
        v.sort(key=lambda o: (o['sequence_bp'], o['chrom'], o['start0'])); o = v[(len(v) - 1) // 2]; o['role'] = 'representative_instance'
        ident = dict(genome=G, species=sp, entity_type='module', entity_id=o['entity_id'], family_id=o['family_id'], representative_id=o['entity_id'], promotion_state=o['promotion_state'], evidence_label_promoted='')
        module_unit(ident, o['chrom'], o['start0'], o['end'], o['_seq'], f'observed module copy of median length among the {len(v)} full modules of its homology group, read from the FASTA', 'read_from_genome', o['strand'], o['block'], o['entity_id'], phase=o['phase'])
    # ---- compounds: per motif and compound type the block of median length
    byc = collections.defaultdict(list)
    for r in compounds:
        if r.get('class') == 'compound' and gen.has(r['chrom']): byc[(r['motif'], r.get('compound_type', ''))].append(r)
    for (motif, typ), v in sorted(byc.items()):
        v.sort(key=lambda r: (int(r['end']) - int(r['start0']), r['chrom'], int(r['start0']))); r = v[(len(v) - 1) // 2]; a, b = int(r['start0']), int(r['end']); seq = gen.get(r['chrom'], a, b); cid = f"{G}_{motif}_b{r['block']}"
        fam = f'compound:{motif}:{typ}'; oid = f"{G}|{r['chrom']}:{a}-{b}|{cid}"
        units.append(dict(genome=G, species=sp, entity_type='compound', entity_id=cid, family_id=fam, representative_id=cid, promotion_state='not_applicable (compound block of the scan, not a library entry)', evidence_label_promoted='', view='compound',
                          sequence=seq, representative_kind=f'compound block of median length among the {len(v)} blocks of its motif and compound type, read from the FASTA', sequence_validation='read_from_genome', source_locus=f"{r['chrom']}:{a}-{b}",
                          chrom=r['chrom'], start0=a, end=b, strand='+', block=r['block'], occurrence_id=oid, sequence_identity='100 % to the genome (read_from_genome)', phase='block start of the compound scan; genome + reading',
                          features=[(0, b - a, cid, 'compound')]))
        for x in v:
            xa, xb = int(x['start0']), int(x['end'])
            occ.append(dict(occurrence_id=f"{G}|{x['chrom']}:{xa}-{xb}|{G}_{motif}_b{x['block']}", genome=G, species=sp, chrom=x['chrom'], start0=xa, end=xb, strand='+', entity_type='compound', entity_id=f"{G}_{motif}_b{x['block']}", family_id=fam,
                            role='representative_instance' if x is r else 'copy', view='compound', sequence_hash='' if x is not r else NB.seq_hash(seq), sequence_bp=xb - xa, block=x['block'], motif=motif, usable='yes', promotion_state='not_applicable'))
    return units, junc, occ


def write_tracks(path, S, val):
    rows = []
    for t in NB.tracks(S.p):
        v = val.get(t['track'])
        rows.append(dict(t, tool=NB.TOOL if t['implementation_state'] == 'IMPLEMENTED' else t['track'], tool_version=NB.TOOL_VERSION if t['implementation_state'] == 'IMPLEMENTED' else '', parameter_set=S.ps,
                         reference_check=(S.ref(t['track']) if t['implementation_state'] == 'IMPLEMENTED' else 'not applicable (not implemented)'), method_validation=(v['validation'] if v else 'PROVISIONAL' if t['implementation_state'] == 'IMPLEMENTED' else ''),
                         validation_text=(v['text'] if v else 'control cells not run in this call' if t['implementation_state'] == 'IMPLEMENTED' else ''),
                         status_of_candidate_rows=('' if t['implementation_state'] != 'IMPLEMENTED' else 'SUPPORTED_PROVISIONAL (passes its fixture cells; reference check outstanding)' if v and v['validation'] == 'VALIDATED' else f'UNRESOLVED ({NB.FAILS_TEXT}: recorded, not supported)' if v and v['validation'] == 'FAILED_VALIDATION' else 'UNRESOLVED (control cells not run)'),
                         scale_note=NB.SLIPPED_SCALE_NOTE if t['structure_class'] == 'slipped_strand' else ''))
    LC.wr(path, NB.TRACK_COLS, rows, [CLAIM, f'track registry of the non-B lane, parameter set {S.ps} (every rule and threshold is a PROPOSAL awaiting the author; sources in method_source). Tracks are never merged.',
                                      'method_validation = the per-cell rule on the FIXTURE control cells of nonB_validation_cells.tsv, each cell alone (TESTED on fixtures, never VALIDATED on data); reference_check = comparison with the reference tool (outstanding for every track).',
                                      'family_role: primary = may enter a multiplicity-controlled test family; duplicate / nested threshold / subset / variant = reported, never a test of its own. status_of_candidate_rows: only tracks that pass their cells carry SUPPORTED_PROVISIONAL.', NB.COLLAPSE_NOTE])
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); genome_args(ap)
    for k in ('library', 'compounds', 'modules', 'out'): ap.add_argument('--' + k, default='')
    ap.add_argument('--flanks', nargs='*', type=int); ap.add_argument('--no-controls', action='store_true', help='skip the planted control cells (every track is then PROVISIONAL)'); ap.add_argument('--fresh', action='store_true')
    ap.add_argument('--control-n', type=int, default=0, help='sequences per control cell (default nonb_controls.N_PER_CELL = 25; a smaller number only for tests)')
    a = ap.parse_args(); import sc5
    R = sc5.run_root() if not (a.library and a.compounds and a.out) else ''; LIBD = a.library or f'{R}/epath/library'; CD = a.compounds or f'{R}/epath/compounds'; MD = a.modules or (f'{R}/epath/module_conservation' if R else ''); OUT = a.out or f'{R}/epath/nonb'
    t0 = time.time(); p = dict(NB.params())
    if a.flanks: p['flanks'] = a.flanks
    libp = os.path.join(LIBD, 'E_library.tsv')
    if not os.path.exists(libp): sys.exit(f'!! nonb_scan: {libp} is absent. The non-B lane reads the E library (stages e_library, e_measures): nothing is scanned and no table is written.')
    os.makedirs(OUT, exist_ok=True); GEN, gens, spp = open_genomes(a); lib = LC.rd(libp); S = Scanner(os.path.join(OUT, '_cache'), p, a.fresh); notes = []
    if lib and 'promotion_state' not in lib[0]: notes.append('E_library.tsv has no promotion_state column (stage e_measures not run): promotion_state = not_available on every entity')
    # ---- control cells first: the status of every row needs the validation of its track
    val = {}; cells = []; FEAT = []
    manifest = dict(lane='F6 non-B', tool=NB.TOOL, tool_version=NB.TOOL_VERSION, parameter_set=S.ps, detector_settings={k: v for k, v in sorted(p.items()) if not any(k.startswith(x) for x in NB.SCALE_KEYS)}, control_n=0, control_design_hash='',
                    control_cells_required=0, code_md5={f_: hashlib.md5(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), f_), 'rb').read()).hexdigest() for f_ in ('nonb_common.py', 'nonb_detect.py', 'nonb_controls.py', 'nonb_scan.py')},
                    note='control_design_hash = sha1 of nonb_controls.required_cells (the required track x category x n design, generated from the code); gate gnonb regenerates it')
    if not a.no_controls:
        import nonb_controls as CT
        tc = time.time(); cn = a.control_n or CT.N_PER_CELL; cells, val = CT.control_cells(p, n=cn, scan=S.scan); S.validation = {t: v['validation'] for t, v in val.items()}; manifest.update(control_n=cn, control_design_hash=CT.design_hash(p, cn), control_cells_required=len(CT.required_cells(p, cn)))
        print(f'control cells: {len(cells)} cells in {time.time() - tc:.0f} s; ' + ', '.join(f'{k} {v}' for k, v in sorted(collections.Counter(S.validation.values()).items())), flush=True)
    LC.wr(os.path.join(OUT, 'nonB_validation_cells.tsv'), LC.CELL_COLS, cells, ['claim tier: FIXTURE CONTROLS (planted sequences built from each rule; TESTED on fixtures, not a validation on data and not a comparison with a reference tool)',
                                                                             f'parameter set {S.ps}; POS- cell: a candidate covers >= 80 % of the planted motif; NEG- categories: see nonb_controls.py; rule: every POS- cell alone >= {ES.MIN_POWER}, every NEG- category alone <= {ES.MAX_FALSE}'])
    trows = write_tracks(os.path.join(OUT, 'nonB_tracks.tsv'), S, val)
    PRED = []; JUNC = []; OCC = []; GCAND = []; AINT = []; stats = []
    for t in trows:      # tools of the survey that are not implemented: explicit rows, never zeros
        if t['implementation_state'] == 'NOT_IMPLEMENTED':
            PRED.append(dict(row_type='track_status', entity_type='ALL', entity_id='ALL', structure_class=t['structure_class'], track=t['track'], tool=t['track'], parameter_set=S.ps, status='NOT_TESTED', implementation_state='NOT_IMPLEMENTED',
                             status_reason=t['rule'], method_source=t['method_source'], class_caveat=t['class_caveat'], caption=NB.CAPTION))
    for G in GEN:
        gen = gens[G]; copies = load_copies(os.path.join(CD, f'{G}_element_copies.tsv')); comp = LC.rd(os.path.join(CD, f'{G}_compounds.tsv')); mods = LC.rd(os.path.join(MD, 'module_inventory.tsv')) if MD else []
        if not copies: notes.append(f'{G}: {CD}/{G}_element_copies.tsv absent or empty: no representative instance, no junction window, no occurrence link for E elements')
        if not mods: notes.append(f'{G}: module_inventory.tsv absent (stage cmc_run): modules from the E library only')
        tg = time.time(); units, junc, occ = build_units(G, spp[G], gen, lib, copies, comp, mods, p, notes); h0, m0 = S.cache.hits, S.cache.misses; scanned = {}
        for u in units:
            if not u['sequence']:
                PRED.append(dict(u, row_type='coverage', track='ALL', structure_class='ALL', status='NOT_TESTED', status_reason=u.get('not_tested', 'no sequence'), tool=NB.TOOL, tool_version=NB.TOOL_VERSION, parameter_set=S.ps, sequence_bp=0, caption=NB.CAPTION)); continue
            rows, gc, res, nt = unit_rows(S, u, slipped_ok=u['entity_type'] != 'compound'); PRED += rows; GCAND += gc; scanned[NB.seq_hash(u['sequence'])] = (u, res)
            for fs, fe, fid, ft in (u.get('features') or [(0, len(u['sequence']), u['entity_id'], u['entity_type'])]):
                FEAT.append(dict(genome=G, entity_id=u['entity_id'], view=u['view'], representative_kind=u.get('representative_kind', ''), sequence_hash=NB.seq_hash(u['sequence']), feature_start0=fs, feature_end0=fe, feature_id=fid, feature_type=ft))
            if u.get('chrom'): AINT.append(dict(genome=G, chrom=u['chrom'], start0=u['start0'], end=u['end'], source_tier='FAST', view=u['view'], entity_type=u['entity_type'], entity_id=u['entity_id'], family_id=u['family_id'], block=u.get('block', ''),
                                                occurrence_id=u.get('occurrence_id', ''), n_bp_N=res['n_N'], tracks_not_tested=';'.join(nt)))
        # identical copies of a scanned sequence: the same candidates at their own coordinates (links kept; one scan per unique sequence)
        done = {u.get('occurrence_id') for u in units}
        for o in occ:
            if o['occurrence_id'] in done or o.get('usable') != 'yes' or o['sequence_hash'] not in scanned or o['entity_type'] == 'compound': continue
            u0, res = scanned[o['sequence_hash']]
            if u0['entity_type'] != o['entity_type']: continue
            seq = o['_seq']
            u = dict(u0, chrom=o['chrom'], start0=o['start0'], end=o['end'], strand=o['strand'], entity_id=o['entity_id'], family_id=o['family_id'], block=o.get('block', ''), occurrence_id=o['occurrence_id'], sequence=seq, features=o.get('_feats'))      # round F6b: an identical module copy keeps its own features, so its junction_spanning flag
            _, gc, res, nt = unit_rows(S, u); GCAND += gc
            AINT.append(dict(genome=G, chrom=o['chrom'], start0=o['start0'], end=o['end'], source_tier='FAST', view=o['view'] + ' (identical copy)', entity_type=o['entity_type'], entity_id=o['entity_id'], family_id=o['family_id'], block=o.get('block', ''),
                             occurrence_id=o['occurrence_id'], n_bp_N=res['n_N'], tracks_not_tested=';'.join(nt)))
        for j in junc:
            rows, gc, w = junction_rows(S, G, spp[G], gen, j); JUNC += rows; GCAND += gc
            if w: AINT.append(dict(genome=G, chrom=j['chrom'], start0=w[0], end=w[1], source_tier='FAST', view=f"junction_window_f{j['flank']}", entity_type=j['entity_type'], entity_id=j['entity_id'], family_id=j['family_id'], block=j.get('block', ''),
                                   occurrence_id=j.get('occurrence_id', ''), n_bp_N=w[2]['n_N'], tracks_not_tested=''))
        OCC += occ
        stats.append(dict(genome=G, units=len(units), junction_windows=len(junc), occurrences=len(occ), sequences_scanned=S.cache.hits + S.cache.misses - h0 - m0, cache_hits=S.cache.hits - h0, cache_misses=S.cache.misses - m0, seconds=f'{time.time() - tg:.1f}'))
        print(f"{G}: {len(units)} representative units, {len(junc)} junction windows, {len(occ)} genomic occurrences; cache {S.cache.hits - h0} hits / {S.cache.misses - m0} scanned; {time.time() - tg:.1f} s", flush=True)
    S.cache.close(); head = [CLAIM, f'tool {NB.TOOL} {NB.TOOL_VERSION}; parameter set {S.ps} (every rule and threshold is a PROPOSAL awaiting the author; nonB_tracks.tsv gives rule, source and caveat per track)',
                             f'caption for every use of these rows: {NB.CAPTION}. Reference check: {NB.REFERENCE_CHECK_OUTSTANDING}; no row is above SUPPORTED_PROVISIONAL.',
                             'tracks are side by side and never merged; candidate_union_bp is an interval union inside ONE track (a base is counted once).',
                             f'status: SUPPORTED_PROVISIONAL only for tracks that pass their fixture control cells; a track whose cells fail ("{NB.FAILS_TEXT}") or were not run has UNRESOLVED rows: recorded, never a finding. Tracks now: ' + ('; '.join(f'{k} {v}' for k, v in sorted(collections.Counter(S.validation.values()).items())) or 'control cells not run'),
                             NB.COLLAPSE_NOTE]
    LC.wr(os.path.join(OUT, 'E_module_nonB_representative_predictions.tsv'), NB.PRED_COLS, PRED, head + [
        'row_type candidate = one predicted motif; coverage = one row per scanned sequence and track (n_candidates 0 with status UNRESOLVED = tested, none found; NOT_TESTED = not scanned, with the reason); track_status = a tool of the survey that is not implemented.',
        'junction_spanning = the candidate crosses a feature boundary of its view (bp_by_feature splits its bases; they are never attributed twice). promotion_state = the state of the E-library entry (an unpromoted entity is scanned and visible as such).',
        'slipped_strand tracks: ' + NB.SLIPPED_SCALE_NOTE] + notes)
    LC.wr(os.path.join(OUT, 'E_module_nonB_junction_candidates.tsv'), NB.JUNC_COLS, JUNC, head + [
        f"junction windows around the representative instances; flanks {list(p['flanks'])} bp (PROPOSAL); window coordinates are genomic, candidate_start0 / candidate_end0 are in the window (+ strand); row_type window holds the sequence in both directions (window_sequence, window_sequence_reverse_complement), once per window.",
        'crosses_boundary = the candidate holds bases on both sides of the boundary (bp_left_of_boundary / bp_right_of_boundary). clipped_by_gap / clip_reason: a window stops at an assembly gap or a contig end. Windows of 50 / 100 / 200 bp are nested: never add them.'])
    LC.wr(os.path.join(OUT, 'nonB_occurrences.tsv'), NB.OCC_COLS, OCC, [CLAIM.replace('PREDICTED SEQUENCE MOTIF', 'DESCRIPTIVE (coordinates and sequence identity of the analysed entities; no prediction in this table)'),
                                                                     'every genomic occurrence of the analysed entities with the hash of its sequence: identical sequences are scanned once and stay linked to all their occurrences'])
    LC.wr(os.path.join(OUT, 'nonB_genomic_candidates.tsv'), GC_COLS, GCAND, head + ['candidates of the sequences that have genomic coordinates, in genome coordinates (0-based, half-open). Views overlap (element inside module inside window): aggregate with interval unions per track only.'])
    LC.wr(os.path.join(OUT, 'nonB_analysed_intervals.tsv'), AI_COLS, AINT, [CLAIM.replace('PREDICTED SEQUENCE MOTIF', 'DESCRIPTIVE (which genomic intervals were scanned)'), 'the scanned genomic intervals = the observable denominator of every density (union per genome; views overlap)'])
    LC.wr(os.path.join(OUT, 'nonB_unit_features.tsv'), ['genome', 'entity_id', 'view', 'representative_kind', 'sequence_hash', 'feature_start0', 'feature_end0', 'feature_id', 'feature_type'], FEAT,
          ['claim tier: DESCRIPTIVE (the features of every scanned unit in unit coordinates, 0-based half-open: E copies and the tracts between them); junction_spanning of a candidate = it overlaps more than one of these'])
    with open(os.path.join(OUT, 'nonB_manifest.json'), 'w', encoding='utf-8') as fh: json.dump(manifest, fh, indent=1)
    for s in stats: s.update(parameter_set=S.ps, seconds_in_detectors_all_genomes=f'{S.seconds:.1f}', seconds_total=f'{time.time() - t0:.1f}')
    LC.wr(os.path.join(OUT, 'nonB_scan_stats.tsv'), ['genome', 'units', 'junction_windows', 'occurrences', 'sequences_scanned', 'cache_hits', 'cache_misses', 'seconds', 'seconds_in_detectors_all_genomes', 'seconds_total', 'parameter_set'], stats)
    print(f'-> {OUT}: {len(PRED)} prediction rows ({sum(1 for r in PRED if r.get("row_type") == "candidate")} candidates), {len(JUNC)} junction rows, {len(OCC)} occurrences, {len(GCAND)} genomic candidates; parameter set {S.ps}; {time.time() - t0:.0f} s', flush=True)
    for n in notes: print('NOTE ' + n, flush=True)


if __name__ == '__main__':
    main()
