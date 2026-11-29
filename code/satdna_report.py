#!/usr/bin/env python3
"""satdna_report.py (SatChain v5.0; NEW 2026-11-27): the final report. Author, 2026-11-27: "a percent in satDNA composition for final
results, .out EDTA style. They should be processed together but we separate later."
Upstream every repeat is processed together (no size cut, no exclusive routing: docs/SPEC_fork_evidence_layers_v5.0.md). The SEPARATION
INTO KINDS happens here and only here. Nothing is filtered, masked or subtracted: TE overlap is a reported column.

KINDS (categories), from evidence, never from unit length:
  gene_array         catalogue runs whose element_class starts with 'gene_array' (5S, tRNA, snRNA, miR-430 ...)
  monomer_satellite  catalogue runs with that kind (rule below)
  compound_module    catalogue runs with that kind + rows of the rejoin layer compound_module that have module support
                     (status 'test=module_support') or are recurring junctions that passed the module guard of the scan
  motif_tract        catalogue runs with that kind + the exact (motif)n tracts of the rejoin layer motif_tract
  unresolved         catalogue runs with that kind (label 'unresolved', no label, or catalogue element_class 'unresolved')
  E_element          a LAYER line (it lies inside tracts and runs): own union line; it enters the exclusive sum only when --priority names it
Other layers of the rejoin (class_segment by label, compound_block, tested module spans without support, interruption, gap) are
reported as layer lines (features, union bp) and never enter a category.

KIND OF A CATALOGUE RUN (first rule that applies; the route is written per run and counted in <G>.satDNA.kind_routes.tsv):
  1 catalogue_element_class_gene_array   element_class starts with 'gene_array'                         -> gene_array
  2 catalogue_element_class_unresolved   element_class = 'unresolved'                                   -> unresolved
  3 family_uniform_label                 the family is in the labelled library with state 'uniform'     -> its label
  4 class_segments_under_run             family mixed, tied or not in the library: the label with the most bp among the class
                                         segments under the run (column evidence_label_overlap of the rejoin row of the run;
                                         a tie goes to the label that comes first in the priority order)
  5 family_majority_label                no class segment under the run: majority label of the (mixed) family
  6 dominant_class_label                 the label of the run's dominant class (evidence_label of the rejoin row)
  7 no_label_available                                                                                  -> unresolved
One run has one kind (one line family in the .out); the class segments under it stay visible in <G>.satDNA.layers.gff3.

TWO VIEWS
  union      per category on its own: features, bp covered by the category, % of the genome. A base can be in several categories:
             the lines do NOT add up.
  exclusive  each base counted once, given to the first category of the PRIORITY list that covers it; the lines add up to the
             union of all category features (checked here and by gate greport). Inside one category, where two features
             overlap, the base goes to the feature that starts first (then the longer one, then the smaller id).
  priority   --priority a,b,c | SATCHAIN_REPORT_PRIORITY | settings.toml [switches] report_priority | default
             gene_array,monomer_satellite,compound_module,motif_tract,unresolved. A category not named is appended in the default
             order (so the sum is always the whole union); E_element only when named.
  Two denominators everywhere: assembly bp (sum of the .fai) and assembly bp without N (minus the bp of the gap BED).

FILES per genome (<out>/):
  <G>.satDNA.features.gff3 / .bed   PRIMARY annotation since 2026-11-29 (decision CR1: counts first, reporting choice open): every category
                          feature WHOLE, one line per feature, overlap kept; attributes kind, object_type, category_cr4, sequence_origin,
                          class_5S, bp_on_N, bp_in_derived_exclusive_view. BED: BED6 + kind, feature_id, layer, object_type, category_cr4
  <G>.satDNA.catalogue_labels.tsv   label columns of the catalogue (sequence_origin, rdna5s_*, sine_*, gene_call_*, array_span_*) and class_5S,
                          per run, as they stand; run_span_bp is the array span, never a gene-call span
  <G>.satDNA.counts.tsv   counts before any aggregation: registers of a kind with their counting unit and intersection, category_cr4,
                          sequence_origin, class_5S, layer registers (E elements, candidate module spans, compound blocks)
  The three files below are the DERIVED EXCLUSIVE VIEW. Until 2026-11-28 they were named <G>.satDNA.out / .gff3 / .bed; they are now
  <G>.satDNA.exclusive_view.out / .gff3 / .bed (--legacy-names writes the old names too, same bytes). The priority is a proposal.
  <G>.satDNA.out          RepeatMasker .out layout, EXCLUSIVE view (one line per piece; pieces of one feature share the ID). Columns:
                            SW score        NOT a Smith-Waterman score (none exists): round(piece bp x identity / 100)
                            perc div.       100 - mean_identity_conf of the run (identity of its confident copies to the class consensus);
                                            exact tracts 0.0; a module span or junction 0.0 (not measured: GFF3 identity=not_measured)
                            perc del./ins.  0.0 (not measured per run)
                            query, begin, end, (left)   chromosome, 1-based inclusive start and end, (chromosome length - end)
                            strand          '+' or 'C': majority strand of the run (reverse_fraction > 0.5 -> C; 0.5 -> '+');
                                            a tract: strand of its canonical motif; no strand given -> '+'. Mixed runs: GFF3 strand_flag
                            repeat          family name (a tract: '(MOTIF)n'; a module: its E-library module id)
                            class/family    Satellite/<kind>
                            repeat begin, end, (left)   1, unit_bp, (0)  ['C': (0), unit_bp, 1]: unit coordinates of the alignment are not
                                            kept per run; the line says "whole units of unit_bp", nothing more
                            ID              running number of the feature (the pieces of a split feature share it)
  <G>.satDNA.gff3         the same pieces, GFF3, attributes ID, Name, kind, evidence_label, unit_bp, size_bin_legacy_v49, size_bin_design,
                          copies, strand_flag, layer, library_id (+ feature_id, out_id, kind_route, identity, reverse_fraction,
                          element_class, display_name, piece, pieces, <name>_status of the optional --status tables)
  <G>.satDNA.bed          the same pieces, BED6 + kind + feature_id (0-based, half-open)
  <G>.satDNA.layers.gff3  ALL layers of the rejoin, non-exclusive (overlap kept); category features carry kind=
  <G>.satDNA.sum.tsv / <G>.satDNA.sum   composition (machine table / text laid out like an EDTA .sum): union, exclusive, layers
  <G>.satDNA.families.tsv per (kind, family): unit_bp, size bins, features, copies, union bp, exclusive bp, TE overlap
  <G>.satDNA.by_chrom.tsv, <G>.satDNA.size_bins.tsv, <G>.satDNA.overlaps.tsv, <G>.satDNA.kind_routes.tsv, <G>.satDNA.not_reported.tsv
  satDNA.sum.compare.tsv  the genomes side by side;  sources.tsv (an absent optional input is a row, never zeros);  satdna_report_params.json
  DONE.json               written LAST: inputs (md5, bytes, mtime), every output (bytes, lines), script md5. Every file is written as
                          <name>.tmp and renamed when complete (the files of a genome together); DONE.json is removed when a call starts.
  E_element in the union table: its own line, NOT part of all_categories and not of the exclusive sum unless --priority names it.

Interval arithmetic: sorted merge / subtract / intersect on (start0, end) lists, one chromosome at a time; no per-base array.
       --rdna5s <rdna5s_family_classes.tsv>: 5S class of a family as a column (class_5S); a label only, the kind does not change.
usage: satdna_report.py [--genomes G ...] [--run <root>] [--cat <dir>] [--rejoin <dir>] [--labels <dir>] [--out <dir>] [--priority a,b,...]
                        [--top 10] [--fai <path {g}>] [--gaps <path {g}>] [--te-gff <path {g}>] [--status name=<path {g}> ...] [--note text]
       (defaults under the run root: run/cat59, rejoin, satlib_labels, satdna_report; .fai, gaps, EDTA GFF3 from config/genomes.toml)"""
import argparse, array, collections, csv, glob, gzip, json, os, re, shutil, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sc5, sizerule
import layers_common as LC
csv.field_size_limit(1 << 30)
TAB = '\t'
KINDS = ['gene_array', 'monomer_satellite', 'compound_module', 'motif_tract', 'unresolved']
E_KIND = 'E_element'
ALLOWED = KINDS + [E_KIND]
CR4_EXTRA = 'unclassified_tandem_repeat'; ALLOWED_CR4 = ALLOWED + [CR4_EXTRA]          # names of category_cr4 (gates_report.py repeats both lists)
OBJECT_TYPES = ['tandem_repeat', 'tandem_repeat_not_established', 'compound_module', 'element']
# ---- decision CR1 (2026-11-28, reporting choice OPEN): the PRIMARY annotation is non-exclusive (<G>.satDNA.features.gff3 / .bed: every category
# feature whole, overlap kept). The exclusive pieces are a DERIVED view and carry that in their name; --legacy-names also writes the old names.
XV = '.exclusive_view'; PRIMARY = '.features'; LEGACY_NAMES = [False]
# ---- label columns of the catalogue carried through as they stand (addendum of 2026-11-29: a full 5S gene array, a satellite made of a 5S
# fragment and a SINE carrying 5S-derived sequence are different objects, and a gene-call span is never an array span). Lane F3 adds the
# columns to 59_catalogue; every catalogue column whose name starts with one of these prefixes is written, unchanged, as a GFF3 attribute of
# the primary annotation and as a column of <G>.satDNA.catalogue_labels.tsv. No kind and no count depends on them.
CARRY_PREFIXES = ('rdna5s_', 'class_5S', 'sine_', 'gene_call_', 'array_span_', 'sequence_origin')
SPAN_BASIS = 'catalogue run of record (array span); a gene-call span is another interval and is never used as the span of a run'
# ---- decision CR4 (2026-11-28): the object type is stored beside the kind and the evidence; 'unresolved' and 'unclassified tandem repeat' are not synonyms
TANDEM_MIN_CONF = int(sc5.switch('report_tandem_min_conf', 3) or 3)     # PROPOSAL (not an approved threshold; settings.toml [switches] report_tandem_min_conf, default 3): confident copies of a catalogue run from which its tandem organisation counts as established
UNIT = dict(monomer_run='catalogue run', motif_tract='exact (motif)n tract', compound_module='module span or recurring junction', E_element='E element copy')


def object_type(layer, n_conf):
    """biological object type of a feature, from its layer and its copies, never from an evidence status"""
    if layer == 'monomer_run': return 'tandem_repeat' if (n_conf or 0) >= TANDEM_MIN_CONF else 'tandem_repeat_not_established'
    return {'motif_tract': 'tandem_repeat', 'compound_module': 'compound_module', 'E_element': 'element'}.get(layer, layer)


def category_cr4(kind, otype):
    """the kind, except that an 'unresolved' feature whose tandem organisation is established is an unclassified tandem repeat"""
    return ('unclassified_tandem_repeat' if otype == 'tandem_repeat' else 'unresolved') if kind == 'unresolved' else kind
TE_SKIP = ('repeat_region', 'target_site_duplication', 'long_terminal_repeat')     # as 59_final_catalogue.py: parent / terminal records of EDTA
SOFA = dict(monomer_run='satellite_DNA', class_segment='repeat_region', motif_tract='microsatellite', E_element='repeat_region', compound_block='repeat_region',
            compound_module='repeat_region', interruption='sequence_feature', gap='gap')
NO_SUPPORT = 'compound_module_span_without_module_support'
LAYER_REGISTERS = {'E_element': 'E element copy (own register, decision CR2: never added to a category sum)', NO_SUPPORT: 'candidate module span: tested span without module support (decision CR7: kept, never counted as compound_module)',
                   'compound_block': 'block of the compound scan'}
SEG_OUT = 'class_segment_outside_catalogue_runs'
ALL_LAYERS = 'union_of_categories_E_element_class_segment_compound_block'


# ---------------------------------------------------------------------------------------------------- intervals (0-based, half-open)
def merge(iv):
    """sorted, disjoint cover of a list of (start, end); empty intervals dropped; abutting intervals joined"""
    out = []
    for s, e in sorted(iv):
        if e <= s: continue
        if out and s <= out[-1][1]:
            if e > out[-1][1]: out[-1] = (out[-1][0], e)
        else: out.append((s, e))
    return out


def bp(m): return sum(e - s for s, e in m)


# ---------------------------------------------------------------------------------------------------- atomic outputs
# Every output is written to <name>.tmp; the files of one genome are renamed together when the genome is complete (commit), the shared
# files (sources.tsv, params, comparison) after the last genome, DONE.json last of all. DONE.json is removed when a call starts, so a
# folder without DONE.json is an unfinished call. The stage runs in minutes: no internal checkpoint.
PENDING = []


def topen(path):
    PENDING.append(path); return open(path + '.tmp', 'w', encoding='utf-8', newline='\n')


def wr(path, cols, rows, comments=()):
    PENDING.append(path); return LC.wr(path + '.tmp', cols, rows, comments)


def commit():
    for p in PENDING: os.replace(p + '.tmp', p)
    PENDING.clear()


def count_lines(p):
    n = 0
    with open(p, 'rb') as fh:
        for b in iter(lambda: fh.read(1 << 24), b''): n += b.count(b'\n')
    return n


def intersect(a, b):
    """a, b merged -> merged intersection"""
    out = []; i = j = 0; na, nb = len(a), len(b)
    while i < na and j < nb:
        s = a[i][0] if a[i][0] > b[j][0] else b[j][0]; e = a[i][1] if a[i][1] < b[j][1] else b[j][1]
        if s < e: out.append((s, e))
        if a[i][1] <= b[j][1]: i += 1
        else: j += 1
    return out


def subtract(a, b):
    """a, b merged -> the part of a outside b (merged)"""
    out = []; j = 0; nb = len(b)
    for s, e in a:
        while j < nb and b[j][1] <= s: j += 1
        k = j; cur = s
        while k < nb and b[k][0] < e:
            if b[k][0] > cur: out.append((cur, b[k][0]))
            if b[k][1] > cur: cur = b[k][1]
            k += 1
        if cur < e: out.append((cur, e))
    return out


def exclusive(feats, prio, idof=str):
    """feats = [(start0, end, kind, key)] of ONE chromosome; prio = the kinds, first wins.
    -> U {kind: merged union}, X {kind: merged exclusive part}, pieces [(start0, end, kind, key)] sorted, A = merged union of all kinds.
    Inside a kind the base goes to the feature that starts first, then the longer one, then the smaller idof(key)."""
    by = {k: [] for k in prio}
    for f in feats: by[f[2]].append(f)
    U = {k: merge((f[0], f[1]) for f in by[k]) for k in prio}; X = {}; higher = []; pieces = []
    for k in prio:
        xs = X[k] = subtract(U[k], higher); higher = merge(higher + U[k]); j = 0; cur = -1; nx = len(xs)
        for s, e, _, key in sorted(by[k], key=lambda f: (f[0], -f[1], idof(f[3]))):
            a = s if s > cur else cur
            if e <= a: continue
            cur = e
            while j < nx and xs[j][1] <= a: j += 1
            i = j
            while i < nx and xs[i][0] < e:
                ps = a if a > xs[i][0] else xs[i][0]; pe = e if e < xs[i][1] else xs[i][1]
                if ps < pe: pieces.append((ps, pe, k, key))
                i += 1
    pieces.sort(key=lambda p: (p[0], p[1]))
    return U, X, pieces, higher


def depth_bp(lists):
    """lists = merged interval lists (one per category) -> {depth: bp} (depth = number of categories covering a base)"""
    ev = []
    for m in lists:
        for s, e in m: ev.append((s, 1)); ev.append((e, -1))
    ev.sort(); d = 0; prev = 0; out = collections.Counter()
    for pos, x in ev:
        if d and pos > prev: out[d] += pos - prev
        d += x; prev = pos
    return out


# ---------------------------------------------------------------------------------------------------- small helpers
def gtype(layer, kind):
    """GFF3 type (SOFA term): a gene-array run is a tandem_repeat, not satellite_DNA"""
    return 'tandem_repeat' if layer == 'monomer_run' and kind == 'gene_array' else SOFA.get(layer, 'sequence_feature')


def parse_priority(text):
    """the priority list: named kinds first (in the given order), then the kinds not named in the default order; E_element only when named"""
    names = [x.strip() for x in str(text or '').replace(';', ',').split(',') if x.strip()]
    bad = [x for x in names if x not in ALLOWED]
    if bad: sys.exit(f'!! --priority / report_priority: {bad} not in the allowed set {ALLOWED}')
    if len(set(names)) != len(names): sys.exit(f'!! --priority / report_priority: a category is named twice: {names}')
    return names + [k for k in KINDS if k not in names]


_SPECIAL = re.compile(r'[%;=&,\t\n]')


def esc(v):
    s = '' if v is None else str(v)
    if not _SPECIAL.search(s): return s
    for a, b in (('%', '%25'), (';', '%3B'), ('=', '%3D'), ('&', '%26'), (',', '%2C'), (TAB, '%09'), ('\n', ' ')): s = s.replace(a, b)
    return s


def attrs(pairs): return ';'.join(f'{k}={esc(v)}' for k, v in pairs if v not in (None, ''))


def pct(n, d): return round(100.0 * n / d, 4) if d else ''


def fnum(x):
    try: return float(x)
    except (TypeError, ValueError): return None


def mode(counter):
    """the value with the largest weight (ties: the smallest value as text)"""
    return sorted(counter.items(), key=lambda kv: (-kv[1], str(kv[0])))[0][0] if counter else ''


def tpl(t, G): return LC.norm(str(t).replace('{g}', G)) if t else ''


def read_fai(p):
    d = collections.OrderedDict()
    for l in open(p, encoding='utf-8'):
        f = l.rstrip('\n').split(TAB)
        if len(f) >= 2 and f[0]: d[f[0]] = int(f[1])
    return d


def read_bed(p, lens):
    """gap BED -> {chrom: merged intervals} (clipped to the chromosome; zero-length rows carry no base)"""
    d = collections.defaultdict(list); n = 0
    for l in open(p, encoding='utf-8'):
        f = l.rstrip('\n').split(TAB)
        if len(f) >= 3 and f[1].strip().isdigit() and f[2].strip().isdigit():
            n += 1; s, e = int(f[1]), min(int(f[2]), lens.get(f[0], int(f[2])))
            if e > s: d[f[0]].append((s, e))
    return {c: merge(v) for c, v in d.items()}, n


def load_te(p):
    """EDTA GFF3 -> {chrom: (array starts0, array ends)} unmerged (merged per chromosome when used), rows read, rows kept"""
    S = collections.defaultdict(lambda: array.array('q')); E = collections.defaultdict(lambda: array.array('q')); n = k = 0
    with (gzip.open(p, 'rt', encoding='utf-8') if p.endswith('.gz') else open(p, encoding='utf-8')) as fh:
        for l in fh:
            if l.startswith('#'): continue
            f = l.split(TAB, 5)
            if len(f) < 5: continue
            n += 1
            if f[2] in TE_SKIP: continue
            S[f[0]].append(int(f[3]) - 1); E[f[0]].append(int(f[4])); k += 1
    return S, E, n, k


def load_status(p):
    """a promoted evidence table -> ({run_id: text}, {array_id: text}, state note). Key: run_id, else locus_id, else object 'locus:<id>|<scope>'"""
    rows = LC.rd(p); byrun = collections.defaultdict(list); byarr = collections.defaultdict(list)
    if not rows or 'evidence_status' not in rows[0]: return {}, {}, 'no evidence_status column: not joined'
    for r in rows:
        st = r['evidence_status']
        if r.get('run_id'): byrun[r['run_id']].append(st)
        elif r.get('locus_id'): byarr[r['locus_id']].append(st + (f"({r['structure']})" if r.get('structure') else ''))
        elif r.get('object', '').startswith('locus:'):
            o = r['object'][6:].split('|'); byarr[o[0]].append(st + (f'({o[1]})' if len(o) > 1 else ''))
    J = lambda d: {k: '|'.join(sorted(set(v))) for k, v in d.items()}
    return J(byrun), J(byarr), f'joined by {"run_id" if byrun else "array id" if byarr else "nothing (no key column)"}'


def strand_of(rf):
    """(GFF strand, .out strand, strand_flag) of a run from its reverse_fraction"""
    if rf is None: return '.', '+', 'not_given_reported_forward'
    if rf == 0: return '+', '+', 'forward'
    if rf == 1: return '-', 'C', 'reverse'
    if rf > 0.5: return '-', 'C', 'mixed_majority_reverse'
    if rf < 0.5: return '+', '+', 'mixed_majority_forward'
    return '+', '+', 'mixed_tie_reported_forward'


def run_kind(r, lib, prio):
    """kind and route of one catalogue run (rules 1-7 of the module text); r['ov'] / r['rj_label'] come from the rejoin row of the run"""
    ec = r['element_class']
    if ec.startswith('gene_array'): return 'gene_array', 'catalogue_element_class_gene_array'
    if ec == 'unresolved': return 'unresolved', 'catalogue_element_class_unresolved'
    L = lib.get(r['family'])
    if L and L['state'] == 'uniform' and L['label'] in LC.LABELS: return L['label'], 'family_uniform_label'
    ov = collections.Counter()
    for x in (r.get('ov') or '').split(';'):
        if ':' in x:
            k, v = x.rsplit(':', 1)
            if v.isdigit(): ov[k if k in LC.LABELS else 'unresolved'] += int(v)
    if ov:
        rank = {k: i for i, k in enumerate(prio)}
        return sorted(ov.items(), key=lambda kv: (-kv[1], rank.get(kv[0], 99), kv[0]))[0][0], 'class_segments_under_run'
    if L and L['label'] in LC.LABELS: return L['label'], 'family_majority_label'
    if r.get('rj_label') in LC.LABELS: return r['rj_label'], 'dominant_class_label'
    return 'unresolved', 'no_label_available'


# ---------------------------------------------------------------------------------------------------- one genome
def report_genome(G, P, prio, top, SRC, OUT, note, status_tpl):
    t0 = time.time(); lens = read_fai(P['fai']); GL = sum(lens.values()); cats = list(prio); e_in = E_KIND in prio
    SRC.add(G, 'genome index (.fai): chromosome lengths', P['fai'], rows_in_file=len(lens))
    # ---- N bases
    if P['gaps'] and os.path.exists(P['gaps']):
        GAP, ng = read_bed(P['gaps'], lens); NB = sum(bp(v) for v in GAP.values())
        SRC.add(G, 'gap BED: N bases (denominator without N)', P['gaps'], rows_in_file=ng, note=f'{NB} bp of N in {sum(len(v) for v in GAP.values())} intervals (zero-length rows carry no base)')
    else:
        GAP = {}; NB = None; SRC.add(G, 'gap BED: N bases (denominator without N)', P['gaps'], note='ABSENT: the columns without N are blank')
    GN = GL - NB if NB is not None else None
    # ---- TE annotation (reported, never subtracted)
    if P['te'] and os.path.exists(P['te']):
        TS, TE_, nte, kte = load_te(P['te']); have_te = True
        SRC.add(G, 'EDTA TE annotation (overlap column; not subtracted)', P['te'], rows_in_file=nte, rows_in_scope=kte, note=f'feature types {", ".join(TE_SKIP)} not read (as the catalogue)')
    else:
        TS = TE_ = {}; have_te = False; SRC.add(G, 'EDTA TE annotation (overlap column; not subtracted)', P['te'], note='ABSENT: bp_overlapping_TE is blank')
    # ---- labelled family library
    lib = {}; plib = os.path.join(P['labels'], 'satDNA_library.tsv')
    if os.path.exists(plib):
        with open(plib, encoding='utf-8', newline='') as fh:
            for r in csv.DictReader((l for l in fh if not l.startswith('#')), delimiter=TAB):
                if r.get('genome') == G: lib[r.get('family') or r['library_id']] = dict(label=r.get('evidence_label', ''), state=r.get('evidence_label_state', ''), length=r.get('length_bp', ''), id=r['library_id'])
        SRC.add(G, 'labelled family library (satDNA_library.tsv)', plib, rows_in_file=len(lib), note='families of this genome; states: ' + ', '.join(f'{k} {v}' for k, v in sorted(collections.Counter(x['state'] for x in lib.values()).items())))
    else: SRC.add(G, 'labelled family library (satDNA_library.tsv)', plib, note='ABSENT: no run takes its kind from a family label (routes 3 and 5 not available)')
    # ---- catalogue
    pcat = os.path.join(P['cat'], f'59_catalogue_{G}.tsv'); RUN = {}; CATBY = collections.defaultdict(list); NOTREP = []
    if not os.path.exists(pcat): sys.exit(f'!! {pcat}: the catalogue is the one required input of the report')
    for r in LC.rd(pcat):
        d = dict(id=r['run_id'], chrom=r['chrom'], s=int(r['start0']), e=int(r['end']), family=r.get('family') or r.get('family_v46', ''), element_class=r.get('element_class', ''), array_id=(r.get('array_id') or '').split('~')[0],
                 unit=r.get('unit_bp', ''), n_conf=int(r.get('n_conf') or 0), n_all=sum(int(r.get(k) or 0) for k in ('n_conf', 'n_weak', 'n_junk')), ident=fnum(r.get('mean_identity_conf')), rf=fnum(r.get('reverse_fraction')),
                 disp=r.get('name_v46', ''), kind=None, ov='', rj_label='', binL='', binD='', in_rejoin=False, origin=(r.get('sequence_origin') or '').strip(), carry={k: (v or '').strip() for k, v in r.items() if k.startswith(CARRY_PREFIXES) and k != 'sequence_origin'})
        RUN[d['id']] = d
        if d['chrom'] not in lens: NOTREP.append((d, 'chromosome not in the .fai'))
        elif d['e'] <= d['s']: NOTREP.append((d, 'zero length'))
        else: CATBY[d['chrom']].append(d)
    SRC.add(G, 'catalogue runs of record (59_catalogue)', pcat, layer='monomer_run', rows_in_file=len(RUN), rows_in_scope=sum(len(v) for v in CATBY.values()), note=note)
    # ---- optional 5S classes of the families (rdna5s_classify.py: rdna5s_family_classes.tsv; a label, never a kind)
    R5S = {}; p5 = P.get('rdna5s', '')
    if p5 and os.path.exists(p5):
        t5 = LC.rd(p5); R5S = {r['family']: r['class_5S'] for r in t5 if r.get('genome') == G and r.get('class_5S')}
        SRC.add(G, '5S classes of the families (rdna5s_family_classes.tsv; column class_5S, the kind is not changed)', p5, rows_in_file=len(t5), rows_in_scope=len(R5S), note='joined by family name within the genome')
    else: SRC.add(G, '5S classes of the families (rdna5s_family_classes.tsv; column class_5S, the kind is not changed)', p5, note='ABSENT: class_5S is blank')
    # ---- optional evidence statuses (GFF3 attributes only; never a category)
    STAT = []
    for name, t in status_tpl:
        p = tpl(t, G)
        if os.path.exists(p):
            a, b, how = load_status(p); STAT.append((name, a, b)); SRC.add(G, f'evidence status table: {name} (GFF3 attribute {name}_status)', p, rows_in_file=LC.nrows(p), note=how)
        else: SRC.add(G, f'evidence status table: {name} (GFF3 attribute {name}_status)', p, note='ABSENT: no such attribute is written')
    # ---- outputs
    base = os.path.join(OUT, f'{G}.satDNA'); fo = topen(base + XV + '.out'); fg = topen(base + XV + '.gff3'); fb = topen(base + XV + '.bed'); fl = topen(base + '.layers.gff3'); fpg = topen(base + PRIMARY + '.gff3'); fpb = topen(base + PRIMARY + '.bed')
    fo.write('   SW   perc perc perc  query       position in query              matching        repeat              position in repeat\n'
             ' score   div. del. ins.  sequence    begin    end          (left)   repeat          class/family    begin   end    (left)       ID\n\n')
    for fh, what in ((fg, f'DERIVED EXCLUSIVE VIEW, not the source annotation (each base once; priority {" > ".join(prio)}; the priority is a proposal, decision CR1 is open)'),
                     (fpg, 'PRIMARY annotation, NON-exclusive: every category feature whole, one line per feature, overlap kept (decision CR1: counts first)'),
                     (fl, 'ALL layers of the rejoin, NON-exclusive (overlap kept); category features carry kind=')):
        fh.write('##gff-version 3\n' + ''.join(f'##sequence-region {c} 1 {n}\n' for c, n in lens.items()) + f'# satdna_report.py (SatChain v5.0): {G}; {what}\n' + (f'# {note}\n' if note else ''))
    # ---- accumulators
    Z = lambda: dict(features=0, feat_excl=0, pieces=0, union=0, excl=0, te_u=0, te_x=0, n_u=0, n_x=0, raw=0)
    LEV = collections.defaultdict(lambda: [0, 0, 0, 0]); LEVX = collections.Counter(); C4 = collections.defaultdict(lambda: [0, 0, 0, 0]); ORI = collections.defaultdict(lambda: [0, 0, 0, 0])   # features, raw bp, union bp, union bp on N
    CAT = {k: Z() for k in cats}; TOT = Z(); LAY = collections.defaultdict(lambda: [0, 0]); PAIR = collections.Counter(); DEPTH = collections.Counter(); CHROM = []; ROUTE = collections.defaultdict(lambda: [0, 0])
    LREG = collections.defaultdict(lambda: [0, 0, 0, 0]); C5 = collections.defaultdict(lambda: [0, 0, 0, 0])
    FAM = {}; BIN = collections.defaultdict(lambda: [0, 0, 0, 0]); out_id = [0]; counted = collections.Counter(); seen_run_rows = [0]
    cur = dict(chrom=None, feats=[], meta=[], lay=collections.defaultdict(list)); done = set()

    def addfeat(m, s, e):
        m.setdefault('origin', ''); m.setdefault('c5s', ''); m['otype'] = object_type(m['layer'], m.get('copies') if m['layer'] == 'monomer_run' else None); m['cr4'] = category_cr4(m['kind'], m['otype'])
        cur['meta'].append(m); cur['feats'].append((s, e, m['kind'], len(cur['meta']) - 1))

    def kind_of(r):
        if r['kind'] is None: r['kind'], r['route'] = run_kind(r, lib, prio)
        return r['kind']

    def run_meta(r):
        gs, os_, fl_ = strand_of(r['rf']); L = lib.get(r['family'])
        if not r['binL'] and fnum(r['unit']): r['binL'], r['binD'] = LC.size_bins(r['unit'])
        ex = [(f'{n}_status', a.get(r['id']) or b.get(r['array_id'])) for n, a, b in STAT]
        return dict(id=r['id'], layer='monomer_run', kind=r['kind'], family=r['family'], label=(L['label'] if L else r['rj_label']), unit=r['unit'], binL=r['binL'], binD=r['binD'], copies=r['n_conf'], copies_all=r['n_all'],
                    ident=r['ident'], gs=gs, os=os_, sflag=fl_, lib=(L['id'] if L else ''), ec=r['element_class'], disp=r['disp'], route=r['route'], rf=r['rf'], extra=ex + sorted(r['carry'].items()), origin=r['origin'], c5s=R5S.get(r['family'], ''))

    def finish(ch):
        """all features of chromosome ch are in cur: views, files, sums"""
        if ch is None: return
        done.add(ch); CL = lens.get(ch)
        for r in CATBY.get(ch, []):
            kind_of(r)
            if not r['in_rejoin']:      # a run without a row in the rejoin table: still reported, and written to the layers file here
                fl.write(TAB.join([ch, 'SatChain_v5.0', gtype('monomer_run', r['kind']), str(r['s'] + 1), str(r['e']), '.', strand_of(r['rf'])[0], '.',
                                   attrs([('ID', f'monomer_run.59_catalogue.{r["id"]}'), ('Name', r['family']), ('feature_id', r['id']), ('layer', 'monomer_run'), ('kind', r['kind']), ('kind_route', r['route']), ('object_type', object_type('monomer_run', r['n_conf'])), ('category_cr4', category_cr4(r['kind'], object_type('monomer_run', r['n_conf']))), ('sequence_origin', r['origin']), ('note', 'no row in the rejoin table')])]) + '\n')
            ROUTE[(r['route'], r['kind'])][0] += 1; ROUTE[(r['route'], r['kind'])][1] += r['e'] - r['s']
            addfeat(run_meta(r), r['s'], r['e'])
        if CL is None:
            if cur['feats'] or cur['lay']: print(f'WARNING {G}: {ch} is not in the .fai: its rejoin features are not reported', flush=True)
            counted['features_on_chromosomes_not_in_fai'] += len(cur['feats']); return
        feats = [(max(0, s), min(e, CL), k, i) for s, e, k, i in cur['feats'] if min(e, CL) > max(0, s)]; M = cur['meta']
        te = merge(zip(TS[ch], TE_[ch])) if have_te and ch in TS else []; gp = GAP.get(ch, [])
        U, X, pieces, A = exclusive(feats, cats, idof=lambda i: M[i]['id'])
        # --- category sums
        nfe = collections.Counter(); npc = collections.Counter(); xbp = collections.Counter()
        for s, e, k, i in pieces: npc[i] += 1; xbp[i] += e - s
        for i in npc: nfe[M[i]['kind']] += 1
        row = dict(genome=G, chrom=ch, length_bp=CL, N_bp=bp(gp) if NB is not None else '', length_nonN_bp=CL - bp(gp) if NB is not None else '')
        for k in cats:
            c = CAT[k]; u = bp(U[k]); x = bp(X[k]); c['features'] += sum(1 for f in feats if f[2] == k); c['feat_excl'] += nfe[k]; c['pieces'] += sum(1 for p in pieces if p[2] == k); c['union'] += u; c['excl'] += x
            c['te_u'] += bp(intersect(U[k], te)); c['te_x'] += bp(intersect(X[k], te)); c['n_u'] += bp(intersect(U[k], gp)); c['n_x'] += bp(intersect(X[k], gp)); row[f'{k}_union_bp'] = u; row[f'{k}_exclusive_bp'] = x
        # --- counts first (CR1 stage 1, CR6, CR4, 5S): raw summed length, registers of a kind and their intersection, object types, sequence origin
        gl = collections.defaultdict(list); g4 = collections.defaultdict(list); go = collections.defaultdict(list); g5 = collections.defaultdict(list)
        for s, e, k, i in feats:
            m = M[i]; CAT[k]['raw'] += e - s; TOT['raw'] += e - s; gl[(k, m['layer'])].append((s, e)); g4[(k, m['cr4'], m['otype'])].append((s, e))
            if m['origin']: go[(k, m['origin'])].append((s, e))
            if m['c5s']: g5[(k, m['c5s'])].append((s, e))
        for acc, grp in ((LEV, gl), (C4, g4), (ORI, go), (C5, g5)):
            for key, v in grp.items(): mm = merge(v); a4 = acc[key]; a4[0] += len(v); a4[1] += sum(e - s for s, e in v); a4[2] += bp(mm); a4[3] += bp(intersect(mm, gp))
        for k in cats:
            ls = [merge(v) for (kk, _), v in gl.items() if kk == k]
            if len(ls) > 1: LEVX[k] += sum(n for d, n in depth_bp(ls).items() if d >= 2)
            row[f'{k}_union_nonN_bp'] = bp(U[k]) - bp(intersect(U[k], gp)) if NB is not None else ''
        row['all_categories_nonN_bp'] = bp(A) - bp(intersect(A, gp)) if NB is not None else ''
        row['coverage_pct_nonN'] = pct(row['all_categories_nonN_bp'], CL - bp(gp)) if NB is not None else ''; row['headline_denominator'] = 'length_nonN_bp' if NB is not None else 'length_bp'
        a_ = bp(A); TOT['features'] += len(feats); TOT['feat_excl'] += len(npc); TOT['pieces'] += len(pieces); TOT['union'] += a_; TOT['excl'] += sum(e - s for s, e, _, _ in pieces); TOT['te_u'] += bp(intersect(A, te)); TOT['n_u'] += bp(intersect(A, gp))
        row.update(all_categories_bp=a_, pct_of_chromosome=pct(a_, CL), pct_of_chromosome_without_N=pct(a_, CL - bp(gp)) if NB is not None else '', bp_overlapping_TE=bp(intersect(A, te)) if have_te else ''); CHROM.append(row)
        for i, a in enumerate(cats):
            for b in cats[i + 1:]: PAIR[(a, b)] += bp(intersect(U[a], U[b]))
        for d, n in depth_bp([U[k] for k in cats]).items(): DEPTH[d] += n
        # --- layer lines
        lay = {n: merge(v) for n, v in cur['lay'].items()}; runs_u = merge((r['s'], r['e']) for r in CATBY.get(ch, []))
        for n, v in cur['lay'].items(): LAY[n][0] += len(v); LAY[n][1] += bp(lay[n])
        for n in LAYER_REGISTERS:
            if n in lay: a4 = LREG[n]; a4[0] += len(cur['lay'][n]); a4[1] += sum(e - s for s, e in cur['lay'][n] if e > s); a4[2] += bp(lay[n]); a4[3] += bp(intersect(lay[n], gp))
        if 'class_segment' in lay: LAY[SEG_OUT][1] += bp(subtract(lay['class_segment'], runs_u))
        LAY[ALL_LAYERS][1] += bp(merge(A + lay.get(E_KIND, []) + lay.get('class_segment', []) + lay.get('compound_block', [])))
        if not e_in and E_KIND in lay:
            for k in cats: PAIR[(k, E_KIND)] += bp(intersect(U[k], lay[E_KIND]))
            LAY[E_KIND + '|TE'][1] += bp(intersect(lay[E_KIND], te)); LAY[E_KIND + '|outside_all_categories'][1] += bp(subtract(lay[E_KIND], A))
        # --- families and size bins: union per group on this chromosome, exclusive bp from the pieces
        gf = collections.defaultdict(list); gb = collections.defaultdict(list)
        for s, e, k, i in feats:
            m = M[i]; key = (k, m['family']); gf[key].append((s, e)); gb[('legacy_v49', k, m['binL'] or 'not_given')].append((s, e)); gb[('design', k, m['binD'] or 'not_given')].append((s, e))
            F = FAM.get(key)
            if F is None: F = FAM[key] = dict(features=0, feat_excl=0, union=0, excl=0, te=0, n=0, c5s=collections.Counter(), origin=collections.Counter(), cr4=collections.Counter(), otype=collections.Counter(), conf=0, allc=0, unit=collections.Counter(), binL=collections.Counter(), binD=collections.Counter(), ec=collections.Counter(), disp=collections.Counter(), lib=m['lib'], layers=set())
            F['features'] += 1; F['conf'] += m['copies'] or 0; F['allc'] += m['copies_all'] or 0; w = e - s; F['layers'].add(m['layer'])
            if m['unit'] not in ('', None): F['unit'][str(m['unit'])] += w
            for a, b in (('binL', m['binL']), ('binD', m['binD']), ('ec', m['ec']), ('disp', m['disp']), ('origin', m['origin']), ('cr4', m['cr4']), ('otype', m['otype']), ('c5s', m['c5s'])):
                if b: F[a][b] += w
            if i in npc: F['feat_excl'] += 1; F['excl'] += xbp[i]
            BIN[('legacy_v49', k, m['binL'] or 'not_given')][2] += xbp[i]; BIN[('design', k, m['binD'] or 'not_given')][2] += xbp[i]
        for key, v in gf.items(): mm = merge(v); FAM[key]['union'] += bp(mm); FAM[key]['te'] += bp(intersect(mm, te)); FAM[key]['n'] += bp(intersect(mm, gp))
        for key, v in gb.items(): mm = merge(v); BIN[key][0] += len(v); BIN[key][1] += bp(mm); BIN[key][3] += bp(intersect(mm, gp))
        # --- PRIMARY annotation (decision CR1): every category feature whole, one line each, overlap kept
        for s, e, k, i in sorted(feats, key=lambda f: (f[0], f[1], M[f[3]]['layer'], str(M[f[3]]['id']))):
            m = M[i]; idn = m['ident']; rep = m['family'] or m['id']
            at = [('ID', f"{m['layer']}:{m['id']}"), ('Name', rep), ('kind', k), ('object_type', m['otype']), ('category_cr4', m['cr4']), ('evidence_label', m['label']), ('unit_bp', m['unit']), ('size_bin_legacy_v49', m['binL']), ('size_bin_design', m['binD']),
                  ('copies', m['copies']), ('copies_all', m['copies_all']), ('strand_flag', m['sflag']), ('layer', m['layer']), ('library_id', m['lib']), ('feature_id', m['id']), ('kind_route', m['route']), ('identity', 'not_measured' if idn is None else idn),
                  ('reverse_fraction', m['rf']), ('element_class', m['ec']), ('display_name', m['disp']), ('sequence_origin', m['origin']), ('class_5S', m['c5s']), ('bp_on_N', bp(intersect([(s, e)], gp)) if NB is not None else ''),
                  ('bp_in_derived_exclusive_view', xbp.get(i, 0)), ('view', 'primary_non_exclusive')] + m['extra']
            fpg.write(TAB.join([ch, 'SatChain_v5.0', gtype(m['layer'], k), str(s + 1), str(e), '.' if idn is None else f'{idn:.2f}', m['gs'], '.', attrs(at)]) + '\n')
            fpb.write(TAB.join([ch, str(s), str(e), f'{rep}|{k}', str(0 if idn is None else int(round(idn * 10))), m['gs'], k, m['id'], m['layer'], m['otype'], m['cr4']]) + '\n')
        # --- the three annotation files of the DERIVED exclusive view
        ids = {}; pn = collections.Counter(); wn = max(17, len(ch))
        for s, e, k, i in pieces:
            m = M[i]
            if i not in ids: out_id[0] += 1; ids[i] = out_id[0]
            pn[i] += 1; n = e - s; idn = m['ident']; div = 0.0 if idn is None else max(0.0, 100.0 - idn); u = fnum(m['unit']); ub = int(round(u)) if u and u >= 1 else n
            score = int(round(n * (100.0 - div) / 100.0)); rep = m['family'] or m['id']; cf = f'Satellite/{k}'
            rp = (f'({0})', str(ub), '1') if m['os'] == 'C' else ('1', str(ub), '(0)')
            fo.write(f'{score:6d} {div:5.1f} {0.0:4.1f} {0.0:4.1f}  {ch:<{wn}s} {s + 1:8d} {e:8d} {"(" + str(CL - e) + ")":>11s} {m["os"]} {rep:<15s} {cf:<27s} {rp[0]:>7s} {rp[1]:>7s} {rp[2]:>7s} {ids[i]:7d}\n')
            pid = m['id'] if npc[i] == 1 else f'{m["id"]}.p{pn[i]}'
            at = [('ID', pid), ('Name', rep), ('kind', k), ('evidence_label', m['label']), ('unit_bp', m['unit']), ('size_bin_legacy_v49', m['binL']), ('size_bin_design', m['binD']), ('copies', m['copies']), ('strand_flag', m['sflag']),
                  ('layer', m['layer']), ('library_id', m['lib']), ('feature_id', m['id']), ('out_id', ids[i]), ('kind_route', m['route']), ('identity', 'not_measured' if idn is None else idn), ('reverse_fraction', m['rf']),
                  ('copies_all', m['copies_all']), ('element_class', m['ec']), ('display_name', m['disp']), ('piece', pn[i]), ('pieces', npc[i]), ('object_type', m['otype']), ('category_cr4', m['cr4']), ('sequence_origin', m['origin']), ('class_5S', m['c5s']), ('view', 'derived_exclusive')] + m['extra']
            fg.write(TAB.join([ch, 'SatChain_v5.0', gtype(m['layer'], k), str(s + 1), str(e),
                               '.' if idn is None else f'{idn:.2f}', m['gs'], '.', attrs(at)]) + '\n')
            fb.write(TAB.join([ch, str(s), str(e), f'{rep}|{k}', str(0 if idn is None else int(round(idn * 10))), m['gs'], k, m['id']]) + '\n')
        for i, m in enumerate(M):
            if m['layer'] == 'monomer_run' and i not in npc:
                r = RUN[m['id']]; lo, hi = max(0, r['s']), min(r['e'], CL)
                by = [k for k in cats if k != m['kind'] and bp(intersect(U[k], [(lo, hi)]))]
                NOTREP.append((r, 'outside the chromosome length of the .fai' if hi <= lo else 'no base left in the exclusive view: covered by ' + ', '.join(by) if by else 'no base left in the exclusive view: covered by an earlier feature of the same kind'))

    # ---- stream the rejoin table (one chromosome at a time), write the layers file, collect the features
    pfe = os.path.join(P['rejoin'], f'feature_layers_{G}.tsv'); nrow = 0; lc = collections.Counter()
    if os.path.exists(pfe):
        with open(pfe, encoding='utf-8', newline='') as fh:
            ix = None
            for l in fh:
                if l.startswith('#'): continue
                f = l.rstrip('\n').rstrip('\r').split(TAB)
                if ix is None:
                    ix = {c: i for i, c in enumerate(f)}; miss = [c for c in ('chrom', 'start0', 'end', 'layer', 'feature_id') if c not in ix]
                    if miss: sys.exit(f'!! {pfe}: columns {miss} missing (rejoin_layers.py changed its header?)')
                    g = lambda f, c: f[ix[c]] if c in ix and ix[c] < len(f) else ''
                    continue
                ch = g(f, 'chrom')
                if ch != cur['chrom']:
                    finish(cur['chrom'])
                    if ch in done: sys.exit(f'!! {pfe}: chromosome {ch} comes back after another one: the table must be written one chromosome at a time (rejoin_layers.py does)')
                    cur = dict(chrom=ch, feats=[], meta=[], lay=collections.defaultdict(list))
                nrow += 1; s, e = int(g(f, 'start0')), int(g(f, 'end')); lay = g(f, 'layer'); fid = g(f, 'feature_id'); lc[lay] += 1; kind = ''; route = ''; ot = ''; og = ''; st = g(f, 'status'); fc = g(f, 'feature_class')
                if lay == 'monomer_run':
                    r = RUN.get(fid)
                    if r is None: counted['rejoin_run_rows_not_in_catalogue'] += 1
                    else:
                        r['in_rejoin'] = True; r['ov'] = g(f, 'evidence_label_overlap'); r['rj_label'] = g(f, 'evidence_label'); r['binL'] = g(f, 'size_bin_legacy_v49'); r['binD'] = g(f, 'size_bin_design')
                        kind = kind_of(r); route = r['route']; seen_run_rows[0] += 1; ot = object_type(lay, r['n_conf']); og = r['origin']
                elif lay == 'motif_tract':
                    kind = 'motif_tract'; mo = g(f, 'motif'); u = g(f, 'unit_bp'); sd = g(f, 'strand'); uu = fnum(u)
                    addfeat(dict(id=fid, layer=lay, kind=kind, family=f'({mo})n' if mo else fid, label='motif_tract', unit=u, binL=g(f, 'size_bin_legacy_v49'), binD=g(f, 'size_bin_design'), copies=int((e - s) // uu) if uu else None, copies_all=int((e - s) // uu) if uu else None,
                                 ident=100.0, gs=sd if sd in '+-' and sd else '.', os='C' if sd == '-' else '+', sflag={'+': 'forward', '-': 'reverse'}.get(sd, 'not_given_reported_forward'), lib=g(f, 'library_id'), ec='', disp='', route='layer_motif_tract', rf=None, extra=[]), s, e)
                elif lay == 'compound_module':
                    if fc == 'recurring_junction' or st.split(';')[0] == 'test=module_support':
                        kind = 'compound_module'; lid = g(f, 'library_id') or fid.split('|')[0]
                        addfeat(dict(id=fid, layer=lay, kind=kind, family=lid, label='compound_module', unit='', binL=g(f, 'size_bin_legacy_v49'), binD=g(f, 'size_bin_design'), copies=None, copies_all=None, ident=None, gs='.', os='+', sflag='not_given_reported_forward',
                                     lib=g(f, 'library_id'), ec='', disp='', route='layer_compound_module_' + ('recurring_junction' if fc == 'recurring_junction' else 'module_support'), rf=None, extra=[('module_status', st)]), s, e)
                    else: cur['lay'][NO_SUPPORT].append((s, e))
                elif lay == E_KIND:
                    cur['lay'][E_KIND].append((s, e))
                    if e_in:
                        kind = E_KIND; sd = g(f, 'strand')
                        addfeat(dict(id=fid, layer=lay, kind=kind, family=g(f, 'library_id') or fid.split('|')[0], label='', unit='', binL='', binD='', copies=None, copies_all=None, ident=None, gs=sd if sd in '+-' and sd else '.', os='C' if sd == '-' else '+',
                                     sflag={'+': 'forward', '-': 'reverse'}.get(sd, 'not_given_reported_forward'), lib=g(f, 'library_id'), ec='', disp='', route='layer_E_element', rf=None, extra=[('E_status', st)]), s, e)
                elif lay == 'class_segment':
                    cur['lay']['class_segment'].append((s, e)); cur['lay']['class_segment:' + (g(f, 'evidence_label') or 'no_label')].append((s, e))
                else: cur['lay'][lay].append((s, e))
                sd = g(f, 'strand')
                if kind and not ot: ot = object_type(lay, None)
                fl.write(TAB.join([ch, 'SatChain_v5.0', gtype(lay, kind), str(s + 1), str(max(e, s + 1)), '.', sd if sd in ('+', '-') else '.', '.',
                                   attrs([('ID', f'{lay}.{g(f, "source")}.{g(f, "source_row")}'), ('Name', g(f, 'library_id') or fid), ('feature_id', fid), ('layer', lay), ('kind', kind), ('kind_route', route), ('object_type', ot), ('category_cr4', category_cr4(kind, ot) if kind else ''), ('sequence_origin', og), ('zero_length', 'yes' if e <= s else ''), ('evidence_label', g(f, 'evidence_label')),
                                          ('evidence_label_overlap', g(f, 'evidence_label_overlap')), ('unit_bp', g(f, 'unit_bp')), ('size_bin_legacy_v49', g(f, 'size_bin_legacy_v49')), ('size_bin_design', g(f, 'size_bin_design')),
                                          ('library', g(f, 'library')), ('library_id', g(f, 'library_id')), ('feature_class', fc), ('status', st), ('motif', g(f, 'motif')), ('array_id', g(f, 'array_id')), ('monomer_class', g(f, 'monomer_class'))])]) + '\n')
        finish(cur['chrom'])
        SRC.add(G, 'rejoin feature layers (feature_layers)', pfe, rows_in_file=nrow, rows_in_scope=nrow, rows_written=nrow, note='rows per layer: ' + ', '.join(f'{k} {v}' for k, v in sorted(lc.items())))
    else: SRC.add(G, 'rejoin feature layers (feature_layers)', pfe, note='ABSENT: categories hold catalogue runs only; no motif_tract / compound_module / E_element features, every layer line is blank; run kinds without route 4 and 6')
    for ch in lens:                                 # chromosomes with catalogue runs and no row in the rejoin table
        if ch not in done and ch in CATBY: cur = dict(chrom=ch, feats=[], meta=[], lay=collections.defaultdict(list)); finish(ch)
    for fh in (fo, fg, fb, fl, fpg, fpb): fh.close()
    if LEGACY_NAMES[0]:                             # the names used until 2026-11-28 for the exclusive view (same bytes)
        for x in ('.out', '.gff3', '.bed'): shutil.copyfile(base + XV + x + '.tmp', base + x + '.tmp'); PENDING.append(base + x)
    # ---- states of the layers as the rejoin recorded them (absent is not zero)
    lstate = collections.defaultdict(set); psr = os.path.join(P['rejoin'], 'sources.tsv')
    for r in LC.rd(psr):
        if r.get('genome') in (G, 'all'):
            SRC.rows.append(dict(genome=G, source='as recorded by the rejoin: ' + r['source'], layer=r.get('layer', ''), state=r['state'], path=r['path'], rows_in_file=r.get('rows_in_file', ''), rows_in_scope=r.get('rows_in_scope', ''),
                                 rows_written=r.get('rows_written', ''), md5=r.get('md5', ''), note=r.get('note', '')))
            if r.get('layer'): lstate[r['layer']].add(r['state'])
    absent = {l for l, v in lstate.items() if v == {'absent'}}
    if not os.path.exists(pfe): absent = set(SOFA) - {'monomer_run'}
    # ---- checks of the views (the gate repeats them from the files)
    sx = sum(CAT[k]['excl'] for k in cats)
    if not (sx == TOT['union'] == TOT['excl']): sys.exit(f'!! {G}: exclusive lines sum to {sx} bp, pieces to {TOT["excl"]} bp, union of all categories {TOT["union"]} bp: they must be equal')
    # ---- tables
    com = [f'{G}: satDNA composition (satdna_report.py, SatChain v5.0). assembly {GL} bp in {len(lens)} sequences; N {NB if NB is not None else "not given"} bp; priority of the exclusive view: {" > ".join(prio)}',
           'table union: each category on its own, the lines overlap and do NOT add up. table exclusive: each base once, the lines add up to all_categories. table layer: other layers, never part of a sum',
           'bp_overlapping_TE is reported, not subtracted. A blank cell = the input is absent (see sources.tsv); it is not zero'] + ([note] if note else [])
    SC = ['genome', 'table', 'category', 'priority_rank', 'features', 'features_in_exclusive_view', 'pieces', 'bp', 'Mb', 'pct_of_assembly', 'pct_of_assembly_without_N', 'bp_overlapping_TE', 'pct_of_bp_overlapping_TE', 'bp_overlapping_N', 'note', 'bp_raw_summed', 'covered_nonN_bp', 'coverage_pct_nonN', 'headline_denominator']
    HD = 'assembly_without_N' if GN else 'assembly'            # decision CR3: the non-N assembly is the preferred denominator; both are kept
    def nonN(n, nn): return (n - nn, pct(n - nn, GN)) if (GN and nn != '' and n != '') else ('', '')
    def srow(table, cat, n, rank='', feats='', fx='', pieces='', te='', nn='', note_='', raw=''):
        if n == '': return dict(genome=G, table=table, category=cat, priority_rank=rank, note=note_)
        return dict(genome=G, table=table, category=cat, priority_rank=rank, features=feats, features_in_exclusive_view=fx, pieces=pieces, bp=n, Mb=round(n / 1e6, 4), pct_of_assembly=pct(n, GL), pct_of_assembly_without_N=pct(n, GN) if GN else '',
                    bp_overlapping_TE=te if have_te and te != '' else '', pct_of_bp_overlapping_TE=pct(te, n) if have_te and n and te != '' else '', bp_overlapping_N=nn if NB is not None and nn != '' else '', note=note_, bp_raw_summed=raw, covered_nonN_bp=nonN(n, nn)[0], coverage_pct_nonN=nonN(n, nn)[1], headline_denominator=HD if nonN(n, nn)[0] != '' else '')
    S = [srow('genome', 'assembly', GL, feats=len(lens), note_='sum of the .fai'), srow('genome', 'assembly_without_N', GN if GN is not None else '', note_='assembly minus the bp of the gap BED; the preferred denominator (decision CR3)' if GN is not None else 'gap BED absent'),
         srow('genome', 'assembly_N', NB if NB is not None else '', feats=sum(len(v) for v in GAP.values()) if NB is not None else '', note_='bp of N (gap BED; zero-length rows carry no base); features = N intervals' if NB is not None else 'gap BED absent')]
    for i, k in enumerate(cats, 1): c = CAT[k]; S.append(srow('union', k, c['union'], i, c['features'], te=c['te_u'], nn=c['n_u'], raw=c['raw']))
    S.append(srow('union', 'all_categories', TOT['union'], feats=TOT['features'], te=TOT['te_u'], nn=TOT['n_u'], raw=TOT['raw'], note_='union of every category feature (NOT the sum of the lines above)'))
    S.append(srow('union', 'bp_in_two_or_more_categories', sum(v for d, v in DEPTH.items() if d >= 2), note_='sum of the union lines minus all_categories counts a base once per extra category: ' + str(sum(CAT[k]['union'] for k in cats) - TOT['union'])))
    if not e_in:                                    # E_element: its own union line, outside all_categories and outside the exclusive sum
        if E_KIND in absent or not os.path.exists(pfe): S.append(srow('union', E_KIND, '', note_='E_element layer absent in the rejoin (see sources.tsv): not zero'))
        else: S.append(srow('union', E_KIND, LAY[E_KIND][1], feats=LAY[E_KIND][0], te=LAY[E_KIND + '|TE'][1], note_='E element copies on their own (they lie inside tracts and runs); NOT part of all_categories nor of the exclusive sum (the priority does not name E_element)'))
    for i, k in enumerate(cats, 1): c = CAT[k]; S.append(srow('exclusive', k, c['excl'], i, c['features'], c['feat_excl'], c['pieces'], te=c['te_x'], nn=c['n_x']))
    S.append(srow('exclusive', 'all_categories', sx, feats=TOT['features'], fx=TOT['feat_excl'], pieces=TOT['pieces'], te=TOT['te_u'], nn=TOT['n_u'], note_='sum of the exclusive lines = union of every category feature'))
    lnames = [E_KIND, 'class_segment'] + sorted(n for n in LAY if n.startswith('class_segment:')) + [SEG_OUT, 'compound_block', NO_SUPPORT, 'interruption', 'gap', ALL_LAYERS]
    lsrc = {E_KIND: E_KIND, 'compound_block': 'compound_block', NO_SUPPORT: 'compound_module', 'interruption': 'interruption', 'gap': 'gap', SEG_OUT: 'class_segment', ALL_LAYERS: ''}
    for n in lnames:
        src = lsrc.get(n, 'class_segment')
        if src in absent or (not os.path.exists(pfe)): S.append(srow('layer', n, '', note_='layer absent in the rejoin (see sources.tsv): not zero')); continue
        v = LAY.get(n, [0, 0]); nt = {E_KIND: 'E element copies (inside tracts and runs)' + ('' if not e_in else '; ALSO a category of the exclusive view in this call'), SEG_OUT: 'bp of class segments outside every catalogue run',
                                      NO_SUPPORT: 'tested module spans without module support: not in the category compound_module', ALL_LAYERS: 'union of all categories, E elements, class segments and compound blocks (not interruptions, not gaps)',
                                      'interruption': 'between runs (59e); not satDNA', 'gap': 'assembly gaps as rows of the rejoin (rows with N; a zero-length contig join is a row of 0 bp since 2026-11-29)'}.get(n, '')
        S.append(srow('layer', n, v[1], feats=v[0] if n not in (SEG_OUT, ALL_LAYERS) else '', te=LAY[E_KIND + '|TE'][1] if n == E_KIND and not e_in else '', note_=nt))
    wr(base +'.sum.tsv', SC, S, com)
    # families
    FC_ = ['genome', 'kind', 'rank_in_kind', 'family', 'display_name', 'element_class', 'library_id', 'layers', 'unit_bp', 'size_bin_legacy_v49', 'size_bin_design', 'features', 'features_in_exclusive_view', 'copies_confident', 'copies_all', 'bp_union', 'bp_exclusive',
           'pct_of_assembly_union', 'pct_of_assembly_exclusive', 'pct_of_assembly_without_N_exclusive', 'pct_of_kind_exclusive_bp', 'bp_overlapping_TE',
           'bp_union_nonN', 'pct_nonN_union', 'object_type', 'category_cr4', 'sequence_origin', 'class_5S']
    FR = []
    for k in cats:
        fam = sorted(((key[1], F) for key, F in FAM.items() if key[0] == k), key=lambda x: (-x[1]['excl'], -x[1]['union'], x[0]))
        for i, (name, F) in enumerate(fam, 1):
            FR.append(dict(genome=G, kind=k, rank_in_kind=i, family=name, display_name=mode(F['disp']), element_class=mode(F['ec']), library_id=F['lib'], layers=';'.join(sorted(F['layers'])), unit_bp=mode(F['unit']), size_bin_legacy_v49=mode(F['binL']),
                           size_bin_design=mode(F['binD']), features=F['features'], features_in_exclusive_view=F['feat_excl'], copies_confident=F['conf'], copies_all=F['allc'], bp_union=F['union'], bp_exclusive=F['excl'], pct_of_assembly_union=pct(F['union'], GL),
                           pct_of_assembly_exclusive=pct(F['excl'], GL), pct_of_assembly_without_N_exclusive=pct(F['excl'], GN) if GN else '', pct_of_kind_exclusive_bp=pct(F['excl'], CAT[k]['excl']), bp_overlapping_TE=F['te'] if have_te else '',
                           bp_union_nonN=F['union'] - F['n'] if NB is not None else '', pct_nonN_union=pct(F['union'] - F['n'], GN) if GN else '', object_type=mode(F['otype']), category_cr4=mode(F['cr4']), sequence_origin=mode(F['origin']), class_5S=mode(F['c5s'])))
    wr(base +'.families.tsv', FC_, FR, [f'{G}: one row per (kind, family). bp_union = bp covered by the features of the family in this kind; bp_exclusive = its bp in the exclusive view (priority {" > ".join(prio)}); the bp_exclusive of a kind add up to its exclusive line',
                                            'unit_bp / size bins / names: the value carrying the most bp in the family. copies_confident = n_conf of the catalogue (a tract: whole repeats); a family whose runs have several kinds has one row per kind'])
    CC = ['genome', 'chrom', 'length_bp', 'N_bp'] + [f'{k}_{v}_bp' for k in cats for v in ('union', 'exclusive')] + ['all_categories_bp', 'pct_of_chromosome', 'pct_of_chromosome_without_N', 'bp_overlapping_TE'] + [f'{k}_union_nonN_bp' for k in cats] + ['all_categories_nonN_bp', 'length_nonN_bp', 'coverage_pct_nonN', 'headline_denominator']
    have = {r['chrom'] for r in CHROM}
    for ch, n in lens.items():
        if ch not in have: CHROM.append(dict(genome=G, chrom=ch, length_bp=n, N_bp=bp(GAP.get(ch, [])) if NB is not None else '', all_categories_bp=0, pct_of_chromosome=0.0, pct_of_chromosome_without_N=0.0 if NB is not None else '', bp_overlapping_TE=0 if have_te else '', all_categories_nonN_bp=0 if NB is not None else '', length_nonN_bp=n - bp(GAP.get(ch, [])) if NB is not None else '', coverage_pct_nonN=0.0 if NB is not None else '', headline_denominator='length_nonN_bp' if NB is not None else 'length_bp', **{f'{k}_union_nonN_bp': (0 if NB is not None else '') for k in cats}, **{f'{k}_{v}_bp': 0 for k in cats for v in ('union', 'exclusive')}))
    order = {c: i for i, c in enumerate(lens)}; CHROM.sort(key=lambda r: order[r['chrom']])
    wr(base +'.by_chrom.tsv', CC, CHROM, [f'{G}: per chromosome; union = the category on its own, exclusive = each base once (priority {" > ".join(prio)}); all_categories_bp = sum of the exclusive columns'])
    BR = [dict(genome=G, rule_set=r, kind=k, size_bin=b, features=v[0], bp_union=v[1], bp_exclusive=v[2], pct_of_assembly_exclusive=pct(v[2], GL), pct_of_assembly_without_N_exclusive=pct(v[2], GN) if GN else '', bp_union_nonN=v[1] - v[3] if NB is not None else '', pct_nonN_union=pct(v[1] - v[3], GN) if GN else '')
          for (r, k, b), v in sorted(BIN.items(), key=lambda kv: (kv[0][0], cats.index(kv[0][1]), kv[0][2]))]
    wr(base +'.size_bins.tsv', ['genome', 'rule_set', 'kind', 'size_bin', 'features', 'bp_union', 'bp_exclusive', 'pct_of_assembly_exclusive', 'pct_of_assembly_without_N_exclusive', 'bp_union_nonN', 'pct_nonN_union'], BR,
          [f'{G}: kind x size bin under both rule sets of sizerule.py. The size bin is a REPORT column: no kind was decided by it. Bin of a run = bin of the primitive period of its dominant class (rejoin), else of the catalogue unit_bp'])
    OR = [dict(genome=G, category_a=a, category_b=b, bp_in_both=n, pct_of_assembly=pct(n, GL)) for (a, b), n in sorted(PAIR.items(), key=lambda kv: ((cats + [E_KIND]).index(kv[0][0]), (cats + [E_KIND]).index(kv[0][1])))]
    OR += [dict(genome=G, category_a=f'covered_by_{d}_categories', category_b='', bp_in_both=n, pct_of_assembly=pct(n, GL)) for d, n in sorted(DEPTH.items())]
    if not e_in and E_KIND not in absent and os.path.exists(pfe): OR.append(dict(genome=G, category_a=E_KIND, category_b='outside_all_categories', bp_in_both=LAY[E_KIND + '|outside_all_categories'][1], pct_of_assembly=pct(LAY[E_KIND + '|outside_all_categories'][1], GL)))
    wr(base +'.overlaps.tsv', ['genome', 'category_a', 'category_b', 'bp_in_both', 'pct_of_assembly'], OR, [f'{G}: bp in both categories of a pair (union views); rows covered_by_<n>_categories: bp by the number of categories on a base (E_element as a layer unless it is in the priority list)'])
    def crow(table, kind, name, v, unit='', otype='', note_=''):
        return dict(genome=G, table=table, kind=kind, name=name, object_type=otype, counting_unit=unit, features=v[0], bp_raw_summed=v[1], bp_union=v[2], covered_nonN_bp=v[2] - v[3] if NB is not None else '',
                    coverage_pct_nonN=pct(v[2] - v[3], GN) if GN else '', pct_of_assembly=pct(v[2], GL), headline_denominator=HD, note=note_)
    CR = [crow('register', k, lay, v, unit=UNIT.get(lay, lay)) for (k, lay), v in sorted(LEV.items(), key=lambda kv: (cats.index(kv[0][0]), kv[0][1]))]
    CR += [dict(genome=G, table='register', kind=k, name='in_two_or_more_registers', bp_union=n, pct_of_assembly=pct(n, GL), note='bp of the kind covered by features of two or more registers: counted once in the union line of the kind, once per register above') for k, n in sorted(LEVX.items(), key=lambda kv: cats.index(kv[0]))]
    CR += [crow('category_cr4', k, c4, v, otype=ot, note_=f'tandem organisation established = a catalogue run with >= {TANDEM_MIN_CONF} confident copies (proposal) or an exact tract') for (k, c4, ot), v in sorted(C4.items(), key=lambda kv: (cats.index(kv[0][0]), kv[0][1], kv[0][2]))]
    CR += [crow('sequence_origin', k, o, v, note_='sequence_origin of the catalogue (59_final_catalogue.py); the kind is not changed by it') for (k, o), v in sorted(ORI.items(), key=lambda kv: (cats.index(kv[0][0]), kv[0][1]))]
    CR += [crow('class_5S', k, o, v, note_='class of the 5S-bearing family (rdna5s_classify.py, a label layer); the kind is not changed by it') for (k, o), v in sorted(C5.items(), key=lambda kv: (cats.index(kv[0][0]), kv[0][1]))]
    for n, unit in LAYER_REGISTERS.items():
        src = 'compound_module' if n == NO_SUPPORT else n
        if src in absent or not os.path.exists(pfe): CR.append(dict(genome=G, table='layer_register', name=n, counting_unit=unit, note='layer absent in the rejoin (see sources.tsv): not zero'))
        else: CR.append(crow('layer_register', '', n, LREG[n], unit=unit, note_='a register of its own, outside every category sum; bp_raw_summed = sum of the feature lengths, bp_union = bp covered'))
    wr(base + '.counts.tsv', ['genome', 'table', 'kind', 'name', 'object_type', 'counting_unit', 'features', 'bp_raw_summed', 'bp_union', 'covered_nonN_bp', 'coverage_pct_nonN', 'pct_of_assembly', 'headline_denominator', 'note'], CR,
       [f'{G}: counts before any aggregation (decisions CR1 stage 1, CR3, CR4, CR6). table register: one row per kind and register (the layer the feature comes from), each with its own counting unit: rows of different registers are not added into one count',
        'bp_raw_summed = sum of the feature lengths (overlapping features counted each time); bp_union = bp covered; covered_nonN_bp = bp_union minus its bp on N; coverage_pct_nonN = covered_nonN_bp / assembly without N',
        'table layer_register: E element copies (CR2), candidate module spans (CR7) and compound blocks, each counted on its own; table class_5S: only with --rdna5s', 'table category_cr4: the object type (from the layer and the copies, never from an evidence status) beside the kind; unclassified_tandem_repeat = kind unresolved with tandem organisation established; table sequence_origin: 5S-derived, tRNA-derived ... of the catalogue'])
    cc = sorted({k for r in RUN.values() for k in r['carry']}); sine = next((k for k in cc if k.startswith('sine_')), None)
    wr(base + '.catalogue_labels.tsv', ['genome', 'run_id', 'chrom', 'start0', 'end', 'run_span_bp', 'span_basis', 'family', 'kind', 'element_class', 'sequence_origin', 'class_5S', 'sine_context'] + [k for k in cc if k != sine],
       [dict(dict(genome=G, run_id=r['id'], chrom=r['chrom'], start0=r['s'], end=r['e'], run_span_bp=r['e'] - r['s'], span_basis=SPAN_BASIS, family=r['family'], kind=r['kind'] or '', element_class=r['element_class'], sequence_origin=r['origin'],
                  class_5S=R5S.get(r['family'], ''), sine_context=(r['carry'].get(sine) or 'NOT_TESTED') if sine else 'NOT_TESTED'), **{k: r['carry'].get(k, '') for k in cc if k != sine})
        for r in sorted(RUN.values(), key=lambda r: (order.get(r['chrom'], 1 << 30), r['s'], r['id'])) if r['origin'] or R5S.get(r['family']) or r['element_class'].startswith('gene_array') or any(r['carry'].values())],
       [f'{G}: label columns of the catalogue and of the 5S class table, carried as they stand, one row per run that has any of them. The kind is NOT changed by a label',
        'run_span_bp = the span of the catalogue run (the array); a span of gene calls (e.g. a column rdna5s_* or gene_call_* of the catalogue) is a different quantity and keeps its own column',
        'element_class gene_array:* = a gene array of the catalogue; sequence_origin / class_5S = a satellite family carrying gene-derived sequence; sine_context NOT_TESTED = no SINE test was made (no run is called SINE-free)'])
    RR = [dict(genome=G, route=r, kind=k, runs=v[0], bp=v[1], pct_of_run_bp=pct(v[1], sum(x[1] for x in ROUTE.values()))) for (r, k), v in sorted(ROUTE.items())]
    wr(base +'.kind_routes.tsv', ['genome', 'route', 'kind', 'runs', 'bp', 'pct_of_run_bp'], RR, [f'{G}: how each catalogue run got its kind (rules 1-7 of satdna_report.py); bp = run bp'])
    wr(base +'.not_reported.tsv', ['genome', 'run_id', 'chrom', 'start0', 'end', 'bp', 'family', 'kind', 'reason'],
          [dict(genome=G, run_id=r['id'], chrom=r['chrom'], start0=r['s'], end=r['e'], bp=r['e'] - r['s'], family=r['family'], kind=r['kind'] or '', reason=why) for r, why in sorted(NOTREP, key=lambda x: (order.get(x[0]['chrom'], 1 << 30), x[0]['s'], x[0]['id']))],
          [f'{G}: catalogue runs without a line in {G}.satDNA.out, each with the reason (their bp is still in the union line of their kind and in {G}.satDNA.layers.gff3)'])
    for k, v in counted.items(): print(f'NOTE {G}: {k}: {v}', flush=True)
    write_sum_text(base + '.sum', G, GL, GN, NB, len(lens), prio, S, FR, top, have_te, note)
    commit()                                        # the files of this genome appear together, only when all are complete
    print(f'{G}: {TOT["features"]} category features, {TOT["pieces"]} pieces; union of all categories {TOT["union"]} bp = {pct(TOT["union"], GL)} % of {GL} bp; catalogue runs {len(RUN)}, not reported {len(NOTREP)}; '
          f'{round(time.time() - t0)} s; peak memory {LC.peak_mb()} MB', flush=True)
    return dict(genome=G, assembly_bp=GL, N_bp=NB, sequences=len(lens), seconds=round(time.time() - t0), catalogue_runs=len(RUN), not_reported=len(NOTREP), paths={k: LC.norm(v) for k, v in P.items()})


def write_sum_text(path, G, GL, GN, NB, nseq, prio, S, FR, top, have_te, note):
    """the text table, laid out like an EDTA .sum (Class / Count / bp / % blocks, then the per-family block)"""
    W = []; f2 = lambda v: '--' if v in ('', None) else f'{v:.2f}%'; n0 = lambda v: '--' if v in ('', None) else str(v)
    def block(title, table, total, foot):
        cnt = 'features_in_exclusive_view' if table == 'exclusive' else 'features'      # exclusive view: the features that keep at least one base
        W.extend([title, '=' * len(title), f'Genome: {G}', f'Total Sequences: {nseq}', f'Total Length: {GL} bp', f'Total Length without N: {n0(GN)} bp' + ('' if NB is not None else ' (gap BED absent)'),
                  f'{"Class":<22s} {"Count":>9s} {"bp":>13s} {"%genome":>9s} {"%genome_noN":>12s} {"bpInTE":>12s} {"%inTE":>8s}', f'{"=====":<22s} {"=====":>9s} {"========":>13s} {"=======":>9s} {"===========":>12s} {"======":>12s} {"=====":>8s}',
                  f'{"satDNA":<22s} {"--":>9s} {"--":>13s} {"--":>9s} {"--":>12s} {"--":>12s} {"--":>8s}'])
        for r in S:
            if r['table'] != table or r['category'] in ('all_categories', 'bp_in_two_or_more_categories') or (r['category'] == E_KIND and E_KIND not in prio): continue
            W.append(f'    {r["category"]:<18s} {n0(r.get(cnt)):>9s} {n0(r.get("bp")):>13s} {f2(r.get("pct_of_assembly")):>9s} {f2(r.get("pct_of_assembly_without_N")):>12s} {n0(r.get("bp_overlapping_TE")):>12s} {f2(r.get("pct_of_bp_overlapping_TE")):>8s}')
        t = next(r for r in S if r['table'] == table and r['category'] == 'all_categories')
        W.extend([' ' * 22 + '-' * 68, f'    {total:<18s} {n0(t.get(cnt)):>9s} {n0(t.get("bp")):>13s} {f2(t.get("pct_of_assembly")):>9s} {f2(t.get("pct_of_assembly_without_N")):>12s} {n0(t.get("bp_overlapping_TE")):>12s} {f2(t.get("pct_of_bp_overlapping_TE")):>8s}'])
        er = next((r for r in S if r['table'] == table and r['category'] == E_KIND), None)
        if er is not None and E_KIND not in prio:
            W.append(f'    {E_KIND + " *":<18s} {n0(er.get(cnt)):>9s} {"absent" if er.get("bp") in ("", None) else str(er["bp"]):>13s} {f2(er.get("pct_of_assembly")):>9s} {f2(er.get("pct_of_assembly_without_N")):>12s} {n0(er.get("bp_overlapping_TE")):>12s} {f2(er.get("pct_of_bp_overlapping_TE")):>8s}')
            foot = foot + '\n* E_element: own line, NOT in the total (the priority does not name it; E elements lie inside tracts and runs)'
        W.extend([foot, ''])
    W.extend([f'# {G}.satDNA.sum (satdna_report.py, SatChain v5.0). Layout of an EDTA .sum; nothing is masked: bp = bp annotated. TE overlap (bpInTE) is reported, not subtracted.'] + ([f'# {note}'] if note else []) + [''])
    two = next(r for r in S if r['category'] == 'bp_in_two_or_more_categories')
    block('satDNA Classes, UNION (each kind on its own; lines overlap and do NOT add up)', 'union', 'total (union)', f'bp in two or more kinds: {two["bp"]} ({f2(two["pct_of_assembly"])} of the genome)')
    block(f'satDNA Classes, EXCLUSIVE (each base once; priority {" > ".join(prio)})', 'exclusive', 'total (sum)', 'the lines add up to the total; the total equals the union total above\nDERIVED VIEW: the priority is a proposal (decision CR1 is open); the source annotation is <G>.satDNA.features.gff3 and the counts are in <G>.satDNA.counts.tsv')
    W.extend(['Layers (never part of a sum)', '============================', f'{"Layer":<60s} {"Count":>9s} {"bp":>13s} {"%genome":>9s} {"%genome_noN":>12s}', f'{"=====":<60s} {"=====":>9s} {"========":>13s} {"=======":>9s} {"===========":>12s}'])
    for r in S:
        if r['table'] == 'layer': W.append(f'{r["category"]:<60s} {n0(r.get("features")):>9s} {"absent" if r.get("bp") in ("", None) else str(r["bp"]):>13s} {f2(r.get("pct_of_assembly")):>9s} {f2(r.get("pct_of_assembly_without_N")):>12s}')
    W.extend(['', f'Repeat Stats (per kind: the {top} families with the most bp in the exclusive view, other families, total)', '============', f'Total Sequences: {nseq}', f'Total Length: {GL} bp',
              f'{"Kind / family":<44s} {"unit_bp":>8s} {"bin_v49":>10s} {"bin_design":>10s} {"Count":>7s} {"copies":>9s} {"bp(excl)":>12s} {"%genome":>9s} {"bp(union)":>12s} {"bpInTE":>10s}',
              f'{"================":<44s} {"=======":>8s} {"=======":>10s} {"==========":>10s} {"=====":>7s} {"======":>9s} {"========":>12s} {"=======":>9s} {"=========":>12s} {"======":>10s}'])
    for k in prio:
        rows = [r for r in FR if r['kind'] == k]; W.append(f'{k}')
        for r in rows[:top]:
            nm = r['family'] + (f' [{r["element_class"].split(":", 1)[1]}]' if ':' in (r['element_class'] or '') else '')
            W.append(f'  {nm[:42]:<42s} {str(r["unit_bp"])[:8]:>8s} {r["size_bin_legacy_v49"] or "--":>10s} {r["size_bin_design"] or "--":>10s} {r["features"]:>7d} {r["copies_confident"]:>9d} {r["bp_exclusive"]:>12d} {f2(r["pct_of_assembly_exclusive"]):>9s} {r["bp_union"]:>12d} {n0(r["bp_overlapping_TE"]):>10s}')
        rest = rows[top:]
        if rest: W.append(f'  {"other families (" + str(len(rest)) + ")":<42s} {"--":>8s} {"--":>10s} {"--":>10s} {sum(r["features"] for r in rest):>7d} {sum(r["copies_confident"] for r in rest):>9d} {sum(r["bp_exclusive"] for r in rest):>12d} {f2(pct(sum(r["bp_exclusive"] for r in rest), GL)):>9s} {"--":>12s} {"--":>10s}')
        W.append(f'  {"total " + k + " (" + str(len(rows)) + " families)":<42s} {"--":>8s} {"--":>10s} {"--":>10s} {sum(r["features"] for r in rows):>7d} {sum(r["copies_confident"] for r in rows):>9d} {sum(r["bp_exclusive"] for r in rows):>12d} {f2(pct(sum(r["bp_exclusive"] for r in rows), GL)):>9s} {"--":>12s} {"--":>10s}')
    with topen(path) as fh: fh.write('\n'.join(W) + '\n')


def write_compare(OUT, order):
    """the genomes side by side, from every <G>.satDNA.sum.tsv of the folder"""
    T = {}
    for p in sorted(glob.glob(os.path.join(OUT, '*.satDNA.sum.tsv'))):
        rows = LC.rd(p)
        if rows: T[rows[0]['genome']] = rows
    GS = [g for g in order if g in T] + sorted(g for g in T if g not in order); keys = []; D = {}
    for g in GS:
        for r in T[g]:
            k = (r['table'], r['category'])
            if k not in D: keys.append(k); D[k] = {}
            D[k][g] = r
    vals = ['features', 'bp', 'Mb', 'pct_of_assembly', 'pct_of_assembly_without_N', 'bp_overlapping_TE']
    R = [dict(table=k[0], category=k[1], **{f'{g}_{v}': D[k].get(g, {}).get(v, '') for g in GS for v in vals}) for k in keys]
    wr(os.path.join(OUT, 'satDNA.sum.compare.tsv'), ['table', 'category'] + [f'{g}_{v}' for v in vals for g in GS], R,
          ['satDNA composition, genomes side by side (from <G>.satDNA.sum.tsv). union lines overlap; exclusive lines add up; a blank cell = input absent or category not in that genome\'s call'])
    return GS


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--genomes', nargs='*'); ap.add_argument('--run', default=''); ap.add_argument('--out', default=''); ap.add_argument('--priority', default=''); ap.add_argument('--top', type=int, default=10)
    for k in ('cat', 'rejoin', 'labels', 'fai', 'gaps', 'te-gff', 'note'): ap.add_argument('--' + k, default='')
    ap.add_argument('--rdna5s', default='', help='rdna5s_family_classes.tsv of rdna5s_classify.py (default: <run>/rdna5s/rdna5s_family_classes.tsv when present): column / attribute class_5S; no kind changes')
    ap.add_argument('--legacy-names', action='store_true', help='also write the derived exclusive view under its old names <G>.satDNA.out / .gff3 / .bed')
    ap.add_argument('--status', nargs='*', default=[], help='name=<table with evidence_status; {g} = genome>: GFF3 attribute <name>_status')
    a = ap.parse_args(); GEN = a.genomes or sc5.genomes(); t00 = time.time(); LEGACY_NAMES[0] = a.legacy_names
    def R():
        return LC.norm(a.run or sc5.run_root())
    OUT = LC.norm(a.out or f'{R()}/satdna_report'); CATD = a.cat or f'{R()}/run/cat59'; RJ = a.rejoin or f'{R()}/rejoin'; LB = a.labels or f'{R()}/satlib_labels'
    ptxt = a.priority or sc5.switch('report_priority', '') or ','.join(KINDS); prio = parse_priority(ptxt)
    psrc = '--priority' if a.priority else 'SATCHAIN_REPORT_PRIORITY' if os.environ.get('SATCHAIN_REPORT_PRIORITY') else 'settings.toml [switches] report_priority' if sc5.switch('report_priority', '') else 'default'
    status = []
    for x in a.status:
        if '=' not in x: sys.exit(f'!! --status {x}: expected name=<path>')
        status.append(tuple(x.split('=', 1)))
    os.makedirs(OUT, exist_ok=True); SRC = LC.Sources(''); INFO = []; pdone = os.path.join(OUT, 'DONE.json')
    if os.path.exists(pdone): os.remove(pdone)      # this call is not finished until DONE.json is written again, last
    print(f'satdna_report: priority {" > ".join(prio)} ({psrc}); out {OUT}', flush=True)
    for G in GEN:
        P = dict(cat=LC.norm(CATD), rejoin=LC.norm(RJ), labels=LC.norm(LB))
        P['fai'] = tpl(a.fai, G) or sc5.fasta(G) + '.fai'
        P['gaps'] = tpl(a.gaps, G) or sc5.g(G, 'gaps', '')
        te = tpl(a.te_gff, G) or sc5.g(G, 'te_gff', '')
        if not te:
            try:
                import satpaths; te = satpaths.func_path(sc5.path('func_root', ''), G, '_repeats_EDTA', f'fClaHyb_{G}.TEanno.sorted.gff3.gz', required=False) or ''
            except Exception: te = ''
        P['te'] = LC.norm(te); P['rdna5s'] = LC.norm(tpl(a.rdna5s, G) or f'{R()}/rdna5s/rdna5s_family_classes.tsv')
        INFO.append(report_genome(G, P, prio, a.top, SRC, OUT, a.note, status))
    # sources of the genomes of this call replace their old rows; rows of other genomes are kept
    ps = os.path.join(OUT, 'sources.tsv'); kept = [r for r in LC.rd(ps) if r.get('genome') not in GEN]
    SRC.rows = kept + SRC.rows; wr(ps, LC.Sources.COLS, SRC.rows)
    pj = os.path.join(OUT, 'satdna_report_params.json'); old = json.load(open(pj, encoding='utf-8')) if os.path.exists(pj) else {}
    per = {k: v for k, v in old.get('genomes', {}).items() if k not in GEN and v.get('priority') == prio}; per.update({i['genome']: dict(i, priority=prio) for i in INFO})
    GS = write_compare(OUT, sc5.all_genomes() if not a.genomes else GEN)
    PAR = dict(priority=prio, priority_source=psrc, priority_state='PROPOSAL: decision CR1 (reporting choice) is open; the primary annotation and the counts do not depend on the priority', primary_annotation=['<G>.satDNA' + PRIMARY + '.gff3', '<G>.satDNA' + PRIMARY + '.bed', '<G>.satDNA.counts.tsv'],
               derived_views=['<G>.satDNA' + XV + x for x in ('.out', '.gff3', '.bed')], legacy_names=a.legacy_names, tandem_min_conf_PROPOSAL=TANDEM_MIN_CONF, allowed_categories=ALLOWED, top=a.top, note=a.note, out=OUT, genomes=per, compare=GS, size_rule_active=sizerule.active(), peak_memory_mb=LC.peak_mb())
    with topen(pj) as fh: json.dump(PAR, fh, indent=1)
    commit()
    # ---- DONE.json, last: the inputs (md5 and stat, from sources.tsv of this call) and every output with its bytes and line count
    me = os.path.abspath(__file__); ins = []
    for r in SRC.rows:
        if r.get('genome') not in GEN or r.get('source', '').startswith('as recorded by the rejoin'): continue
        p = r['path']; st = os.stat(p) if p and os.path.isfile(p) else None
        ins.append(dict(genome=r['genome'], source=r['source'], path=p, state=r['state'], md5=r.get('md5', ''), bytes=st.st_size if st else None, mtime=int(st.st_mtime) if st else None, rows_in_file=r.get('rows_in_file', '')))
    outs = []
    for f in sorted(os.listdir(OUT)):
        p = os.path.join(OUT, f)
        if os.path.isfile(p) and not f.endswith('.tmp') and f != 'DONE.json': outs.append(dict(file=f, bytes=os.path.getsize(p), lines=count_lines(p)))
    with topen(pdone) as fh:
        json.dump(dict(stage='satdna_report', finished=time.strftime('%Y-%m-%d %H:%M:%S'), genomes_of_this_call=GEN, priority=prio, priority_source=psrc, script=LC.norm(me), script_md5=LC.md5(me),
                       inputs=ins, outputs=outs, seconds=round(time.time() - t00)), fh, indent=1)
    commit()
    print(f'-> {OUT}: primary <G>.satDNA.features.gff3 / .bed, .counts.tsv; derived <G>.satDNA.exclusive_view.out / .gff3 / .bed; .layers.gff3 / .sum / .sum.tsv / .families.tsv / .by_chrom.tsv / .size_bins.tsv / .overlaps.tsv / .kind_routes.tsv / .not_reported.tsv, satDNA.sum.compare.tsv, sources.tsv; '
          f'{round(time.time() - t00)} s; peak memory {LC.peak_mb()} MB', flush=True)


if __name__ == '__main__':
    main()
