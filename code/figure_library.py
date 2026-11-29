#!/usr/bin/env python3
"""figure_library.py (SatChain v5.0; NEW 2026-11-29; decisions DG2 and DG3): the reusable figure library. Real-data renderers driven by a
manifest, author-editable selection files, comparison scopes, stable internal figure ids. EXPLORATION FIRST: every picture is drawn
from a table of the run and says so; nothing is selected for the manuscript here, and no Extended Data number is given (DG3).

SELECTION FILES (tab-separated; headers of OPEN_DECISIONS/DG2_TEMPLATE_*.tsv; default folder config/figure_library, --select DIR)
  datasets.tsv    genome_id, species_id, assembly_id, assembly_fasta, satchain_root [+ optional gaps_bed, step03_dirs, defs_dir]
                  absent file: the genomes of the SatChain config (one dataset per genome, root = the run root)
  groups.tsv      group_id, genome_id, membership_role, include          (a genome can be in several groups)
  contrasts.tsv   contrast_id, left_group_id, right_group_id, comparison_mode (within_species | between_species | custom_between_groups)
  chrom_list.tsv  selection_id, genome_id, chromosome_id                 (per genome; a chromosome name never links two genomes)
  Validation (command validate; also before plan / render): ids exist, no duplicated membership, species and assembly given, a
  within_species contrast holds one species, a between_species contrast no shared species, chromosomes in the genome's .fai, no two
  requests with the same id. A problem is a row of selection_problems.tsv with its reason; an ERROR stops plan / render.

FIGURE TYPES (command types; table 00_inventory/figure_types.tsv). Renderers of this file, all from run tables:
  family_alignment      per-position profile of one unit (family / subfamily / letter): base frequencies, divergence, gaps, insertions,
                        coverage                                   <- sat_profiles/sat_profiles_positions_<G>.tsv.gz
  class_jsd_heatmap     Jensen-Shannon divergence between the 4-mer profiles of the monomer-class consensus sequences of one family
                        (profiles circular and strand-symmetric); POS- the same class rotated and reverse-complemented (0 expected),
                        NEG- the same class with shuffled bases   <- defs classes_families.tsv + step-03 03_array_consensus.tsv
  hor_slots             ordered slots of the copies of one array: slot, strand, HOR unit, complete or not, assembly gaps
                                                                   <- step-03 03_subunit_slots.tsv + 03_monomer_copies.tsv (+ hor_calls)
  subfamily_hierarchy   family > subfamily (V) > letter (L), widths = confident bp, letters with variants marked
                                                                   <- defs families.tsv, subfamilies.tsv, letters.tsv (+ letter_variants.tsv)
  composition_counts    counts of the composition report per register, per genome, per group, per contrast or per chromosome list:
                        one mark per genome, never pooled          <- satdna_report/<G>.satDNA.counts.tsv, .sum.tsv, .by_chrom.tsv
  The other producers of the repository (ed_levels_figures.py, subunit_msa_figure.py, plot53_array.py, plot53b_units.py, the method
  diagram) are listed in figure_types.tsv with their audit state; they are not called from here until audited against v5 tables.
SCOPES  single_genome, per_species, within_species, between_species, custom_groups, chromosomes. The four sequence-level types are
  per genome; composition_counts takes every scope. Genomes of one species are never counted as species replicates: marks stay per
  genome, the species is a label, and groups that share a genome are flagged in the manifest row.

LIBRARY (--library DIR; default <run>/FIGURE_LIBRARY_v50)
  00_inventory/figure_types.tsv, datasets_resolved.tsv, selection_problems.tsv, figures_manifest.tsv (columns of the DG2 template),
               inputs_used.tsv (per figure: every result table read, with md5, AND its own source-data table, role figure_source_data, with md5:
               figure id -> source-data table -> result tables and checksums; read by code/export_package.py), render_failures.tsv, figure_ids.tsv (DG3 registry), figure_placement_map.tsv (DG3 mapping layer)
  01_exploration/<scope>/<scope id>/<figure_type>/<figure_id>__<version>__<source checksum>.{png,pdf,tsv}   (PNG 450 dpi; --svg adds SVG)
  02_candidate_panels, 03_curated_extended_data, 04_curated_main_text   filled only by command curate (a copy; the source stays)
  05_captions_and_receipts/<figure_id>.md   caption draft (EXPLORATORY; ED number UNASSIGNED) and receipt
STABLE IDS (DG3)  figure_id = SCF_<type code>_<10 hex of sha1(figure key)>; the key is the figure type, the scope, the scope id and the
  unit (never a version, a date, an order or a manuscript number), so a re-render, another order of requests or a curation keeps the
  id. figure_placement_map.tsv links ids to manuscript_location / figure_number / panel_letter; a target is UNASSIGNED until the
  author fixes the list; command place validates it (unknown ids, two ids on one target label, one id twice in one mapping version).
STATES  render_status PENDING_INPUT | ELIGIBLE | RENDERED | SKIPPED_MISSING_INPUT | FAILED_VALIDATION; a missing input is never drawn.
  curation_status UNREVIEWED | CANDIDATE | SELECTED_ED | SELECTED_MAIN | EXCLUDED_WITH_REASON (command curate; the reason is kept).
usage: figure_library.py validate|types|plan|render|curate|place [--select DIR] [--library DIR] [--types t ...] [--scopes s ...]
                         [--genomes G ...] [--unit U ...] [--top N] [--figure-id ID ...] [--svg] [--draft-dpi N] [--status S --reason TEXT]
       no argument is needed for the defaults: the genomes of the config, the run root, every type, the largest units (--top)."""
import argparse, collections, csv, glob, gzip, hashlib, json, math, os, random, shutil, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
csv.field_size_limit(1 << 30)
TAB = '\t'
VERSION = 'figlib-1.0.0'
MAN_COLS = ['figure_id', 'figure_type', 'scope', 'group_id', 'contrast_id', 'selection_id', 'genome_ids', 'species_ids', 'chromosome_ids', 'data_source', 'source_checksum', 'method_version', 'n_units', 'denominator', 'evidence_status',
            'render_status', 'tsv_path', 'png_path', 'vector_path', 'question', 'observation', 'limitations', 'curation_status']
RENDER_STATES = ('PENDING_INPUT', 'ELIGIBLE', 'RENDERED', 'SKIPPED_MISSING_INPUT', 'FAILED_VALIDATION')
CURATION = ('UNREVIEWED', 'CANDIDATE', 'SELECTED_ED', 'SELECTED_MAIN', 'EXCLUDED_WITH_REASON')
SCOPES = ('single_genome', 'per_species', 'within_species', 'between_species', 'custom_groups', 'chromosomes')
MODES = ('within_species', 'between_species', 'custom_between_groups')
REQ = dict(datasets=['genome_id', 'species_id', 'assembly_id', 'assembly_fasta', 'satchain_root'], groups=['group_id', 'genome_id', 'membership_role', 'include'],
           contrasts=['contrast_id', 'left_group_id', 'right_group_id', 'comparison_mode'], chrom_list=['selection_id', 'genome_id', 'chromosome_id'])
PLACE_COLS = ['figure_id', 'panel_key', 'manuscript_location', 'figure_number', 'panel_letter', 'mapping_version', 'state', 'note']
UNASSIGNED = 'UNASSIGNED'
DPI = 450                       # house rule: >= 450
DRAFT = [0]                     # --draft-dpi N: a quick look below the house rule; the file name ends in __draft<N>, the footer and the manifest row say so
# ---- display defaults (PROPOSALS: display only, no result depends on them; each is written into the figure and its data table)
DEFAULT_TOP = 4                 # units rendered per genome and type when no --unit is given
MAX_CLASSES = 40                # classes shown in one JSD heatmap (the largest by copies; the total is written in the figure)
MAX_COPIES = 240                # copies shown in one slot diagram (the first in genome order; the total is written in the figure)
K_JSD = 4                       # k of the class profiles (the method diagram names 4-mer profiles)
HOR_DEFAULT_CHROM = 'LG20'      # decision DG2: the LG20 slot diagram is the default; another array with --unit
NUC = {'A': '#2E8B57', 'C': '#3B5BDB', 'G': '#D08C6E', 'T': '#C0392B', 'N': '#A7AEB3', 'gap': '#E5E7EB'}
PAL = ['#283B7C', '#83251D', '#3F7F74', '#9A7B12', '#6B5B95', '#D08C6E', '#71A29C', '#95BADD', '#B9A25A', '#4a9a5f', '#9b5f9b', '#7C8B97']
NAVY = '#17252D'; MUTED = '#6B7680'; RED = '#b91c1c'
TYPE_CODE = dict(family_alignment='FAL', class_jsd_heatmap='JSD', hor_slots='HOR', subfamily_hierarchy='HIE', composition_counts='CMP')


# ---------------------------------------------------------------------------------------------------- small helpers
def norm(p): return str(p).replace('\\', '/')


def rd(path):
    op = gzip.open if str(path).endswith('.gz') else open
    with op(path, 'rt', encoding='utf-8', newline='') as fh: return list(csv.DictReader((l for l in fh if not l.startswith('#')), delimiter=TAB))


def stream(path):
    op = gzip.open if str(path).endswith('.gz') else open
    with op(path, 'rt', encoding='utf-8', newline='') as fh: yield from csv.DictReader((l for l in fh if not l.startswith('#')), delimiter=TAB)


def wr(path, cols, rows, comments=()):
    os.makedirs(os.path.dirname(path) or '.', exist_ok=True)
    with open(path + '.tmp', 'w', encoding='utf-8', newline='\n') as fh:
        for c in comments: fh.write('# ' + c + '\n')
        fh.write(TAB.join(cols) + '\n')
        for r in rows: fh.write(TAB.join('' if r.get(c) is None else str(r.get(c)).replace('\t', ' ').replace('\n', ' ') for c in cols) + '\n')
    os.replace(path + '.tmp', path)


def md5(path):
    h = hashlib.md5()
    with open(path, 'rb') as fh:
        for b in iter(lambda: fh.read(1 << 22), b''): h.update(b)
    return h.hexdigest()


def fnum(x, d=None):
    try: return float(x)
    except (TypeError, ValueError): return d


def figure_key(ftype, scope, scope_id, unit): return '|'.join((ftype, scope, str(scope_id), str(unit)))


def figure_id(key): return f"SCF_{TYPE_CODE[key.split('|')[0]]}_{hashlib.sha1(key.encode('utf-8')).hexdigest()[:10]}"


def yes(v): return str(v).strip().lower() in ('1', 'yes', 'y', 'true', 'include', '')


# ---------------------------------------------------------------------------------------------------- selection files
class Selection:
    """datasets, groups, contrasts, chromosome lists; problems = [(severity, file, row, id, problem)]"""
    def __init__(self, folder=''):
        self.folder = folder; self.problems = []; self.datasets = collections.OrderedDict(); self.groups = collections.OrderedDict(); self.contrasts = collections.OrderedDict(); self.chroms = collections.OrderedDict(); self.from_config = False
        T = {}
        for name in REQ:
            p = os.path.join(folder, name + '.tsv') if folder else ''
            if p and os.path.exists(p):
                rows = rd(p); cols = list(rows[0]) if rows else open(p, encoding='utf-8').readline().rstrip('\n').split(TAB); miss = [c for c in REQ[name] if c not in cols]
                if miss: self.err(name, 0, '', f'columns missing: {miss} (template header: {REQ[name]})'); rows = []
                T[name] = rows
            else: T[name] = None
        if T['datasets'] is None: self.config_datasets()
        else:
            for i, r in enumerate(T['datasets'], 1):
                g = r['genome_id'].strip()
                if not g: self.err('datasets', i, '', 'empty genome_id'); continue
                if g in self.datasets: self.err('datasets', i, g, 'genome_id given twice'); continue
                if not r['species_id'].strip() or not r['assembly_id'].strip(): self.err('datasets', i, g, 'species_id and assembly_id must be given (a genome id is not a species id)')
                self.datasets[g] = {k: (v or '').strip() for k, v in r.items()}
        for g, d in self.datasets.items():
            if not d.get('satchain_root') or not os.path.isdir(d['satchain_root']): self.warn('datasets', 0, g, f"satchain_root not found ({d.get('satchain_root', '')}): its figures will be SKIPPED_MISSING_INPUT")
            d['_fai'] = self.read_fai(d.get('assembly_fasta', ''))
        seen = set()
        for i, r in enumerate(T['groups'] or [], 1):
            gid, g = r['group_id'].strip(), r['genome_id'].strip()
            if not gid or not g: self.err('groups', i, gid, 'empty group_id or genome_id'); continue
            if (gid, g) in seen: self.err('groups', i, gid, f'membership of {g} given twice'); continue
            seen.add((gid, g))
            if g not in self.datasets: self.err('groups', i, gid, f'genome {g} is not in datasets.tsv'); continue
            if str(r['include']).strip().lower() not in ('1', '0', 'yes', 'no', 'y', 'n', 'true', 'false', ''): self.err('groups', i, gid, f"include = {r['include']}: expected yes / no"); continue
            self.groups.setdefault(gid, [])
            if yes(r['include']): self.groups[gid].append(dict(genome_id=g, role=r['membership_role'].strip() or 'member'))
        for gid, m in self.groups.items():
            if not m: self.warn('groups', 0, gid, 'no included member')
        for i, r in enumerate(T['contrasts'] or [], 1):
            cid, a, b, mode = (r[k].strip() for k in REQ['contrasts'])
            if not cid: self.err('contrasts', i, '', 'empty contrast_id'); continue
            if cid in self.contrasts: self.err('contrasts', i, cid, 'contrast_id given twice'); continue
            bad = [x for x in (a, b) if x not in self.groups]
            if bad: self.err('contrasts', i, cid, f'group {bad} is not in groups.tsv'); continue
            if mode not in MODES: self.err('contrasts', i, cid, f'comparison_mode {mode}: expected one of {MODES}'); continue
            if a == b: self.err('contrasts', i, cid, 'the two groups are the same: ask for the group itself (scope custom_groups), not for a contrast'); continue
            sa, sb = self.species_of(a), self.species_of(b); shared = sorted(set(self.members(a)) & set(self.members(b)))
            if mode == 'within_species' and len(sa | sb) != 1: self.err('contrasts', i, cid, f'within_species asked, but the groups hold the species {sorted(sa | sb)}'); continue
            if mode == 'between_species' and sa & sb: self.err('contrasts', i, cid, f'between_species asked, but both groups hold {sorted(sa & sb)}'); continue
            if shared: self.warn('contrasts', i, cid, f'the groups share the genomes {shared}: the two sides are not independent')
            self.contrasts[cid] = dict(left=a, right=b, mode=mode, shared=shared)
        seen = set()
        for i, r in enumerate(T['chrom_list'] or [], 1):
            sid, g, c = (r[k].strip() for k in REQ['chrom_list'])
            if not sid or not g or not c: self.err('chrom_list', i, sid, 'empty selection_id, genome_id or chromosome_id'); continue
            if (sid, g, c) in seen: self.err('chrom_list', i, sid, f'{g} {c} given twice'); continue
            seen.add((sid, g, c))
            if g not in self.datasets: self.err('chrom_list', i, sid, f'genome {g} is not in datasets.tsv'); continue
            fai = self.datasets[g]['_fai']
            if fai is None: self.err('chrom_list', i, sid, f'{g}: no .fai beside the assembly FASTA, the chromosome {c} cannot be checked'); continue
            if c not in fai: self.err('chrom_list', i, sid, f'chromosome {c} is not in the .fai of {g} (a chromosome name of another genome does not count)'); continue
            self.chroms.setdefault(sid, []).append((g, c))
        ids = collections.Counter(list(self.groups) + list(self.contrasts) + list(self.chroms))
        for k, n in ids.items():
            if n > 1: self.err('ids', 0, k, 'the same id is used for a group, a contrast or a chromosome selection: output folders would collide')

    def err(self, f, i, k, t): self.problems.append(('ERROR', f, i, k, t))
    def warn(self, f, i, k, t): self.problems.append(('WARNING', f, i, k, t))
    def errors(self): return [p for p in self.problems if p[0] == 'ERROR']
    def members(self, gid): return [m['genome_id'] for m in self.groups.get(gid, [])]
    def species_of(self, gid): return {self.datasets[g]['species_id'] for g in self.members(gid)}

    @staticmethod
    def read_fai(fasta):
        p = fasta + '.fai' if fasta else ''
        if not p or not os.path.exists(p): return None
        return {l.split(TAB)[0]: int(l.split(TAB)[1]) for l in open(p, encoding='utf-8') if l.strip()}

    def config_datasets(self):
        """no datasets.tsv: the genomes of the SatChain config, the run root as the tree of each"""
        try:
            import sc5
            for G in sc5.genomes(): self.datasets[G] = dict(genome_id=G, species_id=sc5.species(G), assembly_id=sc5.assembly(G) or G, assembly_fasta=norm(sc5.fasta(G)), satchain_root=norm(sc5.run_root()), gaps_bed=norm(sc5.g(G, 'gaps', '')),
                                                           step03_dirs=';'.join(norm(d) for _, d in sc5.set_dirs(G)), defs_dir=norm(os.path.join(sc5.path('defs_final', ''), G)) if sc5.path('defs_final', '') else '')
            self.from_config = True
        except Exception as e: self.err('datasets', 0, '', f'no datasets.tsv and the SatChain config could not be read ({type(e).__name__}: {e})')

    def write(self, inv):
        wr(os.path.join(inv, 'selection_problems.tsv'), ['severity', 'file', 'row', 'id', 'problem'], [dict(zip(['severity', 'file', 'row', 'id', 'problem'], p)) for p in self.problems], [f'selection files: {norm(self.folder) or "(none: config genomes)"}'])
        wr(os.path.join(inv, 'datasets_resolved.tsv'), REQ['datasets'] + ['gaps_bed', 'step03_dirs', 'defs_dir', 'root_found', 'fai_found', 'groups', 'source'],
           [dict(d, root_found='yes' if os.path.isdir(d.get('satchain_root', '')) else 'no', fai_found='yes' if d['_fai'] is not None else 'no', groups=';'.join(k for k, m in self.groups.items() if g in [x['genome_id'] for x in m]),
                 source='SatChain config' if self.from_config else 'datasets.tsv') for g, d in self.datasets.items()])


# ---------------------------------------------------------------------------------------------------- inputs of a dataset
def step03_dirs(d):
    if d.get('step03_dirs'): return [x for x in d['step03_dirs'].split(';') if x]
    R = d['satchain_root']; g = d['genome_id']
    return sorted(glob.glob(os.path.join(R, 'out', f'*{g}*_satellites'))) + [os.path.join(R, f'new03_{g}'), os.path.join(R, 's03_pristine', g, 'existing'), os.path.join(R, 's03_pristine', g, 'new')]


def defs_dir(d): return d.get('defs_dir') or os.path.join(d['satchain_root'], 'denovo_final_v50', d['genome_id'])


def inputs_of(ftype, d):
    """{role: (path or [paths], required)} of one dataset"""
    R = d['satchain_root']; g = d['genome_id']; S = step03_dirs(d); D = defs_dir(d); ex = lambda name: [p for p in (os.path.join(x, name) for x in S) if os.path.exists(p)]
    if ftype == 'family_alignment': return dict(positions=(os.path.join(R, 'sat_profiles', f'sat_profiles_positions_{g}.tsv.gz'), True))
    if ftype == 'class_jsd_heatmap': return dict(classes_families=(os.path.join(D, 'classes_families.tsv'), True), array_consensus=(ex('03_array_consensus.tsv') or os.path.join(S[0] if S else R, '03_array_consensus.tsv'), True))
    if ftype == 'hor_slots': return dict(subunit_slots=(ex('03_subunit_slots.tsv') or os.path.join(S[0] if S else R, '03_subunit_slots.tsv'), True), monomer_copies=(ex('03_monomer_copies.tsv') or os.path.join(S[0] if S else R, '03_monomer_copies.tsv'), True),
                                           hor_calls=(os.path.join(R, 'run', 'hor', f'hor_calls_{g}.tsv'), False), gaps_bed=(d.get('gaps_bed', ''), False))
    if ftype == 'subfamily_hierarchy': return dict(families=(os.path.join(D, 'families.tsv'), True), subfamilies=(os.path.join(D, 'subfamilies.tsv'), True), letters=(os.path.join(D, 'letters.tsv'), True), letter_variants=(os.path.join(D, 'letter_variants.tsv'), False))
    if ftype == 'composition_counts': return dict(counts=(os.path.join(R, 'satdna_report', f'{g}.satDNA.counts.tsv'), True), sum=(os.path.join(R, 'satdna_report', f'{g}.satDNA.sum.tsv'), True), by_chrom=(os.path.join(R, 'satdna_report', f'{g}.satDNA.by_chrom.tsv'), False))
    raise KeyError(ftype)


def paths_of(v): return v if isinstance(v, list) else [v]


def missing(inp): return [f'{role}: {norm(paths_of(p)[0]) or "(no path given)"}' for role, (p, req) in inp.items() if req and not all(x and os.path.exists(x) for x in paths_of(p))]


def checksum(inp):
    h = hashlib.md5(); used = []
    for role, (p, req) in sorted(inp.items()):
        for x in paths_of(p):
            if x and os.path.exists(x): m = md5(x); h.update(m.encode()); used.append((role, norm(x), m, os.path.getsize(x)))
    return h.hexdigest(), used


# ---------------------------------------------------------------------------------------------------- units of a type in a dataset
def units_of(ftype, d, inp):
    """[(unit, size, size name)] largest first; read from the run tables"""
    if ftype == 'family_alignment':
        U = collections.OrderedDict()
        for r in stream(inp['positions'][0]):
            k = f"{r['level']}:{r['unit_id']}"; c = fnum(r.get('coverage'), 0) or 0
            if k not in U or c > U[k]: U[k] = c
        return sorted(((k, v, 'copies aligned (largest coverage)') for k, v in U.items()), key=lambda x: (-x[1], x[0]))
    if ftype == 'class_jsd_heatmap':
        have = set()
        for p in paths_of(inp['array_consensus'][0]):
            for r in stream(p):
                if r.get('consensus_sequence'): have.add((r['array_id'], r['monomer_class']))
        n = collections.Counter(); c = collections.Counter()
        for r in stream(inp['classes_families'][0]):
            if (r['array_id'], r['monomer_class']) in have and r.get('family'): n[r['family']] += 1; c[r['family']] += int(fnum(r.get('copies'), 0) or 0)
        return sorted(((f, c[f], 'copies of its classes') for f in n if n[f] >= 2), key=lambda x: (-x[1], x[0]))
    if ftype == 'hor_slots':
        n = collections.Counter()
        for p in paths_of(inp['subunit_slots'][0]):
            for r in stream(p): n[r['array_id']] += 1
        return sorted(((a, v, 'copies with a slot') for a, v in n.items()), key=lambda x: (-x[1], x[0]))
    if ftype == 'subfamily_hierarchy':
        return sorted(((r['family'], fnum(r.get('confident_bp'), 0) or 0, 'confident bp') for r in rd(inp['families'][0]) if int(fnum(r.get('n_subfamilies'), 0) or 0) >= 1), key=lambda x: (-x[1], x[0]))
    return []


# ---------------------------------------------------------------------------------------------------- drawing
def plt_():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.size': 11, 'axes.titlesize': 12, 'axes.labelsize': 11, 'xtick.labelsize': 10, 'ytick.labelsize': 10, 'legend.fontsize': 10, 'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'DejaVu Sans'],
                         'axes.spines.top': False, 'axes.spines.right': False, 'axes.edgecolor': NAVY, 'text.color': NAVY, 'axes.labelcolor': NAVY, 'xtick.color': NAVY, 'ytick.color': NAVY, 'pdf.fonttype': 42, 'svg.fonttype': 'none'})
    return plt


def footer(fig, fid, text): fig.text(0.01, -0.035, f'EXPLORATORY (not a manuscript figure) | {fid} | {text} | {VERSION}' + (f' | DRAFT {DRAFT[0]} dpi' if DRAFT[0] else ''), fontsize=7.5, color=MUTED, ha='left', va='bottom')


def r_family_alignment(plt, d, inp, unit, fid):
    lev, uid = unit.split(':', 1); rows = [r for r in stream(inp['positions'][0]) if r['level'] == lev and r['unit_id'] == uid]
    if not rows: raise ValueError(f'unit {unit} has no row in the positions table')
    rows.sort(key=lambda r: int(r['pos_1based'])); x = [int(r['pos_1based']) for r in rows]; L = len(rows); cov = [fnum(r.get('coverage'), 0) or 0 for r in rows]
    fig, ax = plt.subplots(3, 1, figsize=(10, 7.6), sharex=True, gridspec_kw=dict(height_ratios=[2.2, 1.6, 0.9], hspace=0.16)); bottom = [0.0] * L
    for b in ('A', 'C', 'G', 'T', 'N', 'gap'):
        v = [fnum(r.get('freq_' + b), 0) or 0 for r in rows]; ax[0].bar(x, v, bottom=bottom, width=1.0, color=NUC[b], label={'N': 'N', 'gap': 'gap (deleted in the copy)'}.get(b, b), linewidth=0); bottom = [a + c for a, c in zip(bottom, v)]
    ax[0].set_ylabel('share of the copies'); ax[0].set_ylim(0, 1.0); ax[0].legend(ncol=6, loc='lower center', bbox_to_anchor=(0.5, 1.0), frameon=False, title='base at the position (every colour is named)')
    if L <= 130:
        for xi, r in zip(x, rows): ax[0].text(xi, 1.005, r.get('rep_base', ''), fontsize=5.5 if L > 80 else 7, ha='center', va='bottom', color=MUTED)
    for k, (col, key, lab) in enumerate(((PAL[0], 'divergence', 'divergence from\nthe consensus'), (PAL[5], 'gap_freq', 'gap share'), (PAL[2], 'insertion_after_freq', 'copies with an insertion\nafter the position'))):
        v = [fnum(r.get(key)) for r in rows]
        if all(a is None for a in v): continue
        v = [a or 0 for a in v]; ax[1].plot(x, v, color=col, lw=1.3); ax[1].text(0.80, 0.92 - 0.3 * k, lab, color=col, fontsize=9.5, va='top', transform=ax[1].transAxes, fontweight='bold')
    ax[1].set_ylabel('share of the copies'); ax[1].set_ylim(bottom=0)
    ax[2].fill_between(x, cov, step='mid', color=MUTED, alpha=0.5); ax[2].set_ylabel('copies\naligned'); ax[2].set_xlabel(f'position in the representative of {uid} (bp; {L} positions)'); ax[2].set_xlim(0.5, L * 1.28)
    fig.suptitle(f"{d['genome_id']}: per-position profile of {lev} {uid}", x=0.01, y=1.0, ha='left', fontweight='bold'); footer(fig, fid, 'sat_profiles_positions')
    div = [fnum(r.get('divergence'), 0) or 0 for r in rows]; top = sorted(range(L), key=lambda i: -div[i])[:3]
    return fig, rows, list(rows[0]), int(max(cov)) if cov else 0, 'copies aligned at each position (column coverage)', 'NOT_TESTED', \
        f'{L} positions; median divergence {sorted(div)[L // 2]:.3f}; most variable positions {", ".join(str(x[i]) for i in sorted(top))}', 'a description of the aligned copies; rotation and sampling as written by sat_profiles.py; no test'


def kmer_profile(seq, k=K_JSD):
    """circular, strand-symmetric k-mer shares of a consensus (a tandem unit has no start and no strand)"""
    s = ''.join(c for c in seq.upper() if c in 'ACGT'); n = len(s)
    if n < k: return {}
    comp = str.maketrans('ACGT', 'TGCA'); c = collections.Counter(); ext = s + s[:k - 1]
    for i in range(n): w = ext[i:i + k]; c[w] += 1; c[w.translate(comp)[::-1]] += 1
    t = sum(c.values()); return {w: v / t for w, v in c.items()}


def jsd(p, q):
    """Jensen-Shannon divergence in bits (0 = the same profile, 1 = no shared k-mer)"""
    out = 0.0
    for w in set(p) | set(q):
        a, b = p.get(w, 0.0), q.get(w, 0.0); m = (a + b) / 2
        if a: out += 0.5 * a * math.log2(a / m)
        if b: out += 0.5 * b * math.log2(b / m)
    return max(0.0, out)


def r_class_jsd_heatmap(plt, d, inp, unit, fid):
    cls = [r for r in stream(inp['classes_families'][0]) if r.get('family') == unit]; seq = {}
    for p in paths_of(inp['array_consensus'][0]):
        for r in stream(p):
            if r.get('consensus_sequence'): seq[(r['array_id'], r['monomer_class'])] = r['consensus_sequence']
    C = [(r['array_id'], r['monomer_class'], int(fnum(r.get('copies'), 0) or 0)) for r in cls if (r['array_id'], r['monomer_class']) in seq]; total = len(C)
    if total < 2: raise ValueError(f'family {unit}: fewer than two classes with a consensus sequence')
    C = sorted(sorted(C, key=lambda x: (-x[2], x[0], x[1]))[:MAX_CLASSES], key=lambda x: (x[0], x[1])); n = len(C); P = [kmer_profile(seq[(a, c)]) for a, c, _ in C]
    M = [[jsd(P[i], P[j]) for j in range(n)] for i in range(n)]; comp = str.maketrans('ACGT', 'TGCA'); rng = random.Random(11); pos = []; neg = []
    for (a, c, _), p in zip(C, P):
        s = ''.join(x for x in seq[(a, c)].upper() if x in 'ACGT'); h = len(s) // 2; pos.append(jsd(p, kmer_profile((s[h:] + s[:h]).translate(comp)[::-1]))); L_ = list(s); rng.shuffle(L_); neg.append(jsd(p, kmer_profile(''.join(L_))))
    lab = [f'{a} {c} (n={k})' for a, c, k in C]; fig = plt.figure(figsize=(10, 8.4)); gs = fig.add_gridspec(1, 3, width_ratios=[10, 0.6, 0.6], wspace=0.1, left=0.3, right=0.84, top=0.9, bottom=0.3)
    ax = fig.add_subplot(gs[0]); im = ax.imshow(M, cmap='viridis_r', vmin=0, vmax=1, aspect='auto'); fs = 9 if n <= 20 else (7 if n <= 30 else 5.5)
    ax.set_yticks(range(n)); ax.set_yticklabels(lab, fontsize=fs); ax.set_xticks(range(n)); ax.set_xticklabels(lab, fontsize=fs, rotation=90)
    for k, (v, name) in enumerate(((pos, 'POS- same class, rotated\nand reverse-complemented'), (neg, 'NEG- same class,\nbases shuffled')), 1):
        a2 = fig.add_subplot(gs[k]); a2.imshow([[x] for x in v], cmap='viridis_r', vmin=0, vmax=1, aspect='auto'); a2.set_yticks([]); a2.set_xticks([0]); a2.set_xticklabels([name], fontsize=9, rotation=90)
    cb = fig.colorbar(im, cax=fig.add_axes([0.88, 0.3, 0.02, 0.6])); cb.set_label(f'Jensen-Shannon divergence of the {K_JSD}-mer profiles (bits)\n0 = the same profile, 1 = no shared {K_JSD}-mer')
    fig.suptitle(f"{d['genome_id']}: divergence between the class consensus sequences of family {unit} ({n} of {total} classes shown)", x=0.01, ha='left', fontweight='bold'); footer(fig, fid, 'classes_families + 03_array_consensus')
    rows = [dict(group='observed', class_a=lab[i], class_b=lab[j], jsd_bits=round(M[i][j], 6)) for i in range(n) for j in range(n)] + [dict(group='POS-same_class_rotated_reverse_complemented', class_a=lab[i], class_b=lab[i], jsd_bits=round(pos[i], 6)) for i in range(n)] + \
           [dict(group='NEG-same_class_bases_shuffled', class_a=lab[i], class_b=lab[i], jsd_bits=round(neg[i], 6)) for i in range(n)]
    off = [M[i][j] for i in range(n) for j in range(i + 1, n)]; off.sort()
    return fig, rows, ['group', 'class_a', 'class_b', 'jsd_bits'], n, f'class consensus sequences of the family ({n} shown of {total}; the largest by copies)', 'NOT_TESTED', \
        f'between classes: median {off[len(off) // 2]:.3f}, range {off[0]:.3f}-{off[-1]:.3f}; POS- max {max(pos):.3f}; NEG- median {sorted(neg)[n // 2]:.3f}', \
        f'consensus sequences, not copies; k = {K_JSD}; a short unit has few k-mers; a description, no test'


def r_hor_slots(plt, d, inp, unit, fid, cache={}):
    from matplotlib.patches import Rectangle, Patch
    S = [r for p in paths_of(inp['subunit_slots'][0]) for r in stream(p) if r['array_id'] == unit]
    if not S: raise ValueError(f'array {unit} has no row in 03_subunit_slots.tsv')
    want = {r['monomer_id'] for r in S}; key = (d['genome_id'], unit)
    if key not in cache:
        cache[key] = {}
        for p in paths_of(inp['monomer_copies'][0]):
            for r in stream(p):
                if r['array_id'] == unit and r['monomer_id'] in want: cache[key][r['monomer_id']] = (r['chrom'], int(r['genomic_start_0based']), int(r['genomic_end']), r.get('strand', '.'))
    co = cache[key]; J = [dict(r, chrom=co[r['monomer_id']][0], start0=co[r['monomer_id']][1], end=co[r['monomer_id']][2], strand=co[r['monomer_id']][3]) for r in S if r['monomer_id'] in co]; lost = len(S) - len(J)
    if not J: raise ValueError(f'array {unit}: no copy of the slot table found in 03_monomer_copies.tsv')
    J.sort(key=lambda r: (r['start0'], r['end'])); total = len(J); J = J[:MAX_COPIES]; ch = J[0]['chrom']; a0, a1 = J[0]['start0'], J[-1]['end']; slots = sorted({r['slot'] for r in J}, key=lambda s: (fnum(s, 1e9), s)); col = {s: PAL[i % len(PAL)] for i, s in enumerate(slots)}
    gaps = []
    if inp['gaps_bed'][0] and os.path.exists(inp['gaps_bed'][0]):
        for l in open(inp['gaps_bed'][0], encoding='utf-8'):
            f = l.rstrip('\n').split(TAB)
            if len(f) >= 3 and f[0] == ch and f[1].isdigit() and int(f[2]) >= a0 and int(f[1]) <= a1 and not (int(f[1]) == 0 and int(f[2]) == 0): gaps.append((int(f[1]), int(f[2])))
    status = 'NOT_TESTED'; note = 'no row of hor_calls overlaps the array'
    if os.path.exists(inp['hor_calls'][0]):
        hit = [r for r in stream(inp['hor_calls'][0]) if r.get('chrom') == ch and int(r['end']) > a0 and int(r['start0']) < a1]
        if hit: status = ';'.join(sorted({r.get('evidence_status', '') or 'NOT_TESTED' for r in hit})); note = 'hor_calls: ' + '; '.join(f"{r['run_id']} order {r.get('hor_order', '')} {r.get('evidence_status', '')} strand {r.get('strand_flag', '')}" for r in hit[:4])
    fig, ax = plt.subplots(2, 1, figsize=(10, 7.8), gridspec_kw=dict(height_ratios=[1.0, 1.7], hspace=0.42)); A = ax[0]; ys = {'+': 0.55, '-': -0.55}
    for r in J: A.add_patch(Rectangle((r['start0'], ys.get(r['strand'], 0.0) - 0.4), r['end'] - r['start0'], 0.8, fc=col[r['slot']], ec='white', lw=0.3))
    for g0, g1 in gaps: A.axvline((g0 + g1) / 2, color=RED, lw=1.2); A.text((g0 + g1) / 2, 1.18, 'assembly gap' if g1 > g0 else 'contig join', color=RED, fontsize=9, ha='center', va='bottom')
    A.set_xlim(a0, a1); A.set_ylim(-1.15, 1.5); A.set_yticks([0.55, 0, -0.55] if any(r['strand'] not in '+-' for r in J) else [0.55, -0.55]); A.set_yticklabels(['+ strand', 'strand not given', '- strand'] if any(r['strand'] not in '+-' for r in J) else ['+ strand', '- strand'])
    A.set_xlabel(f'{ch} (bp)'); A.legend(handles=[Patch(fc=col[s], label=f'slot {s}') for s in slots], ncol=min(len(slots), 8), loc='lower center', bbox_to_anchor=(0.5, 1.12), frameon=False, title='slot of the copy in its higher-order unit')
    units = collections.OrderedDict()
    for r in J: units.setdefault(r['hor_unit_id'], []).append(r)
    B = ax[1]; nslot = max(len(slots), max(int(fnum(r.get('hor_order'), 0) or 0) for r in J)); idx = {s: i for i, s in enumerate(slots)}
    for u, (hid, rs) in enumerate(units.items()):
        comp = str(rs[0].get('hor_unit_complete', '')).lower() in ('1', 'yes', 'true')
        for r in rs: B.add_patch(Rectangle((idx[r['slot']], u), 0.92, 0.86, fc=col[r['slot']], ec=NAVY if comp else RED, lw=0.4 if comp else 1.1, hatch='' if r['strand'] != '-' else '///'))
    B.set_xlim(-0.2, nslot + 0.2); B.set_ylim(len(units) + 0.2, -0.2); B.set_xticks([i + 0.46 for i in range(len(slots))]); B.set_xticklabels([f'slot {s}' for s in slots]); B.set_ylabel(f'higher-order units in genome order ({len(units)})'); st_ = max(1, len(units) // 20); B.set_yticks([u + 0.43 for u in range(0, len(units), st_)]); B.set_yticklabels([f'unit {u + 1}' for u in range(0, len(units), st_)])
    B.legend(handles=[Patch(fc='white', ec=NAVY, label='complete unit'), Patch(fc='white', ec=RED, lw=1.1, label='incomplete unit (a slot is missing)'), Patch(fc='white', ec=NAVY, hatch='///', label='copy on the - strand')], ncol=3, loc='lower center', bbox_to_anchor=(0.5, 1.0), frameon=False)
    fig.suptitle(f"{d['genome_id']}: ordered slots of array {unit}, {ch}:{a0:,}-{a1:,} (copies 1-{len(J)} of {total})", x=0.01, y=1.06, ha='left', fontweight='bold'); footer(fig, fid, '03_subunit_slots + 03_monomer_copies')
    cols = ['array_id', 'monomer_id', 'chrom', 'start0', 'end', 'strand', 'monomer_class', 'parent_class', 'hor_order', 'slot', 'hor_unit_id', 'hor_unit_slots', 'hor_unit_complete']; nc = sum(1 for rs in units.values() if str(rs[0].get('hor_unit_complete', '')).lower() in ('1', 'yes', 'true'))
    return fig, J, cols, len(J), f'copies of the array with a slot ({total}; {len(J)} drawn)', status, f'{len(units)} higher-order units drawn, {nc} complete; copies on the - strand {sum(1 for r in J if r["strand"] == "-")}; gaps or joins inside {len(gaps)}; {note}', \
        'slots as written by step 03 (v49_fixes.py); strand of the copy as given by step 03, not a validated inversion' + (f'; {lost} slot rows without a copy row' if lost else '') + ('' if inp['gaps_bed'][0] else '; no gap BED given: gaps not drawn')


def r_subfamily_hierarchy(plt, d, inp, unit, fid):
    from matplotlib.patches import Rectangle, Patch
    fam = next((r for r in rd(inp['families'][0]) if r['family'] == unit), None)
    if fam is None: raise ValueError(f'family {unit} is not in families.tsv')
    sub = sorted((r for r in rd(inp['subfamilies'][0]) if r['family'] == unit), key=lambda r: -(fnum(r['confident_bp'], 0) or 0)); let = [r for r in rd(inp['letters'][0]) if r['family'] == unit]; var = {}
    if os.path.exists(inp['letter_variants'][0]): var = {r['letter']: int(fnum(r.get('n_variants'), 0) or 0) for r in rd(inp['letter_variants'][0]) if r.get('family') == unit}
    T = fnum(fam['confident_bp'], 0) or 0
    if T <= 0: raise ValueError(f'family {unit}: confident_bp is not a positive number')
    fig, ax = plt.subplots(figsize=(10, 5.6)); rows = [dict(level='family', id=unit, parent='', confident_bp=int(T), share_of_family=1.0, n_variants='', status=fam.get('status', ''))]; x = 0.0
    ax.add_patch(Rectangle((0, 2.05), T, 0.9, fc='#3A4750', ec='white')); ax.text(T / 2, 2.5, f'{unit}  ({T / 1e3:,.0f} kb confident)', color='white', ha='center', va='center', fontweight='bold')
    for i, s in enumerate(sub):
        w = fnum(s['confident_bp'], 0) or 0; c = PAL[i % len(PAL)]; ax.add_patch(Rectangle((x, 1.05), w, 0.9, fc=c, ec='white')); rows.append(dict(level='subfamily', id=s['subfamily'], parent=unit, confident_bp=int(w), share_of_family=round(w / T, 6), n_variants='', status=''))
        if w / T > 0.05: ax.text(x + w / 2, 1.5, s['subfamily'].replace(unit + '.', ''), color='white', ha='center', va='center', fontsize=10, fontweight='bold')
        lx = x
        for l in sorted((l for l in let if l['subfamily'] == s['subfamily']), key=lambda r: -(fnum(r['confident_bp'], 0) or 0)):
            lw_ = fnum(l['confident_bp'], 0) or 0; nv = var.get(l['letter'], 0); ax.add_patch(Rectangle((lx, 0.05), lw_, 0.9, fc=c, alpha=0.55, ec='white', hatch='...' if nv > 1 else ''))
            if lw_ / T > 0.04: ax.text(lx + lw_ / 2, 0.5, l['letter'].replace(s['subfamily'] + '.', ''), ha='center', va='center', fontsize=9)
            rows.append(dict(level='letter', id=l['letter'], parent=s['subfamily'], confident_bp=int(lw_), share_of_family=round(lw_ / T, 6), n_variants=nv if l['letter'] in var else '', status='')); lx += lw_
        x += w
    rest = T - x
    if rest > 0.0005 * T: ax.add_patch(Rectangle((x, 1.05), rest, 0.9, fc='#D5D9DD', ec='white')); rows.append(dict(level='subfamily', id='(not in a subfamily)', parent=unit, confident_bp=int(rest), share_of_family=round(rest / T, 6), n_variants='', status='residual'))
    ax.set_xlim(0, T); ax.set_ylim(-0.1, 3.05); ax.set_yticks([0.5, 1.5, 2.5]); ax.set_yticklabels(['letter (L)', 'subfamily (V)', 'family']); ax.set_xlabel('confident bp of the family (width of a block = its confident bp)'); ax.spines['left'].set_visible(False); ax.tick_params(axis='y', length=0)
    hs = [Patch(fc=PAL[i % len(PAL)], label=s['subfamily']) for i, s in enumerate(sub[:10])] + ([Patch(fc='#D5D9DD', label='family bp in no subfamily')] if rest > 0.0005 * T else []) + ([Patch(fc='white', ec=NAVY, hatch='...', label='letter with more than one variant')] if any(v > 1 for v in var.values()) else [])
    ax.legend(handles=hs, ncol=4, loc='lower center', bbox_to_anchor=(0.5, 1.02), frameon=False, title='subfamily (letters take the paler tone of their subfamily)')
    fig.suptitle(f"{d['genome_id']}: family {unit} > subfamilies > letters  (status {fam.get('status', '') or 'not given'}; positions {fam.get('positional_status', '') or 'not given'})", x=0.01, ha='left', fontweight='bold', y=1.08); footer(fig, fid, 'families + subfamilies + letters')
    return fig, rows, ['level', 'id', 'parent', 'confident_bp', 'share_of_family', 'n_variants', 'status'], len(sub), 'confident bp of the family (families.tsv)', 'NOT_TESTED', \
        f'{len(sub)} subfamilies, {len(let)} letters; largest subfamily {(fnum(sub[0]["confident_bp"], 0) or 0) / T:.1%} of the family' if sub else 'no subfamily', \
        'membership as defined by the definitions stage; a hierarchy of similarity, no statement on ancestry; local ids (no cross-species id here)'


def comp_values(d):
    """per-genome values of the composition report: {series: (covered_nonN_bp, coverage_pct_nonN, features, raw bp)}"""
    inp = inputs_of('composition_counts', d); out = collections.OrderedDict()
    for r in rd(inp['sum'][0]):
        if r['table'] == 'union' and r.get('bp', '') != '' and r['category'] != 'bp_in_two_or_more_categories': out['union: ' + r['category']] = (r.get('covered_nonN_bp', ''), r.get('coverage_pct_nonN', ''), r.get('features', ''), r.get('bp_raw_summed', ''))
    for r in rd(inp['counts'][0]):
        if r['table'] == 'layer_register' and r.get('bp_union', '') != '': out['register: ' + r['name']] = (r.get('covered_nonN_bp', ''), r.get('coverage_pct_nonN', ''), r.get('features', ''), r.get('bp_raw_summed', ''))
    return out


def r_composition(plt, sel, scope, sid, fid):
    """one mark per genome (or per chromosome); never a pooled value"""
    if scope == 'chromosomes':
        rows = []; miss = []
        for g, c in sel.chroms[sid]:
            d = sel.datasets[g]; p = inputs_of('composition_counts', d)['by_chrom'][0]
            if not os.path.exists(p): miss.append(g); continue
            r = next((r for r in rd(p) if r['chrom'] == c), None)
            if r is None: miss.append(f'{g}:{c}'); continue
            rows.append(dict(genome_id=g, species_id=d['species_id'], group='', series='union: all_categories', chromosome_id=c, covered_nonN_bp=r.get('all_categories_nonN_bp', ''), coverage_pct_nonN=r.get('coverage_pct_nonN', ''), denominator_bp=r.get('length_nonN_bp', ''), features='', bp_raw_summed=''))
        if not rows: return None, miss
        fig, ax = plt.subplots(figsize=(10, max(3.2, 0.5 * len(rows) + 2))); lab = [f"{r['genome_id']} {r['chromosome_id']}" for r in rows]; v = [fnum(r['coverage_pct_nonN'], 0) or 0 for r in rows]
        ax.barh(range(len(rows)), v, color=PAL[0]); ax.set_yticks(range(len(rows))); ax.set_yticklabels(lab); ax.invert_yaxis(); ax.set_xlabel('satDNA, union of all categories (% of the non-N bp of the chromosome)')
        for i, x in enumerate(v): ax.text(x, i, f' {x:.2f} %', va='center', fontsize=10)
        fig.suptitle(f'chromosome selection {sid}: satDNA coverage per chromosome (each chromosome belongs to its own genome)', x=0.01, y=1.0, ha='left', fontweight='bold')
        return (fig, rows, 'one row per selected chromosome; non-N bp of that chromosome', 'chromosomes of different genomes are shown side by side without any correspondence between them'), miss
    if sid in sel.contrasts and scope != 'single_genome': c = sel.contrasts[sid]; members = [(g, c['left']) for g in sel.members(c['left'])] + [(g, c['right']) for g in sel.members(c['right'])]
    elif scope == 'single_genome': members = [(sid, '')]
    elif scope == 'per_species': members = [(g, '') for g, d in sel.datasets.items() if d['species_id'] == sid]
    else: members = [(g, sid) for g in sel.members(sid)]
    rows = []; miss = []
    for g, grp in members:
        d = sel.datasets[g]
        if missing(inputs_of('composition_counts', d)): miss.append(g); continue
        for s, (nn, pc, ft, raw) in comp_values(d).items(): rows.append(dict(genome_id=g, species_id=d['species_id'], group=grp, series=s, chromosome_id='', covered_nonN_bp=nn, coverage_pct_nonN=pc, denominator_bp='', features=ft, bp_raw_summed=raw))
    if not rows: return None, miss
    series = list(collections.OrderedDict((r['series'], 1) for r in rows)); marks = list(collections.OrderedDict(((r['genome_id'], r['group']), 1) for r in rows)); fig, ax = plt.subplots(figsize=(10, max(4.2, 0.42 * len(series) + 2.4)))
    gcol = {}; sp = list(collections.OrderedDict((sel.datasets[g]['species_id'], 1) for g, _ in marks)); grp_names = list(collections.OrderedDict((grp, 1) for _, grp in marks))
    for k, (g, grp) in enumerate(marks):
        colour_by = grp if scope in ('within_species', 'between_species', 'custom_groups') and len(grp_names) > 1 else sel.datasets[g]['species_id']; keys = grp_names if colour_by == grp and len(grp_names) > 1 else sp
        gcol[(g, grp)] = PAL[keys.index(colour_by) % len(PAL)]
        y = [series.index(r['series']) + (k - (len(marks) - 1) / 2) * min(0.7 / max(len(marks), 1), 0.22) for r in rows if (r['genome_id'], r['group']) == (g, grp)]; x = [fnum(r['coverage_pct_nonN'], 0) or 0 for r in rows if (r['genome_id'], r['group']) == (g, grp)]
        ax.scatter(x, y, s=46, color=gcol[(g, grp)], marker='os^Dv<>'[k % 7], label=f"{g} ({sel.datasets[g]['species_id']}" + (f'; group {grp})' if grp else ')'), zorder=3)
    ax.set_yticks(range(len(series))); ax.set_yticklabels(series); ax.invert_yaxis(); ax.set_xlabel('bp covered off N (% of the non-N assembly of the genome)'); ax.set_xlim(left=0); ax.grid(axis='x', color='#E5E7EB', lw=0.6)
    ax.legend(loc='lower center', bbox_to_anchor=(0.5, 1.02), ncol=min(3, len(marks)), frameon=False, title='one mark per genome (genomes of one species are not species replicates)')
    title = {'single_genome': f'{sid}: composition counts per register', 'per_species': f'species {sid}: composition counts of its {len(marks)} genome(s), not pooled', 'custom_groups': f'group {sid}: composition counts per genome'}.get(scope)
    if sid in sel.contrasts and scope != 'single_genome': c = sel.contrasts[sid]; title = f"contrast {sid} ({c['mode']}): group {c['left']} against group {c['right']}, per genome"
    fig.suptitle(title, x=0.01, y=1.0 + 0.045 * (2 + (len(marks) + 2) // 3) * 4.2 / fig.get_size_inches()[1], ha='left', fontweight='bold')
    return (fig, rows, f'{len(marks)} genome(s), {len(sp)} species; each value over the non-N bp of its own genome', 'union lines overlap and do not add up; registers are counted on their own; no test, no pooled mean'), miss


RENDERERS = dict(family_alignment=r_family_alignment, class_jsd_heatmap=r_class_jsd_heatmap, hor_slots=r_hor_slots, subfamily_hierarchy=r_subfamily_hierarchy)
QUESTION = dict(family_alignment='Which positions of the unit vary between its copies, and where do gaps and insertions lie?', class_jsd_heatmap='How far apart are the monomer classes of the family in sequence composition?',
                hor_slots='In which order and orientation do the slots follow each other along the array, and where is a unit incomplete?', subfamily_hierarchy='How is the family divided into subfamilies and letters, and how much sequence does each hold?',
                composition_counts='How much sequence does each register of the composition report cover, genome by genome?')
TYPES = [dict(figure_type=t, producer='figure_library.py', kind='real-data renderer', scopes=';'.join(SCOPES) if t == 'composition_counts' else 'single_genome', audit_state='TESTED_ON_SYNTHETIC_TABLES (tests/test_figure_library.py); not yet rendered on a v5 run',
              source_tables={'family_alignment': 'sat_profiles/sat_profiles_positions_<G>.tsv.gz', 'class_jsd_heatmap': 'defs classes_families.tsv; step-03 03_array_consensus.tsv', 'hor_slots': 'step-03 03_subunit_slots.tsv, 03_monomer_copies.tsv; run/hor/hor_calls_<G>.tsv; gap BED',
                             'subfamily_hierarchy': 'defs families.tsv, subfamilies.tsv, letters.tsv, letter_variants.tsv', 'composition_counts': 'satdna_report/<G>.satDNA.counts.tsv, .sum.tsv, .by_chrom.tsv'}[t], question=QUESTION[t]) for t in TYPE_CODE] + [
    dict(figure_type='ed_levels LEV1-LEV7', producer='ed_levels_figures.py', kind='real-data figures of the v4.8 layout', scopes='single_genome', audit_state='NOT_COMPATIBLE_AS_IS: inputs are dated v4.8 folders (patterns_*, exploratory_context_*, cut_curve_*, letter_trees_*, subfamily_level2_*) that no v5 stage writes', source_tables='see its INPUTS table', question='levels of the definitions, one figure per level'),
    dict(figure_type='subunit_msa', producer='subunit_msa_figure.py', kind='diagnostic real-data figure', scopes='single_genome', audit_state='NOT_COMPATIBLE_AS_IS: imports and paths of the v4.8 / v4.9 trees', source_tables='03_unit_reduction.tsv, 03_monomer_copies.tsv', question='sub-units of a reduced unit, aligned'),
    dict(figure_type='array view', producer='plot53_array.py, plot53b_units.py', kind='real-data figure of one run', scopes='single_genome', audit_state='NOT_AUDITED against v5 tables', source_tables='cat53 tables', question='segments and units of one array'),
    dict(figure_type='method diagram', producer='docs/figures/method_diagram/build_method_diagram.py', kind='SCHEMATIC (drawn icons, not data)', scopes='none', audit_state='layout checked (decision DG1); never an empirical panel', source_tables='none', question='how the chain works')]


# ---------------------------------------------------------------------------------------------------- the library
class Library:
    def __init__(self, root):
        self.root = norm(root); self.inv = os.path.join(root, '00_inventory'); self.pm = os.path.join(self.inv, 'figures_manifest.tsv'); self.pid = os.path.join(self.inv, 'figure_ids.tsv'); self.pmap = os.path.join(self.inv, 'figure_placement_map.tsv')
        for d in ('00_inventory', '01_exploration', '02_candidate_panels', '03_curated_extended_data', '04_curated_main_text', '05_captions_and_receipts'): os.makedirs(os.path.join(root, d), exist_ok=True)
        self.man = collections.OrderedDict((r['figure_id'], r) for r in rd(self.pm)) if os.path.exists(self.pm) else collections.OrderedDict()
        self.ids = collections.OrderedDict((r['figure_id'], r) for r in rd(self.pid)) if os.path.exists(self.pid) else collections.OrderedDict(); self.used = []; self.fail = []

    def register(self, key, ftype, scope):
        fid = figure_id(key); old = self.ids.get(fid)
        if old and old['figure_key'] != key: raise RuntimeError(f'figure id {fid} is already held by another figure ({old["figure_key"]}); the key {key} cannot take it')
        if not old: self.ids[fid] = dict(figure_id=fid, figure_key=key, figure_type=ftype, scope=scope, first_registered=time.strftime('%Y-%m-%d'), renders=0, last_method_version='', last_source_checksum='')
        return fid

    def save(self):
        wr(self.pm, MAN_COLS, list(self.man.values())); wr(self.pid, ['figure_id', 'figure_key', 'figure_type', 'scope', 'first_registered', 'renders', 'last_method_version', 'last_source_checksum'], list(self.ids.values()),
                                                           ['stable internal figure ids (decision DG3): the id follows from the key alone; a manuscript number is never part of it'])
        wr(os.path.join(self.inv, 'figure_types.tsv'), ['figure_type', 'producer', 'kind', 'scopes', 'audit_state', 'source_tables', 'question'], TYPES)
        old = rd(os.path.join(self.inv, 'inputs_used.tsv')) if os.path.exists(os.path.join(self.inv, 'inputs_used.tsv')) else []; new = {(r['figure_id'], r['role'], r['path']) for r in self.used}
        wr(os.path.join(self.inv, 'inputs_used.tsv'), ['figure_id', 'role', 'path', 'md5', 'bytes', 'method_version'], [r for r in old if (r['figure_id'], r['role'], r['path']) not in new] + self.used)
        oldf = rd(os.path.join(self.inv, 'render_failures.tsv')) if os.path.exists(os.path.join(self.inv, 'render_failures.tsv')) else []; fids = {r['figure_id'] for r in self.fail} | {k for k, r in self.man.items() if r['render_status'] == 'RENDERED'}
        wr(os.path.join(self.inv, 'render_failures.tsv'), ['figure_id', 'figure_type', 'render_status', 'reason', 'date'], [r for r in oldf if r['figure_id'] not in fids] + self.fail)
        if not os.path.exists(self.pmap): wr(self.pmap, PLACE_COLS, [], ['mapping layer of decision DG3: figure_id -> manuscript location; a target is UNASSIGNED until the author fixes the list; rows are added, a new mapping_version never rewrites an older one'])

    def row(self, fid, **kw):
        r = self.man.get(fid) or dict.fromkeys(MAN_COLS, ''); keep = r.get('curation_status') or 'UNREVIEWED'; r.update(kw); r['figure_id'] = fid; r['curation_status'] = keep; r['method_version'] = VERSION; self.man[fid] = r; return r


def requests(sel, a):
    """[(figure_type, scope, scope_id)] asked for"""
    types = a.types or list(TYPE_CODE); scopes = a.scopes or list(SCOPES); out = []; gens = [g for g in sel.datasets if not a.genomes or g in a.genomes]
    for t in types:
        if t not in TYPE_CODE: sys.exit(f'!! figure type {t}: not one of {list(TYPE_CODE)}')
        if 'single_genome' in scopes: out += [(t, 'single_genome', g) for g in gens]
        if t != 'composition_counts': continue
        if 'per_species' in scopes: out += [(t, 'per_species', s) for s in collections.OrderedDict((sel.datasets[g]['species_id'], 1) for g in gens)]
        if 'custom_groups' in scopes: out += [(t, 'custom_groups', k) for k, m in sel.groups.items() if m]
        for k, c in sel.contrasts.items():
            sc = {'within_species': 'within_species', 'between_species': 'between_species', 'custom_between_groups': 'custom_groups'}[c['mode']]
            if sc in scopes: out.append((t, sc, k))
        if 'chromosomes' in scopes: out += [(t, 'chromosomes', k) for k in sel.chroms]
    return out


def scope_meta(sel, scope, sid):
    if scope == 'single_genome': g = [sid]; return dict(genome_ids=sid, species_ids=sel.datasets[sid]['species_id'])
    if scope == 'per_species': g = [x for x, d in sel.datasets.items() if d['species_id'] == sid]; return dict(genome_ids=';'.join(g), species_ids=sid)
    if scope == 'chromosomes': gc = sel.chroms[sid]; return dict(selection_id=sid, genome_ids=';'.join(sorted({g for g, _ in gc})), species_ids=';'.join(sorted({sel.datasets[g]['species_id'] for g, _ in gc})), chromosome_ids=';'.join(f'{g}:{c}' for g, c in gc))
    if sid in sel.contrasts: c = sel.contrasts[sid]; g = sel.members(c['left']) + sel.members(c['right']); return dict(contrast_id=sid, group_id=f"{c['left']};{c['right']}", genome_ids=';'.join(g), species_ids=';'.join(sorted({sel.datasets[x]['species_id'] for x in g})))
    g = sel.members(sid); return dict(group_id=sid, genome_ids=';'.join(g), species_ids=';'.join(sorted({sel.datasets[x]['species_id'] for x in g})))


def run(sel, lib, a, do_render):
    plt = plt_() if do_render else None; n = collections.Counter(); wanted = set(a.figure_id or [])
    for ftype, scope, sid in requests(sel, a):
        if ftype == 'composition_counts':
            key = figure_key(ftype, scope, sid, 'all'); fid = lib.register(key, ftype, scope)
            if wanted and fid not in wanted: continue
            meta = scope_meta(sel, scope, sid); gens = meta['genome_ids'].split(';') if meta['genome_ids'] else []; inps = {g: inputs_of(ftype, sel.datasets[g]) for g in gens}; miss = {g: missing(i) for g, i in inps.items() if missing(i)}
            cs = hashlib.md5(''.join(checksum(i)[0] for i in inps.values()).encode()).hexdigest(); src = '; '.join(f'{g}: satdna_report' for g in gens)
            shared = sel.contrasts[sid]['shared'] if sid in sel.contrasts else []; lim0 = (f'the groups share {shared}: sides not independent; ' if shared else '') + (f'missing input for {sorted(miss)}; ' if miss else '')
            if len(miss) == len(gens) or not do_render:
                st = ('SKIPPED_MISSING_INPUT' if do_render else 'PENDING_INPUT') if len(miss) == len(gens) else 'ELIGIBLE'
                lib.row(fid, figure_type=ftype, scope=scope, data_source=src, source_checksum=cs, render_status=st, question=QUESTION[ftype], limitations=lim0 + ('; '.join(x for v in miss.values() for x in v) if st != 'ELIGIBLE' else ''), **meta); n[st] += 1
                if st == 'SKIPPED_MISSING_INPUT': lib.fail.append(dict(figure_id=fid, figure_type=ftype, render_status=st, reason='; '.join(x for v in miss.values() for x in v), date=time.strftime('%Y-%m-%d')))
                continue
            finish(lib, plt, fid, ftype, scope, sid, meta, src, cs, [u for i in inps.values() for u in checksum(i)[1]], lambda: r_composition(plt, sel, scope, sid, fid), n, a, lim0, composition=True); continue
        d = sel.datasets[sid]; inp = inputs_of(ftype, d); miss = missing(inp); meta = scope_meta(sel, scope, sid); src = '; '.join(f'{role}: {norm(paths_of(p)[0])}' for role, (p, _) in inp.items() if paths_of(p)[0])
        if miss:
            key = figure_key(ftype, scope, sid, '(input missing)'); fid = lib.register(key, ftype, scope)
            if wanted and fid not in wanted: continue
            st = 'SKIPPED_MISSING_INPUT' if do_render else 'PENDING_INPUT'; lib.row(fid, figure_type=ftype, scope=scope, data_source=src, render_status=st, question=QUESTION[ftype], limitations='missing input: ' + '; '.join(miss), **meta); n[st] += 1
            if do_render: lib.fail.append(dict(figure_id=fid, figure_type=ftype, render_status=st, reason='; '.join(miss), date=time.strftime('%Y-%m-%d')))
            continue
        cs, used = checksum(inp); units = units_of(ftype, d, inp); pick = set(a.unit or [])
        if ftype == 'hor_slots' and not pick and not wanted and do_render: pick = default_hor_units(d, inp, units, a.top)
        for rank, (u, size, sname) in enumerate(units):
            key = figure_key(ftype, scope, sid, u); fid = lib.register(key, ftype, scope); sel_now = (fid in wanted) if wanted else ((u in pick) if pick else rank < a.top)
            if not do_render or not sel_now:
                if fid not in lib.man or lib.man[fid]['render_status'] not in ('RENDERED',): lib.row(fid, figure_type=ftype, scope=scope, data_source=src, source_checksum=cs, render_status='ELIGIBLE', n_units=int(size), denominator=sname, question=QUESTION[ftype], limitations=f'unit {u}; not rendered yet', **meta); n['ELIGIBLE'] += 1
                continue
            finish(lib, plt, fid, ftype, scope, sid, meta, src, cs, used, lambda u=u: RENDERERS[ftype](plt, d, inp, u, fid), n, a, f'unit {u}; ')
    lib.save(); return n


def default_hor_units(d, inp, units, top):
    """decision DG2: by default the arrays of the slot table that lie on the chromosome named ...LG20 (one pass over the copy table)"""
    want = {u for u, _, _ in units}; on = collections.Counter()
    for p in paths_of(inp['monomer_copies'][0]):
        for r in stream(p):
            if r['array_id'] in want and r['chrom'].endswith(HOR_DEFAULT_CHROM): on[r['array_id']] += 1
    return {u for u, _ in on.most_common(top)} or {u for u, _, _ in units[:top]}


def finish(lib, plt, fid, ftype, scope, sid, meta, src, cs, used, draw, n, a, lim0, composition=False):
    folder = os.path.join(lib.root, '01_exploration', scope, ''.join(c if c.isalnum() or c in '._-' else '_' for c in str(sid)), ftype); os.makedirs(folder, exist_ok=True); base = os.path.join(folder, f'{fid}__{VERSION}__{cs[:8]}' + (f'__draft{DRAFT[0]}' if DRAFT[0] else ''))
    try:
        res = draw()
        if composition:
            res, miss = res
            if res is None: raise FileNotFoundError('no genome of the request has its composition tables: ' + ', '.join(miss))
            fig, rows, den, lim = res; cols = ['genome_id', 'species_id', 'group', 'series', 'chromosome_id', 'covered_nonN_bp', 'coverage_pct_nonN', 'denominator_bp', 'features', 'bp_raw_summed']; nun = len({(r['genome_id'], r['chromosome_id']) for r in rows}); ev = 'NOT_TESTED'
            obs = f'{len(rows)} values drawn' + (f'; MISSING and not drawn: {", ".join(miss)}' if miss else ''); footer(fig, fid, 'satdna_report counts')
        else: fig, rows, cols, nun, den, ev, obs, lim = res
    except Exception as e:
        st = 'SKIPPED_MISSING_INPUT' if isinstance(e, FileNotFoundError) else 'FAILED_VALIDATION'; lib.row(fid, figure_type=ftype, scope=scope, data_source=src, source_checksum=cs, render_status=st, question=QUESTION[ftype], limitations=lim0 + f'{type(e).__name__}: {e}', **meta)
        lib.fail.append(dict(figure_id=fid, figure_type=ftype, render_status=st, reason=f'{type(e).__name__}: {e}', date=time.strftime('%Y-%m-%d'))); n[st] += 1; return
    wr(base + '.tsv', cols, rows, [f'{fid} ({ftype}, {scope} {sid}): the values drawn; {VERSION}; source checksum {cs}', 'EXPLORATORY: not a manuscript figure; no Extended Data number is assigned (decision DG3)'])
    fig.savefig(base + '.png', dpi=DRAFT[0] or DPI, bbox_inches='tight', facecolor='white'); fig.savefig(base + '.pdf', bbox_inches='tight', facecolor='white')
    if a.svg: fig.savefig(base + '.svg', bbox_inches='tight', facecolor='white')
    plt.close(fig); rel = lambda p: norm(os.path.relpath(p, lib.root))
    lib.row(fid, figure_type=ftype, scope=scope, data_source=src, source_checksum=cs, n_units=nun, denominator=den, evidence_status=ev, render_status='RENDERED', tsv_path=rel(base + '.tsv'), png_path=rel(base + '.png'), vector_path=rel(base + '.pdf'),
            question=QUESTION[ftype], observation=obs, limitations=lim0 + lim + (f'; DRAFT render at {DRAFT[0]} dpi (below the house rule of {DPI}): render again without --draft-dpi before any use' if DRAFT[0] else ''), **meta)
    lib.ids[fid]['renders'] = int(lib.ids[fid].get('renders') or 0) + 1; lib.ids[fid]['last_method_version'] = VERSION; lib.ids[fid]['last_source_checksum'] = cs
    lib.used += [dict(figure_id=fid, role=role, path=p, md5=m, bytes=b, method_version=VERSION) for role, p, m, b in used]; r = lib.man[fid]
    lib.used.append(dict(figure_id=fid, role='figure_source_data', path=rel(base + '.tsv'), md5=md5(base + '.tsv'), bytes=os.path.getsize(base + '.tsv'), method_version=VERSION))
    with open(os.path.join(lib.root, '05_captions_and_receipts', fid + '.md'), 'w', encoding='utf-8', newline='\n') as fh:
        fh.write(f"# {fid}: {ftype} ({scope} {sid})\n\nEXPLORATORY figure, drawn from run tables. Extended Data Fig. [{UNASSIGNED}] (figure_placement_map.tsv).\n\n**Question.** {QUESTION[ftype]}\n\n**What is drawn.** {obs}\n\n"
                 f"**Denominator / units.** {den}; n = {nun}.\n\n**Evidence status.** {ev}\n\n**Limits.** {r['limitations']}\n\n**Genomes.** {r['genome_ids']} (species {r['species_ids']})\n\n**Source.** {src}\n\nsource checksum {cs}; {VERSION}; files {r['png_path']}, {r['vector_path']}, {r['tsv_path']}\n")
    n['RENDERED'] += 1


def place(lib):
    """validate the DG3 mapping layer -> list of problems"""
    P = []; rows = rd(lib.pmap) if os.path.exists(lib.pmap) else []; tgt = collections.defaultdict(set); once = collections.Counter()
    for i, r in enumerate(rows, 1):
        if r['figure_id'] not in lib.ids: P.append(f'row {i}: figure_id {r["figure_id"]} is not in figure_ids.tsv')
        unas = (r.get('figure_number') or UNASSIGNED) == UNASSIGNED
        if r.get('state', '') not in ('', UNASSIGNED, 'ASSIGNED'): P.append(f'row {i}: state {r["state"]}: expected {UNASSIGNED} or ASSIGNED')
        if unas != ((r.get('state') or UNASSIGNED) == UNASSIGNED): P.append(f'row {i}: state and figure_number disagree ({r.get("state")} / {r.get("figure_number")})')
        once[(r['figure_id'], r.get('panel_key', ''), r.get('mapping_version', ''))] += 1
        if not unas: tgt[(r.get('mapping_version', ''), r.get('manuscript_location', ''), r['figure_number'], r.get('panel_letter', ''))].add(r['figure_id'])
    P += [f'target {" ".join(k[1:])} (mapping {k[0]}) is given to {len(v)} figures: {sorted(v)}' for k, v in tgt.items() if len(v) > 1] + [f'{k[0]} panel {k[1]} appears {n} times in mapping version {k[2]}' for k, n in once.items() if n > 1]
    return P, rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('cmd', choices=['validate', 'types', 'plan', 'render', 'curate', 'place']); ap.add_argument('--select', default=''); ap.add_argument('--library', default='')
    for k in ('types', 'scopes', 'genomes', 'unit', 'figure-id'): ap.add_argument('--' + k, nargs='*')
    ap.add_argument('--top', type=int, default=DEFAULT_TOP); ap.add_argument('--svg', action='store_true'); ap.add_argument('--draft-dpi', type=int, default=0, help=f'quick look below the house rule ({DPI} dpi); marked DRAFT in the file name, the picture and the manifest'); ap.add_argument('--status', default=''); ap.add_argument('--reason', default='')
    a = ap.parse_args(); DRAFT[0] = a.draft_dpi if 0 < a.draft_dpi < DPI else 0; here = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); seldir = a.select or (os.path.join(here, 'config', 'figure_library') if os.path.isdir(os.path.join(here, 'config', 'figure_library')) else '')
    if a.cmd == 'types':
        for t in TYPES: print(f"{t['figure_type']:<24s} {t['producer']:<34s} {t['scopes']:<16s} {t['audit_state']}")
        return
    sel = Selection(seldir); libdir = a.library
    if not libdir:
        try:
            import sc5; libdir = os.path.join(sc5.run_root(), 'FIGURE_LIBRARY_v50')
        except Exception as e: sys.exit(f'!! --library not given and the run root of the config could not be read ({e})')
    lib = Library(libdir); sel.write(lib.inv)
    for p in sel.problems: print(f'{p[0]:<8s}{p[1]}.tsv row {p[2]} [{p[3]}]: {p[4]}', flush=True)
    if a.cmd == 'validate':
        lib.save(); print(f'selection: {len(sel.datasets)} datasets, {len(sel.groups)} groups, {len(sel.contrasts)} contrasts, {len(sel.chroms)} chromosome selections; errors {len(sel.errors())}, warnings {len(sel.problems) - len(sel.errors())} -> {norm(lib.inv)}/selection_problems.tsv'); sys.exit(1 if sel.errors() else 0)
    if a.cmd == 'place':
        P, rows = place(lib); lib.save()
        for p in P: print('PROBLEM ' + p)
        print(f'figure_placement_map.tsv: {len(rows)} rows, {sum(1 for r in rows if (r.get("figure_number") or UNASSIGNED) == UNASSIGNED)} {UNASSIGNED}; problems {len(P)}'); sys.exit(1 if P else 0)
    if a.cmd == 'curate':
        if a.status not in CURATION: sys.exit(f'!! --status {a.status}: one of {CURATION}')
        if a.status == 'EXCLUDED_WITH_REASON' and not a.reason: sys.exit('!! EXCLUDED_WITH_REASON needs --reason')
        dest = {'CANDIDATE': '02_candidate_panels', 'SELECTED_ED': '03_curated_extended_data', 'SELECTED_MAIN': '04_curated_main_text'}.get(a.status)
        for fid in a.figure_id or []:
            r = lib.man.get(fid)
            if r is None: sys.exit(f'!! {fid}: not in the manifest')
            if dest and r['render_status'] != 'RENDERED': sys.exit(f'!! {fid}: render_status {r["render_status"]}: only a rendered figure can be selected')
            r['curation_status'] = a.status
            if a.reason: r['limitations'] = (r['limitations'] + '; ' if r['limitations'] else '') + f'curation {time.strftime("%Y-%m-%d")} {a.status}: {a.reason}'
            if dest:
                for k in ('png_path', 'vector_path', 'tsv_path'): shutil.copy2(os.path.join(lib.root, r[k]), os.path.join(lib.root, dest, os.path.basename(r[k])))
            print(f'{fid}: curation_status {a.status}' + (f' (copied to {dest}; the id and the source files are unchanged)' if dest else ''))
        lib.save(); return
    if sel.errors(): lib.save(); sys.exit(f'!! {len(sel.errors())} error(s) in the selection files (00_inventory/selection_problems.tsv): nothing planned or rendered')
    n = run(sel, lib, a, a.cmd == 'render')
    print(f'{a.cmd}: ' + (', '.join(f'{k} {v}' for k, v in sorted(n.items())) or 'no figure asked') + f'; manifest {len(lib.man)} rows -> {norm(lib.pm)}', flush=True)


if __name__ == '__main__':
    main()
