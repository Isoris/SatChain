"""layers_common.py (SatChain v5.0; NEW): helpers shared by the stages that implement the non-exclusive fork
(docs/SPEC_fork_evidence_layers_v5.0.md sections 4, 5, 7): e_seed_tracts.py, e_library.py, satlib_labels.py, rejoin_layers.py,
arch_layers.py, gates_layers.py. No analysis happens here.

  rd / wr / md5 / nrows      tab-separated tables (lines starting with '#' are comments), md5 of a file
  Fai                        FASTA random access through the .fai (never loads a chromosome it is not asked for)
  Scope                      a test restriction: --chrom C [C ...] and / or --region chrom:start-end [...]; empty = whole genome
  Sources                    the register of what a stage read: one row per source with its state (present, fallback, absent,
                             outside_run_root). A missing optional source is a ROW with state 'absent', never a zero count.
  Index                      overlap queries on (start0, end, payload) lists per chromosome
  load_evidence              the evidence tables of fork_evidence.py (<fork>/evidence_classes.tsv, evidence_segments.tsv; contract:
                             genome, set, array_id, monomer_class, chrom, start0, end, evidence_label, primitive_motif,
                             primitive_period_bp, unit_bp, size_bin_legacy_v49, size_bin_design). When they are absent the caller is
                             told (state 'fallback') and gets the route tables of fork_route.py in the same columns with
                             evidence_label = 'not_computed': primitive period of the class consensus, no test, no label.
Coordinates everywhere: 0-based, half-open."""
import bisect, collections, csv, hashlib, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sizerule
csv.field_size_limit(1 << 30)
TAB = '\t'
KEY = ['genome', 'set', 'array_id', 'monomer_class', 'chrom', 'start0', 'end']          # key columns shared by every table of the fork (spec section 4)
LABELS = ('motif_tract', 'compound_module', 'monomer_satellite', 'unresolved')          # evidence labels of the spec (section 3)
NOT_COMPUTED = 'not_computed'
# the two libraries (satDNA families: satlib_labels.py; E: e_library.py) are parallel in form: same first columns, same manifest
LIB_KEY = ['library_id', 'entry_type', 'genome', 'sequence', 'length_bp', 'copies', 'evidence_label', 'size_bin_legacy_v49', 'size_bin_design', 'status', 'source_table']
MANIFEST_COLS = ['file', 'rows', 'md5', 'source_stage', 'library', 'version']
_RC = str.maketrans('ACGTN', 'TGCAN')


def rc(s): return s.translate(_RC)[::-1]


def strict_primitive(m):
    """the shortest unit u with m == u * k, k a whole number. NOT sizerule.primitive: that one accepts an unfinished last repeat
    (primitive('ACACA') = 'AC'), which is right for a consensus but drops a period-5 tract that starts A-C-A-C-A (review finding 5)."""
    n = len(m)
    for q in range(1, n + 1):
        if n % q == 0 and m[:q] * (n // q) == m: return m[:q]
    return m


def peak_mb():
    """peak resident memory of this process in MB (psutil; '' when psutil is not installed)"""
    try:
        import psutil
        mi = psutil.Process().memory_info(); return round(getattr(mi, 'peak_wset', mi.rss) / 1e6)
    except Exception: return ''


def other_genome_rows(path, genomes, key='genome'):
    """rows of an existing JOINT table that belong to genomes outside this call (kept, so a one-genome call does not remove the others)"""
    return [r for r in rd(path) if r.get(key) and r[key] not in genomes and r[key] != 'all']


def norm(p): return str(p).replace('\\', '/')


def rd(path):
    """rows of a tab-separated table as dicts; [] when the file is missing (the caller records the state)"""
    if not path or not os.path.exists(path): return []
    with open(path, encoding='utf-8', newline='') as fh:
        return list(csv.DictReader((l for l in fh if not l.startswith('#')), delimiter=TAB))


def header(path):
    with open(path, encoding='utf-8') as fh:
        for l in fh:
            if not l.startswith('#'): return l.rstrip('\n').rstrip('\r').split(TAB)
    return []


def nrows(path):
    """data rows of a table (comment lines and the header not counted)"""
    n = -1
    with open(path, encoding='utf-8') as fh:
        for l in fh:
            if not l.startswith('#') and l.strip(): n += 1
    return max(n, 0)


def wr(path, cols, rows, comments=()):
    os.makedirs(os.path.dirname(path) or '.', exist_ok=True)
    with open(path, 'w', encoding='utf-8', newline='\n') as fh:
        for c in comments: fh.write('# ' + c + '\n')
        fh.write(TAB.join(cols) + '\n')
        for r in rows: fh.write(TAB.join('' if r.get(c) is None else str(r.get(c)) for c in cols) + '\n')
    return len(rows)


def md5(path):
    h = hashlib.md5()
    with open(path, 'rb') as fh:
        for b in iter(lambda: fh.read(1 << 24), b''): h.update(b)
    return h.hexdigest()


class Fai:
    def __init__(self, fa):
        if not os.path.exists(fa + '.fai'): sys.exit(f'!! {fa}.fai missing: FASTA access goes through the index (stage genome / prep_genome writes it)')
        self.path = fa; self.fh = open(fa, 'rb'); self.idx = {}
        for l in open(fa + '.fai', encoding='utf-8'):
            f = l.split(TAB); self.idx[f[0]] = (int(f[1]), int(f[2]), int(f[3]), int(f[4]))

    def length(self, c): return self.idx[c][0]

    def get(self, c, s, e):
        L, off, lb, lw = self.idx[c]; s = max(0, s); e = min(L, e)
        if e <= s: return ''
        a = off + (s // lb) * lw + s % lb; b = off + ((e - 1) // lb) * lw + (e - 1) % lb + 1
        self.fh.seek(a); return self.fh.read(b - a).replace(b'\n', b'').replace(b'\r', b'').decode().upper()


class Scope:
    """test restriction. Scope([], []) = everything. A feature is in scope when it overlaps a named region or lies on a named chromosome."""
    def __init__(self, chroms=None, regions=None):
        self.chroms = set(chroms or ()); self.regions = []
        for r in regions or ():
            try:
                c, se = r.rsplit(':', 1); s, e = se.replace(',', '').split('-'); self.regions.append((c, int(s), int(e)))
            except ValueError: sys.exit(f'!! --region {r}: expected chrom:start-end (0-based, half-open)')
        self.all = not self.chroms and not self.regions

    def has(self, chrom, a, b):
        if self.all or chrom in self.chroms: return True
        return any(c == chrom and a < e and b > s for c, s, e in self.regions)

    def chrom_wanted(self, chrom): return self.all or chrom in self.chroms or any(c == chrom for c, _, _ in self.regions)

    def text(self):
        if self.all: return 'whole genome'
        return 'RESTRICTED (test): ' + '; '.join(sorted(self.chroms) + [f'{c}:{s}-{e}' for c, s, e in self.regions])


def add_scope_args(ap):
    ap.add_argument('--chrom', nargs='*', default=[], help='test restriction: only these chromosomes')
    ap.add_argument('--region', nargs='*', default=[], help='test restriction: only features overlapping chrom:start-end (0-based, half-open)')


class Sources:
    COLS = ['genome', 'source', 'layer', 'state', 'path', 'rows_in_file', 'rows_in_scope', 'rows_written', 'md5', 'note']

    def __init__(self, run_root=''): self.rows = []; self.root = os.path.normcase(os.path.abspath(run_root)) if run_root else ''

    def add(self, genome, source, path, layer='', rows_in_file='', rows_in_scope='', rows_written='', state=None, note='', want_md5=True):
        ex = bool(path) and os.path.exists(path)
        if state is None:
            state = 'present' if ex else 'absent'
            if ex and self.root and not os.path.normcase(os.path.abspath(path)).startswith(self.root + os.sep): state = 'present_outside_run_root'
        if not ex:   # an absent source has no counts: blank, never zero
            rows_in_file = rows_in_scope = rows_written = ''
        r = dict(genome=genome, source=source, layer=layer, state=state, path=norm(path or ''), rows_in_file=rows_in_file, rows_in_scope=rows_in_scope, rows_written=rows_written,
                 md5=md5(path) if ex and want_md5 and os.path.isfile(path) and os.path.getsize(path) < (1 << 31) else '', note=note)
        self.rows.append(r)
        if state not in ('present',): print(f'NOTE source {source} ({genome}): {state}: {norm(path or "")}' + (f' | {note}' if note else ''), flush=True)
        return r

    def write(self, path): wr(path, self.COLS, self.rows)


class Index:
    """overlap queries; items = (start0, end, payload) per chromosome"""
    def __init__(self): self.d = collections.defaultdict(list); self.ready = False

    def add(self, chrom, a, b, payload=None): self.d[chrom].append((a, b, payload))

    def finish(self):
        self.st = {}; self.mx = {}
        for c, v in self.d.items():
            v.sort(key=lambda x: (x[0], x[1])); self.st[c] = [x[0] for x in v]; m = 0; run = []
            for x in v: m = max(m, x[1]); run.append(m)
            self.mx[c] = run
        self.ready = True

    def q(self, chrom, a, b):
        """items overlapping [a, b) by at least 1 bp"""
        if not self.ready: self.finish()
        v = self.d.get(chrom)
        if not v: return []
        hi = bisect.bisect_left(self.st[chrom], b); lo = bisect.bisect_left(self.mx[chrom], a + 1); return [x for x in v[lo:hi] if x[1] > a and x[0] < b]


def union_bp(iv):
    """bp covered by a list of (start, end)"""
    n = 0; end = -1
    for a, b in sorted(iv):
        if b <= end: continue
        n += b - max(a, end); end = b
    return n


def size_bins(period_bp):
    """(legacy_v49, design) size bin of a period in bp; ('', '') when unknown"""
    try: p = float(period_bp)
    except (TypeError, ValueError): return '', ''
    if p <= 0: return '', ''
    return sizerule.unit_class(p, 'legacy_v49'), sizerule.unit_class(p, 'design')


SEG_KEEP = KEY + ['segment_id', 'evidence_label', 'primitive_motif', 'primitive_period_bp', 'unit_bp', 'size_bin_legacy_v49', 'size_bin_design', 'label_source', 'label_reason']


def iter_segments(fork_dir, G):
    """the class segments ONE ROW AT A TIME (nothing is held): (state, generator). Each row carries the contract columns, start0 / end as
    int and file_row = its row number in the source file (1 = first data row). Fallback rows as in load_evidence."""
    ps = os.path.join(fork_dir, 'evidence_segments.tsv')
    if os.path.exists(ps) and os.path.exists(os.path.join(fork_dir, 'evidence_classes.tsv')):
        keeps = [k for k in SEG_KEEP if k in header(ps)]
        def gen():
            with open(ps, encoding='utf-8', newline='') as fh:
                for i, r in enumerate(csv.DictReader((l for l in fh if not l.startswith('#')), delimiter=TAB), 1):
                    d = {k: r[k] for k in keeps}; d['start0'] = int(r['start0']); d['end'] = int(r['end']); d.setdefault('segment_id', ''); d['file_row'] = i; yield d
        return 'evidence', gen()
    pr = os.path.join(fork_dir, 'route_segments.tsv')
    if not os.path.exists(pr): sys.exit(f'!! {fork_dir}: neither evidence_segments.tsv (fork_evidence.py) nor route_segments.tsv (fork_route.py): run stage fork first')
    def gen():
        with open(pr, encoding='utf-8', newline='') as fh:
            for i, r in enumerate(csv.DictReader(fh, delimiter=TAB), 1):
                if not int(r['n_copies']): continue
                l, d = size_bins(r['primitive_period_bp'])
                yield dict(genome=G, set=r['set'], array_id=r['array_id'], monomer_class=r['dominant_class'], chrom=r['chrom'], start0=int(r['start0']), end=int(r['end']), evidence_label=NOT_COMPUTED,
                           primitive_motif=r['primitive_motif'], primitive_period_bp=r['primitive_period_bp'], unit_bp=r['unit_bp'], size_bin_legacy_v49=l, size_bin_design=d, segment_id=r['segment_id'],
                           n_classes=r.get('n_classes', ''), file_row=i)
    return 'fallback', gen()


def load_classes(fork_dir, G):
    """(state, {(set, array_id, monomer_class): row}) without reading the segment table"""
    return load_evidence(fork_dir, G, None, Scope(['(classes only: no segment is kept)']))[:2]


def load_evidence(fork_dir, G, src=None, scope=None):
    """-> (state, classes {(set, array_id, monomer_class): row}, segments [row]); rows carry the contract columns.
    scope (a Scope): only the segments inside it are kept (load_evidence.rows_in_file = rows of the whole file).
    state = 'evidence' (tables of fork_evidence.py) or 'fallback' (route tables of fork_route.py, evidence_label = not_computed)."""
    pc, ps = os.path.join(fork_dir, 'evidence_classes.tsv'), os.path.join(fork_dir, 'evidence_segments.tsv')
    need = ['set', 'array_id', 'monomer_class', 'evidence_label']
    if os.path.exists(pc) and os.path.exists(ps):
        miss = [k for k in need if k not in header(pc)] + [k for k in need + ['chrom', 'start0', 'end'] if k not in header(ps)]
        if miss: sys.exit(f'!! {fork_dir}: evidence tables lack the contract columns {sorted(set(miss))} (fork_evidence.py changed its header?)')
        # streamed, contract columns only: evidence_segments.tsv has one row per stretch of copies (1.5 million rows, 0.4 GB for one genome)
        keepc = [k for k in KEY + ['evidence_label', 'primitive_motif', 'primitive_period_bp', 'unit_bp', 'size_bin_legacy_v49', 'size_bin_design', 'label_reason', 'n_copies', 'consensus_motif_1to6', 'consensus_motif_1to9'] if k in header(pc)]
        keeps = [k for k in KEY + ['segment_id', 'evidence_label', 'primitive_motif', 'primitive_period_bp', 'unit_bp', 'size_bin_legacy_v49', 'size_bin_design', 'label_source', 'label_reason'] if k in header(ps)]
        C = {}; S = []; nfile = 0
        with open(pc, encoding='utf-8', newline='') as fh:
            for r in csv.DictReader((l for l in fh if not l.startswith('#')), delimiter=TAB): C[(r['set'], r['array_id'], r['monomer_class'])] = {k: r[k] for k in keepc}
        with open(ps, encoding='utf-8', newline='') as fh:
            for r in csv.DictReader((l for l in fh if not l.startswith('#')), delimiter=TAB):
                nfile += 1; s, e = int(r['start0']), int(r['end'])
                if scope is not None and not scope.has(r['chrom'], s, e): continue
                d = {k: sys.intern(r[k]) for k in keeps}; d['start0'] = s; d['end'] = e; d.setdefault('segment_id', ''); d['file_row'] = nfile; S.append(d)
        load_evidence.rows_in_file = nfile
        if src is not None:
            src.add(G, 'evidence_classes', pc, rows_in_file=len(C)); src.add(G, 'evidence_segments', ps, rows_in_file=nfile, want_md5=False)
        return 'evidence', C, S
    pr, pk = os.path.join(fork_dir, 'route_segments.tsv'), os.path.join(fork_dir, 'route_classes.tsv')
    if not os.path.exists(pr): sys.exit(f'!! {fork_dir}: neither evidence_segments.tsv (fork_evidence.py) nor route_segments.tsv (fork_route.py): run stage fork first')
    print(f'WARNING {G}: {norm(ps)} is ABSENT (stage fork_evidence not run). FALLBACK: route_segments.tsv / route_classes.tsv; evidence_label = {NOT_COMPUTED} '
          f'(primitive period of the class consensus only: no R1-R4, no module test)', flush=True)
    C = {}
    for r in rd(pk):
        l, d = size_bins(r['primitive_period_bp'])
        C[(r['set'], r['array_id'], r['monomer_class'])] = dict(genome=G, set=r['set'], array_id=r['array_id'], monomer_class=r['monomer_class'], evidence_label=NOT_COMPUTED, primitive_motif='',
                                                               primitive_period_bp=r['primitive_period_bp'], unit_bp=r['unit_bp'], size_bin_legacy_v49=l, size_bin_design=d)
    S = []
    for r in rd(pr):
        if not int(r['n_copies']): continue      # an array without step-03 copies has no class segment
        S.append(dict(genome=G, set=r['set'], array_id=r['array_id'], monomer_class=r['dominant_class'], chrom=r['chrom'], start0=int(r['start0']), end=int(r['end']), evidence_label=NOT_COMPUTED,
                      primitive_motif=r['primitive_motif'], primitive_period_bp=r['primitive_period_bp'], unit_bp=r['unit_bp'], size_bin_legacy_v49=size_bins(r['primitive_period_bp'])[0],
                      size_bin_design=size_bins(r['primitive_period_bp'])[1], segment_id=r['segment_id'], n_classes=r.get('n_classes', '')))
        k = (r['set'], r['array_id'], r['dominant_class'])
        if k in C and not C[k]['primitive_motif']: C[k]['primitive_motif'] = r['primitive_motif']
    load_evidence.rows_in_file = len(S)
    if scope is not None: S = [r for r in S if scope.has(r['chrom'], r['start0'], r['end'])]
    if src is not None:
        src.add(G, 'evidence_classes', pc, state='absent', note='fork_evidence.py not run'); src.add(G, 'evidence_segments', ps, state='absent', note='fork_evidence.py not run')
        src.add(G, 'route_classes (fallback for evidence_classes)', pk, rows_in_file=len(C), state='fallback', note=f'evidence_label = {NOT_COMPUTED}')
        src.add(G, 'route_segments (fallback for evidence_segments)', pr, rows_in_file=len(S), state='fallback', note=f'evidence_label = {NOT_COMPUTED}; a segment = consecutive copies of one SIZE class, class = its dominant class')
    return 'fallback', C, S
