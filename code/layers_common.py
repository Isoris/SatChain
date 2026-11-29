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
# round F1c (2026-11-29): evidence labels that rest on a method with control cells (same keys as satlib_labels.LABEL_CHECK and gates_layers.LABEL_METHODS; gate
# gpromote compares the three). A reader that carries the PROMOTED label takes it from satlib_labels (class_labels.tsv / families_labelled.tsv, column
# evidence_label_promoted, gated); where that table has no row for the class, promoted_label_fallback() gives the label itself when it needs no check and a
# not_promoted text otherwise, so an unchecked label is never shown as promoted.
PROMOTION_CHECKED_LABELS = ('compound_module',)


def promoted_label_fallback(label):
    """promoted view of an evidence label for a class WITHOUT a row in satlib_labels/class_labels.tsv"""
    if label in PROMOTION_CHECKED_LABELS: return f'not_promoted ({label}: no promoted label for this class in satlib_labels/class_labels.tsv)'
    return label or ''


# round F1d (2026-11-29): the fitted exponential tail P (mc_tail) is NOT conservative on skewed bounded nulls (recurrence verifier: 0.2 x the exact P at exact
# P 1e-4), so a call that holds only through a tail P is never more than SUPPORTED_PROVISIONAL and is never promoted. The P that is computed and written is
# unchanged; these two functions only say whether the tail decided, and cap the status. Used by c4_calib_summary.py / c4_catalogue.py; gate gpromote has its own reading.
TAIL_KIND = 'exp_tail'


def tail_decides(passed, kind, p_emp, cut_emp):
    """passed = the call of record (P <= cut, P possibly a tail P); kind = how that P was read (empirical | exp_tail(...) | empirical_unresolved | '');
    p_emp = the empirical permutation P of the same test; cut_emp = the cut recomputed on empirical P only.
    -> (call under the empirical P alone: 'yes' | 'no' | '' when it cannot be computed, tail decides: 'no' | 'yes' | 'unknown').
    'yes' = the two calls differ; 'unknown' = no test kind or no empirical P for a test that has a P (treated as tail-decided by every reader)."""
    if kind in ('', None) or p_emp in ('', None) or cut_emp in ('', None): return '', 'unknown'
    pe = float(p_emp) <= float(cut_emp)
    return ('yes' if pe else 'no'), ('yes' if pe != bool(passed) else 'no')


def cap_tail(status, decides, axis_validation_empirical='VALIDATED'):
    """status of one test axis after the tail rule: SUPPORTED stays only when the tail does not decide the call AND the axis validates on empirical P alone.
    -> (status, reason added or '')"""
    if status != 'SUPPORTED': return status, ''
    if decides != 'no': return 'SUPPORTED_PROVISIONAL', ('the call holds only through the fitted tail P (the empirical permutation P alone does not pass)' if decides == 'yes' else 'no empirical P / test kind for this call: it cannot be shown that the tail P does not decide') + ': capped, never promoted'
    if axis_validation_empirical != 'VALIDATED': return 'SUPPORTED_PROVISIONAL', f'the control cells of the axis read on empirical P alone are {axis_validation_empirical}: the validation of record rests on tail P: capped, never promoted'
    return status, ''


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


PARENT_COLS = ['genome', 'feature_kind', 'feature_id', 'chrom', 'feature_start0', 'feature_end', 'set', 'array_id', 'monomer_id', 'monomer_class', 'copy_start0', 'copy_end', 'copy_strand', 'copy_unit_bp',
               'overlap_bp', 'feature_inside_copy', 'feature_start_offset_in_copy', 'feature_end_offset_in_copy']


def parent_copy_links(genome, kind, features, set_dirs, out_path, comments=()):
    """COPY-LEVEL PARENTS of nested features (request of lane F5, decision CR5; 2026-11-29): one row per (feature, step-03 monomer copy) that
    overlap by >= 1 bp, with the copy id of step 03 (monomer_id), so an exact tract or an E copy can name its parent copy and run.
    features = [(chrom, start0, end, feature_id)]; set_dirs = [(set name, folder with 03_monomer_copies.tsv)] (a folder without the table is
    skipped and counted). The copies table is streamed (never held in memory); the features are indexed. Offsets are counted on the genome
    strand from the copy start (0-based; may be negative or beyond the copy when the feature is not inside it). A feature without a copy has
    no row. Returns dict(features, features_with_parent, links, sets_read, sets_absent)."""
    idx = Index()
    for ch, s, e, fid in features: idx.add(ch, int(s), int(e), fid)
    idx.finish(); seen = set(); n = 0; read = []; absent = []
    os.makedirs(os.path.dirname(out_path) or '.', exist_ok=True)
    with open(out_path, 'w', encoding='utf-8', newline='\n') as out:
        for c in comments: out.write('# ' + c + '\n')
        out.write(TAB.join(PARENT_COLS) + '\n')
        for sname, d in set_dirs:
            p = os.path.join(d, '03_monomer_copies.tsv')
            if not os.path.exists(p): absent.append(sname); continue
            read.append(sname)
            with open(p, encoding='utf-8') as fh:
                h = fh.readline().rstrip('\n').split(TAB); ix = {k: i for i, k in enumerate(h)}
                need = ('array_id', 'chrom', 'genomic_start_0based', 'genomic_end', 'monomer_class')
                if any(k not in ix for k in need): absent.append(f'{sname} (columns missing)'); read.pop(); continue
                g = lambda f, k: f[ix[k]] if k in ix and ix[k] < len(f) else ''
                cut = max(ix.get(k, 0) for k in need + ('monomer_id', 'strand', 'expected_period_bp')) + 1
                for line in fh:
                    f = line.rstrip('\n').split(TAB, cut); ch = f[ix['chrom']]
                    if ch not in idx.d: continue
                    cs, ce = int(f[ix['genomic_start_0based']]), int(f[ix['genomic_end']])
                    for fs, fe_, fid in idx.q(ch, cs, ce):
                        seen.add((ch, fs, fe_, fid)); n += 1
                        out.write(TAB.join(str(x) for x in (genome, kind, fid, ch, fs, fe_, sname, g(f, 'array_id'), g(f, 'monomer_id'), g(f, 'monomer_class'), cs, ce, g(f, 'strand'), g(f, 'expected_period_bp') or ce - cs,
                                                            min(ce, fe_) - max(cs, fs), 'yes' if fs >= cs and fe_ <= ce else 'no', fs - cs, fe_ - cs)) + '\n')
    return dict(features=len(features), features_with_parent=len(seen), links=n, sets_read=read, sets_absent=absent)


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


# ------------------------------------------------------------------ validation cells (2026-11-29; promotion gate gpromote of gates_layers.py)
# ONE table form for every planted control grid of the E way: one row per control cell, never pooled. The gate recomputes the validation of a
# method from the columns kind / cell / called / n (its own arithmetic); the column method_validation is what the stage wrote, never what the gate reads.
CELL_COLS = ['method', 'method_key', 'genome', 'kind', 'cell', 'counted', 'called', 'n', 'rate', 'limit', 'within_limit', 'method_validation']


def cell_rows(method, key, genome, cells, counted=''):
    """cells = [(kind = POS | NEG | REPORTED, cell label, called, n)] -> rows of CELL_COLS. Validation by the per-cell rule of
    evidence_status.validate_cells: every POS cell alone, every NEG category alone (rows of one NEG label are added); REPORTED rows do not count."""
    import evidence_status as ES
    v = ES.validate_cells([(c, k, n) for kd, c, k, n in cells if kd == 'POS'], [(c, k, n) for kd, c, k, n in cells if kd == 'NEG'])['validation']; out = []
    for kd, c, k, n in cells:
        rate = k / n if n else None
        wl = '' if kd == 'REPORTED' or rate is None else 'yes' if (rate >= ES.MIN_POWER if kd == 'POS' else rate <= ES.MAX_FALSE) else 'no'
        out.append(dict(method=method, method_key=key, genome=genome, kind=kd, cell=c, counted=counted, called=k, n=n, rate='' if rate is None else f'{rate:.4f}',
                        limit='' if kd == 'REPORTED' else f'>= {ES.MIN_POWER}' if kd == 'POS' else f'<= {ES.MAX_FALSE}', within_limit=wl, method_validation=v))
    return out


def cells_validation(rows):
    """{(method, method_key): VALIDATED | PROVISIONAL | FAILED_VALIDATION} of rows in the CELL_COLS form (the stages' own reading; the gate has its own)"""
    import evidence_status as ES
    by = {}
    for r in rows: by.setdefault((r['method'], r.get('method_key', '')), []).append(r)
    return {k: ES.validate_cells([(r['cell'], float(r['called'] or 0), int(float(r['n'] or 0))) for r in v if r['kind'] == 'POS'],
                                 [(r['cell'], float(r['called'] or 0), int(float(r['n'] or 0))) for r in v if r['kind'] == 'NEG'])['validation'] for k, v in by.items()}
