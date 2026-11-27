"""
te_path.py  (v4.5.1; shared by 30 and 34 in --te-aware mode)

Builds the physical copy path of one array with TE insertions made explicit.
StringDecomposer force-tiles an inserted TE with low-identity "monomer" copies;
those tiles are dropped, but the TE itself is NOT masked: it enters the path as
one state 'TE:<superfamily>' per insertion (45_te_insertions.bed), so a unit
that was amplified together with a TE (TE-satellite composite, second-order
periodicity) is visible to the HOR n-gram screen and as a TE node in the graph.

Per copy (genomic order):
  dropped  copy >= 50 % inside an insertion interval of the same array (its TE
           is emitted once as a TE token)
  X        copy not promoted by 36 (truncated / identity below id_sat, id_mini):
           placeholder that keeps the phase but never forms an n-gram or an edge
  S        promoted copy -> state class+strand
Between two path elements the remaining unexplained distance
residual = gap - inserted_bp; residual > max_gap_frac x period breaks the path.

build_path returns tokens (kind, payload):
  ('S', copy) | ('X', copy) | ('TE', (label, bp)) | ('BREAK', 'gap' | 'te_with_loss')
"""
import bisect, collections, csv, os


def load_insertions(out_dir):
    p = os.path.join(out_dir, '45_te_insertions.bed')
    if not os.path.exists(p): raise SystemExit('45_te_insertions.bed missing: run 45_te_array_classification.py first')
    ins = collections.defaultdict(list)
    for line in open(p):
        c, s, e, name = line.split('\t')[:4]
        aid, cls = (name.split('|', 1) + ['TE'])[:2]
        ins[aid].append((int(s), int(e), 'TE:' + cls.split(',')[0]))
    for k in ins: ins[k].sort()
    return ins


def load_promoted(out_dir):
    prom = {}
    with open(os.path.join(out_dir, '36_monomers_final.tsv'), newline='') as fh:
        for r in csv.DictReader(fh, delimiter='\t'): prom[r['monomer_id']] = r['promoted'] == '1'
    return prom


def _hits(iv, s, e):
    """indices of intervals overlapping [s,e)"""
    if s >= e or not iv: return []
    k = max(0, bisect.bisect_right(iv, (s,)) - 1); out = []
    for j in range(k, len(iv)):
        if iv[j][0] >= e: break
        if iv[j][1] > s: out.append(j)
    return out


def build_path(rows, period, iv, promoted, max_gap_frac=0.5):
    """rows: copy dicts sorted by genomic_start_0based (monomer_id, genomic_start_0based, genomic_end)"""
    tol = max_gap_frac * max(1, period)
    out = []; prev_end = None; pending = set(); emitted = set()

    def emit(js):
        for j in sorted(js):
            if j not in emitted: out.append(('TE', (iv[j][2], iv[j][1] - iv[j][0]))); emitted.add(j)

    for r in rows:
        s, e = int(r['genomic_start_0based']), int(r['genomic_end'])
        hs = _hits(iv, s, e)
        if hs and sum(min(e, iv[j][1]) - max(s, iv[j][0]) for j in hs) >= 0.5 * (e - s):
            pending.update(hs); continue                          # tile of an inserted TE: replaced by its TE token
        if prev_end is not None:
            gap = s - prev_end
            js = pending | {j for j in _hits(iv, prev_end, s) if (min(s, iv[j][1]) - max(prev_end, iv[j][0])) >= 0.5 * (iv[j][1] - iv[j][0])}
            inserted = sum(max(0, min(s, iv[j][1]) - max(prev_end, iv[j][0])) for j in js)
            emit(js)
            if gap - inserted > tol: out.append(('BREAK', 'te_with_loss' if js else 'gap'))
        else:
            emit(pending)
        out.append(('S' if promoted.get(r['monomer_id'], False) else 'X', r))
        prev_end = e; pending = set()
    emit(pending)
    return out
