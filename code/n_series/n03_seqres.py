"""n03_seqres.py (stage n03_seqres; 2026-12-18, lane WL139 / WL08_SEQRES): NUCLEOTIDE-RESOLVED characterisation of every E copy. DESCRIPTIVE:
no test, no null, no mechanism. Absolute base counts are primary; percentages are derived columns.
Each copy reading is compared with
  reference   the per-genome entry reference of the scan
  consensus   rebuilt here: e_compound_scan.consensus(centre = the most common exact reading, members = all copy readings of the entry)
              (ties of the centre: longer, then alphabetical = the order of the scan)
  host        a pure host-motif string of the length of the copy, in the phase with the fewest edits (ties: lowest phase)
ALIGNMENT   global, unit costs, n03_characterise.edit_counts = edlib NW; the reported positions are those of the ONE path edlib returns
  (deterministic). TIE RULE: equal-cost paths are COUNTED by an independent dynamic programme; n_optimal > 1 means that at least one change
  can be placed at another position for the same cost. Each change has position_fixed = 1 when it is in every optimal path.
  ins position j = extra base(s) of the copy AFTER reference base j (0 = before the first base).
GENOME WINDOW (cut-independent)   the scan aligns ACACAC-type pad + reference + pad (6 bp each) inside reading +- 15 bp and (i) starts BOTH
  pads at phase 0 of the motif whatever the host really does there, (ii) ignores bases that only the copy has. Here the same window is
  aligned to modal left flank + reference + modal right flank: the 6 bp next to the copies whose reading equals the reference (none: the
  copies with the fewest edits), so a constant phase offset is not a change, and insertions are counted. Zones: upstream (-6..-1), element
  (1..L; an insertion between two element columns is an element change), downstream junction (L+1..L+6). element_min / element_max = fewest /
  most element changes over ALL optimal alignments of the window. SPACER = host tract between this copy and the next short interruption of
  the same module in reading direction, without 6 bp at each end; edits to a pure host string (best phase).
  By construction of the scan a reading ends where a pure host tract of >= max(12, 4p) bp starts, so a changed base next to the element is
  moved INTO the reading: zone rates are descriptions, not comparable substitution rates.
Q01 CLASS   for each copy: identical_reading | zero divergence in the scan but another reading, split by the genome window into
  element_change (the scan did not see it: insertion, or pad phase) > junction_change_{upstream,downstream,both} > beyond_junction (the
  reading continues past the 6-bp zone) > cut_only (no base differs in the window) ; else divergent_element.
K-MER CURVES   k = 1..L(reference). eligible windows = L - k + 1 (reference windows). positional = windows whose k bases are k consecutive
  identical alignment columns; non-positional = multiset intersection of the k-mers of the two sequences, same strand, anywhere.
  positional <= non-positional always. Share per copy -> mean over copies of an entry -> mean over entries; pooled = sum matches / sum windows.
MINIMUM n   MIN_COPIES = 10 copies for a stratum inside one entry and for a pattern; MIN_ENTRIES = 5 entries for an entry-averaged stratum.
PATTERN RULE, written 2026-12-18 before any entry-level result was looked at (the readings of Mac_AC_E117, Gar_AC_E21 and Gar_AC_E9 had been
seen). On the consensus comparison, entries with >= 10 copies. A change counts at its consensus position; an insertion at the base before it.
  no_change   no copy differs from the consensus
  recurrent   exact readings other than the consensus, each held by >= 3 copies and >= 10 % of the copies, together hold >= 50 % of the changed copies
  core        a run of >= max(5, L/3) consecutive positions each changed in <= 5 % of the copies, AND >= 1 position outside changed in >= 20 %
  clustered   a window of ceil(L/3) consecutive positions holds >= 2/3 of all changes (L >= 6)
  isolated    >= 50 % of the changed copies have exactly one change
  All flags are reported; primary label = first that holds in the order above, else 'mixed'.
CAUSE of identity < 80 % to the own reference (exclusive, first that holds; marginal counts given beside it)
  nested_member   the copy came from a member cluster merged by NESTING and that cluster's own consensus is < 80 % to the reference
  merged_member   the same for a member cluster joined otherwise (consensus merge / former reference)
  length          the copy's own cluster is >= 80 %, but copy / reference length ratio < 0.8, so 80 % cannot be reached (partial or extended)
  short           <= 2 edits are enough to fall below 80 % (longer sequence <= 9 bp)
  diverged        the rest (>= 3 edits against a cluster consensus that is itself >= 80 %)
RESUME   one JSON.gz per batch of entries under --work; a batch that exists and carries the same code + input key is reused.
usage: python -B -P -X utf8 code/n_series/n03_seqres.py --run <run root> --out-dir <folder> --inventory <n00_inventory> --n03 <n03 folder>
         --genomes Gar Mac --fasta Gar=<fa> Mac=<fa> [--work <dir>] [--results <results_seqres.tsv>] [--entries id,id]"""
import argparse, collections, gzip, hashlib, json, math, os, re, sys, time
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import edlib
from n_series.common import CHECK_COLUMNS, check_row, git_commit, input_manifest, md5, rc, read_tsv, scan_namespace, write_tsv
from n_series import contract as CT
from n_series.n03_characterise import edit_counts
from n_series.n06a_specificity import length_class, motif_string
from satutils.io import Fasta

VERSION = 'SEQRES_v1 (2026-12-18)'; SUB = 'n_series/n03_seqres'
PADN, FL, MIN_COPIES, MIN_ENTRIES, BATCH = 6, 15, 10, 5, 100
CMP = ('reference', 'consensus', 'host')
VCOL = 'variants_position_ref>alt (negative = motif side before the element, >length = after)'


# ------------------------------------------------------------------------------------------------ alignment
def ops_of(cigar): return [(int(n), op) for n, op in re.findall(r'(\d+)([=XID])', cigar or '')]


def nw_events(q, t):
    """copy q against t: (counts of edit_counts, events, '=' run lengths). event = (type, position in t 1-based, t base, q base, index in q)"""
    d = edit_counts(q, t); i = j = 0; ev = []; runs = []
    for n, op in ops_of(edlib.align(q, t, mode='NW', task='path')['cigar']):
        if op == '=': runs.append(n); i += n; j += n
        elif op == 'X':
            for _ in range(n): ev.append(('sub', j + 1, t[j], q[i], i)); i += 1; j += 1
        elif op == 'I':
            for _ in range(n): ev.append(('ins', j, '-', q[i], i)); i += 1
        else:
            for _ in range(n): ev.append(('del', j + 1, t[j], '-', i)); j += 1
    d['longest_identical'] = max(runs, default=0); return d, ev, runs


def tie_analysis(q, t, ev):
    """(number of optimal global alignments, [1 if the event is in every one of them]). Independent of edlib: forward and backward DP with path counts."""
    if not ev: return 1, []
    m, n = len(q), len(t); INF = 1 << 30
    def table(a, b):
        D = [list(range(n + 1))] + [[i] + [0] * n for i in range(1, m + 1)]; P = [[1] * (n + 1)] + [[1] + [0] * n for _ in range(m)]
        for i in range(1, m + 1):
            Di, Du, Pi, Pu, x = D[i], D[i - 1], P[i], P[i - 1], a[i - 1]
            for j in range(1, n + 1):
                s = Du[j - 1] + (x != b[j - 1]); u = Du[j] + 1; l = Di[j - 1] + 1; v = min(s, u, l); Di[j] = v
                Pi[j] = (Pu[j - 1] if s == v else 0) + (Pu[j] if u == v else 0) + (Pi[j - 1] if l == v else 0)
        return D, P
    _, F = table(q, t); total = F[m][n]
    if total == 1: return 1, [1] * len(ev)
    _, B = table(q[::-1], t[::-1]); fixed = []
    for ty, pos, _, _, i in ev:
        if ty == 'sub': a, b = F[i][pos - 1], B[m - i - 1][n - pos]
        elif ty == 'ins': a, b = F[i][pos], B[m - i - 1][n - pos]
        else: a, b = F[i][pos - 1], B[m - i][n - pos]
        fixed.append(int(a * b == total))
    return total, fixed


def kmer_counts(q, t, runs):
    """per k = 1..len(t): (eligible windows of t, positional matches, non-positional shared k-mers)"""
    out = []
    for k in range(1, len(t) + 1):
        pos = sum(r - k + 1 for r in runs if r >= k); non = 0
        if len(q) >= k:
            a = collections.Counter(q[i:i + k] for i in range(len(q) - k + 1)); b = collections.Counter(t[i:i + k] for i in range(len(t) - k + 1))
            non = sum(min(n, a[x]) for x, n in b.items() if x in a)
        out.append((len(t) - k + 1, pos, non))
    return out


def host_string(q, motif):
    """(pure host string of len(q) in the best phase, phase); ties: lowest phase"""
    b = min((edlib.align(q, motif_string(motif, k, len(q)), mode='NW')['editDistance'], k) for k in range(len(motif))); return motif_string(motif, b[1], len(q)), b[1]


# ------------------------------------------------------------------------------------------------ genome window
def window_events(left, ref, right, win):
    """left + ref + right placed in win (edlib HW, first location, as the scan) -> (events [(type, position, R base, copy base)], first and
    last + 1 window index covered). Position: 1..L element, -6..-1 upstream, L+1.. downstream; an insertion carries the column before it."""
    R = left + ref + right; a = edlib.align(R, win, mode='HW', task='path'); j0 = j = a['locations'][0][0]; i = 0; ev = []; nl, L = len(left), len(ref)
    lab = lambda c: c - nl if c < nl else c - nl + 1
    for n, op in ops_of(a['cigar']):
        if op == '=': i += n; j += n
        elif op == 'X':
            for _ in range(n): ev.append(('sub', lab(i), R[i], win[j], zone(i, nl, L))); i += 1; j += 1
        elif op == 'I':
            for _ in range(n): ev.append(('del', lab(i), R[i], '-', zone(i, nl, L))); i += 1
        else:
            for _ in range(n): ev.append(('ins', lab(i - 1), '-', win[j], ins_zone(i, nl, L))); j += 1
    return ev, j0, j


def zone(i, nl, L): return 'upstream' if i < nl else 'element' if i < nl + L else 'downstream'
def ins_zone(i, nl, L): return 'upstream' if i <= nl else 'element' if i < nl + L else 'downstream'      # i = columns of R before the extra base


def element_range(left, ref, right, win):
    """(edit distance, fewest, most element changes) over all optimal placements of left + ref + right in win (lexicographic DP, not edlib)"""
    R = left + ref + right; nl, L = len(left), len(ref); m = len(win); W = 1000; res = []
    for sign in (1, -1):
        prev = [0] * (m + 1)
        for i in range(1, len(R) + 1):
            c = W + (sign if nl <= i - 1 < nl + L else 0); ci = W + (sign if nl < i < nl + L else 0); x = R[i - 1]; cur = [prev[0] + c] + [0] * m
            for j in range(1, m + 1):
                v = prev[j - 1] if x == win[j - 1] else prev[j - 1] + c
                u = prev[j] + c; l = cur[j - 1] + ci
                if u < v: v = u
                if l < v: v = l
                cur[j] = v
            prev = cur
        res.append(min(prev))
    ed = round(res[0] / W); return ed, res[0] - ed * W, ed * W - res[1]


def scan_columns(motif, ref, win):
    """the alignment of the scan (fixed pads) read in full -> (variants string of the scan, divergence % on element columns, insertions inside the element)"""
    pad = (motif * 6)[:PADN]; ev, _, _ = window_events(pad, ref, pad, win); L = len(ref)
    var = [(p, a, b) for ty, p, a, b, _ in ev if ty != 'ins']; n = sum(1 for p, _, _ in var if 1 <= p <= L)
    return ';'.join(f'{p}{a}>{b}' for p, a, b in var), round(100 * n / L, 1), sum(1 for e in ev if e[0] == 'ins' and e[4] == 'element')


def q01_class(identical, scan_div, ev, r0, r1, j0, j1):
    """see the module text; r0, r1 = the reading inside the window, j0, j1 = the window bases covered by the alignment"""
    if identical: return 'identical_reading'
    if scan_div > 0: return 'divergent_element'
    z = {e[4] for e in ev}
    if 'element' in z: return 'element_change'
    if z: return 'junction_change_both' if len(z) == 2 else 'junction_change_' + z.pop()
    return 'beyond_junction' if r0 < j0 or r1 > j1 else 'cut_only'


# ------------------------------------------------------------------------------------------------ per entry
def pattern(L, n, cons, vcount, vev):
    """vcount: reading -> copies; vev: reading -> events against the consensus. -> dict of flags (rule in the module text)"""
    if n < MIN_COPIES: return dict(pattern='not_assessed', pattern_reason=f'< {MIN_COPIES} copies')
    share = [0] * (L + 1); tot = 0; changed = 0; single = 0
    for s, c in vcount.items():
        ev = vev[s]; changed += c if ev else 0; single += c if len(ev) == 1 else 0; tot += c * len(ev); ch = [min(L, max(1, e[1])) for e in ev]
        for p in ch: share[p] += c
    hit = [0] * (L + 1)                                         # copies (not changes) that differ at a position
    for s, c in vcount.items():
        for p in {min(L, max(1, e[1])) for e in vev[s]}: hit[p] += c
    rec = [(s, c) for s, c in vcount.items() if vev[s] and c >= 3 and c >= 0.1 * n]; fr = sum(c for _, c in rec) / changed if changed else 0
    best = (0, 0); run = 0
    for p in range(1, L + 1):
        run = run + 1 if hit[p] <= 0.05 * n else 0
        if run > best[0]: best = (run, p - run + 1)
    outside = [p for p in range(1, L + 1) if not best[1] <= p < best[1] + best[0] and hit[p] >= 0.2 * n]
    w = math.ceil(L / 3); wb = max(((sum(share[a:a + w]), -a) for a in range(1, L - w + 2)), default=(0, 0)); wf = wb[0] / tot if tot else 0
    f = dict(flag_recurrent=int(changed > 0 and fr >= 0.5), flag_core=int(best[0] >= max(5, L / 3) and bool(outside)), flag_clustered=int(L >= 6 and tot > 0 and wf >= 2 / 3), flag_isolated=int(changed > 0 and single >= 0.5 * changed))
    prim = 'no_change' if not changed else next((k for k in ('recurrent', 'core', 'clustered', 'isolated') if f['flag_' + k]), 'mixed')
    return dict(f, pattern=prim, pattern_reason='', changed_copies=changed, copies_one_change=single, recurrent_variants=len(rec), recurrent_share_of_changed=round(fr, 4), core_start=best[1] if best[0] else '', core_bp=best[0],
                positions_changed_20pct=sum(h >= 0.2 * n for h in hit[1:]), densest_window_start=-wb[1] if tot else '', densest_window_bp=w, densest_window_share=round(wf, 4), share_of_changes_in_terminal_2bp=round(sum(share[p] for p in {1, 2, L - 1, L} if 1 <= p <= L) / tot, 4) if tot else '')


class Curves:
    """stratum -> k -> [copies, entries, sum of entry means positional, non-positional, windows, positional, non-positional matches]"""
    def __init__(self): self.d = collections.defaultdict(dict)
    def add(self, stratum, rows):                               # rows = [(copies, kmer_counts)] of ONE entry in this stratum
        n = sum(c for c, _ in rows); K = max(len(x) for _, x in rows); D = self.d[stratum]
        for k in range(K):
            w = p = q = 0; mp = mq = 0.0; nn = 0
            for c, x in rows:
                if k < len(x): a, b, e = x[k]; w += c * a; p += c * b; q += c * e; mp += c * b / a; mq += c * e / a; nn += c
            if not nn: continue
            v = D.setdefault(k + 1, [0, 0, 0.0, 0.0, 0, 0, 0])
            for i, y in enumerate((nn, 1, mp / nn, mq / nn, w, p, q)): v[i] += y
    def dump(self): return [[list(s), k] + v for s, D in self.d.items() for k, v in D.items()]
    def load(self, rows):
        for s, k, *v in rows:
            t = self.d[tuple(s)].setdefault(k, [0, 0, 0.0, 0.0, 0, 0, 0])
            for i, y in enumerate(v): t[i] += y


def spacer_index(rows):
    """interruptions of one genome -> (motif, block, module) -> sorted [(start0, end)]"""
    ix = collections.defaultdict(list)
    for r in rows: ix[(r['motif'], r['block'], r['module_in_block'])].append((int(r['start0']), int(r['end'])))
    for v in ix.values(): v.sort()
    return ix


def spacer(fa, ix, nextof, c, motif):
    """(interior bp, edits to the pure host tract) of the tract after the copy in reading direction, or ('', '')"""
    if c['strand'] not in '+-': return '', ''
    g = nextof.get((motif, c['block'], int(c['start0']), int(c['end'])), {}).get(c['strand'])
    if not g: return '', ''
    a, b = g[0] + PADN, g[1] - PADN
    if b <= a: return 0, 0
    s = fa.get(c['chrom'], a, b); s = rc(s) if c['strand'] == '-' else s; n = len(s) + 10 + len(s) // 10
    return len(s), min(edlib.align(s, motif_string(motif, k, n), mode='SHW')['editDistance'] for k in range(len(motif)))


def do_entry(G, e, cps, fa, nextof, members, ns, LB, reconcile, out, cur):
    """everything for one entry; rows appended to out[table]; curves to cur"""
    ref = e['reference_sequence'].upper(); L = len(ref); n = len(cps); eid = e['entry_id']; motif = e['host_motif']; lc = length_class(L, LB); cnt = out['counts']
    vc = collections.Counter(c['sequence_reading'] for c in cps); vid = {c['sequence_reading']: c['variant_id'] for c in cps}
    top = max(vc.values()); modal = min((s for s in vc if vc[s] == top), key=lambda s: (-len(s), s)); cons = ns['consensus'](modal, [c['sequence_reading'] for c in cps])
    V = {}; consev = {}; P = {m: collections.defaultdict(collections.Counter) for m in CMP[:2]}
    for s, m in vc.items():
        h, ph = host_string(s, motif); V[s] = {}
        for name, t in zip(CMP, (ref, cons, h)):
            d, ev, runs = nw_events(s, t); no, fx = tie_analysis(s, t, ev); V[s][name] = (d, no, kmer_counts(s, t, runs))
            cnt['nw_balance_fail'] += d['identical'] + d['substitutions'] + d['insertions'] + d['deletions'] != d['alignment_columns'] or len(ev) != d['edit_distance']
            cnt['kmer_order_fail'] += any(p > q or q > w for w, p, q in V[s][name][2])
            for (ty, pos, a, b, i), f in zip(ev, fx):
                out['changes'].append([eid, vid[s], name, m, ty, pos, a, b, i + 1 if ty != 'del' else '', f])
                if name != 'host': P[name][pos][b if ty == 'sub' else ty] += m
                if ty == 'sub': out['submat'][f'{G}|{name}|{a}|{b}'] = out['submat'].get(f'{G}|{name}|{a}|{b}', 0) + m
            if name == 'consensus': consev[s] = ev
        V[s]['phase'] = ph
    for name, t in (('reference', ref), ('consensus', cons)):
        if name == 'consensus' and cons == ref: continue
        for p in range(0, len(t) + 1):
            x = P[name][p]; su = sum(x[b] for b in 'ACGTN')
            if p == 0 and not x: continue
            out['positions'].append([eid, name, p, t[p - 1] if p else '-', n, n - su - x['del'] if p else '', x['A'], x['C'], x['G'], x['T'], x['del'] if p else '', x['ins'], round((n - su - x['del']) / n, 4) if p else ''])
    # genome window
    best = min(V[s]['reference'][0]['edit_distance'] for s in vc); src = 'identical readings' if ref in vc else f'readings at {best} edits'
    ori = [c for c in cps if c['strand'] in '+-'] or cps; best = min(V[c['sequence_reading']]['reference'][0]['edit_distance'] for c in ori); win = {}
    for c in cps:
        a, b = int(c['start0']), int(c['end']); w = fa.get(c['chrom'], a - FL, b + FL); lo = min(FL, a); ro = len(w) - lo - (b - a)
        if c['strand'] == '-': w = rc(w); lo = ro
        win[c['copy_id']] = (w, lo, lo + b - a); cnt['reextraction_fail'] += w[lo:lo + b - a] != c['sequence_reading']
    pads = []
    for side in (0, 1):
        k = collections.Counter()
        for c in ori:
            if V[c['sequence_reading']]['reference'][0]['edit_distance'] != best: continue
            w, lo, hi = win[c['copy_id']]; f = w[max(0, lo - PADN):lo] if side == 0 else w[hi:hi + PADN]
            if len(f) == PADN: k[f] += 1
        m = max(k.values(), default=0); pads.append((min(x for x in k if k[x] == m), m, sum(k.values())) if k else ((motif * 6)[:PADN], 0, 0))
    left, right = pads[0][0], pads[1][0]; cache = {}; Z = collections.Counter(); Q = collections.Counter(); groups = collections.defaultdict(lambda: collections.Counter()); zpos = collections.Counter()
    causes = collections.Counter()
    for c in cps:
        s = c['sequence_reading']; w, r0, r1 = win[c['copy_id']]; d = {m: V[s][m][0] for m in CMP}; ident = s == ref
        if w not in cache: ev, j0, j1 = window_events(left, ref, right, w); cache[w] = (ev, j0, j1, element_range(left, ref, right, w) if ev else (0, 0, 0), scan_columns(motif, ref, w))
        ev, j0, j1, (ed, emin, emax), (svar, sdiv, sins) = cache[w]
        cnt['window_distance_fail'] += ed != len(ev); cnt['scan_reproduction_fail'] += svar != c['variants_vs_reference'] or abs(sdiv - float(c['divergence_pct_element_columns'])) > 1e-9
        tdiv = float(c['divergence_pct_element_columns']); cl = q01_class(ident, tdiv, ev, r0, r1, j0, j1); z = collections.Counter(x[4] for x in ev)
        cnt['window_range_fail'] += not emin <= z['element'] <= emax
        for x in ev: zpos[(x[1], x[0], x[2], x[3], x[4])] += 1
        sflank = any(not 1 <= int(re.match(r'-?\d+', v).group()) <= L for v in svar.split(';') if v); wflank = z['upstream'] + z['downstream'] > 0
        sb, se = spacer(fa, None, nextof, c, motif)
        Q['zero_div_scan'] += tdiv == 0; Q['identical'] += ident; Q['identical_and_zero_div'] += ident and tdiv == 0; Q[cl] += 1; Q['scan_flank_listed'] += sflank; Q['window_flank_changed'] += wflank
        Q['identical_scan_flank_listed'] += ident and sflank; Q['identical_window_any_change'] += ident and bool(ev); Q['identical_window_flank_changed'] += ident and wflank
        Q['zero_div_with_hidden_insertion'] += tdiv == 0 and sins > 0; Q['element_unchanged_window'] += z['element'] == 0; Q['element_unchanged_any_path'] += emin == 0; Q['element_unchanged_every_path'] += emax == 0
        for k in ('upstream', 'element', 'downstream'): Z[k] += z[k]; Z[k + '_copies'] += z[k] > 0
        if sb != '': Z['spacer_bp'] += sb; Z['spacer_edits'] += se; Z['spacers'] += 1; Z['spacers_changed'] += se > 0
        row = [c['copy_id'], G, eid, c['variant_id'], c['block'], c['strand'], len(s), L]
        for m in CMP: x = d[m]; row += [x['identical'], x['substitutions'], x['insertions'], x['deletions'], x['edit_distance'], x['alignment_columns'], x['longest_identical'], int(V[s][m][1] > 1)]
        cause = ''; idn = 100 * (1 - d['reference']['edit_distance'] / max(L, len(s)))
        if idn < ns['MATCH'] - 1e-9:
            mc = members.get((eid, c['member_cluster'])); role = mc['role'] if mc else 'MISSING'; cnt['member_cluster_missing'] += mc is None; mid = (100 * (1 - edlib.align(mc['member_consensus'], ref, mode='NW')['editDistance'] / max(L, len(mc['member_consensus'])))) if mc else 0
            lr = min(L, len(s)) / max(L, len(s)); short = d['reference']['edit_distance'] <= 2
            cause = ('nested_member' if 'nested' in role else 'merged_member') if mid < ns['MATCH'] - 1e-9 else 'length' if lr < 0.8 else 'short' if short else 'diverged'
            causes['below80'] += 1; causes[cause] += 1; causes['m_nested_role'] += 'nested' in role; causes['m_merge_role'] += 'consensus merge' in role; causes['m_length_ratio_lt_0.8'] += lr < 0.8; causes['m_shorter_than_reference'] += len(s) < L
            causes['m_two_edits_or_fewer'] += short; causes['m_is_modal_reading'] += s == modal; causes['m_core_replaced_by_longer_reference'] += 'largest member (core)' in role and 'reference' not in role
            causes['m_80_or_more_to_consensus'] += 100 * (1 - d['consensus']['edit_distance'] / max(len(cons), len(s))) >= ns['MATCH'] - 1e-9; causes['m_scan_divergence_20_or_less'] += tdiv <= 20; causes['m_scan_divergence_0'] += tdiv == 0
            causes['m_reading_inside_reference'] += len(s) < L and s in ref; causes['m_longer_sequence_9bp_or_less'] += max(L, len(s)) <= 9
        cnt['identity_table_fail'] += c['identity_to_reference_pct'] != '' and abs(round(idn, 2) - float(c['identity_to_reference_pct'])) > 0.0051
        if reconcile is not None: cnt['n03_copy_edits_fail'] += reconcile.get(c['copy_id']) != tuple(str(d['reference'][k]) for k in ('identical', 'substitutions', 'insertions', 'deletions', 'edit_distance', 'alignment_columns'))
        out['copies'].append(row + [tdiv, sins, z['upstream'], z['element'], z['downstream'], emin, emax, cl, sb, se, round(idn, 2), cause]); cnt['copies'] += 1
        for st in (('entry', eid, ''), ('entry_x_block', eid, c['block']), ('entry_x_SAT_array', eid, c['SAT_array_by_run'] or 'none'), ('entry_x_locus', eid, c['locus_id']), ('entry_x_chromosome', eid, c['chrom'])): groups[st][s] += 1
    for st, g in groups.items():
        if st[0] != 'entry' and sum(g.values()) >= MIN_COPIES: cur.add((st[0], G, st[1], st[2], 'reference'), [(m, V[s]['reference'][2]) for s, m in g.items()])
        if st[0] != 'entry' and sum(g.values()) >= MIN_COPIES:
            N = sum(g.values()); tot = {k: sum(m * V[s]['reference'][0][k] for s, m in g.items()) for k in ('identical', 'substitutions', 'insertions', 'deletions', 'edit_distance')}
            out['strata'].append([st[0], G, eid, st[2], N, L, len(g)] + list(tot.values()) + [round(tot['edit_distance'] / N, 4), g.get(ref, 0), max(g.values()), int(g.get(ref, 0) == max(g.values()))])
    for m in CMP:
        rows = [(k, V[s][m][2]) for s, k in vc.items()]
        cur.add(('entry', G, eid, '', m), rows)
        for st in (('length_class', G, lc), ('length_class', 'both', lc), ('haplotype', G, 'all'), ('haplotype', 'both', 'all')): cur.add(st + ('', m), rows)
    for st, g in groups.items():
        if st[0] == 'entry_x_chromosome': cur.add(('chromosome', G, st[2], '', 'reference'), [(m, V[s]['reference'][2]) for s, m in g.items()])
    cur.add(('host_motif', G, motif, '', 'reference'), [(k, V[s]['reference'][2]) for s, k in vc.items()])
    tot = {m: {k: sum(c * V[s][m][0][k] for s, c in vc.items()) for k in ('identical', 'substitutions', 'insertions', 'deletions', 'edit_distance')} for m in CMP}
    pt = pattern(len(cons), n, cons, vc, consev); E = dict(entry_id=eid, haplotype=G, host_motif=motif, entry_state=e['entry_state'], copies=n, length_class=lc, reference_bp=L, reference_sequence=ref, copies_equal_reference=vc.get(ref, 0),
             modal_reading=modal, modal_copies=top, modal_ties=sum(x == top for x in vc.values()), reference_is_modal=int(vc.get(ref, 0) == top), consensus=cons, consensus_equals_reference=int(cons == ref), consensus_equals_modal=int(cons == modal), copies_equal_consensus=vc.get(cons, 0),
             modal_edits_to_reference=V[modal]['reference'][0]['edit_distance'], left_flank=left, left_flank_share=round(pads[0][1] / pads[0][2], 4) if pads[0][2] else '', right_flank=right, right_flank_share=round(pads[1][1] / pads[1][2], 4) if pads[1][2] else '', flank_source=src, scan_pad=(motif * 6)[:PADN])
    for m in CMP:
        for k, v in tot[m].items(): E[f'{m}_{k}_sum'] = v
        E[f'{m}_edits_per_copy'] = round(tot[m]['edit_distance'] / n, 4); E[f'{m}_tie_copies'] = sum(c for s, c in vc.items() if V[s][m][1] > 1)
    E.update(pt); E.update({f'q01_{k}': v for k, v in Q.items()}); E.update({f'cause_{k}': v for k, v in causes.items()}); out['entries'].append(E)
    z = dict(Z); out['zones'].append([eid, G, n, L] + [z.get(k, 0) for k in ZK]); out['zonepos'] += [[eid, p, zo, ty, a, b, m] for (p, ty, a, b, zo), m in sorted(zpos.items())]


ZK = ['upstream', 'upstream_copies', 'element', 'element_copies', 'downstream', 'downstream_copies', 'spacers', 'spacers_changed', 'spacer_bp', 'spacer_edits']
Q01K = ['zero_div_scan', 'identical', 'identical_and_zero_div', 'identical_reading', 'element_change', 'junction_change_upstream', 'junction_change_downstream', 'junction_change_both', 'beyond_junction', 'cut_only', 'divergent_element', 'scan_flank_listed', 'window_flank_changed',
        'identical_scan_flank_listed', 'identical_window_any_change', 'identical_window_flank_changed', 'zero_div_with_hidden_insertion', 'element_unchanged_window', 'element_unchanged_any_path', 'element_unchanged_every_path']
CAUSES = ['nested_member', 'merged_member', 'length', 'short', 'diverged']
CAUSEM = ['m_nested_role', 'm_core_replaced_by_longer_reference', 'm_merge_role', 'm_length_ratio_lt_0.8', 'm_shorter_than_reference', 'm_reading_inside_reference', 'm_two_edits_or_fewer', 'm_longer_sequence_9bp_or_less', 'm_is_modal_reading', 'm_80_or_more_to_consensus', 'm_scan_divergence_20_or_less', 'm_scan_divergence_0']
COPYC = ['copy_id', 'haplotype', 'entry_id', 'variant_id', 'block', 'strand', 'copy_bp', 'reference_bp'] + [f'{m}_{k}' for m in CMP for k in ('identical', 'substitutions', 'insertions', 'deletions', 'edit_distance', 'alignment_columns', 'longest_identical', 'tie')] + \
        ['scan_divergence_pct', 'scan_hidden_insertions', 'window_upstream_changes', 'window_element_changes', 'window_downstream_changes', 'element_min', 'element_max', 'q01_class', 'spacer_bp', 'spacer_edits', 'identity_to_reference_pct', 'cause_below_80']
PATC = ['pattern', 'pattern_reason', 'flag_recurrent', 'flag_core', 'flag_clustered', 'flag_isolated', 'changed_copies', 'copies_one_change', 'recurrent_variants', 'recurrent_share_of_changed', 'core_start', 'core_bp', 'positions_changed_20pct', 'densest_window_start', 'densest_window_bp', 'densest_window_share', 'share_of_changes_in_terminal_2bp']
ENTC = ['entry_id', 'haplotype', 'host_motif', 'entry_state', 'copies', 'length_class', 'reference_bp', 'reference_sequence', 'copies_equal_reference', 'modal_reading', 'modal_copies', 'modal_ties', 'reference_is_modal', 'modal_edits_to_reference', 'consensus', 'consensus_equals_reference', 'consensus_equals_modal', 'copies_equal_consensus',
        'left_flank', 'left_flank_share', 'right_flank', 'right_flank_share', 'flank_source', 'scan_pad'] + [f'{m}_{k}' for m in CMP for k in ('identical_sum', 'substitutions_sum', 'insertions_sum', 'deletions_sum', 'edit_distance_sum', 'edits_per_copy', 'tie_copies')]
CURC = ['stratum_type', 'haplotype', 'stratum', 'sub_stratum', 'comparator', 'k', 'copies', 'entries', 'eligible_windows', 'positional_matches', 'nonpositional_matches', 'positional_share_entry_mean', 'nonpositional_share_entry_mean', 'positional_share_pooled', 'nonpositional_share_pooled']


def next_tracts(ix):
    """(motif, block, start0, end) -> {'+': tract to the next interruption at higher coordinates, '-': at lower}, within one module"""
    out = {}
    for (mo, bl, _), v in ix.items():
        for i, (a, b) in enumerate(v):
            d = {}
            if i + 1 < len(v): d['+'] = (b, v[i + 1][0])
            if i: d['-'] = (v[i - 1][1], a)
            out[(mo, bl, a, b)] = d
    return out


def emit(path, cols, rows, gz=False):
    """write, reopen, count (E: has lost writes) -> (rows written, rows read back)"""
    write_tsv(path, [r if isinstance(r, dict) else dict(zip(cols, r)) for r in rows] if rows and isinstance(rows[0], dict) else (dict(zip(cols, r)) for r in rows), cols, gz=gz)
    op = gzip.open if gz else open
    with op(path, 'rt', encoding='utf-8') as fh: return len(rows), sum(1 for _ in fh) - 1


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--run', required=True); ap.add_argument('--out', default=''); ap.add_argument('--out-dir', default=''); ap.add_argument('--inventory', default=''); ap.add_argument('--n03', default='')
    ap.add_argument('--genomes', nargs='+', required=True); ap.add_argument('--fasta', nargs='+', required=True); ap.add_argument('--work', default=''); ap.add_argument('--results', default=''); ap.add_argument('--entries', default='')
    a = ap.parse_args(argv); t0 = time.time(); log = lambda *x: print(f'[{time.time() - t0:7.1f}s]', *x, flush=True); u = lambda p: p.replace('\\', '/').rstrip('/')
    run = u(a.run); root = u(a.out or a.run); o = u(a.out_dir or f'{root}/{SUB}'); inv = u(a.inventory or f'{root}/n_series/n00_inventory'); n03 = u(a.n03 or f'{root}/n_series/n03'); work = u(a.work or f'{o}/_work'); results = u(a.results or f'{o}/results.tsv')
    os.makedirs(o, exist_ok=True); os.makedirs(work, exist_ok=True); fasta = dict(x.split('=', 1) for x in a.fasta); ns = scan_namespace(); LB = ns['LBINS']; cmpd = f'{run}/epath/compounds'
    ce = f'{n03}/N03_C_copy_edits.tsv.gz'; inputs = [f'{inv}/E_entries.tsv', f'{inv}/E_copies.tsv.gz', ce] + [f'{cmpd}/{G}_{t}.tsv' for G in a.genomes for t in ('element_members', 'interruptions')] + [fasta[G] + '.fai' for G in a.genomes]
    man, mh = input_manifest(inputs); key = hashlib.md5((mh + md5(os.path.abspath(__file__)) + a.entries).encode()).hexdigest()
    only = {x for x in a.entries.split(',') if x}; entries = [e for e in read_tsv(f'{inv}/E_entries.tsv') if e['haplotype'] in a.genomes and (not only or e['entry_id'] in only)]; want = {(e['haplotype'], e['entry_id']) for e in entries}
    use = ('copy_id', 'chrom', 'start0', 'end', 'strand', 'sequence_reading', 'entry_id', 'variant_id', 'identity_to_reference_pct', 'divergence_pct_element_columns', 'variants_vs_reference', 'member_cluster', 'block', 'locus_id', 'SAT_array_by_run'); by = collections.defaultdict(list); n_in = 0
    import csv
    with gzip.open(f'{inv}/E_copies.tsv.gz', 'rt', encoding='utf-8', newline='') as fh:
        for r in csv.DictReader((l for l in fh if not l.startswith('#')), delimiter='\t'):
            if (r['haplotype'], r['entry_id']) in want: by[(r['haplotype'], r['entry_id'])].append({k: sys.intern(r[k]) for k in use}); n_in += 1
    rec = None
    if os.path.exists(ce): rec = {r['copy_id']: tuple(r[k] for k in ('identical', 'substitutions', 'insertions', 'deletions', 'edit_distance', 'alignment_columns')) for r in read_tsv(ce)}
    log(len(entries), 'entries,', n_in, 'copies; n03 per-copy table', 'loaded' if rec else 'ABSENT')
    todo = []; parts = []
    for G in a.genomes:
        es = [e for e in entries if e['haplotype'] == G]
        for i in range(0, len(es), BATCH): todo.append((G, i // BATCH, es[i:i + BATCH]))
    gen = None
    for G, b, es in todo:
        part = f'{work}/part_{G}_{b:03d}.json.gz'; parts.append(part)
        if os.path.exists(part):
            try:
                with gzip.open(part, 'rt', encoding='utf-8') as fh:
                    if json.load(fh)['key'] == key: log('reuse', part); continue
            except Exception as x: log('unreadable part, recomputed:', part, x)
        if gen != G:
            fa = Fasta(fasta[G]); nextof = next_tracts(spacer_index(read_tsv(f'{cmpd}/{G}_interruptions.tsv'))); gen = G
            members = {(r['element'], r['member_cluster']): {k: r[k] for k in ('role', 'member_consensus')} for r in read_tsv(f'{cmpd}/{G}_element_members.tsv')}
        out = dict(key=key, counts=collections.Counter(), submat={}, changes=[], positions=[], copies=[], strata=[], entries=[], zones=[], zonepos=[]); cur = Curves()
        for e in es: do_entry(G, e, by[(G, e['entry_id'])], fa, nextof, members, ns, LB, rec, out, cur)
        out['curves'] = cur.dump(); tmp = part + '.tmp'
        with gzip.open(tmp, 'wt', encoding='utf-8', compresslevel=4) as fh: json.dump(out, fh)
        os.replace(tmp, part); log('done', part, sum(len(by[(G, e['entry_id'])]) for e in es), 'copies')
    del by, rec
    # ---------------------------------------------------------------- merge
    T = collections.defaultdict(list); cnt = collections.Counter(); sub = collections.Counter(); cur = Curves()
    for p in parts:
        with gzip.open(p, 'rt', encoding='utf-8') as fh: x = json.load(fh)
        for k in ('changes', 'positions', 'copies', 'strata', 'entries', 'zones', 'zonepos'): T[k] += x[k]
        cnt.update(x['counts']); sub.update(x['submat']); cur.load(x['curves'])
    E = T['entries']
    for e in E:
        for k in [f'q01_{x}' for x in Q01K] + ['cause_below80'] + [f'cause_{x}' for x in CAUSES + CAUSEM]: e[k] = e.get(k, 0)
    CR = []
    for (ty, G, s, ss, m), D in cur.d.items():
        for k, (c, ne, mp, mq, w, p, q) in sorted(D.items()):
            if ty in ('length_class', 'haplotype', 'chromosome', 'host_motif') and ne < MIN_ENTRIES: continue
            CR.append([ty, G, s, ss, m, k, c, ne, w, p, q, round(mp / ne, 5), round(mq / ne, 5), round(p / w, 5), round(q / w, 5)])
    files = []
    def put(name, cols, rows, gz=False): files.append((name,) + emit(f'{o}/{name}', cols, rows, gz)); log(name, files[-1][1])
    put('SR_copies.tsv.gz', COPYC, T['copies'], True); put('SR_entries.tsv', ENTC + PATC, E); put('SR_q01_split.tsv', ['entry_id', 'haplotype', 'copies', 'reference_bp'] + [f'q01_{k}' for k in Q01K], E)
    put('SR_cause_below80.tsv', ['entry_id', 'haplotype', 'copies', 'reference_bp', 'cause_below80'] + [f'cause_{k}' for k in CAUSES + CAUSEM], E)
    put('SR_changes.tsv.gz', ['entry_id', 'variant_id', 'comparator', 'copies_of_variant', 'type', 'position', 'base_comparator', 'base_copy', 'position_in_copy', 'position_fixed'], T['changes'], True)
    put('SR_positions.tsv.gz', ['entry_id', 'comparator', 'position', 'base', 'copies', 'identical', 'sub_A', 'sub_C', 'sub_G', 'sub_T', 'deleted', 'inserted_bases_after', 'identical_share'], T['positions'], True)
    put('SR_zones.tsv', ['entry_id', 'haplotype', 'copies', 'reference_bp'] + ZK, T['zones']); put('SR_window_changes.tsv.gz', ['entry_id', 'position', 'zone', 'type', 'base_expected', 'base_copy', 'copies'], T['zonepos'], True)
    main_types = ('length_class', 'haplotype', 'chromosome', 'host_motif'); put('SR_kmer_curves.tsv', CURC, [r for r in CR if r[0] in main_types]); put('SR_kmer_curves_within_entry.tsv.gz', CURC, [r for r in CR if r[0] not in main_types], True)
    put('SR_strata.tsv.gz', ['stratum_type', 'haplotype', 'entry_id', 'stratum', 'copies', 'reference_bp', 'exact_readings', 'identical', 'substitutions', 'insertions', 'deletions', 'edit_distance', 'edits_per_copy', 'copies_equal_reference', 'most_common_reading_copies', 'reference_is_most_common'], T['strata'], True)
    put('SR_substitution_matrix.tsv', ['haplotype', 'comparator', 'base_comparator', 'base_copy', 'copy_changes'], [k.split('|') + [v] for k, v in sorted(sub.items())])
    nC = n_in; S = lambda k, es=None: sum(x.get(k) or 0 for x in (es if es is not None else E)); ids = [r[0] for r in T['copies']]
    CK = [check_row('every_copy_once', 'all', nC, abs(len(ids) - nC) + len(ids) - len(set(ids)), 'one row per inventory copy, copy ids unique'), check_row('every_entry_once', 'all', len(entries), abs(len(E) - len(entries)) + len(E) - len({e['entry_id'] for e in E}), ''),
          check_row('columns_close', 'all', len(T['copies']) * 3, cnt['nw_balance_fail'] + sum(r[8 + 8 * i] + r[9 + 8 * i] + r[10 + 8 * i] + r[11 + 8 * i] != r[13 + 8 * i] or r[8 + 8 * i] + r[9 + 8 * i] + r[10 + 8 * i] != r[6] for r in T['copies'] for i in range(3)), 'identical + substitutions + insertions + deletions = alignment columns; identical + substitutions + insertions = copy length; changes listed = edit distance'),
          check_row('positional_not_above_nonpositional', 'all', len(T['copies']), cnt['kmer_order_fail'], 'for every reading, comparator and k: positional <= non-positional <= eligible windows'),
          check_row('reading_reextracted_from_genome', 'all', nC, cnt['reextraction_fail'], 'FASTA slice, strand-aware, equals the reading'), check_row('scan_variants_reproduced', 'all', nC, cnt['scan_reproduction_fail'], 'fixed-pad alignment gives the variant string and the divergence of the run table'),
          check_row('window_distance_two_ways', 'all', nC, cnt['window_distance_fail'], 'edlib edits of the genome window = distance of the independent DP'), check_row('element_changes_within_range', 'all', nC, cnt['window_range_fail'], 'element changes of the reported path lie between the fewest and the most over all optimal paths'),
          check_row('equal_to_N03_C_copy_edits', 'all', nC, cnt['n03_copy_edits_fail'], 'six counts per copy equal those of stage n03', info=not os.path.exists(ce)), check_row('identity_equal_to_inventory', 'all', nC, cnt['identity_table_fail'], 'identity to the reference, 2 decimals'),
          check_row('member_cluster_found', 'all', S('cause_below80'), cnt['member_cluster_missing'], 'every copy below 80 % has its member cluster'), check_row('causes_close', 'all', S('cause_below80'), abs(S('cause_below80') - sum(S(f'cause_{k}') for k in CAUSES)), 'the five causes sum to the copies below 80 %'),
          check_row('q01_classes_close', 'all', nC, abs(nC - sum(S(f'q01_{k}') for k in ('identical_reading', 'element_change', 'junction_change_upstream', 'junction_change_downstream', 'junction_change_both', 'beyond_junction', 'cut_only', 'divergent_element'))), 'the Q01 classes sum to the copies'),
          check_row('files_reopened_row_counts', 'all', len(files), sum(w != r for _, w, r in files), '; '.join(f'{n}: {w}' for n, w, _ in files))]
    emit(f'{o}/CHECKS.tsv', CHECK_COLUMNS, CK); emit(f'{o}/source_manifest.tsv', ['path', 'md5', 'bytes'], man)
    # ---------------------------------------------------------------- result contract
    base = dict(method_version=VERSION, commit=git_commit(), input_manifest_hash=mh, eligibility='ELIGIBLE', conditioning='haplotype, entry', tie_policy='edlib path; equal-cost paths counted, position_fixed per change', test_family='none (descriptive; no test)', status='COMPUTED', score='count')
    LIM = dict(SEQRES_COUNTS='one haplotype per species; the reference is a consensus of one member cluster; positions of tied alignments are conventional', SEQRES_WINDOW='the scan cuts a reading where a pure host tract starts, so zone counts are descriptions and not comparable substitution rates',
               SEQRES_KMER='curves at high k hold only the longer entries: read the eligible windows and entries at each k', SEQRES_PATTERN='descriptive rule, thresholds chosen before the results; terminal changes partly reflect where the reading is cut', SEQRES_REFERENCE='modal = the most common exact reading; ties count as modal')
    QID = dict(SEQRES_COUNTS='N03C', SEQRES_WINDOW='WL139-Q01', SEQRES_KMER='N03C', SEQRES_PATTERN='N03C', SEQRES_REFERENCE='WL139-Q01'); RR = []
    def res(aid, G, name, den_id, den, obs, path, eff=None, grain='copy'):
        if eff is None and den and isinstance(obs, (int, float)): eff = round(obs / den, 6)
        RR.append(CT.row(**dict(base, result_id=f'{aid}|{G}|{name}', analysis_id=aid, question_id=QID[aid], estimand_id=name, object_id=f'{G} entries' if G in a.genomes + ['all'] else G, grain=grain, eligibility_reason='every entry of the inventory' if G in a.genomes + ['all'] else 'named object', denominator_id=den_id, denominator_value=den, observed=obs, effect=eff, limitations=LIM[aid], evidence_path=f'{o}/{path}')))
    for G in list(a.genomes) + ['all']:
        es = [e for e in E if G in ('all', e['haplotype'])]; n = S('copies', es); ne = len(es); cl = [r for r in T['copies'] if G in ('all', r[1])]
        for i, m in enumerate(CMP):
            for k in ('identical', 'substitutions', 'insertions', 'deletions'): res('SEQRES_COUNTS', G, f'{m}: {k} (bases, all copies)', f'{G}:alignment columns against {m}', sum(r[13 + 8 * i] for r in cl), S(f'{m}_{k}_sum', es), 'SR_copies.tsv.gz', grain='base')
            res('SEQRES_COUNTS', G, f'{m}: copies with a tie that moves a change', f'{G}:copies', n, S(f'{m}_tie_copies', es), 'SR_entries.tsv')
            for x in range(4): res('SEQRES_COUNTS', G, f'{m}: copies with {x} changes', f'{G}:copies', n, sum(r[12 + 8 * i] == x for r in cl), 'SR_copies.tsv.gz')
        for k in Q01K: res('SEQRES_WINDOW', G, k, f'{G}:copies', n, S(f'q01_{k}', es), 'SR_q01_split.tsv')
        z = {k: sum(r[4 + i] for r in T['zones'] if G in ('all', r[1])) for i, k in enumerate(ZK)}; bp = sum(r[2] * r[3] for r in T['zones'] if G in ('all', r[1]))
        for k, den in (('upstream', 6 * n), ('element', bp), ('downstream', 6 * n)): res('SEQRES_WINDOW', G, f'changes in zone {k}', f'{G}:zone columns', den, z[k], 'SR_zones.tsv', grain='base')
        res('SEQRES_WINDOW', G, 'changes in zone spacer', f'{G}:spacer bp', z['spacer_bp'], z['spacer_edits'], 'SR_zones.tsv', grain='base')
        res('SEQRES_REFERENCE', G, 'entries whose reference is not the modal reading', f'{G}:entries', ne, sum(not e['reference_is_modal'] for e in es), 'SR_entries.tsv', grain='entry (per genome)')
        res('SEQRES_REFERENCE', G, 'entries whose reference is no copy at all', f'{G}:entries', ne, sum(not e['copies_equal_reference'] for e in es), 'SR_entries.tsv', grain='entry (per genome)')
        res('SEQRES_REFERENCE', G, 'entries whose rebuilt consensus differs from the reference', f'{G}:entries', ne, sum(not e['consensus_equals_reference'] for e in es), 'SR_entries.tsv', grain='entry (per genome)')
        b80 = S('cause_below80', es); res('SEQRES_REFERENCE', G, 'copies below 80 % identity to their reference', f'{G}:copies', n, b80, 'SR_cause_below80.tsv')
        for k in CAUSES + CAUSEM: res('SEQRES_REFERENCE', G, f'below 80 %: {k}', f'{G}:copies below 80 %', b80, S(f'cause_{k}', es), 'SR_cause_below80.tsv')
        pa = [e for e in es if e['pattern'] != 'not_assessed']; pc = collections.Counter(e['pattern'] for e in es)
        for k in ('no_change', 'recurrent', 'core', 'clustered', 'isolated', 'mixed'): res('SEQRES_PATTERN', G, f'primary pattern {k}', f'{G}:entries with >= {MIN_COPIES} copies', len(pa), pc[k], 'SR_entries.tsv', grain='entry (per genome)')
        for k in ('recurrent', 'core', 'clustered', 'isolated'): res('SEQRES_PATTERN', G, f'flag {k}', f'{G}:entries with >= {MIN_COPIES} copies', len(pa), sum(e.get(f'flag_{k}') or 0 for e in pa), 'SR_entries.tsv', grain='entry (per genome)')
    for r in CR:
        if r[0] == 'length_class':
            for i, nm in ((11, 'positional'), (12, 'nonpositional')): res('SEQRES_KMER', r[1] if r[1] != 'both' else 'all', f'{r[2]} bp, {r[4]}, k={r[5]}, {nm} share (entry mean)', f'{r[7]} entries; eligible windows', r[8], r[9] if i == 11 else r[10], 'SR_kmer_curves.tsv', eff=r[i], grain='entry mean of copy shares (effect); pooled windows (observed)')
    reg = [CT.row(**dict({k: v for k, v in base.items()}, analysis_id=k, question_id=QID[k], estimand_id=d, object_id='all entries', grain='copy / entry', eligibility_reason='every entry of the inventory', denominator_id='copies', denominator_value=nC, limitations=LIM[k], evidence_path=f'{o}/{f}'))
           for k, d, f in (('SEQRES_COUNTS', 'absolute base counts and changes of each copy against reference, consensus and host motif', 'SR_copies.tsv.gz'), ('SEQRES_WINDOW', 'changes per zone in the genome window; split of the two identical-to-reference definitions', 'SR_q01_split.tsv'), ('SEQRES_KMER', 'positional and non-positional exact k-mer curves', 'SR_kmer_curves.tsv'),
                           ('SEQRES_PATTERN', 'pattern of the changes per entry', 'SR_entries.tsv'), ('SEQRES_REFERENCE', 'is the reference the most common reading; cause of identity below 80 %', 'SR_entries.tsv'))]
    d1, d2 = len({r['result_id'] for r in RR}), len(RR); emit(f'{o}/analysis_registry.tsv', CT.FIELDS, reg); w, r = emit(results, CT.RFIELDS, RR); nf = sum(c['result'] == 'FAIL' for c in CK) + (d1 != d2) + (w != r)
    for c in CK: print(c['check'], c['n_tested'], c['n_fail'], c['result'])
    log(f'results {d2} rows, unique ids {d1 == d2}; FAIL {nf} -> {o}'); return 1 if nf else 0


if __name__ == '__main__':
    sys.exit(main())
