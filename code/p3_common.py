"""p3_common.py (2026-11-17): shared helpers of the pattern-3 analysis ('one spacer backbone'): history of the composite unit
(satellite block + spacer) of the candidate centromere arrays, read from sequence. Read-only on every pipeline output.
Outputs go to patterns_2026-11-17/P3_spacer_backbone/. Genome access by offset through the .fai (no chromosome is loaded)."""
import os, csv, collections, random
import numpy as np, edlib
csv.field_size_limit(1 << 30)
R = (os.environ.get('SATCHAIN_ROOT') or os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = f'{R}/patterns_2026-11-17/P3_spacer_backbone'; os.makedirs(OUT, exist_ok=True)
ARCH = f'{R}/architecture_2026-11-17'; RUN = f'{R}/run'
LTR = 'F:/data/satellite_FISH/LTR_MacSat03_2026-10-22'
GEN = ('Mac', 'Gar')
def FA(G): return f'F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_{G}/fClaHyb_{G}_genome/fClaHyb_{G}_LG.fa'
def DEF(G): return f'{R}/denovo_final_2026-11-17/{G}'
COMP = str.maketrans('ACGTNacgtn', 'TGCANtgcan')
def rc(s): return s.translate(COMP)[::-1]
class Fasta:
    def __init__(self, p):
        self.fh = open(p, 'rb'); self.idx = {}
        for l in open(p + '.fai'):
            n, ln, off, lb, lby = l.split('\t')[:5]; self.idx[n] = (int(ln), int(off), int(lb), int(lby))
    def get(self, c, a, b):
        ln, off, lb, lby = self.idx[c]; a = max(0, a); b = min(ln, b)
        if b <= a: return ''
        s0 = off + (a // lb) * lby + a % lb; s1 = off + (b // lb) * lby + b % lb
        self.fh.seek(s0); return self.fh.read(s1 - s0).replace(b'\n', b'').replace(b'\r', b'').decode().upper()
def read_fa(p):
    d = {}; n = None
    for l in open(p):
        l = l.strip()
        if l.startswith('>'): n = l[1:].split()[0]; d[n] = []
        elif l and n is not None: d[n].append(l.upper())
    return {k: ''.join(v) for k, v in d.items()}
def write_fa(p, d):
    with open(p, 'w', newline='\n') as fh:
        for k, s in d.items():
            fh.write(f'>{k}\n'); [fh.write(s[i:i + 100] + '\n') for i in range(0, len(s), 100)]
def rd(p): return list(csv.DictReader(open(p, encoding='utf-8'), delimiter='\t'))
def wr(p, rows, cols=None):
    with open(p, 'w', newline='\n', encoding='utf-8') as fh:
        if not rows and not cols: return
        cols = cols or list(rows[0]); fh.write('\t'.join(cols) + '\n')
        for r in rows: fh.write('\t'.join(str(r.get(c, '')) for c in cols) + '\n')
def cigar_ops(cig):
    num = ''
    for ch in cig:
        if ch.isdigit(): num += ch
        else: yield int(num), ch; num = ''
def ident_nw(a, b):
    """global alignment identity = 1 - edit distance / alignment columns"""
    if not a or not b: return 0.0
    r = edlib.align(a, b, mode='NW', task='path'); cols = sum(n for n, _ in cigar_ops(r['cigar']))
    return 1 - r['editDistance'] / max(1, cols)
def hw(q, t):
    """q inside t (infix). returns (identity over the alignment columns, t_start, t_end_exclusive)"""
    if not q or not t: return 0.0, 0, 0
    r = edlib.align(q, t, mode='HW', task='path')
    if r['editDistance'] < 0: return 0.0, 0, 0
    cols = sum(n for n, _ in cigar_ops(r['cigar'])); a, b = r['locations'][0]
    return 1 - r['editDistance'] / max(1, cols), a, b + 1
def shuffle_seq(s, seed=1):
    x = list(s); random.Random(seed).shuffle(x); return ''.join(x)
# ---------- k-mer seeds and collinear blocks (no BLAST) ----------
def kmer_index(t, k):
    d = collections.defaultdict(list)
    for i in range(len(t) - k + 1):
        w = t[i:i + k]
        if 'N' not in w: d[w].append(i)
    return d
def seed_blocks(q, t, k=13, tidx=None, maxocc=30, band=40, maxgap=600, minseeds=6, minspan=120):
    """collinear seed chains of q on t (+ strand of t only; call with rc(q) for the other strand).
    returns list of (q0, q1, t0, t1, nseeds)"""
    tidx = tidx or kmer_index(t, k); seeds = []
    for i in range(len(q) - k + 1):
        h = tidx.get(q[i:i + k])
        if h and len(h) <= maxocc: seeds.extend((i, j) for j in h)
    seeds.sort(); act = []; done = []
    for qi, tj in seeds:
        dg = tj - qi; best = None
        for c in act:
            if qi - c[1] <= maxgap and abs(dg - c[4]) <= band and tj >= c[3] - k and qi >= c[1]:
                if best is None or abs(dg - c[4]) < abs(dg - best[4]): best = c
        if best is None: act.append([qi, qi, tj, tj, dg, 1])
        else: best[1] = qi; best[3] = max(best[3], tj); best[4] = dg; best[5] += 1
        if len(act) > 300:
            keep = []
            for c in act: (keep if qi - c[1] <= maxgap else done).append(c)
            act = keep
    done += act
    return [(c[0], c[1] + k, c[2], c[3] + k, c[5]) for c in done if c[5] >= minseeds and c[1] + k - c[0] >= minspan]
def kmer_set(s, k=11):
    return {s[i:i + k] for i in range(len(s) - k + 1) if 'N' not in s[i:i + k]}
def kmer_dist(a, b, k=11):
    """Mash-style distance from the Jaccard index of k-mers of both strands."""
    A = kmer_set(a, k) | kmer_set(rc(a), k); B = kmer_set(b, k) | kmer_set(rc(b), k)
    if not A or not B: return 1.0
    j = len(A & B) / len(A | B)
    return 1.0 if j == 0 else float(min(1.0, -np.log(2 * j / (1 + j)) / k))
# ---------- neighbour joining ----------
def nj(D, names):
    """returns newick string (unrooted) and the set of non-trivial splits (smaller side as frozenset of names)."""
    D = np.array(D, float); nodes = [(nm, frozenset([nm])) for nm in names]; splits = []
    while len(nodes) > 2:
        n = len(nodes); r = D.sum(1); Q = (n - 2) * D - r[:, None] - r[None, :]; np.fill_diagonal(Q, np.inf)
        i, j = np.unravel_index(np.argmin(Q), Q.shape)
        if i > j: i, j = j, i
        li = 0.5 * D[i, j] + (r[i] - r[j]) / (2 * (n - 2)); lj = D[i, j] - li; li = max(li, 0); lj = max(lj, 0)
        new = (f'({nodes[i][0]}:{li:.5f},{nodes[j][0]}:{lj:.5f})', nodes[i][1] | nodes[j][1]); splits.append(new[1])
        d = 0.5 * (D[i] + D[j] - D[i, j]); keep = [x for x in range(n) if x not in (i, j)]
        D2 = np.zeros((n - 1, n - 1)); D2[:-1, :-1] = D[np.ix_(keep, keep)]; D2[-1, :-1] = d[keep]; D2[:-1, -1] = d[keep]
        D = D2; nodes = [nodes[x] for x in keep] + [new]
    nwk = f'({nodes[0][0]}:{D[0, 1] / 2:.5f},{nodes[1][0]}:{D[0, 1] / 2:.5f});'
    alln = frozenset(names); S = set()
    for s in splits:
        if 1 < len(s) < len(alln) - 1: S.add(min(s, alln - s, key=lambda x: (len(x), sorted(x))))
    return nwk, S
def upgma_order(D):
    from scipy.cluster.hierarchy import linkage, leaves_list
    from scipy.spatial.distance import squareform
    D = np.array(D, float); D = (D + D.T) / 2; np.fill_diagonal(D, 0)
    return list(leaves_list(linkage(squareform(D, checks=False), 'average')))
# ---------- rulers: locus monomer in the common frame ----------
def load_reps(G): return read_fa(f'{DEF(G)}/family_representatives.fa')
def locus_class_consensus(G):
    """(array_id, family) -> sequence of the most abundant supported complex class of that family in the array"""
    D = DEF(G); sup = {r['array_id'] + '|' + r['monomer_class']: r['sequence'] for r in rd(f'{D}/support.tsv')}
    best = collections.Counter(); local = {}
    for r in rd(f'{D}/classes_families.tsv'):
        key = (r['array_id'], r['family'])
        if r['family'] != 'unsupported' and r['sequence_type'] == 'complex' and int(r['good_bp']) > best[key]:
            best[key] = int(r['good_bp']); local[key] = sup[r['array_id'] + '|' + r['monomer_class']].upper()
    return local
def rotate_to(master, seq):
    """rotate / orient seq (a monomer or a multiple of it) so that it starts where master starts.
    returns (rotated seq, identity of master at its best place, strand +1 / -1)."""
    best = None
    for o, t in ((1, seq), (-1, rc(seq))):
        idn, a, b = hw(master, t + t + t if len(t) < 2 * len(master) else t + t)
        if best is None or idn > best[0]: best = (idn, t, a % len(t), o)
    idn, t, a, o = best
    return t[a:] + t[:a], idn, o
def frame_map(master, ruler):
    """ruler starts at master position 1 (rotate_to); it may be k x master. returns (list of master positions, 1-based, one per ruler
    base; a ruler base without partner takes the position of the previous master base), identity."""
    k = max(1, int(round(len(ruler) / len(master)))); M = master * k
    r = edlib.align(ruler, M, mode='NW', task='path'); qi = 0; ti = 0; m = [0] * len(ruler)
    for n, op in cigar_ops(r['cigar']):
        for _ in range(n):
            if op in '=X': m[qi] = ti % len(master) + 1; qi += 1; ti += 1
            elif op == 'I': m[qi] = (ti - 1) % len(master) + 1; qi += 1
            else: ti += 1
    return m, 1 - r['editDistance'] / max(len(ruler), len(M))
SUPER = {'Mac': ('MacSat03', 'MacSat162', 'MacSat10002'), 'Gar': ('GarSat03',)}
def target_loci():
    out = []
    for r in rd(f'{ARCH}/loci.tsv'):
        if r['dominant_family'] in SUPER[r['genome']] and r['arch_class'] in ('P', 'I') and int(r['n_units'] or 0) >= 3: out.append(r)
    return out
def plt_setup():
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    plt.rcParams.update({'font.family': 'Arial', 'font.size': 7, 'pdf.fonttype': 42, 'ps.fonttype': 42, 'axes.spines.top': False, 'axes.spines.right': False})
    return plt
