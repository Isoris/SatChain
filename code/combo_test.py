"""combo_test.py (2026-11-15): does combining identity with composition and an NTRprism-style spacing profile separate related
arrays from unrelated ones better than identity alone? Truth = synteny (synteny_test.py): positive pairs = a Gar array and a Mac
array at the same locus (loci with 1 or 2 Mac arrays, so the pair is not picked by identity); negative pairs = the same Gar array
and NEG random Mac arrays whose main unit length is within the 0.7 length band (length-matched, so a period-aware feature cannot
win on length alone). Positives contain some unrelated neighbours and negatives some dispersed relatives: the ceiling is the same
for every feature.
Features of a pair:
  ident      best circular identity between founder class consensuses (denovo_families.py rule; < 40 -> 40)
  comp_cons  smallest Hellinger distance of canonical circular 4-mer profiles between founder class consensuses
  comp_arr   Hellinger distance of canonical 5-mer profiles of the array sequences (central <= WIN bp)
  ntr        NTRprism-style spacing profile: for the TOPK most frequent 6-mers of the array window, the distances from each
             occurrence to the next occurrence of the same 6-mer, as a histogram on log-spaced bins of 5 % width (so a unit
             a few percent longer or shorter falls in the same or the next bin); feature = Pearson r of the two profiles
Evaluation per unit-length stratum: AUC of each feature, AUC of logistic regressions (5-fold CV) on feature sets, and the share of
positives kept at the threshold that lets through 5 % of the negatives (TPR at FPR 5 %).
Outputs: combo_pairs.tsv, combo_auc.tsv
usage: combo_test.py <synteny_pairs.tsv> <out dir>"""
import sys, os, csv, random, collections, math
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import famtest as ft
csv.field_size_limit(1 << 30)
R = (os.environ.get('SATCHAIN_ROOT') or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); SP, OUT = sys.argv[1:3]; os.makedirs(OUT, exist_ok=True)
FA = 'F:/data/fClaHyb_func_annotation_v1.0'; WIN = 20000; NEG = 3; TOPK = 30; rng = random.Random(5)
EDGES = np.array([2 * 1.05 ** i for i in range(int(math.log(3000 / 2) / math.log(1.05)) + 2)])
class Fasta:
    def __init__(self, path):
        self.fh = open(path, 'rb'); self.idx = {}
        for l in open(path + '.fai'):
            n, ln, off, lb, lby = l.split('\t')[:5]; self.idx[n] = (int(ln), int(off), int(lb), int(lby))
    def get(self, c, a, b):
        ln, off, lb, lby = self.idx[c]; a = max(0, a); b = min(ln, b)
        s0 = off + (a // lb) * lby + a % lb; s1 = off + (b // lb) * lby + b % lb
        self.fh.seek(s0); return self.fh.read(s1 - s0).replace(b'\n', b'').replace(b'\r', b'').decode().upper()
def arrays(G):
    A = {}
    for d in (f'{R}/out/fClaHyb_{G}_satellites', f'{R}/new03_{G}'):
        for r in csv.DictReader(open(d + '/03_array_consensus.tsv'), delimiter='\t'):
            s = r['consensus_sequence'].upper()
            if r['monomer_class'][0] == 'P' or len(s) < 8 or s.count('N') > 0.1 * len(s): continue
            a = A.setdefault(r['array_id'], dict(chrom=r['chrom'], start=int(r['start_0based']), end=int(r['end']), cls=[]))
            a['cls'].append((s, int(r['n_copies_in_class']) * len(s)))
    for a in A.values(): a['cls'].sort(key=lambda x: -x[1]); a['unit'] = len(a['cls'][0][0]); a['cls'] = a['cls'][:6]
    return A
FX = {G: Fasta(f'{FA}/fClaHyb_{G}/fClaHyb_{G}_genome/fClaHyb_{G}_LG.fa') for G in ('Gar', 'Mac')}; cache = {}
def feats(G, k, a):
    if (G, k) in cache: return cache[(G, k)]
    mid = (a['start'] + a['end']) // 2; h = min(WIN, a['end'] - a['start']) // 2; s = FX[G].get(a['chrom'], mid - h, mid + h)
    v = np.zeros(len(ft.KIDX[5]), np.float32); ix = ft.KIDX[5]; pos = collections.defaultdict(list)
    for i in range(len(s) - 5):
        m = s[i:i + 5]; j = ix.get(m)
        if j is None: j = ix.get(ft.rc(m))
        if j is not None: v[j] += 1
        pos[s[i:i + 6]].append(i)
    v = np.sqrt(v / v.sum()) if v.sum() else v
    d = []
    for m, p in sorted(pos.items(), key=lambda x: -len(x[1]))[:TOPK]:
        if 'N' not in m and len(p) > 1: d.append(np.diff(p))
    h_ = np.histogram(np.concatenate(d), bins=EDGES)[0].astype(np.float64) if d else np.zeros(len(EDGES) - 1)
    cp = [ft.profile(c, 4) for c, _ in a['cls']]
    cache[(G, k)] = (v, h_, cp); return cache[(G, k)]
def pair(ga, ma, gk, mk):
    b = 40.0
    for s, _ in ga['cls']:
        for t, _ in ma['cls']:
            v = ft.pair_id(s, t, b)
            if v > b: b = v
    gv, gh, gc = feats('Gar', gk, ga); mv, mh, mc = feats('Mac', mk, ma)
    cc = min(math.sqrt(max(0.0, 1 - float(x @ y))) for x in gc for y in mc)
    ca = math.sqrt(max(0.0, 1 - float(gv @ mv)))
    r = float(np.corrcoef(gh, mh)[0, 1]) if gh.std() > 0 and mh.std() > 0 else 0.0
    band = int(any(min(len(x), len(y)) >= 0.7 * max(len(x), len(y)) for x, _ in ga['cls'] for y, _ in ma['cls']))
    return b, cc, ca, r, band
GA = arrays('Gar'); MA = arrays('Mac'); mby = collections.defaultdict(list)
for k, a in MA.items(): mby[a['chrom']].append((a['start'], a['end'], k))
munit = sorted((a['unit'], k) for k, a in MA.items()); mu = [x[0] for x in munit]
import bisect
rows = []
for r in csv.DictReader(open(SP), delimiter='\t'):
    if r['n_mac_arrays'] not in ('1', '2') or r['gar_array'] not in GA: continue
    ga = GA[r['gar_array']]; lo, hi = int(r['mac_from']), int(r['mac_to']); syn = [m for s, e, m in mby[r['mac_chrom']] if e > lo and s < hi]
    for m in syn: rows.append((r['gar_array'], m, 1, ga['unit']) + pair(ga, MA[m], r['gar_array'], m))
    a_ = bisect.bisect_left(mu, 0.7 * ga['unit']); b_ = bisect.bisect_right(mu, ga['unit'] / 0.7); cand = [munit[i][1] for i in range(a_, b_) if munit[i][1] not in syn]
    for m in rng.sample(cand, min(NEG * len(syn), len(cand))): rows.append((r['gar_array'], m, 0, ga['unit']) + pair(ga, MA[m], r['gar_array'], m))
    if len(rows) % 1000 < 4: print(len(rows), flush=True)
with open(f'{OUT}/combo_pairs.tsv', 'w', newline='\n') as fh:
    fh.write('gar_array\tmac_array\tsyntenic\tgar_unit_bp\tident\tcomp_cons\tcomp_arr\tntr\tlength_compatible\n')
    for x in rows: fh.write('\t'.join(str(round(v, 4)) if isinstance(v, float) else str(v) for v in x) + '\n')
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import cross_val_predict, StratifiedKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import roc_auc_score
print('pairs', len(rows), 'syntenic', sum(x[2] for x in rows), 'syntenic and length-compatible', sum(x[2] for x in rows if x[8]))
# 2026-11-15: only pairs whose units CAN be compared (length ratio >= 0.7). Negatives are so by construction; an incompatible syntenic
# pair scores the floor on identity, which made identity look worse than chance in the first pass.
rows = [x for x in rows if x[8]]
X = np.array([x[4:8] for x in rows], float); y = np.array([x[2] for x in rows]); U = np.array([x[3] for x in rows]); F = ['ident', 'comp_cons', 'comp_arr', 'ntr']
SETS = [('ident',), ('comp_cons',), ('comp_arr',), ('ntr',), ('ident', 'comp_cons'), ('ident', 'comp_arr'), ('ident', 'ntr'), ('ident', 'comp_arr', 'ntr'), ('ident', 'comp_cons', 'comp_arr', 'ntr')]
def tpr5(s, yy):
    t = np.quantile(s[yy == 0], 0.95); return float((s[yy == 1] > t).mean())
with open(f'{OUT}/combo_auc.tsv', 'w', newline='\n') as fh:
    fh.write('length_stratum\tpositives\tnegatives\tfeatures\tAUC\tTPR_at_FPR5\n')
    for st in ['all', '<80', '>=80'] + [f'{a}-{b - 1}' for a, b in ft.STRATA]:
        sel = np.ones(len(y), bool) if st == 'all' else U < 80 if st == '<80' else U >= 80 if st == '>=80' else np.array([ft.stratum(u) == st for u in U])
        if y[sel].sum() < 25 or (1 - y[sel]).sum() < 25: continue
        for fs in SETS:
            Z = X[sel][:, [F.index(f) for f in fs]]; yy = y[sel]
            if len(fs) == 1: s = Z[:, 0] * (-1 if fs[0].startswith('comp') else 1)
            else: s = cross_val_predict(make_pipeline(StandardScaler(), LogisticRegression(max_iter=1000)), Z, yy, cv=StratifiedKFold(5, shuffle=True, random_state=0), method='predict_proba')[:, 1]
            fh.write(f'{st}\t{int(yy.sum())}\t{int((1 - yy).sum())}\t{"+".join(fs)}\t{roc_auc_score(yy, s):.3f}\t{tpr5(s, yy):.3f}\n')
print('done')
