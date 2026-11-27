"""h4_analyse.py (2026-11-21; H4 lane 'E-family x repeat-substrate association', tests + controls + figures).
Reads h4_measure.py outputs (RESULTS/{G}_flanks.tsv.gz, {G}_pool.tsv.gz, {G}_genome_motifs.tsv) plus the E survey, compounds_v3
and the tandem detector. Architecture / association only; no evolutionary mechanism is tested or claimed.
Units. A LOCUS = occurrences of one element family <= 10 kb apart (E-survey definition); independent loci are > 10 kb apart.
  Substrate of an occurrence = class of its two flanks (E excluded): the motif of the longer adjacent primitive tract; else the
  minisatellite unit family; else complex; else none. Substrate of a locus = majority over its occurrences. Main tests use loci.
Minisatellite units (direct scan + detector) are clustered by homology into unit families UF<n> (rotation- and strand-aware edlib,
  edit <= 25 % of the unit, length ratio >= 0.8, 6-mer prefilter; greedy, most frequent first).
Step 2 tests (per genome; families with >= 10 loci; substrate columns = motifs with >= 20 loci in the genome, other motif,
  minisatellite, complex, none):
  (a) GENOME ABUNDANCE: among motif-bearing loci, share of motif X vs share of X in genome perfect-tract bp (h4_measure scan);
      binomial test. The detector micro bp share is reported beside it.
  (b) NEG- SHUFFLED LABELS: family labels permuted among loci (loci and their substrates fixed), 1000 permutations: global chi2 P,
      per-cell permutation P of the standardized (adjusted) residual. Per-cell odds ratio family vs all other families (Fisher).
  (c) NEG- RANDOM MATCHED POSITIONS: pool positions of the same chromosome and the same simple-sequence density class
      (h4_measure); expected count = sum over the family's loci of p(substrate | chromosome, density class); z and Poisson P.
  BH q within each genome and test. Own-motif flag: substrate = the element's own internal motif (perfect runs >= 8 bp inside E).
  POS-: synthetic insertions of 8 elements into (AC)n, (AG)n, (AAT)n, a 30-bp minisatellite, a primitive multiple (12-bp (AC)n
  unit), a mixed (AC)n | (AG)n junction and random sequence (3 % substitutions, edge jitter +-3 bp), 40 replicates; and a POS-
  association test (a planted family on pool positions with (AG)n flanks must come out enriched in (AG)n against NEG- (c)).
Step 3: families with >= 2 substrates (motif or minisatellite unit family) at >= 3 independent loci each. Variant test: pairwise
  edit distance of matched E sequences within vs between substrate groups (one occurrence per locus, <= 150 loci per group),
  permutation of substrate labels (500). Architecture: compounds_v3 words of the family's loci split by substrate.
Step 4: architectures. (i) E-survey chains (genome-wide, low-information families excluded, overlapping hits resolved, gap <= 300 bp)
  -> ordered 2- and 3-token words (family + relative strand, orientation-canonical); word loci > 10 kb apart. (ii) compounds_v3
  block words translated into E-survey families by overlap. Tests: recurrent words (>= 3 loci): substrate purity vs expectation from
  the component families' own substrate shares; words on >= 2 substrates; NEG- = tokens shuffled among chain positions (200x) or
  block motif labels permuted (v3).
Step 5: occurrences outside compounds_v3 regions / outside v4.9 runs; motif classes never testable.
Step 6: Gar vs Mac per shared element (>= 10 loci in each genome): chi2 on substrate counts, BH q; within-genome results first.
Outputs RESULTS/: H4_*.tsv, fig1_residuals.png, fig2_background_controls.png, fig3_multi_substrate_architecture.png
usage: python -E -P h4_analyse.py   (no arguments)"""
import sys, os, gzip, json, collections, itertools, math, time
import numpy as np
import pandas as pd
from scipy import stats
import edlib
sys.path.insert(0, 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15/code')
sys.path.insert(0, 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18/code')
from satutils import io, plot, seq as sq
import h4_measure as HM
V9 = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18'; EX = f'{V9}/extras'; ES = f'{EX}/e_survey_2026-11-20'
R = f'{EX}/hypotheses_2026-11-21/H4_E_substrate/RESULTS'
SP = {'Gar': 'C. gariepinus', 'Mac': 'C. macrocephalus'}; GEN = ['Gar', 'Mac']
rng = np.random.default_rng(20261121); NPERM = 1000
MINLOC = 10; MINSUB = 20; NNEG4 = 50


def bh(p):
    p = np.asarray(p, float); q = np.full(len(p), np.nan); ok = np.isfinite(p)
    if ok.sum():
        x = p[ok]; o = np.argsort(x); r = x[o] * len(x) / (np.arange(len(x)) + 1); r = np.minimum.accumulate(r[::-1])[::-1]
        qq = np.empty(len(x)); qq[o] = np.minimum(r, 1); q[ok] = qq
    return q


def mname(m):
    return f'({m})n'


# ---------------- minisatellite unit families
def rot_canon(u):
    rc = sq.rc(u); return min([u[i:] + u[:i] for i in range(len(u))] + [rc[i:] + rc[:i] for i in range(len(rc))])


def cluster_units(units):
    """units: Counter of unit -> count. returns dict unit -> UF id"""
    cnt = collections.Counter()
    for u, c in units.items():
        if u and 'N' not in u: cnt[rot_canon(u)] += c
    reps = []; repseq = []; idx = collections.defaultdict(set); assign = {}
    for u, c in cnt.most_common():
        L = len(u); cand = collections.Counter()
        for s_ in (u, sq.rc(u)):
            for i in range(len(s_) - 5):
                for r in idx.get(s_[i:i + 6], ()): cand[r] += 1
        hit = None
        for r, _ in cand.most_common(8):
            rs = repseq[r]
            if not (0.8 <= len(rs) / L <= 1.25): continue
            d2 = rs + rs; best = min(edlib.align(u, d2, mode='HW')['editDistance'], edlib.align(sq.rc(u), d2, mode='HW')['editDistance'])
            if best <= 0.25 * max(L, len(rs)): hit = r; break
        if hit is None:
            hit = len(repseq); repseq.append(u); d2 = u + u
            for i in range(len(d2) - 5): idx[d2[i:i + 6]].add(hit)
        assign[u] = hit
    # name families by total count
    tot = collections.Counter()
    for u, c in cnt.items(): tot[assign[u]] += c
    name = {r: f'UF{i + 1}' for i, (r, _) in enumerate(tot.most_common())}
    out = {u0: name[assign[rot_canon(u0)]] for u0 in units if u0 and 'N' not in u0}
    return out, {name[r]: repseq[r] for r in name}


def unit_of_side(df, tag):
    u = df[f'{tag}_mini_unit'].fillna('').astype(str)
    det = df[f'{tag}_det_unit'].fillna('').astype(str)
    return np.where((df[f'{tag}_class'] == 'mini') & (u != '') & (u != 'nan'), u, np.where(df[f'{tag}_class'] == 'mini', det, ''))


def substrate(df, uf):
    """occurrence substrate from the two side classes"""
    out = np.array(['none'] * len(df), object); junction = np.zeros(len(df), bool); two_sided = np.zeros(len(df), bool)
    uc, dc = df.up_class.astype(str).values, df.down_class.astype(str).values
    um, dm = uc.astype('U40'), dc.astype('U40')
    ul, dl = df.up_micro_len.values, df.down_micro_len.values
    umot = np.char.startswith(um, 'motif'); dmot = np.char.startswith(dm, 'motif')
    both = umot & dmot; pick_up = both & (ul >= dl)
    out[both & pick_up] = uc[both & pick_up]; out[both & ~pick_up] = dc[both & ~pick_up]
    out[umot & ~dmot] = uc[umot & ~dmot]; out[dmot & ~umot] = dc[dmot & ~umot]
    junction = both & (uc != dc); two_sided = both & (uc == dc)
    rest = ~(umot | dmot)
    uu = np.array([uf.get(x, '') for x in df._uunit.values], object); du = np.array([uf.get(x, '') for x in df._dunit.values], object)
    umini = (uc == 'mini') & (uu != ''); dmini = (dc == 'mini') & (du != '')
    ml_u = df.up_mini_len.values; ml_d = df.down_mini_len.values
    sel = rest & umini & (~dmini | (ml_u >= ml_d)); out[sel] = np.char.add('mini:', uu[sel].astype('U12')).astype(object)
    sel2 = rest & dmini & ~sel; out[sel2] = np.char.add('mini:', du[sel2].astype('U12')).astype(object)
    rest2 = rest & ~(sel | sel2)
    cx = rest2 & ((uc == 'complex') | (dc == 'complex')); out[cx] = 'complex'
    out = np.array([o.replace('motif:', '') for o in out], object)
    return out, junction, two_sided


def own_motif(seqs):
    out = {}
    for e, s in seqs.items():
        a = HM.LUT[np.frombuffer(s.encode(), np.uint8)]; best = ('none', 0)
        for p in range(1, 7):
            M = (a[:-p] == a[p:]); d = np.diff(np.concatenate(([0], M.view(np.int8), [0]))); st = np.flatnonzero(d == 1); en = np.flatnonzero(d == -1)
            for x, y in zip(st, en):
                L = y - x + p
                if L >= 8 and L > best[1]:
                    u = s[x:x + p]
                    if len(HM.primitive(u)) == p: best = (mname(HM.canon(u)), L)
        out[e] = best[0]
    return out


def load(G, ans):
    f = pd.read_csv(f'{R}/{G}_flanks.tsv.gz', sep='\t', low_memory=False)
    pool = pd.read_csv(f'{R}/{G}_pool.tsv.gz', sep='\t', low_memory=False)
    for d in (f, pool):
        for tag in ('up', 'down'):
            # periods 7-9 bp are microsatellites in the detector definition (1-9 bp): name them as a motif, not a minisatellite
            m79 = (d[f'{tag}_class'] == 'mini') & d[f'{tag}_mini_period'].between(7, 9)
            d.loc[m79, f'{tag}_class'] = ['motif:(%s)n' % HM.canon(u) for u in d.loc[m79, f'{tag}_mini_unit'].astype(str)]
            d.loc[m79, f'{tag}_micro_len'] = d.loc[m79, f'{tag}_mini_len']
        d['_uunit'] = unit_of_side(d, 'up'); d['_dunit'] = unit_of_side(d, 'down')
    return f, pool


def loci(f):
    f = f.sort_values(['element', 'chrom', 'start0']).copy()
    new = (f.element != f.element.shift()) | (f.chrom != f.chrom.shift()) | (f.start0 - f.end.shift() > 10000)
    f['locus'] = np.cumsum(new.values); return f


def locus_table(f):
    g = f.groupby('locus')
    cnt = f.groupby(['locus', 'substrate']).size().reset_index(name='n').sort_values(['locus', 'n'], ascending=[True, False]).drop_duplicates('locus').set_index('locus')
    first = g.first(); v3 = (f.in_v3_region_motif.fillna('').astype(str) != '').groupby(f.locus).any(); v49 = f.v49_run_family.notna().groupby(f.locus).any()
    L = pd.DataFrame({'element': first.element, 'chrom': first.chrom, 'start0': g.start0.min(), 'end': g.end.max(), 'n_occ': g.size(),
                      'substrate': cnt.substrate, 'density_class': first.density_class, 'in_v3': v3, 'in_v49': v49,
                      'junction_share': g.junction.mean(), 'seq': first.matched_sequence_element_orientation, 'n_substrates_in_locus': g.substrate.nunique()})
    return L.reset_index()


def collapse(sub, keep):
    s = np.array(sub, object)
    out = np.where(np.isin(s, keep), s, np.where(np.char.startswith(s.astype('U40'), 'mini:'), 'minisatellite',
                   np.where(np.isin(s, ['complex', 'none']), s, 'other motif')))
    return out


def adj_resid(T):
    n = T.sum(); r = T.sum(1, keepdims=True); c = T.sum(0, keepdims=True); E = r * c / n
    V = E * (1 - r / n) * (1 - c / n); return (T - E) / np.sqrt(np.where(V > 0, V, np.nan)), E


def contingency(L, cols, fams):
    T = np.zeros((len(fams), len(cols)), int); fi = {f: i for i, f in enumerate(fams)}; ci = {c: j for j, c in enumerate(cols)}
    for f_, s_ in zip(L.element, L.sub2):
        if f_ in fi: T[fi[f_], ci[s_]] += 1
    return T


# ---------------- POS- synthetic
def pos_synthetic(elements):
    r0 = np.random.default_rng(7)
    def rnd(n): return ''.join('ACGT'[i] for i in r0.integers(0, 4, n))
    def mut(s, rate=0.03):
        a = list(s)
        for i in range(len(a)):
            if r0.random() < rate: a[i] = 'ACGT'[r0.integers(0, 4)]
        return ''.join(a)
    unit30 = rnd(30)
    bgs = {'(AC)n': lambda n: ('AC' * n)[:n], '(AG)n': lambda n: ('AG' * n)[:n], '(AAT)n': lambda n: ('AAT' * n)[:n],
           'minisatellite 30 bp': lambda n: (unit30 * (n // 30 + 2))[:n], 'primitive multiple (ACACACACACACACACACAT)n': lambda n: ('ACACACACACACACACACAT' * (n // 20 + 2))[:n],
           'random': lambda n: rnd(n)}
    rows = []
    for bgname, fn in list(bgs.items()) + [('junction (AC)n | (AG)n', None)]:
        for e, es in elements.items():
            for rep in range(40):
                if fn is None: left = mut(('AC' * 150)[:260]); right = mut(('AG' * 150)[:260])
                else: left = mut(fn(260)); right = mut(fn(260))
                seq = left + es + right; j1, j2 = r0.integers(-3, 4, 2)
                st = 260 + j1; en = 260 + len(es) + j2
                s = HM.LUT[np.frombuffer(seq.encode(), np.uint8)]
                rows.append((bgname, e, rep, s, st, en))
    S_L = np.stack([HM.side_matrix(r[3], np.array([r[4]]), True)[0] for r in rows]); S_R = np.stack([HM.side_matrix(r[3], np.array([r[5]]), False)[0] for r in rows])
    rl = HM.classify_sides(S_L); rr = HM.classify_sides(S_R)
    out = []
    emp = np.array([''] * len(rows), object); z = np.zeros(len(rows), int)
    for i, r in enumerate(rows):
        cl = HM.side_class(rl, emp, z, i); cr = HM.side_class(rr, emp, z, i)
        out.append({'background': r[0], 'element': r[1], 'rep': r[2], 'left_class': cl.replace('motif:', ''), 'right_class': cr.replace('motif:', ''),
                    'left_mini_period': rl['mini_period'][i], 'right_mini_period': rr['mini_period'][i]})
    d = pd.DataFrame(out)
    def expect(bg):
        return {'(AC)n': ('(AC)n', '(AC)n'), '(AG)n': ('(AG)n', '(AG)n'), '(AAT)n': ('(AAT)n', '(AAT)n'), 'minisatellite 30 bp': ('mini', 'mini'),
                'primitive multiple (ACACACACACACACACACAT)n': None, 'random': ('none', 'none'), 'junction (AC)n | (AG)n': ('(AC)n', '(AG)n')}[bg]
    rec = []
    for i, r in d.iterrows():
        ex = expect(r.background)
        if ex is None: ok = (r.left_class != 'mini') and (r.right_class != 'mini')  # must NOT be called a minisatellite
        else: ok = (r.left_class == ex[0]) and (r.right_class == ex[1])
        rec.append(ok)
    d['recovered'] = rec
    return d


# ---------------- step 4 helpers
def chains(occ, lowinfo, gap=300):
    o = occ[~occ.element.isin(lowinfo)].copy()
    o['len'] = o.end - o.start0; o = o.sort_values(['chrom', 'start0', 'end'])
    # resolve overlaps: clusters of overlapping hits -> best (longest, fewest edits)
    new = (o.chrom != o.chrom.shift()) | (o.start0 >= o.groupby('chrom').end.cummax().shift())
    o['ov'] = np.cumsum(new.values)
    o = o.sort_values(['ov', 'len', 'edits'], ascending=[True, False, True]).drop_duplicates('ov').sort_values(['chrom', 'start0'])
    newc = (o.chrom != o.chrom.shift()) | (o.start0 - o.end.shift() > gap)
    o['chain'] = np.cumsum(newc.values); return o


def words_of(tokens, strands, k):
    t = [];
    for a, b in zip(tokens, strands):
        tok = (a, b)
        if not t or t[-1] != tok: t.append(tok)
    out = []
    for i in range(len(t) - k + 1):
        w = t[i:i + k]
        if len(set(x[0] for x in w)) < 2: continue
        # orientation: relative strand to the first token; reverse reading flips
        fwd = tuple((x[0], '+' if x[1] == w[0][1] else '-') for x in w)
        rv = [(x[0], '-' if x[1] == '+' else '+') for x in w[::-1]]; rev = tuple((x[0], '+' if x[1] == rv[0][1] else '-') for x in rv)
        out.append(min(fwd, rev))
    return out


def word_loci(inst):
    """inst: list of (chrom, pos, substrate) -> independent loci (> 10 kb apart) with majority substrate"""
    inst = sorted(inst); locs = []
    for c, p, s in inst:
        if locs and locs[-1][0] == c and p - locs[-1][1] <= 10000: locs[-1][2].append(s); locs[-1][1] = p
        else: locs.append([c, p, [s]])
    return [(l[0], collections.Counter(l[2]).most_common(1)[0][0]) for l in locs]


def word_stats(ch, k=3):
    W = collections.defaultdict(list)
    for cid, g in ch.groupby('chain', sort=False):
        if len(g) < k: continue
        for w in set(words_of(g.element.values, g.strand.values, k)):
            W[w].append((g.chrom.iat[0], int(g.start0.iat[0]), g.chain_sub.iat[0]))
    res = {}
    for w, inst in W.items():
        loc = word_loci(inst)
        if len(loc) >= 2: res[w] = loc
    return res


def summarize_words(res, minloc=3):
    rec = [(w, l) for w, l in res.items() if len(l) >= minloc]
    pur = [collections.Counter(s for _, s in l).most_common(1)[0][1] / len(l) for _, l in rec]
    multi = sum(1 for w, l in res.items() if sum(1 for s, c in collections.Counter(s for _, s in l).items() if c >= 2 and s not in ('none', 'complex')) >= 2)
    chroms = [len(set(c for c, _ in l)) for _, l in rec]
    return len(rec), (float(np.mean(pur)) if pur else np.nan), multi, (float(np.mean(chroms)) if chroms else np.nan)


# ---------------- main
def main():
    t0 = time.time()
    ans = pd.read_csv(f'{ES}/element_answers.tsv', sep='\t')
    lowinfo = set(ans.loc[ans.low_information == True, 'element'])
    eseq = dict(zip(ans.element, ans.sequence)); own = own_motif(eseq)
    data = {}; allunits = collections.Counter()
    for G in GEN:
        f, pool = load(G, ans); data[G] = [f, pool]
        for d in (f, pool):
            for u in list(d._uunit) + list(d._dunit):
                if u and u != 'nan': allunits[u] += 1
    print('mini units', len(allunits), f'{time.time() - t0:.0f}s', flush=True)
    uf, ufrep = cluster_units(allunits)
    print('unit families', len(ufrep), f'{time.time() - t0:.0f}s', flush=True)
    pd.DataFrame([(k, len(v), v) for k, v in ufrep.items()], columns=['unit_family', 'rep_len', 'representative_unit']).to_csv(f'{R}/H4_mini_unit_families.tsv', sep='\t', index=False)
    gm = {G: pd.read_csv(f'{R}/{G}_genome_motifs.tsv', sep='\t') for G in GEN}
    det_micro = {}
    for G in GEN:
        d = pd.read_csv(f'{EX}/underdetected_2026-11-20/detector_scan_{G}.tsv.gz', sep='\t', usecols=['length', 'primitive_bp', 'unit_class', 'unit'])
        dm = d[(d.primitive_bp <= 6)].copy(); dm['m'] = [mname(HM.canon(str(u)[:p])) if isinstance(u, str) and len(u) >= p else '' for u, p in zip(dm.unit, dm.primitive_bp)]
        det_micro[G] = dm.groupby('m').length.sum()
        dmini = d[(d.primitive_bp >= 10) & (d.primitive_bp <= 99)]
        det_micro[G + '_mini_bp'] = int(dmini.length.sum())
    LOC = {}; COLS = {}; LEXP = {}; summary = []; cells_all = []; tables = {}
    for G in GEN:
        f, pool = data[G]
        f['substrate'], f['junction'], f['two_sided'] = substrate(f, uf)
        pool['substrate'], pool['junction'], pool['two_sided'] = substrate(pool, uf)
        f = loci(f); data[G][0] = f
        L = locus_table(f); L['own_motif'] = L.element.map(own); L['low_info'] = L.element.isin(lowinfo); LOC[G] = L
        sc = L.substrate.value_counts()
        keep = [s for s in sc.index if s.startswith('(') and sc[s] >= MINSUB]
        L['sub2'] = collapse(L.substrate.values, keep); pool['sub2'] = collapse(pool.substrate.values, keep)
        cols = keep + ['other motif', 'minisatellite', 'complex', 'none']; COLS[G] = cols
        for SET in ('main', 'low_info'):
          fams = sorted([e for e, n in L.element.value_counts().items() if n >= MINLOC and ((e in lowinfo) == (SET == 'low_info'))])
          T = contingency(L, cols, fams); res, E = adj_resid(T.astype(float))
          # (b) NEG- shuffled labels
          Lf = L[L.element.isin(fams)]; lab = Lf.element.values.copy(); sub = Lf.sub2.values; ci = {c: j for j, c in enumerate(cols)}; fi = {f_: i for i, f_ in enumerate(fams)}
          li = np.array([fi[x] for x in lab]); sj = np.array([ci[x] for x in sub])
          chi_obs = np.nansum(res ** 2); ge = np.zeros_like(res); chis = []; nbig = []
          for b in range(NPERM):
              p_ = rng.permutation(li); Tb = np.zeros_like(T); np.add.at(Tb, (p_, sj), 1); rb, _ = adj_resid(Tb.astype(float))
              ge += (np.abs(np.nan_to_num(rb)) >= np.abs(np.nan_to_num(res)) - 1e-12); chis.append(np.nansum(rb ** 2)); nbig.append(int((np.abs(np.nan_to_num(rb)) >= 3).sum()))
          Pperm = (ge + 1) / (NPERM + 1); chi_P = (np.sum(np.array(chis) >= chi_obs) + 1) / (NPERM + 1)
          # (c) NEG- matched pool
          pc = pool.groupby(['chrom', 'density_class']).sub2.value_counts(normalize=True).unstack(fill_value=0).reindex(columns=cols, fill_value=0)
          pn = pool.groupby(['chrom', 'density_class']).size()
          pg = pool.groupby('density_class').sub2.value_counts(normalize=True).unstack(fill_value=0).reindex(columns=cols, fill_value=0)
          keyok = pn[pn >= 20].index
          Pm = np.zeros((len(L), len(cols)))
          for i, (c, k) in enumerate(zip(L.chrom, L.density_class)):
              Pm[i] = pc.loc[(c, k)].values if (c, k) in keyok else (pg.loc[k].values if k in pg.index else pg.mean().values)
          L_exp = pd.DataFrame(Pm, columns=cols); L_exp['element'] = L.element.values
          # (a) genome abundance
          gmb = gm[G].set_index('motif').bp; gmb.index = [mname(x) for x in gmb.index]; gshare = gmb / gmb.sum()
          dshare = det_micro[G] / det_micro[G].sum()
          Lm = L[L.substrate.str.startswith('(')]
          for i, fam in enumerate(fams):
              n = T[i].sum(); Lfam = L_exp[L_exp.element == fam]; Lmf = Lm[Lm.element == fam]; nmot = len(Lmf)
              for j, c in enumerate(cols):
                  O = T[i, j]; others = T[:, j].sum() - O; nO = T.sum() - n
                  orr, pf = stats.fisher_exact([[O, n - O], [others, nO - others]])
                  Ec = Lfam[c].sum(); Vc = (Lfam[c] * (1 - Lfam[c])).sum()
                  if Ec < 5: pc_ = min(1.0, 2 * min(stats.poisson.cdf(O, max(Ec, 1e-9)), stats.poisson.sf(O - 1, max(Ec, 1e-9))))
                  else: pc_ = 2 * stats.norm.sf(abs(O - Ec) / math.sqrt(max(Vc, 1e-9)))
                  if c.startswith('(') and c != 'other motif':
                      gs = float(gshare.get(c, 0)); Oa = int((Lmf.substrate == c).sum())
                      pa = stats.binomtest(Oa, nmot, gs).pvalue if nmot > 0 and 0 < gs < 1 else np.nan
                      ea = nmot * gs
                  else: gs = np.nan; Oa = np.nan; pa = np.nan; ea = np.nan
                  cells_all.append({'genome': G, 'set': SET, 'element': fam, 'low_information': fam in lowinfo, 'own_motif': own.get(fam, ''), 'substrate': c,
                                    'substrate_is_own_motif': c == own.get(fam, ''), 'family_loci': n, 'observed_loci': O,
                                    'share': round(O / n, 3) if n else np.nan, 'NEGshuffle_expected': round(E[i, j], 2), 'std_residual': round(res[i, j], 2),
                                    'P_NEGshuffle_perm': Pperm[i, j], 'odds_ratio_vs_other_families': round(orr, 3) if np.isfinite(orr) else orr, 'P_fisher': pf,
                                    'NEGmatched_expected': round(Ec, 2), 'obs_over_NEGmatched': round(O / Ec, 2) if Ec > 0 else np.nan, 'P_NEGmatched': pc_,
                                    'motif_loci': nmot, 'genome_bp_share': round(gs, 4) if gs == gs else np.nan, 'observed_among_motif_loci': Oa,
                                    'expected_from_genome_abundance': round(ea, 2) if ea == ea else np.nan, 'P_genome_abundance': pa,
                                    'detector_micro_bp_share': round(float(dshare.get(c, np.nan)), 4) if c.startswith('(') else np.nan})
          tables[(G, SET)] = (T, res, cols, fams, chi_obs, chi_P, np.mean(nbig), int((np.abs(np.nan_to_num(res)) >= 3).sum()), L_exp); LEXP[G] = L_exp
        # pooled controls by substrate
        for c in cols:
            summary.append({'genome': G, 'substrate': c, 'E_loci': int((L.sub2 == c).sum()), 'E_loci_share': round((L.sub2 == c).mean(), 4),
                            'E_loci_nonlowinfo_share': round((L[~L.low_info].sub2 == c).mean(), 4),
                            'NEGmatched_expected_share': round(L_exp[c].mean(), 4), 'NEGpool_unmatched_share': round((pool.sub2 == c).mean(), 4),
                            'genome_perfect_tract_bp_share': round(float(gshare.get(c, np.nan)), 4) if c.startswith('(') else np.nan,
                            'detector_micro_bp_share': round(float(dshare.get(c, np.nan)), 4) if c.startswith('(') else np.nan})
        print(G, 'step2 done', f'{time.time() - t0:.0f}s', flush=True)
    C = pd.DataFrame(cells_all)
    for G, SET in itertools.product(GEN, ('main', 'low_info')):
        m = (C.genome == G) & (C.set == SET)
        for p_, q_ in (('P_NEGshuffle_perm', 'q_NEGshuffle'), ('P_fisher', 'q_fisher'), ('P_NEGmatched', 'q_NEGmatched'), ('P_genome_abundance', 'q_genome_abundance')):
            C.loc[m, q_] = bh(C.loc[m, p_].values)
    C.to_csv(f'{R}/H4_family_substrate_cells.tsv', sep='\t', index=False)
    S = pd.DataFrame(summary); S.to_csv(f'{R}/H4_substrate_shares_vs_background.tsv', sep='\t', index=False)
    # contingency tables
    for (G, SET), tb in tables.items():
        T, res, cols, fams, chi_obs, chi_P, nbig_neg, nbig_obs, _ = tb
        pd.DataFrame(T, index=fams, columns=cols).to_csv(f'{R}/H4_{G}_{SET}_contingency_loci.tsv', sep='\t')
        pd.DataFrame(np.round(res, 2), index=fams, columns=cols).to_csv(f'{R}/H4_{G}_{SET}_std_residuals.tsv', sep='\t')
    glob = [{'genome': G, 'set': SET, 'families': len(tables[(G, SET)][3]), 'substrate_columns': len(tables[(G, SET)][2]), 'loci': int(tables[(G, SET)][0].sum()), 'chi2_obs': round(tables[(G, SET)][4], 1),
             'P_chi2_NEGshuffle_perm': tables[(G, SET)][5], 'cells_absresid_ge3_obs': tables[(G, SET)][7], 'cells_absresid_ge3_NEGshuffle_mean': round(tables[(G, SET)][6], 2)} for (G, SET) in tables]
    # occurrence-level mini unit family table
    mrows = []
    for G in GEN:
        L = LOC[G]; mm = L[L.substrate.str.startswith('mini:')]
        for (e, u), n in mm.groupby(['element', 'substrate']).size().items(): mrows.append({'genome': G, 'element': e, 'unit_family': u.replace('mini:', ''), 'loci': n,
                                                                                            'representative_unit': ufrep.get(u.replace('mini:', ''), '')})
    pd.DataFrame(mrows).sort_values(['genome', 'loci'], ascending=[True, False]).to_csv(f'{R}/H4_family_minisatellite_units.tsv', sep='\t', index=False)

    # POS-
    pos_el = {e: eseq[e] for e in ['SAT01513_E1', 'Gar_AC_E24', 'Gar_AC_E3', 'Mac_AC_E21', 'Gar_AG_E4', 'Mac_AG_E1', 'SAT01513_E10', 'Gar_AC_E23']}
    P = pos_synthetic(pos_el); P.to_csv(f'{R}/H4_POS_synthetic_rows.tsv', sep='\t', index=False)
    Ps = P.groupby('background').recovered.agg(['mean', 'size']).reset_index(); Ps.to_csv(f'{R}/H4_POS_synthetic_recovery.tsv', sep='\t', index=False)
    # POS- association: planted family of pool positions (30 with (AG)n substrate + 30 random) tested against NEG- matched
    pa_rows = []
    for G in GEN:
        pool = data[G][1]; cols = COLS[G]
        pc = pool.groupby(['chrom', 'density_class']).sub2.value_counts(normalize=True).unstack(fill_value=0).reindex(columns=cols, fill_value=0)
        for rep in range(20):
            ag = pool[pool.sub2 == '(AG)n'].sample(30, random_state=rep); rn = pool.sample(30, random_state=100 + rep); planted = pd.concat([ag, rn])
            Ec = np.array([pc.loc[(c, k)].values for c, k in zip(planted.chrom, planted.density_class)]); j = cols.index('(AG)n')
            O = int((planted.sub2 == '(AG)n').sum()); e = Ec[:, j].sum(); v = (Ec[:, j] * (1 - Ec[:, j])).sum()
            pa_rows.append({'genome': G, 'rep': rep, 'observed_AG': O, 'NEGmatched_expected_AG': round(e, 2), 'P': 2 * stats.norm.sf(abs(O - e) / math.sqrt(v))})
            # NEG- version: 60 random pool positions
            rn2 = pool.sample(60, random_state=300 + rep); Ec2 = np.array([pc.loc[(c, k)].values for c, k in zip(rn2.chrom, rn2.density_class)])
            O2 = int((rn2.sub2 == '(AG)n').sum()); e2 = Ec2[:, j].sum(); v2 = (Ec2[:, j] * (1 - Ec2[:, j])).sum()
            pa_rows.append({'genome': G, 'rep': f'NEG-{rep}', 'observed_AG': O2, 'NEGmatched_expected_AG': round(e2, 2), 'P': 2 * stats.norm.sf(abs(O2 - e2) / math.sqrt(max(v2, 1e-9)))})
    PA = pd.DataFrame(pa_rows); PA.to_csv(f'{R}/H4_POS_association.tsv', sep='\t', index=False)
    print('POS done', f'{time.time() - t0:.0f}s', flush=True)

    # step 3: several substrates
    v3w = {}
    for G in GEN:
        cp = pd.read_csv(f'{EX}/compounds_v3/{G}_element_copies.tsv', sep='\t', usecols=['motif', 'element', 'block', 'chrom', 'start0', 'end', 'flank_strand'])
        cb = pd.read_csv(f'{EX}/compounds_v3/{G}_compounds.tsv', sep='\t', usecols=['motif', 'block', 'chrom', 'start0', 'end', 'modules', 'compound_type', 'class'])
        f = data[G][0]; fo = f[~f.element.isin(lowinfo)][['element', 'chrom', 'start0', 'end', 'strand', 'locus']].sort_values(['chrom', 'start0'])
        # map v3 copies to E-survey families (>= 50 % overlap, best overlap)
        lab = []
        for c, g in cp.groupby('chrom'):
            o = fo[fo.chrom == c]
            if not len(o): continue
            os_ = o.start0.values; oe = o.end.values; om = o.element.values; ost = o.strand.values; ol = o.locus.values
            cm = np.maximum.accumulate(oe)
            for r in g.itertuples():
                i = np.searchsorted(os_, r.end); j = i - 1; best = None
                while j >= 0 and cm[j] > r.start0:
                    ov = min(oe[j], r.end) - max(os_[j], r.start0)
                    if ov >= 0.5 * (r.end - r.start0) and (best is None or ov > best[0]): best = (ov, om[j], ost[j], ol[j])
                    j -= 1
                if best: lab.append((r.motif, r.block, r.chrom, r.start0, best[1], best[2], best[3]))
        lab = pd.DataFrame(lab, columns=['motif', 'block', 'chrom', 'start0', 'family', 'strand', 'locus']).sort_values(['motif', 'block', 'start0'])
        bw = {}
        for (m, b), g in lab.groupby(['motif', 'block']):
            bw[(m, b)] = (g.family.tolist(), g.strand.tolist(), g.chrom.iat[0], int(g.start0.iat[0]), g.locus.tolist())
        v3w[G] = (bw, cb, lab)
    mrows = []; vrows = []
    for G in GEN:
        L = LOC[G]; bw, cb, lab = v3w[G]
        loc2sub = dict(zip(L.locus, L.substrate))
        for fam, g in L.groupby('element'):
            sc = g.substrate.value_counts(); subs = [s for s, n in sc.items() if n >= 3 and s not in ('none', 'complex')]
            row = {'genome': G, 'element': fam, 'low_information': fam in lowinfo, 'own_motif': own.get(fam, ''), 'loci': len(g),
                   'substrates_ge3_loci': len(subs), 'substrates': ';'.join(f'{s}:{sc[s]}' for s in subs),
                   'loci_complex': int(sc.get('complex', 0)), 'loci_none': int(sc.get('none', 0))}
            if len(subs) >= 2:
                # variant test
                gs = g[g.substrate.isin(subs)]; parts = []
                for s in subs:
                    x = gs[gs.substrate == s]; parts.append(x.sample(min(150, len(x)), random_state=1))
                gs = pd.concat(parts); seqs = gs.seq.astype(str).tolist(); lab_ = gs.substrate.values; n = len(seqs)
                D = np.zeros((n, n))
                for a in range(n):
                    for b in range(a + 1, n): D[a, b] = D[b, a] = edlib.align(seqs[a], seqs[b])['editDistance']
                def stat(lb):
                    same = lb[:, None] == lb[None, :]; iu = np.triu_indices(n, 1)
                    return D[iu][~same[iu]].mean() - D[iu][same[iu]].mean()
                obs = stat(lab_); null = [stat(rng.permutation(lab_)) for _ in range(500)]
                row.update(variant_between_minus_within_edits=round(obs, 3), P_variant_NEGperm=(np.sum(np.array(null) >= obs) + 1) / 501)
                # v3 architectures per substrate
                fam_loci = set(g.locus); wsub = collections.defaultdict(set)
                for (m, b), (fl, sl, c, st, locs) in bw.items():
                    if fam in fl:
                        ls = [l for f_, l in zip(fl, locs) if f_ == fam]; s_ = collections.Counter(loc2sub.get(l, 'none') for l in ls).most_common(1)[0][0]
                        for w in words_of(fl, sl, 2): wsub[w].add(s_)
                row.update(v3_words_with_family=len(wsub), v3_words_on_2plus_substrates=sum(1 for v in wsub.values() if len(v - {'none', 'complex'}) >= 2),
                           v3_blocks_by_motif=';'.join(f'{m}:{n}' for m, n in collections.Counter(m for (m, b), v in bw.items() if fam in v[0]).items()))
            mrows.append(row)
    M3 = pd.DataFrame(mrows)
    if 'P_variant_NEGperm' in M3: M3['q_variant'] = np.nan
    for G in GEN:
        m = (M3.genome == G) & M3.get('P_variant_NEGperm', pd.Series(np.nan, index=M3.index)).notna()
        M3.loc[m, 'q_variant'] = bh(M3.loc[m, 'P_variant_NEGperm'].values)
    M3.to_csv(f'{R}/H4_multi_substrate_families.tsv', sep='\t', index=False)
    print('step3 done', f'{time.time() - t0:.0f}s', flush=True)

    # step 4 (i): E-survey chains
    arch = []; wordrows = []
    for G in GEN:
        f = data[G][0]; L = LOC[G]; loc2sub = dict(zip(L.locus, L.sub2))
        ch = chains(f, lowinfo); ch['occ_sub'] = collapse(ch.substrate.values, [c for c in COLS[G] if c.startswith('(') and c != 'other motif'])
        cs = ch.groupby('chain').occ_sub.agg(lambda x: x.value_counts().index[0]); ch['chain_sub'] = ch.chain.map(cs)
        famshare = L[~L.low_info].groupby('element').sub2.value_counts(normalize=True)
        for k in (2, 3):
            res_obs = word_stats(ch, k); nrec, pur, multi, nchr = summarize_words(res_obs)
            negs = []; negs_sub = []
            chain_ids = ch.chain.unique(); csub = ch.groupby('chain').chain_sub.first()
            for b in range(NNEG4):
                # NEG-a (composition reference): tokens shuffled among chain positions
                ch2 = ch.copy(); perm = rng.permutation(len(ch2)); ch2['element'] = ch2.element.values[perm]; ch2['strand'] = ch2.strand.values[perm]
                negs.append(summarize_words(word_stats(ch2, k)))
                # NEG-b (words fixed): chain substrate labels permuted among chains
                ps = dict(zip(csub.index, rng.permutation(csub.values)))
                ch3 = ch.copy(); ch3['chain_sub'] = ch3.chain.map(ps)
                negs_sub.append(summarize_words(word_stats(ch3, k)))
            negs = np.array(negs, float); negs_sub = np.array(negs_sub, float)
            arch.append({'genome': G, 'source': 'E-survey chains (genome-wide)', 'word_tokens': k, 'chains_with_ge_k': int((ch.groupby('chain').size() >= k).sum()),
                         'recurrent_words_ge3_loci': nrec, 'NEGtoken_recurrent_mean': round(np.nanmean(negs[:, 0]), 1), 'P_recurrent_high': (np.sum(negs[:, 0] >= nrec) + 1) / (len(negs) + 1),
                         'mean_substrate_purity': round(pur, 3), 'NEGsubstrate_purity_mean': round(np.nanmean(negs_sub[:, 1]), 3), 'P_purity_high': (np.sum(negs_sub[:, 1] >= pur) + 1) / (len(negs_sub) + 1),
                         'words_on_2plus_substrates': multi, 'NEGsubstrate_multi_mean': round(np.nanmean(negs_sub[:, 2]), 1),
                         'P_multi_low': (np.sum(negs_sub[:, 2] <= multi) + 1) / (len(negs_sub) + 1), 'P_multi_high': (np.sum(negs_sub[:, 2] >= multi) + 1) / (len(negs_sub) + 1),
                         'NEGtoken_purity_mean': round(np.nanmean(negs[:, 1]), 3),
                         'mean_chromosomes_per_recurrent_word': round(nchr, 2), 'NEGtoken_chromosomes_mean': round(np.nanmean(negs[:, 3]), 2)})
            # per word: purity vs component-family expectation
            for w, l in res_obs.items():
                if len(l) < 3: continue
                cnt = collections.Counter(s for _, s in l); top, nt = cnt.most_common(1)[0]
                fams_ = sorted(set(x[0] for x in w)); ex = np.mean([famshare.get((fm, top), 0) for fm in fams_])
                wordrows.append({'genome': G, 'source': 'E-survey chains', 'k': k, 'word': ' > '.join(f'{a}({b})' for a, b in w), 'loci': len(l),
                                 'chromosomes': len(set(c for c, _ in l)), 'substrates': ';'.join(f'{s}:{n}' for s, n in cnt.most_common()),
                                 'top_substrate': top, 'top_share': round(nt / len(l), 3), 'expected_top_share_from_families': round(ex, 3),
                                 'P_binom_top_vs_families': stats.binomtest(nt, len(l), min(max(ex, 1e-6), 1 - 1e-6), alternative='greater').pvalue})
        # (ii) v3 block words
        bw, cb, lab = v3w[G]
        cbi = cb.set_index(['motif', 'block'])
        for k in (2, 3):
            def v3stats(motif_of):
                Wd = collections.defaultdict(list)
                for key, (fl, sl, c, st, locs) in bw.items():
                    for w in set(words_of(fl, sl, k)): Wd[w].append((c, st, motif_of[key]))
                res_ = {w: word_loci(i) for w, i in Wd.items()}; res_ = {w: l for w, l in res_.items() if len(l) >= 2}
                multi = sum(1 for l in res_.values() if len(set(s for _, s in l)) >= 2)
                return len(res_), multi, res_
            keys = list(bw); mo = {kk: kk[0] for kk in keys}
            n2, multi, res_ = v3stats(mo); negs = []
            mv = np.array([kk[0] for kk in keys], object)
            for b in range(200):
                pm = rng.permutation(mv); negs.append(v3stats(dict(zip(keys, pm)))[1])
            arch.append({'genome': G, 'source': 'compounds_v3 block words (E-survey families)', 'word_tokens': k, 'chains_with_ge_k': sum(1 for v in bw.values() if len(v[0]) >= k),
                         'recurrent_words_ge3_loci': sum(1 for l in res_.values() if len(l) >= 3), 'words_ge2_loci': n2,
                         'words_on_2plus_substrates': multi, 'NEG_multi_mean': round(float(np.mean(negs)), 1), 'P_multi_high': (np.sum(np.array(negs) >= multi) + 1) / 201,
                         'P_multi_low': (np.sum(np.array(negs) <= multi) + 1) / 201,
                         'block_motifs': ';'.join(f'{m}:{n}' for m, n in collections.Counter(kk[0] for kk in keys).items())})
    A4 = pd.DataFrame(arch); A4.to_csv(f'{R}/H4_architecture_substrate_tests.tsv', sep='\t', index=False)
    WR = pd.DataFrame(wordrows)
    if len(WR):
        WR['q_binom'] = np.nan
        for G in GEN:
            m = WR.genome == G; WR.loc[m, 'q_binom'] = bh(WR.loc[m, 'P_binom_top_vs_families'].values)
        WR.sort_values(['genome', 'loci'], ascending=[True, False]).to_csv(f'{R}/H4_architecture_words.tsv', sep='\t', index=False)
    print('step4 done', f'{time.time() - t0:.0f}s', flush=True)

    # step 5: detection bias
    b5 = []
    for G in GEN:
        f = data[G][0]; L = LOC[G]
        inv3 = f.in_v3_region_motif.fillna('') != ''; inv49 = f.v49_run_family.notna()
        b5.append({'genome': G, 'occurrences': len(f), 'outside_v3_regions': int((~inv3).sum()), 'outside_v49_runs': int((~inv49).sum()),
                   'outside_both': int((~inv3 & ~inv49).sum()), 'loci': len(L), 'loci_outside_v3': int((~L.in_v3).sum()),
                   'loci_outside_v3_with_motif_substrate': int(((~L.in_v3) & L.substrate.str.startswith('(')).sum()),
                   'motif_loci_outside_v3_not_AC_AG': int(((~L.in_v3) & L.substrate.str.startswith('(') & ~L.substrate.isin(['(AC)n', '(AG)n'])).sum()),
                   'v3_region_motifs': ';'.join(f'{m}:{n}' for m, n in pd.read_csv(f'{EX}/compounds_v3/{G}_regions.tsv', sep='\t').motif.value_counts().items())})
    B5 = pd.DataFrame(b5); B5.to_csv(f'{R}/H4_detection_bias.tsv', sep='\t', index=False)
    # testability of motif classes: genome top motifs vs E loci
    trows = []
    for G in GEN:
        g = gm[G].copy(); g['motif_name'] = [mname(x) for x in g.motif]; g['bp_share'] = g.bp / g.bp.sum(); L = LOC[G]
        sc = L.substrate.value_counts(); scf = L.groupby('substrate').element.nunique()
        v3m = pd.read_csv(f'{EX}/compounds_v3/{G}_regions.tsv', sep='\t').motif.value_counts()
        for r in g.head(40).itertuples():
            trows.append({'genome': G, 'motif': r.motif_name, 'genome_bp': r.bp, 'genome_bp_share': round(r.bp_share, 4), 'E_loci': int(sc.get(r.motif_name, 0)),
                          'families_with_loci': int(scf.get(r.motif_name, 0)), 'compounds_v3_regions': int(v3m.get(r.motif, 0)),
                          'testable_here': bool(sc.get(r.motif_name, 0) >= MINSUB), 'testable_in_compounds_v3': bool(v3m.get(r.motif, 0) >= 20)})
    pd.DataFrame(trows).to_csv(f'{R}/H4_motif_testability.tsv', sep='\t', index=False)

    # step 6: Gar vs Mac
    rows6 = []
    for e in (sorted(set(LOC['Gar'].element) & set(LOC['Mac'].element)) if len(GEN) == 2 else []):
        a = LOC['Gar'][LOC['Gar'].element == e]; b = LOC['Mac'][LOC['Mac'].element == e]
        if len(a) < MINLOC or len(b) < MINLOC: continue
        cats = sorted(set(a.sub2) | set(b.sub2)); T = np.array([[int((a.sub2 == c).sum()) for c in cats], [int((b.sub2 == c).sum()) for c in cats]])
        T = T[:, T.sum(0) > 0]
        p = stats.chi2_contingency(T)[1] if T.shape[1] > 1 else 1.0
        top_a = a.sub2.value_counts(); top_b = b.sub2.value_counts()
        cv = math.sqrt(stats.chi2_contingency(T)[0] / T.sum() / (min(T.shape) - 1)) if T.shape[1] > 1 else 0
        rows6.append({'element': e, 'low_information': e in lowinfo, 'own_motif': own.get(e, ''), 'Gar_loci': len(a), 'Mac_loci': len(b),
                      'Gar_top': f'{top_a.index[0]}:{top_a.iloc[0] / len(a):.2f}', 'Mac_top': f'{top_b.index[0]}:{top_b.iloc[0] / len(b):.2f}',
                      'Gar_AC_share': round((a.sub2 == '(AC)n').mean(), 3), 'Mac_AC_share': round((b.sub2 == '(AC)n').mean(), 3),
                      'Gar_AG_share': round((a.sub2 == '(AG)n').mean(), 3), 'Mac_AG_share': round((b.sub2 == '(AG)n').mean(), 3),
                      'Gar_none_share': round((a.sub2 == 'none').mean(), 3), 'Mac_none_share': round((b.sub2 == 'none').mean(), 3),
                      'cramers_V': round(cv, 3), 'P_chi2': p})
    S6 = pd.DataFrame(rows6, columns=['element', 'P_chi2']) if not rows6 else pd.DataFrame(rows6); S6['q'] = bh(S6.P_chi2.values); S6.to_csv(f'{R}/H4_Gar_vs_Mac.tsv', sep='\t', index=False)
    pd.DataFrame(glob).to_csv(f'{R}/H4_global_tests.tsv', sep='\t', index=False)
    for G in GEN: LOC[G].drop(columns=['seq']).to_csv(f'{R}/H4_{G}_loci.tsv.gz', sep='\t', index=False)
    print('analysis done', f'{time.time() - t0:.0f}s', flush=True)


if __name__ == '__main__':
    if len(sys.argv) > 1: GEN = sys.argv[1:]
    main()
