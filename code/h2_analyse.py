"""h2_analyse.py (2026-11-21; H2 'insulator / abundance' lane, tests + controls + figures). Reads the h2_measure.py tables
(RESULTS/<G>_{loci,windows}.tsv, <G>_tracts.tsv.gz). Descriptive / associational only; no mechanism is tested.
(a) ABUNDANCE. 100-kb windows (>= 50 kb ACGT): Spearman rho of E copies per window vs detector micro bp, mini bp, mini bp outside
    compound blocks, micro bp outside SatChain regions; partial rho given the SatChain motif-tract bp of the window (rank residuals);
    bootstrap CI over chromosomes (block bootstrap) and per-chromosome rho (median, IQR). Loci: E per kb motif vs detector micro/mini
    share of the locus. NEG- = E-count vector circularly shifted along each chromosome (keeps clustering; 200 shifts).
    POS- = synthetic E counts Poisson(lambda proportional to detector mini bp) on the real windows.
(b) ARCHITECTURE. Loci with >= 3 tracts. E-rich = >= 3 element copies of the locus motif; E-poor = 0 copies. Each E-rich locus is
    paired with the E-poor locus of the same motif with the nearest log motif-tract bp (with replacement; ratio within 1.5x).
    Metrics: median length of ALL tracts, of nonE-adjacent tracts (no E on either side) and of the substrate (tract bp chained
    through E gaps). Paired difference rich - poor (median, IQR, bootstrap 95 % CI of the median).
    NEG- = the E-poor partner gets k random E breaks (k = copies of the rich partner, length = its mean copy length), placed uniformly
    in its motif bp (20 replicates averaged): the shortening expected from interruption count alone. EXCESS = real - NEG- difference.
    POS- = simulated (AC)n loci built as sequence and run through the same tract caller: POS-null (E inserted at random, no effect on
    tract growth) and POS-suppress (in E-rich loci all tracts grow to 0.6x the length). Expected EXCESS: ~0 vs < 0.
    Strata: motif (AC, AG, other) x locus span tertile. Also: point changes + non-E interruptions per kb motif tract, rich - poor
    (simulated loci carry no n_point / n_nonE_int fields, so this row is real data only).
Outputs RESULTS/: H2_abundance_windows.tsv, H2_abundance_perchrom.tsv, H2_abundance_loci.tsv, H2_architecture_pairs.tsv,
    H2_architecture_summary.tsv, H2_architecture_partial.tsv, H2_POS_simulation.tsv, fig1_abundance.png/pdf, fig2_architecture.png/pdf
usage: python -E -P h2_analyse.py   (no arguments)"""
import sys, os, gzip, csv, collections, math, random
import numpy as np
from scipy import stats
sys.path.insert(0, 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15/code')
from satutils import io, plot, seq as sq
V9 = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18'; R = f'{V9}/extras/hypotheses_2026-11-21/H2_insulator_abundance/RESULTS'
SP = {'Gar': 'C. gariepinus', 'Mac': 'C. macrocephalus'}; GEN = [g for g in ('Gar', 'Mac') if os.path.exists(f'{R}/{g}_loci.tsv')]
rng = np.random.default_rng(20261121); prng = random.Random(20261121); NB = 2000


def fnum(v):
    try: return float(v)
    except (TypeError, ValueError): return np.nan


def boot_med(x, n=NB):
    x = np.asarray(x, float); x = x[np.isfinite(x)]
    if len(x) < 3: return (np.nan, np.nan)
    b = np.median(x[rng.integers(0, len(x), (n, len(x)))], 1); return tuple(np.percentile(b, [2.5, 97.5]))


def summ(x):
    x = np.asarray(x, float); x = x[np.isfinite(x)]
    if not len(x): return dict(n=0, median='', q25='', q75='', ci_lo='', ci_hi='')
    lo, hi = boot_med(x); q = np.percentile(x, [25, 75])
    return dict(n=len(x), median=round(float(np.median(x)), 3), q25=round(float(q[0]), 3), q75=round(float(q[1]), 3), ci_lo=round(float(lo), 3), ci_hi=round(float(hi), 3))


def partial_rho(x, y, z):
    rx, ry = stats.rankdata(x), stats.rankdata(y); Z = np.column_stack([np.ones(len(x))] + [stats.rankdata(c) for c in z])
    ex = rx - Z @ np.linalg.lstsq(Z, rx, rcond=None)[0]; ey = ry - Z @ np.linalg.lstsq(Z, ry, rcond=None)[0]
    return float(np.corrcoef(ex, ey)[0, 1])


def rho(x, y):
    r = stats.spearmanr(x, y)[0]; return float(r) if np.isfinite(r) else np.nan


# ---------- tract helpers (same rule as h2_measure.py) ----------
def kcode(s): return sum('ACGT'.index(ch) * 4 ** (len(s) - 1 - j) for j, ch in enumerate(s))
LUT = np.full(256, 4, np.uint8)
for i, c in enumerate(b'ACGT'): LUT[c] = i


def call_tracts(c, motif):
    p = len(motif); L = len(c); MINTRACT = max(12, 4 * p)
    rots = [kcode(motif[i:] + motif[:i]) for i in range(p)]; r = sq.rc(motif); rrots = [kcode(r[i:] + r[:i]) for i in range(p)]
    n = L - p; k = np.zeros(n, np.int64); bad = np.zeros(n, bool)
    for j in range(p): x = c[j:j + n]; k = k * 4 + np.minimum(x, 3); bad |= x > 3
    eq = (c[:n] == c[p:p + n]) & ~bad
    st = np.zeros(n, np.int8); st[eq & np.isin(k, rots)] = 1; st[eq & np.isin(k, rrots) & (st == 0)] = -1
    d = np.flatnonzero(np.diff(np.concatenate(([0], st, [0]))) != 0); tr = []
    for a, b in zip(d[:-1], d[1:]):
        if st[a] == 0: continue
        e = min(L, b + p)
        if e - a >= MINTRACT:
            if tr and a <= tr[-1][1] and tr[-1][2] == st[a]: tr[-1][1] = max(tr[-1][1], e)
            else: tr.append([int(a), int(e), int(st[a])])
    return tr


def classify(tr, p, emask):
    POINT = max(4, p + 1); gaps = []
    for x, y in zip(tr, tr[1:]):
        g0, g1 = x[1], y[0]; n = g1 - g0
        gaps.append('point' if n <= 0 else 'E' if emask[g0:g1].any() else 'point' if n <= POINT else 'nonE' if n <= 40 else 'end')
    return [[t[1] - t[0], gaps[i - 1] if i else 'end', gaps[i] if i < len(gaps) else 'end'] for i, t in enumerate(tr)]


def metrics(tl):
    """tl = list of [length, left, right] -> (median all, median nonE-adjacent (needs >= 3), median substrate)"""
    if len(tl) < 1: return (np.nan, np.nan, np.nan)
    a = [t[0] for t in tl]; ne = [t[0] for t in tl if t[1] != 'E' and t[2] != 'E']
    seg = []; cur = 0
    for t in tl:
        cur += t[0]
        if t[2] != 'E': seg.append(cur); cur = 0
    if cur: seg.append(cur)
    return (float(np.median(a)), float(np.median(ne)) if len(ne) >= 3 else np.nan, float(np.median(seg)))


def random_breaks(tl, k, ell, minlen):
    """NEG-: k E breaks of length ell placed uniformly over the motif bp of a tract list"""
    tl = [list(t) for t in tl]
    for _ in range(k):
        tot = sum(t[0] for t in tl)
        if tot <= 0: break
        u = prng.random() * tot; i = 0
        while u >= tl[i][0]: u -= tl[i][0]; i += 1
        ln, lf, rt = tl[i]; x = int(u); y = min(ln, x + ell)
        left = [x, lf, 'E']; right = [ln - y, 'E', rt]; new = []
        if left[0] >= minlen: new.append(left)
        elif i > 0: tl[i - 1][2] = 'E'
        if right[0] >= minlen: new.append(right)
        elif i + 1 < len(tl): tl[i + 1][1] = 'E'
        tl[i:i + 1] = new
        if not tl: break
    return tl


# ---------- load ----------
LOC, TRA, WIN = {}, {}, {}
for G in GEN:
    LOC[G] = io.rows(f'{R}/{G}_loci.tsv'); WIN[G] = io.rows(f'{R}/{G}_windows.tsv')
    tt = collections.defaultdict(list)
    with gzip.open(f'{R}/{G}_tracts.tsv.gz', 'rt') as fh:
        for r in csv.DictReader(fh, delimiter='\t'): tt[(r['motif'], r['region'])].append([int(r['length']), r['left'], r['right']])
    TRA[G] = tt

# ---------- (a) abundance ----------
AW, AC_, AL = [], [], []; FIGA = {}
XS = [('det_micro_bp', 'detector micro bp'), ('det_mini_bp', 'detector mini bp'), ('det_mini_outside_blocks_bp', 'detector mini bp outside compound blocks'),
      ('det_micro_outside_regions_bp', 'detector micro bp outside SatChain regions'), ('motif_tract_bp', 'SatChain-region motif tract bp')]
for G in GEN:
    W = [w for w in WIN[G] if int(w['acgt_bp']) >= 50000]
    E = np.array([int(w['E_copies']) for w in W], float); ch = np.array([w['chrom'] for w in W]); tb = np.array([int(w['motif_tract_bp']) for w in W], float)
    uch = sorted(set(ch)); idx = {c: np.flatnonzero(ch == c) for c in uch}
    FIGA[G] = dict(E=E, ch=ch, X={k: np.array([int(w[k]) for w in W], float) for k, _ in XS}, perchrom={})
    for k, lab in XS:
        X = FIGA[G]['X'][k]; r0 = rho(E, X); pr = partial_rho(E, X, [tb]) if k != 'motif_tract_bp' else np.nan
        bs = []
        for _ in range(300):
            s = np.concatenate([idx[c] for c in rng.choice(uch, len(uch))]); bs.append(rho(E[s], X[s]))
        # NEG- circular shift of E within each chromosome
        neg = []
        for _ in range(200):
            Es = E.copy()
            for c in uch:
                ii = idx[c]; Es[ii] = np.roll(E[ii], rng.integers(1, len(ii)))
            neg.append(rho(Es, X))
        # POS- synthetic E ~ Poisson(lambda ~ mini bp)
        lam = FIGA[G]['X']['det_mini_bp']; lam = lam / max(1, lam.mean()) * E.mean(); pos = rho(rng.poisson(lam), X)
        # E density among windows with SatChain motif tracts: E per kb motif tract bp
        m = tb >= 1000; rd = rho(E[m] / tb[m] * 1000, X[m]) if m.sum() > 10 and k != 'motif_tract_bp' else np.nan
        pc = [rho(E[idx[c]], X[idx[c]]) for c in uch]; FIGA[G]['perchrom'][k] = pc
        AW.append(dict(genome=G, x=lab, windows=len(E), rho=round(r0, 3), rho_ci_lo_chrom_boot=round(np.nanpercentile(bs, 2.5), 3), rho_ci_hi_chrom_boot=round(np.nanpercentile(bs, 97.5), 3),
                       partial_rho_given_motif_tract_bp=round(pr, 3) if np.isfinite(pr) else '', perchrom_rho_median=round(np.nanmedian(pc), 3),
                       perchrom_rho_q25=round(np.nanpercentile(pc, 25), 3), perchrom_rho_q75=round(np.nanpercentile(pc, 75), 3), perchrom_positive=f'{sum(1 for v in pc if v > 0)}/{len(pc)}',
                       NEG_circular_shift_rho_median=round(np.nanmedian(neg), 3), NEG_shift_rho_95=f'{np.nanpercentile(neg, 2.5):.3f}..{np.nanpercentile(neg, 97.5):.3f}',
                       POS_synthetic_E_from_mini_rho=round(pos, 3), E_per_kb_tract_rho_windows_with_tracts=round(rd, 3) if np.isfinite(rd) else '', windows_with_tracts=int(m.sum())))
        FIGA[G].setdefault('neg', {})[k] = (np.nanpercentile(neg, 2.5), np.nanpercentile(neg, 97.5)); FIGA[G].setdefault('pos', {})[k] = pos
        for c, v in zip(uch, pc): AC_.append(dict(genome=G, x=lab, chrom=c, windows=len(idx[c]), rho=round(v, 3) if np.isfinite(v) else ''))
    # loci
    Ls = [l for l in LOC[G] if int(l['n_tracts']) >= 3 and int(l['motif_bp']) > 0]
    for mot in ('all', 'AC', 'AG'):
        S = [l for l in Ls if mot == 'all' or l['motif'] == mot]
        if len(S) < 20: continue
        ed = np.array([fnum(l['E_per_kb_motif']) for l in S]); sp = np.array([int(l['span_bp']) for l in S], float); mb = np.array([int(l['motif_bp']) for l in S], float)
        for k, lab in (('det_micro_bp', 'detector micro share of locus'), ('det_mini_bp', 'detector mini share of locus'), ('te_frac', 'TE share of locus'), ('entropy_mean', 'mean dinucleotide entropy')):
            x = np.array([fnum(l[k]) for l in S]); x = x / sp if k.startswith('det') else x; ok = np.isfinite(x) & np.isfinite(ed)
            AL.append(dict(genome=G, motif=mot, x=lab, loci=int(ok.sum()), rho_E_per_kb_motif=round(rho(ed[ok], x[ok]), 3),
                           partial_rho_given_motif_bp=round(partial_rho(ed[ok], x[ok], [mb[ok]]), 3), share_loci_with_E=round(float(np.mean(ed[ok] > 0)), 3)))
io.write_table(f'{R}/H2_abundance_windows.tsv', AW); io.write_table(f'{R}/H2_abundance_perchrom.tsv', AC_); io.write_table(f'{R}/H2_abundance_loci.tsv', AL)
print('abundance done', flush=True)


# ---------- (b) architecture ----------
def pair_analysis(loci, tracts, tag, minlen_of=lambda m: max(12, 4 * len(m)), nrep=20):
    """loci: dicts with motif, region, n_E, E_bp, motif_bp, span_bp; tracts[(motif, region)] = tract list. Returns pair rows."""
    loci = [l for l in loci if len(tracts.get((l['motif'], str(l['region'])), [])) >= 3]
    rich = [l for l in loci if int(l['n_E']) >= 3]; poor = collections.defaultdict(list)
    for l in loci:
        if int(l['n_E']) == 0: poor[l['motif']].append(l)
    pm = {m: np.log(np.array([int(l['motif_bp']) for l in v], float)) for m, v in poor.items()}
    sp_all = np.array([int(l['span_bp']) for l in loci], float); t1, t2 = np.percentile(sp_all, [100 / 3, 200 / 3]) if len(sp_all) else (0, 0)
    rows = []
    for l in rich:
        m = l['motif']
        if m not in pm: continue
        d = np.abs(pm[m] - math.log(int(l['motif_bp']))); j = int(np.argmin(d))
        if d[j] > math.log(1.5): continue
        q = poor[m][j]; tr_r = tracts[(m, str(l['region']))]; tr_p = tracts[(m, str(q['region']))]
        mr, mp = metrics(tr_r), metrics(tr_p); k = int(l['n_E']); ell = max(5, round(int(l['E_bp']) / k))
        negs = np.array([metrics(random_breaks(tr_p, k, ell, minlen_of(m))) for _ in range(nrep)], float)
        with np.errstate(all='ignore'): mn = np.nanmean(negs, 0) if np.isfinite(negs).any() else [np.nan] * 3
        sp = int(l['span_bp']); strat = 'short' if sp < t1 else 'medium' if sp < t2 else 'long'
        rows.append(dict(set=tag, motif=m if m in ('AC', 'AG') else 'other', rich_region=l['region'], poor_region=q['region'], rich_motif_bp=l['motif_bp'], poor_motif_bp=q['motif_bp'],
                         span_tertile=strat, rich_E=k, nonE_breaks_per_kb_rich=round(1000 * (int(l.get('n_point', 0)) + int(l.get('n_nonE_int', 0))) / max(1, int(l['motif_bp'])), 2),
                         nonE_breaks_per_kb_poor=round(1000 * (int(q.get('n_point', 0)) + int(q.get('n_nonE_int', 0))) / max(1, int(q['motif_bp'])), 2), **{f'{nm}_{w}': round(float(v), 2) if np.isfinite(v) else '' for w, vals in (('rich', mr), ('poor', mp), ('poorNEG', mn)) for nm, v in zip(('all', 'nonE', 'substrate'), vals)}))
    return rows


def pair_summary(rows, tag, by):
    out = []
    groups = collections.defaultdict(list)
    for r in rows:
        groups['all'].append(r)
        for b in by: groups[f'{b}={r[b]}'].append(r)
    for gname, rr in groups.items():
        for nm in ('all', 'nonE', 'substrate'):
            a = np.array([fnum(r[f'{nm}_rich']) for r in rr]); b = np.array([fnum(r[f'{nm}_poor']) for r in rr]); c = np.array([fnum(r[f'{nm}_poorNEG']) for r in rr])
            ok = np.isfinite(a) & np.isfinite(b) & np.isfinite(c)
            if ok.sum() < 5: continue
            real = a[ok] - b[ok]; neg = c[ok] - b[ok]; exc = a[ok] - c[ok]
            for lab, v in (('REAL rich-poor', real), ('NEG- random E in poor - poor', neg), ('EXCESS rich - poorNEG', exc)):
                s = summ(v); out.append(dict(set=tag, group=gname, metric={'all': 'median tract bp (all tracts)', 'nonE': 'median tract bp (nonE-adjacent)', 'substrate': 'median substrate bp'}[nm],
                                             contrast=lab, pairs=s['n'], median_diff_bp=s['median'], q25=s['q25'], q75=s['q75'], ci95_lo=s['ci_lo'], ci95_hi=s['ci_hi'],
                                             rich_median_bp=round(float(np.median(a[ok])), 2), poor_median_bp=round(float(np.median(b[ok])), 2)))
    return out


PAIRS, SUMM, PART = [], [], []
for G in GEN:
    rows = pair_analysis(LOC[G], TRA[G], G); PAIRS += rows; SUMM += pair_summary(rows, G, ('motif', 'span_tertile'))
    v = np.array([r['nonE_breaks_per_kb_rich'] - r['nonE_breaks_per_kb_poor'] for r in rows], float); s_ = summ(v)
    SUMM.append(dict(set=G, group='all', metric='point changes + non-E interruptions per kb motif tract', contrast='REAL rich-poor', pairs=s_['n'], median_diff_bp=s_['median'], q25=s_['q25'], q75=s_['q75'],
                     ci95_lo=s_['ci_lo'], ci95_hi=s_['ci_hi'], rich_median_bp=round(float(np.median([r['nonE_breaks_per_kb_rich'] for r in rows])), 2), poor_median_bp=round(float(np.median([r['nonE_breaks_per_kb_poor'] for r in rows])), 2)))
    Ls = [l for l in LOC[G] if int(l['n_tracts_nonE']) >= 3]
    for mot in ('all', 'AC', 'AG'):
        S = [l for l in Ls if mot == 'all' or l['motif'] == mot]
        if len(S) < 20: continue
        ed = np.array([fnum(l['E_per_kb_motif']) for l in S]); mb = np.array([int(l['motif_bp']) for l in S], float); sp = np.array([int(l['span_bp']) for l in S], float)
        for k in ('tract_median_nonE', 'tract_median_all', 'substrate_median', 'tract_p90_nonE'):
            y = np.array([fnum(l[k]) for l in S]); ok = np.isfinite(y) & np.isfinite(ed)
            PART.append(dict(genome=G, motif=mot, y=k, loci=int(ok.sum()), rho_E_per_kb_motif=round(rho(ed[ok], y[ok]), 3),
                             partial_rho_given_motif_bp_and_span=round(partial_rho(ed[ok], y[ok], [mb[ok], sp[ok]]), 3)))
print('architecture done', flush=True)

# ---------- POS- simulation ----------
def sim_loci(model, n=300, seed=7):
    r = random.Random(seed); E0 = ''.join(r.choice('ACGT') for _ in range(14)); loci, tracts = [], {}
    def mutate(s, x): return ''.join(r.choice('ACGT'.replace(ch, '')) if r.random() < x else ch for ch in s)
    for i in range(2 * n):
        rich = i >= n; T = r.randint(15, 60); fac = 0.6 if (rich and model == 'suppress') else 1.0
        parts = []
        for t in range(T):
            ln = max(12, int(round(r.lognormvariate(math.log(30 * fac), 0.6)))); parts.append(('AC' * (ln // 2 + 1))[:ln])
            if t < T - 1: parts.append(r.choice('GT') if r.random() < 0.6 else ''.join(r.choice('ACGT') for _ in range(r.randint(6, 30))))
        s = ''.join(parts); ev = []
        if rich:
            k = r.randint(5, 20)
            for _ in range(k):
                x = r.randint(50, len(s) - 50); e = mutate(E0, 0.1); s = s[:x] + e + s[x:]
                ev = [(a + len(e), b + len(e)) if a >= x else (a, b) for a, b in ev] + [(x, x + len(e))]
        s = 'TTGGCCAATG' * 10 + s + 'TTGGCCAATG' * 10; ev = [(a + 100, b + 100) for a, b in ev]
        c = LUT[np.frombuffer(s.encode(), np.uint8)]; em = np.zeros(len(s), bool)
        for a, b in ev: em[a:b] = True
        tr = call_tracts(c, 'AC'); tl = classify(tr, 2, em)
        tracts[('AC', str(i))] = tl
        loci.append(dict(motif='AC', region=str(i), n_E=len(ev), E_bp=sum(b - a for a, b in ev), motif_bp=sum(t[0] for t in tl), span_bp=len(s)))
    return loci, tracts


POS = []
for model in ('null', 'suppress'):
    lo, tr = sim_loci(model, seed=11 if model == 'null' else 12); rows = pair_analysis(lo, tr, f'POS-{model}')
    for r in rows: r['motif'] = 'AC'
    PAIRS += rows; s = pair_summary(rows, f'POS-{model}', ()); SUMM += s; POS += s
io.write_table(f'{R}/H2_architecture_pairs.tsv', PAIRS); io.write_table(f'{R}/H2_architecture_summary.tsv', SUMM)
io.write_table(f'{R}/H2_architecture_partial.tsv', PART); io.write_table(f'{R}/H2_POS_simulation.tsv', POS)
print('POS done', flush=True)

# ---------- figures ----------
plt = plot.setup(); from matplotlib.lines import Line2D; from matplotlib.patches import Patch
COL = dict(poor='#4E79A7', neg='#BAB0AC', rich='#E15759', pos='#59A14F')
prov = 'inputs: compounds_v2 (E calls), underdetected_2026-11-20 detector scan, EDTA TEanno, fClaHyb LG FASTA | code: h2_measure.py, h2_analyse.py | 2026-11-21'
# fig1
fig = plot.new_page(plt, 'H2 (a): E-element copies vs micro-/minisatellite content, 100-kb windows',
                    'Spearman rho per genome (bars: chromosome block-bootstrap 95 % CI); points = per-chromosome rho; grey band = NEG- circular shift 95 % range; green diamond = POS- synthetic E from mini bp')
for gi, G in enumerate(GEN):
    F = FIGA[G]; E = F['E']
    for xi, (k, lab) in enumerate(XS[:2]):
        ax = fig.add_axes([0.05 + 0.27 * xi, 0.55 - 0.45 * gi, 0.17, 0.30]); X = F['X'][k]
        hb = ax.hexbin(np.log10(X + 1), np.log10(E + 1), gridsize=35, bins='log', cmap='Greys', mincnt=1)
        cb = fig.colorbar(hb, ax=ax, fraction=0.06, pad=0.02); cb.set_label('windows (log scale)', fontsize=6)
        ax.set_xlabel(f'log10({lab} per 100 kb + 1)'); ax.set_ylabel('log10(E copies per 100 kb + 1)')
        ax.set_title(f'$\\it{{{SP[G].replace(" ", "~")}}}$: E copies vs {lab}', fontsize=7)
    ax = fig.add_axes([0.60, 0.55 - 0.45 * gi, 0.38, 0.30])
    rr = [a for a in AW if a['genome'] == G]
    for xi, a in enumerate(rr):
        k = XS[xi][0]; lo, hi = F['neg'][k]
        ax.add_patch(plt.Rectangle((xi - 0.35, lo), 0.7, hi - lo, color=COL['neg'], alpha=0.6, lw=0))
        ax.bar(xi, a['rho'], width=0.5, color=COL['rich'], alpha=0.8); ax.errorbar(xi, a['rho'], yerr=[[a['rho'] - a['rho_ci_lo_chrom_boot']], [a['rho_ci_hi_chrom_boot'] - a['rho']]], color='k', lw=0.8, capsize=2)
        pc = np.array(F['perchrom'][k]); ax.scatter(xi + rng.uniform(-0.15, 0.15, len(pc)), pc, s=4, color='#3B3B3B', zorder=3)
        ax.scatter([xi + 0.3], [F['pos'][k]], marker='D', s=14, color=COL['pos'], zorder=4)
    ax.axhline(0, color='k', lw=0.5); ax.set_xticks(range(len(rr))); ax.set_xticklabels([x[1].replace(' outside', '\noutside').replace('SatChain-region ', 'SatChain-region\n') for x in XS], fontsize=5.5)
    ax.set_ylabel('Spearman rho with E copies per window'); ax.set_title(f'$\\it{{{SP[G].replace(" ", "~")}}}$ ({len(E)} windows)', fontsize=7)
    ax.legend(handles=[Patch(color=COL['rich'], alpha=0.8, label='genome-wide rho (95 % CI)'), Line2D([], [], marker='o', ls='', color='#3B3B3B', ms=2, label='per-chromosome rho'),
                       Patch(color=COL['neg'], alpha=0.6, label='NEG- circular shift of E (95 % range)'), Line2D([], [], marker='D', ls='', color=COL['pos'], ms=4, label='POS- synthetic E ~ mini bp')], fontsize=5.5, loc='upper left', frameon=False)
plot.provenance(fig, prov); fig.savefig(f'{R}/fig1_abundance.png', dpi=plot.DPI); fig.savefig(f'{R}/fig1_abundance.pdf'); plt.close(fig)

# fig2
fig = plot.new_page(plt, 'H2 (b): uninterrupted (motif)n tract length in E-rich vs matched E-poor loci',
                    'per pair: median tract length; E-poor = 0 E copies, E-rich = >= 3 copies, paired on motif and motif-tract bp; NEG- = random E breaks in the E-poor partner; POS- = simulated (AC)n loci')
sets = GEN + ['POS-null', 'POS-suppress']; names = {**{g: f'$\\it{{{SP[g].replace(" ", "~")}}}$' for g in GEN}, 'POS-null': 'POS-null (simulated)', 'POS-suppress': 'POS-suppress (simulated)'}
for mi, (nm, lab) in enumerate((('all', 'all tracts'), ('nonE', 'nonE-adjacent tracts'), ('substrate', 'substrate between non-E breaks'))):
    ax = fig.add_axes([0.06 + 0.32 * mi, 0.50, 0.27, 0.36]); pos = 0; ticks = []
    for s in sets:
        rr = [r for r in PAIRS if r['set'] == s]
        for w, col in (('poor', COL['poor']), ('poorNEG', COL['neg']), ('rich', COL['rich'])):
            v = np.array([fnum(r[f'{nm}_{w}']) for r in rr]); v = v[np.isfinite(v)]
            if len(v) > 2:
                vp = ax.violinplot([np.log10(v)], positions=[pos], widths=0.8, showmedians=True)
                for b in vp['bodies']: b.set_facecolor(col); b.set_alpha(0.7)
                for kk in ('cmedians', 'cmins', 'cmaxes', 'cbars'): vp[kk].set_color('k'); vp[kk].set_linewidth(0.6)
            pos += 1
        ticks.append((pos - 2, names[s])); pos += 0.8
    ax.set_xticks([t[0] for t in ticks]); ax.set_xticklabels([t[1] for t in ticks], rotation=30, ha='right', fontsize=6)
    ax.set_ylabel(f'log10 median length per locus, {lab} (bp)'); ax.set_title(lab, fontsize=8)
    if mi == 0: ax.legend(handles=[Patch(color=COL['poor'], label='E-poor locus (0 E copies)'), Patch(color=COL['neg'], label='NEG- same E-poor locus + random E breaks'), Patch(color=COL['rich'], label='E-rich locus (>= 3 E copies)')], fontsize=6, loc='upper right', frameon=False)
# forest of EXCESS
ax = fig.add_axes([0.24, 0.07, 0.50, 0.33]); y = 0; yt = []
for s in sets:
    for nm, mlab in (('median tract bp (nonE-adjacent)', 'nonE-adjacent'), ('median tract bp (all tracts)', 'all tracts'), ('median substrate bp', 'substrate')):
        for con, col in (('REAL rich-poor', COL['rich']), ('NEG- random E in poor - poor', COL['neg']), ('EXCESS rich - poorNEG', '#3B3B3B')):
            r = [x for x in SUMM if x['set'] == s and x['group'] == 'all' and x['metric'] == nm and x['contrast'] == con]
            if not r: continue
            r = r[0]; ax.errorbar(r['median_diff_bp'], y, xerr=[[r['median_diff_bp'] - r['ci95_lo']], [r['ci95_hi'] - r['median_diff_bp']]], fmt='o', color=col, ms=3, lw=0.8)
            y += 1
        yt.append((y - 2, f'{names[s]}: {mlab}')); y += 0.6
ax.axvline(0, color='k', lw=0.5); ax.set_yticks([t[0] for t in yt]); ax.set_yticklabels([t[1] for t in yt], fontsize=5.5); ax.invert_yaxis()
ax.set_xlabel('paired difference of median tract length (bp), median and bootstrap 95 % CI')
ax.legend(handles=[Line2D([], [], marker='o', ls='', color=COL['rich'], label='REAL: E-rich minus E-poor'), Line2D([], [], marker='o', ls='', color=COL['neg'], label='NEG-: E-poor + random E minus E-poor'),
                   Line2D([], [], marker='o', ls='', color='#3B3B3B', label='EXCESS: E-rich minus E-poor + random E')], fontsize=6, loc='upper left', bbox_to_anchor=(1.01, 1.0), frameon=False)
plot.provenance(fig, prov); fig.savefig(f'{R}/fig2_architecture.png', dpi=plot.DPI); fig.savefig(f'{R}/fig2_architecture.pdf'); plt.close(fig)
print('figures done', flush=True)
