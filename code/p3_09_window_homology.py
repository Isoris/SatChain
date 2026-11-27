"""p3_09_window_homology.py (2026-11-17, pattern 3): SENSITIVE presence / absence between spacers, without seeds.
Why: spacers of different loci are 19-27 % apart where they align, so chains of exact 13-mers (p3_03) break and under-count what is
shared. Here every spacer is cut into 200-bp windows (step 200; windows with >= 30 % low-complexity bases are skipped) and every
window is aligned as an infix (edlib, both strands) of every other spacer consensus (main forms with >= 3 units, both genomes).
Identity = 1 - edit distance / 200. NULL: the same window with its bases shuffled, in the same target; a window is FOUND when its
identity is above the 99.9th percentile of all shuffled-window identities (printed; one threshold for the whole run).
Outputs:
  window_hits.tsv            every window x target with identity, strand, place in the target, shuffled identity, found 0/1
  window_presence.tsv        per window: loci of each genome where it is found, median identity there, label in the earlier references
  pair_window_sharing.tsv    per ordered pair of loci: share of the windows of locus i found in locus j, median identity of the found
                             windows, order kept (Spearman of window order vs place in the target among found windows) and strand
  backbone_by_reference.tsv  per reference locus: how many of its windows are found in >= 90 % of the other loci of its genome,
                             of the other genome, and their bp
usage: p3_09_window_homology.py"""
import sys, os, re
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from p3_common import *
from scipy.stats import spearmanr
W = 200
cons = read_fa(f'{OUT}/spacer_consensus.fa'); LF = [r for r in rd(f'{OUT}/locus_forms.tsv') if r['main_form'] == '1' and r['status'] == 'ok' and int(r['n_units']) >= 3]
names = [f"{r['locus']}|F1" for r in LF]; info = {f"{r['locus']}|F1": r for r in LF}
lowc = re.compile(r'(?:([ACGT]{1,3}?)\1{3,})')
def lc(s): return sum(len(m.group(0)) for m in lowc.finditer(s) if len(m.group(0)) >= 12) / len(s)
refs = {'RTE_body': list(read_fa(f'{LTR}/seq/all_full_consensus.fa').values())[0], 'TE_00003409': list(read_fa(f'{LTR}/seq/TE_00003409_library.fa').values())[0], 'insert6kb': list(read_fa(f'{LTR}/insert/insert_rep.fa').values())[0]}
mons = [load_reps('Mac')['MacSat03'], load_reps('Gar')['GarSat03']]
def best(q, t):
    out = (9999, 0, '+')
    for s, x in (('+', q), ('-', rc(q))):
        r = edlib.align(x, t, mode='HW', task='locations')
        if r['editDistance'] < out[0]: out = (r['editDistance'], r['locations'][0][0], s)
    return 1 - out[0] / len(q), out[1], out[2]
H = []; nulls = []; wins = []
for n in names:
    q = cons[n]
    for a in range(0, len(q) - W + 1, W):
        w = q[a:a + W]
        if 'N' in w or lc(w) >= 0.3: continue
        wins.append((n, a, w))
print('loci', len(names), 'windows', len(wins), flush=True)
for k, (n, a, w) in enumerate(wins):
    sh = shuffle_seq(w, k)
    for m in names:
        if m == n: continue
        idn, pos, s = best(w, cons[m]); nu = 1 - edlib.align(sh, cons[m], mode='HW', task='distance')['editDistance'] / W; nulls.append(nu)
        H.append([n, a, m, round(idn, 4), s, pos, round(nu, 4)])
    if k % 400 == 0: print('window', k, flush=True)
thr = float(np.quantile(nulls, 0.999)); print(f'null: median {np.median(nulls):.3f}, 99th {np.quantile(nulls, 0.99):.3f}, 99.9th {thr:.3f}, max {max(nulls):.3f}; threshold = {thr:.3f}', flush=True)
rows = [dict(ref=h[0], ref_genome=info[h[0]]['genome'], ref_chrom=info[h[0]]['chrom'], window_start=h[1], target=h[2], target_genome=info[h[2]]['genome'], target_chrom=info[h[2]]['chrom'], identity=h[3], strand=h[4], target_pos=h[5], shuffled_identity=h[6], found=int(h[3] > thr)) for h in H]
wr(f'{OUT}/window_hits.tsv', rows)
by = collections.defaultdict(list)
for r in rows: by[(r['ref'], r['window_start'])].append(r)
nG = {G: sum(1 for n in names if info[n]['genome'] == G) for G in GEN}; WP = []
for (n, a, w) in wins:
    x = by[(n, a)]; G = info[n]['genome']; d = dict(ref=n, genome=G, chrom=info[n]['chrom'], subfamily=info[n]['subfamily'], window_start=a)
    for T in GEN:
        f = [r for r in x if r['target_genome'] == T and r['found']]; tot = nG[T] - (1 if T == G else 0)
        d[f'found_{T}'] = len(f); d[f'of_{T}'] = tot; d[f'share_{T}'] = round(len(f) / max(1, tot), 3); d[f'identity_median_{T}'] = round(float(np.median([r['identity'] for r in f])), 4) if f else ''
        d[f'minus_strand_{T}'] = sum(1 for r in f if r['strand'] == '-')
    for nm, ref in refs.items():
        idn, pos, s = best(w, ref); d[nm] = f'{pos + 1}{s}:{idn:.2f}' if idn > thr else ''
    d['satellite_monomer_identity'] = round(max(1 - min(edlib.align(t, m + m, mode='HW', task='distance')['editDistance'] for t in (w, rc(w))) / W for m in mons), 3)
    WP.append(d)
wr(f'{OUT}/window_presence.tsv', WP)
PS = []
for n in names:
    wn = [(a) for (m, a, w) in wins if m == n]
    for m in names:
        if m == n: continue
        f = [r for a in wn for r in by[(n, a)] if r['target'] == m and r['found']]; rho = ''
        if len(f) >= 5:
            st = collections.Counter(r['strand'] for r in f).most_common(1)[0][0]; g = [r for r in f if r['strand'] == st]
            if len(g) >= 5: rho = round(float(spearmanr([r['window_start'] for r in g], [r['target_pos'] for r in g])[0]) * (1 if st == '+' else -1), 3) if len({r['target_pos'] for r in g}) > 1 else ''
        PS.append(dict(ref=n, ref_genome=info[n]['genome'], ref_chrom=info[n]['chrom'], ref_subfamily=info[n]['subfamily'], target=m, target_genome=info[m]['genome'], target_chrom=info[m]['chrom'], target_subfamily=info[m]['subfamily'],
                       windows=len(wn), found=len(f), share=round(len(f) / max(1, len(wn)), 3), identity_median=round(float(np.median([r['identity'] for r in f])), 4) if f else '', minus_strand=sum(1 for r in f if r['strand'] == '-'),
                       order_spearman_signed=rho))
wr(f'{OUT}/pair_window_sharing.tsv', PS)
BB = []
for n in names:
    G = info[n]['genome']; O = 'Gar' if G == 'Mac' else 'Mac'; x = [d for d in WP if d['ref'] == n]
    BB.append(dict(ref=n, genome=G, chrom=info[n]['chrom'], subfamily=info[n]['subfamily'], windows=len(x), spacer_bp=len(cons[n]),
                   windows_in_90pct_own_genome=sum(1 for d in x if d[f'share_{G}'] >= 0.9), windows_in_50pct_own_genome=sum(1 for d in x if d[f'share_{G}'] >= 0.5), windows_in_no_other_locus_own_genome=sum(1 for d in x if d[f'found_{G}'] == 0),
                   windows_in_90pct_other_genome=sum(1 for d in x if d[f'share_{O}'] >= 0.9), windows_in_50pct_other_genome=sum(1 for d in x if d[f'share_{O}'] >= 0.5), windows_in_any_locus_other_genome=sum(1 for d in x if d[f'found_{O}'] > 0),
                   backbone_windows=';'.join(f"{d['window_start']}" + (f"[RTE {d['RTE_body']}]" if d['RTE_body'] else '') for d in x if d[f'share_{G}'] >= 0.9)))
wr(f'{OUT}/backbone_by_reference.tsv', BB)
for G in GEN:
    x = [b for b in BB if b['genome'] == G]; print(G, 'per reference locus: windows', int(np.median([b['windows'] for b in x])), '| in >= 90 % of own-genome loci: median', np.median([b['windows_in_90pct_own_genome'] for b in x]), 'max', max(b['windows_in_90pct_own_genome'] for b in x),
          '| in >= 50 %: median', np.median([b['windows_in_50pct_own_genome'] for b in x]), '| in none: median', np.median([b['windows_in_no_other_locus_own_genome'] for b in x]), '| found in any locus of the other genome: median', np.median([b['windows_in_any_locus_other_genome'] for b in x]), flush=True)
    for T in GEN:
        y = [p for p in PS if p['ref_genome'] == G and p['target_genome'] == T]; print('   ', G, '->', T, 'pairs', len(y), 'share of windows found: median %.2f' % np.median([p['share'] for p in y]), 'identity of found windows: median %.3f' % np.nanmedian([p['identity_median'] if p['identity_median'] != '' else np.nan for p in y]),
                                                                                         'order kept (|rho| >= 0.8) in', sum(1 for p in y if p['order_spearman_signed'] != '' and abs(p['order_spearman_signed']) >= 0.8), 'of', sum(1 for p in y if p['order_spearman_signed'] != ''), flush=True)
