"""p3_09b_window_control.py (2026-11-17, pattern 3): control and summaries for the window homology of p3_09.
CONTROL: are the spacer windows found in other spacers because the spacers are related, or because the windows are pieces of
dispersed repeats that any 10-kb stretch of the genome would also hit? For 8 reference loci (4 per genome, spread over subfamilies)
every 200-bp window is aligned (same test, same threshold) in 60 random 10-kb regions of each genome (seed 17; no N; outside the
architecture loci +- 20 kb). Output window_control.tsv (per reference and genome: share of windows found per random region, mean and
maximum) next to the share found per real spacer.
FILTER: windows with a 30-bp stretch >= 90 % made of two bases ((GT)n-like) are flagged (window_flags.tsv) and left out here.
Filtered tables: backbone_by_reference_filtered.tsv, pair_window_sharing_filtered.tsv.
SUMMARIES: backbone_windows_best_reference.tsv (the reference locus per genome with most windows found in >= 75 % of the loci:
its windows with shares per subfamily); spacer_end_homology.tsv (is the FIRST / LAST window of a spacer found at the start / end of
the other spacers: within 400 bp of the same end, same strand).   usage: p3_09b_window_control.py"""
import sys, os, re
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from p3_common import *
W = 200; THR = None
for l in open(f'{OUT}/log_p3_09.txt'):
    if 'threshold =' in l: THR = float(l.strip().split('threshold =')[1])
cons = read_fa(f'{OUT}/spacer_consensus.fa'); LF = [r for r in rd(f'{OUT}/locus_forms.tsv') if r['main_form'] == '1' and r['status'] == 'ok' and int(r['n_units']) >= 3]
info = {f"{r['locus']}|F1": r for r in LF}; names = list(info); WP = rd(f'{OUT}/window_presence.tsv'); H = rd(f'{OUT}/window_hits.tsv')
# FILTER (added after reading the first result): the windows found in >= 90 % of the loci were GT-rich, (GT)n-like stretches, which
# any spacer with such a stretch matches. A window is flagged when some 30-bp stretch of it is >= 90 % made of two bases; flagged
# windows are left out of everything below (window_flags.tsv keeps them).
def two_base_run(w, k=30, thr=0.9):
    best = 0.0
    for i in range(0, len(w) - k + 1, 3):
        c = collections.Counter(w[i:i + k]).most_common(2); best = max(best, sum(v for _, v in c) / k)
    return best
FLG = {}
for d in WP:
    v = two_base_run(cons[d['ref']][int(d['window_start']):int(d['window_start']) + W]); FLG[(d['ref'], d['window_start'])] = v
wr(f'{OUT}/window_flags.tsv', [dict(ref=k[0], window_start=k[1], max_two_base_share_in_30bp=round(v, 3), flagged=int(v >= 0.9)) for k, v in FLG.items()])
nall = len(WP); WP = [d for d in WP if FLG[(d['ref'], d['window_start'])] < 0.9]; H = [h for h in H if FLG[(h['ref'], h['window_start'])] < 0.9]
print('windows', nall, 'kept after the two-base filter', len(WP), flush=True)
nG = {G: sum(1 for n in names if info[n]['genome'] == G) for G in GEN}; BB = []; byref = collections.defaultdict(list)
for d in WP: byref[d['ref']].append(d)
for n in names:
    G = info[n]['genome']; O = 'Gar' if G == 'Mac' else 'Mac'; x = byref[n]
    BB.append(dict(ref=n, genome=G, chrom=info[n]['chrom'], subfamily=info[n]['subfamily'], windows=len(x), windows_in_90pct_own_genome=sum(1 for d in x if float(d[f'share_{G}']) >= 0.9), windows_in_75pct_own_genome=sum(1 for d in x if float(d[f'share_{G}']) >= 0.75),
                   windows_in_50pct_own_genome=sum(1 for d in x if float(d[f'share_{G}']) >= 0.5), windows_in_no_other_locus_own_genome=sum(1 for d in x if d[f'found_{G}'] == '0'), windows_in_50pct_other_genome=sum(1 for d in x if float(d[f'share_{O}']) >= 0.5),
                   windows_in_any_locus_other_genome=sum(1 for d in x if d[f'found_{O}'] != '0'), most_shared_windows=';'.join(f"{d['window_start']}:{d[f'share_{G}']}" for d in sorted(x, key=lambda d: -float(d[f'share_{G}']))[:6])))
wr(f'{OUT}/backbone_by_reference_filtered.tsv', BB)
PSF = []; hh = collections.defaultdict(list)
for h in H:
    if h['found'] == '1': hh[(h['ref'], h['target'])].append(h)
from scipy.stats import spearmanr
for n in names:
    for m in names:
        if m == n or not byref[n]: continue
        f = hh[(n, m)]; rho = ''
        if len(f) >= 5:
            st = collections.Counter(r['strand'] for r in f).most_common(1)[0][0]; g = [r for r in f if r['strand'] == st]
            if len(g) >= 5 and len({r['target_pos'] for r in g}) > 1: rho = round(float(spearmanr([int(r['window_start']) for r in g], [int(r['target_pos']) for r in g])[0]) * (1 if st == '+' else -1), 3)
        PSF.append(dict(ref=n, ref_genome=info[n]['genome'], ref_chrom=info[n]['chrom'], ref_subfamily=info[n]['subfamily'], target=m, target_genome=info[m]['genome'], target_chrom=info[m]['chrom'], target_subfamily=info[m]['subfamily'], windows=len(byref[n]), found=len(f),
                        share=round(len(f) / len(byref[n]), 3), identity_median=round(float(np.median([float(r['identity']) for r in f])), 4) if f else '', minus_strand=sum(1 for r in f if r['strand'] == '-'), order_spearman_signed=rho))
wr(f'{OUT}/pair_window_sharing_filtered.tsv', PSF)
for G in GEN:
    x = [b for b in BB if b['genome'] == G]; print(G, 'filtered, per reference locus: windows', np.median([b['windows'] for b in x]), '| in >= 90 % of own genome: median', np.median([b['windows_in_90pct_own_genome'] for b in x]), 'max', max(b['windows_in_90pct_own_genome'] for b in x),
          '| >= 75 %: median', np.median([b['windows_in_75pct_own_genome'] for b in x]), 'max', max(b['windows_in_75pct_own_genome'] for b in x), '| >= 50 %: median', np.median([b['windows_in_50pct_own_genome'] for b in x]), '| in none: median', np.median([b['windows_in_no_other_locus_own_genome'] for b in x]), flush=True)
    for T in GEN:
        y = [q for q in PSF if q['ref_genome'] == G and q['target_genome'] == T]; z = [q for q in y if q['order_spearman_signed'] != '']
        print('   ', G, '->', T, 'pairs', len(y), 'share of windows found: median %.3f' % np.median([q['share'] for q in y]), 'identity of found windows: median %.3f' % np.nanmedian([q['identity_median'] if q['identity_median'] != '' else np.nan for q in y]),
              '| order kept (|rho| >= 0.8) in', sum(1 for q in z if abs(q['order_spearman_signed']) >= 0.8), 'of', len(z), 'pairs with >= 5 found; same orientation (rho > 0) in', sum(1 for q in z if q['order_spearman_signed'] > 0), flush=True)
    sub = collections.defaultdict(list)
    for q in PSF:
        if q['ref_genome'] == G and q['target_genome'] == G: sub[(q['ref_subfamily'].split('.', 1)[-1] if 'Sat03.' in q['ref_subfamily'] else q['ref_subfamily'], q['target_subfamily'].split('.', 1)[-1] if 'Sat03.' in q['target_subfamily'] else q['target_subfamily'])].append(q['share'])
    print('    share by subfamily of reference -> target:', '; '.join(f'{a}->{b} {np.median(v):.2f} (n {len(v)})' for (a, b), v in sorted(sub.items())), flush=True)
rs = random.Random(17); regs = {}
for G in GEN:
    fx = Fasta(FA(G)); loci = collections.defaultdict(list); out = []
    for r in rd(f'{ARCH}/loci.tsv'):
        if r['genome'] == G: loci[r['chrom']].append((int(r['start0']) - 20000, int(r['end']) + 20000))
    chroms = [(c, v[0]) for c, v in fx.idx.items()]
    while len(out) < 60:
        c, ln = rs.choice(chroms); a = rs.randrange(0, ln - 10000)
        if any(a < e and a + 10000 > s for s, e in loci[c]): continue
        s = fx.get(c, a, a + 10000)
        if 'N' in s: continue
        out.append(s)
    regs[G] = out
refs = []
for G in GEN:
    x = [n for n in names if info[n]['genome'] == G]; subs = collections.defaultdict(list)
    for n in x: subs[info[n]['subfamily']].append(n)
    pick = [v[0] for k, v in sorted(subs.items(), key=lambda kv: -len(kv[1]))][:4]
    for k, v in sorted(subs.items(), key=lambda kv: -len(kv[1])):
        for n in v[1:]:
            if len(pick) < 4: pick.append(n)
    refs += pick
CT = []
for n in refs:
    wins = [int(d['window_start']) for d in WP if d['ref'] == n]; G = info[n]['genome']
    real = collections.defaultdict(list)
    for T in GEN:
        per = collections.Counter(h['target'] for h in H if h['ref'] == n and h['target_genome'] == T and h['found'] == '1')
        real[T] = [per.get(m, 0) / len(wins) for m in names if m != n and info[m]['genome'] == T]
    for T in GEN:
        shares = []
        for t in regs[T]:
            f = 0
            for a in wins:
                w = cons[n][a:a + W]; d = min(edlib.align(x, t, mode='HW', task='distance')['editDistance'] for x in (w, rc(w)))
                f += (1 - d / W) > THR
            shares.append(f / len(wins))
        CT.append(dict(ref=n, ref_genome=G, ref_chrom=info[n]['chrom'], ref_subfamily=info[n]['subfamily'], windows=len(wins), target_genome=T, random_regions=len(shares), random_share_mean=round(float(np.mean(shares)), 4), random_share_max=round(float(max(shares)), 4),
                       random_regions_with_any_window=sum(1 for s in shares if s > 0), spacer_share_median=round(float(np.median(real[T])), 3), spacer_share_min=round(float(min(real[T])), 3), spacer_share_max=round(float(max(real[T])), 3)))
        print(CT[-1], flush=True)
wr(f'{OUT}/window_control.tsv', CT)
# best reference per genome
BR = []
for G in GEN:
    b = max([x for x in BB if x['genome'] == G], key=lambda x: (int(x['windows_in_75pct_own_genome']), int(x['windows_in_50pct_own_genome']))); n = b['ref']
    subs = sorted({info[m]['subfamily'] for m in names})
    for d in [d for d in WP if d['ref'] == n]:
        row = dict(genome=G, ref=n, chrom=info[n]['chrom'], subfamily=info[n]['subfamily'], window_start=d['window_start'], share_Mac=d['share_Mac'], share_Gar=d['share_Gar'], identity_median_Mac=d['identity_median_Mac'], identity_median_Gar=d['identity_median_Gar'],
                   found_Mac=d['found_Mac'], found_Gar=d['found_Gar'], RTE_body=d['RTE_body'], TE_00003409=d['TE_00003409'], insert6kb=d['insert6kb'], satellite_monomer_identity=d['satellite_monomer_identity'])
        for s in subs:
            tg = [m for m in names if m != n and info[m]['subfamily'] == s]; f = sum(1 for h in H if h['ref'] == n and h['window_start'] == d['window_start'] and h['found'] == '1' and info[h['target']]['subfamily'] == s)
            row['found_' + s] = f'{f}/{len(tg)}'
        BR.append(row)
    print(G, 'best reference', n, info[n]['chrom'], info[n]['subfamily'], 'windows', b['windows'], 'in >= 75 % of the genome', b['windows_in_75pct_own_genome'], flush=True)
wr(f'{OUT}/backbone_windows_best_reference.tsv', BR)
# spacer ends
EH = []
for n in names:
    ws = sorted(int(d['window_start']) for d in WP if d['ref'] == n)
    if not ws: continue
    for tag, a in (('first', ws[0]), ('last', ws[-1])):
        for T in GEN:
            hh = [h for h in H if h['ref'] == n and int(h['window_start']) == a and h['target_genome'] == T]; fnd = [h for h in hh if h['found'] == '1']
            same_end = [h for h in fnd if h['strand'] == '+' and ((int(h['target_pos']) <= 400 + a) if tag == 'first' else (len(cons[h['target']]) - int(h['target_pos']) - W <= 400 + (len(cons[n]) - a - W)))]
            EH.append(dict(ref=n, genome=info[n]['genome'], chrom=info[n]['chrom'], subfamily=info[n]['subfamily'], end=tag, window_start=a, target_genome=T, targets=len(hh), found_anywhere=len(fnd), found_at_same_end=len(same_end),
                           loci_same_end=';'.join(info[h['target']]['chrom'][-4:] for h in same_end)))
wr(f'{OUT}/spacer_end_homology.tsv', EH)
for G in GEN:
    for tag in ('first', 'last'):
        x = [e for e in EH if e['genome'] == G and e['end'] == tag and e['target_genome'] == G]
        print(G, tag, 'window of the spacer: found at the same end of another spacer of the genome: median', np.median([e['found_at_same_end'] for e in x]), 'of', np.median([e['targets'] for e in x]), 'loci; found anywhere: median', np.median([e['found_anywhere'] for e in x]),
              '; loci whose end window is at the same end of no other locus:', sum(1 for e in x if e['found_at_same_end'] == 0), 'of', len(x), flush=True)
