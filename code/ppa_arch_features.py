#!/usr/bin/env python3
"""ppa_arch_features.py (pre-production audit G3, 2026-11-21): sequence-architecture FEATURES of every tandem-repeat run of the SatChain v4.9
catalogue (run/cat59/59_catalogue_<G>.tsv), of the local components of heterogeneous runs, and of the independent-detector stretches that
have no catalogue run (extras/underdetected_2026-11-20/missed_stretches.tsv). READ-ONLY on all pipeline inputs; writes only to
run/preproduction_audit_2026-11-21/architecture/work/. Classification is done by ppa_arch_classify.py on these tables.

Features (all measured on the genome sequence of the run unless stated):
  prim_motif, prim_frac    best canonical 1-6 bp motif and the share of the run in its tracts (tract = s[i]==s[i+p] over >= max(12,4p) bp,
                           exactly the 03c_architecture.py definition; vectorised here; N bases never extend a tract)
  prim_win_med             median over 100-bp windows of the share of the window in tracts of the run's best motif
  prim_lag_med, prim_lag_p lenient dominance: per 100-bp window the largest share of positions with s[i]==s[i+p] over p = 1-6
                           (random sequence ~0.25-0.35, a pure (motif)n 1.0); median over windows and the most frequent best p
  prim_win_dom             share of 100-bp windows with >= 50 % in tracts of their own best motif (any motif)
  unit_tract_frac          (units 7-9 bp only) share of the run in tracts of period = unit_bp (the unit itself as a microsatellite motif)
  H2_100, H2_500           median dinucleotide entropy of 100- / 500-bp windows (03c med_H)
  copy_id_med, copy_n,     step-03 copies (03_monomer_copies.tsv of the run's array; copy midpoint inside the run): median
  copy_class_match         best_alignment_identity to the class consensus, number, share with monomer_class == run dominant_class
  adj_id_med               adjacent-copy identity on the genome: up to 30 evenly spaced positions x; copy s[x:x+u] aligned (edlib infix)
                           to s[x+u-d : x+2u+d], d = max(3, u/10); identity = 100 (1 - edits/u)
  blocks / interruptions   03c block rule on the best motif (tracts joined over <= 40 bp, blocks >= 300 bp, 5-40 bp interruptions,
                           clusters at >= 80 % identity); recur_max = largest interruption cluster, int_per_kb = interruptions per kb of block.
                           Deviation: a block with > 400 interruptions is clustered on 400 evenly spaced interruptions (recur_max scaled back)
  E_copies, E_max, E_n     compound_scan_v3 element copies (status 'element') inside the run: copies, copies of the most frequent element,
                           distinct elements; v3_compound / v3_interrupted / v3_plain = share of the run in v3 blocks of that class
  te_frac, te_embedded     EDTA TEanno (all TE features except repeat_region, target_site_duplication, repeat_fragment) share of the run;
                           embedded = one TE feature covers the run and extends >= 200 bp beyond both ends
  seeds_short              detector seeds (run/detector_seeds_2026-11-21/seeds_<G>.tsv) overlapping the run with unit_bp < 0.9 x run unit_bp
Components: each 100-bp window is labelled by its best motif when >= 50 % of it lies in that motif's tracts, else 'X' (non-primitive);
  labels are smoothed (5-window majority) and segments < 300 bp absorbed into the preceding segment; a run is heterogeneous when >= 2 labels
  each hold >= max(300 bp, 20 % of the run); its segments are then written as components (scope=component) with the same features.
usage: python -E -P ppa_arch_features.py [Gar|Mac ...]    (no arguments = both genomes)"""
import sys, os, csv, gzip, math, bisect, collections, array, time, importlib.util
import numpy as np
import edlib
csv.field_size_limit(1 << 30)
V = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18'
OUT = V + '/run/preproduction_audit_2026-11-21/architecture/work'
GEN = 'F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_{G}/fClaHyb_{G}_genome/fClaHyb_{G}_LG.fa'
TEG = 'F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_{G}/fClaHyb_{G}_repeats_EDTA/fClaHyb_{G}.TEanno.sorted.gff3.gz'
spec = importlib.util.spec_from_file_location('c03', 'F:/data/SatChain_classify/satchain/03c_architecture.py')
C = importlib.util.module_from_spec(spec); spec.loader.exec_module(C)          # 03c definitions (H2, med_H, canon, gid, merge), unmodified
LONG, MINBLOCK, CAPINT = 40, 300, 400
TE_SKIP = {'repeat_region', 'target_site_duplication', 'repeat_fragment'}
COLS = ['genome', 'scope', 'item_id', 'run_id', 'array_id', 'chrom', 'start0', 'end', 'bp', 'source', 'unit_bp', 'dominant_class', 'family',
        'gene_flag', 'unit_content_rule', 'sequence_origin', 'hor_label', 'tier', 'unit_te_frac', 'detector_class', 'detector_adj_id',
        'prim_motif', 'prim_frac', 'prim_win_med', 'prim_lag_med', 'prim_lag_p', 'prim_win_dom', 'unit_tract_frac', 'H2_100', 'H2_500', 'copy_n', 'copy_id_med',
        'copy_class_match', 'adj_id_med', 'adj_n', 'blocks', 'block_bp', 'int_per_kb', 'recur_clusters', 'recur_max', 'E_copies', 'E_max', 'E_n',
        'E_top', 'v3_compound', 'v3_interrupted', 'v3_plain', 'te_frac', 'te_embedded', 'te_top', 'seeds_short', 'seeds_short_bp',
        'heterogeneous', 'n_components', 'component_labels', 'window_labels']
_canon = {}


def canon(m):
    c = _canon.get(m)
    if c is None: c = _canon[m] = C.canon(m)
    return c


def tracts(s, periods=range(1, 7)):
    """03c tract rule, vectorised: maximal runs of s[i]==s[i+p] with length (incl. p) >= max(12, 4p) -> {canonical primitive motif: [(a, e)]}"""
    b = np.frombuffer(s.encode(), dtype=np.uint8); L = len(b); out = collections.defaultdict(list)
    for p in periods:
        if L <= p: continue
        mn = max(12, 4 * p)
        eq = (b[:-p] == b[p:]) & (b[:-p] != 78)
        d = np.diff(np.concatenate(([0], eq.view(np.int8), [0])))
        st = np.nonzero(d == 1)[0]; en = np.nonzero(d == -1)[0]
        keep = (en - st + p) >= mn
        for i, j in zip(st[keep].tolist(), en[keep].tolist()):
            m = s[i:i + p]
            if len(set(m)) > 1 or p == 1:
                fp = min(q for q in range(1, p + 1) if p % q == 0 and m[:q] * (p // q) == m)
                if p > 6 and fp <= 6: continue        # unit-period scan: only the unit itself
                out[canon(m[:fp])].append((i, j + p))
    return out


def cover(L, iv):
    a = np.zeros(L + 1, dtype=np.int32)
    for s, e in iv: a[s] += 1; a[min(e, L)] -= 1
    return np.cumsum(a[:L]) > 0


def win_share(mask, w=100):
    n = len(mask) // w
    if n == 0: return np.array([mask.mean()]) if len(mask) else np.array([0.0])
    return mask[:n * w].reshape(n, w).mean(1)


def adj_identity(s, u, n=30):
    L = len(s)
    if u <= 0 or L < 2 * u + 2: return float('nan'), 0
    d = max(3, u // 10); xs = np.linspace(0, L - 2 * u - 1, num=min(n, max(1, (L - 2 * u) // max(u, 1)))).astype(int)
    v = []
    for x in xs.tolist():
        a = s[x:x + u]; b = s[max(0, x + u - d): x + 2 * u + d]
        if 'N' in a or len(a) < u: continue
        v.append(100.0 * (1 - edlib.align(a, b, mode='HW')['editDistance'] / u))
    return (round(float(np.median(v)), 1) if v else float('nan')), len(v)


def block_feats(s, iv):
    bl = []
    for t in C.merge(iv):
        if bl and t[0] - bl[-1][-1][1] <= LONG: bl[-1].append(t)
        else: bl.append([t])
    nb = bbp = nint = 0; ncl = 0; big = 0
    for b in bl:
        a, e = b[0][0], b[-1][1]
        if e - a < MINBLOCK: continue
        ints = [s[x[1]:y[0]] for x, y in zip(b, b[1:]) if 5 <= y[0] - x[1] <= LONG]
        nb += 1; bbp += e - a; nint += len(ints)
        sc = 1.0
        if len(ints) > CAPINT:
            idx = np.linspace(0, len(ints) - 1, CAPINT).astype(int); sc = len(ints) / CAPINT; ints = [ints[i] for i in idx]
        cl = C.clusters(ints) if len(ints) >= 2 else []
        ncl += len(cl); big = max(big, int(round(max((len(c) for c in cl), default=0) * sc)))
    return nb, bbp, round(1000 * nint / bbp, 2) if bbp else 0.0, ncl, big


class Iv:
    """sorted intervals per chrom with payload; overlap queries"""
    def __init__(self): self.d = collections.defaultdict(list)
    def add(self, c, s, e, x=None): self.d[c].append((s, e, x))
    def done(self):
        self.st = {}; self.mx = {}
        for c, v in self.d.items():
            v.sort(); self.st[c] = [x[0] for x in v]
            m = 0; mx = []
            for x in v: m = max(m, x[1]); mx.append(m)
            self.mx[c] = mx
        return self
    def q(self, c, s, e):
        v = self.d.get(c)
        if not v: return []
        j = bisect.bisect_left(self.st[c], e); out = []
        i = j - 1
        while i >= 0 and self.mx[c][i] > s:
            if v[i][1] > s: out.append(v[i])
            i -= 1
        return out


def ovbp(hits, s, e):
    return sum(b - a for a, b in C.merge([[max(s, h[0]), min(e, h[1])] for h in hits if min(e, h[1]) > max(s, h[0])]))


def load_te(G):
    iv = Iv(); t0 = time.time()
    with gzip.open(TEG.format(G=G), 'rt') as fh:
        for l in fh:
            if l[0] == '#': continue
            f = l.split('\t', 8)
            if len(f) < 8 or f[2] in TE_SKIP: continue
            iv.add(f[0], int(f[3]) - 1, int(f[4]), f[2])
    print(G, 'TE loaded', round(time.time() - t0), 's', flush=True)
    return iv.done()


def load_v3(G):
    d = V + '/extras/compounds_v3/'
    st = {r['element']: r['status'] for r in csv.DictReader(open(d + G + '_elements.tsv'), delimiter='\t')}
    el = Iv()
    for r in csv.DictReader(open(d + G + '_element_copies.tsv'), delimiter='\t'):
        if st.get(r['element']) == 'element': el.add(r['chrom'], int(r['start0']), int(r['end']), r['element'])
    cp = Iv()
    for r in csv.DictReader(open(d + G + '_compounds.tsv'), delimiter='\t'):
        if r['class']: cp.add(r['chrom'], int(r['start0']), int(r['end']), r['class'])
    return el.done(), cp.done()


def load_seeds(G):
    iv = Iv()
    for r in csv.DictReader(open(V + '/run/detector_seeds_2026-11-21/seeds_%s.tsv' % G), delimiter='\t'):
        iv.add(r['chrom'], int(r['stretch_start']), int(r['stretch_end']), int(r['unit_bp']))
    return iv.done()


def stream_copies(G, runs):
    """copy identities per run (array('f')) and midpoints (array('i')); class matches"""
    by_arr = collections.defaultdict(list)
    for k, r in enumerate(runs): by_arr[r['array_id'].split('~')[0]].append(k)
    for a in by_arr: by_arr[a].sort(key=lambda k: runs[k]['start0'])
    ids = [array.array('f') for _ in runs]; mids = [array.array('i') for _ in runs]; match = [0] * len(runs)
    for path in (V + '/out/fClaHyb_%s_satellites/03_monomer_copies.tsv' % G, V + '/new03_%s/03_monomer_copies.tsv' % G):
        t0 = time.time(); n = 0
        with open(path, encoding='utf-8', errors='replace') as fh:
            fh.readline()
            for l in fh:
                f = l.split('\t', 23); ks = by_arr.get(f[3])
                if not ks: continue
                try: m = (int(f[6]) + int(f[7])) // 2; idn = float(f[21])
                except ValueError: continue
                for k in ks:
                    r = runs[k]
                    if r['start0'] <= m < r['end']:
                        ids[k].append(idn); mids[k].append(m); match[k] += (f[19] == r['dominant_class']); break
                n += 1
        print(G, os.path.basename(os.path.dirname(path)), n, 'copies', round(time.time() - t0), 's', flush=True)
    return ids, mids, match


def window_labels(s, tr_all, w=100):
    L = len(s); nwin = max(1, L // w)
    tops = sorted(((sum(e - b for b, e in C.merge(v)), m) for m, v in tr_all.items()), reverse=True)[:8]
    if not tops: return ['X'] * nwin, {}
    sh = {m: win_share(cover(L, tr_all[m]), w) for _, m in tops}
    M = np.vstack([sh[m] for _, m in tops]); best = M.argmax(0); val = M.max(0)
    lab = [tops[b][1] if v >= 0.5 else 'X' for b, v in zip(best.tolist(), val.tolist())]
    if len(lab) >= 5:                                                     # 5-window majority smoothing
        sm = []
        for i in range(len(lab)):
            c = collections.Counter(lab[max(0, i - 2): i + 3]).most_common(1)[0]
            sm.append(c[0] if c[1] >= 3 else lab[i])
        lab = sm
    return lab, sh


def segments(lab, w=100, L=None):
    seg = []
    for i, x in enumerate(lab):
        if seg and seg[-1][0] == x: seg[-1][2] = (i + 1) * w
        else: seg.append([x, i * w, (i + 1) * w])
    ch = True
    while ch and len(seg) > 1:                                            # absorb segments < 300 bp
        ch = False
        for i, sg in enumerate(seg):
            if sg[2] - sg[1] < 300:
                j = i - 1 if i > 0 else i + 1
                seg[j][1] = min(seg[j][1], sg[1]); seg[j][2] = max(seg[j][2], sg[2]); seg.pop(i); ch = True; break
        mg = []
        for sg in seg:
            if mg and mg[-1][0] == sg[0]: mg[-1][2] = sg[2]
            else: mg.append(sg)
        seg = mg
    if L is not None and seg: seg[-1][2] = L
    return seg


def feats(s, X0, chrom, unit, ids, mids, te, el, cp, seeds, tr_all=None):
    L = len(s); f = {}
    tr = tr_all if tr_all is not None else tracts(s)
    cov = {m: sum(e - b for b, e in C.merge(v)) for m, v in tr.items()}
    mot = max(cov, key=cov.get) if cov else ''
    f['prim_motif'] = mot or 'none'; f['prim_frac'] = round(cov.get(mot, 0) / L, 3) if L else 0
    mask = cover(L, tr[mot]) if mot else np.zeros(L, bool)
    f['prim_win_med'] = round(float(np.median(win_share(mask))), 3)
    b = np.frombuffer(s.encode(), dtype=np.uint8); best = None
    for p in range(1, 7):
        if L <= p + 1: break
        eq = np.concatenate(((b[:-p] == b[p:]) & (b[:-p] != 78), np.zeros(p, bool)))
        ws = win_share(eq)
        best = ws[None, :] if best is None else np.vstack([best, ws])
    if best is not None:
        f['prim_lag_med'] = round(float(np.median(best.max(0))), 3)
        f['prim_lag_p'] = int(collections.Counter((best.argmax(0) + 1).tolist()).most_common(1)[0][0])
    else: f['prim_lag_med'] = 'NA'; f['prim_lag_p'] = 'NA'
    if tr:
        M = np.vstack([win_share(cover(L, tr[m])) for m in sorted(cov, key=cov.get, reverse=True)[:8]])
        f['prim_win_dom'] = round(float((M.max(0) >= 0.5).mean()), 3)
    else: f['prim_win_dom'] = 0.0
    if 7 <= round(unit) <= 9:
        tu = tracts(s, [int(round(unit))]); f['unit_tract_frac'] = round(max((sum(e - b for b, e in C.merge(v)) for v in tu.values()), default=0) / L, 3)
    else: f['unit_tract_frac'] = 'NA'
    f['H2_100'] = C.med_H(s, 100); f['H2_500'] = C.med_H(s, 500)
    if ids is not None and len(ids):
        f['copy_n'] = len(ids); f['copy_id_med'] = round(float(np.median(np.frombuffer(ids, dtype=np.float32))), 1)
    else: f['copy_n'] = 0; f['copy_id_med'] = 'NA'
    a, n = adj_identity(s, int(round(unit))); f['adj_id_med'] = a if a == a else 'NA'; f['adj_n'] = n
    nb, bbp, ipk, ncl, big = block_feats(s, tr[mot]) if mot else (0, 0, 0.0, 0, 0)
    f.update(blocks=nb, block_bp=bbp, int_per_kb=ipk, recur_clusters=ncl, recur_max=big)
    X1 = X0 + L
    eh = [h for h in el.q(chrom, X0, X1) if h[0] >= X0 and h[1] <= X1]
    c = collections.Counter(h[2] for h in eh)
    f['E_copies'] = len(eh); f['E_max'] = max(c.values(), default=0); f['E_n'] = len(c)
    f['E_top'] = ','.join('%s:%d' % (k.split('_')[-1], v) for k, v in c.most_common(3)) or 'none'
    ch = cp.q(chrom, X0, X1)
    for k, lab in (('v3_compound', 'compound'), ('v3_interrupted', 'interrupted (motif)n'), ('v3_plain', 'plain (motif)n')):
        f[k] = round(ovbp([h for h in ch if h[2] == lab], X0, X1) / L, 3)
    th = te.q(chrom, X0, X1)
    f['te_frac'] = round(ovbp(th, X0, X1) / L, 3)
    f['te_embedded'] = 'yes' if any(h[0] <= X0 - 200 and h[1] >= X1 + 200 for h in th) else 'no'
    tc = collections.Counter()
    for h in th: tc[h[2]] += min(X1, h[1]) - max(X0, h[0])
    f['te_top'] = tc.most_common(1)[0][0] if tc else 'none'
    sh = [h for h in seeds.q(chrom, X0, X1) if h[2] < 0.9 * unit] if seeds is not None else []
    f['seeds_short'] = len(sh); f['seeds_short_bp'] = ovbp(sh, X0, X1)
    return f


def main():
    Gs = [g for g in sys.argv[1:] if g in ('Gar', 'Mac')] or ['Gar', 'Mac']
    os.makedirs(OUT, exist_ok=True)
    for G in Gs:
        t0 = time.time()
        fa = C.Fai(GEN.format(G=G)); te = load_te(G); el, cp = load_v3(G); seeds = load_seeds(G)
        runs = []
        for r in csv.DictReader(open(V + '/run/cat59/59_catalogue_%s.tsv' % G), delimiter='\t'):
            r['start0'] = int(r['start0']); r['end'] = int(r['end']); runs.append(r)
        ids, mids, match = stream_copies(G, runs)
        w = csv.writer(open(OUT + '/features_%s.tsv' % G, 'w', newline=''), delimiter='\t', lineterminator='\n'); w.writerow(COLS)
        for k, r in enumerate(runs):
            s = fa.get(r['chrom'], r['start0'], r['end']); unit = float(r['unit_bp'] or 0)
            if not s: continue
            tr = tracts(s); lab, _ = window_labels(s, tr); seg = segments(lab, L=len(s))
            tot = collections.Counter()
            for sg in seg: tot[sg[0]] += sg[2] - sg[1]
            big = [x for x, b in tot.items() if b >= max(300, 0.2 * len(s))]
            het = len(big) >= 2 and len(seg) >= 2
            f = feats(s, r['start0'], r['chrom'], unit, ids[k], mids[k], te, el, cp, seeds, tr)
            base = dict(genome=G, run_id=r['run_id'], array_id=r['array_id'], chrom=r['chrom'], source=r['source'], unit_bp=r['unit_bp'],
                        dominant_class=r['dominant_class'], family=r['family'], gene_flag=r['gene_flag'], unit_content_rule=r['unit_content_rule'],
                        sequence_origin=r['sequence_origin'], hor_label=r['hor_label'], tier=r['tier'], unit_te_frac=r['unit_te_frac'],
                        detector_class='NA', detector_adj_id='NA')
            row = dict(base, scope='run', item_id=r['run_id'], start0=r['start0'], end=r['end'], bp=r['end'] - r['start0'],
                       copy_class_match=round(match[k] / len(ids[k]), 3) if len(ids[k]) else 'NA', heterogeneous='yes' if het else 'no',
                       n_components=len(seg) if het else 1, component_labels=';'.join('%s:%d-%d' % tuple(sg) for sg in seg)[:2000],
                       window_labels=''.join('.' if x == 'X' else ('m' if x == f['prim_motif'] else 'o') for x in lab)[:4000], **f)
            w.writerow([row.get(c, 'NA') for c in COLS])
            if het:
                mv = np.frombuffer(mids[k], dtype=np.int32) if len(mids[k]) else None
                iv_ = np.frombuffer(ids[k], dtype=np.float32) if len(ids[k]) else None
                for j, (lb, a, b) in enumerate(seg):
                    sub = s[a:b]; X0 = r['start0'] + a
                    ci = None
                    if mv is not None:
                        sel = (mv >= X0) & (mv < X0 + len(sub)); ci = array.array('f', iv_[sel].tolist())
                    fc = feats(sub, X0, r['chrom'], unit, ci, None, te, el, cp, seeds)
                    crow = dict(base, scope='component', item_id='%s.c%d' % (r['run_id'], j + 1), start0=X0, end=X0 + len(sub), bp=len(sub),
                                copy_class_match='NA', heterogeneous='component', n_components=len(seg), component_labels=lb, window_labels='', **fc)
                    w.writerow([crow.get(c, 'NA') for c in COLS])
            if k % 1000 == 0: print(G, 'runs', k, round(time.time() - t0), 's', flush=True)
        del ids, mids
        # independent-detector stretches without a catalogue run
        w = csv.writer(open(OUT + '/features_missed_%s.tsv' % G, 'w', newline=''), delimiter='\t', lineterminator='\n'); w.writerow(COLS)
        n = 0
        for r in csv.DictReader(open(V + '/extras/underdetected_2026-11-20/missed_stretches.tsv'), delimiter='\t'):
            if r['haplotype'] != G: continue
            X0, X1 = int(r['start']), int(r['end']); s = fa.get(r['chrom'], X0, X1)
            if not s: continue
            unit = float(r['primitive_bp'] or r['period_bp'] or 0)
            f = feats(s, X0, r['chrom'], unit, None, None, te, el, cp, None)
            row = dict(genome=G, scope='detector', item_id='%s_D%05d' % (G, n + 1), run_id='none', array_id=r['array_id'], chrom=r['chrom'],
                       start0=X0, end=X1, bp=X1 - X0, source='detector', unit_bp=int(unit), dominant_class='NA', family='NA', gene_flag='NA',
                       unit_content_rule='NA', sequence_origin='NA', hor_label='NA', tier='NA', unit_te_frac='NA', detector_class=r['unit_class'],
                       detector_adj_id=r['adj_copy_identity'], copy_class_match='NA', heterogeneous='NA', n_components=1, component_labels='',
                       window_labels='', **f)
            w.writerow([row.get(c, 'NA') for c in COLS]); n += 1
            if n % 3000 == 0: print(G, 'missed', n, round(time.time() - t0), 's', flush=True)
        print(G, 'done', round(time.time() - t0), 's', flush=True)


if __name__ == '__main__': main()
