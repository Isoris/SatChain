#!/usr/bin/env python
"""p8_scan.py (2026-11-17, pattern 8 'strand switches'): strand of satellite sequence re-derived directly from the genome.

Independent of the per-array class consensus: every window of every satellite-scale locus (unit > 60 bp) of
architecture_2026-11-17/loci.tsv is aligned (edlib, infix, both strands) to the tiled representative of each family present in
the locus (circular because the target is the representative repeated). Window = unit length clamped to 100-300 bp, step = half
a window. A window is called '+' or '-' when the best family reaches MIN_ID and the two strands differ by >= MARGIN points.
Families of one locus whose representatives align to each other are put in one strand frame (frame of the dominant family).
Output: windows.tsv.gz (one row per window), locus_families.tsv. READ-ONLY on everything except the output folder.
"""
import sys, os, csv, gzip, collections, datetime
import numpy as np, edlib
csv.field_size_limit(1 << 30)
V = (os.environ.get('SATCHAIN_ROOT') or os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
ARCH = os.path.join(V, 'architecture_2026-11-17'); DEFS = os.path.join(V, 'denovo_final_2026-11-17')
FUNC = 'F:/data/fClaHyb_func_annotation_v1.0'
OUT = os.path.join(V, 'patterns_2026-11-17', 'P8_strand_switches')
MIN_ID, MARGIN, REL_ID, REL_MARGIN, MAXFAM = 70.0, 8.0, 62.0, 6.0, 5
COMP = str.maketrans('ACGTacgtNn', 'TGCAtgcaNn')
def rc(s): return s.translate(COMP)[::-1]
def log(*a): print(datetime.datetime.now().strftime('%H:%M:%S'), *a, flush=True)
def rd(p): return csv.DictReader(open(p, newline=''), delimiter='\t')
def fa_iter(path):
    n, s = None, []
    for l in open(path):
        if l[0] == '>':
            if n: yield n, ''.join(s)
            n, s = l[1:].split()[0], []
        else: s.append(l.strip())
    if n: yield n, ''.join(s)
class Fasta:
    def __init__(self, p):
        self.fh = open(p, 'rb'); self.idx = {l.split()[0]: tuple(map(int, l.split()[1:5])) for l in open(p + '.fai')}
    def get(self, c, a, b):
        L, off, lb, lby = self.idx[c]; a = max(0, a); b = min(L, b)
        if b <= a: return ''
        self.fh.seek(off + (a // lb) * lby + a % lb)
        return self.fh.read((b - a) + ((b - a) // lb + 2) * (lby - lb)).replace(b'\n', b'').replace(b'\r', b'')[:b - a].decode().upper()
def genome_fa(G): return os.path.join(FUNC, f'fClaHyb_{G}', f'fClaHyb_{G}_genome', f'fClaHyb_{G}_LG.fa')
def ident(q, t, kmax):
    r = edlib.align(q, t, mode='HW', task='distance', k=kmax)
    return 0.0 if r['editDistance'] < 0 else 100.0 * (1 - r['editDistance'] / len(q))
def circ_rel(a, b):
    """identity of representative a against circular b, both strands (shorter one as query)"""
    if len(a) > len(b): a, b = b, a
    t = (b * (2 + len(a) // len(b)))
    return ident(a, t, len(a)), ident(rc(a), t, len(a))

def main():
    os.makedirs(OUT, exist_ok=True)
    loci = [r for r in rd(os.path.join(ARCH, 'loci.tsv')) if r['unit_scale'].startswith('satellite')]
    feats = collections.defaultdict(list)
    for r in rd(os.path.join(ARCH, 'features.tsv')):
        if r['level'] == 'coarse' and r['kind'] in ('RUN_SAT', 'RUN_GENE'): feats[r['locus_id']].append(r)
    wout = gzip.open(os.path.join(OUT, 'windows.tsv.gz'), 'wt', newline=''); ww = csv.writer(wout, delimiter='\t')
    ww.writerow(['genome', 'locus_id', 'chrom', 'win_start0', 'win_end', 'best_family', 'id_fwd', 'id_rev', 'call_family_frame', 'call_locus_frame', 'n_frac'])
    fout = open(os.path.join(OUT, 'locus_families.tsv'), 'w', newline=''); fw = csv.writer(fout, delimiter='\t')
    fw.writerow(['genome', 'locus_id', 'chrom', 'family', 'run_bp', 'rep_bp', 'is_reference_family', 'id_fwd_vs_reference', 'id_rev_vs_reference', 'frame_vs_reference', 'window_bp', 'step_bp'])
    for G in ('Gar', 'Mac'):
        reps = dict(fa_iter(os.path.join(DEFS, G, 'family_representatives.fa'))); fa = Fasta(genome_fa(G)); nl = nw = 0
        for L in loci:
            if L['genome'] != G: continue
            k = L['locus_id']; c = L['chrom']; a, b = int(L['start0']), int(L['end'])
            bp = collections.Counter()
            for r in feats[k]:
                if r['sublabel'] in reps: bp[r['sublabel']] += int(r['bp'])
            fams = [f for f, _ in bp.most_common(MAXFAM)]
            if not fams: fw.writerow([G, k, c, 'none', 0, 0, 0, '', '', '.', 0, 0]); continue
            ref = fams[0]; u = len(reps[ref]); w = min(max(u, 100), 300); st = w // 2
            frame = {}
            for f in fams:
                if f == ref: frame[f] = '+'; fw.writerow([G, k, c, f, bp[f], len(reps[f]), 1, 100, '', '+', w, st]); continue
                x, y = circ_rel(reps[f].upper(), reps[ref].upper())
                frame[f] = '+' if (x >= REL_ID and x - y >= REL_MARGIN) else ('-' if (y >= REL_ID and y - x >= REL_MARGIN) else '.')
                fw.writerow([G, k, c, f, bp[f], len(reps[f]), 0, round(x, 1), round(y, 1), frame[f], w, st])
            tg = {}
            for f in fams:
                s = reps[f].upper(); t = s * (2 + w // len(s)); tg[f] = (t, rc(t))
            seq = fa.get(c, a, b); kmax = int(w * (100 - MIN_ID + 12) / 100)
            for i in range(0, max(1, len(seq) - w + 1), st):
                q = seq[i:i + w]; nN = q.count('N')
                if nN > 0.3 * len(q): ww.writerow([G, k, c, a + i, a + i + len(q), '', 0, 0, 'N', 'N', round(nN / len(q), 2)]); continue
                best = None
                for f in fams:
                    x = ident(q, tg[f][0], kmax); y = ident(q, tg[f][1], kmax)
                    if best is None or max(x, y) > max(best[1], best[2]): best = (f, x, y)
                f, x, y = best; call = '.'
                if max(x, y) >= MIN_ID and abs(x - y) >= MARGIN: call = '+' if x > y else '-'
                lc = call
                if call in '+-':
                    fr = frame[f]; lc = call if fr == '+' else ({'+': '-', '-': '+'}[call] if fr == '-' else call.replace('+', 'p').replace('-', 'm'))
                ww.writerow([G, k, c, a + i, a + i + len(q), f if max(x, y) > 0 else '', round(x, 1), round(y, 1), call, lc, round(nN / len(q), 2)]); nw += 1
            nl += 1
            if nl % 25 == 0: log(G, nl, 'loci', nw, 'windows')
        log(G, 'done', nl, 'loci', nw, 'windows')
    wout.close(); fout.close()
main()
