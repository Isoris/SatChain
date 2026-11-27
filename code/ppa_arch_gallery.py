#!/usr/bin/env python3
"""ppa_arch_gallery.py (pre-production audit G3, 2026-11-21): one-page-per-case PDF gallery of representative UNRESOLVED and MIXED /
HETEROGENEOUS runs of the architecture audit (ARCHITECTURE_AUDIT.tsv), drawn from the genome sequence, the step-03 copies and the
compound-v3 elements. Read-only on inputs; writes architecture/GALLERY_unresolved_mixed.pdf and GALLERY_cases.tsv.
Selection (deterministic): per genome, the mixed_heterogeneous runs and the unresolved runs, >= 1.5 kb, one per family, longest first,
alternating classes, 5 mixed + 5 unresolved per genome (fewer when not available, filled from the other class).
usage: python -E -P ppa_arch_gallery.py"""
import sys, os, csv, collections, importlib.util
import numpy as np
import edlib
sys.path.insert(0, 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15/code')
from satutils import plot
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ppa_arch_features as F
import ppa_arch_classify as K
csv.field_size_limit(1 << 30)
A = K.A; V = K.V
SP = {'Gar': r'$\it{C.\ gariepinus}$', 'Mac': r'$\it{C.\ macrocephalus}$'}


def read_audit():
    rows = []
    with open(A + '/ARCHITECTURE_AUDIT.tsv') as fh:
        lines = (l for l in fh if not l.startswith('#') and l.strip())
        rows = list(csv.DictReader(lines, delimiter='\t'))
    return rows


def pick(rows):
    out = []
    for G in ('Gar', 'Mac'):
        pools = {}
        for c in ('mixed_heterogeneous', 'unresolved'):
            seen = set(); p = []
            for r in sorted((r for r in rows if r['genome'] == G and r['scope'] == 'run' and r['primary'] == c and int(r['bp']) >= 1500),
                            key=lambda r: -int(r['bp'])):
                if r['family'] in seen: continue
                seen.add(r['family']); p.append(r)
            pools[c] = p
        a, b = pools['mixed_heterogeneous'][:5], pools['unresolved'][:5]
        if len(a) < 5: b = pools['unresolved'][:10 - len(a)]
        if len(b) < 5: a = pools['mixed_heterogeneous'][:10 - len(b)]
        out += a + b
    return out


def copies_for(G, sel):
    want = collections.defaultdict(list)
    for r in sel: want[r['array_id'].split('~')[0]].append(r)
    res = collections.defaultdict(list)
    for path in (V + '/out/fClaHyb_%s_satellites/03_monomer_copies.tsv' % G, V + '/new03_%s/03_monomer_copies.tsv' % G):
        with open(path, encoding='utf-8', errors='replace') as fh:
            fh.readline()
            for l in fh:
                f = l.split('\t', 23); rs = want.get(f[3])
                if not rs: continue
                m = (int(f[6]) + int(f[7])) // 2
                for r in rs:
                    if int(r['start0']) <= m < int(r['end']): res[r['item_id']].append((m, float(f[21]), f[19] == r['dominant_class']))
    return res


def adj_track(s, u, step):
    xs, ys = [], []
    d = max(3, u // 10)
    for x in range(0, max(1, len(s) - 2 * u - 1), step):
        a = s[x:x + u]; b = s[max(0, x + u - d): x + 2 * u + d]
        if 'N' in a or len(a) < u: continue
        xs.append(x + u); ys.append(100.0 * (1 - edlib.align(a, b, mode='HW')['editDistance'] / u))
    return np.array(xs), np.array(ys)


def page(plt, r, s, comps, cps, el):
    from matplotlib.patches import Patch, Rectangle
    from matplotlib.lines import Line2D
    G = r['genome']; L = len(s); X0 = int(r['start0']); kb = 1000.0
    fig = plt.figure(figsize=(10, 9.5))
    fig.text(0.04, 0.965, '%s  %s  (%s)' % (r['run_id'], SP[G], G), fontsize=14, fontweight='bold', va='center')
    import textwrap
    sub = ('%s:%s-%s, %s bp | family %s | unit %s bp, step-03 class %s | %s | %s' % (r['chrom'], f"{X0:,}", f"{int(r['end']):,}", f"{L:,}",
             r['family'], r['unit_bp'], r['dominant_class'], K.LABEL.get(r['primary'], r['primary']),
             ('secondary ' + K.LABEL.get(r['secondary'], r['secondary'])) if r['secondary'] != 'none' else 'no secondary class'))
    for i, ln in enumerate(textwrap.wrap(sub, 125)): fig.text(0.04, 0.937 - 0.02 * i, ln, fontsize=10, va='center')
    gs = fig.add_gridspec(4, 1, left=0.09, right=0.97, top=0.875, bottom=0.36, hspace=0.6, height_ratios=[1.2, 0.9, 1.2, 0.55])
    tr = F.tracts(s); lab, sh = F.window_labels(s, tr)
    cov = {m: sum(e - b for b, e in F.C.merge(v)) for m, v in tr.items()}
    top = sorted(cov, key=cov.get, reverse=True)[:3]
    ax = fig.add_subplot(gs[0]); xw = (np.arange(len(F.win_share(np.zeros(L, bool)))) + 0.5) * 100 / kb
    mc = ['#E15759', '#F28E2B', '#76B7B2']
    for m, c in zip(top, mc):
        ax.plot(xw, F.win_share(F.cover(L, tr[m])), color=c, lw=1.1, label='(%s)n tract share' % m)
    b = np.frombuffer(s.encode(), dtype=np.uint8); lg = None
    for p in range(1, 7):
        eq = np.concatenate(((b[:-p] == b[p:]) & (b[:-p] != 78), np.zeros(p, bool))); w_ = F.win_share(eq)
        lg = w_ if lg is None else np.maximum(lg, w_)
    ax.plot(xw, lg, color='#3B3B3B', lw=0.8, ls=':', label='lag identity, best 1-6 bp period')
    ax.axhline(0.5, color='#999999', lw=0.6, ls='--')
    ax.set_ylim(0, 1.05); ax.set_xlim(0, L / kb); ax.set_ylabel('share of window', fontsize=11); ax.tick_params(labelsize=10)
    ax.set_title('Primitive motifs per 100-bp window', fontsize=12, loc='left'); ax.legend(fontsize=9, frameon=True, framealpha=0.85, ncol=4, loc='lower right')
    ax = fig.add_subplot(gs[1]); h = [F.C.H2(s[i:i + 100]) for i in range(0, max(1, L - 99), 100)]
    ax.plot((np.arange(len(h)) + 0.5) * 100 / kb, h, color='#4E79A7', lw=1)
    ax.set_ylim(0, 4.1); ax.set_xlim(0, L / kb); ax.set_ylabel('H2 (bits)', fontsize=11); ax.tick_params(labelsize=10)
    ax.set_title('Dinucleotide entropy, 100-bp windows (4 bits = all dinucleotides equal)', fontsize=12, loc='left')
    ax = fig.add_subplot(gs[2]); u = int(round(float(r['unit_bp'])))
    if cps:
        c = np.array(cps); m_ = c[:, 2] > 0
        ax.scatter((c[m_, 0] - X0) / kb, c[m_, 1], s=5, color='#59A14F', alpha=0.6, linewidths=0, label='step-03 copy, run class %s' % r['dominant_class'])
        ax.scatter((c[~m_, 0] - X0) / kb, c[~m_, 1], s=5, color='#B07AA1', alpha=0.6, linewidths=0, label='step-03 copy, other class')
    xs, ys = adj_track(s, u, max(u, L // 150))
    if len(xs): ax.plot(xs / kb, ys, color='#3B3B3B', lw=0.9, label='adjacent-copy identity at %d bp (genome)' % u)
    ax.axhline(65, color='#999999', lw=0.6, ls='--'); ax.axhline(80, color='#999999', lw=0.6, ls=':')
    ax.set_ylim(20, 102); ax.set_xlim(0, L / kb); ax.set_ylabel('% identity', fontsize=11); ax.tick_params(labelsize=10)
    ax.set_title('Full-unit homology along the run', fontsize=12, loc='left'); ax.legend(fontsize=9, frameon=True, framealpha=0.85, ncol=3, loc='lower right', markerscale=2.5)
    ax = fig.add_subplot(gs[3]); used = set()
    for cr in comps:
        a, e = int(cr['start0']) - X0, int(cr['end']) - X0
        ax.add_patch(Rectangle((a / kb, 0.45), (e - a) / kb, 0.5, color=K.COL[cr['primary']], lw=0)); used.add(cr['primary'])
    if not comps:
        ax.add_patch(Rectangle((0, 0.45), L / kb, 0.5, color=K.COL[r['primary']], lw=0)); used.add(r['primary'])
    for e in el: ax.plot([(e[0] - X0) / kb] * 2, [0.0, 0.4], color='#3B3B3B', lw=0.6)
    ax.set_ylim(0, 1); ax.set_xlim(0, L / kb); ax.set_yticks([]); ax.tick_params(labelsize=10)
    ax.set_xlabel('position in the run (kb from %s)' % f"{X0:,}", fontsize=11)
    ax.set_title('Components (bar, coloured by class) and compound-v3 E copies (ticks)', fontsize=12, loc='left')
    hh = [Patch(color=K.COL[c], label=K.LABEL[c]) for c in K.CLASSES if c in used] + [Line2D([], [], color='#3B3B3B', lw=0.8, label='E element copy (v3)')]
    ax.legend(handles=hh, fontsize=9, frameon=False, ncol=3, loc='upper center', bbox_to_anchor=(0.5, -0.9))
    key = ['Key',
           'Primitive dominance: tract share %s (motif %s), lenient lag identity %s, windows dominated %s.' % (r['prim_frac'], r['prim_motif'], r['prim_lag_med'], r['prim_win_dom']),
           'Full-unit homology: median copy identity %s (%s copies, %s in the run class), adjacent-copy identity %s; used %s.' % (
               r['copy_id_med'], r['copy_n'], r['copy_class_match'], r['adj_id_med'], r['hom'] or 'none'),
           'Entropy H2: %s (100 bp), %s (500 bp). E recurrence: %s v3 E copies (top %s), interruption cluster %s, %s interruptions/kb.' % (
               r['H2_100'], r['H2_500'], r['E_copies'], r['E_top'], r['recur_max'], r['int_per_kb']),
           'Flags: %s. TE share %s (%s). Detector seeds with a shorter unit: %s.' % (r['flags'], r['te_frac'], r['te_top'], r['seeds_short']),
           'Why: ' + r['reasons']]
    y = 0.215
    for i, t in enumerate(key):
        import textwrap
        for ln in textwrap.wrap(t, 150):
            fig.text(0.04, y, ln, fontsize=10 if i else 11, fontweight='bold' if i == 0 else 'normal', va='top'); y -= 0.021
    plot.provenance(fig, 'ppa_arch_gallery.py 2026-11-21 | genome fClaHyb_%s_LG.fa, v4.9 step-03 copies, compounds_v3, ARCHITECTURE_AUDIT.tsv' % G)
    return fig


def main():
    rows = read_audit(); sel = pick(rows)
    comps = collections.defaultdict(list)
    for r in rows:
        if r['scope'] == 'component': comps[r['run_id']].append(r)
    plt = plot.setup()
    from matplotlib.backends.backend_pdf import PdfPages
    pdf = PdfPages(A + '/GALLERY_unresolved_mixed.pdf')
    with open(A + '/GALLERY_cases.tsv', 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(['page', 'genome', 'run_id', 'family', 'bp', 'unit_bp', 'primary', 'secondary', 'reasons'])
        pg = 0
        for G in ('Gar', 'Mac'):
            sg = [r for r in sel if r['genome'] == G]
            fa = F.C.Fai(F.GEN.format(G=G)); cps = copies_for(G, sg); el, _ = F.load_v3(G)
            for r in sg:
                s = fa.get(r['chrom'], int(r['start0']), int(r['end']))
                e = [h for h in el.q(r['chrom'], int(r['start0']), int(r['end']))]
                fig = page(plt, r, s, comps.get(r['run_id'], []), cps.get(r['item_id'], []), e)
                pdf.savefig(fig); plt.close(fig); pg += 1
                w.writerow([pg, G, r['run_id'], r['family'], r['bp'], r['unit_bp'], r['primary'], r['secondary'], r['reasons']])
                print('page', pg, r['run_id'], flush=True)
    pdf.close()


if __name__ == '__main__': main()
