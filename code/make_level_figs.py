#!/usr/bin/env python3
"""make_level_figs.py (read-only on all sources): figures for the hierarchy view of the map page.
 (a) satellite figures embedded in the manuscript (v153 MAIN), taken with their caption lead;
 (b) the ED level figures LEV1-LEV7 (ED_levels_2026-11-19);
 (c) NEW per-array monomer figures from the v4.9 step-03 tables: every copy coloured by its step-03 class (U = not confident:
     identity < 80 or truncated), a zoom with class names, a table of the classes (family, subfamily letter, copies, length, identity)
     and the variants of the most frequent class position by position.
Writes <lane>/figs/L_*.png and levels_data.js."""
import collections, csv, io, json, os, re, zipfile
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from PIL import Image
import edlib

Image.MAX_IMAGE_PIXELS = None
csv.field_size_limit(1 << 30)
L = os.path.dirname(os.path.dirname(os.path.abspath(__file__))).replace('\\', '/')
V = os.path.dirname(os.path.dirname(L))
OUT = L + '/figs'
MS = 'F:/data/manuscript_ready/_v150_lane_2026-11-24/Manuscript_draft_v153_25_NOV_2026_MAIN.docx'
ED = 'F:/data/manuscript_ready/_repetitive/ED_levels_2026-11-19'
ARRAYS = [('Mac_SAT00318', 'MacSat03 with RTE-carrying spacers, LG04'), ('Mac_SAT00626', 'MacSat03 composite periodic, LG08'),
          ('Mac_SAT01513', 'AC-rich compound array with E elements, LG22'), ('Gar_SAT00658', 'a GarSat array'), ('Gar_SAT01084', 'a second Gar example')]
PAL = ['#1b6ca8', '#d9822b', '#2e8b57', '#b23a48', '#7a5195', '#c9a227', '#3aa6a6', '#e07a9b', '#8c6d46', '#5f7fbf', '#7d9a3c', '#c0562f']


def web(src_img, name, width=2000):
    im = src_img.convert('RGB')
    if im.width > width:
        im = im.resize((width, round(im.height * width / im.width)), Image.LANCZOS)
    if im.height > 3200:
        im = im.resize((round(im.width * 3200 / im.height), 3200), Image.LANCZOS)
    im.quantize(colors=96, method=Image.MEDIANCUT, dither=Image.NONE).save(f'{OUT}/{name}.png', optimize=True)


def manuscript_figs(F):
    import docx
    from docx.oxml.ns import qn
    d = docx.Document(MS)
    P = d.paragraphs
    imgs = []                                                  # (paragraph index, rId)
    for i, p in enumerate(P):
        for b in p._p.iter(qn('a:blip')):
            imgs.append((i, b.get(qn('r:embed'))))
    want = re.compile(r'^(Extended Data Fig\.|Fig\.|Figure)\s*(2|MON1|MON2|RTE1|SPC1|LEV\w+)\b')
    caps = [(i, m.group(2), P[i].text) for i, p in enumerate(P) if (m := want.match(p.text.strip()))]
    done = set()
    for i, key, text in caps:
        if key in done:
            continue
        near = [(abs(j - i), j, r) for j, r in imgs if -4 <= j - i <= 2]
        if not near:
            continue
        _, j, rid = min(near)
        blob = d.part.related_parts[rid].blob
        try:
            web(Image.open(io.BytesIO(blob)), 'L_ms_' + key)
        except Exception as e:
            print('manuscript figure', key, 'not read:', e); continue
        done.add(key)
        F.append(dict(key='L_ms_' + key, src='manuscript v153', title=('Fig. ' if key.isdigit() else 'Extended Data Fig. ') + key, caption=text[:260]))
    print('manuscript figures', sorted(done), '| not found', sorted({k for _, k, _ in caps} - done))
    return done


def ed_figs(F, have):
    cap = {}
    for l in open(ED + '/CAPTIONS.md', encoding='utf-8'):
        m = re.match(r'\*\*Extended Data Fig\. (LEV\w+) \| ([^*]+)\*\*', l)
        if m:
            cap[m.group(1)] = m.group(2).strip()
    for f in sorted(os.listdir(ED)):
        m = re.match(r'ED_(LEV\w+)\.png$', f)
        if m:
            web(Image.open(f'{ED}/{f}'), 'L_ed_' + m.group(1))
            F.append(dict(key='L_ed_' + m.group(1), src='ED levels 2026-11-19 (v4.8)', title='Extended Data Fig. ' + m.group(1), caption=cap.get(m.group(1), '')))


def read_arrays(ids):
    D = {i: [] for i in ids}
    for G in ('Gar', 'Mac'):
        for src in (f'{V}/out/fClaHyb_{G}_satellites/03_monomer_copies.tsv', f'{V}/new03_{G}/03_monomer_copies.tsv'):
            want = {i for i in ids if i.startswith(G)}
            if not want:
                continue
            with open(src, newline='') as fh:
                rd = csv.reader(fh, delimiter='\t'); h = next(rd); ix = {k: n for n, k in enumerate(h)}
                for r in rd:
                    a = r[ix['array_id']]
                    if a not in want:
                        continue
                    idt = float(r[ix['best_alignment_identity']] or 0)
                    conf = r[ix['complete_or_truncated']] == 'complete' and idt >= 80
                    D[a].append(dict(c=r[ix['chrom']], s=int(r[ix['genomic_start_0based']]), e=int(r[ix['genomic_end']]), strand=r[ix['strand']],
                                     cls=r[ix['monomer_class']] if conf else 'U', raw=r[ix['monomer_class']], idt=idt, fam=r[ix['family_id']], sub=r[ix['subfamily_id']], seq=r[ix['sequence']].upper()))
            print('read', src.split('/')[-2], flush=True)
    return D


def variants(ax, copies, nmax=60):
    """the most frequent class: confident copies (columns = positions of the medoid-length copy), differences coloured by base"""
    lens = sorted(len(c['seq']) for c in copies)
    med = lens[len(lens) // 2]
    ref = min(copies[:400], key=lambda c: abs(len(c['seq']) - med))['seq']
    step = max(1, len(copies) // nmax)
    rows = copies[::step][:nmax]
    code = {'A': 1, 'C': 2, 'G': 3, 'T': 4, '-': 5}
    M = np.zeros((len(rows), len(ref)))
    for k, c in enumerate(rows):
        r = edlib.align(ref, c['seq'], mode='NW', task='path')
        pairs = edlib.getNiceAlignment(r, ref, c['seq'])
        j = 0
        for a, b in zip(pairs['query_aligned'], pairs['target_aligned']):
            if a == '-':
                continue
            if b != a:
                M[k, j] = code.get(b, 5)
            j += 1
    cmap = matplotlib.colors.ListedColormap(['#eef1f3', '#2e8b57', '#1b6ca8', '#c9a227', '#b23a48', '#444444'])
    ax.imshow(M, aspect='auto', cmap=cmap, vmin=0, vmax=5, interpolation='nearest')
    ax.set_yticks([]); ax.set_ylabel(f'{len(rows)} copies', fontsize=10); ax.set_xlabel(f'position in the unit (bp 1 to {len(ref)})', fontsize=10)
    ax.text(1.0, 1.02, 'differs from a median-length copy:  A green   C blue   G yellow   T red   gap black', transform=ax.transAxes, ha='right', va='bottom', fontsize=9)


def array_fig(aid, note, C, F):
    if not C:
        print(aid, 'has no copies; skipped'); return
    C.sort(key=lambda c: c['s'])
    n = collections.Counter(c['cls'] for c in C)
    order = [k for k, _ in n.most_common() if k != 'U']
    col = {k: PAL[i % len(PAL)] if i < len(PAL) else '#9aa5b1' for i, k in enumerate(order)}
    col['U'] = '#c9ced3'
    x0, x1 = C[0]['s'], max(c['e'] for c in C)
    fig = plt.figure(figsize=(11, 11.2))
    g = fig.add_gridspec(4, 1, height_ratios=[1.1, 1.1, 1.7, 2.1], hspace=0.62, left=0.08, right=0.98, top=0.905, bottom=0.05)
    a, b, t, v = (fig.add_subplot(g[i]) for i in range(4))
    for c in C:
        a.add_patch(Rectangle(((c['s'] - x0) / 1e3, 0.02 if c['strand'] == '+' else -1.02), (c['e'] - c['s']) / 1e3, 1.0, color=col[c['cls']], lw=0))
    a.set_xlim(0, (x1 - x0) / 1e3); a.set_ylim(-1.1, 1.1); a.set_yticks([0.5, -0.5]); a.set_yticklabels(['+', '-']); a.set_xlabel('kb from the first copy', fontsize=10)
    a.set_title(f'A. whole array: every copy coloured by its step-03 class ({len(C):,} copies)', fontsize=11, loc='left')
    conf = [c for c in C if c['cls'] != 'U']
    main = [c for c in conf if c['cls'] == order[0]] if order else []
    mid = main[len(main) // 2]['s'] if main else x0
    med = int(np.median([c['e'] - c['s'] for c in conf])) if conf else 200
    w = min(max(med * 22, 1500), x1 - x0)
    z0 = max(x0, mid - w // 2); z1 = z0 + w
    for c in C:
        if c['e'] < z0 or c['s'] > z1:
            continue
        y = 0.05 if c['strand'] == '+' else -1.05
        b.add_patch(Rectangle(((c['s'] - x0) / 1e3, y), (c['e'] - c['s']) / 1e3, 1.0, facecolor=col[c['cls']], edgecolor='white', lw=0.8))
        if (c['e'] - c['s']) > w / 45:
            b.text(((c['s'] + c['e']) / 2 - x0) / 1e3, y + 0.5, c['cls'], ha='center', va='center', fontsize=8, color='white' if c['cls'] != 'U' else '#222', rotation=90, clip_on=True)
    b.set_xlim((z0 - x0) / 1e3, (z1 - x0) / 1e3); b.set_ylim(-1.15, 1.15); b.set_yticks([0.55, -0.55]); b.set_yticklabels(['+', '-']); b.set_xlabel('kb from the first copy', fontsize=10)
    b.set_title('B. zoom: class names in order along the DNA; space between boxes is not tiled', fontsize=11, loc='left')
    t.axis('off')
    rows, colours = [], []
    for k in (order[:9] + (['U'] if n['U'] else [])):
        S = [c for c in C if c['cls'] == k]
        fam = collections.Counter(c['fam'] or '-' for c in S).most_common(1)[0][0]
        sub = collections.Counter(c['sub'] or '-' for c in S).most_common(1)[0][0]
        rows.append([k, fam if k != 'U' else 'mixed', sub.replace(fam + '.', '') if k != 'U' else '-', f'{len(S):,}', f'{int(np.median([c["e"] - c["s"] for c in S]))}', f'{np.mean([c["idt"] for c in S]):.1f}'])
        colours.append(col[k])
    tab = t.table(cellText=rows, colLabels=['class', 'family', 'subfamily.letter', 'copies', 'median bp', 'mean identity %'], bbox=[0, 0, 0.93, 0.94], cellLoc='left', colWidths=[0.08, 0.26, 0.22, 0.1, 0.12, 0.15])
    tab.auto_set_font_size(False); tab.set_fontsize(9.5)
    for i, c in enumerate(colours, 1):
        tab[i, 0].set_facecolor(c); tab[i, 0].get_text().set_color('white' if c != '#c9ced3' else '#222')
    t.set_title('C. the classes' + (f' (9 largest of {len(order)})' if len(order) > 9 else ''), fontsize=11, loc='left')
    top = order[0] if order else None
    if top:
        variants(v, [c for c in C if c['cls'] == top])
        v.set_title(f'D. variants inside class {top}', fontsize=11, loc='left', pad=18)
    else:
        v.axis('off')
    fig.suptitle(f'{aid}  ({C[0]["c"]}, {(x1 - x0) / 1e3:.1f} kb): {note}\nU = copy below 80 % identity or truncated', fontsize=12, x=0.02, ha='left')
    fig.savefig(f'{OUT}/L_arr_{aid}.png', dpi=170); plt.close(fig)
    web(Image.open(f'{OUT}/L_arr_{aid}.png'), 'L_arr_' + aid)
    F.append(dict(key='L_arr_' + aid, src='drawn 2026-11-25 from v4.9 step-03 tables', title=f'Monomers of {aid}', caption=note + '. Copies by class, class order, class table and variants of the main class.'))
    print(aid, 'drawn:', len(C), 'copies,', len(order), 'classes')


def main():
    os.makedirs(OUT, exist_ok=True)
    F = []
    have = manuscript_figs(F)
    ed_figs(F, have)
    D = read_arrays([a for a, _ in ARRAYS])
    for aid, note in ARRAYS:
        if aid.startswith('Gar') and D[aid]:
            fam = collections.Counter(c['fam'] for c in D[aid] if c['fam']).most_common(1)
            note = f'{fam[0][0]} array' if fam else note
        array_fig(aid, note, D[aid], F)
    io.open(L + '/levels_data.js', 'w', encoding='utf-8').write('window.SC_LEVFIGS=' + json.dumps({f['key']: dict(file=f"figs/{f['key']}.png", **f) for f in F}, ensure_ascii=False) + ';\n')
    print('figures', len(F), 'MB', round(sum(os.path.getsize(f"{OUT}/{f['key']}.png") for f in F) / 1e6, 1))


if __name__ == '__main__':
    main()
