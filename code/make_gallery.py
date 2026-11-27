#!/usr/bin/env python3
"""make_gallery.py (read-only on all sources): every current SatChain figure document, page by page, for the map page.
Documents = the PDFs of v4.9 (+ the FASTA-gap architecture rebuild), PNG figures that have no PDF, the v4.8 hand-run layers that have no
v4.9 run, and the 2026-10-27 paper figures. Older versions are listed by path only (index of every PDF). Pages are rendered at 1400 px,
48 colours, lossless WebP, and packed into <lane>/pages/p_NNN.js (base64, loaded by the page only when opened). Architecture and levels
gallery pages are tied to their locus.
usage: python make_gallery.py [--dry]      (--dry only counts)"""
import base64, collections, io, json, os, re, sys, time, warnings
warnings.filterwarnings('ignore')
import pymupdf
from PIL import Image
Image.MAX_IMAGE_PIXELS = None

LANE = os.path.dirname(os.path.dirname(os.path.abspath(__file__))).replace('\\', '/')
V9 = os.path.dirname(os.path.dirname(LANE)).replace('\\', '/')
SAT = os.path.dirname(V9)
V8 = SAT + '/satchain_v4.8_fresh_2026-11-15'
NEW = 'architecture_v49b_fastagaps_2026-11-24'
OUT = LANE + '/pages'
W, CHUNK = 1400, 9_000_000

# (path prefix relative to the root, DAG node, group title)
V9_MAP = [(NEW + '/monomer_graph', 'gmono', 'Monomer transition graph'), (NEW + '/assoc', 'gfeat', 'Feature association graph'), (NEW, 'arch', 'Architecture (FASTA gaps)'),
          ('denovo_final_v49', 'famgal', 'Family galleries'), ('gapcut_v49', 'defs', 'Definitions: family cuts'), ('denovo_graph_v49', 'defs', 'Definitions'), ('denovo_v3_v49', 'defs', 'Definitions'),
          ('run/benchmarks', 'H', 'Benchmarks'), ('run/ideograms', 'H', 'Ideograms'), ('run/library_pair_check', 'Pn', 'Gar–Mac family pair check'), ('run/metrics59h', 'Gs', 'Family metrics'),
          ('run/preproduction_audit', 's03', 'Step 03: pre-production audit'), ('run/gdefs', 'gdefs', 'gdefs pilots'), ('run', 'C', 'Catalogue'),
          ('pilot_evidence', 's03', 'Step 03: pilot'), ('extras/ACn_split', 's03', 'Step 03: split checks'), ('extras/underdetected', 's03', 'Step 03: under-detected repeats'),
          ('extras/mssp', 'multi', 'Recurrence and similarity (MSSP)'), ('extras/thursday', 'multi', 'Run / chromosome / genome views'), ('extras/runpair', 'multi', 'Run-pair concordance'),
          ('extras/hypotheses', 'multi', 'Hypothesis lanes'), ('extras/supermatrix', 'multi', 'Supermatrix'), ('extras/locus_supermatrix', 'multi', 'Supermatrix'),
          ('extras/hor_stage', 'hor', 'HOR trial'), ('extras/', 'elane', 'E elements and compounds')]
V8_KEEP = [('patterns_2026-11-17', 'arch', 'v4.8 only: patterns'), ('pipeline_loss_audit_2026-11-17', 'A', 'v4.8 only: pipeline loss audit'),
           ('exploratory_context_2026-11-17', 'arch', 'v4.8 only: context, mutation rates'), ('letter_trees_2026-11-17', 'defs', 'v4.8 only: letter trees'),
           ('versions_2026-11-17', 'defs', 'v4.8 only: versions'), ('plot_inspection_2026-11-17', 'arch', 'v4.8 only: plot inspection'),
           ('cut_curve_2026-11-17', 'defs', 'v4.8 only: cut curve'), ('positional_pilot_2026-11-17', 'defs', 'v4.8 only: positional pilot'), ('figures', 'defs', 'v4.8 only: execution order')]
SKIPD = {'__pycache__', 'logs', 'tmp', 'out', 'pages_png', 'figs', 'pages', 'pipeline_map_2026-11-25', 'work'}


def collect():
    docs = []

    def scan(root, table, ver, only_mapped):
        for d, dirs, fs in os.walk(root):
            dirs[:] = sorted(x for x in dirs if x not in SKIPD)
            d = d.replace('\\', '/'); rel = d[len(root):].strip('/')
            if rel.startswith('architecture_v49') and not rel.startswith(NEW):
                dirs[:] = []; continue                                   # old-gap architecture: the rebuild replaces it
            hit = next((m for m in table if (rel + '/').startswith(m[0]) or any((rel + '/' + f).startswith(m[0]) for f in fs[:1])), None)
            if hit is None and only_mapped:
                continue
            pdfs = sorted(f for f in fs if f.lower().endswith('.pdf'))
            stems = {os.path.splitext(f)[0] for f in pdfs}
            for f in pdfs:
                h = next((m for m in table if (rel + '/' + f).startswith(m[0])), hit)
                if h:
                    docs.append(dict(node=h[1], group=h[2], ver=ver, folder=rel, name=f, kind='pdf', paths=[d + '/' + f]))
            lone = sorted(f for f in fs if f.lower().endswith('.png') and os.path.splitext(f)[0] not in stems
                          and re.sub(r'(_p\d+|_v2|_a_readable|_b_readable|_readable|_page\d+)$', '', os.path.splitext(f)[0]) not in stems
                          and not any(os.path.splitext(f)[0].startswith(s + '_') for s in stems))
            if lone and pdfs:                       # per-item PNG copies of pages already in a gallery PDF of this folder
                most = max(len(pymupdf.open(d + '/' + f)) for f in pdfs)
                if most >= len(lone) >= 8:
                    lone = []
            if os.path.basename(d) in ('png', 'gallery_png') and any(f.lower().endswith('.pdf') for f in os.listdir(os.path.dirname(d))):
                lone = []                           # gallery pages already taken from the PDF one level up
            if lone and hit:
                docs.append(dict(node=hit[1], group=hit[2], ver=ver, folder=rel, name=f'{len(lone)} PNG figures', kind='png', paths=[d + '/' + f for f in lone]))

    scan(V9, V9_MAP, 'v4.9', True)
    scan(V8, V8_KEEP, 'v4.8', True)
    scan(SAT + '/paper_figures_2026-10-27', [('', 'arch', 'Paper figures, 2026-10-27 (older catalogue)')], 'older', False)
    for k, d in enumerate(docs):
        d['id'] = 'd%03d' % k
        d['n'] = len(pymupdf.open(d['paths'][0])) if d['kind'] == 'pdf' else len(d['paths'])
    return docs


def encode(im):
    if im.width > W:
        im = im.resize((W, round(im.height * W / im.width)), Image.LANCZOS)
    if im.height > 2600:
        im = im.resize((round(im.width * 2600 / im.height), 2600), Image.LANCZOS)
    im = im.convert('RGB').quantize(colors=48, method=Image.MEDIANCUT, dither=Image.NONE).convert('RGB')
    b = io.BytesIO(); im.save(b, 'WEBP', lossless=True, quality=70, method=4)
    return 'data:image/webp;base64,' + base64.b64encode(b.getvalue()).decode()


def main():
    t0 = time.time(); docs = collect()
    tot = sum(d['n'] for d in docs)
    C = collections.Counter()
    for d in docs:
        C[(d['ver'], d['group'])] += d['n']
    for (v, g), n in sorted(C.items()):
        print(f'{n:6d} pages  {v:5s} {g}')
    print(f'documents {len(docs)}, pages {tot}')
    if '--dry' in sys.argv:
        return
    os.makedirs(OUT, exist_ok=True)
    for f in os.listdir(OUT):
        if f.startswith('p_'):
            os.remove(OUT + '/' + f)
    chunk, size, nchunk = {}, 0, 0

    def flush():
        nonlocal chunk, size, nchunk
        if chunk:
            io.open(f'{OUT}/p_{nchunk:03d}.js', 'w', encoding='ascii').write('SC_CHUNK(%d,%s);\n' % (nchunk, json.dumps(chunk, separators=(',', ':'))))
            nchunk += 1; chunk, size = {}, 0

    loci, done = {}, 0
    for d in docs:
        d['chunk'] = []; d['label'] = []
        gal = re.match(r'(architecture|levels)_gallery_(Gar|Mac)\.pdf$', d['name']) if d['folder'].startswith(NEW) else None
        pdf = pymupdf.open(d['paths'][0]) if d['kind'] == 'pdf' else None
        for i in range(d['n']):
            if pdf is not None:
                pg = pdf[i]; s = min(W / pg.rect.width, 2600 / pg.rect.height)
                pix = pg.get_pixmap(matrix=pymupdf.Matrix(s, s), alpha=False)
                im = Image.frombytes('RGB', (pix.width, pix.height), pix.samples)
                label = 'page %d' % (i + 1)
                if gal:
                    txt = pg.get_text()
                    m = re.search(r'locus\s+((?:Gar|Mac)_(?:SAT|NEW)\d+)', txt)
                    if m and i:
                        lid = m.group(1); ch = re.search(r'C_(?:gar|mac)_(LG\d+)', txt); cls = txt.strip().split('\n')[0].strip()[:8]
                        sp = re.search(r'span\s+([\d.,]+\s*kb)', txt)
                        x = loci.setdefault((gal.group(2), lid), dict(g=gal.group(2), id=lid, chr=ch.group(1) if ch else '', cls='', span=''))
                        x['a' if gal.group(1) == 'architecture' else 'l'] = [d['id'], i]
                        if gal.group(1) == 'architecture':
                            x['cls'] = cls; x['span'] = sp.group(1) if sp else ''
                        label = lid
            else:
                im = Image.open(d['paths'][i]).convert('RGBA'); bg = Image.new('RGBA', im.size, 'white'); bg.alpha_composite(im); im = bg.convert('RGB')
                label = os.path.splitext(os.path.basename(d['paths'][i]))[0]
            u = encode(im)
            if size + len(u) > CHUNK:
                flush()
            chunk[f"{d['id']}:{i}"] = u; size += len(u); d['chunk'].append(nchunk); d['label'].append(label)
            done += 1
            if done % 200 == 0:
                print(f'{done}/{tot} pages, {nchunk + 1} chunks, {time.time() - t0:.0f} s', flush=True)
    flush()
    # index of every satellite PDF (all versions), path and page count only
    index = []
    for root in (SAT, 'F:/data/manuscript_ready/_repetitive'):
        for dp, dirs, fs in os.walk(root):
            dirs[:] = [x for x in dirs if x not in ('__pycache__', 'node_modules')]
            for f in fs:
                if f.lower().endswith('.pdf'):
                    p = (dp + '/' + f).replace('\\', '/')
                    index.append([p.replace('F:/data/', ''), time.strftime('%Y-%m-%d', time.localtime(os.path.getmtime(p)))])
    import csv
    cls_of = {r['locus_id']: r['arch_class'] for r in csv.DictReader(open(V9 + '/' + NEW + '/loci.tsv'), delimiter='\t')}
    for x in loci.values():
        x['cls'] = cls_of.get(x['id'], '')
    man = dict(docs=[{k: d[k] for k in ('id', 'node', 'group', 'ver', 'folder', 'name', 'n', 'chunk', 'label')} for d in docs],
               loci=sorted(loci.values(), key=lambda x: (x['g'], x['chr'], x['id'])), index=sorted(index))
    io.open(LANE + '/gallery_data.js', 'w', encoding='utf-8').write('window.SC_DOCS=' + json.dumps(man, ensure_ascii=False, separators=(',', ':')) + ';\n')
    mb = sum(os.path.getsize(OUT + '/' + f) for f in os.listdir(OUT)) / 1e6
    print(f'DONE pages {done}, chunks {nchunk}, {mb:.0f} MB, loci {len(loci)}, indexed pdfs {len(index)}, {time.time() - t0:.0f} s')


if __name__ == '__main__':
    main()
