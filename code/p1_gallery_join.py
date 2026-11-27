"""p1_gallery_join.py (2026-11-17, pattern 1): joins the parts written by p1_gallery.py (gallery/part_<G>_<first page>.pdf / .tsv)
into gallery/hidden_multiples_gallery_<G>.pdf and gallery_index_<G>.tsv, then removes the parts (its own files only).
usage: p1_gallery_join.py <G>"""
import sys, os, glob
import pymupdf
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import p1_common as c
G = sys.argv[1]; D = f'{c.OUT}/gallery'; parts = sorted(glob.glob(f'{D}/part_{G}_*.pdf')); out = pymupdf.open()
for p in parts:
    with pymupdf.open(p) as d: out.insert_pdf(d)
out.save(f'{D}/hidden_multiples_gallery_{G}.pdf', garbage=3, deflate=True); n = len(out); out.close()
with open(f'{D}/gallery_index_{G}.tsv', 'w', newline='\n') as fh:
    fh.write('page\tfamily\tconfident_bp\tcategory\taction\texample_class\n')
    for p in parts: fh.write(open(p[:-4] + '.tsv').read())
for p in parts: os.remove(p); os.remove(p[:-4] + '.tsv')
print(G, len(parts), 'parts,', n, 'pages')
