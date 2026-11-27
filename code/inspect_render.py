"""inspect_render.py  (plot inspection 2026-11-17, read-only helper)
Render PDF pages to PNG and build contact sheets.
usage: inspect_render.py pages <pdf> <outdir> <dpi> [first last]
       inspect_render.py sheet <pdf> <outdir> <dpi> <ncol> <nrow> [first last]
"""
import sys, os, fitz
from PIL import Image
def pages(pdf, out, dpi, a=None, b=None):
    os.makedirs(out, exist_ok=True)
    d = fitz.open(pdf); n = len(d)
    a = 1 if a is None else a; b = n if b is None else min(b, n)
    for i in range(a, b + 1):
        d[i-1].get_pixmap(dpi=dpi).save(os.path.join(out, 'p%03d.png' % i))
    print(n, 'pages in pdf; rendered', a, b)
def sheet(pdf, out, dpi, nc, nr, a=None, b=None):
    os.makedirs(out, exist_ok=True)
    d = fitz.open(pdf); n = len(d)
    a = 1 if a is None else a; b = n if b is None else min(b, n)
    i = a
    while i <= b:
        ims = []
        for j in range(i, min(i + nc*nr, b + 1)):
            pm = d[j-1].get_pixmap(dpi=dpi)
            ims.append(Image.frombytes('RGB', (pm.width, pm.height), pm.samples))
        w = max(x.width for x in ims); h = max(x.height for x in ims)
        S = Image.new('RGB', (w*nc, h*nr), 'white')
        for k, im in enumerate(ims):
            S.paste(im, ((k % nc)*w, (k // nc)*h))
        S.save(os.path.join(out, 'sheet_p%03d-%03d.png' % (i, i + len(ims) - 1)))
        i += nc*nr
    print(n, 'pages; sheets', a, b)
if __name__ == '__main__':
    m = sys.argv[1]
    if m == 'pages':
        pages(sys.argv[2], sys.argv[3], int(sys.argv[4]), *[int(x) for x in sys.argv[5:7]])
    else:
        sheet(sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]), *[int(x) for x in sys.argv[7:9]])
