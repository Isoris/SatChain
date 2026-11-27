"""inspect_sheets_list.py: render a list of PDF pages and tile them (crop box fractions), page number stamped.
usage: inspect_sheets_list.py <pdf> <outdir> <tag> <dpi> <ncol> <nrow> <x0> <y0> <x1> <y1> <pages comma list or a-b>"""
import sys, os, fitz
from PIL import Image, ImageDraw
pdf, out, tag, dpi, nc, nr = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
x0, y0, x1, y1 = [float(v) for v in sys.argv[7:11]]
pages = []
for tok in sys.argv[11].split(","):
    if "-" in tok: a, b = tok.split("-"); pages += list(range(int(a), int(b) + 1))
    else: pages.append(int(tok))
os.makedirs(out, exist_ok=True); d = fitz.open(pdf)
for s in range(0, len(pages), nc * nr):
    chunk = pages[s:s + nc * nr]; ims = []
    for p in chunk:
        pg = d[p - 1]; r = pg.rect
        pm = pg.get_pixmap(dpi=dpi, clip=fitz.Rect(r.width * x0, r.height * y0, r.width * x1, r.height * y1))
        im = Image.frombytes("RGB", (pm.width, pm.height), pm.samples); ImageDraw.Draw(im).text((4, 2), "p%d" % p, fill=(200, 0, 0)); ims.append(im)
    w, h = ims[0].size; S = Image.new("RGB", (w * nc, h * nr), "white")
    for k, im in enumerate(ims): S.paste(im, ((k % nc) * w, (k // nc) * h))
    S.save(os.path.join(out, "%s_%03d-%03d.png" % (tag, chunk[0], chunk[-1])))
print(len(pages), "pages tiled")
