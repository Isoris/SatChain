"""inspect_sheets2.py: contact sheets from rendered page PNGs with a crop box (fractions x0 y0 x1 y1) and scale.
usage: inspect_sheets2.py <pagedir> <first> <last> <ncol> <nrow> <x0> <y0> <x1> <y1> <scale> <tag>"""
import sys, os
from PIL import Image
d, a, b, nc, nr = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
x0, y0, x1, y1, sc = [float(v) for v in sys.argv[6:11]]; tag = sys.argv[11]
i = a
while i <= b:
    ims = []
    for j in range(i, min(i + nc*nr, b + 1)):
        im = Image.open(os.path.join(d, "p%03d.png" % j)).convert("RGB")
        im = im.crop((int(im.width*x0), int(im.height*y0), int(im.width*x1), int(im.height*y1)))
        if sc != 1: im = im.resize((int(im.width*sc), int(im.height*sc)), Image.LANCZOS)
        ims.append(im)
    w, h = ims[0].size
    S = Image.new("RGB", (w*nc, h*nr), "white")
    for k, im in enumerate(ims): S.paste(im, ((k % nc)*w, (k // nc)*h))
    S.save(os.path.join(d, "%s_p%03d-%03d.png" % (tag, i, i + len(ims) - 1)))
    i += nc*nr
