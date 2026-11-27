"""inspect_sheets.py: contact sheets from already rendered page PNGs (plot inspection 2026-11-17).
usage: inspect_sheets.py <pagedir> <first> <last> <ncol> <nrow> <cropfrac_x> [scale]"""
import sys, os
from PIL import Image
d, a, b, nc, nr = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
cx = float(sys.argv[6]); sc = float(sys.argv[7]) if len(sys.argv) > 7 else 1.0
i = a
while i <= b:
    ims = []
    for j in range(i, min(i + nc*nr, b + 1)):
        im = Image.open(os.path.join(d, 'p%03d.png' % j)).convert('RGB')
        im = im.crop((0, 0, int(im.width*cx), im.height))
        if sc != 1: im = im.resize((int(im.width*sc), int(im.height*sc)), Image.LANCZOS)
        ims.append(im)
    w, h = ims[0].size
    S = Image.new('RGB', (w*nc, h*nr), 'white')
    for k, im in enumerate(ims): S.paste(im, ((k % nc)*w, (k // nc)*h))
    S.save(os.path.join(d, 'sheet_p%03d-%03d.png' % (i, i + len(ims) - 1)))
    i += nc*nr
