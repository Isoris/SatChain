"""inspect_patterns_gallery.py (plot inspection 2026-11-17): one page per pattern, 2-4 cropped panels from the original plots, names as selectable text.
Writes plot_inspection_2026-11-17/patterns_gallery.pdf and examples/*.png. Reads the original PDFs / PNGs only."""
import os, fitz, io
import matplotlib; matplotlib.use('Agg'); matplotlib.rcParams['pdf.fonttype'] = 42; matplotlib.rcParams['font.family'] = 'Arial'
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from PIL import Image
Image.MAX_IMAGE_PIXELS = None
V = (os.environ.get('SATCHAIN_ROOT') or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))).replace(os.sep, '/')   # v4.9 copy 2026-11-18: root = parent of code/ (was the v4.8 tree); O = V + '/plot_inspection_2026-11-17'; EX = O + '/examples'; os.makedirs(EX, exist_ok=True)
FG = V + '/denovo_final_2026-11-17/Gar/gallery/family_gallery_Gar_v3.pdf'; FM = V + '/denovo_final_2026-11-17/Mac/gallery/family_gallery_Mac_v3.pdf'
AG = V + '/architecture_2026-11-17/architecture_gallery_Gar.pdf'; AM = V + '/architecture_2026-11-17/architecture_gallery_Mac.pdf'
MU = V + '/exploratory_context_2026-11-17/mutation_rates/mutation_rates.pdf'
FAM = (0.02, 0.0, 0.74, 0.98); TOP = (0.0, 0.0, 1.0, 0.49); FULL = (0, 0, 1, 1); OVER = (0.0, 0.0, 1.0, 0.285)
docs = {}
def grab(src, page, box, dpi=120):
    if src.lower().endswith('.pdf'):
        d = docs.setdefault(src, fitz.open(src)); pg = d[page - 1]; r = pg.rect
        pm = pg.get_pixmap(dpi=dpi, clip=fitz.Rect(r.width * box[0], r.height * box[1], r.width * box[2], r.height * box[3]))
        return Image.frombytes('RGB', (pm.width, pm.height), pm.samples)
    im = Image.open(src).convert('RGB'); w, h = im.size
    im = im.crop((int(w * box[0]), int(h * box[1]), int(w * box[2]), int(h * box[3])))
    if im.width > 1800: im = im.resize((1800, int(im.height * 1800 / im.width)), Image.LANCZOS)
    return im
P = [
 ('P01', 'Units that are a multiple of a shorter period; "subfamilies" that are phase states',
  'GarSat273 (58 = 2 x 29 bp): V1.a AAT|GGA, V2 GGA|AAT, V1.b AAT|AAT. GarSat36 (72 = 2 x 36) and GarSat10056 (48 = 2 x 24): the two halves always switch together. 154 Gar / 160 Mac complex families are >= 80 % identical to themselves at 1/2, 1/3 or 1/4 unit.',
  [(FG, 50, FAM, 'GarSat273  family_gallery_Gar_v3 p50'), (FG, 52, FAM, 'GarSat36  family_gallery_Gar_v3 p52'), (FG, 60, FAM, 'GarSat10056  family_gallery_Gar_v3 p60')]),
 ('P02', 'Higher-order units of a known monomer called as separate "new" families',
  'GarSat10004 (639 = 3 x 213) and GarSat10009 (433 = 2 x 216): sub-units 93-94 % identical to GarSat04, both in Gar_SAT01022 (LG17). GarSat10008 (450 = 2 x 225, 77 % to GarSat03) alternates with GarSat03 in Gar_SAT00326 (LG05). MacSat10002 (675 = 3 x 225, 78 % to MacSat03) at LG18.',
  [(AG, 18, TOP, 'Gar_SAT01022  LG17  architecture_gallery_Gar p18'), (AG, 66, TOP, 'Gar_SAT00326  LG05  architecture_gallery_Gar p66'), (AM, 19, TOP, 'Mac_SAT01280  LG18  architecture_gallery_Mac p19')]),
 ('P03', 'Linked positions packed at one end of the unit = footprints of unit-length variants',
  'MacSat10005 V1 661 bp vs V2 529 bp; MacSat169 V1 904 vs V2 1,084 bp; GarSat10012 V1 190 vs V2 243 bp (only positions 3, 4, 10 drawn); GarSat277 a 940 vs b 934 bp. The page hides bases inserted relative to the representative. Mac: 22 % of linked positions lie in the first tenth of the unit.',
  [(FM, 24, FAM, 'MacSat10005  family_gallery_Mac_v3 p24'), (FM, 6, FAM, 'MacSat169  family_gallery_Mac_v3 p6'), (FG, 21, FAM, 'GarSat10012  family_gallery_Gar_v3 p21'), (FG, 14, FAM, 'GarSat277  family_gallery_Gar_v3 p14')]),
 ('P04', 'The spacer is the fixed part; the satellite part between two spacers varies',
  'Robust CV of spacer length vs satellite-part length: Mac P 0.01 vs 0.25 (25 of 26 loci), Gar P 0.02 vs 0.41 (10 of 11), Gar I 0.11 vs 0.64. Gar P and I differ in the satellite part, not in the spacer.',
  [(AM, 2, TOP, 'Mac_SAT00059  LG01  P  architecture_gallery_Mac p2'), (AG, 13, TOP, 'Gar_SAT00747  LG12  I  architecture_gallery_Gar p13'), (AG, 136, TOP, 'Gar_SAT00975  LG16  I  architecture_gallery_Gar p136')]),
 ('P05', 'One spacer backbone (TE_00003409) under four MacSat03 subfamilies and under other satellite families',
  'TE_00003409 holds >= 3 % of the spacer annotation in 21 of 21 MacSat03 candidate centromere P arrays (V1-V4) and in LG11 (MacSat162) and LG18 (MacSat10002); RTE in 15, TE_00004794 in 12. Unit length 10.0-17.2 kb in all.',
  [(AM, 6, TOP, 'Mac_SAT00380  LG05  MacSat03.V2  p6'), (AM, 9, TOP, 'Mac_SAT00626  LG08  MacSat03.V3  p9'), (AM, 12, TOP, 'Mac_SAT00823  LG11  MacSat162  p12'), (AM, 19, TOP, 'Mac_SAT01280  LG18  MacSat10002  p19')]),
 ('P06', 'Gar: RTE-carrying GarSat03 composite arrays, most of them outside the candidate centromere arrays',
  '10 Gar loci carry an RTE hit in >= 3 units (3 are candidate centromere arrays: LG03, LG19, LG23); RTE is on the satellite strand in 6 and on the other strand in 4 (Mac: 14 loci, all on the other strand, all candidate centromere arrays). 28 GarSat03 loci >= 100 kb, 14 are candidates.',
  [(AG, 148, TOP, 'Gar_SAT01084  LG18  P  p148'), (AG, 136, TOP, 'Gar_SAT00975  LG16  I  p136'), (AG, 39, TOP, 'Gar_SAT00129  LG02  I  p39')]),
 ('P07', 'Chromosomes whose candidate centromere array is a gene array although a 03-family composite array exists',
  'Mac LG10: candidate = tRNA array Mac_SAT00751 (94 kb); MacSat03 P array Mac_SAT00744 (320 kb) lies outside the interval. Mac LG22: candidate = 5S array (354 kb); MacSat03 P array Mac_SAT01548 (237 kb) outside. Gar LG13, LG04, LG17 similar.',
  [(AM, 11, TOP, 'Mac_SAT00751  LG10  candidate (tRNA)  p11'), (AM, 108, TOP, 'Mac_SAT00744  LG10  MacSat03 P, not candidate  p108'), (AM, 23, TOP, 'Mac_SAT01541  LG22  candidate (5S)  p23'), (AM, 189, TOP, 'Mac_SAT01548  LG22  MacSat03 P, not candidate  p189')]),
 ('P08', 'MacSat168: the deviant copies are the copies at run ends',
  'The array is 28 runs of 1-22 copies with a recurrent spacer (class I). Run-edge copies: median 18 differences from the consensus, interior copies 4 (shuffle p < 0.0002); last copy of a run 25, first 6; 12 of the 19 most deviant copies are run-edge copies (5.5 expected).',
  [(AM, 172, TOP, 'Mac_SAT01422  LG20  MacSat168  architecture_gallery_Mac p172'), (V + '/exploratory_context_2026-11-17/array_view/MacSat168_array_view.png', 0, (0.03, 0.08, 1.0, 0.72), 'MacSat168_array_view.png')]),
 ('P09', 'Three regimes of variation inside a family',
  'Share of variation between arrays: GarSat41 0.88 (each array its own signature), GarSat05 0.06 (the same haplotypes in 34 arrays), GarSat10009: one array, 22 variable positions, none linked.',
  [(FG, 10, FAM, 'GarSat41  array-private  p10'), (FG, 7, FAM, 'GarSat05  shared across arrays  p7'), (FG, 20, FAM, 'GarSat10009  unlinked  p20')]),
 ('P10', 'Composite units made of two satellite families, often on opposite strands',
  'Mac_SAT00353: MacSat5609 / MacSat10535 alternate in 25 runs (alternation 1.0). Gar_SAT01084: GarSat03 (-) / GarSat10202 (+), 28 runs, 0.81. Mac_SAT01699 (LG24 candidate, class S): MacSat6298 (-) / MacSat10002 (+).',
  [(AM, 70, TOP, 'Mac_SAT00353  LG04  p70'), (AG, 148, TOP, 'Gar_SAT01084  LG18  p148'), (AM, 25, TOP, 'Mac_SAT01699  LG24  p25')]),
 ('P11', 'MacSat03 has a 65-bp stretch where groups rarely differ; MacSat06 V1.b looked intermediate but is not',
  'MacSat06 V1.b looked like a V1 / V2 intermediate on the page; the table gives the V2 base at 1 of the 9 linked positions only (104) and an own base at position 10: not supported. MacSat03 positions 76-140: 1.31 copied events per bp vs 4.59 elsewhere (7 of 231 windows as low); GarSat03 shows no such stretch (4.63 vs 3.97).',
  [(FM, 2, FAM, 'MacSat06  family_gallery_Mac_v3 p2'), (MU, 17, FULL, 'MacSat03  mutation_rates.pdf p17'), (MU, 2, FULL, 'GarSat03  mutation_rates.pdf p2')]),
 ('P12', 'Inverted runs near the two ends of a candidate centromere array, without assembly gap',
  '155 strand switches between consecutive runs (units > 60 bp); 9 have an assembly gap between the runs. Mac_SAT01859 (LG26): single inverted runs at 1-4 % and 92-95 % of the locus; LG06, LG14, LG18: switches at 78-93 %.',
  [(AM, 27, TOP, 'Mac_SAT01859  LG26  p27'), (AM, 7, TOP, 'Mac_SAT00485  LG06  p7'), (AM, 15, TOP, 'Mac_SAT01029  LG14  p15')]),
 ('P13', 'The same structure with two class labels: 45S rDNA units; GarSat05 arrays',
  'rDNA: Mac_SAT00496 (MacSat1348 + 28S, class P) vs Gar_SAT01506 (GarSat282 + 28S / 18S, class I). GarSat05: 9 loci in 6 classes (V 1, S 2, R 1, C 2, P 1, I 3) with the same look (runs of 0.8-4.9 kb, spacer 0.2-1.9 kb).',
  [(AM, 79, TOP, 'Mac_SAT00496  LG06  class P  p79'), (AG, 182, TOP, 'Gar_SAT01506  LG27  class I  p182'), (AG, 50, OVER, 'Gar_SAT00225  LG03  GarSat05, class C  p50'), (AG, 108, OVER, 'Gar_SAT00798  LG12  GarSat05, class I  p108')]),
 ('P14', 'Hotspot profile of new changes repeats in the two halves of GarSat06',
  'GarSat06 (42 = 2 x 21 bp): private-rate profile vs itself shifted by 21 bp r = 0.93 (other shifts: 95th percentile 0.31). Hot positions are not homopolymer runs (top 5 % positions: 10 % in runs >= 4 bp, same as all positions).',
  [(MU, 5, FULL, 'GarSat06  mutation_rates.pdf p5'), (FG, 19, FAM, 'GarSat06  family_gallery_Gar_v3 p19')]),
 ('P15', 'Plot problems that can mislead',
  'Family page: "How to read this page" heading printed over its text. Substitution spectrum: three titles run into each other. Context layer: symlog x axis, violins with n = 3, GarSat03 drawn with the 8 pilot groups (final definition has 2).',
  [(FG, 1, (0.72, 0.80, 1.0, 1.0), 'family_gallery_Gar_v3 p1 (lower right)'), (V + '/exploratory_context_2026-11-17/substitution_spectrum.png', 0, (0.0, 0.0, 1.0, 0.35), 'substitution_spectrum.png (top)'), (V + '/exploratory_context_2026-11-17/context_layer.png', 0, (0.0, 0.5, 1.0, 1.0), 'context_layer.png (panels B-D)')]),
]
with PdfPages(O + '/patterns_gallery.pdf') as pdf:
    fig = plt.figure(figsize=(11.69, 8.27)); fig.text(0.05, 0.9, 'Patterns seen in the SatChain v4.8 fresh-run plots', fontsize=20, fontweight='bold')
    fig.text(0.05, 0.85, 'One page per pattern; panels are crops of the original plots (file and page under each panel). Numbers: plot_inspection_2026-11-17/checks. 2026-11-17.', fontsize=9)
    y = 0.79
    for pid, title, cap, pan in P:
        fig.text(0.05, y, f'{pid}  {title}', fontsize=10); y -= 0.045
    pdf.savefig(fig); plt.close(fig)
    for pid, title, cap, pan in P:
        fig = plt.figure(figsize=(11.69, 8.27))
        fig.text(0.03, 0.955, f'{pid}  {title}', fontsize=13, fontweight='bold', va='center')
        import textwrap
        fig.text(0.03, 0.915, '\n'.join(textwrap.wrap(cap, 175)), fontsize=8.2, va='top')
        n = len(pan); nc = 2 if n in (2, 4) else n; nr = 2 if n == 4 else 1
        if n == 3 and pan[0][2] in (TOP,): nc, nr = 1, 3
        if n == 4 and pan[0][2] in (TOP,): nc, nr = 2, 2
        if n == 2 and pan[0][2] in (TOP,): nc, nr = 1, 2
        for k, (src, page, box, lab) in enumerate(pan):
            im = grab(src, page, box); im.save(f'{EX}/{pid}_{k + 1}.png')
            w = 0.94 / nc; h = 0.80 / nr; c = k % nc; r = k // nc
            ax = fig.add_axes([0.03 + c * w, 0.04 + (nr - 1 - r) * h + 0.035, w * 0.98, h - 0.045]); ax.imshow(im, interpolation='lanczos'); ax.axis('off')
            fig.text(0.03 + c * w, 0.04 + (nr - 1 - r) * h + 0.015, lab, fontsize=8.5, fontweight='bold')
        fig.text(0.97, 0.012, 'plot inspection 2026-11-17, code/inspect_patterns_gallery.py', fontsize=5, ha='right', color='#555')
        pdf.savefig(fig, dpi=200); plt.close(fig)
print('written', O + '/patterns_gallery.pdf', len(P) + 1, 'pages')
