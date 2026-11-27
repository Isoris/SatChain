#!/usr/bin/env python3
"""Three editable 16:9 slides (native shapes): the four levels, the proposed fork after step 03, and where the run stands.
usage: python make_fork_slides.py"""
import os
from pptx import Presentation
from pptx.util import Inches, Pt
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_SHAPE, MSO_CONNECTOR
from pptx.enum.text import PP_ALIGN, MSO_ANCHOR

HERE = os.path.dirname(os.path.abspath(__file__))
C = lambda h: RGBColor.from_string(h)
INK, GREY, GREEN, TEAL, TEAL2, BLUE, ORANGE, PALE, RED, PURPLE, WHITE = (C(x) for x in ('1F2A33', 'DFE1E3', '649B82', '7AA7AA', '98B6B9', 'B3CAE6', 'D98B45', 'F6E7D8', 'B3261E', '5B4A8A', 'FFFFFF'))
prs = Presentation()
prs.slide_width, prs.slide_height = Inches(13.333), Inches(7.5)


def slide(title):
    s = prs.slides.add_slide(prs.slide_layouts[6])
    text(s, 0.2, 0.1, 12.9, 0.8, title, 34, INK, bold=True, align=PP_ALIGN.LEFT)
    return s


def text(s, x, y, w, h, t, size, colour, bold=False, align=PP_ALIGN.CENTER):
    tb = s.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h)); tf = tb.text_frame; tf.word_wrap = True; tf.vertical_anchor = MSO_ANCHOR.MIDDLE
    p = tf.paragraphs[0]; p.alignment = align; r = p.add_run(); r.text = t; r.font.size = Pt(size); r.font.bold = bold; r.font.color.rgb = colour
    return tb


def box(s, x, y, w, h, t, fill, size=20, colour=WHITE, dashed=False, line=None):
    b = s.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(x), Inches(y), Inches(w), Inches(h)); b.adjustments[0] = 0.08; b.shadow.inherit = False
    if fill is None:
        b.fill.background()
    else:
        b.fill.solid(); b.fill.fore_color.rgb = fill
    if line is None:
        b.line.fill.background()
    else:
        b.line.color.rgb = line; b.line.width = Pt(2.25)
        if dashed:
            b.line.dash_style = 4
    tf = b.text_frame; tf.word_wrap = True; tf.margin_left = tf.margin_right = Inches(0.04); tf.vertical_anchor = MSO_ANCHOR.MIDDLE
    for k, part in enumerate(t.split('\n')):
        p = tf.paragraphs[0] if k == 0 else tf.add_paragraph(); p.alignment = PP_ALIGN.CENTER
        r = p.add_run(); r.text = part; r.font.size = Pt(size if k == 0 else size - 5); r.font.color.rgb = colour; r.font.bold = k == 0
    return b


def arrow(s, x1, y1, x2, y2):
    c = s.shapes.add_connector(MSO_CONNECTOR.STRAIGHT, Inches(x1), Inches(y1), Inches(x2), Inches(y2)); c.line.color.rgb = C('7F8C95'); c.line.width = Pt(2.25)
    ln = c.line._get_or_add_ln()
    from pptx.oxml.ns import qn
    end = ln.makeelement(qn('a:tailEnd'), {'type': 'triangle'}); ln.append(end)


# 1. four levels
s = slide('One array, four scales')
lab = lambda y, t: text(s, 0.2, y, 4, 0.4, t, 20, INK, align=PP_ALIGN.LEFT)
lab(1.05, '1  Chromosome'); box(s, 0.35, 1.55, 12.6, 0.55, '', GREY); box(s, 5.1, 1.45, 3.1, 0.75, 'SAT array', GREEN, 28)
lab(2.45, '2  Array and family')
for i in range(7):
    box(s, 0.35 + i * 1.8, 2.95, 1.65, 0.95, 'SAT', TEAL if i % 2 == 0 else TEAL2, 28)
lab(4.1, '3  Repeated modules')
for i in range(3):
    x = 0.35 + i * 4.25
    box(s, x, 4.6, 2.9, 0.95, '(CA)n', BLUE, 28, C('17395C')); box(s, x + 2.9, 4.6, 1.05, 0.95, 'E', ORANGE, 28)
lab(5.75, '4  Sequences and variants')
for i, (t_, f) in enumerate([('(CA)35', BLUE), ('GCACAGCTT', PALE), ('(CA)28', BLUE), ('E variant', PALE)]):
    box(s, 0.35 + i * 2.2, 6.25, 2.05, 0.65, t_, f, 20, INK)
text(s, 9.3, 6.2, 3.8, 0.8, 'Concept, not one locus', 16, C('5F6B73'))

# 2. the fork
s = slide('Two paths after step 03 (proposed)')
box(s, 4.9, 1.05, 3.5, 0.75, 'Candidate arrays', C('44606F'), 22)
box(s, 4.9, 2.1, 3.5, 0.75, 'Step 03: monomer copies', C('44606F'), 22)
box(s, 4.9, 3.15, 3.5, 0.75, 'Route by unit size', None, 22, PURPLE, True, PURPLE)
arrow(s, 6.65, 1.8, 6.65, 2.1); arrow(s, 6.65, 2.85, 6.65, 3.15)
arrow(s, 5.4, 3.9, 3.2, 4.35); arrow(s, 7.9, 3.9, 10.1, 4.35)
for x, head, col, steps in ((1.2, 'Satellite DNA, 100 bp or more', C('1B6CA8'), ['Families and letters', 'Runs and catalogue', 'Architecture']),
                            (8.1, 'Micro and mini repeats', C('A8541B'), ['Compound (CA)n regions', 'E elements', 'Modules and periods'])):
    text(s, x - 0.3, 4.3, 4.6, 0.4, head, 20, col, bold=True)
    for i, t_ in enumerate(steps):
        box(s, x, 4.8 + i * 0.62, 4.0, 0.52, t_, col, 18)
box(s, 4.9, 6.72, 3.5, 0.65, 'One locus table', PURPLE, 22)
arrow(s, 5.2, 6.55, 5.6, 6.72); arrow(s, 8.1, 6.55, 7.7, 6.72)

# 3. where the run stands
s = slide('The run stops at gdefs')
steps = [('Arrays', 'kept', GREEN), ('Step 03', 'done', GREEN), ('Definitions', 'done', GREEN), ('gdefs gate', 'stopped here', RED), ('Catalogue', 'not run', GREY), ('Topology', 'not run', GREY), ('Architecture', 'not run', GREY)]
for i, (a, b_, col) in enumerate(steps):
    box(s, 0.25 + i * 1.87, 2.7, 1.65, 1.3, f'{a}\n{b_}', col, 19, INK if col == GREY else WHITE)
    if i:
        arrow(s, 0.25 + i * 1.87 - 0.22, 3.35, 0.25 + i * 1.87, 3.35)
text(s, 0.25, 4.6, 12.8, 0.6, 'Later results come from v4.9', 26, INK)
text(s, 0.25, 5.4, 12.8, 0.6, 'Gar gap file needs fixing', 26, RED)

out = os.path.join(HERE, 'SatChain_levels_fork_status_2026-11-25.pptx')
prs.save(out)
print('saved', out)
