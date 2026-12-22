"""Regenerate the ordered contact areas in the guide."""
from pathlib import Path

import reportlab
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas

font_dir = Path(reportlab.__file__).parent / 'fonts'
for font, name in [('Vera', 'Text'), ('VeraBd', 'Bold')]:
    pdfmetrics.registerFont(TTFont(name, str(font_dir / (font + '.ttf'))))

g = canvas.Canvas(str(Path(__file__).with_suffix('.pdf')), pagesize=(438, 151),
                  initialFontName='Text', invariant=1)
g.setTitle("Counting allowed contacts within one block")
ink, teal, muted = '#173953', '#156367', '#505D64'
paper, pale, quiet = '#FFFFFF', '#E5EBEE', '#C6D1D6'


def label(x, y, txt, size=9.25, colour=ink, face='Text', centre=False):
    g.setFont(face, size)
    g.setFillColor(HexColor(colour))
    (g.drawCentredString if centre else g.drawString)(x, y, txt)


def line(x, y, x2, y2):
    g.setLineWidth(.65)
    g.setStrokeColor(HexColor(quiet))
    g.line(x, y, x2, y2)


roles = ('S', 'Q', 'I')
widths = (21, 42, 63)
charge = (2, 1, 0)
y = 130
for i, h in enumerate(widths):
    y -= h
    label(16, y + h / 2 - 3, roles[i], 9.25, ink, 'Bold', True)
    x = 31
    for j, w in enumerate(widths):
        if not i:
            label(x+w/2, 136, roles[j], 9.25, ink, 'Bold', True)
        yes = charge[i] + charge[j] >= 2
        g.setFillColor(HexColor(teal if yes else pale))
        g.rect(x + .55, y + .55, w - 1.1, h - 1.1, fill=1, stroke=0)
        label(x+w/2, y+h/2-3, str(charge[i] + charge[j]), 9.25,
              paper if yes else muted, 'Bold' if yes else 'Text', True)
        x += w

line(184, 4, 184, 146)
cols = (204, 340, 399)
for i, value in enumerate(('Role', 'Mass', 'Charge')):
    label(cols[i], 130, value, 9.25, ink, 'Bold', i > 0)
line(204, 123, 430, 123)
for i, row in enumerate([('Centre  S', '1/2', '2'), ('Middle  Q', '1', '1'),
                         ('Leaf  I', '3/2', '0')]):
    for j, value in enumerate(row):
        label(cols[j], 106 - 19*i, value, 9.25, muted, 'Text', j > 0)
line(204, 59, 430, 59)
for j, (txt, value, fill) in enumerate([('Contact', '15/4', teal),
                                        ('No contact', '21/4', pale)]):
    y = 36-20*j
    g.setFillColor(HexColor(fill))
    g.rect(204, y, 10, 10, fill=1, stroke=0)
    label(224, y+1, txt, 9.25, ink, 'Text')
    label(399, y+1, value, 9.25, ink, 'Bold', True)
g.showPage()
g.save()
