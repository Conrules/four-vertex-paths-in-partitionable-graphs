"""Regenerate the affine constructions in Section 17."""
from pathlib import Path

import reportlab
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas

font_dir = Path(reportlab.__file__).parent / 'fonts'
for font, name in [('Vera', 'Text'), ('VeraBd', 'Bold')]:
    pdfmetrics.registerFont(TTFont(name, str(font_dir / (font + '.ttf'))))

g = canvas.Canvas(str(Path(__file__).with_suffix('.pdf')), pagesize=(438, 161),
                  initialFontName='Text', invariant=1)
g.setTitle("Three integer packings in the affine plane of order four")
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



def mul(x, y):
    a, b, c, d = x & 1, x >> 1, y & 1, y >> 1
    return (a*c ^ b*d) + 2*(a*d ^ b*c ^ b*d)


points = [(x, y) for y in range(4) for x in range(4)]
lines = [[(x, mul(m, x) ^ c) for x in range(4)] for m in range(4)
         for c in range(4)] + [[(c,y) for y in range(4)] for c in range(4)]
conic = {p for p in points for x,y in [p] if
         (mul(x,x) ^ mul(x,y) ^ mul(2, mul(y,y))) == 1} | {(0,0)}
assert len(conic) == 6 and len(set(map(frozenset,lines))) == 20
values = [{p:int(p in conic) for p in points},
          {p:-int(0 in p) for p in points},
          {(x,y):-int(x==0)-int(y==0) for x,y in points}]
assert [sum(t.values()) for t in values] == [6, -7, -8]
for row, pts in enumerate(lines):
    assert sum(values[0][p] for p in pts) <= 2
    assert sum(values[1][p] for p in pts) <= -1
    special = int(row // 4 in (1,2,3))
    assert sum(values[2][p] for p in pts)+special <= -1

for x in (146,292):
    line(x, 3, x, 156)
cols = {1:teal, 0:'#EDF1F4', -1:'#406382', -2:'#934536'}
for j, (title, start, note) in enumerate(
        [('Path, 4a + 3', 'Start at a', 'Six extra vertices'),
         ('Path, 4a + 4', 'Start at a + 1', 'Seven vertices removed'),
         ('Cycle, 4a + 4', 'Start at a + 1', 'Three special vertices')]):
    middle = 73 + 146*j
    label(middle, 146, title, 10, ink, 'Bold', True)
    label(middle, 131, start, 9, muted, 'Text', True)
    for x,y in points:
        val = values[j][(x,y)]
        X, Y = middle - 52 + x*26, 21+(3-y)*26
        g.setFillColor(HexColor(cols[val]))
        g.rect(X+1,Y+1,24,24,stroke=0,fill=1)
        label(X+13, Y+9.8, {1:'+1', 0:'0', -1:'-1', -2:'-2'}[val],
              9, paper if val else muted, 'Bold' if val else 'Text', True)
    label(middle, 5, note, 8.6, muted, 'Text', True)
g.showPage()
g.save()
