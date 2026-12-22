"""Regenerate the optional vector illustration using ReportLab."""
from pathlib import Path
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
import reportlab
from os import environ

# The figure is shipped as a PDF, so this is only for regeneration.
paths = (environ.get('GREEK_FONT', ''), 'C:/Windows/Fonts/arial.ttf',
         '/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf',
         '/System/Library/Fonts/Supplemental/Arial.ttf')
greek = next(p for p in paths if Path(p).is_file())
pdfmetrics.registerFont(TTFont("Greek", greek))

font_dir = Path(reportlab.__file__).parent / 'fonts'
pdfmetrics.registerFont(TTFont('Body', str(font_dir / 'Vera.ttf')))
pdfmetrics.registerFont(TTFont('Head', str(font_dir / 'VeraBd.ttf')))
pdf = canvas.Canvas(str(Path(__file__).with_name('cores.pdf')),
                    pagesize=(440, 135), invariant=1, initialFontName='Body')
pdf.setTitle("Two five-colour contact models")
ink, teal, grey, red = '#173953', '#156367', '#505D64', '#984933'
white = '#FFFFFF'


def label(x, y, s, col=ink, size=9, font='Body', left=False):
    pdf.setFillColor(HexColor(col))
    pdf.setFont(font, size)
    (pdf.drawString if left else pdf.drawCentredString)(x, y, str(s))


def dot(x, y, s, color=ink, fill=white, radius=8):
    pdf.setLineWidth(1.2)
    pdf.setStrokeColor(HexColor(color))
    pdf.setFillColor(HexColor(fill))
    pdf.circle(x, y, radius, fill=1, stroke=1)
    label(x, y-3, s, color if fill == white else white, 9, 'Head')


def line(x, y, u, v, color=ink, w=1.2):
    pdf.setStrokeColor(HexColor(color))
    pdf.setLineWidth(w)
    pdf.line(x, y, u, v)


line(218, 3, 218, 132, '#BDC9CA', .6)
label(105, 122, 'Paired stars', ink, 10.2, 'Head')
label(333, 122, 'Affine plane of order four', ink, 10.2, 'Head')

# First and fifth colours of the paired-star construction.
ys = [102, 76, 50]
for y in ys:
    line(23, 76, 75, y, teal, 1.6)
    line(187, 76, 135, y, teal, 1.6)
    pdf.setDash(4, 2)
    line(75, y, 135, y, red)
    pdf.setDash()
pdf.setDash(4, 2)
pdf.bezier(23, 76, 17, 7, 193, 7, 187, 76)
pdf.setDash()
for x in (23, 187):
    dot(x, 76, '1', teal, teal, 9.5)
for i, y in enumerate(ys, 2):
    for x in (75, 135):
        dot(x, y, i, teal)
line(18, 10, 34, 10, teal, 1.6)
label(39, 7, 'First colour', grey, left=True)
pdf.setDash(4, 2)
line(105, 10, 121, 10, red)
pdf.setDash()
label(126, 7, 'Matching colour', grey, left=True)


def mul(x, y):
    a, b = x & 1, x >> 1
    c, d = y & 1, y >> 1
    return (a*c ^ b*d) + 2*(a*d ^ b*c ^ b*d)


# Each numbered point is on one of the five lines through the origin.
colors = [teal, '#294F82', red, '#774574', '#80621C']
for x in range(4):
    for y in range(4):
        u, v = 240+25*x, 101-23*y
        if not x and not y:
            dot(u, v, 'O', ink, ink)
        else:
            i = 4 if x == 0 else next(j for j in range(4) if mul(x, j) == y)
            dot(u, v, i+1, colors[i])
for j, val in enumerate(('Horizontal', 'Slope 1', 'Slope w', 'Slope w + 1', 'Vertical')):
    y = 102-16*j
    label(346, y-3, j+1, colors[j], 9, 'Head')
    if j in (2, 3):
        label(358, y-3, 'Slope', grey, 9, left=True)
        label(386, y-3, '\u03c9', grey, 9.4, 'Greek', left=True)
        if j == 3:
            label(394, y-3, '+ 1', grey, 9, left=True)
    else:
        label(358, y-3, val, grey, 9, left=True)
label(333, 7, 'Five directions through O', grey)
pdf.showPage()
pdf.save()
