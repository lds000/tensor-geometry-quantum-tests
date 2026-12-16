"""Draw two overlapping triangular routes. Requires ReportLab."""

from math import atan2, degrees
from pathlib import Path

from reportlab.lib.colors import HexColor
from reportlab.pdfgen.canvas import Canvas


def draw():
    c = Canvas(
        str(Path(__file__).with_name("loops.pdf")), pagesize=(480, 150), invariant=True
    )
    c.setTitle("Two paths through the same station")
    c.setAuthor("lds000 research repository")
    navy, blue, orange, paper, white = map(
        HexColor, ("#152D41", "#265BA3", "#AB470C", "#F1F6F8", "#FFFFFF")
    )
    c.setFillColor(paper)
    c.roundRect(0, 0, 480, 150, 12, fill=1, stroke=0)

    def label(x, y, txt, size, ink):
        c.setFont("Helvetica-Bold", size)
        c.setFillColor(ink)
        c.drawCentredString(x, y, txt)

    def edge(start, end, color):
        x, y = start
        u, v = end
        c.setLineWidth(2.8)
        c.setStrokeColor(color)
        c.line(x, y, u, v)
        c.saveState()
        c.translate((x + u) / 2, (y + v) / 2)
        c.rotate(degrees(atan2(v - y, u - x)))
        c.setFillColor(color)
        tri = c.beginPath()
        tri.moveTo(7, 0)
        tri.lineTo(-5, 5)
        tri.lineTo(-5, -5)
        tri.close()
        c.drawPath(tri, fill=1, stroke=0)
        c.restoreState()

    center = (240, 75)
    for col, x, name, num in [(blue, 51, "A", 1), (orange, 429, "B", 3)]:
        top = (x, 126)
        base = (x, 24)
        edge(center, top, col)
        edge(top, base, col)
        edge(base, center, col)
        for k, (a, b) in enumerate((top, base)):
            c.setFillColor(col)
            c.circle(a, b, 12, stroke=0, fill=1)
            label(a, b - 4, str(num + k), 12, white)
        label(118 if x < 240 else 362, 70, "Loop " + name, 14, col)
    c.setFillColor(navy)
    c.circle(240, 75, 16, stroke=0, fill=1)
    label(240, 70, "0", 14, white)
    label(240, 111, "Shared station", 12, navy)
    label(240, 24, "Start and finish here", 11, navy)
    c.save()


if __name__ == "__main__":
    draw()
