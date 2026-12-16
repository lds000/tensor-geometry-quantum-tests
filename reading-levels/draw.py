"""Vector diagrams for the reading editions. Run with reportlab installed."""

from math import cos, sin, pi
from pathlib import Path
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor

HERE = Path(__file__).resolve().parent
NAVY, TEAL, GOLD, PALE, BLUE, WHITE = map(
    HexColor, ["#152D41", "#00766F", "#B04B19", "#EDF6F6", "#3D62A0", "#FFFFFF"]
)


def diagram(filename, title, h):
    c = Canvas(str(HERE / filename), pagesize=(450, h), invariant=True)
    c.setTitle(title)
    c.setAuthor("lds000 research repository")
    c.setFillColor(PALE)
    c.roundRect(0, 0, 450, h, 11, fill=1, stroke=0)
    c.setLineCap(1)
    c.setLineJoin(1)
    return c


def arrow(c, x, y, angle, color=TEAL, size=4):
    c.saveState()
    c.translate(x, y)
    c.rotate(angle)
    p = c.beginPath()
    p.moveTo(size + 2, 0)
    p.lineTo(-size, size)
    p.lineTo(-size, -size)
    p.close()
    c.setFillColor(color)
    c.drawPath(p, fill=1, stroke=0)
    c.restoreState()


def label(c, x, y, t, color=NAVY, size=10):
    c.setFillColor(color)
    c.setFont("Helvetica-Bold", size)
    c.drawCentredString(x, y, t)


def paths():
    c = diagram(
        "routes.pdf", "Two routes from one source to the same pair of detectors", 92
    )
    c.setLineWidth(2.1)
    c.setStrokeColor(NAVY)
    c.line(47, 46, 91, 46)
    for y, col, word in [(73, TEAL, "A"), (19, BLUE, "B")]:
        c.setStrokeColor(col)
        c.bezier(91, 46, 111, y, 136, y, 163, y)
        c.line(163, y, 223, y)
        c.bezier(223, y, 250, y, 275, y, 295, 46)
        arrow(c, 205, y, 0, col)
        label(c, 159, y + (-15 if y > 45 else 7), word, col)
        c.setStrokeColor(NAVY)
        c.line(295, 46, 343, y)
        c.line(343, y, 367, y)
        c.setFillColor(WHITE)
        c.roundRect(366, y - 8, 17, 16, 4, fill=1, stroke=1)
        label(c, 414, y - 3, "Exit 1" if y > 45 else "Exit 2", NAVY, 10)
    for x in (91, 295):
        c.setFillColor(WHITE)
        c.circle(x, 46, 6, fill=1, stroke=1)
    c.setFillColor(GOLD)
    c.circle(42, 46, 7, stroke=0, fill=1)
    label(c, 42, 24, "Source")
    c.save()


def hands():
    c = diagram(
        "phase.pdf", "Relative phase and probability at the comparison port", 132
    )
    for j, word in enumerate(["Aligned", "Quarter turn", "Half turn"]):
        cx = 76 + 149 * j
        label(c, cx, 110, word, size=11)
        if j:
            c.setStrokeColor(HexColor("#CADFDE"))
            c.setLineWidth(0.8)
            c.line(cx - 74, 16, cx - 74, 116)
        for x, a, color in [
            (cx - 26, pi / 2, TEAL),
            (cx + 26, pi / 2 - j * pi / 2, BLUE),
        ]:
            c.setLineWidth(1.3)
            c.setFillColor(WHITE)
            c.setStrokeColor(color)
            c.circle(x, 74, 20, fill=1, stroke=1)
            c.setLineWidth(2.5)
            dx, dy = 12 * cos(a), 12 * sin(a)
            c.line(x, 74, x + dx, 74 + dy)
            arrow(c, x + dx, 74 + dy, 180 * a / pi, color, 3)
        label(c, cx, 29, ["0 in 100", "50 in 100", "100 in 100"][j], NAVY, 12)
        label(c, cx, 13, "expected at Exit 2", TEAL, 9)
    c.save()


if __name__ == "__main__":
    paths()
    hands()
