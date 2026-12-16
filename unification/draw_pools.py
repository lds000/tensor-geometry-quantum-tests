"""Fixed-occupation messages and the size of their carrier, as a vector PDF."""

from pathlib import Path
from itertools import combinations
from reportlab.lib.colors import HexColor
from reportlab.pdfgen.canvas import Canvas


def draw():
    path = Path(__file__).with_name("pools.pdf")
    c = Canvas(str(path), pagesize=(504, 140), invariant=True)
    c.setTitle("Three slots or four?")
    c.setAuthor("lds000 research repository")
    navy, teal, rust, white, pale, sand = [
        HexColor(t)
        for t in ("#152D41", "#006D66", "#994319", "#FFFFFF", "#ECF6F4", "#FFF2E9")
    ]

    def label(x, y, s, col, size=12):
        c.setFillColor(col)
        c.setFont("Helvetica-Bold", size)
        c.drawCentredString(x, y, s)

    for x, chars, col, fill in [(123, "ABC", teal, pale), (381, "ABCD", rust, sand)]:
        c.setFillColor(fill)
        c.roundRect(x - 123, 0, 246, 140, 10, fill=1, stroke=0)
        n = len(chars)
        label(x, 119, f"{n} slots", navy, 13)
        for i, ch in enumerate(chars):
            center = x + 36 * (i - (n - 1) / 2)
            c.setFillColor(col)
            c.circle(center, 94, 12, stroke=0, fill=1)
            label(center, 90, ch, white)
        pairs = ["".join(t) for t in combinations(chars, 2)]
        for i, pair in enumerate(pairs):
            center = x + 38 * (i - (len(pairs) - 1) / 2)
            c.setFillColor(white)
            c.setStrokeColor(col)
            c.roundRect(center - 15, 47, 30, 20, 4, fill=1, stroke=1)
            label(center, 53, pair, col, 11)
        label(x, 17, f"{len(pairs)} pairs to remember", navy)
    c.save()


if __name__ == "__main__":
    draw()
