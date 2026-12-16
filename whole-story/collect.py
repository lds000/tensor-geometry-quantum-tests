"""Make the archival PDF with an interactive contents page and local destinations."""

import argparse
from io import BytesIO
from pathlib import Path

import pymupdf as pdf
from reportlab.lib.colors import HexColor
from reportlab.pdfgen.canvas import Canvas

ROOT = Path(__file__).resolve().parents[1]
TITLE = "What can shared information explain?"
PARTS = [
    (
        "paper",
        "01",
        "From tensor geometry to detector clicks",
        "The Bell test, published photon counts and the rule that failed",
    ),
    (
        "reconstruction",
        "02",
        "From shared records to a free quantum wave",
        "Complex amplitudes, a causal cone and a six-direction speed test",
    ),
    (
        "interaction",
        "03",
        "Gravity, gauge fields and a missing current",
        "Local balance, four changes of a field and an electron mass check",
    ),
    (
        "shtukas",
        "03.1",
        "Absolute shtukas and closed paths",
        "What a round trip sees and how a prime-based model can fail",
    ),
    (
        "two-loops",
        "04",
        "Can masses reveal a network's symmetry?",
        "Four measurements and two networks with the same twenty masses",
    ),
]


STUDY_FIVE = (
    "unification",
    "05",
    "Can one rule select the forces and their strengths?",
    "A memory constraint, an anomaly calculation and a test of Newton's constant",
)


def cover(starts, parts, version):
    buf = BytesIO()
    c = Canvas(buf, pagesize=(612, 792), invariant=True)
    ink = HexColor("#152D41")
    teal = HexColor("#006D66")

    def label(x, y, txt, size, font="Helvetica", color=ink):
        c.setFont(font, size)
        c.setFillColor(color)
        c.drawString(x, y, txt)

    def line(y):
        c.setStrokeColor(HexColor("#BBCECE"))
        c.setLineWidth(0.7)
        c.line(54, y, 558, y)

    bold = "Helvetica-Bold"
    label(54, 738, "QUANTUM FOUNDATIONS", 10, bold, teal)
    label(410, 738, f"COLLECTED PAPERS    {version}", 10, bold, teal)
    line(722)
    label(54, 671, "What can shared", 35, bold)
    label(54, 630, "information explain?", 35, bold)
    label(
        55,
        594,
        "From photon detection to the strengths of the forces"
        if version == "5.0"
        else "From the probabilities of a photon detector to the symmetry of two loops",
        14,
        "Times-Italic",
        teal,
    )
    label(
        55,
        552,
        "Select a paper or use the PDF bookmarks. The printed page numbers restart in each paper.",
        11,
    )
    label(55, 532, "The numbers at right refer to pages in this volume.", 11)
    regions = []
    for index, (_, code, title, subtitle) in enumerate(parts):
        spacing = 59 if version == "5.0" else 71
        y = 477 - index * spacing
        line(y + 26)
        label(55, y, code, 12, bold, teal)
        label(105, y, title, 15, bold)
        label(105, y - 19, subtitle, 10.8)
        label(531, y, str(starts[index] + 1), 13, bold, teal)
        regions.append(pdf.Rect(54, 792 - y - 24, 558, 792 - y + spacing - 29))
    line(151)
    label(
        55,
        126,
        "These exploratory studies test specific models. Their assumptions and open questions",
        11,
    )
    label(
        55,
        110,
        "are part of the results. No new laboratory discovery or unified physical theory is claimed.",
        11,
    )
    label(55, 68, "lds000 research repository   /   16 December 2026", 10, bold, teal)
    label(368, 68, "AI-assisted    /    Not peer reviewed", 10, bold, teal)
    c.save()
    return buf.getvalue(), regions


def build(study_five=False):
    version = "5.0" if study_five else "4.0"
    parts = PARTS + [STUDY_FIVE] if study_five else PARTS
    docs = [pdf.open(ROOT / folder / "main.pdf") for folder, *_ in parts]
    starts = []
    page = 1
    for doc in docs:
        starts.append(page)
        page += len(doc)
    content, regions = cover(starts, parts, version)
    out = pdf.open(stream=content, filetype="pdf")
    toc = [[1, "Contents", 1]]
    for start, (_, num, title, _), doc in zip(starts, parts, docs):
        out.insert_pdf(doc, links=False)
        toc.append([1, f"{num}   {title}", start + 1])
        toc.extend([level + 1, name, start + p] for level, name, p in doc.get_toc())
    for box, first in zip(regions, starts):
        out[0].insert_link(
            {"kind": pdf.LINK_GOTO, "page": first, "to": pdf.Point(0, 0), "from": box}
        )
    expected = len(parts)
    for start, doc in zip(starts, docs):
        for p in doc:
            for link in p.get_links():
                # Convert names before combining files to prevent collisions such as cite.first.
                entry = {"from": link["from"]}
                if link["kind"] == pdf.LINK_NAMED:
                    dest = link["page"]
                    point = link["to"] * doc[dest].transformation_matrix
                    entry.update(kind=pdf.LINK_GOTO, page=dest + start, to=point)
                elif link["kind"] == pdf.LINK_URI:
                    entry.update(kind=pdf.LINK_URI, uri=link["uri"])
                elif link["kind"] == pdf.LINK_GOTO:
                    entry.update(
                        kind=pdf.LINK_GOTO, page=link["page"] + start, to=link["to"]
                    )
                else:
                    raise ValueError(link)
                out[start + p.number].insert_link(entry)
                expected += 1
    out.set_toc(toc, collapse=1)
    out.set_metadata(
        {
            "title": TITLE,
            "subject": f"Collected studies, version {version}",
            "author": "lds000 research repository",
        }
    )
    output = (
        ROOT / ("unification" if study_five else "whole-story") / "collected-papers.pdf"
    )
    out.save(output, garbage=3, deflate=True)
    with pdf.open(output) as check:
        assert len(check) == page
        links = [entry for p in check for entry in p.get_links()]
        assert len(links) == expected and len(check.get_toc()) == len(toc)
        assert all(
            0 <= link["page"] < page for link in links if link["kind"] == pdf.LINK_GOTO
        )
        for doc, start in zip(docs, starts):
            for source in doc:
                target = check[start + source.number]
                assert source.get_text() == target.get_text()
                assert (
                    source.get_pixmap(matrix=pdf.Matrix(0.6, 0.6)).digest
                    == target.get_pixmap(matrix=pdf.Matrix(0.6, 0.6)).digest
                )
        print(f"Verified {page} pages, {len(links)} links and {len(toc)} bookmarks.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--study-five",
        action="store_true",
        help="Include the unification study and write to unification/.",
    )
    build(parser.parse_args().study_five)
