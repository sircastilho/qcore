"""Typeset the self-contained TASK 03 report and its vector diagnostics."""

from xml.sax.saxutils import escape

from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle
from reportlab.platypus import PageBreak, Paragraph, Preformatted, SimpleDocTemplate, Spacer
from svglib.svglib import svg2rlg

from .task_01_report import INK, MARGIN, NAVY, TEAL, WIDTH, figure_size, register_fonts
from .task_03_6iqz import ROOT
from io import BytesIO
from matplotlib import mathtext


def frame(canvas, doc):
    width, height = A4
    canvas.setStrokeColor(TEAL)
    canvas.line(MARGIN, height - 44, width - MARGIN, height - 44)
    canvas.line(MARGIN, 43, width - MARGIN, 43)
    canvas.setFillColor(NAVY)
    canvas.setFont("AuditBold", 8)
    canvas.drawString(MARGIN, height - 33, "KONOLAB  /  Q-CoRe")
    canvas.drawRightString(width - MARGIN, height - 33, "SCIENTIFIC SOFTWARE VALIDATION")
    canvas.setFont("Audit", 8)
    canvas.drawString(MARGIN, 29, "TASK 03  /  METAL COORDINATION")
    canvas.drawRightString(width - MARGIN, 29, str(doc.page))


def build():
    register_fonts()
    body = ParagraphStyle("Body", fontName="Audit", fontSize=9.3, leading=13.2, textColor=INK, spaceAfter=9)
    title = ParagraphStyle("Title", parent=body, fontName="AuditBold", fontSize=24, leading=29, textColor=NAVY)
    subtitle = ParagraphStyle("Subtitle", parent=body, fontSize=12, leading=17, textColor=TEAL)
    heading = ParagraphStyle("Heading", parent=body, fontName="AuditBold", fontSize=13.4, leading=17,
                             textColor=NAVY, spaceBefore=9, keepWithNext=True)
    literal = ParagraphStyle("Command", parent=body, fontName="AuditMono", fontSize=8, leading=12, leftIndent=9)
    story = []
    commands = None
    documents = ["METAL_COORDINATION", "VALIDATION"]
    text = "\n---\n".join((ROOT / f"reports/TASK_03_{doc}.md").read_text() for doc in documents)
    for line in text.splitlines():
        if line.startswith("```"):
            if commands is None:
                commands = []
            else:
                story.append(Preformatted("\n".join(commands), literal))
                commands = None
        elif commands is not None:
            commands.append(line)
        elif line == "---":
            story.append(PageBreak())
        elif line.startswith("!["):
            caption, path = line[2:-1].split("](")
            drawing = svg2rlg(str(ROOT / "reports" / path))
            story.append(figure_size(drawing, WIDTH))
            story.append(Paragraph(escape(caption), ParagraphStyle("Caption",parent=body,
                                   fontSize=8.5,leading=11,textColor=TEAL,spaceBefore=4)))
        elif line.startswith("$$"):
            vector = BytesIO()
            mathtext.math_to_image(line[1:-1], vector, format="svg", color="#142c45")
            vector.seek(0)
            drawing = svg2rlg(vector)
            story.extend([figure_size(drawing, drawing.width * 1.18), Spacer(1, 7)])
        elif line:
            style = heading if line.startswith("###") else subtitle if line.startswith("##") else title if line.startswith("#") else body
            story.append(Paragraph(escape(line.lstrip("# ")), style))
    doc = SimpleDocTemplate(str(ROOT/"reports/task_03.pdf"),pagesize=A4,
                            title="Q-CoRe | Metal centers and coordination",author="KonoLab",
                            topMargin=54,bottomMargin=54,leftMargin=MARGIN,rightMargin=MARGIN)
    doc.build(story,onFirstPage=frame,onLaterPages=frame)


if __name__ == "__main__":
    build()
