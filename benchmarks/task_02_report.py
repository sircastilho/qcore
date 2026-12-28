"""Typeset the self-contained TASK 02 report and its vector diagnostics."""
import json
from xml.sax.saxutils import escape

from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle
from reportlab.platypus import PageBreak, Paragraph, Preformatted, SimpleDocTemplate, Spacer
from svglib.svglib import svg2rlg

from .task_01_report import INK, MARGIN, NAVY, TEAL, WIDTH, figure_size, register_fonts
from .task_01b_baseline import ROOT
from .task_01b_report import table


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
    canvas.drawString(MARGIN, 29, "TASK 02  /  MOLECULAR IDENTITY")
    canvas.drawRightString(width - MARGIN, 29, str(doc.page))


def build():
    register_fonts()
    body = ParagraphStyle("Body", fontName="Audit", fontSize=9.5, leading=14, textColor=INK, spaceAfter=9)
    title = ParagraphStyle("Title", parent=body, fontName="AuditBold", fontSize=24, leading=29, textColor=NAVY)
    subtitle = ParagraphStyle("Subtitle", parent=body, fontSize=12, leading=17, textColor=TEAL)
    heading = ParagraphStyle("Heading", parent=body, fontName="AuditBold", fontSize=13.4, leading=17,
                             textColor=NAVY, spaceBefore=9, keepWithNext=True)
    literal = ParagraphStyle("Command", parent=body, fontName="AuditMono", fontSize=8, leading=12, leftIndent=9)
    story = []
    commands = None
    for line in (ROOT / "reports/TASK_02_VALIDATION.md").read_text().splitlines():
        if line.startswith("```"):
            if commands is None:
                commands = []
            else:
                story.append(Preformatted("\n".join(commands), literal))
                commands = None
        elif commands is not None:
            commands.append(line)
        elif line.startswith("### "):
            story.append(Paragraph(escape(line[4:]), heading))
        elif line.startswith("## "):
            story.append(Paragraph(escape(line[3:]), subtitle))
        elif line.startswith("# "):
            story.append(Paragraph(escape(line[2:]), title))
        elif line:
            story.append(Paragraph(escape(line), body))

    figures = [
        ("identity_trace", "Figure 1. Synthetic structural identity and traceability",
         "Canonical source and model scope the residue and atom keys. Residue-level selection retains "
         "a consistent alternative in the crossed-occupancy witness. Expanded geometric selections "
         "intentionally repeat some atom associations while preserving the original union."),
        ("occupancy_accuracy_cost", "Figure 2. Candidate volumetric accuracy and cost",
         "Benchmarks show observed error, conservative bracket width and the computational work. "
         "Budget-limited midpoint results require an explicit resource status. The existing positive-volume "
         "production estimator was preserved."),
    ]
    for filename, name, caption in figures:
        path = ROOT / "figures/task_02" / (filename + ".svg")
        story.extend([PageBreak(), Paragraph(name, heading), figure_size(svg2rlg(str(path)), WIDTH),
                      Paragraph(caption, body)])
        if filename == "identity_trace":
            rows = [("Witness", "Original", "Corrected"),
                    ("Models in default selected dataset", "2", "1"),
                    ("Selected atoms", "14", "12"),
                    ("GLY competing alternates", "CA=A, C=B", "CA=A, C=A"),
                    ("mmCIF missing occupancy", "Rejected", "Retained as missing"),
                    ("Production identity xfails", "4", "0")]
            story.extend([Spacer(1, 8), table(rows, [238, 122, 132])])
        else:
            cases = json.loads((ROOT / "results/task_02_occupancy.json").read_text())["cases"]
            rows = [("8,193-box case", "Relative error", "Sphere/box checks", "Status")]
            labels = {"planar_cap": "Planar cap", "synthetic_dimers_54": "54 local spheres",
                      "synthetic_dimers_250": "250 local spheres"}
            for key, label in labels.items():
                sample = cases[key]["samples"][-1]
                rows.append((label, f"{sample['union_relative_error']:.4%}",
                             f"{sample['sphere_box_checks']:,}", "Resource limit"))
            story.extend([Spacer(1, 8), table(rows, [133, 109, 126, 124])])
    document = SimpleDocTemplate(str(ROOT / "reports/task_02.pdf"), pagesize=A4,
                                 leftMargin=MARGIN, rightMargin=MARGIN, topMargin=57, bottomMargin=54,
                                 title="Q-CoRe TASK 02 — Molecular identity validation", author="KonoLab")
    document.build(story, onFirstPage=frame, onLaterPages=frame)


if __name__ == "__main__":
    build()
