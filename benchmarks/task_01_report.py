"""Compose the consolidated TASK 01 PDF from the validation narrative and vector figures."""
from io import BytesIO
from pathlib import Path
from xml.sax.saxutils import escape

from matplotlib import mathtext
from matplotlib.font_manager import findfont
from reportlab.lib import colors
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import PageBreak, Paragraph, Preformatted, SimpleDocTemplate, Spacer, Table, TableStyle
from svglib.svglib import svg2rlg

ROOT = Path(__file__).resolve().parents[1]
NAVY = colors.HexColor("#142c45")
TEAL = colors.HexColor("#17656e")
INK = colors.HexColor("#293747")
MARGIN = 47
WIDTH = A4[0] - 2 * MARGIN - 12
EQUATIONS = (
    r"$\Delta=\frac{b-a}{N},\quad x_i=a+i\Delta,\quad "
    r"i(x)=\min(N-1,\lfloor(x-a)/\Delta\rfloor)$",
    r"$A_C=\{a\in A:\,\mathbf{r}_a\in C\},\quad "
    r"R_C=\{r:A_r\cap A_C\ne\varnothing\},\quad E_C=\bigcup_{r\in R_C}A_r$",
    r"$\sum_C\mathbf{1}(a\in A_C)=1,\quad "
    r"\sum_C|A_C|=|A|,\quad \bigcup_C E_C=A$",
    r"$m_a=\sum_C\mathbf{1}(a\in E_C),\quad F_{\mathrm{exp}}=\frac{\sum_C|E_C|}{|A|},"
    r"\quad J(C,D)=\frac{|E_C\cap E_D|}{|E_C\cup E_D|}$",
)
FIGURES = (
    ("01_boundary_ownership", "Figure 1. Boundary conventions",
     "Filled symbols indicate included endpoints. The proposed right-cell rule is shown in blue. "
     "Alpha duplicates the interior endpoint in red. Orange shows the shifted modern ownership "
     "band magnified around x = 1, with ε = 10⁻⁹ coordinate units."),
    ("02_conservation_and_precision", "Figure 2. Conservation, precision and zero span",
     "The exact half-open reference assigns every probe once. Alpha gives the internal point "
     "two memberships. One-step binary64 displacements expose a difference between the shifted "
     "modern threshold and the exact reference. The zero-span diagram shows legal slots and "
     "the owner under the preserve and collapse policies. The rejection policy raises an error."),
    ("03_residue_selection", "Figure 3. Residue completion and intentional overlap",
     "The selected residue R has atoms in all three geometric cells. Expansion from the middle "
     "cell restores R outside its original box. Cells 1 and 2 share the same full residue selection "
     "and Jaccard similarity of 1. Atom S1 belongs to a separate single-atom selected residue."),
)


def register_fonts():
    pdfmetrics.registerFont(TTFont("Audit", findfont("DejaVu Sans")))
    pdfmetrics.registerFont(TTFont("AuditBold", findfont("DejaVu Sans:bold")))
    pdfmetrics.registerFont(TTFont("AuditMono", findfont("DejaVu Sans Mono")))


def figure_size(drawing, width):
    scale = width / drawing.width
    drawing.scale(scale, scale)
    drawing.width *= scale
    drawing.height *= scale
    drawing.hAlign = "CENTER"
    return drawing


def footer(canvas, document):
    width, height = A4
    canvas.setStrokeColor(TEAL)
    canvas.line(MARGIN, height - 44, width - MARGIN, height - 44)
    canvas.setFillColor(NAVY)
    canvas.setFont("AuditBold", 8)
    canvas.drawString(MARGIN, height - 33, "KONOLAB  /  Q-CoRe")
    canvas.drawRightString(width - MARGIN, height - 33, "SCIENTIFIC SOFTWARE VALIDATION")
    canvas.setStrokeColor(colors.HexColor("#c9d4de"))
    canvas.line(MARGIN, 43, width - MARGIN, 43)
    canvas.setFont("Audit", 8)
    canvas.drawString(MARGIN, 29, "TASK 01  /  SYNTHETIC VALIDATION  /  BASELINE 3f54391")
    canvas.drawRightString(width - MARGIN, 29, str(document.page))


def build_report():
    register_fonts()
    body = ParagraphStyle("Body", fontName="Audit", fontSize=9.5, leading=14,
                          textColor=INK, spaceAfter=8)
    bullet = ParagraphStyle("Bullet", parent=body, leftIndent=14, firstLineIndent=-11)
    title = ParagraphStyle("Title", parent=body, fontName="AuditBold", fontSize=23,
                           leading=29, textColor=NAVY, spaceAfter=7)
    subtitle = ParagraphStyle("Subtitle", parent=body, fontSize=12, leading=17,
                              textColor=TEAL, spaceAfter=14)
    heading = ParagraphStyle("Heading", parent=body, fontName="AuditBold",
                             fontSize=13.4, leading=17, textColor=NAVY, spaceBefore=9,
                             spaceAfter=6, keepWithNext=True)
    literal = ParagraphStyle("Command", parent=body, fontName="AuditMono",
                             fontSize=8, leading=12, leftIndent=8,
                             backColor=colors.HexColor("#ecf2f6"))
    story = []
    commands = None
    narrative = ROOT / "reports" / "TASK_01_VALIDATION.md"
    for line in narrative.read_text().splitlines():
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
            if line.startswith("### 2."):
                for equation in EQUATIONS:
                    vector = BytesIO()
                    mathtext.math_to_image(equation, vector, format="svg", color="#142c45")
                    vector.seek(0)
                    drawing = svg2rlg(vector)
                    story.append(figure_size(drawing, min(WIDTH, drawing.width * 1.18)))
                    story.append(Spacer(1, 6))
        elif line.startswith("## "):
            story.append(Paragraph(escape(line[3:]), subtitle))
        elif line.startswith("# "):
            story.append(Paragraph(escape(line[2:]), title))
        elif line.startswith("- "):
            story.append(Paragraph("• " + escape(line[2:]), bullet))
        elif line:
            story.append(Paragraph(escape(line), body))

    for name, label, caption in FIGURES:
        story.extend([PageBreak(), Paragraph(escape(label), heading)])
        path = ROOT / "figures" / "task_01" / f"{name}.svg"
        drawing = svg2rlg(str(path))
        story.append(figure_size(drawing, WIDTH))
        story.append(Paragraph(escape(caption), body))

    story.append(Paragraph("Selected validation cases", heading))
    rows = [
        ("Synthetic case", "Operation", "Reference", "Primary / Studio", "Alpha"),
        ("Cubic lattice, 27 atoms", "Geometric", "27", "27", "64"),
        ("Singleton, 24 grid slots", "Geometric", "1", "1", "24"),
        ("Extreme finite span, 3 atoms", "Geometric", "3", "0", "0"),
        ("Clean residue overlap, 5 atoms", "Expanded", "7", "7", "7"),
        ("Full identity, 12 atoms", "Expanded", "20", "24", "26"),
        ("Near-face seed, 3 atoms", "Expanded", "3", "5", "3"),
    ]
    styles = TableStyle([
        ("FONTNAME", (0, 0), (-1, -1), "Audit"),
        ("FONTNAME", (0, 0), (-1, 0), "AuditBold"),
        ("FONTSIZE", (0, 0), (-1, -1), 8.7),
        ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#dceaf1")),
        ("ROWBACKGROUNDS", (0, 1), (-1, -1),
         [colors.white, colors.HexColor("#f3f6f8")]),
        ("TEXTCOLOR", (0, 0), (-1, -1), INK),
        ("ALIGN", (2, 0), (-1, -1), "CENTER"),
        ("TOPPADDING", (0, 0), (-1, -1), 5),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 5),
    ])
    story.append(Table(rows, colWidths=[174, 65, 72, 105, 68], style=styles))
    story.append(Spacer(1, 6))
    story.append(Paragraph("Table 1. Association counts for selected tests. "
                           "The reference uses complete identities. Expanded counts can "
                           "legitimately exceed the total selected atom count.", body))

    document = SimpleDocTemplate(str(ROOT / "reports" / "task_01.pdf"), pagesize=A4,
                                 leftMargin=MARGIN, rightMargin=MARGIN,
                                 topMargin=57, bottomMargin=54,
                                 title="Q-CoRe TASK 01 — Spatial partitioning validation",
                                 author="KonoLab")
    document.build(story, onFirstPage=footer, onLaterPages=footer)


if __name__ == "__main__":
    build_report()
