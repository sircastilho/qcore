"""Compose TASK 01B's self-contained PDF from validated text and result artifacts."""
from io import BytesIO
import json
from xml.sax.saxutils import escape

from matplotlib import mathtext
from reportlab.lib import colors
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle
from reportlab.platypus import PageBreak, Paragraph, Preformatted, SimpleDocTemplate, Spacer, Table, TableStyle
from svglib.svglib import svg2rlg

from .task_01_report import INK, MARGIN, NAVY, TEAL, WIDTH, figure_size, register_fonts
from .task_01b_baseline import ROOT

FORMULAS = {
    "### 1.": (
        r"$e_i=a+i\frac{b-a}{N},\qquad C_i=[e_i,e_{i+1}),\qquad C_{N-1}=[e_{N-1},b]$",
        r"$x\geq e_i\Longleftrightarrow x\geq\lceil e_i\rceil_{64},\qquad "
        r"i(x)=\#\{k:1\leq k<N,\ \lceil e_k\rceil_{64}\leq x\}$",
    ),
    "### 3.": (
        r"$A_C=\{a\in A:\mathbf{r}_a\in C\},\qquad E_C=\bigcup_{r:A_r\cap A_C\neq\varnothing}A_r$",
        r"$\sum_C 1(a\in A_C)=1,\qquad F=\frac{\sum_C|E_C|}{|A|},\qquad "
        r"J(C,D)=\frac{|E_C\cap E_D|}{|E_C\cup E_D|}$",
    ),
    "### 4.": (
        r"$V_{\mathrm{union}}=\int_C 1(\mathbf{r}\in\bigcup_a S_a)\,d^3\mathbf{r},\qquad "
        r"\phi=V_{\mathrm{union}}/|C|$",
        r"$\widehat{V}_{\mathrm{union}}=\sum_Q |Q|\,1(k(m_Q)>0),\qquad "
        r"\widehat{V}_{\mathrm{add}}=\sum_Q |Q|\,k(m_Q)$",
    ),
}
FIGURES = (
    ("01_geometry", "Figure 1. Interior ownership and extreme-range membership",
     "The corrected threshold is the mathematical face, rather than the fixed ε-shifted face. "
     "The extreme-range benchmark restores one assignment per atom, including both global endpoints."),
    ("02_residue_degeneracy", "Figure 2. Zero-span ownership and complete residues",
     "The singleton retains all 24 index slots. The final slot is the sole owner. "
     "In the two-cell fixture, expansion restores complete residue membership and shared atoms "
     "contribute deliberately to both selected sets."),
    ("03_occupancy", "Figure 3. Clipped occupancy candidate and refinement",
     "The known union overestimate reproduces in the legacy sampler. The candidate credits each "
     "clipped weight once and reaches the analytic occupancy of the covering sphere. "
     "The refinement curves show nonmonotonic error. Candidate adoption awaits approval."),
    ("04_performance", "Figure 4. Geometry and expansion performance",
     "Times are medians of three runs. Peak values are Python allocations traced during separate runs. "
     "Each synthetic workload has identical geometric and expanded memberships across the compared methods."),
)


def formula(value):
    stream = BytesIO()
    mathtext.math_to_image(value, stream, format="svg", color="#142c45")
    stream.seek(0)
    drawing = svg2rlg(stream)
    return figure_size(drawing, min(WIDTH, 1.29 * drawing.width))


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
    canvas.drawString(MARGIN, 29, "TASK 01B  /  PRODUCTION GEOMETRY  /  BASELINE 3f54391")
    canvas.drawRightString(width - MARGIN, 29, str(document.page))


def table(values, widths):
    style = TableStyle([
        ("FONTNAME", (0, 0), (-1, -1), "Audit"),
        ("FONTNAME", (0, 0), (-1, 0), "AuditBold"),
        ("FONTSIZE", (0, 0), (-1, -1), 8.5),
        ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#dceaf1")),
        ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, colors.HexColor("#f3f6f8")]),
        ("TEXTCOLOR", (0, 0), (-1, -1), INK),
        ("ALIGN", (1, 0), (-1, -1), "CENTER"),
        ("TOPPADDING", (0, 0), (-1, -1), 5),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 5),
    ])
    return Table(values, colWidths=widths, style=style, repeatRows=1)


def performance_table():
    records = json.loads((ROOT / "results/task_01b_production.json").read_text())["performance"]
    rows = [("Atoms / cells", "Phase", "Baseline ms", "Production ms", "Exact ref. ms", "Speedup")]
    for record in records:
        for phase, label in (("geometry", "Geometry"), ("expansion_given_memberships", "Expansion")):
            measurements = record[phase]
            values = [1000 * measurements[method]["median_seconds"]
                      for method in ("baseline", "production", "rational_reference")]
            rows.append((f"{record['atoms']:,} / {record['cells']:,}", label,
                         *[f"{number:.3f}" for number in values], f"{values[0] / values[1]:.1f}×"))
    return table(rows, [93, 76, 85, 85, 79, 72])


def occupancy_table():
    records = json.loads((ROOT / "results/task_01b_occupancy.json").read_text())["cases"]
    labels = {"empty": "Empty", "contained": "Contained sphere", "covering_baseline_cube": "Covering sphere",
              "planar_cap": "Planar cap", "overlap": "Overlapping spheres", "disjoint": "Disjoint spheres",
              "noninteger_spacing": "Noninteger dimensions", "zero_volume": "Zero-volume cell"}
    rows = [("Case", "Analytic union", "Candidate union", "Absolute union error")]
    for name, case in records.items():
        sample = case["samples"][-1]
        rows.append((labels[name], f"{case['analytic']['union_volume']:.6f}",
                     f"{sample['union_volume']:.6f}", f"{sample['union_absolute_error']:.6f}"))
    return table(rows, [143, 106, 106, 135])


def build():
    register_fonts()
    body = ParagraphStyle("Body", fontName="Audit", fontSize=9.5, leading=14,
                          textColor=INK, spaceAfter=8)
    bullet = ParagraphStyle("Bullet", parent=body, leftIndent=14, firstLineIndent=-11)
    title = ParagraphStyle("Title", parent=body, fontName="AuditBold", fontSize=23,
                           leading=29, textColor=NAVY, spaceAfter=7)
    subtitle = ParagraphStyle("Subtitle", parent=body, fontSize=12, leading=17,
                              textColor=TEAL, spaceAfter=14)
    heading = ParagraphStyle("Heading", parent=body, fontName="AuditBold", fontSize=13.4,
                             leading=17, textColor=NAVY, spaceBefore=9,
                             spaceAfter=6, keepWithNext=True)
    literal = ParagraphStyle("Command", parent=body, fontName="AuditMono", fontSize=8,
                             leading=12, leftIndent=8, backColor=colors.HexColor("#ecf2f6"))
    story = []
    commands = None
    for line in (ROOT / "reports/TASK_01B_VALIDATION.md").read_text().splitlines():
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
            for value in FORMULAS.get(line[:6], ()):
                story.extend([formula(value), Spacer(1, 6)])
        elif line.startswith("## "):
            story.append(Paragraph(escape(line[3:]), subtitle))
        elif line.startswith("# "):
            story.append(Paragraph(escape(line[2:]), title))
        elif line.startswith("- "):
            story.append(Paragraph("• " + escape(line[2:]), bullet))
        elif line:
            story.append(Paragraph(escape(line), body))

    for name, label, caption in FIGURES:
        path = ROOT / "figures" / "task_01b" / f"{name}.svg"
        story.extend([PageBreak(), Paragraph(escape(label), heading),
                      figure_size(svg2rlg(str(path)), WIDTH), Paragraph(escape(caption), body)])
        if name == "03_occupancy":
            story.extend([Spacer(1, 6), occupancy_table(), Spacer(1, 7),
                          Paragraph("Table 1. Analytic and estimated union volumes in Å³ "
                                    "at the finest tested spacing, h = 0.0078125 Å.", body)])
        if name == "04_performance":
            story.extend([Spacer(1, 6), performance_table(), Spacer(1, 7),
                          Paragraph("Table 2. Timings for the deterministic workloads shown above. "
                                    "Speedup is baseline time divided by corrected production time.", body)])

    pdf = SimpleDocTemplate(str(ROOT / "reports/task_01B.pdf"), pagesize=A4,
                            leftMargin=MARGIN, rightMargin=MARGIN,
                            topMargin=57, bottomMargin=54,
                            title="Q-CoRe TASK 01B — Production spatial partitioning",
                            author="KonoLab")
    pdf.build(story, onFirstPage=footer, onLaterPages=footer)


if __name__ == "__main__":
    build()
