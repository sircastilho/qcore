"""Compile the synthetic attenuation report with the project Typst style."""
from pathlib import Path
import typst
root = Path("reports")
text = (root/"task_13D.typ").read_text().replace('#include "style11.typ"', (root/"style11.typ").read_text())
typst.compile(text.encode(), root=".", output=str(root/"task_13D.pdf"))
