"""Compile the orientation and contact stress report using Typst Python."""
from pathlib import Path
import typst
root = Path("reports")
text = (root/"task_11C.typ").read_text().replace('#include "style11.typ"', (root/"style11.typ").read_text())
typst.compile(text.encode(), root=".", output=str(root/"task_11C.pdf"))
