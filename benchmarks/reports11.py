"""Compile both scientific reports with Typst 0.15."""
from pathlib import Path
import typst
for task in (11,12,"11B"):
    root=Path("reports")
    text=(root/f"task_{task}.typ").read_text()
    for name in ("style11","replay11"):
        text=text.replace(f'#include "{name}.typ"',(root/f"{name}.typ").read_text())
    typst.compile(text.encode(), root=".",output=str(root/f"task_{task}.pdf"))
