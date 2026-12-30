"""Compile one technical report using local Typst bindings."""
from pathlib import Path
import argparse
import typst

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("task",choices=["15","16","17"])
name = "task_"+parser.parse_args().task
root = Path("reports")
source = (root/(name+".typ")).read_text().replace('#include "style11.typ"',(root/"style11.typ").read_text())
typst.compile(source.encode(),root=".",output=str(root/(name+".pdf")))
