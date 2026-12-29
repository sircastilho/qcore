"""Prevent accidental changes to project authorship or attribution."""
from pathlib import Path
import qcore
import qcore_studio


def test_project_credits():
    root = Path(__file__).resolve().parents[1]
    first = "Daniel Castilho de Oliveira Neto"
    advisor = "Filipe Camargo Dalmatti Alves Lima"
    for module in (qcore, qcore_studio):
        for lang, labels in [("pt", ("Primeiro autor", "Orientador")), ("en", ("First author", "Advisor"))]:
            text = module.TEXTS["project_info"][lang]
            assert text.index(labels[0]+": "+first) < text.index(labels[1]+": "+advisor)
    for name in ("README.md", "AUTHORS.md", "reports/style11.typ"):
        text = (root/name).read_text()
        assert text.index(first) < text.index(advisor)
    citation = (root/"CITATION.cff").read_text().split("\nauthors:\n")[1]
    for person in (first, advisor):
        given, family = person.split(" ", 1)
        assert f'given-names: "{given}"\n    family-names: "{family}"' in citation
    assert citation.index("Daniel") < citation.index("Filipe")
