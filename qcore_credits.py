"""Approved project attribution, synchronized with AUTHORS.md and CITATION.cff."""
FIRST_AUTHOR = "Daniel Castilho de Oliveira Neto"
ADVISOR = "Filipe Camargo Dalmatti Alves Lima"


def credits(name):
    author = f"{FIRST_AUTHOR} (Lattes: https://lattes.cnpq.br/9890731963550827)"
    advisor = f"{ADVISOR} (Lattes: https://lattes.cnpq.br/9691181918031689)"
    return {
        "pt": f"{name} — Primeiro autor: {author}\nOrientador: {advisor}",
        "en": f"{name} — First author: {author}\nAdvisor: {advisor}",
    }
