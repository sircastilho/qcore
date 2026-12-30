"""Build the English article from its local Typst sources and Python plots."""
from pathlib import Path
import typst

folder = Path(__file__).resolve().parent
if __name__ == "__main__":
    typst.compile(str(folder/"article.typ"), root=str(folder),
                  output=str(folder/"Q-CoRe.pdf"))
    typst.compile(str(folder/"report.typ"), root=str(folder.parent),
                  output=str(folder.parent/"PROJECT_REPORT.pdf"))
