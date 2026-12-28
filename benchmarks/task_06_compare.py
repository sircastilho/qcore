"""Optional local audit of supplied reference CSVs. No manuscript text is exported."""
from pathlib import Path
import csv
from hashlib import sha256
import json
import re
import sys
from statistics import mean
from benchmarks.task_06_validate import OUT, PDB, load, save


def compare(folder):
    sources={}
    def rows(name):
        path=folder/(name+".csv")
        sources[path.name]=sha256(path.read_bytes()).hexdigest()
        with path.open() as f:
            return list(csv.DictReader(f))
    reference={(r["selection"],r["shape"],r["cell"]):r for r in rows("reference_grid_cells")}
    labels={r["reported_cell"]:set(re.findall(r"\b[A-Z]{2,3}-?\d+",r["reported_contents"].replace("−","-"))) for r in rows("table_s1_grid_audit")}
    atoms={int(a.source_serial):a for a in load(PDB)}
    data=json.loads((OUT/"partitions.json").read_text())
    result={"local_source_hashes":sources,"table_rows":len(labels),"cases":{}}
    for name,case in data.items():
        lm={"protein_cu":"chain A polymer + copper","dry":"all deposited non-water"}.get(name[:-2])
        scores=[]
        counts=[]
        for row in case["cells"]:
            idx="_".join(map(str,row["index"]))
            observed={f"{a.residuo}{a.sequencia}" for i in row["geometric_serials"]
                      if (a:=atoms[i]).component_class!="water"}
            target=labels[idx]
            scores.append(len(observed&target)/len(observed|target) if observed|target else None)
            if lm:
                prior=reference[lm,"5x"+name[-1]+"x1",idx]
                counts.append(row["geometric"]-int(prior["atom_count"]))
        result["cases"][name]={"cells":len(scores),"mean_literal_jaccard":mean(v for v in scores if v is not None),
                               "exact_nonempty_matches":scores.count(1),
                               "external_count_mismatches":sum(x!=0 for x in counts) if counts else None,
                               "max_absolute_difference":max(map(abs,counts),default=None)}
    save("local_comparison",result)
    return result


if __name__=="__main__":
    print(compare(Path(sys.argv[1])))
