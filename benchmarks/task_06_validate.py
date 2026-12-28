"""Offline public 6IQZ benchmark, version 2.2, deposited Cartesian frame."""
from collections import Counter
from hashlib import sha256
from pathlib import Path
import json
import csv
import numpy as np
import qcore
from qcore_identity import atom_key, residue_key, identity_record
from qcore_spatial import make_grid, partition_atoms, summarize_selections
from benchmarks.task_06_reference import reference, PDB, DIGEST
from benchmarks.task_06_baseline import baseline

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/"results/task_06"
CIF=PDB.with_suffix(".cif")
CHECK={PDB:DIGEST,CIF:"e5f0a1ee215c51de51719250ed3b7c284a4c83b2d76331c07c010bdcf101eb46"}


def load(path):
    if sha256(path.read_bytes()).hexdigest()!=CHECK[path]:
        raise ValueError("Deposit checksum mismatch")
    obj=qcore.ler_estrutura_pdb(path.read_text(),path.suffix[1:],"6IQZ")
    return qcore.converter_estrutura_para_atomos(obj,model_id=0)


def site(a):
    return (a.cadeia,a.residuo,a.sequencia,a.icode.strip(),a.nome,a.altloc.strip())


def bounds(atoms):
    return {d:(min(getattr(a,d) for a in atoms),max(getattr(a,d) for a in atoms)) for d in "xyz"}


def selections(atoms):
    return {"all":atoms,"A":[a for a in atoms if a.cadeia=="A"],
            "protein_cu":[a for a in atoms if a.cadeia=="A" and a.component_class in ("standard_amino_acid","metal_ion")],
            "dry":[a for a in atoms if a.component_class!="water"]}


def ids(atoms,serial):
    return sorted(serial[site(a)] for a in atoms)


def evaluate(atoms,ny,serial,box=None):
    box=box or bounds(atoms)
    grids=make_grid(box,5,ny,1)
    geom=partition_atoms(atoms,grids)
    summary=summarize_selections(atoms,geom)
    counts=Counter(atom_key(a) for group in geom.values() for a in group)
    if len(counts)!=len(atoms) or set(counts.values())!={1}:
        raise ValueError("Atomic conservation failure")
    rows=[]
    for g in grids:
        index=g.index
        group=geom[index]
        expanded=summary.expanded[index]
        rows.append(dict(index=index,bounds_A=g.bounds,volume_A3=g.volume,
                         geometric_serials=ids(group,serial),expanded_serials=ids(expanded,serial),
                         geometric=len(group),expanded=len(expanded),residues=summary.residue_counts[index],
                         extent_A=summary.extent[index],copper=sorted(a.sequencia for a in group if a.deposited_element.upper()=="CU")))
    return dict(bounds_A=box,atoms=len(atoms),residues=len(summary.residue_multiplicity),
                multi_polymer=sum(m>1 and not key.hetero for key,m in summary.residue_multiplicity.items()),
                occupied=sum(bool(x["geometric"]) for x in rows),expanded=sum(x["expanded"] for x in rows),
                expansion_factor=summary.expansion_factor,multiplicity=dict(Counter(summary.atom_multiplicity)),
                composition=dict(Counter(a.component_class for a in atoms)),
                neighbors=[[a,b,j] for (a,b),j in summary.neighbor_jaccard.items()],
                copper={str(c):r["index"] for r in rows for c in r["copper"]},cells=rows)


def owners(data):
    return {i:r["index"] for r in data["cells"] for i in r["geometric_serials"]}


def save(name,data):
    (OUT/f"{name}.json").write_text(json.dumps(data,allow_nan=False,ensure_ascii=False)+"\n")


def run():
    OUT.mkdir(exist_ok=True)
    pdb,cif=load(PDB),load(CIF)
    serial={site(a):int(a.source_serial) for a in pdb}
    paired={site(a):a for a in cif}
    assert len(serial)==len(set(serial.values()))==len(pdb)==len(paired)==len(cif)
    assert paired.keys()==serial.keys()
    for a in pdb:
        b=paired[site(a)]
        assert (a.x,a.y,a.z,a.ocupacao)==(b.x,b.y,b.z,b.ocupacao)
    save("sites", [{"pdb":identity_record(a),"cif":identity_record(paired[site(a)])} for a in pdb])
    old=baseline()
    save("historical",old)
    ref=reference()
    save("independent",{k:[dict(index=i,geometric=sorted(g),expanded=sorted(e)) for i,(g,e) in cells.items()]
                        for k,cells in ref.items()})
    scenarios={}
    summary={"source_sha256":{p.name:h for p,h in CHECK.items()},"model":1,"frame":"deposited xyz, angstrom",
             "settings":"unpadded selected extrema, TASK 02 conformers, 5 by ny by 1","cases":{},"sensitivity":{}}
    for ny in (5,6):
        for name,atoms in selections(pdb).items():
            k=f"{name}_{ny}"
            result=evaluate(atoms,ny,serial)
            other=evaluate(selections(cif)[name],ny,serial)
            assert result==other
            scenarios[k]=result
            info={a:b for a,b in result.items() if a not in ("neighbors","cells")}
            summary["cases"][k]=info
            if k in ref:
                assert len(result["cells"])==len(ref[k])==5*ny
                for row in result["cells"]:
                    g,e=ref[k][row["index"]]
                    assert row["geometric_serials"]==sorted(g) and row["expanded_serials"]==sorted(e)
                before=owners(old[k])
                current=owners(result)
                assert before.keys()==current.keys()
                info["historical_changes"]=[(i,before[i],current[i]) for i in current if tuple(before[i])!=current[i]]
                info["historical_expanded"]=old[k]["expanded"]
        full=owners(scenarios[f"all_{ny}"])
        chain=owners(scenarios[f"A_{ny}"])
        fixed=owners(evaluate(selections(pdb)["A"],ny,serial,bounds(pdb)))
        assert all(fixed[i]==full[i] for i in chain)
        summary["sensitivity"][ny]={"changed_A_serials":[i for i in chain if chain[i]!=full[i]],"fixed_box_changes":0}
    save("partitions",scenarios)
    save("summary",summary)
    with (OUT/"cells.csv").open("w",newline="") as f:
        w=csv.writer(f)
        w.writerow(["case","i","j","k","geometric","expanded","residues","volume_A3","copper","xmin_A","xmax_A","ymin_A","ymax_A","zmin_A","zmax_A"])
        for name,data in scenarios.items():
            for r in data["cells"]:
                w.writerow([name,*r["index"],r["geometric"],r["expanded"],r["residues"],r["volume_A3"],
                            " ".join(map(str,r["copper"])),*(v for pair in r["bounds_A"] for v in pair)])
    draw(scenarios)
    return {k:[v["atoms"],v["expanded"],v["multi_polymer"],v["copper"]] for k,v in summary["cases"].items()}


def draw(cases):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    folder=ROOT/"figures/task_06"
    folder.mkdir(exist_ok=True)
    fig,axes=plt.subplots(2,2,figsize=(9,6.8),layout="constrained")
    peak=max(row["geometric"] for v in cases.values() for row in v["cells"])
    for ax,k in zip(axes.flat,("all_5","A_5","all_6","A_6")):
        data=cases[k]
        values=np.array([r["geometric"] for r in data["cells"]]).reshape(5,-1).T
        ax.imshow(values,origin="lower",cmap="Blues",vmin=0,vmax=peak,aspect="auto")
        for row in data["cells"]:
            i,j,_=row["index"]
            n=row["geometric"]
            ax.text(i,j,str(n),va="center",ha="center",color="white" if n>peak*.55 else "#122b40",fontsize=10)
            if row["copper"]:
                ax.add_patch(plt.Rectangle((i-.47,j-.46),.94,.92,fill=False,color="#ef8c23",lw=2))
        ax.set(xticks=range(5),yticks=range(len(values)),xlabel="i",ylabel="j",
               title=("All chains" if k.startswith("all") else "Author chain A")+f"   /   5 × {len(values)} × 1")
    fig.suptitle("6IQZ   /   Exclusive atom counts   •   orange outlines mark copper cells")
    for fmt in ("svg","pdf"):
        fig.savefig(folder/f"grid.{fmt}")
    plt.close(fig)
    fig,ax=plt.subplots(figsize=(9,2.85),layout="constrained")
    for i,key in enumerate(("all_5","A_5")):
        left,right=cases[key]["bounds_A"]["x"]
        face=left+2*(right-left)/5
        ax.axvspan(31,face,ymin=.5*(1-i),ymax=.5*(2-i),color="#c9dbe7")
        ax.hlines(1-i,31,43,color="#90a1ac",lw=1)
        ax.vlines(face,.6-i,1.4-i,color="#175a7b",lw=2)
        ax.text(face,1.37-i,f"{face:.4f}",ha="center",color="#175a7b")
        for a in load(PDB):
            if a.residuo=="CU":
                ax.scatter(a.x,1-i,s=75,color="#a34b20",zorder=3)
                ax.text(a.x,.77-i,str(a.sequencia),ha="center",fontsize=9)
    ax.set(xlim=(31,43),ylim=(-.5,1.5),yticks=[1,0],yticklabels=["All chains","Chain A"],
           xlabel="Deposited x (Å)",title="6IQZ   /   Fixed copper coordinates and the boundary between slots 1 and 2")
    for fmt in ("svg","pdf"):
        fig.savefig(folder/f"boundary.{fmt}")
    plt.close(fig)


if __name__=="__main__":
    print(run())
