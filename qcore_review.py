"""Local paired-map analysis window. Run with python -m qcore_review."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import tkinter as tk
from tkinter import filedialog, ttk

import numpy as np
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
from matplotlib.figure import Figure
from matplotlib.patches import Circle
from qcore_credits import FIRST_AUTHOR, ADVISOR
from qcore_maps import load_map
from qcore_pair import run
from qcore_orientation import transform
from qcore_workflow import selection, coordinates
from scipy.spatial import ConvexHull

ROOT = Path(__file__).resolve().parent / "benchmarks"
FILES = ("structure","image","profile","surface","output")
FIELDS = ("threshold","disk","target_row","cutoff","samples","tolerance","model")


def demo():
    data = ROOT/"synthetic/task_11"
    return dict(structure=str(ROOT/"structures/6IQZ/6IQZ.pdb"), image=str(data/"footprint.csv"),
                profile=str(data/"profile.json"), surface=str(data/"surface.json"),
                threshold=".5",disk="0 0 .35",target_row="9342",cutoff="4",samples="128",
                tolerance=".1",model="")


def options(values):
    if not all(values[k].strip() for k in FILES if k != "surface"):
        raise ValueError("Select a structure, numeric map, calibration profile and new output folder")
    return dict(structure=values["structure"],image=values["image"],profile=values["profile"],
                surface=values["surface"] or None, output=values["output"],
                threshold=float(values["threshold"]),disk=list(map(float,values["disk"].split())),
                target_row=int(values["target_row"]),cutoff=float(values["cutoff"]),
                samples=int(values["samples"]),tolerance=float(values["tolerance"]),
                model=int(values["model"]) if values["model"] else None,contacts=True)


def analyze(args):
    result = run(**args)
    source = load_map(args["image"],**json.loads(Path(args["profile"]).read_text()))
    if source.sha256 != result["map_sha256"] or sha256(Path(args["profile"]).read_bytes()).hexdigest()!=result["profile_sha256"]:
        raise ValueError("Map or calibration changed during analysis")
    raw = (Path(args["output"])/"graph.json").read_bytes()
    if sha256(raw).hexdigest()!=result["graph_sha256"]:
        raise ValueError("Graph changed during analysis")
    poses_raw = (Path(args["output"])/"poses.json").read_bytes()
    if sha256(poses_raw).hexdigest() != result["poses_sha256"]:
        raise ValueError("Pose file changed during analysis")
    atoms, info = selection(args["structure"],args["model"],result["scope"])
    if info != result["structure"]:
        raise ValueError("Structural selection changed during analysis")
    return result, source, json.loads(raw), json.loads(poses_raw), coordinates(atoms)


def draw(fig, bundle, index):
    result, source, graph, poses, xyz = bundle
    item = result["poses"][index]
    m = source.metadata
    factor = {"nm":1., "angstrom":.1}[m["spatial_unit"]]
    r,c = np.indices(np.array(source.values.shape)+1)
    xy = factor*(np.array(m["origin_xy"])+(r[...,None]-.5)*m["row_step_xy"]+
                 (c[...,None]-.5)*m["column_step_xy"])
    fig.clear()
    ax = fig.subplots()
    ax.set_facecolor("#d9e1e4")
    mesh = ax.pcolormesh(*xy.transpose(2,0,1),np.ma.masked_where(~source.valid,source.values),
                         cmap="viridis",shading="flat",rasterized=True)
    fig.colorbar(mesh,ax=ax,label=m["unit"],shrink=.8)
    projected = transform(xyz,poses["pivot_nm"],poses["poses"][index])[:,:2]
    hull = ConvexHull(projected).vertices
    outline = projected[np.r_[hull,hull[0]]]
    ax.plot(*outline.T,color="#46d6ef",lw=1.5)
    tx,ty = projected[result["structure"]["rows"].index(result["target_row"])]
    ax.scatter(tx,ty,marker="*",s=140,color="#fa5472",edgecolors="black")
    x,y,radius = result["disk_nm"]
    ax.add_patch(Circle((x,y),radius,fill=False,color="#ff922b",lw=2))
    if item.get("xyz_nm") is not None:
        ax.scatter(*item["xyz_nm"][:2],s=50,edgecolors="black",color="white")
    ax.set(aspect="equal",xlabel="x (nm)",ylabel="y (nm)",
           title=f'{m["stage"].upper()}  /  {m["observable"]}')
    text = [f'Pose {index+1} of {len(result["poses"])}    IoU {item["iou"]:.4f}    {item["status"]}',
            f'Entry: {item["entry_label"] or "absent"}    Target: {result["target_label"]}']
    if item["status"]=="connected":
        routes = graph["trace"]["routes_by_source"][str(item["source"])]
        labels = {n["id"]: n["label"] for n in graph["graph"]["nodes"]}
        best = routes["minimum"]
        text.append(f'{best["hops"]} hops   /   {best["count"]} minimum-hop routes   /   one example')
        path = next(p for p in routes["paths"] if len(p)==best["hops"]+1)
        text.append(" → ".join(labels[i] for i in path))
    return "\n".join(text)


class Review:
    def __init__(self, root):
        self.root = root
        self.pool = ThreadPoolExecutor(max_workers=1)
        root.title("Q-CoRe  |  Structural route review")
        root.geometry("1100x760")
        root.columnconfigure(1,weight=1)
        root.rowconfigure(1,weight=1)
        tk.Label(root,text="Q-CoRe    /    Map and structure",bg="#133449",fg="white",
                 font=("Sans",16,"bold"),anchor="w",padx=20,pady=14).grid(row=0,columnspan=2,sticky="ew")
        left = ttk.Frame(root,padding=16)
        left.grid(row=1,column=0,sticky="nsew")
        self.left = left
        self.fields = {}
        labels = ("Structure · PDB / mmCIF","Map · CSV / NPZ","Calibration · JSON",
                  "Surface · optional JSON","New output folder","Signal threshold",
                  "Probe x y radius · nm","Target source row","Contact cutoff · Å",
                  "Orientations","IoU tolerance","Model index · from 0")
        for i,(name,title) in enumerate(zip(FILES+FIELDS,labels,strict=True)):
            var = self.fields[name] = tk.StringVar()
            if name in FILES:
                ttk.Button(left,text=title,command=lambda key=name:self.choose(key)).grid(row=i,column=0,sticky="ew")
            else:
                ttk.Label(left,text=title).grid(row=i,column=0,sticky="w")
            ttk.Entry(left,textvariable=var,width=23).grid(row=i,column=1,padx=5,pady=5)
        for k,v in dict(samples="128",tolerance=".1",cutoff="4").items():
            self.fields[k].set(v)
        ttk.Button(left,text="Load synthetic 6IQZ",command=self.example).grid(row=12,column=0,pady=12)
        self.button = ttk.Button(left,text="Run analysis",command=self.start)
        self.button.grid(row=12,column=1)
        self.status = tk.StringVar(value="Choose input files or load the example. Save into a new folder.")
        ttk.Label(left,textvariable=self.status,wraplength=350,justify="left").grid(row=13,columnspan=2,sticky="w")
        right = ttk.Frame(root,padding=12)
        right.grid(row=1,column=1,sticky="nsew")
        self.pick = ttk.Combobox(right,state="disabled")
        self.pick.pack(fill="x")
        self.pick.bind("<<ComboboxSelected>>",self.show)
        self.fig = Figure(figsize=(5,4),layout="constrained")
        self.canvas = FigureCanvasTkAgg(self.fig,master=right)
        self.detail = tk.StringVar(value="Orange circle: probe disk    /    White point: selected entry")
        ttk.Label(right,textvariable=self.detail,wraplength=540).pack(side="bottom",anchor="w")
        self.canvas.get_tk_widget().pack(fill="both",expand=True)
        ttk.Label(root,text=f"First author: {FIRST_AUTHOR}    /    Advisor: {ADVISOR}    /    Structural contacts only",
                  padding=10).grid(row=2,columnspan=2,sticky="ew")

    def choose(self,key):
        if key=="output":
            path = filedialog.asksaveasfilename(title="Name a NEW results folder",confirmoverwrite=False)
        else:
            path = filedialog.askopenfilename()
        if path:
            self.fields[key].set(path)

    def example(self):
        for key,value in demo().items():
            self.fields[key].set(value)
        self.status.set("Synthetic 6IQZ example. Choose a new output folder.")

    def start(self):
        try:
            args = options({k:v.get() for k,v in self.fields.items()})
        except ValueError as error:
            self.status.set(str(error))
            return
        for widget in self.left.winfo_children():
            if isinstance(widget,(ttk.Entry,ttk.Button)):
                widget.configure(state="disabled")
        self.pick.configure(state="disabled")
        self.fig.clear()
        self.canvas.draw_idle()
        self.detail.set("")
        self.status.set("Computing orientations and structural contacts…")
        self.output = args["output"]
        self.future = self.pool.submit(analyze,args)
        self.root.after(100,self.finish)

    def finish(self):
        if not self.future.done():
            self.root.after(100,self.finish)
            return
        for widget in self.left.winfo_children():
            if isinstance(widget,(ttk.Entry,ttk.Button)):
                widget.configure(state="normal")
        try:
            self.bundle = self.future.result()
            result = self.bundle[0]
            self.pick.configure(state="readonly",values=[
                f'{i+1}   /   {p["entry_label"] or "no entry"}   /   {p["status"]}'
                for i,p in enumerate(result["poses"])])
            self.pick.current(0)
            self.show()
            note = "Possible image truncation. " if result["visibility"].get("possible_truncation") else ""
            self.status.set("Results: "+self.output+"\n"+note+"   ".join(f"{k}: {v}" for k,v in result["counts"].items())+
                            "\nCyan hull · orange disk · white entry · red target star. Pose counts are not probabilities.")
        except Exception as error:
            self.status.set(str(error))

    def show(self,event=None):
        self.detail.set(draw(self.fig,self.bundle,self.pick.current()))
        self.canvas.draw_idle()


if __name__=="__main__":
    window = tk.Tk()
    Review(window)
    window.mainloop()
