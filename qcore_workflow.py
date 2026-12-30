"""Run candidate alignment and structural route analysis without changing the GUI."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from qcore_identity import read_structure, selected_rows
from qcore_intake import inspect_pair
from qcore_maps import load_map
from qcore_preview import roi_mask
from qcore_surface import Surface


def selection(path, model=None, scope="all"):
    path = Path(path)
    if path.suffix.lower() not in {".pdb", ".cif", ".mmcif"}:
        raise ValueError("Supply PDB or mmCIF with residue identities")
    raw = path.read_bytes()
    structure = read_structure(raw.decode("utf-8-sig"), path.suffix[1:].lower(), path.name)
    atoms = [SimpleNamespace(**r) for r in selected_rows(structure, model_id=model)]
    if scope == "protein-metals":
        atoms = [a for a in atoms if a.component_class in {"standard_amino_acid", "metal_ion"}]
    elif scope != "all":
        raise ValueError("Unknown selection scope")
    if not atoms:
        raise ValueError("Selection is empty")
    info = dict(sha256=sha256(raw).hexdigest(), file=path.name, scope=scope,
                model=atoms[0].modelo, deposited_model=atoms[0].source_model,
                rows=[a.source_row for a in atoms], altloc=[a.altloc for a in atoms])
    return atoms, info


def coordinates(atoms):
    return np.array([[a.x, a.y, a.z] for a in atoms], float) / 10


def preference_inputs(atoms):
    """Opt-in binary labels and exposed areas in nm². No protonation inference."""
    from Bio.PDB.SASA import ATOMIC_RADII
    from scipy.spatial import cKDTree
    from scipy.spatial.distance import cdist
    xyz = coordinates(atoms)
    elements = [a.tipo_atomo.upper() for a in atoms]
    unknown = set(elements).difference(ATOMIC_RADII)
    if unknown:
        raise ValueError(f"Missing surface radii for {sorted(unknown)}")
    radii = np.array([ATOMIC_RADII[e] / 10 + .14 for e in elements])
    t = np.arange(128) + .5
    z = 1 - 2*t/128
    angle = t*np.pi*(3-np.sqrt(5))
    xy = np.sqrt(1-z*z)
    directions = np.column_stack((xy*np.cos(angle), xy*np.sin(angle), z))
    tree = cKDTree(xyz)
    area = np.zeros(len(atoms))
    h, q = area.copy(), area.copy()
    positive = {("LYS","NZ"), ("ARG","NH1"), ("ARG","NH2")}
    negative = {("ASP","OD1"), ("ASP","OD2"), ("GLU","OE1"), ("GLU","OE2")}
    for i, a in enumerate(atoms):
        r = radii[i]
        others = np.asarray(tree.query_ball_point(xyz[i], r+radii.max()))
        others = others[others != i]
        d2 = cdist(xyz[i]+r*directions, xyz[others], "sqeuclidean")
        area[i] = 4*np.pi*r*r*np.mean((d2 >= radii[others]**2).all(axis=1))
        site = (a.residuo, a.nome)
        if a.component_class == "standard_amino_acid":
            q[i] = int(site in positive) - int(site in negative)
            h[i] = (a.residuo in "ALA VAL ILE LEU MET PHE TRP PRO".split()
                    and a.nome not in ("C","CA") and elements[i] in ("C","S"))
    return dict(areas=area, hydrophobic=h, charges=q)


def orient(args, atoms, info):
    from qcore_orientation import search
    profile = json.loads(args.profile.read_text())
    source = load_map(args.image, **profile)
    roi = None
    if args.roi:
        pair = inspect_pair(args.image, args.structure, model=args.model, profile=profile)
        if pair["structure"]["sha256"] != info["sha256"] or pair["scan"]["metadata"] != source.metadata:
            raise ValueError("Inputs changed during ROI validation")
        roi = roi_mask(json.loads(args.roi.read_text()), pair)
    controls = {}
    if args.surface:
        config = json.loads(args.surface.read_text())
        controls = dict(surface=Surface(**config["surface"]), weights=config["weights"],
                        **preference_inputs(atoms))
    if args.partial:
        from qcore_landmarks import search_partial
        from qcore_orientation import threshold_mask
        from scipy.spatial.transform import Rotation
        if controls or args.refine or args.broadening != 0 or args.samples < 1:
            raise ValueError("Partial search uses a fixed positive rotation bank without surface, refinement or dilation")
        cfg = json.loads(args.partial.read_text())
        if not isinstance(cfg, dict) or set(cfg) - {"min_coverage","landmarks"}:
            raise ValueError("Expected min_coverage and optional landmarks")
        anchors, rms = None, None
        if "landmarks" in cfg:
            record = cfg["landmarks"]
            if record["structure_sha256"] != info["sha256"] or record["map_sha256"] != source.sha256:
                raise ValueError("Landmarks refer to different input files")
            rows = record["source_rows"]
            if not isinstance(rows,list) or any(type(i) is not int for i in rows):
                raise ValueError("Expected integer source rows")
            anchors = dict(indices=[info["rows"].index(i) for i in rows],
                           xy_nm=record["xy_nm"], provenance=record["provenance"])
            rms = record["rms_nm"]
        bank = np.eye(3)[None]
        if args.samples > 1:
            bank = np.concatenate([bank, Rotation.random(args.samples-1, random_state=args.seed).as_matrix()])
        observed = np.ones_like(source.valid) if roi is None else roi
        result = search_partial(source, coordinates(atoms), target=threshold_mask(source.values,args.threshold),
                                roi=observed, rotations=bank, min_coverage=cfg["min_coverage"],
                                tolerance=args.tolerance, anchors=anchors, rms_nm=rms)
        result.update(partial_config=cfg, seed=args.seed)
    else:
        result = search(source, coordinates(atoms), threshold=args.threshold, roi=roi,
                        refine=args.refine, samples=args.samples, seed=args.seed, tolerance=args.tolerance,
                        broadening_nm=args.broadening, **controls)
    result.update(structure=info, map_metadata=source.metadata, threshold=args.threshold,
                  region=None if roi is None else np.argwhere(roi).tolist(),
                  preference_config=config if controls else None,
                  label_model="binary-128-v1" if controls else None)
    if controls:
        result["surface_order"] = sorted(range(len(result["poses"])),
            key=lambda i: -result["poses"][i]["surface"]["total"])
    return result


def routes_for_poses(graph, atoms, info, alignment, xy, radius, destination, k):
    """Trace from the highest protein site inside a disk for every retained pose."""
    from qcore_channels import routes
    from qcore_orientation import transform
    if alignment["structure"] != info:
        raise ValueError("Pose file and graph require the same source, selection and conformers")
    if not np.isfinite(radius) or radius <= 0 or not np.isfinite(xy).all():
        raise ValueError("Supply finite xy and a positive disk radius in nm")
    xyz = coordinates(atoms)
    if (not alignment["poses"] or alignment["xyz_nm_sha256"] != sha256(xyz.astype("<f8").tobytes()).hexdigest()
            or not np.allclose(alignment["pivot_nm"], xyz.mean(axis=0), atol=1e-12, rtol=0)):
        raise ValueError("Inconsistent alignment coordinates or pivot")
    cal = alignment["calibration"]
    factor = {"nm":1., "angstrom":.1}[cal["spatial_unit"]]
    lookup = {i: n["id"] for n in graph["nodes"] for i in n["indices"]
              if atoms[i].component_class == "standard_amino_acid"}
    if not lookup:
        raise ValueError("No standard amino acids in graph")
    cache, trace = {}, []
    for index, pose in enumerate(alignment["poses"]):
        r,c = pose["center_rc"]
        idx = pose["rotation_index"]
        center = factor * (np.asarray(cal["origin_xy"]) + r*np.asarray(cal["row_step_xy"])
                           + c*np.asarray(cal["column_step_xy"]))
        if (type(idx) is not int or not 0 <= idx < len(alignment["rotations"])
                or pose["rotation"] != alignment["rotations"][idx]
                or not np.allclose(center, pose["center_xy_nm"], rtol=1e-12, atol=1e-12)
                or not 0 < pose["iou"] <= 1):
            raise ValueError("Pose does not match its rotation or calibrated frame")
        p = transform(xyz, alignment["pivot_nm"], pose)
        ids = np.flatnonzero(np.linalg.norm(p[:, :2]-xy, axis=1) <= radius)
        candidates = [i for i in ids if i in lookup]
        item = dict(pose=index, iou=pose["iou"], source=None, status="no_entry")
        if candidates:
            i = max(candidates, key=lambda j: p[j, 2])
            node = lookup[i]
            item.update(source=node, source_row=atoms[i].source_row, xyz_nm=p[i].tolist())
            if node == destination:
                item["status"] = "already_at_target"
            else:
                if node not in cache:
                    cache[node] = routes(graph, node, destination, k=k)
                item["status"] = "connected" if cache[node]["paths"] else "disconnected"
        trace.append(item)
    return dict(disk_xy_nm=xy, radius_nm=radius, target=destination, poses=trace,
                routes_by_source=cache, rule="highest standard amino acid atom in projected disk")


def run(args):
    atoms, info = selection(args.structure, args.model, args.scope)
    if args.command == "orient":
        return orient(args, atoms, info)
    from qcore_channels import build_graph, routes
    graph = build_graph(atoms, cutoff=args.cutoff, include_water=not args.dry)
    result = dict(graph=graph, structure=info, interpretation="structural contacts only")
    if getattr(args,"contacts",False):
        from qcore_contacts import annotate
        result["contact_evidence"] = annotate(graph, atoms)
    if args.source_row is None and args.alignment is None:
        if args.target_row is not None or args.disk is not None or args.continuity:
            raise ValueError("A source or alignment is required")
        return result
    def node(row):
        for n in graph["nodes"]:
            if any(atoms[i].source_row == row for i in n["indices"]):
                return n["id"]
        raise ValueError(f"Source record {row} absent from graph")
    if args.target_row is None or args.k < 1:
        raise ValueError("Provide --target-row and a positive path count")
    target = node(args.target_row)
    if args.alignment:
        if args.disk is None:
            raise ValueError("Use --disk X Y R in nm with --alignment")
        raw = args.alignment.read_bytes()
        result["alignment_sha256"] = sha256(raw).hexdigest()
        alignment = json.loads(raw)
        result["alignment_visibility"] = alignment.get("visibility")
        result["alignment_spread"] = alignment.get("spread")
        result["trace"] = routes_for_poses(graph, atoms, info, alignment,
                                            args.disk[:2], args.disk[2], target, args.k)
    elif args.disk is not None:
        raise ValueError("A disk requires --alignment")
    else:
        result["routes"] = routes(graph, node(args.source_row), target, k=args.k)
    if args.continuity:
        from qcore_continuity import trace_route
        groups = {}
        if args.alignment:
            for item in result["trace"]["poses"]:
                if item["status"] == "connected":
                    groups[item["source_row"]] = result["trace"]["routes_by_source"][item["source"]]
        else:
            groups[args.source_row] = result["routes"]
        end = info["rows"].index(args.target_row)
        result["continuity_by_start_row"] = {
            row:[trace_route(graph,atoms,path,start_index=info["rows"].index(row),end_index=end)
                 for path in paths["paths"]] for row,paths in groups.items()}
    return result


def demo(folder):
    """Run the public synthetic control, without requiring private project files."""
    from tempfile import mkdtemp
    root = Path(__file__).resolve().parent / "benchmarks"
    pdb = str(root / "structures/6IQZ/6IQZ.pdb")
    data = root / "synthetic/task_11"
    if folder is None:
        folder = Path(mkdtemp(prefix="qcore-demo-", dir=Path.cwd()))
    else:
        folder.mkdir()
    poses, graph = folder/"poses.json", folder/"graph.json"
    main(["orient", pdb, str(poses), "--scope", "protein-metals",
          "--image", str(data/"footprint.csv"), "--profile", str(data/"profile.json"),
          "--surface", str(data/"surface.json"), "--threshold", ".5", "--tolerance", ".1"])
    main(["channels", pdb, str(graph), "--scope", "protein-metals",
          "--alignment", str(poses), "--disk", "0", "0", ".35", "--target-row", "9342"])
    record = json.loads(graph.read_text())
    trace = record["trace"]
    first = trace["poses"][0]
    result = trace["routes_by_source"][str(first["source"])]
    labels = {n["id"]:n["label"] for n in record["graph"]["nodes"]}
    lines = ["6IQZ | Synthetic footprint, structural contacts only",
             f"Retained poses: {len(trace['poses'])}",
             f"Different starts: {len(trace['routes_by_source'])}",
             "Minimum-hop examples for the highest overlap at 4 angstrom:"]
    for path in result["paths"]:
        if len(path)-1 == result["minimum"]["hops"]:
            lines.append(" -> ".join(labels[i] for i in path))
    lines.append("No electronic transfer rate or measured orientation is inferred.")
    summary = "\n".join(lines)+"\n"
    (folder/"summary.txt").write_text(summary)
    print(summary, folder.resolve())


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    sample = sub.add_parser("demo", help="Run both stages with a synthetic 6IQZ footprint")
    sample.add_argument("folder", type=Path, nargs="?")
    for name in ["orient","channels"]:
        p = sub.add_parser(name)
        p.add_argument("structure", type=Path)
        p.add_argument("output", type=Path, help="New JSON file")
        p.add_argument("--model", type=int)
        p.add_argument("--scope", choices=["all","protein-metals"], default="all")
        if name == "orient":
            p.add_argument("--image", type=Path, required=True)
            p.add_argument("--profile", type=Path, required=True)
            p.add_argument("--threshold", type=float, required=True)
            p.add_argument("--refine", action="store_true", help="Refine top rotations at five angular scales")
            p.add_argument("--samples", type=int, default=128)
            p.add_argument("--seed", type=int, default=11)
            p.add_argument("--tolerance", type=float, default=.05)
            p.add_argument("--broadening", type=float, default=0, help="Effective dilation in nm")
            p.add_argument("--partial", type=Path, help="Observed-area comparison and optional landmark constraints (JSON)")
            p.add_argument("--roi", type=Path, help="Paired preview JSON")
            p.add_argument("--surface", type=Path, help="Surface parameters and three weights in JSON")
        else:
            p.add_argument("--continuity", action="store_true", help="Trace internal atom paths for each returned route")
            p.add_argument("--contacts", action="store_true", help="Add contact geometry without changing route costs")
            p.add_argument("--cutoff", type=float, default=4, help="Contact distance in angstrom")
            p.add_argument("--dry", action="store_true", help="Exclude water nodes")
            mode = p.add_mutually_exclusive_group()
            mode.add_argument("--source-row", type=int)
            mode.add_argument("--alignment", type=Path)
            p.add_argument("--disk", type=float, nargs=3, metavar=("X","Y","R"))
            p.add_argument("--target-row", type=int)
            p.add_argument("-k", type=int, default=5)
    args = parser.parse_args(argv)
    try:
        if args.command == "demo":
            return demo(args.folder)
        output = run(args)
        visibility = output.get("visibility") or output.get("alignment_visibility")
        if visibility and visibility["possible_truncation"]:
            import sys
            print("Warning: foreground touches the scan, region or invalid-data boundary. "
                  "Check for truncation before interpreting pose or residue assignments.", file=sys.stderr)
        data = json.dumps(output, allow_nan=False)
        with args.output.open("x") as stream:
            stream.write(data+"\n")
    except (ValueError, OSError, TypeError, KeyError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
