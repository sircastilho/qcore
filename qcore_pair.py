"""Pair a calibrated image and a structure for conditional structural routes."""
import argparse
from hashlib import sha256
import json
from math import isfinite
from pathlib import Path
from types import SimpleNamespace

import qcore_workflow as workflow


def _write(folder, name, data):
    raw = (json.dumps(data, allow_nan=False) + "\n").encode()
    with (folder / name).open("xb") as stream:
        stream.write(raw)
    return sha256(raw).hexdigest()


def run(structure, image, profile, output, *, threshold, disk, target_row,
        scope="protein-metals", model=None, cutoff=4., samples=128,
        tolerance=.1, surface=None, contacts=False):
    """Use profile and optional surface JSON paths. Disk coordinates are in nm."""
    folder = Path(output)
    if folder.exists() or folder.is_symlink():
        raise FileExistsError(f"Output already exists: {folder}")
    if type(target_row) is not int or type(samples) is not int or samples < 1:
        raise ValueError("Require an integer target row and positive integer sample count")
    if not isinstance(disk, (list, tuple)) or len(disk) != 3:
        raise ValueError("Require a disk (x, y, radius) in nm")
    if (any(type(v) not in (int, float) or not isfinite(v)
            for v in (*disk, cutoff, threshold, tolerance))
            or disk[2] <= 0 or cutoff <= 0 or not 0 <= tolerance <= 1):
        raise ValueError("Require finite parameters, positive radius and cutoff, tolerance in [0,1]")
    profile = Path(profile)
    surface = None if surface is None else Path(surface)
    config = [profile] + ([] if surface is None else [surface])
    hashes = [sha256(p.read_bytes()).hexdigest() for p in config]
    args = SimpleNamespace(structure=Path(structure), scope=scope, model=model,
                           command="orient", image=Path(image), profile=profile,
                           threshold=threshold, samples=samples, tolerance=tolerance,
                           surface=surface, seed=11, partial=None, roi=None,
                           broadening=0., refine=False)
    poses = workflow.run(args)
    if hashes != [sha256(p.read_bytes()).hexdigest() for p in config]:
        raise ValueError("Configuration changed during orientation search")
    folder.mkdir(parents=True)
    created = []
    try:
        pose_hash = _write(folder, "poses.json", poses)
        created.append(folder / "poses.json")
        args = SimpleNamespace(structure=args.structure, scope=scope, model=model,
                               command="channels", target_row=target_row, source_row=None,
                               alignment=created[0], disk=list(disk), cutoff=cutoff,
                               dry=False, continuity=False, contacts=contacts, k=5)
        graph = workflow.run(args)
        if graph["alignment_sha256"] != pose_hash:
            raise ValueError("Alignment changed during route analysis")
        labels = {n["id"]: n["label"] for n in graph["graph"]["nodes"]}
        trace = graph["trace"]
        counts = dict(connected=0, disconnected=0, no_entry=0, already_at_target=0)
        rows = []
        for item in trace["poses"]:
            counts[item["status"]] += 1
            rows.append(dict(item, source_row=item.get("source_row"),
                             entry_label=labels.get(item["source"])))
        graph_hash = _write(folder, "graph.json", graph)
        created.append(folder / "graph.json")
        summary = dict(counts=counts, poses=rows, scope=scope, structure=poses["structure"],
                       map_sha256=poses["source_sha256"], profile_sha256=hashes[0],
                       surface_sha256=hashes[1] if surface else None,
                       poses_sha256=pose_hash, graph_sha256=graph_hash,
                       target_row=target_row, target_label=labels[trace["target"]],
                       disk_nm=list(disk), cutoff_angstrom=cutoff, contacts=contacts,
                       visibility=poses.get("visibility"),
                       interpretation="Conditional structural routes. Pose counts are not probabilities.")
        _write(folder, "summary.json", summary)
        return summary
    except BaseException:
        for path in created:
            path.unlink(missing_ok=True)
        if not any(folder.iterdir()):
            folder.rmdir()
        raise


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("structure", "image", "profile", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--threshold", type=float, required=True)
    parser.add_argument("--disk", type=float, nargs=3, required=True, metavar=("X","Y","R"))
    parser.add_argument("--target-row", type=int, required=True)
    parser.add_argument("--scope", choices=["protein-metals","all"], default="protein-metals")
    parser.add_argument("--model", type=int)
    parser.add_argument("--cutoff", type=float, default=4.)
    parser.add_argument("--samples", type=int, default=128)
    parser.add_argument("--tolerance", type=float, default=.1)
    parser.add_argument("--surface", type=Path)
    parser.add_argument("--contacts", action="store_true")
    try:
        summary = run(**vars(parser.parse_args(argv)))
    except (OSError, ValueError, TypeError, KeyError) as error:
        parser.error(str(error))
    print(json.dumps(summary["counts"]))
    if (summary["visibility"] or {}).get("possible_truncation"):
        print("Warning: foreground touches a boundary. Review possible truncation.")


if __name__ == "__main__":
    main()
