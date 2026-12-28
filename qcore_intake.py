"""Read-only two-file preflight. No registration or rate inference."""
import argparse
import hashlib
from io import BytesIO
import json
from pathlib import Path
import numpy as np
from qcore_identity import read_structure, selected_rows
from qcore_maps import load_map


def structure_info(path, model):
    raw = path.read_bytes()
    text = raw.decode("utf-8-sig")
    fmt = path.suffix.lower()[1:]
    info = dict(file=path.name, sha256=hashlib.sha256(raw).hexdigest(), format=fmt)
    if fmt == "xyz":
        lines = text.splitlines()
        if model is not None or len(lines)<3 or int(lines[0]) != len(lines)-2:
            raise ValueError("Expected a single XYZ frame with count and comment")
        for line in lines[2:]:
            fields = line.split()
            if len(fields)!=4 or not np.isfinite(np.array(fields[1:],float)).all():
                raise ValueError("Expected label and three finite XYZ coordinates")
        return dict(info, atoms=len(lines)-2, scope="geometry only", units="unconfirmed")
    parsed = read_structure(text,fmt,path.name)
    rows = selected_rows(parsed,model_id=model)
    if not rows:
        raise ValueError("No selected atoms")
    return dict(info,atoms=len(rows),scope="selected structural records",
                models=list(parsed.models),selected_model=rows[0]["modelo"],
                deposited_model=rows[0]["source_model"], units="angstrom",
                selection_mode="first" if model is None else "explicit",
                alternate_warnings=[r["source_row"] for r in rows if any(
                    r["conformer_provenance"][key] for key in
                    ("alternate_atom_coverage_differs","alternate_occupancy_unknown"))],
                source_rows=[r["source_row"] for r in rows],
                alternate_choices=sorted(set(r["altloc"] for r in rows if r["altloc"])))


def inspect_pair(image, structure, *, model=None, profile=None):
    target = structure_info(Path(structure),model)
    path = Path(image)
    needs = ["registration and orientation evidence", "independent electronic and nuclear inputs"]
    if profile is None:
        from PIL import Image
        raw = path.read_bytes()
        with Image.open(BytesIO(raw), formats=["PNG","TIFF","JPEG"]) as im:
            if getattr(im,"n_frames",1)!=1:
                raise ValueError("Choose a documented single image from this stack")
            im.load()
            scan = dict(file=path.name,sha256=hashlib.sha256(raw).hexdigest(),
                        shape=[im.height,im.width],mode=im.mode,scope="display only")
        needs += ["original numeric channel, units and directed calibration"]
    else:
        data = load_map(path,**profile)
        m = data.metadata
        if not data.valid.any() or data.values.dtype.kind=="b":
            raise ValueError("No usable numeric samples")
        scan = dict(metadata=m, valid=int(data.valid.sum()),scope="numeric channel")
        if m["spatial_unit"]=="px":
            needs.append("physical lateral calibration")
        if m["observable"]!="linear_conductance" or m["unit"] not in ("S","nS","uS"):
            needs.append("linear conductance with supported units")
        if m["stage"]=="synthetic":
            needs.append("experimental acquisition")
    if target["format"]=="xyz":
        needs.append("coordinate units and residue identities")
    return dict(structure=target,scan=scan,review_required=needs,registered=False,rates_computed=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("image")
    parser.add_argument("structure")
    parser.add_argument("--model",type=int,help="Internal model index")
    parser.add_argument("--profile",type=Path,help="CSV/NPZ load_map keyword arguments as JSON")
    args = parser.parse_args()
    try:
        profile = json.loads(args.profile.read_text()) if args.profile else None
        print(json.dumps(inspect_pair(args.image,args.structure,model=args.model,profile=profile),
                         indent=2,allow_nan=False))
    except (OSError,ValueError,KeyError,TypeError,IndexError) as exc:
        parser.error(str(exc))
