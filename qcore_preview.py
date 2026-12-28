"""Generate a self-contained local preview without estimating registration."""
import argparse
import base64
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import numpy as np
from PIL import Image
from qcore_identity import read_structure, selected_rows
from qcore_intake import inspect_pair
from qcore_maps import load_map


def roi_mask(record, pair):
    """Restore a saved source-pixel rectangle after verifying both inputs."""
    if record["pair"] != pair:
        raise ValueError("Different sources, model or calibration")
    scan = pair["scan"]
    h,w = scan.get("metadata",scan)["shape"]
    a,b,c,d = record["rc_stop_exclusive"]
    if any(type(i) is not int for i in (a,b,c,d)) or not (0<=a<b<=h and 0<=c<d<=w):
        raise ValueError("Invalid row or column limits")
    mask = np.zeros((h,w),bool)
    mask[a:b,c:d] = True
    return mask


def preview(image, structure, *, model=None, profile=None):
    pair = inspect_pair(image,structure,model=model,profile=profile)
    info = pair["structure"]
    raw = Path(structure).read_bytes()
    if sha256(raw).hexdigest()!=info["sha256"]:
        raise ValueError("Structure changed during read")
    text = raw.decode("utf-8-sig")
    if info["format"]=="xyz":
        atoms = [[*map(float,x.split()[1:]),""] for x in text.splitlines()[2:]]
    else:
        rows = selected_rows(read_structure(text,info["format"],info["file"]),model)
        atoms = [[r["x"],r["y"],r["z"],r["tipo_atomo"].upper()] for r in rows]
    valid = None
    if profile is None:
        raw = Path(image).read_bytes()
        if sha256(raw).hexdigest()!=pair["scan"]["sha256"]:
            raise ValueError("Image changed during read")
        with Image.open(BytesIO(raw)) as im:
            label = "Raster · stored order · display only"
            if im.mode.startswith("I") or im.mode == "F":
                samples = np.asarray(im, dtype=np.float64)
                finite = np.isfinite(samples)
                if not finite.any():
                    raise ValueError("Raster has no finite samples")
                lo, hi = samples[finite].min(), samples[finite].max()
                gray = np.zeros(samples.shape, dtype=np.uint8)
                if hi > lo:
                    gray[finite] = np.rint(255*(samples[finite]-lo)/(hi-lo)).astype(np.uint8)
                display = Image.fromarray(gray).convert("RGB")
                label += f" · range {lo:g} to {hi:g} · nonfinite black"
            else:
                display = im.convert("RGB")
            display.info.clear()
    else:
        data = load_map(image,**profile)
        if data.metadata!=pair["scan"]["metadata"]:
            raise ValueError("Map changed during read")
        from matplotlib import colormaps
        from matplotlib.colors import Normalize
        v = np.ma.array(data.values,mask=~data.valid)
        display = Image.fromarray(colormaps["magma"](Normalize()(v),bytes=True))
        valid = data.valid.ravel().astype(int).tolist()
        m = data.metadata
        label = f"{m['stage']} · {m['observable']} · {v.min():.4g} to {v.max():.4g} {m['unit']}"
    buf = BytesIO()
    display.save(buf,format="PNG")
    payload = dict(pair=pair,atoms=atoms,valid=valid,label=label,
                   png=base64.b64encode(buf.getvalue()).decode())
    template = Path(__file__).with_suffix(".html").read_text()
    return template.replace("__DATA__",json.dumps(payload,allow_nan=False).replace("<",r"\u003c"))


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("image")
    p.add_argument("structure")
    p.add_argument("output")
    p.add_argument("--model",type=int)
    p.add_argument("--profile",type=Path)
    args = p.parse_args()
    html = preview(args.image,args.structure,model=args.model,
                   profile=json.loads(args.profile.read_text()) if args.profile else None)
    with open(args.output,"x",encoding="utf-8") as out:
        out.write(html)
