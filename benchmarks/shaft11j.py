"""Distance to a closed upward semi-infinite probe body. All lengths in nm."""
from pathlib import Path
import json
import numpy as np
from benchmarks.distance11i import clearance, molecule, contact


def solid_clearance(rho, z, a, kind, radius=.35):
    """Distance from atom center to solid minus atom radius. z relative to apex.

    Negative values flag overlap, not a signed penetration depth inside the solid.
    """
    d,z,a=np.broadcast_arrays(*[np.asarray(x,float) for x in (rho,z,a)])
    if (not all(np.isfinite(x).all() for x in (d,z,a)) or (d<0).any() or (a<0).any()
            or np.ndim(radius) or not 0<radius<np.inf):
        raise ValueError("Invalid geometry")
    if kind=="flat":
        return np.hypot(np.maximum(d-radius,0),np.maximum(-z,0))-a
    if kind=="sphere":
        # The rounded solid is the radius-R neighborhood of the axial ray from z=R.
        return np.maximum(0,np.hypot(d,np.maximum(radius-z,0))-radius)-a
    raise ValueError("Expected flat or sphere")


def run():
    xyz,a,owner,info=molecule()
    cases=[]
    for center in [(0,0),(0,.5)]:
        d=np.linalg.norm(xyz[:,:2]-center,axis=1)
        for kind in ("flat","sphere"):
            apex=float(np.max(xyz[:,2]+contact(d,a,kind)))
            prev=None
            for lift in (0,.05,.10):
                z=xyz[:,2]-(apex+lift)
                face=clearance(d,z,a,kind)
                body=solid_clearance(d,z,a,kind)
                seam=0 if kind=="flat" else .35
                cylinder=np.hypot(np.maximum(d-.35,0),np.maximum(seam-z,0))-a
                np.testing.assert_allclose(body,np.minimum(face,cylinder),rtol=0,atol=1e-12)
                assert np.min(body)>=-1e-12
                if prev is not None:
                    assert np.all(body>=prev-1e-12)
                prev=body
                label=lambda arr: info["labels"][owner[arr.argmin()]]
                row=dict(center_nm=center,kind=kind,lift_nm=lift,apex_nm=apex+lift,
                         face_nm=float(face.min()),face_residue=label(face),
                         solid_nm=float(body.min()),solid_residue=label(body),
                         closer_to_shaft=int(np.count_nonzero(body<face-1e-12)))
                print(row)
                cases.append(dict(**row,solid_by_atom_nm=body.tolist()))
    path=Path("results/task_11J/shaft.json")
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(dict(info=info,axis="protein_rows",radius_nm=.35,
                                    atol_nm=1e-12,cases=cases),allow_nan=False))


if __name__=="__main__":
    run()
