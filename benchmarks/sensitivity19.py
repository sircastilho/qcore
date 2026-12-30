"""Matched offsets and off-bank synthetic registration controls."""
from collections import Counter
import json
from pathlib import Path
import numpy as np
from scipy.spatial import Delaunay
from scipy.spatial.transform import Rotation
from qcore_maps import load_map
from qcore_identity import residue_key
from qcore_orientation import search
from qcore_workflow import selection, coordinates

OUT = Path("results/task_19")


def offsets():
    with np.load("results/task_14/maps.npz") as archive:
        x = archive["full_common"]
        matched = archive["matched"]
        all_offsets = archive["offset_common"]
    grids = []
    for name in ("flat","cone","sphere","rounded"):
        with np.load(f"results/task_12G/{name}.npz") as archive:
            grids.append(archive["mass"].min(axis=0))
    minimum = np.minimum.reduce(grids)
    i,j = np.nonzero(matched)
    assert len(i)==3638 and min(i.min(),j.min())>0 and max(i.max(),j.max())<80
    central = minimum[i,j]
    np.testing.assert_allclose(central.sum(-1),x[matched],rtol=0,atol=1e-12)
    result = {}
    combined = central.copy()
    for tag,dy,dx in (("repeat",0,0),("left",0,-1),("right",0,1),("down",-1,0),("up",1,0)):
        neighbor = minimum[i+dy,j+dx]
        combined = np.minimum(combined,neighbor)
        shifted = np.minimum(central,neighbor)
        loss = (central-shifted).sum(-1)
        result[tag]=dict(mean=loss.mean(),median=np.median(loss))
    np.testing.assert_allclose(combined.sum(-1),all_offsets[matched],rtol=0,atol=1e-12)
    assert result["repeat"]["mean"]==0.
    loss = (central-combined).sum(-1)
    result["all"] = dict(mean=loss.mean(),median=np.median(loss),
                         decreased=int((loss>1e-12).sum()),q90=np.quantile(loss,.9))
    return result


def poses():
    data = Path("benchmarks/synthetic/task_11")
    source = load_map(data/"footprint.csv",**json.loads((data/"profile.json").read_text()))
    atoms,_ = selection("benchmarks/structures/6IQZ/6IQZ.pdb",scope="protein-metals")
    xyz = coordinates(atoms)
    xyz -= xyz.mean(axis=0)
    amino = np.array([a.component_class=="standard_amino_acid" for a in atoms])
    reference = search(source,xyz,threshold=.5,samples=128,seed=11,tolerance=.1)
    retained = reference["poses"]
    counts = Counter(p["rotation_index"] for p in retained)
    starts = {}
    for radius in (.25,.35,.45):
        keys = set()
        missing = 0
        for pose in retained:
            p = xyz@np.asarray(pose["rotation"]).T
            p[:,:2] += pose["center_xy_nm"]
            candidates = np.flatnonzero(amino & (np.linalg.norm(p[:,:2],axis=1)<=radius))
            if not len(candidates):
                missing += 1
                continue
            atom = atoms[candidates[np.argmax(p[candidates,2])]]
            keys.add(residue_key(atom))
        starts[str(radius)] = dict(distinct=len(keys),missing=missing)
    results = []
    y,x = np.indices(source.values.shape)
    pixels = np.column_stack((x.ravel()-50,50-y.ravel()))*.1
    for angles in ([17,-33,62],[48,29,-110],[129,15,-8]):
        rotation = Rotation.from_euler("xyz",angles,degrees=True).as_matrix()
        center = [.2,-.3]
        projected = (xyz@rotation.T)[:,:2]+center
        assert np.max(np.abs(projected))<5
        mask = (Delaunay(projected).find_simplex(pixels)>=0).reshape(x.shape)
        control = search(source,xyz,target=mask,rotations=rotation[None],tolerance=0.)
        assert control["best_iou"]==1. and any(np.allclose(p["center_xy_nm"],center)
                                                for p in control["poses"])
        for n in (128,512):
            trial = search(source,xyz,target=mask,samples=n,seed=11,tolerance=.1)
            def angular(matrices):
                return np.rad2deg(Rotation.from_matrix(np.asarray(matrices)@rotation.T).magnitude())
            bank = angular(trial["rotations"])
            assert bank.min()>0
            candidates = trial["poses"]
            err = angular([p["rotation"] for p in candidates])
            displacement = np.linalg.norm(np.array(candidates[0]["center_xy_nm"])-center)
            best = candidates[0]
            matrix = np.array(best["rotation"])
            shift = best["center_xy_nm"]
            predicted = xyz@matrix.T
            predicted[:,:2] += shift
            assert np.max(np.abs(predicted[:,:2]))<5
            second = (Delaunay(predicted[:,:2]).find_simplex(pixels)>=0).reshape(x.shape)
            overlap = (second & mask).sum()/(second | mask).sum()
            assert abs(overlap-trial["best_iou"])<1e-12
            angle = np.degrees(np.arccos(np.clip((np.trace(matrix@rotation.T)-1)/2,-1,1)))
            assert abs(angle-err[0])<1e-9

            def entry(rot, origin):
                points = xyz@rot.T
                points[:,:2] += origin
                subset = np.flatnonzero(amino & (np.linalg.norm(points[:,:2]-center,axis=1)<=.35))
                if not len(subset):
                    return None
                atom = atoms[subset[np.argmax(points[subset,2])]]
                key = residue_key(atom)
                return dict(row=int(atom.source_row),residue=key.component+str(key.sequence)+key.insertion)
            truth = entry(rotation,center)
            guesses = [entry(np.array(p["rotation"]),p["center_xy_nm"]) for p in candidates]
            valid = [item["residue"] for item in guesses if item]
            results.append(dict(true_entry=truth,best_entry=guesses[0],
                                matching_pairs=valid.count(truth["residue"]),
                                entry_count=len(set(valid)),missing=len(guesses)-len(valid),
                                winning_rotation=best["rotation_index"],center_xy_nm=shift,
                                xyz_degrees=angles,samples=n,best_iou=trial["best_iou"],
                                bank_min_deg=bank.min(),best_iou_deg=err[0],
                                best_translation_error_nm=displacement,
                                retained_min_deg=err.min(),pairs=len(err)))
    return dict(rotation_counts=counts,disk=starts,held_out=results)


def validate(result):
    """Check the published sensitivity table and the repeated-center null."""
    stats = result["poses"]
    assert [stats["disk"][r]["distinct"] for r in ("0.25","0.35","0.45")]==[9,12,11]
    assert len(stats["rotation_counts"])==8 and stats["rotation_counts"][0]==21
    expected = [(128,.9195,100.42,"PRO263","TYR169",0,2287),
                (512,.9640,7.23,"PRO263","PRO423",31,1754),
                (128,.9406,175.43,"ARG75","GLN182",3,378),
                (512,.9406,175.43,"ARG75","GLN182",5,1671),
                (128,.9274,12.57,"GLN22","PRO23",26,679),
                (512,.9274,12.57,"GLN22","PRO23",27,2948)]
    for row,(samples,iou,angle,start,fit,matches,pairs) in zip(stats["held_out"],expected,strict=True):
        assert row["samples"]==samples and abs(row["best_iou"]-iou)<5e-5
        assert abs(row["best_iou_deg"]-angle)<.005
        assert row["true_entry"]["residue"]==start and row["best_entry"]["residue"]==fit
        assert row["matching_pairs"]==matches and row["pairs"]==pairs
    loss=result["offsets"]
    assert loss["repeat"]["mean"]==0 and loss["all"]["decreased"]==2873
    np.testing.assert_allclose([loss["all"]["mean"],loss["all"]["median"]],
                               [.16547,.12539],rtol=0,atol=5e-6)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    OUT.mkdir(exist_ok=True,parents=True)
    result = dict(offsets=offsets(),poses=poses())
    (OUT/"sensitivity.json").write_text(json.dumps(result,indent=2,allow_nan=False))
    validate(result)
    print(result)
