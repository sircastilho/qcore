"""Fixed-frame target-set stability and a separate orientation comparator."""
from pathlib import Path
import hashlib
import json
import numpy as np
from qcore_stability import assess, axial_neighbors

OUT = Path("results/task_14")
SHAPES = ("flat","sphere","cone","rounded")


def run():
    import matplotlib.pyplot as plt
    OUT.mkdir(exist_ok=True, parents=True)
    folder = Path("figures/task_14")
    folder.mkdir(exist_ok=True, parents=True)
    paths = [Path(f"results/task_12G/{s}.npz") for s in SHAPES]
    factor = Path("results/task_11G/factor.json")
    hashes = {str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in paths+[factor]}
    expected = json.loads(Path("benchmarks/stability14_inputs.json").read_text())
    if hashes != expected:
        raise ValueError("Unexpected upstream snapshot. Review target order, poses and grid alignment.")
    arrays = []
    for path in paths:
        with np.load(path) as data:
            arrays.append(data["mass"])
    p = np.stack(arrays)
    assert p.shape == (4,4,81,81,16)
    for item in p[1:]:
        np.testing.assert_allclose(item[0],p[0,0],atol=1e-13,rtol=0)
    grid = np.concatenate([p[0,:1],p[:,1:].reshape(12,81,81,16)])
    cases = {"contact":p[:,2],"full":grid,"offset":axial_neighbors(grid)}
    stats, maps = {}, {}
    for key, case in cases.items():
        result = assess(case.reshape(len(case),-1,16))
        stats[key] = {"scenarios":len(case),"positions":int(result["valid"].sum())}
        for name in ("common","diameter"):
            arr = result[name].reshape(81,81)
            maps[key+"_"+name] = arr
            stats[key][name] = dict(mean=float(np.nanmean(arr)),median=float(np.nanmedian(arr)))
    matched = np.isfinite(maps["offset_common"])
    stats["matched"] = {}
    for key in maps:
        assert np.isfinite(maps[key][matched]).all()
        stats["matched"][key] = float(maps[key][matched].mean())
    for a,b in (("contact","full"),("full","offset")):
        assert np.all(maps[a+"_common"][matched]+1e-12 >= maps[b+"_common"][matched])
        assert np.all(maps[a+"_diameter"][matched] <= maps[b+"_diameter"][matched]+1e-12)
    record = json.loads(factor.read_text())
    assert record["axes"] == ["Met468","cutoff_A","pose","shift_nm","target"]
    h = np.array(record["hops"],float)
    assert h.shape == (2,3,256,5,4) and np.isfinite(h).all()
    winners = (h==h.min(axis=-1,keepdims=True)) @ np.array([1,2,4,8])
    stats["orientation"] = dict(stable_poses=int((np.ptp(winners,axis=(0,1,3))==0).sum()),
                                invariant_settings=int((np.ptp(winners,axis=2)==0).sum()))
    np.savez_compressed(OUT/"maps.npz",**maps,matched=matched,winners=winners)
    print(stats)
    (OUT/"summary.json").write_text(json.dumps(dict(stats=stats,sha256=hashes),indent=2,allow_nan=False))
    fig,axes = plt.subplots(2,3,figsize=(9,5.6),layout="constrained",sharex=True,sharey=True)
    for col,key in enumerate(cases):
        axes[0,col].set_title(["Contact profiles","All weight models","With lateral offsets"][col])
        for row,name in enumerate(("common","diameter")):
            ax = axes[row,col]
            ax.set_facecolor("#e3e6eb")
            im = ax.imshow(np.where(matched,maps[key+"_"+name],np.nan),origin="lower",
                           extent=(-4.05,4.05,-4.05,4.05),interpolation="nearest",vmin=0,vmax=1,
                           cmap="viridis" if row==0 else "magma")
            if col==0:
                ax.set_ylabel(["Common mass","TV diameter"][row]+"\ny (nm)")
            if row:
                ax.set_xlabel("x (nm)")
            if col==2:
                fig.colorbar(im,ax=axes[row,:],shrink=.85)
    for ext in ("svg","pdf"):
        fig.savefig(folder/f"maps.{ext}")
    plt.close(fig)


if __name__ == "__main__":
    run()
