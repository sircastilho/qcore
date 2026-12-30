"""Cross-check independently projected fractions and uniform lift identities."""
import json
import numpy as np
from benchmarks.weights11i import OUT,BETAS


def run():
    fractions=json.loads((OUT/"shares.json").read_text())
    m=np.load(OUT/"maps.npz")
    errors=[]
    for row in json.loads((OUT/"oracle.json").read_text())["cases"]:
        i,j=np.rint(np.array(row["center_nm"])*10+40).astype(int)
        beta=row["beta"]
        p=fractions[f"{j},{i},{beta}"]
        assert p.keys()==row["fraction"].keys()
        key=(0,2,BETAS.index(beta),j,i)
        errors.append([max(abs(v-row["fraction"][k]) for k,v in p.items()),
                       abs(m["eff"][key]-row["effective"]),
                       abs(np.exp(m["log_area"][key])-row["weighted_area_nm2"])])
    assert len(errors)==28 and np.max(errors)<1e-12
    eff=m["eff"]
    common=np.isfinite(eff[:,:,0]).all(axis=(0,1))
    assert np.all(np.diff(m["log_area"][:,:,:,common],axis=2)<1e-12)
    assert np.allclose(eff[:,:,0][:,:,common],eff[:1,:,0][:,:,common])
    assert np.isfinite(eff[0,2,:,40,40]).all()
    x=dict(max_errors=np.max(errors,axis=0).tolist(),center=eff[0,2,:,40,40].tolist(),
           baseline_gate=float(m["gate"][0,2,40,40]))
    print(x)
    (OUT/"checks.json").write_text(json.dumps(x,indent=2))


if __name__=="__main__":
    run()
