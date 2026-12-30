"""Synthetic inversion audit in represented siemens."""
import json
import tempfile
from pathlib import Path
import numpy as np
from benchmarks.stm_example import META, OPTIONS
from benchmarks.oracle13g import peak, roots
from qcore_maps import load_map
from qcore_stm import rate_map

G0 = 2*1.602176634e-19**2/6.62607015e-34


def samples():
    p = peak()
    return np.array([[-p, 0., p*1e-12, p/2, p*(1-1e-8)],
                     [np.nextafter(p,0.), p, np.nextafter(p,np.inf),
                      p+16*np.spacing(p), p*(1+1e-8)]])


def run():
    grid = samples()
    rows = []
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder)/"signal.csv"
        np.savetxt(path,grid,delimiter=",",fmt="%.17g")
        src = load_map(path,dict(META,unit="S",acquisition_id="synthetic13G"))
        np.testing.assert_array_equal(src.values,grid)
        for i,branch in enumerate(("small","large")):
            result = rate_map(src,selection=src.valid,branch=branch,**OPTIONS)
            for g,valid,b in zip(grid.flat,result.admissible.flat,result.inferred_width_eV.flat,strict=True):
                expected = roots(float(g))[i]
                forward = G0*.24*b/(.35**2+(.24+b)**2/4) if valid else None
                rows.append(dict(branch=branch,g_S=g,hex=float(g).hex(),expected=expected,
                                 width_eV=b if valid else None, mismatch=bool(valid)!=(expected is not None),
                                 relative_error=b/expected-1 if valid and expected else None,
                                 forward_error_S=forward-g if valid else None))
    return rows


if __name__ == "__main__":
    data = run()
    Path("results/task_13G/inversion.json").write_text(json.dumps(data,indent=2,allow_nan=False))
    for r in data[:10]:
        print(r["hex"],r["expected"],r["width_eV"],r["relative_error"],r["mismatch"])
