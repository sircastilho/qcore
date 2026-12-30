"""Dimensionless synthetic log signal y = log(A) - beta * (offset + pitch * index)."""
import json
from pathlib import Path

import numpy as np


def fit(index, log_signal, *, pitch_nm):
    """Estimate effective intercept and inverse-nm attenuation with known pitch."""
    if pitch_nm is None or np.ndim(pitch_nm) or np.asarray(pitch_nm).dtype.kind not in "iuf":
        raise ValueError("Supply a positive calibrated pitch in nm")
    if not np.isfinite(pitch_nm) or pitch_nm <= 0:
        raise ValueError("Supply a positive calibrated pitch in nm")
    x, y = map(np.asarray, (index, log_signal))
    if x.ndim != 1 or x.shape != y.shape or x.size < 2 or any(
        v.dtype.kind not in "iuf" or not np.isfinite(v).all() for v in (x,y)
    ):
        raise ValueError("Expected paired finite log observations")
    with np.errstate(over="raise", invalid="raise", divide="raise"):
        x = x.astype(float)
        center = x.mean()
        width = np.ptp(x)
        if width == 0:
            raise ValueError("Repeated positions alone cannot identify a slope")
        design = np.column_stack((np.ones(x.size), (x-center)/width))
        coeff, _, rank, _ = np.linalg.lstsq(design, y.astype(float), rcond=None)
        if rank != 2:
            raise ValueError("Rank-deficient design")
        slope = coeff[1]/width
        result = dict(effective_log_intercept=float(coeff[0]-center*slope),
                      beta_per_nm=float(-slope/pitch_nm))
        if not np.isfinite(list(result.values())).all():
            raise ValueError("Unrepresentable result")
        return result


def run():
    index = np.arange(9)
    # Each tuple contains log(A), beta per nm, unknown offset in nm and pitch in nm.
    scenarios = [(2.,10.,.1,.025), (3.,10.,.2,.025), (2.,5.,.2,.05)]
    rows = []
    expected = 1. - .25*index
    for intercept, beta, offset, pitch in scenarios:
        log_signal = intercept-beta*(offset+pitch*index)
        np.testing.assert_allclose(log_signal, expected, atol=1e-14, rtol=0)
        estimated = fit(index, log_signal, pitch_nm=pitch)
        np.testing.assert_allclose(estimated["beta_per_nm"], beta, atol=1e-12, rtol=0)
        rows.append(dict(log_prefactor=intercept,beta_per_nm=beta,offset_nm=offset,
                         pitch_nm=pitch,log_signal=log_signal.tolist(),fit=estimated))
    path = Path("results/task_13/identifiability.json")
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(dict(scope="Synthetic log attenuation only",index=index.tolist(),
                                    effective_log_intercept=1.,slope_per_index=-.25,cases=rows),
                               indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    run()
