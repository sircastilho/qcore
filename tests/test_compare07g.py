import pytest
import numpy as np
from scipy.integrate import quad
from scipy.special import expit
from scipy.constants import physical_constants
from benchmarks.compare_07g import compare


@pytest.fixture(scope="module")
def rows():
    pytest.importorskip("landauer_marcus")
    return list(compare())


@pytest.mark.parametrize("lam",[.4,.6,.8])
def test_independent_continuum(rows,lam):
    thermal = physical_constants["Boltzmann constant in eV/K"][0]*300
    # Divide the integrand by its FC density at E=0 before quadrature.
    integral = quad(lambda x: expit(-x/thermal)*np.exp(x*(2*lam-x)/(4*lam*thermal)),
                    -np.inf,np.inf,epsabs=1e-13)[0]
    selected = [r for r in rows if r["lambda_ev"]==lam]
    assert len(selected)==18
    for r in selected:
        assert 1+r["relative_delta"] == pytest.approx(1/(r["rho_per_ev"]*integral),rel=1e-9)


def test_contact_width(rows):
    for r in rows:
        assert 1/r["effective_ev"] == pytest.approx(1/.24+1/r["weak_ev"],rel=1e-12)
        assert 0 < r["mhc_matched_per_s"] < r["mhc_contact_per_s"]
