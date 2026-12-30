"""Negative controls for archival evidence, using disposable in-memory inputs."""
import json
import pytest
import numpy as np
from docs.article.checks import check_balance, check_support
from docs.article.verify import DATA


def read(name):
    return json.loads((DATA/(name+".json")).read_text())


def test_archive():
    assert check_balance(read("balance")) < 3.67e-15
    check_support(read("support"))


@pytest.mark.parametrize("name,checker", [("balance",check_balance),("support",check_support)])
def test_duplicate_is_not_coverage(name,checker):
    rows = read(name)
    rows[1] = rows[0]
    with pytest.raises(ValueError,match="Duplicate"):
        checker(rows)


@pytest.mark.parametrize("refresh",[False,True])
def test_stale_or_excessive_rate_error(refresh):
    rows = read("balance")
    r = rows[0]
    r["rates_per_s"][0] *= 1+5e-12
    if refresh:
        hbar = 6.62607015e-34/(2*np.pi*1.602176634e-19)
        r["relative_error"] = (np.array(r["rates_per_s"])*hbar/r["width_eV"]/r["reference"]-1).tolist()
    with pytest.raises(ValueError,match="published bound" if refresh else "Stale"):
        check_balance(rows)


def test_branch_swap():
    rows = read("balance")
    rows[0]["branch"] = "large"
    with pytest.raises(ValueError,match="branch"):
        check_balance(rows)


def test_scale_provenance():
    rows = read("support")
    rows[0]["si_hex"] = rows[1]["si_hex"]
    with pytest.raises(ValueError,match="conversion"):
        check_support(rows)


def test_discrete_marcus_against_gaussian():
    from qcore_stm import discrete_rate
    from benchmarks.math19 import rates
    assert discrete_rate(.001,.1,.6,300.) == pytest.approx(
        rates()["marcus_example_per_s"],rel=1e-13,abs=0)


def test_surface_sign_and_patch():
    from qcore_surface import Surface, score
    # Two equally exposed sites, opposite charges and a localized preference.
    for charge in (-1.,0.,1.):
        surface = Surface(charge=charge,hydrophobicity=.5,decay_nm=.5,
                          center_nm=(0.,0.),sigma_nm=.5)
        result = score([[0.,0.,0.],[1.,0.,.5]],[1.,1.],[0.,1.],[1.,-1.],
                       surface,iou=.6,weights=(1.,2.,3.))
        expected = .6 + .5*np.exp(-3) - 1.5*charge*(1-np.exp(-1))
        assert result["total"] == pytest.approx(expected,abs=1e-14,rel=0)
