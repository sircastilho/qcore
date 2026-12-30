"""Check archived claims separately from cross-platform numerical agreement."""
from itertools import product
from math import isclose, isfinite, log, pi
import numpy as np
from benchmarks.oracle13e import factors
from benchmarks.oracle13h import allowed
from benchmarks.support13h import grid


def require(ok, message):
    if not ok:
        raise ValueError(message)


def check_balance(rows):
    expected = set(product(("small", "large"), (200, 300, 400),
                           (-.4, -.2, -.1, 0., .1, .2, .4)))
    charge = 1.602176634e-19
    planck = 6.62607015e-34
    hbar = planck / (2*pi*charge)
    maximum = 0.
    for row in rows:
        branch,t,d = key = row["branch"], row["T_K"], row["d_eV"]
        require(key in expected, "Duplicate or unexpected rate case")
        expected.remove(key)
        width = row["width_eV"]
        require(isfinite(width) and width>0 and ((width<.74)==(branch=="small")),
                "Wrong inversion branch or invalid width")
        g = (2*charge**2/planck)*.24*width/(.35**2+(.24+width)**2/4)
        require(isclose(g,12e-9,rel_tol=1e-13), "Width fails forward reconstruction")
        rates, reference, reported = [np.asarray(row[name],float)
                                      for name in ("rates_per_s","reference","relative_error")]
        require(all(v.shape==(2,) and np.isfinite(v).all() for v in (rates,reference,reported))
                and (rates>0).all() and (reference>0).all(), "Invalid directional pair")
        actual = rates*hbar/width
        # Same archived binary64 operands and operation order as balance13e.
        error = actual/reference-1.
        require(np.array_equal(error,reported), "Stale archived error")
        maximum = max(maximum,float(abs(error).max()))
        require(maximum<3.67e-15, "Archived rate discrepancy exceeds the published bound")
        # An independent integration can differ in the last bits.
        fresh = factors(d,t)
        np.testing.assert_allclose(reference,fresh,rtol=1e-11,atol=0)
        np.testing.assert_allclose(actual,fresh,rtol=1e-11,atol=0)
        residual = log(rates[0])-log(rates[1])+d/(1.380649e-23/charge*t)
        require(abs(residual)<1e-12 and abs(residual-row["log_residual"])<1e-13,
                "Inconsistent log balance")
    require(not expected, "Missing rate case")
    return maximum


def check_support(rows):
    scales = {"S":1., "uS":1e-6, "nS":1e-9}
    expected = {(unit,d,step):float(x)
                for unit,d in product(scales,(0.,.01,.1,.35,1.,-.35))
                for step,x in enumerate(grid(unit,d).flat,start=-16)}
    flips = excess = 0
    for row in rows:
        unit,d,step = key = row["unit"], row["detuning_eV"], row["step"]
        require(key in expected, "Duplicate or unexpected support case")
        source = expected.pop(key)
        si = source*scales[unit]
        require(source.hex()==row["source_hex"] and si.hex()==row["si_hex"],
                "Source sample or SI conversion mismatch")
        a,b = allowed(source,unit,d),allowed(si,"S",d)
        solver = row["solver"]
        require(type(solver) is bool and row["source"] is a and row["scaled"] is b
                and row["conversion_flip"] is (a!=b)
                and row["solver_difference"] is (solver!=b)
                and type(row["merged_interior"]) is bool
                and (not row["merged_interior"] or (b and solver)), "Inconsistent support flags")
        flips += a!=b
        excess += solver and not b
        require(not b or solver, "Archived solver rejected a supported input")
    require(not expected and (flips,excess)==(2,160), "Incomplete or changed support results")
