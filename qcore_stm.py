"""Optional STM scenarios. No registration, fitting or implicit electrode assignment."""
import math
from numbers import Real
import numpy as np

E = 1.602176634e-19
H = 6.62607015e-34 / E
KB = 1.380649e-23 / E


def _number(x, positive=False):
    if isinstance(x, bool) or not isinstance(x, Real) or not math.isfinite(x):
        raise ValueError("Expected a finite real scalar")
    if positive and x <= 0:
        raise ValueError("Expected a positive value")
    return float(x)


def resistance_ohm(conductance_s):
    """Reciprocal linear conductance only. No manuscript-specific RSTM assumed."""
    return _number(1 / _number(conductance_s, True), True)


def discrete_rate(coupling_ev, delta_g_ev, lambda_ev, temperature_k):
    """Nonadiabatic discrete Marcus rate, final minus initial free energy."""
    v, d = _number(coupling_ev), _number(delta_g_ev)
    lam, t = _number(lambda_ev, True), _number(temperature_k, True)
    scale = 4 * lam * KB * t
    if not 0 < scale < math.inf:
        raise ValueError("Unrepresentable energy scale")
    z = (d + lam) / math.sqrt(scale)
    return _number(4 * math.pi**1.5 / H * v * v / math.sqrt(scale) * math.exp(-z*z))


def rate_map(source, *, selection, branch, tip_ev, detuning_ev, lambda_ev,
             redox_minus_mu_ev, temperature_k, transfer_scale, assumption):
    """Wide-band MHC scenario. Requires optional landauer_marcus on PYTHONPATH."""
    m = source.metadata
    if m["observable"] != "linear_conductance" or m["unit"] not in ("S", "nS", "uS"):
        raise ValueError("Require explicit linear_conductance in S, nS or uS")
    mask = np.asarray(selection)
    if mask.dtype.kind != "b" or mask.shape != source.values.shape:
        raise ValueError("Supply a matching Boolean selection")
    active = mask & source.valid
    if not active.any() or not isinstance(assumption, str) or not assumption.strip():
        raise ValueError("Require active samples and documented scenario assumptions")
    if source.values.dtype.kind not in "iuf":
        raise ValueError("Conductance requires real numeric samples, not a mask")
    g = source.values.astype(np.float64) * {"S": 1., "nS": 1e-9, "uS": 1e-6}[m["unit"]]
    if not np.isfinite(g[active]).all() or np.any((source.values[active] != 0) & (g[active] == 0)):
        raise ValueError("Conductance outside representable SI range")

    def field(value, name):
        array = np.asarray(value)
        if array.dtype.kind not in "iuf" or array.shape not in ((), g.shape):
            raise ValueError(f"Supply scalar or pixel-matched {name}")
        selected = np.broadcast_to(array, g.shape)[active]
        if not np.isfinite(selected).all() or np.any(selected <= 0):
            raise ValueError(f"Require positive finite active {name}")
        return array.astype(float)

    t = _number(temperature_k, True)
    delta, d = _number(detuning_ev), _number(redox_minus_mu_ev)
    tip = field(tip_ev, "tip width in eV")
    scale = field(transfer_scale, "transfer scale")
    lam = field(lambda_ev, "lambda in eV")
    values = np.broadcast_to(lam, g.shape)[active]
    provenance = dict(input_class=m["stage"], conductance_source=source.sha256,
                      electronic_source=assumption, nuclear_source=assumption,
                      transfer_assumption=assumption, calibration=m)
    # Both FC Gaussian centers plus ten standard deviations, mu = 0.
    kt = KB * t
    span = abs(d) + values.max() + 10 * math.sqrt(2 * kt * values.max())
    step = min(kt, math.sqrt(2 * kt * values.min())) / 4
    if not 0 < step or not span / step < 100000:
        raise ValueError("Scenario outside supported grid budget")
    if branch not in ("small","large"):
        raise ValueError("Choose the small or large inversion branch")
    from landauer_marcus.spatial import conditional_rate_map
    n = math.ceil(span / step)
    def solve(count):
        return conditional_rate_map(g, np.linspace(-span, span, 2*count+1),
            known_width_eV=tip, detuning_eV=delta, reorganization_eV=lam,
            redox_level_eV=d, temperature_K=t, et_width_scale=scale,
            branch=branch, provenance=provenance, mask=active)
    coarse, fine = solve(n), solve(2*n)
    for name in ("reduction_per_s", "oxidation_per_s"):
        a, b = [getattr(r, name)[fine.admissible] for r in (coarse, fine)]
        if (not np.isfinite(b).all() or not np.allclose(a, b, rtol=1e-8, atol=0)
                or np.any((b <= 0) & (g[fine.admissible] > 0))):
            raise ValueError("Unresolved directional rate")
    fine.parameters.update(source_valid=source.valid.copy(), selection=mask.copy())
    return fine
