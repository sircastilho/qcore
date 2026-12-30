"""Directional rate audit on the 12 nS synthetic pixel."""
import json
from pathlib import Path
import numpy as np
from benchmarks.stm_example import META, OPTIONS
from qcore_maps import load_map
from qcore_stm import rate_map

KB = 1.380649e-23 / 1.602176634e-19
HBAR = 6.62607015e-34 / (2*np.pi*1.602176634e-19)
OFFSETS = [-.4, -.2, -.1, 0., .1, .2, .4]
TEMPS = [200, 300, 400]


def sample(d, t, branch):
    source = load_map("results/task_07E/synthetic.csv", META)
    mask = source.values == 12
    result = rate_map(source, selection=mask, branch=branch,
                      **dict(OPTIONS, redox_minus_mu_ev=d, temperature_k=t))
    np.testing.assert_array_equal(result.admissible, mask)
    rates = np.array([result.reduction_per_s[0,0], result.oxidation_per_s[0,0]])
    assert np.all(np.isfinite(rates) & (rates > 0))
    width = result.inferred_width_eV[0,0]
    return rates, width


def run():
    from benchmarks.oracle13e import factors
    import matplotlib.pyplot as plt
    rows = []
    fig, axes = plt.subplots(1,2,figsize=(9,3.5),layout="constrained")
    for t in TEMPS:
        for branch in ("small","large"):
            data = []
            for d in OFFSETS:
                rates, width = sample(d,t,branch)
                ref = np.array(factors(d,t))
                error = rates * HBAR / width / ref - 1
                residual = np.log(rates[0])-np.log(rates[1])+d/(KB*t)
                rows.append(dict(branch=branch,T_K=t,d_eV=d,width_eV=width,
                                 rates_per_s=rates.tolist(),reference=ref.tolist(),
                                 relative_error=error.tolist(),log_residual=residual))
                data.append(rates)
            if branch == "small":
                line, = axes[0].semilogy(OFFSETS,np.array(data)[:,0],"o-",label=f"{t} K")
                axes[0].semilogy(OFFSETS,np.array(data)[:,1],"--",color=line.get_color())
                axes[1].plot(OFFSETS,[x["log_residual"] for x in rows[-7:]],"o-",label=f"{t} K")
    for ax in axes:
        ax.set_xlabel("Redox level relative to μ (eV)")
        ax.legend(fontsize=8)
    axes[0].set_ylabel("Directional rate (s⁻¹)")
    axes[1].set_ylabel("Log balance residual")
    for ext in ("pdf","svg"):
        fig.savefig("figures/task_13E/balance."+ext)
    Path("results/task_13E/balance.json").write_text(json.dumps(rows,indent=2,allow_nan=False))
    print(max(abs(x["log_residual"]) for x in rows),np.max(np.abs([x["relative_error"] for x in rows])))


if __name__ == "__main__":
    run()
