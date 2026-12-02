"""
Check that the Python code reproduces STOSS MATLAB v1.0.

The files matlab_v1_<case>_*.csv were computed with the v1.0 code (with the
crash at the end of main.m patched) and 20 000 spins:

* decay: Dy6 (sample 2) at 2 K, zero field, all spins up at t = 0;
* ac:    Dy6 at 2 K, B_max = 0.25 mT, 4 cycles;
* net:   [Dy(bath)(tcpb)3] (sample 1132) at 4 K, two p-bits, coupling
         0.02 T, threshold N/100, delays 0-199 steps. A single run of 20 tau
         gives a very noisy phi, so matlab_v1_net_phi_20seeds.csv holds phi
         from 20 MATLAB runs (rng(1) ... rng(20)) and the averages are
         compared.

The Python code is run with the same settings (M_J = 7.5 as in v1.0) and
three seeds; the script prints the largest differences and saves a figure.

    python validation/compare_with_matlab_v1.py
"""

import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

import stoss  # noqa: E402
from config import user_configurations  # noqa: E402

CASES = {
    "decay": dict(sample_ID=2, temperatures=[2], field_mode="constant", constant_field=0.0,
                  network=False, starting_fraction_up=1.0, time_steps=2000),
    "ac": dict(sample_ID=2, temperatures=[2], field_mode="ac", maximum_field=2.5e-4, cycles=4,
               network=False, starting_fraction_up=0.5, time_steps=2000),
    "net": dict(sample_ID=1132, temperatures=[4], field_mode="constant", constant_field=0.0,
                network=True, coupling_field=0.02, threshold_factor=100, maximum_delay=200,
                delay_step=1, starting_fraction_up=0.5, time_steps=4000),
}


def settings(case):
    """Return the run settings of one validation case.

    Parameters
    ----------
    case : str
        Key of CASES.

    Returns
    -------
    dict
    """
    cfg = user_configurations()
    cfg.update(number_of_spins=20000, M_J=7.5, total_time_in_tau=20, **CASES[case])
    return cfg


def magnetisation_from_down_spins(down, n):
    """Return (n_up - n_down) / N from the number of down spins of v1.0."""
    return (n - 2 * down) / n


def main():
    """Compare the three cases and save a figure."""
    import matplotlib.pyplot as plt

    n = 20000
    fig, axes = plt.subplots(1, 3, figsize=(14, 3.8))
    for ax, case in zip(axes, CASES):
        cfg = settings(case)
        ref_tau = np.loadtxt(HERE / f"matlab_v1_{case}_tau.csv", delimiter=",")
        down = np.loadtxt(HERE / f"matlab_v1_{case}_down_spins.csv", delimiter=",")
        ref_m = magnetisation_from_down_spins(down if down.ndim == 1 else down[:, 0], n)
        runs = [stoss.run(cfg["temperatures"][0], cfg, np.random.default_rng(s)) for s in (1, 2, 3)]
        print(f"{case}: tau Python {runs[0]['tau']:.6g} s, MATLAB {ref_tau[0]:.6g} s; "
              f"time step Python {runs[0]['time_step']:.6g} s, MATLAB {ref_tau[1]:.6g} s")

        if case == "net":
            ref = np.loadtxt(HERE / "matlab_v1_net_phi_20seeds.csv", delimiter=",")       # (20, N_d)
            py = np.array([stoss.run(cfg["temperatures"][0], cfg, np.random.default_rng(s))["phi"]
                           for s in range(100)])                                           # (100, N_d)
            for d in (0, 50, 100, 199):
                print(f"  delay {d:3d}: phi MATLAB {ref[:, d].mean():.3f} +- {ref[:, d].std() / np.sqrt(20):.3f}, "
                      f"Python {py[:, d].mean():.3f} +- {py[:, d].std() / np.sqrt(100):.3f}")
            delays = np.arange(ref.shape[1])
            ax.errorbar(delays[::10], ref.mean(0)[::10], ref.std(0)[::10] / np.sqrt(20), color="k",
                        fmt="o", ms=3, label="MATLAB v1.0, 20 runs")
            ax.plot(delays, py.mean(0), color="C0", label="Python, 100 runs")
            ax.set_xlabel("Delay (steps)")
            ax.set_ylabel(r"$\phi$")
        else:
            for s, r in enumerate(runs, 1):
                diff = np.max(np.abs(r["magnetisation_1"] - ref_m))
                print(f"  seed {s}: max |m_Py - m_MATLAB| = {diff:.4f}")
                ax.plot(r["time"], r["magnetisation_1"], lw=1, label=f"Python, seed {s}")
            ax.plot(runs[0]["time"], ref_m, color="k", lw=2, label="MATLAB v1.0", zorder=0)
            ax.set_xlabel("Time (s)")
            ax.set_ylabel(r"$(n_\uparrow - n_\downarrow)/N$")
        ax.set_title(case)
        ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(HERE / "compare_with_matlab_v1.png", dpi=150)


if __name__ == "__main__":
    main()
