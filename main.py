"""
Run STOSS with the settings of config.py.

    python main.py

For each temperature T the results are written to the output folder of
config.py:

* ``pbits_<T>K.csv``: time_s, field_1_T, magnetisation_1 (and field_2_T,
  magnetisation_2, state_1, state_2 for a network);
* ``phi_<T>K.csv`` (network only): delay_steps, delay_s, phi;
* ``summary.csv``: sample_ID, temperature_K, tau_s, time_step_s;
* a PNG figure per temperature if make_plots is True.
"""

import time
from pathlib import Path

import numpy as np

import stoss
from config import user_configurations


def save_csv(path, columns, header):
    """Write equal-length columns to a CSV file.

    Parameters
    ----------
    path : pathlib.Path
        File to write.
    columns : list of ndarray, each of shape (N,)
        Columns of the file.
    header : str
        Comma-separated column names.
    """
    np.savetxt(path, np.column_stack(columns), delimiter=",", header=header,
               comments="", fmt="%.8g")


def plot_run(result, temperature, cfg, path):
    """Save a figure of one run.

    Parameters
    ----------
    result : dict
        Output of stoss.run.
    temperature : float
        K.
    cfg : dict
        Run settings.
    path : pathlib.Path
        PNG file to write.
    """
    import matplotlib.pyplot as plt

    t = result["time"]
    rows = 3 if cfg["network"] else 1
    fig, axes = plt.subplots(rows, 1, figsize=(7, 2.6 * rows), squeeze=False)
    ax = axes[0, 0]
    ax.plot(t, result["magnetisation_1"], color="#5b3f8c", label="p-bit 1")
    if cfg["network"]:
        ax.plot(t, result["magnetisation_2"], color="#c27ba0", label="p-bit 2")
    ax.set_ylabel(r"$(n_\uparrow - n_\downarrow)/N$")
    ax.set_xlabel("Time (s)")
    if cfg["field_mode"] == "ac":
        twin = ax.twinx()
        twin.plot(t, result["field_1"] * 1e3, "--", color="0.5", lw=1)
        twin.set_ylabel("Field (mT)")
    ax.legend(frameon=False, loc="upper right")
    ax.set_title(f"{result['compound']['compound']} at {temperature:g} K")
    if cfg["network"]:
        axes[1, 0].step(t, result["state_1"], where="post", color="#5b3f8c", label="p-bit 1")
        axes[1, 0].step(t, result["state_2"] + 1.2, where="post", color="#c27ba0", label="p-bit 2")
        axes[1, 0].set_yticks([0, 1, 1.2, 2.2], ["0", "1", "0", "1"])
        axes[1, 0].set_ylabel("State")
        axes[1, 0].legend(frameon=False, loc="upper right")
        axes[2, 0].plot(result["delays"] * result["time_step"], result["phi"], color="#3f2a66")
        axes[2, 0].set_xlabel("Delay (s)")
        axes[2, 0].set_ylabel(r"$\phi$")
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def main():
    """Run every temperature of config.py and save the results."""
    cfg = user_configurations()
    rng = np.random.default_rng(cfg["seed"])
    out = Path(cfg["output_folder"])
    if cfg["save_results"] or cfg["make_plots"]:
        out.mkdir(exist_ok=True)

    start = time.perf_counter()
    summary = []
    for temperature in cfg["temperatures"]:
        r = stoss.run(temperature, cfg, rng)
        summary.append((cfg["sample_ID"], temperature, r["tau"], r["time_step"]))
        print(f"{r['compound']['compound']} at {temperature:g} K: tau = {r['tau']:.4g} s, "
              f"time step = {r['time_step']:.4g} s")
        if cfg["save_results"]:
            columns = [r["time"], r["field_1"], r["magnetisation_1"]]
            header = "time_s,field_1_T,magnetisation_1"
            if cfg["network"]:
                columns += [r["field_2"], r["magnetisation_2"], r["state_1"], r["state_2"]]
                header += ",field_2_T,magnetisation_2,state_1,state_2"
                save_csv(out / f"phi_{temperature:g}K.csv",
                         [r["delays"], r["delays"] * r["time_step"], r["phi"]], "delay_steps,delay_s,phi")
            save_csv(out / f"pbits_{temperature:g}K.csv", columns, header)
        if cfg["make_plots"]:
            plot_run(r, temperature, cfg, out / f"pbits_{temperature:g}K.png")
    if cfg["save_results"]:
        save_csv(out / "summary.csv", [np.array(c) for c in zip(*summary)],
                 "sample_ID,temperature_K,tau_s,time_step_s")
    print(f"Simulation time: {time.perf_counter() - start:.1f} s")


if __name__ == "__main__":
    main()
