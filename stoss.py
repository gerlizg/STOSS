"""
STOSS: STOchastic Spin Simulator for molecular nanomagnets as p-bits.

A p-bit is an ensemble of N identical two-state spins (molecules). At every
time step each spin flips with a probability set by its relaxation time and by
the Boltzmann factor of its Zeeman splitting. All spins of a p-bit see the
same field and the same rates, so only the number of up spins matters: the
number of flips per step is drawn from a binomial distribution, which is
statistically identical to flipping each spin separately and much faster.

Three kinds of simulation:

* constant field: relaxation of the magnetisation in a fixed field;
* ac field: response to B(t) = -B_max sin(2 pi cycles t / t_total);
* network of two p-bits: p-bit 2 feels a field set by the state of p-bit 1,
  and the association between their states is measured with the phi
  coefficient as a function of the delay.

Units: temperatures and energies in kelvin (E/k_B), fields in tesla, times in
seconds. (N_t,) means one value per time step.
"""

from pathlib import Path

import numpy as np

DATA_FOLDER = Path(__file__).resolve().parent / "data"
MU_B = 0.67171381563            # Bohr magneton / Boltzmann constant, K/T


# ---------------------------------------------------------------------------
# Compound and time scale
# ---------------------------------------------------------------------------
def load_compound(sample_id):
    """Return the parameters of one compound of data/compounds.csv.

    Parameters
    ----------
    sample_id : int
        SIMDAVIS sample ID of the compound.

    Returns
    -------
    dict
        sample_ID, compound, ion, J, g_J, Ueff_K (K), tau0_s (s),
        C (s^-1 K^-n), n, tau_QTM_s (s; 0 means no tunnelling).
    """
    import csv

    with open(DATA_FOLDER / "compounds.csv", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            if int(row["sample_ID"]) == int(sample_id):
                out = {k: (v if k in ("compound", "ion") else float(v)) for k, v in row.items()}
                out["C"] = out.pop("C_s-1K-n")
                return out
    raise ValueError(f"sample_ID {sample_id} is not in data/compounds.csv")


def relaxation_time(compound, temperature):
    """Return the relaxation time 1/tau = C T^n + 1/tau_QTM + exp(-Ueff/T)/tau_0.

    Parameters
    ----------
    compound : dict
        Output of ``load_compound``.
    temperature : float
        Temperature, K.

    Returns
    -------
    float
        Relaxation time tau, s.
    """
    raman = compound["C"] * temperature ** compound["n"]
    qtm = 1 / compound["tau_QTM_s"] if compound["tau_QTM_s"] != 0 else 0.0
    orbach = np.exp(-compound["Ueff_K"] / temperature) / compound["tau0_s"]
    return 1 / (raman + qtm + orbach)


def time_axis(tau, cfg):
    """Return the time step and the times of a simulation.

    The simulation lasts ``total_time_in_tau`` relaxation times, split into
    ``time_steps`` steps.

    Parameters
    ----------
    tau : float
        Relaxation time, s.
    cfg : dict
        Run settings (total_time_in_tau, time_steps).

    Returns
    -------
    time_step : float
        Duration of a step, s.
    time : ndarray, shape (N_t,)
        Time at the start of each step, s (time[0] = 0 is the initial state).
    """
    time_step = cfg["total_time_in_tau"] * tau / cfg["time_steps"]
    return time_step, time_step * np.arange(cfg["time_steps"])


def applied_field(time, cfg):
    """Return the field applied to p-bit 1 at each step.

    Parameters
    ----------
    time : ndarray, shape (N_t,)
        Times, s.
    cfg : dict
        Run settings (field_mode, constant_field, maximum_field, cycles).

    Returns
    -------
    ndarray, shape (N_t,)
        Field, T. For field_mode = "ac":
        B(t) = -B_max sin(2 pi cycles i / N_t), as in STOSS v1.0.
    """
    if cfg["field_mode"] == "constant":
        return np.full(len(time), float(cfg["constant_field"]))
    if cfg["field_mode"] == "ac":
        i = np.arange(len(time))
        return -cfg["maximum_field"] * np.sin(2 * np.pi * cfg["cycles"] * i / len(time))
    raise ValueError("field_mode must be 'constant' or 'ac'")


# ---------------------------------------------------------------------------
# Dynamics
# ---------------------------------------------------------------------------
def flip_probabilities(field, compound, temperature, tau, time_step, m_j):
    """Return the flip probabilities of an up and of a down spin at each step.

    The total probability of a jump during dt is 1 - exp(-dt/tau). It is
    split with the Boltzmann factor P_B = exp(-dE/T) of the Zeeman splitting
    dE = 2 M_J g_J mu_B |B| (detailed balance):

        to the lower state: (1 - exp(-dt/tau)) / (1 + P_B)
        to the upper state: P_B (1 - exp(-dt/tau)) / (1 + P_B)

    Up is the lower state for B >= 0.

    Parameters
    ----------
    field : ndarray, shape (N_t,)
        Field at each step, T.
    compound : dict
        Output of ``load_compound`` (uses g_J).
    temperature : float
        Temperature, K.
    tau : float
        Relaxation time, s.
    time_step : float
        Duration of a step, s.
    m_j : float
        M_J of the ground doublet.

    Returns
    -------
    p_up_to_down, p_down_to_up : ndarray, shape (N_t,)
    """
    total = -np.expm1(-time_step / tau)                                   # scalar
    splitting = 2 * m_j * compound["g_J"] * MU_B * np.abs(field)           # (N_t,), K
    boltzmann = np.exp(-splitting / temperature)                          # (N_t,)
    to_lower = total / (1 + boltzmann)
    to_upper = boltzmann * to_lower
    up_is_lower = field >= 0
    return np.where(up_is_lower, to_upper, to_lower), np.where(up_is_lower, to_lower, to_upper)


def simulate_pbit(p_up_to_down, p_down_to_up, n_spins, starting_fraction_up, rng):
    """Run the stochastic dynamics of one p-bit.

    Parameters
    ----------
    p_up_to_down, p_down_to_up : ndarray, shape (N_t,)
        Flip probabilities at each step (output of ``flip_probabilities``).
    n_spins : int
        Number of spins of the p-bit.
    starting_fraction_up : float
        Fraction of spins up at t = 0.
    rng : numpy.random.Generator
        Random number generator.

    Returns
    -------
    ndarray of int, shape (N_t,)
        Number of up spins at each step; element 0 is the initial state and
        element i is the state after the step that used probabilities i - 1.
    """
    n_up = np.empty(len(p_up_to_down), dtype=np.int64)                      # (N_t,)
    n_up[0] = int(round(starting_fraction_up * n_spins))
    for i in range(1, len(n_up)):
        up = n_up[i - 1]
        n_up[i] = (up - rng.binomial(up, p_up_to_down[i - 1])
                   + rng.binomial(n_spins - up, p_down_to_up[i - 1]))
    return n_up


def pbit_state(n_up, n_spins, threshold_factor):
    """Return the binary state of a p-bit at each step.

    The p-bit is in state 1 when n_up - n_down >= n_spins / threshold_factor.

    Parameters
    ----------
    n_up : ndarray of int, shape (N_t,)
        Number of up spins.
    n_spins : int
        Number of spins of the p-bit.
    threshold_factor : float
        Threshold of the collective state, as a fraction 1/threshold_factor
        of the number of spins.

    Returns
    -------
    ndarray of bool, shape (N_t,)
    """
    return (2 * n_up - n_spins) >= n_spins / threshold_factor


def coupling_field(state, coupling):
    """Return the field that p-bit 1 applies to p-bit 2.

    The field is ``coupling`` when p-bit 1 is in state 1 and zero otherwise,
    minus its average over the whole run (so that it has zero mean), as in
    STOSS v1.0.

    Parameters
    ----------
    state : ndarray of bool, shape (N_t,)
        State of p-bit 1.
    coupling : float
        Field applied when p-bit 1 is in state 1, T.

    Returns
    -------
    ndarray, shape (N_t,)
        Field on p-bit 2, T.
    """
    field = np.where(state, float(coupling), 0.0)
    return field - field.mean()


def phi_coefficient(state_1, state_2, delays):
    """Return the phi (Pearson) coefficient between two binary series.

    For each delay d, state_1(t) is compared with state_2(t + d).

    Parameters
    ----------
    state_1, state_2 : ndarray of bool, shape (N_t,)
        States of the two p-bits.
    delays : ndarray of int, shape (N_d,)
        Delays, in steps.

    Returns
    -------
    phi : ndarray, shape (N_d,)
        phi = (n00 n11 - n01 n10) / sqrt(n1. n0. n.0 n.1); 0 when a margin
        is empty.
    counts : ndarray of int, shape (N_d, 4)
        n11, n10, n01, n00 for each delay.
    """
    phi = np.zeros(len(delays))
    counts = np.zeros((len(delays), 4), dtype=np.int64)
    for k, d in enumerate(delays):
        s2 = state_2[d:]
        s1 = state_1[: len(s2)]
        n11 = np.sum(s1 & s2)
        n10 = np.sum(s1 & ~s2)
        n01 = np.sum(~s1 & s2)
        n00 = np.sum(~s1 & ~s2)
        counts[k] = n11, n10, n01, n00
        denominator = np.sqrt(float(n10 + n11) * (n00 + n01) * (n00 + n10) * (n01 + n11))
        phi[k] = (n00 * n11 - n01 * n10) / denominator if denominator > 0 else 0.0
    return phi, counts


# ---------------------------------------------------------------------------
# Complete runs
# ---------------------------------------------------------------------------
def run(temperature, cfg, rng):
    """Run one simulation at one temperature.

    Parameters
    ----------
    temperature : float
        Temperature, K.
    cfg : dict
        Run settings (see config.py).
    rng : numpy.random.Generator
        Random number generator.

    Returns
    -------
    dict
        compound, tau (s), time_step (s), time (N_t,), field_1 (N_t,),
        n_up_1 (N_t,), magnetisation_1 (N_t,) = (n_up - n_down) / N; for a
        network also field_2, n_up_2, magnetisation_2, state_1, state_2,
        delays and phi.
    """
    compound = load_compound(cfg["sample_ID"])
    m_j = compound["J"] if cfg["M_J"] == "J" else float(cfg["M_J"])
    tau = relaxation_time(compound, temperature)
    time_step, time = time_axis(tau, cfg)
    n = int(cfg["number_of_spins"])

    field_1 = applied_field(time, cfg)
    n_up_1 = simulate_pbit(*flip_probabilities(field_1, compound, temperature, tau, time_step, m_j),
                           n, cfg["starting_fraction_up"], rng)
    out = {"compound": compound, "tau": tau, "time_step": time_step, "time": time,
           "field_1": field_1, "n_up_1": n_up_1, "magnetisation_1": (2 * n_up_1 - n) / n}

    if cfg["network"]:
        state_1 = pbit_state(n_up_1, n, cfg["threshold_factor"])
        # p-bit 2 at step i responds to the state of p-bit 1 at step i - 1.
        field_2 = coupling_field(state_1, cfg["coupling_field"])
        n_up_2 = simulate_pbit(*flip_probabilities(field_2, compound, temperature, tau, time_step, m_j),
                               n, cfg["starting_fraction_up"], rng)
        state_2 = pbit_state(n_up_2, n, cfg["threshold_factor"])
        delays = np.arange(0, cfg["maximum_delay"], cfg["delay_step"])
        phi, _ = phi_coefficient(state_1, state_2, delays)
        out.update(field_2=field_2, n_up_2=n_up_2, magnetisation_2=(2 * n_up_2 - n) / n,
                   state_1=state_1, state_2=state_2, delays=delays, phi=phi)
    return out
