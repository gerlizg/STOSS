"""
Settings of a STOSS run. Edit and run ``python main.py``.

Units: temperatures in K, fields in T, times in s.
"""


def user_configurations():
    """Return the settings of a run.

    Returns
    -------
    dict
        Settings described in the comment next to each entry.
    """
    return {
        # ----------------------------------------------------------------
        # Compound and conditions
        # ----------------------------------------------------------------
        "sample_ID": 1132,             # SIMDAVIS sample ID of a compound in data/compounds.csv
        "temperatures": [4],           # temperatures, K (list, length N_T)
        "number_of_spins": 1e6,        # spins (molecules) in each p-bit
        "starting_fraction_up": 0.5,   # fraction of spins up at t = 0
        "M_J": "J",                    # M_J of the ground doublet: "J" (the ion's J, from compounds.csv)
                                       # or a number (STOSS v1.0 used 7.5 for every ion)

        # ----------------------------------------------------------------
        # Time
        # ----------------------------------------------------------------
        "time_steps": 10000,           # number of steps
        "total_time_in_tau": 20,       # duration of the run in units of the relaxation time tau

        # ----------------------------------------------------------------
        # Field on p-bit 1
        # ----------------------------------------------------------------
        "field_mode": "constant",      # "constant" or "ac"
        "constant_field": 0.0,         # field for field_mode = "constant", T
        "maximum_field": 2.5e-4,       # amplitude for field_mode = "ac", T
        "cycles": 4,                   # number of ac periods during the run

        # ----------------------------------------------------------------
        # Network of two p-bits
        # ----------------------------------------------------------------
        "network": True,               # True: p-bit 2 feels a field set by the state of p-bit 1
        "coupling_field": 0.02,        # field on p-bit 2 when p-bit 1 is in state 1 (before removing the mean), T
        "threshold_factor": 9000,      # a p-bit is in state 1 when n_up - n_down >= N / threshold_factor
        "maximum_delay": 1000,         # largest delay for the phi coefficient, steps
        "delay_step": 1,               # step between delays, steps

        # ----------------------------------------------------------------
        # Numerics and output
        # ----------------------------------------------------------------
        "seed": 1,                     # seed of the random number generator
        "save_results": True,          # write CSV files to output_folder
        "output_folder": "results",
        "make_plots": True,            # save PNG figures
    }
