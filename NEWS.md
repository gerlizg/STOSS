# News

## STOSS 2.0.0

STOSS is now written in Python. The MATLAB code of the paper is kept under
the tag `v1.0`.

### Faster

* v1.0 stored the state of every spin at every step. With 10⁶ spins and
  10⁴ steps that is a matrix of 40 GB, which is why the code had to split
  long runs into three parts. Version 2 only keeps the number of up spins of
  each p-bit and draws the number of flips per step from a binomial
  distribution. The statistics are the same, and the default example
  (two p-bits of 10⁶ spins, 10⁴ steps) runs in about 4 s.

### Bugs fixed

* `main.m` stopped at the end with an error (`extension` was not defined),
  so the summary and the results were never saved.
* M_J = 7.5 was used for every ion. It is now the J of the ion: 15/2 for
  Dy and Er, 6 for Tb and Tm, 8 for Ho and 9/2 for Nd. This changes the
  Zeeman splitting, and therefore the results in a field, for all non-Dy
  compounds. Set `M_J = 7.5` in `config.py` to reproduce v1.0.
* The Landé factor of the three Tm compounds (samples 871, 876 and 877) was
  1.34–1.36 in the data file; it is now 7/6, the value of Tm³⁺.
* The threshold of the p-bit state was stored as an 8-bit integer and
  could not exceed 255, so it was wrong for N/threshold > 255.
* φ(delay) was stored at the index of the delay, which left gaps and gave
  arrays of the wrong length when the delay step was larger than 1.
* A negative constant field did not exchange the flip probabilities, so the
  wrong state was favoured.
* The time axis was `linspace(0, t_total, N_t)`, whose spacing does not
  match the time step t_total/N_t of the simulation.
* The flip probability 1 − exp(−Δt/τ) was computed with a 25-term series,
  which is wrong when Δt is not much smaller than τ. It is now computed
  exactly.

### Other changes

* All settings are in `config.py`, with units and comments, instead of
  `user_configurations.xlsx`.
* Compounds are chosen by their SIMDAVIS sample ID instead of a row number.
  `data/compounds.csv` (formerly `full_data_file.csv`) has new columns for
  the ion and its J, and a duplicated row of sample 1132 was removed.
* Results are written as CSV files and PNG figures.
* `validation/` compares version 2 with the MATLAB code.

## STOSS 1.0

MATLAB version used for G. M. Gutiérrez-Finol *et al.*, *Lanthanide
molecular nanomagnets as probabilistic bits*, npj Comput. Mater. **9**, 196
(2023).
