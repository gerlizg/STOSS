# STOSS: STOchastic Spin Simulator

STOSS simulates lanthanide molecular nanomagnets as probabilistic bits
(p-bits). Each p-bit is an ensemble of identical two-state spins that flip
at random, with probabilities set by the relaxation time of the molecule and
by the Boltzmann factor of the Zeeman splitting. The code was written for

> G. M. Gutiérrez-Finol, S. Giménez-Santamarina, Z. Hu, L. E. Rosaleny,
> S. Cardona-Serra and A. Gaita-Ariño, *Lanthanide molecular nanomagnets as
> probabilistic bits*, npj Comput. Mater. **9**, 196 (2023).
> https://doi.org/10.1038/s41524-023-01149-7

It can simulate:

1. the relaxation of the magnetisation in a constant field;
2. the response to an oscillating (ac) field;
3. a network of two p-bits, where the state of the first one sets the field
   on the second, and the correlation between the two (the phi coefficient)
   as a function of the delay.

Version 2 is written in Python. The MATLAB version used for the paper is kept
in the history under the tag [`v1.0`](../../tree/v1.0). See [NEWS.md](NEWS.md)
for what changed.

## Installation

You need Python 3.9 or newer with NumPy and Matplotlib:

```
pip install -r requirements.txt
```

## Running a simulation

Edit `config.py` and run

```
python main.py
```

The default run is a network of two p-bits of 10⁶ molecules of
[Dy(bath)(tcpb)₃] at 4 K, with 10 000 time steps. It takes a few seconds.

## The model

For every compound, the relaxation time at temperature *T* is

```
1/τ = C·Tⁿ + 1/τ_QTM + exp(−U_eff/T)/τ₀
```

(Raman, quantum tunnelling and Orbach), with the parameters of
`data/compounds.csv`. The rate does not depend on the field. A run lasts
`total_time_in_tau` relaxation times (20 by default), split into
`time_steps` steps of length Δt.

During one step a spin jumps with total probability 1 − exp(−Δt/τ). This is
split between the two directions with the Boltzmann factor of the Zeeman
splitting,

```
ΔE = 2·M_J·g_J·μ_B·|B|      (in kelvin, μ_B/k_B = 0.6717 K/T)
p(to the lower state) = (1 − exp(−Δt/τ)) / (1 + exp(−ΔE/T))
p(to the upper state) = exp(−ΔE/T) · p(to the lower state)
```

so that the populations relax to thermal equilibrium. "Up" is the lower
state when B ≥ 0. All spins of a p-bit see the same field and the same
probabilities, so the code only keeps the number of up spins, and the number
of spins that flip in each step is drawn from a binomial distribution. This
gives exactly the same statistics as flipping each spin separately, and the
run time does not depend on the number of spins.

**ac field.** The field on p-bit 1 is B(t) = −B_max·sin(2π·cycles·i/N_t).

**Network of two p-bits.** A p-bit is in state 1 when
n_up − n_down ≥ N/`threshold_factor`. When p-bit 1 is in state 1, p-bit 2
feels the field `coupling_field`, and zero otherwise; the average over the
whole run is then subtracted, so that the field on p-bit 2 has zero mean.
p-bit 2 at step i responds to the state of p-bit 1 at step i − 1. The
association between the two states is measured with the phi coefficient

```
φ(d) = (n₀₀·n₁₁ − n₀₁·n₁₀) / sqrt(n₁·n₀·n·₀·n·₁)
```

comparing p-bit 1 at time t with p-bit 2 at time t + d, for delays d from 0
to `maximum_delay` in steps of `delay_step`.

## Settings (`config.py`)

| Setting | Meaning |
|---|---|
| `sample_ID` | SIMDAVIS sample ID of the compound (`data/compounds.csv`) |
| `temperatures` | list of temperatures, K |
| `number_of_spins` | molecules in each p-bit |
| `starting_fraction_up` | fraction of spins up at t = 0 (0.5: unmagnetised) |
| `M_J` | `"J"` uses the J of the ion; a number fixes M_J (v1.0 used 7.5 for every ion) |
| `time_steps`, `total_time_in_tau` | number of steps and duration of the run in units of τ |
| `field_mode` | `"constant"` or `"ac"` |
| `constant_field` | field for `"constant"`, T |
| `maximum_field`, `cycles` | amplitude (T) and number of periods for `"ac"` |
| `network` | `True` for two p-bits |
| `coupling_field` | field on p-bit 2 when p-bit 1 is in state 1, T |
| `threshold_factor` | a p-bit is in state 1 when n_up − n_down ≥ N/threshold_factor |
| `maximum_delay`, `delay_step` | delays for φ, in steps |
| `seed` | seed of the random number generator |
| `save_results`, `output_folder`, `make_plots` | output options |

## Output

For each temperature T, in `output_folder`:

* `pbits_<T>K.csv`: time (s), field on p-bit 1 (T) and its reduced
  magnetisation (n_up − n_down)/N; for a network also the field and
  magnetisation of p-bit 2 and the states of both p-bits;
* `phi_<T>K.csv` (network): delay in steps and in seconds, and φ;
* `pbits_<T>K.png`: figure of the run;
* `summary.csv`: sample ID, temperature, τ and Δt of every run.

## Data

* `data/compounds.csv`: relaxation parameters of the compounds, taken from
  the SIMDAVIS dataset (Y. Duan *et al.*, *Data-driven design of molecular
  nanomagnets*, Nat. Commun. **13**, 7626 (2022),
  https://doi.org/10.1038/s41467-022-35336-9): sample ID, compound, ion,
  J, Landé factor g_J, U_eff (K), τ₀ (s), C (s⁻¹ K⁻ⁿ), n and τ_QTM (s;
  0 means no tunnelling).
* `data/Dy6_decay_<T>K.csv`: measured magnetisation decays of Dy6
  (sample 2) at 2, 40 and 80 K (time in s; magnetisation), for comparison.

## Validation

`validation/compare_with_matlab_v1.py` runs three cases with the settings of
v1.0 (a decay, an ac run and a two-p-bit network) and compares them with the
output of the MATLAB code stored in the same folder. The decays and ac runs
agree within the statistical noise of 20 000 spins (1/√N ≈ 0.007), and the
average φ of 100 Python runs agrees with the average of 20 MATLAB runs
within its error bars.

## Contact

Gerliz M. Gutiérrez-Finol, Instituto de Ciencia Molecular (ICMol),
Universitat de València. gerliz.gutierrez@uv.es
