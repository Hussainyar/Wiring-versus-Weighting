# Wiring versus Weighting

Code accompanying the manuscript

> **Wiring versus Weighting: How Inhibitory Topology and Synaptic Efficacy Diverge in Shaping Network Excitability**
> *Authors* (in preparation)

This repository contains the simulation and analysis code used to compare two ways of setting the same mean inhibitory input in recurrent excitation–inhibition (E–I) networks of conductance-based leaky integrate-and-fire (LIF) neurons:

| Mechanism | Parameter varied | Held fixed |
|---|---|---|
| **Wiring** (connection number) | inhibitory connection probability $p_{\mathrm{inh}}$ | inhibitory synaptic increment $\Delta g_{\mathrm{inh}} = 2.0$ |
| **Weighting** (synaptic strength) | inhibitory synaptic increment $\Delta g_{\mathrm{inh}}$ | inhibitory connection probability $p_{\mathrm{inh}} = 0.01$ |

For each inhibition level, the excitatory drive $D = m_{\mathrm{ex}}\,\Delta g_{\mathrm{ex}}$ is swept and the stationary population firing rate is recorded. The firing-rate curves are then described by a mean-field logistic map, from which the replication coefficient $\alpha$, the saturation firing rate $\rho_s$, the excitability $\alpha\rho_s$ and the critical drive $D_c = 1/(\alpha\rho_s)$ are estimated.

**Main finding.** Increasing inhibition through the number of inhibitory connections lowers excitability gradually and monotonically. Increasing it through inhibitory synaptic strength produces abrupt, switch-like changes and a non-monotonic, three-regime profile (decline, plateau, paradoxical recovery) that a model with a single lumped inhibition parameter cannot capture.

---

## Repository structure

```
.
├── simulations/
│   ├── sim_connection_sweep.py   # Wiring: sweep of p_inh at fixed Δg_inh
│   └── sim_strength_sweep.py     # Weighting: sweep of Δg_inh at fixed p_inh
├── analysis/
│   └── fit_and_plot.py           # Logistic-map fit (α, ρ_s) and summary figure
├── connectivity/                 # Connectivity files (connection1000_pinh_*.dat)
├── results/                      # Simulation output (not tracked, see below)
├── figures/                      # Generated figures
├── requirements.txt
├── LICENSE
└── README.md
```

---

## Requirements

- Python ≥ 3.9
- [NumPy](https://numpy.org/)
- [Numba](https://numba.pydata.org/) (JIT compilation and parallel execution of the simulations)
- [Matplotlib](https://matplotlib.org/)

Install with

```bash
pip install -r requirements.txt
```

The simulations are parallelised with `numba.prange`. The number of threads is set by `OPTIMAL_THREADS` at the top of each simulation script and should not exceed the number of available cores.

---

## Model

| Quantity | Symbol | Value |
|---|---|---|
| Network size | $N$ | 1000 (also 5000) |
| Excitatory / inhibitory fraction | | 80 % / 20 % |
| Presynaptic slots per neuron | $5\,p\,N$ | 50 (for $N = 1000$, $p = 0.01$) |
| Integration time step | $h$ | 0.005 ms |
| Simulation length | | $10^5$ steps (500 ms); first 20 % discarded |
| Absolute refractory period | $\tau_{\mathrm{ref}}$ | 5 ms |
| Membrane time constant (E / I) | $\tau_m$ | 10 ms / 20 ms |
| Synaptic decay time (E / I) | $\tau_{\mathrm{ex}}, \tau_{\mathrm{inh}}$ | 5 ms / 10 ms |
| Resting potential | $V_{\mathrm{rest}}$ | −60 mV |
| Firing threshold | $V_{\mathrm{th}}$ | −50 mV |
| Reversal potentials (E / I) | $E_{\mathrm{ex}}, E_{\mathrm{inh}}$ | 0 mV / −80 mV |
| Excitatory multiplier | $m_{\mathrm{ex}}$ | 8 |

Membrane potentials are integrated with an exact exponential update between time steps. Random numbers are generated with a Numba port of the Fortran `ran2` generator, so results are reproducible for a given seed.

The **mean inhibitory input** used to match the two mechanisms is

$$
\bar G_{\mathrm{inh}} = p_{\mathrm{inh}}\, N_{\mathrm{inh}}\, \Delta g_{\mathrm{inh}},
$$

where $N_{\mathrm{inh}} = 0.2\,N$.

---

## Usage

### 1. Connectivity

Each simulation reads a connectivity file of the form `connection1000_pinh_<p>.dat`, with one entry per line:

```
<postsynaptic index> <slot index> <presynaptic index>
```

(1-based indices; a presynaptic index of 0 marks an empty slot.) Place these files in the working directory, or in `connectivity/` and adjust the path in the scripts.

### 2. Simulations

```bash
# Wiring: 100 values of p_inh from 0.010 to 0.001, Δg_inh = 2.0
python simulations/sim_connection_sweep.py

# Weighting: 100 values of Δg_inh from 0.02 to 2.0, p_inh = 0.01
python simulations/sim_strength_sweep.py
```

For each inhibition level, the excitatory increment $\Delta g_{\mathrm{ex}}$ is swept over 50 values (0 to 0.49, step 0.01). Each run writes one file

```
firing_rates_N1000_<pinh|dginh>_<value>.dat
```

with three columns: `Trial_ID`, `D = m_ex·Δg_ex`, `firing rate (Hz)`. Summary and timing files are written to the same output folder.

### 3. Fitting and figures

```bash
python analysis/fit_and_plot.py
```

For each firing-rate curve, the script

1. finds the onset of activity (first $D$ with $\rho > 0.1$ Hz);
2. selects a fitting window of seven grid points, starting three points above onset;
3. regresses $\rho$ linearly on $1/D$, following the stable-state solution of the logistic map,
   $\rho^{*} = \rho_s - 1/(\alpha D)$, so that $\alpha = -1/\text{slope}$ and $\rho_s = \text{intercept}$;
4. rejects fits with a non-negative slope, a non-positive intercept, or a mean relative error above 0.5;
5. restricts both mechanisms to their common range of $\bar G_{\mathrm{inh}}$.

The input folders for $N = 1000$ and $N = 5000$ are set in the `dirs` dictionary at the top of the script. The output figure (`network_comparison.png`) shows $\alpha$ and $\rho_s$ against total inhibition, and $\alpha$ against $\rho_s$, for both mechanisms and network sizes.

---

## Reproducing the results

| Step | Script | Approximate cost |
|---|---|---|
| Wiring sweep, $N = 1000$ | `sim_connection_sweep.py` | 100 levels × 50 drives |
| Weighting sweep, $N = 1000$ | `sim_strength_sweep.py` | 100 levels × 50 drives |
| Fit and figure | `fit_and_plot.py` | seconds |

Simulation output is not tracked in this repository because of its size. Data are available from the authors on request *(or: deposited at [Zenodo DOI])*.

---

## Citation

If you use this code, please cite:

```bibtex
@article{wiring_weighting,
  title   = {Wiring versus Weighting: How Inhibitory Topology and Synaptic Efficacy
             Diverge in Shaping Network Excitability},
  author  = {...},
  journal = {...},
  year    = {...}
}
```

## License

Released under the MIT License (see `LICENSE`).

## Contact

For questions, please open an issue or contact *[name, email]*.
