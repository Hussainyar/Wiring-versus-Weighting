# Wiring versus Weighting

Code for the manuscript **"Wiring versus Weighting: How Inhibitory Topology and Synaptic Efficacy Diverge in Shaping Network Excitability."**

We simulate recurrent excitation–inhibition networks of leaky integrate-and-fire neurons and compare two ways of increasing inhibition: more inhibitory connections versus stronger inhibitory synapses. Network excitability is quantified by fitting a mean-field logistic model to the simulated firing rates.

## Requirements

- Python ≥ 3.9
- NumPy, Numba, Matplotlib

```bash
pip install -r requirements.txt
```

## Usage

```bash
# Inhibition via connection number
python simulations/sim_connection_sweep.py

# Inhibition via synaptic strength
python simulations/sim_strength_sweep.py

# Fit the logistic model and plot the results
python analysis/fit_and_plot.py
```

The simulations require the connectivity files `connection1000_pinh_*.dat` in the working directory.

## Citation

If you use this code, please cite the accompanying paper (reference to be added).

## License

MIT License. See `LICENSE`.
