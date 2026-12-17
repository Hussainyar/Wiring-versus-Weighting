# Wiring versus Weighting

Code for the manuscript **"Wiring versus Weighting: How Inhibitory Topology and Synaptic Efficacy Diverge in Shaping Network Excitability."**

We simulate recurrent excitation–inhibition networks of leaky integrate-and-fire neurons and compare two ways of increasing inhibition: more inhibitory connections versus stronger inhibitory synapses. Network excitability is quantified by fitting a mean-field logistic model to the simulated firing rates.

## Requirements

- Python ≥ 3.9
- NumPy, Numba, Matplotlib

```bash
pip install -r requirements.txt
```

## Files

| File | Description |
|---|---|
| `model.py` | Network model and parallel simulation |
| `config.py` | Parameter sweeps for the two mechanisms |
| `simulate.py` | Runs the simulations |
| `fit.py` | Logistic-model fit |


## Usage

```bash
# Inhibition via connection number
python simulate.py connection --n 1000

# Inhibition via synaptic strength
python simulate.py strength --n 1000

# Fit the logistic model and plot the results
python plot_network_comparison.py --sizes 1000 5000
```

The simulations read connectivity files `connection<N>_pinh_<p>.dat` from `connectivity/`. Run `python simulate.py -h` for all options.

## Citation

If you use this code, please cite the accompanying paper (reference to be added).

## License

MIT License. See `LICENSE`.
