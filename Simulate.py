"""Sweep the excitatory drive for each inhibition level of one mechanism."""

import argparse
from pathlib import Path

import numba
import numpy as np

from config import MECHANISMS, inhibition_params
from model import NetworkParams, load_connectivity, run_sweep


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mechanism", choices=MECHANISMS)
    parser.add_argument("--n", type=int, default=1000, help="number of neurons")
    parser.add_argument("--steps", type=int, default=100_000, help="time steps per simulation")
    parser.add_argument("--levels", type=int, default=100, help="number of inhibition levels")
    parser.add_argument("--trials", type=int, default=1, help="trials per inhibition level")
    parser.add_argument("--drives", type=int, default=50, help="number of excitatory increments")
    parser.add_argument("--dg-ex-step", type=float, default=0.01)
    parser.add_argument("--conn-dir", type=Path, default=Path("connectivity"))
    parser.add_argument("--out-dir", type=Path, default=Path("results"))
    parser.add_argument("--threads", type=int, default=numba.config.NUMBA_NUM_THREADS)
    return parser.parse_args()


def main():
    args = parse_args()
    numba.set_num_threads(args.threads)

    params = NetworkParams(n=args.n, n_steps=args.steps)
    cfg = MECHANISMS[args.mechanism]
    values = np.linspace(*cfg["range"], args.levels)
    dg_ex_values = args.dg_ex_step * np.arange(args.drives)

    out_dir = args.out_dir / f"{args.mechanism}_N{args.n}"
    out_dir.mkdir(parents=True, exist_ok=True)

    for level, value in enumerate(values):
        p_inh, dg_inh = inhibition_params(args.mechanism, value)
        pre = load_connectivity(args.conn_dir / f"connection{args.n}_pinh_{p_inh:.4f}.dat",
                                params.n, params.n_slots)
        seed_offset = level * args.trials if args.mechanism == "connection" else 0
        seeds = seed_offset + np.arange(args.trials)
        rates = run_sweep(pre, params, dg_inh, dg_ex_values, seeds)

        trial, drive = np.meshgrid(np.arange(1, args.trials + 1), dg_ex_values * params.m_ex,
                                   indexing="ij")
        table = np.column_stack([trial.ravel(), drive.ravel(), rates.ravel()])
        path = out_dir / f"firing_rates_N{args.n}_{cfg['key']}_{value:.4f}.dat"
        np.savetxt(path, table, fmt=["%5d", "%10.2f", "%17.8e"],
                   header=f"p_inh = {p_inh:.4f}, dg_inh = {dg_inh:.4f}\ntrial  D  rate_Hz")
        print(f"[{level + 1}/{args.levels}] {path.name}")


if __name__ == "__main__":
    main()
