"""Fit the stable state of the logistic map, rho = rho_s - 1 / (alpha * D)."""

import re
from pathlib import Path

import numpy as np

from config import MECHANISMS, inhibition_params, total_inhibition


def load_rates(path):
    """Trial-averaged firing rate for each excitatory drive D."""
    _, drive, rate = np.loadtxt(path, ndmin=2).T
    d = np.unique(drive)
    return d, np.array([rate[drive == x].mean() for x in d])


def fit_logistic(drive, rate, onset=0.1, offset=3, width=7, max_error=0.5):
    """Return (alpha, rho_s), or None if the fit is rejected."""
    active = np.flatnonzero(rate > onset)
    if active.size == 0:
        return None
    start = active[0] + offset
    stop = start + width
    if stop > len(drive):
        return None

    x, y = 1.0 / drive[start:stop], rate[start:stop]
    slope, intercept = np.polyfit(x, y, 1)
    if slope > -1e-6 or intercept <= 0:
        return None

    error = np.mean(np.abs(slope * x + intercept - y) / (y + 1e-6))
    if error > max_error:
        return None
    return -1.0 / slope, intercept


def fit_directory(directory, mechanism, n_inh):
    """Fit every firing-rate file in a directory; return arrays sorted by total inhibition."""
    key = MECHANISMS[mechanism]["key"]
    rows = []
    for path in Path(directory).glob("firing_rates_*.dat"):
        match = re.search(rf"_{key}_(\d+\.\d+)\.dat$", path.name)
        if match is None:
            continue
        result = fit_logistic(*load_rates(path))
        if result is None:
            continue
        g = total_inhibition(*inhibition_params(mechanism, float(match.group(1))), n_inh)
        rows.append((g, *result))

    g, alpha, rho_s = np.array(sorted(rows)).T if rows else (np.array([]),) * 3
    return {"G": g, "alpha": alpha, "rho_s": rho_s}


def common_range(results):
    """Keep only the inhibition levels covered by all mechanisms."""
    if any(r["G"].size == 0 for r in results.values()):
        return results
    g_min = max(r["G"].min() for r in results.values())
    return {m: {k: v[r["G"] >= g_min] for k, v in r.items()} for m, r in results.items()}
