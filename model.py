"""Conductance-based leaky integrate-and-fire network."""

from dataclasses import dataclass

import numpy as np
from numba import njit, prange

M1, IA1, IC1 = 259200, 7141, 54773
M2, IA2, IC2 = 134456, 8121, 28411
M3, IA3, IC3 = 243000, 4561, 51349
RM1, RM2 = 3.85802e-6, 7.43738e-6


@dataclass(frozen=True)
class NetworkParams:
    n: int = 1000
    frac_exc: float = 0.8
    p: float = 0.01
    m_ex: float = 8.0
    h: float = 0.005
    n_steps: int = 100_000
    t_ref: float = 5.0
    tau_m_exc: float = 10.0
    tau_m_inh: float = 20.0
    tau_ex: float = 5.0
    tau_inh: float = 10.0
    v_rest: float = -60.0
    v_th: float = -50.0
    e_ex: float = 0.0
    e_inh: float = -80.0

    @property
    def n_exc(self):
        return int(self.n * self.frac_exc)

    @property
    def n_inh(self):
        return self.n - self.n_exc

    @property
    def n_slots(self):
        return int(5 * self.p * self.n)

    @property
    def n_ref(self):
        return int(round(self.t_ref / self.h))


@njit
def ran2_init(seed):
    idum = -1 - seed
    ix1 = (IC1 - idum) % M1
    ix1 = (IA1 * ix1 + IC1) % M1
    ix2 = ix1 % M2
    ix1 = (IA1 * ix1 + IC1) % M1
    ix3 = ix1 % M3
    return ix1, ix2, ix3


@njit
def ran2(ix1, ix2, ix3):
    ix1 = (IA1 * ix1 + IC1) % M1
    ix2 = (IA2 * ix2 + IC2) % M2
    ix3 = (IA3 * ix3 + IC3) % M3
    return (ix1 + ix2 * RM2) * RM1, ix1, ix2, ix3


@njit
def simulate_rate(pre, n_exc, tau_m, dg_ex, dg_inh, seed, h, n_steps, n_ref,
                  tau_ex, tau_inh, v_rest, v_th, e_ex, e_inh):
    """Mean firing rate (Hz) after discarding the first 20% of the simulation."""
    n, n_slots = pre.shape
    decay_ex = np.exp(-h / tau_ex)
    decay_inh = np.exp(-h / tau_inh)

    v = np.empty(n)
    g_ex = np.empty(n)
    g_inh = np.empty(n)
    ref = np.zeros(n, dtype=np.int64)
    fire = np.zeros(n, dtype=np.bool_)

    ix1, ix2, ix3 = ran2_init(seed)
    for i in range(n):
        x, ix1, ix2, ix3 = ran2(ix1, ix2, ix3)
        v[i] = v_rest + np.exp((x - 1) * 100) * (v_th - v_rest)
        x, ix1, ix2, ix3 = ran2(ix1, ix2, ix3)
        g_ex[i] = np.exp((x - 1) * 100) * n_slots * dg_ex
        x, ix1, ix2, ix3 = ran2(ix1, ix2, ix3)
        g_inh[i] = np.exp((x - 1) * 100) * n_slots * dg_inh

    transient = n_steps // 5
    n_spikes = 0
    for step in range(n_steps):
        for i in range(n):
            for k in range(n_slots):
                j = pre[i, k]
                if j > 0 and fire[j - 1]:
                    if j <= n_exc:
                        g_ex[i] += dg_ex
                    else:
                        g_inh[i] += dg_inh
            g_ex[i] *= decay_ex
            g_inh[i] *= decay_inh

            if ref[i] == 0:
                a = (v_rest + g_ex[i] * e_ex + g_inh[i] * e_inh) / tau_m[i]
                b = (1.0 + g_ex[i] + g_inh[i]) / tau_m[i]
                d = np.exp(-b * h)
                v[i] = v[i] * d + (1.0 - d) * a / b

        for i in range(n):
            fire[i] = v[i] >= v_th
            if fire[i]:
                v[i] = v_rest
                ref[i] = n_ref
                if step > transient:
                    n_spikes += 1
            if ref[i] > 0:
                ref[i] -= 1

    return n_spikes * 1000.0 / ((n_steps - transient) * h * n)


@njit(parallel=True)
def _sweep(pre, n_exc, tau_m, dg_ex_values, dg_inh, seeds, h, n_steps, n_ref,
           tau_ex, tau_inh, v_rest, v_th, e_ex, e_inh):
    n_trials, n_drives = len(seeds), len(dg_ex_values)
    rates = np.zeros((n_trials, n_drives))
    for idx in prange(n_trials * n_drives):
        t, k = idx // n_drives, idx % n_drives
        rates[t, k] = simulate_rate(pre, n_exc, tau_m, dg_ex_values[k], dg_inh, seeds[t],
                                    h, n_steps, n_ref, tau_ex, tau_inh,
                                    v_rest, v_th, e_ex, e_inh)
    return rates


def run_sweep(pre, params, dg_inh, dg_ex_values, seeds):
    """Firing rates of shape (len(seeds), len(dg_ex_values))."""
    tau_m = np.where(np.arange(params.n) < params.n_exc, params.tau_m_exc, params.tau_m_inh)
    return _sweep(pre, params.n_exc, tau_m, np.asarray(dg_ex_values, float), float(dg_inh),
                  np.asarray(seeds, np.int64), params.h, params.n_steps, params.n_ref,
                  params.tau_ex, params.tau_inh, params.v_rest, params.v_th,
                  params.e_ex, params.e_inh)


def load_connectivity(path, n, n_slots):
    """Read 'post slot pre' triplets (1-based) into an (n, n_slots) array of presynaptic indices."""
    post, slot, pre_idx = np.loadtxt(path, dtype=np.int64, ndmin=2).T
    keep = (post <= n) & (slot <= n_slots)
    pre = np.zeros((n, n_slots), dtype=np.int64)
    pre[post[keep] - 1, slot[keep] - 1] = pre_idx[keep]
    return pre
