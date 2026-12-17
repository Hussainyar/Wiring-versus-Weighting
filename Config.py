"""Inhibition sweeps for the two mechanisms."""

MECHANISMS = {
    "connection": {"key": "pinh", "range": (0.01, 0.001), "p_inh": None, "dg_inh": 2.0},
    "strength": {"key": "dginh", "range": (0.02, 2.0), "p_inh": 0.01, "dg_inh": None},
}


def inhibition_params(mechanism, value):
    """Return (p_inh, dg_inh) for one value of the swept parameter."""
    cfg = MECHANISMS[mechanism]
    p_inh = value if cfg["p_inh"] is None else cfg["p_inh"]
    dg_inh = value if cfg["dg_inh"] is None else cfg["dg_inh"]
    return p_inh, dg_inh


def total_inhibition(p_inh, dg_inh, n_inh):
    return p_inh * n_inh * dg_inh
