"""Feedforward timing (Oerder-Meyr) and decision-directed carrier PLL."""
import numpy as np
from scipy.interpolate import interp1d
from .modem import constellation

def timing_offset(y, sps):
    """Estimate best sampling instant in samples, in [0, sps)."""
    n = np.arange(len(y))
    s = np.sum(np.abs(y) ** 2 * np.exp(-2j * np.pi * n / sps))
    return (-np.angle(s) / (2 * np.pi) * sps) % sps

def sample(y, t0, sps):
    idx = np.arange(t0, len(y) - 1, sps)
    return interp1d(np.arange(len(y)), y, kind="cubic")(idx)

def dd_pll(sym, mod, bn=0.01, zeta=0.707):
    """2nd-order decision-directed PLL. bn = normalised loop BW (per symbol).
    Returns (corrected symbols, phase trajectory)."""
    t, _ = constellation(mod)
    den = 1 + 2 * zeta * bn + bn ** 2
    g1, g2 = 4 * zeta * bn / den, 4 * bn ** 2 / den
    ph = fr = 0.0
    out, tr = np.empty_like(sym), np.empty(len(sym))
    for i, s in enumerate(sym):
        y = s * np.exp(-1j * ph)
        d = t[np.argmin(np.abs(y - t))]
        e = np.imag(y * np.conj(d)) / abs(d) ** 2
        out[i], tr[i] = y, ph
        fr += g2 * e
        ph += g1 * e + fr
    return out, tr
