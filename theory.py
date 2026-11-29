"""Closed-form / standard-approximation BER references (Gray mapping)."""
import numpy as np
from scipy.special import erfc

def Q(x):
    return 0.5 * erfc(x / np.sqrt(2))

def ber_awgn(mod, esn0_db):
    es = 10 ** (np.asarray(esn0_db) / 10)
    mod = mod.lower()
    if mod == "bpsk":
        return Q(np.sqrt(2 * es))
    if mod == "8psk":
        k, M = 3, 8
        return (2 / k) * Q(np.sqrt(2 * es) * np.sin(np.pi / M))
    if mod == "16qam":
        k, M = 4, 16
        return (4 / k) * (1 - 1 / np.sqrt(M)) * Q(np.sqrt(3 * es / (M - 1)))
    raise ValueError(mod)

def ber_bpsk_rayleigh(esn0_db):
    g = 10 ** (np.asarray(esn0_db) / 10)
    return 0.5 * (1 - np.sqrt(g / (1 + g)))
