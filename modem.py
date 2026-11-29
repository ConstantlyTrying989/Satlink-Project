"""Gray-mapped constellations, pulse shaping, hard-decision demod."""
import numpy as np

def _gray(k):
    return k ^ (k >> 1)

def constellation(name):
    """Return (table, bits_per_symbol). table[label] = unit-power point."""
    name = name.lower()
    if name == "bpsk":
        t, k = np.array([-1, 1], complex), 1
    elif name == "8psk":
        t = np.zeros(8, complex)
        for i in range(8):
            t[_gray(i)] = np.exp(2j * np.pi * i / 8)
        k = 3
    elif name == "16qam":
        lv = np.array([-3, -1, 1, 3])
        t = np.zeros(16, complex)
        for i in range(4):
            for q in range(4):
                t[(_gray(i) << 2) | _gray(q)] = lv[i] + 1j * lv[q]
        k = 4
    else:
        raise ValueError(f"unknown modulation {name}")
    return t / np.sqrt(np.mean(np.abs(t) ** 2)), k

def bits_to_symbols(bits, name):
    t, k = constellation(name)
    bits = np.asarray(bits).reshape(-1, k)
    labels = bits @ (1 << np.arange(k - 1, -1, -1))
    return t[labels]

def symbols_to_bits(sym, name):
    t, k = constellation(name)
    labels = np.argmin(np.abs(np.asarray(sym)[:, None] - t[None, :]), axis=1)
    return ((labels[:, None] >> np.arange(k - 1, -1, -1)) & 1).astype(np.uint8).ravel()

def rrc(beta, sps, span):
    """Unit-energy root-raised-cosine filter, length 2*span*sps+1."""
    n = np.arange(-span * sps, span * sps + 1) / sps
    h = np.zeros_like(n)
    for i, t in enumerate(n):
        if t == 0:
            h[i] = 1 - beta + 4 * beta / np.pi
        elif beta > 0 and abs(abs(t) - 1 / (4 * beta)) < 1e-9:
            h[i] = beta / np.sqrt(2) * ((1 + 2 / np.pi) * np.sin(np.pi / (4 * beta))
                                        + (1 - 2 / np.pi) * np.cos(np.pi / (4 * beta)))
        else:
            h[i] = (np.sin(np.pi * t * (1 - beta)) + 4 * beta * t * np.cos(np.pi * t * (1 + beta))) \
                   / (np.pi * t * (1 - (4 * beta * t) ** 2))
    return h / np.sqrt(np.sum(h ** 2))

def pulse_shape(sym, h, sps):
    up = np.zeros(len(sym) * sps, complex)
    up[::sps] = sym
    return np.convolve(up, h)
