"""End-to-end chain: bits -> mod -> RRC -> channel -> MF -> sync -> demod -> BER."""
import numpy as np
import modem, channel, sync

def _align(rx, tx, maxlag=3, n=1000):
    best, lag = -1, 0
    for l in range(-maxlag, maxlag + 1):
        a, b = (rx[l:], tx) if l >= 0 else (rx, tx[-l:])
        m = min(len(a), len(b), n)
        c = abs(np.sum(a[:m] * np.conj(b[:m])))
        if c > best:
            best, lag = c, l
    return lag

def ber_symbol_level(mod, esn0_db, nsym, rng, fade=False):
    """Ideal-sync Monte Carlo (symbol rate). fade=True -> Rayleigh w/ CSI (BPSK)."""
    _, k = modem.constellation(mod)
    bits = rng.integers(0, 2, nsym * k).astype(np.uint8)
    s = modem.bits_to_symbols(bits, mod)
    if fade:
        h = channel.fading(nsym, rng)
        r = channel.awgn(s * h, esn0_db, rng) * np.conj(h) / np.abs(h)
    else:
        r = channel.awgn(s, esn0_db, rng)
    return np.mean(modem.symbols_to_bits(r, mod) != bits)

def run_chain(mod, esn0_db, nsym=20000, sps=4, span=8, beta=0.35, rng=None,
              fd_norm=0.0, phase0=0.0, pn_linewidth_norm=0.0, delay=0.0, use_sync=True):
    """fd_norm / pn_linewidth_norm are relative to symbol rate (Rs = 1)."""
    rng = rng or np.random.default_rng(0)
    _, k = modem.constellation(mod)
    bits = rng.integers(0, 2, nsym * k).astype(np.uint8)
    tx = modem.bits_to_symbols(bits, mod)
    h = modem.rrc(beta, sps, span)
    x = modem.pulse_shape(tx, h, sps)
    fs = float(sps)
    x = channel.frac_delay(x, delay) if delay else x
    x = channel.frequency_offset(x, fd_norm, fs, phase0)
    x = channel.phase_noise(x, pn_linewidth_norm, fs, rng)
    x = channel.awgn(x, esn0_db, rng)
    y = np.convolve(x, h)
    base = 2 * span * sps                       # filter-pair group delay
    if use_sync:
        t0 = sync.timing_offset(y[base:-base], sps)
        rx = sync.sample(y[base:-base], t0, sps)
        rx, _ = sync.dd_pll(rx, mod)
    else:
        rx = y[base::sps][:nsym]
    lag = _align(rx, tx)
    rx_a = rx[lag:] if lag >= 0 else rx
    tx_a = tx if lag >= 0 else tx[-lag:]
    m = min(len(rx_a), len(tx_a))
    skip = 500 if use_sync else 0               # let PLL settle
    r, t = rx_a[skip:m], tx_a[skip:m]
    return np.mean(modem.symbols_to_bits(r, mod) != modem.symbols_to_bits(t, mod))
