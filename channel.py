"""Channel impairments + link budget. Convention: unit-energy RRC, Es=1 after matched filter."""
import numpy as np

C, K_DBW = 299_792_458.0, -228.6          # m/s, Boltzmann (dBW/K/Hz)
RE, MU = 6_371e3, 3.986004418e14           # Earth radius, GM

def awgn(x, esn0_db, rng):
    s2 = 10 ** (-esn0_db / 10)
    return x + np.sqrt(s2 / 2) * (rng.standard_normal(len(x)) + 1j * rng.standard_normal(len(x)))

def frequency_offset(x, f_hz, fs, phase0=0.0, rate_hz_s=0.0):
    """Carrier offset (+ optional linear Doppler rate)."""
    t = np.arange(len(x)) / fs
    return x * np.exp(1j * (phase0 + 2 * np.pi * (f_hz * t + 0.5 * rate_hz_s * t ** 2)))

def phase_noise(x, linewidth_hz, fs, rng):
    """Wiener phase noise: var per sample = 2*pi*linewidth/fs."""
    if linewidth_hz <= 0:
        return x
    inc = rng.standard_normal(len(x)) * np.sqrt(2 * np.pi * linewidth_hz / fs)
    return x * np.exp(1j * np.cumsum(inc))

def fading(n, rng, k_db=None, block=1):
    """Flat Rayleigh (k_db=None) or Rician block fading, E|h|^2 = 1."""
    m = -(-n // block)
    g = (rng.standard_normal(m) + 1j * rng.standard_normal(m)) / np.sqrt(2)
    if k_db is not None:
        k = 10 ** (k_db / 10)
        g = np.sqrt(k / (k + 1)) + g / np.sqrt(k + 1)
    return np.repeat(g, block)[:n]

def frac_delay(x, d):
    """Fractional-sample delay (cubic interpolation)."""
    from scipy.interpolate import interp1d
    n = np.arange(len(x))
    f = interp1d(n, x, kind="cubic", bounds_error=False, fill_value=0)
    return f(n - d)

# ---- orbit / link budget ----
def slant_range_m(alt_m, elev_deg):
    e = np.radians(elev_deg)
    r = RE + alt_m
    return np.sqrt(r ** 2 - (RE * np.cos(e)) ** 2) - RE * np.sin(e)

def fspl_db(d_m, f_hz):
    return 20 * np.log10(4 * np.pi * d_m * f_hz / C)

def max_doppler_hz(alt_m, f_hz):
    """Rough worst-case Doppler for a circular orbit seen at the horizon."""
    v = np.sqrt(MU / (RE + alt_m))
    return v / C * f_hz * RE / (RE + alt_m)

def link_budget(eirp_dbw, gt_dbk, f_hz, alt_m, elev_deg, symbol_rate, losses_db=2.0):
    d = slant_range_m(alt_m, elev_deg)
    cn0 = eirp_dbw + gt_dbk - fspl_db(d, f_hz) - losses_db - K_DBW
    return dict(slant_km=d / 1e3, fspl_db=fspl_db(d, f_hz), cn0_dbhz=cn0,
                esn0_db=cn0 - 10 * np.log10(symbol_rate),
                delay_ms=d / C * 1e3, doppler_max_hz=max_doppler_hz(alt_m, f_hz))
