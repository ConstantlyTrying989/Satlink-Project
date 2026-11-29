"""Generates all figures in results/. Run: python scripts/demo.py"""
import os, sys, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from satlink import sim, theory, channel, modem, sync

OUT = os.path.join(os.path.dirname(__file__), "..", "results")
os.makedirs(OUT, exist_ok=True)
rng = np.random.default_rng(42)

# 1) BER vs Es/N0, sim vs theory
fig, ax = plt.subplots(figsize=(6, 4.5))
grid = {"bpsk": range(0, 11), "8psk": range(4, 19, 2), "16qam": range(4, 21, 2)}
for m, snrs in grid.items():
    snrs = list(snrs)
    ax.semilogy(snrs, [max(sim.ber_symbol_level(m, s, 300_000, rng), 1e-7) for s in snrs], "o", label=f"{m} sim")
    xs = np.linspace(min(snrs), max(snrs), 100)
    ax.semilogy(xs, theory.ber_awgn(m, xs), "-", label=f"{m} theory")
xs = np.linspace(0, 20, 100)
ax.semilogy(xs, theory.ber_bpsk_rayleigh(xs), "k--", label="bpsk Rayleigh theory")
ax.semilogy(range(0, 21, 2), [sim.ber_symbol_level("bpsk", s, 300_000, rng, fade=True) for s in range(0, 21, 2)],
            "kx", label="bpsk Rayleigh sim")
ax.set(xlabel="Es/N0 (dB)", ylabel="BER", ylim=(1e-6, 1), title="BER: Monte Carlo vs theory"); ax.grid(True, which="both", alpha=.3); ax.legend(fontsize=7)
fig.tight_layout(); fig.savefig(f"{OUT}/ber_curves.png", dpi=130)

# 2) Sync: constellation before / after (16QAM, timing offset + freq offset + phase noise)
mod, esn0 = "16qam", 22
tx_bits = rng.integers(0, 2, 30_000 * 4).astype(np.uint8)
tx = modem.bits_to_symbols(tx_bits, mod); h = modem.rrc(.35, 4, 8)
x = modem.pulse_shape(tx, h, 4); x = channel.frac_delay(x, 1.37)
x = channel.frequency_offset(x, 2e-4, 4.0, 0.1); x = channel.phase_noise(x, 1e-4, 4.0, rng); x = channel.awgn(x, esn0, rng)
y = np.convolve(x, h)[32:-32]; t0 = sync.timing_offset(y, 4); rx = sync.sample(y, t0, 4); out, tr = sync.dd_pll(rx, mod)
fig, ax = plt.subplots(1, 3, figsize=(12, 4))
ax[0].plot(rx[2000:6000].real, rx[2000:6000].imag, ".", ms=1); ax[0].set_title("after timing, before PLL")
ax[1].plot(out[2000:6000].real, out[2000:6000].imag, ".", ms=1); ax[1].set_title("after DD-PLL")
ax[2].plot(tr); ax[2].set_title("PLL phase estimate (rad)"); ax[2].set_xlabel("symbol")
for a in ax[:2]: a.set_aspect("equal"); a.grid(alpha=.3)
fig.suptitle(f"16QAM @ {esn0} dB, 1.37-sample delay, CFO 2e-4 Rs, phase noise 1e-4 Rs"); fig.tight_layout(); fig.savefig(f"{OUT}/sync.png", dpi=130)

# 3) LEO vs GEO link budget (illustrative numbers)
rows = []
for name, alt in [("LEO 550 km", 550e3), ("MEO 8000 km", 8000e3), ("GEO", 35_786e3)]:
    lb = channel.link_budget(eirp_dbw=50, gt_dbk=15, f_hz=20e9, alt_m=alt, elev_deg=30, symbol_rate=30e6)
    rows.append((name, lb))
with open(f"{OUT}/link_budget.md", "w") as f:
    f.write("| orbit | slant (km) | FSPL (dB) | delay (ms) | max Doppler (kHz) | Es/N0 (dB) |\n|---|---|---|---|---|---|\n")
    for n, lb in rows:
        f.write(f"| {n} | {lb['slant_km']:.0f} | {lb['fspl_db']:.1f} | {lb['delay_ms']:.1f} | {lb['doppler_max_hz']/1e3:.0f} | {lb['esn0_db']:.1f} |\n")
print(open(f"{OUT}/link_budget.md").read())

# 4) Doppler/phase-noise stress: BER with and without sync loop
print("full chain BPSK @ 8 dB, CFO 2e-4:", sim.run_chain("bpsk", 8, nsym=40_000, delay=1.37, fd_norm=2e-4, phase0=.4, rng=rng),
      "theory", float(theory.ber_awgn("bpsk", 8)))

# 5) overlay Julia results if present
p = f"{OUT}/julia_bpsk_ber.csv"
if os.path.exists(p):
    d = np.loadtxt(p, delimiter=",", skiprows=1)
    fig, ax = plt.subplots(figsize=(5, 4)); ax.semilogy(d[:, 0], d[:, 1], "o", label="Julia MC")
    ax.semilogy(d[:, 0], theory.ber_awgn("bpsk", d[:, 0]), "-", label="theory"); ax.legend(); ax.grid(True, which="both", alpha=.3)
    ax.set(xlabel="Es/N0 (dB)", ylabel="BER", title="Julia cross-check"); fig.tight_layout(); fig.savefig(f"{OUT}/julia_check.png", dpi=130)
