# satlink-phy

A small, from-scratch physical-layer simulator for satellite links. Python (NumPy/SciPy) for the chain, Julia for an independent cross-check.

I've been fascinated by space comms for a long time: how a signal survives 36,000 km of nothing, or a 7.6 km/s Doppler smear from a LEO pass. This is me building the chain end to end to understand it properly.

## What's in it

| Block | File | What it does |
|---|---|---|
| Modem | `satlink/modem.py` | BPSK / 8PSK / 16QAM, Gray mapped, root-raised-cosine pulse shaping, hard-decision demod |
| Channel | `satlink/channel.py` | AWGN, carrier offset + Doppler rate, Wiener phase noise, Rayleigh/Rician fading, fractional delay |
| Link budget | `satlink/channel.py` | Slant range, free-space loss, C/N0 and Es/N0, delay and max Doppler for LEO/MEO/GEO |
| Sync | `satlink/sync.py` | Oerder-Meyr feedforward timing recovery, decision-directed 2nd-order carrier PLL |
| Theory | `satlink/theory.py` | Closed-form BER (AWGN, Rayleigh) to validate against |
| Chain | `satlink/sim.py` | Full bits-to-BER pipeline with every impairment switchable |
| Cross-check | `julia/ber_mc.jl` | Separate multithreaded Monte Carlo in Julia |
| Tests | `tests/` | 9 tests, run in CI |

## Results

**BER matches theory** (Monte Carlo dots vs closed form, AWGN and Rayleigh):

![ber](results/ber_curves.png)

**Sync loops fixing a bad channel** (16QAM, 1.37-sample timing offset, carrier offset, phase noise):

![sync](results/sync.png)

**LEO vs MEO vs GEO** (illustrative Ka-band numbers, 20 GHz, 30 MHz symbol rate, 30 deg elevation):

| orbit | slant (km) | FSPL (dB) | delay (ms) | max Doppler (kHz) | Es/N0 (dB) |
|---|---|---|---|---|---|
| LEO 550 km | 993 | 178.4 | 3.3 | 466 | 38.4 |
| MEO 8000 km | 10084 | 198.5 | 33.6 | 156 | 18.3 |
| GEO | 38609 | 210.2 | 128.8 | 31 | 6.6 |

GEO costs about 30 dB more path loss and ~129 ms one-way delay. LEO has a short, cheap path but roughly 15x the Doppler, so the carrier loop matters far more.

## Run it

```bash
pip install -r requirements.txt
pytest -q
python scripts/demo.py                       # regenerates results/
julia --threads=auto julia/ber_mc.jl         # optional cross-check, then re-run demo.py
```

```python
import numpy as np
from satlink import sim
rng = np.random.default_rng(0)
sim.run_chain("16qam", 20, delay=1.37, fd_norm=2e-4, pn_linewidth_norm=1e-4, rng=rng)
```

## Honest limits

- Uncoded. No FEC, so BER is far from what a real link would run at.
- Decision-directed PLL only pulls in small offsets (about 1e-3 of the symbol rate). Large Doppler needs a coarse frequency estimator first.
- Flat fading only, perfect channel knowledge in the fading test.
- Link budget numbers are illustrative, not a real system.

## Next

Add FEC, a coarse frequency estimator, frame sync with a preamble, wideband/multipath channels, and a Numba or Julia port of the PLL loop for speed.

Docs: [docs/MODEL.md](docs/MODEL.md)
