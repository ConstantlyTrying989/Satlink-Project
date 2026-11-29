# Satlink-Project 
 
**What actually happens to a radio signal on its way to a satellite and back?**
 
I wanted to stop reading about it and build it. So this is a satellite link simulator written from scratch: bits go in, get turned into waves, get beaten up by the channel, and then a receiver has to work out what was sent. It's small (a few hundred lines of Python) and every piece is checked against the maths.
 
## The fun bit
 
The same link behaves completely differently depending on where the satellite sits (illustrative Ka-band numbers, 20 GHz, 30 MHz symbol rate, 30° elevation):
 
| orbit | slant (km) | FSPL (dB) | delay (ms) | max Doppler (kHz) | Es/N0 (dB) |
|---|---|---|---|---|---|
| LEO 550 km | 993 | 178.4 | 3.3 | 466 | 38.4 |
| MEO 8000 km | 10084 | 198.5 | 33.6 | 156 | 18.3 |
| GEO | 38609 | 210.2 | 128.8 | 31 | 6.6 |
 
- **GEO** loses about 32 dB more signal than LEO and has a ~129 ms one-way delay. The signal is weak but calm.
- **LEO** has a short, cheap path but about 15x the Doppler shift. The signal is strong but the receiver has to chase the carrier frequency the whole time.
That's why a GEO receiver and a LEO receiver end up needing very different tricks.
 
## Does it work?
 
Yes, and here's the proof. Simulated bit error rates (dots) land on top of the textbook formulas (lines), in clean noise and in Rayleigh fading:
 
![BER curves](results/ber_curves.png)
 
And this is the receiver cleaning up a nasty signal: 16QAM with a fractional-sample timing error, a drifting carrier and phase noise. Left is the mess, middle is after the sync loops, right is the phase the loop tracked.
 
![sync](results/sync.png)
 
## What's inside
 
- **Modem** (`satlink/modem.py`): BPSK, 8PSK, 16QAM with Gray mapping and root-raised-cosine pulse shaping.
- **Channel** (`satlink/channel.py`): AWGN, carrier offset and Doppler, phase noise, Rayleigh/Rician fading, fractional delay, plus the orbit and link-budget maths.
- **Sync** (`satlink/sync.py`): Oerder-Meyr timing recovery and a decision-directed carrier PLL.
- **Theory** (`satlink/theory.py`): closed-form BER to test against.
- **Full chain** (`satlink/sim.py`): bits to BER with every impairment switchable.
- **Julia** (`julia/ber_mc.jl`): an independent Monte Carlo, to check Python isn't fooling itself.
- **Tests**: 9 of them, run on every push.
The modelling choices and formulas are written up in [docs/MODEL.md](docs/MODEL.md).
 
## Try it
 
```bash
pip install -r requirements.txt
pytest -q
python scripts/demo.py     # rebuilds every figure above
```
 
Or break a link yourself:
 
```python
import numpy as np
from satlink import sim
 
rng = np.random.default_rng(0)
ber = sim.run_chain("16qam", 20, delay=1.37, fd_norm=2e-4,
                    pn_linewidth_norm=1e-4, rng=rng)
print(ber)
```
 
Turn the Doppler up and watch the loop lose lock. That's the best way to see why the limits below exist.
 
## What it doesn't do (yet)
 
I'd rather you hear it from me:
 
- **No error correction.** It's all uncoded, so BERs are much worse than a real link would see.
- **Small Doppler only.** The carrier loop pulls in offsets up to roughly 0.1% of the symbol rate. A real LEO receiver needs a coarse frequency estimator first.
- **Flat fading only**, with perfect channel knowledge.
- **The link budget is a toy.** Don't design a satellite with it.
## Next on my list
 
1. Forward error correction.
2. A coarse frequency estimator so the LEO Doppler case actually locks.
3. Frame sync with a preamble.
4. Multipath channels.
5. Port the slow PLL loop to Julia or Numba.
MIT licensed. Poke around, break it, tell me what's wrong.
