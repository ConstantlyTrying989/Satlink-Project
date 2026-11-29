# Model notes

## Conventions
- Symbols have unit average power. The RRC filter has unit energy, so after the matched filter Es = 1.
- Complex noise variance per sample = N0 = 10^(-Es/N0 / 10). This holds at any oversampling because the matched filter has unit energy.
- Frequency quantities in \`run_chain\` are normalised to the symbol rate (Rs = 1). Samples per symbol default to 4, RRC rolloff 0.35, span 8 symbols.
- The filter pair delays the signal by 2*span*sps samples. The BER step finds the remaining integer symbol offset by correlating against the known transmitted symbols (stands in for a preamble).

## Modulation and BER references
- Gray mapping on all constellations.
- BPSK AWGN: Pb = Q(sqrt(2 Es/N0)).
- 8PSK AWGN: Pb ~ (2/k) Q(sqrt(2 Es/N0) sin(pi/M)), k = 3, M = 8 (tight-bound approximation).
- 16QAM AWGN: Pb ~ (4/k)(1 - 1/sqrt(M)) Q(sqrt(3 Es/N0 / (M-1))).
- BPSK Rayleigh with perfect CSI: Pb = 0.5 (1 - sqrt(g/(1+g))), g = Es/N0.

## Impairments
- Carrier offset: x[n] * exp(j(phi0 + 2 pi (f t + 0.5 r t^2))), r = Doppler rate.
- Phase noise: Wiener process, increment variance 2 pi * linewidth / fs.
- Fading: flat, per-symbol (or block), E|h|^2 = 1, Rician via K-factor.
- Fractional delay: cubic interpolation.

## Link budget
- Slant range d = sqrt((Re+h)^2 - (Re cos e)^2) - Re sin e.
- FSPL = 20 log10(4 pi d f / c).
- C/N0 = EIRP + G/T - FSPL - losses + 228.6 (dBHz). Es/N0 = C/N0 - 10 log10(Rs).
- Max Doppler ~ (v/c) f (Re/(Re+h)), v = sqrt(mu/(Re+h)). Worst case at the horizon, circular orbit, no Earth rotation.

## Sync
- Timing: Oerder-Meyr. Phase of sum |y[n]|^2 exp(-j 2 pi n / sps) gives the sampling instant. Samples taken with cubic interpolation.
- Carrier: decision-directed 2nd-order PLL, gains from normalised loop bandwidth Bn and damping zeta (default 0.01, 0.707). Phase error = Im(y * conj(d)) / |d|^2.
- Known weakness: DD detectors can lock to a rotated constellation (phase ambiguity) and cycle-slip at low SNR.

## Validation
Tests compare Monte Carlo BER to the formulas above within 10-20 percent, check modem round trips, check energy normalisation, and check the full chain recovers a 1.37-sample delay plus carrier offset to near-theory BER.
