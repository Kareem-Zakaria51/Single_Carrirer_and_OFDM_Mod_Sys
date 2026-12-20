# Part 2 - 16-QAM (Gray, Figure 2) over Rayleigh flat fading

**Setup:** y = h·x + n, h = (randn + j·randn)/√2 (E|h|² = 1, independent h per symbol), Eb = 1 (Es = 4, levels ±0.632/±1.897), zero-forcing equalisation `y ./ h`, then the Part 1 `demapper_16qam`. Bits per block = 10⁶ (multiple of 4). Eb/N0 = 0 → 40 dB in 2.5 dB steps; each point simulated until ≥ 1000 bit errors (up to 5·10⁷ bits). Fixed seed.

**Results**
- The simulation matches the exact Rayleigh theory (Gray 16-QAM, `3/4·P(a) + 1/2·P(3a) − 1/4·P(5a)`, each term averaged over the fading) within Monte-Carlo scatter (max 4.1 % relative error).
- As with QPSK, fading turns the AWGN waterfall into a straight line of slope −1 decade per 10 dB (BER ≈ 0.5/(Eb/N0) at high SNR): diversity order 1, errors come from deep fades.
- Required Eb/N0 for 16-QAM: 16.8 dB for 1e-2, 27.0 dB for 1e-3, 37.0 dB for 1e-4, versus 7.9 / 10.5 / 12.2 dB in AWGN, i.e. a fading penalty of ≈ 8.9 / 16.4 / 24.8 dB. That is why the range must extend to 40 dB.
- Compared with QPSK over Rayleigh (13.9 / 24.0 / 34.0 dB), 16-QAM needs about 3 dB more Eb/N0 at the same BER: the tighter constellation spacing costs power, in exchange for 2× the bit rate per symbol.
- Zero-forcing is equivalent to coherent detection for hard decisions here, since y/h only rescales the matched-filter output by a positive factor; for the multi-level axes the demapper thresholds are fixed, which is why the channel gain must be removed first.