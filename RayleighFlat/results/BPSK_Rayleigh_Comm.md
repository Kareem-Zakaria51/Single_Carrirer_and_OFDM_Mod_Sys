# Part 2 - BPSK over Rayleigh Flat Fading

**Setup:** \(y = h\cdot x+n\), where \(h=(\text{randn}+j\cdot\text{randn})/\sqrt{2}\), giving \(E[|h|^2]=1\) (Rayleigh amplitude, uniform phase, independent \(h\) per symbol). The receiver has perfect channel knowledge and uses zero-forcing equalisation `y ./ h`, followed by hard decision with threshold 0. \(E_b=1\), \(N_0=1/(E_b/N_0)\), with noise variance \(N_0/2\) per dimension. \(E_b/N_0=0\) → 35 dB in 1 dB steps; each point is simulated until ≥ 1000 bit errors (up to \(1.4\cdot10^7\) bits). Fixed seed.

**Results:**
- The simulation follows the exact theoretical Rayleigh BPSK BER, \(P_b=\frac{1}{2}(1-\sqrt{\frac{\gamma}{1+\gamma}})\), within Monte-Carlo scatter (maximum difference of approximately 3.4%).
- At high SNR, the BER approaches \(1/(4\gamma)\), producing a straight line with a slope of −1 decade per 10 dB. This indicates diversity order 1, where errors are dominated by deep fades rather than average noise.
- Required \(E_b/N_0\) for BPSK: 13.85 dB for \(10^{-2}\), 23.97 dB for \(10^{-3}\), and 33.98 dB for \(10^{-4}\), compared with 4.33 / 6.79 / 8.40 dB in AWGN, respectively. The fading penalty is approximately 9.5 / 17.2 / 25.6 dB, which explains the simulation range extending to 35 dB.
- Unlike AWGN, where BER decreases very rapidly with increasing SNR, Rayleigh fading produces a much slower BER improvement. During deep fades, the channel gain becomes very small, causing the instantaneous SNR to drop and making detection errors much more likely.
- Zero-forcing equalisation removes the channel's amplitude and phase before detection, allowing a simple zero-threshold decision. However, dividing by a small channel coefficient amplifies the noise by \(1/|h|\), which explains the errors caused by deep fades.

**Conclusion:** Plain BPSK over a flat Rayleigh channel suffers a significant power penalty compared with AWGN. Practical systems use diversity, channel coding, and interleaving to reduce the impact of deep fades. This motivates the repetition coding and interleaving techniques used in the OFDM part (Part 3).