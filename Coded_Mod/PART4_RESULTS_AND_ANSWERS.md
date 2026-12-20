# Part 4 — Coded Modulation Results and Answers

## Simulation setup

All BER values are measured on the **decoded information bits**. The horizontal axis is (E_b/N_0) per information bit. For a code with rate (R=k/n), the transmitted coded-bit energy is (E_c=R E_b), so the AWGN setting is adjusted by (10\log_{10}(R)).

The simulations use hard-decision demapping and hard-decision block decoding over an AWGN channel.

## 1. BPSK with Hamming (7,4)

- Code rate: (R=4/7=0.5714)
- Minimum distance: (d_{\min}=3)
- Guaranteed correction capability: (t=\lfloor(d_{\min}-1)/2\rfloor=1) bit error per codeword
- It can detect up to 2 errors when used for detection; the decoder itself is a single-error-correcting decoder.
- Asymptotic hard-decision coding-gain estimate: (10\log_{10}(R(t+1))=0.58\,\mathrm{dB}).

| Eb/N0 (dB) | Uncoded BPSK BER | Hamming (7,4) BER |
|---:|---:|---:|
| 0 | 7.898e-2 | 1.205e-1 |
| 1 | 5.638e-2 | 8.499e-2 |
| 2 | 3.753e-2 | 5.593e-2 |
| 3 | 2.320e-2 | 3.254e-2 |
| 4 | 1.248e-2 | 1.646e-2 |
| 5 | 5.941e-3 | 6.582e-3 |
| 6 | 2.324e-3 | 2.314e-3 |
| 7 | 7.887e-4 | 5.562e-4 |
| 8 | 1.894e-4 | 1.117e-4 |
| 9 | 3.661e-5 | 1.672e-5 |
| 10 | 4.700e-6 | 1.700e-6 |

**Discussion and recommendation:** The coded curve becomes better than uncoded BPSK at approximately 5.9 dB. The theoretical horizontal gain is about 0.41 dB at BER (10^{-5}) and 0.47 dB at BER (10^{-6}). Therefore, at the same information-bit energy, this code gives a modest BER improvement only above its crossover point; below that point, the redundancy reduces the energy per transmitted coded bit enough that the coded system performs worse. The transmission overhead is (n/k=1.75\) coded bits per information bit.

## 2. BPSK with Hamming (15,11)

- Code rate: (R=11/15=0.7333)
- Minimum distance: (d_{\min}=3)
- Guaranteed correction capability: (t=1) bit error per codeword
- It can detect up to 2 errors when used for detection.
- Asymptotic hard-decision coding-gain estimate: (10\log_{10}(R(t+1))=1.66\,\mathrm{dB}).

| Eb/N0 (dB) | Uncoded BPSK BER | Hamming (15,11) BER |
|---:|---:|---:|
| 0 | 7.853e-2 | 1.220e-1 |
| 1 | 5.608e-2 | 8.596e-2 |
| 2 | 3.767e-2 | 5.355e-2 |
| 3 | 2.284e-2 | 2.909e-2 |
| 4 | 1.248e-2 | 1.280e-2 |
| 5 | 6.036e-3 | 4.634e-3 |
| 6 | 2.435e-3 | 1.236e-3 |
| 7 | 7.764e-4 | 2.482e-4 |
| 8 | 1.973e-4 | 2.896e-5 |
| 9 | 3.076e-5 | 1.818e-6 |
| 10 | 4.211e-6 | 0 observed errors |

**Discussion and recommendation:** The coded curve becomes better than uncoded BPSK at approximately 4.2 dB. The theoretical horizontal gain is about 1.15 dB at BER (10^{-5}) and 1.27 dB at BER (10^{-6}). Although both Hamming codes have the same minimum distance and correct only one error per codeword, (15,11) has a higher code rate and less redundancy. It therefore gives the better result in this comparison. Its transmission overhead is (15/11\approx1.36\), compared with 1.75 for (7,4).

**Zero-error note:** The (0.000e+00) result at 10 dB means that the finite simulation observed no information-bit errors. It is not a claim that the true BER is zero. Keep the numerical zero in the table, but omit that point from a logarithmic plot or show it with an explicitly stated simulation upper bound.

## 3. 16-QAM with BCH (255,131), compared with QPSK

For BCH (255,131):

- Code rate: (R=131/255\approx0.5137)
- Error-correction capability: (t=18) errors per 255-bit codeword
- Information throughput with 16-QAM: (4R\approx2.05) information bits/symbol.
- Information throughput with QPSK: (2R\approx1.03) information bits/symbol.

The script also includes QPSK + BCH (255,247) as a near-equal-throughput comparison. Its rate is (247/255\approx0.9686), it corrects one error, and it carries approximately 1.94 information bits/symbol.

| Scheme | BER target | Required Eb/N0 (dB) | Information bits/symbol |
|---|---:|---:|---:|
| 16-QAM + BCH (255,131) | 1e-3 | 7.77 | 2.05 |
| 16-QAM + BCH (255,131) | 1e-5 | 8.64 | 2.05 |
| QPSK + BCH (255,131) | 1e-3 | 4.57 | 1.03 |
| QPSK + BCH (255,131) | 1e-5 | 5.57 | 1.03 |
| QPSK + BCH (255,247) | 1e-3 | 6.35 | 1.94 |
| QPSK + BCH (255,247) | 1e-5 | 8.19 | 1.94 |
| Uncoded 16-QAM (theory) | 1e-3 | 10.52 | 4.00 |
| Uncoded 16-QAM (theory) | 1e-5 | 13.43 | 4.00 |
| Uncoded QPSK (theory) | 1e-3 | 6.79 | 2.00 |
| Uncoded QPSK (theory) | 1e-5 | 9.59 | 2.00 |

**Discussion:**

1. Compared with uncoded 16-QAM, 16-QAM + BCH (255,131) reduces the required Eb/N0 at BER (10^{-5}) from 13.43 dB to 8.64 dB, a gain of approximately 4.79 dB. At BER (10^{-3}), the gain is approximately 2.75 dB.
2. With the same BCH (255,131) code, 16-QAM carries approximately twice as many information bits per symbol as QPSK (2.05 vs 1.03), but it requires about 3.07 dB more Eb/N0 at BER (10^{-5}) (and 3.20 dB more at BER (10^{-3})).
3. For a closer throughput comparison, 16-QAM + BCH (255,131) carries 2.05 information bits/symbol, while QPSK + BCH (255,247) carries 1.94. At BER (10^{-5}), QPSK + BCH (255,247) requires about 0.45 dB less Eb/N0. At BER (10^{-3}), it requires about 1.42 dB less. Thus, the QPSK option is more energy-efficient in these results, while the 16-QAM option has slightly higher information throughput.
4. BCH (255,131) has substantial redundancy: (n/k\approx1.95) coded bits per information bit. This is the cost of its strong correction capability, (t=18).

The BCH theoretical curves are bounded-distance-decoding approximations based on an average raw coded-bit error probability. In 16-QAM, bit positions do not all have identical error probabilities, so small differences between the approximation and simulation are expected, especially around the waterfall region. The target Eb/N0 values above are interpolated from the reported simulation points for coded systems and theoretical curves for uncoded references.

## 4. Validation performed by the MATLAB scripts

The scripts include the following checks before or during simulation:

- Hamming scripts enumerate all codewords to calculate (d_{\min}), then flip each possible single-bit position and assert that decoding recovers the original information bits.
- BCH script checks a noise-free encode/decode round trip and tests random error patterns from 1 through the designed correction capability (t) for BCH (255,131) and BCH (255,247).
- BER is calculated after decoding by comparing the recovered information bits with the original information bits.
- Coded simulations adjust the noise level for the code rate, so the Eb/N0 axis is per information bit.

A decoder is only guaranteed to correct up to (t) errors. With more than (t) errors, a bounded-distance decoder may fail or miscorrect; it is not valid to require every (t+1)-error pattern to be detected.

## Overall conclusion

For BPSK, Hamming (15,11) is the better of the two tested Hamming codes because it has the same single-error-correction capability as (7,4), but a higher code rate and lower transmission overhead. For the QAM/BCH experiment, BCH (255,131) provides a large BER improvement over uncoded 16-QAM. At nearly equal information throughput, QPSK + BCH (255,247) is more energy-efficient in the reported results, while 16-QAM + BCH (255,131) offers slightly higher information bits per symbol.
