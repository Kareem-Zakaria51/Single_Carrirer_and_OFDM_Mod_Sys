# BPSK in OFDM: Results and Comments

**Author:** Fahd
**Script:** `OFDM/BPSK/BPSK_OFDM.m`
**Plot:** `OFDM/results/BER_BPSK_OFDM.png`

## Setup

- 256 subcarriers, 256-point IFFT, cyclic prefix of 64 samples (the CP is not counted in Eb).
- BPSK mapper from Part 1 (Eb = 1), 16 x 16 block interleaver (one OFDM symbol = 256 bits).
- Coding: no coding, or rate 1/5 repetition code. With coding, 51 data bits are repeated 5 times (255 bits) and 1 zero is added to fill the 256 bits of an OFDM symbol. The decoder uses a majority vote on each group of 5 bits.
- Channels (both with perfect channel knowledge at the receiver and zero-forcing equalisation, Y/H):
  - Rayleigh flat fading: one h per OFDM symbol, shared by all 256 subcarriers.
  - Frequency-selective fading: an independent Rayleigh coefficient on every subcarrier (modelled in the frequency domain).
- Eb is the energy per **information** bit. With coding, each transmitted bit has energy Eb x 51/256 (about Eb/5), so the noise is scaled by about -7 dB. This makes the coded and uncoded curves comparable on one axis.
- Eb/N0 from 0 to 30 dB. Each point uses at least 40,000 OFDM symbols (up to 80,000 when errors are rare).

## Theory used

| Case | BER |
|---|---|
| Flat or frequency-selective, no coding | 0.5 (1 - sqrt(g / (1 + g))) |
| Frequency-selective, coded | majority of 5 independent bits, with p = 0.5 (1 - sqrt(gc / (1 + gc))) and gc = g x 51/256 |
| Flat, coded | the same majority of 5 but all 5 bits share the same fade, averaged over |h|^2 ~ Exp(1) |

Majority of 5 means at least 3 wrong bits: 10 p^3 (1-p)^2 + 5 p^4 (1-p) + p^5.

## Results

Eb/N0 needed for a given BER (from theory, which the simulation matches):

| Target BER | Flat, no coding | Flat, coded | Freq.-selective, no coding | Freq.-selective, coded |
|---|---|---|---|---|
| 1e-2 | 13.9 dB | 15.5 dB | 13.9 dB | 9.2 dB |
| 1e-3 | 24.0 dB | 25.6 dB | 24.0 dB | 13.6 dB |
| 1e-4 | 34.0 dB | 35.6 dB | 34.0 dB | 17.3 dB |

Simulated BER at selected points:

| Case | 10 dB | 20 dB | 30 dB |
|---|---|---|---|
| Flat, no coding | 2.33e-2 | 2.41e-3 | 2.42e-4 |
| Flat, repetition 1/5 | 3.23e-2 | 3.48e-3 | 3.44e-4 |
| Freq.-selective, no coding | 2.32e-2 | 2.47e-3 | 2.54e-4 |
| Freq.-selective, repetition 1/5 | 6.68e-3 | 1.69e-5 | 2.45e-7 |

## Comments

**Simulation vs theory**
- All four simulated curves follow their theoretical curves. The largest difference is 9.9 percent, in the region where the simulation has fewer errors. The last points of the purple curve (above 22.5 dB) have fewer than 10 errors, so they are noisy.

**Effect of coding**
- In the frequency-selective channel, coding gives a very large gain: about 4.7 dB at BER 1e-2, 10.4 dB at 1e-3 and 16.7 dB at 1e-4. The gain keeps growing at lower BER because the coded curve is much steeper.
- Reason: every subcarrier fades independently, so the 5 copies of a bit see different channels. A deep fade usually spoils only one or two copies, and the majority vote corrects them. At least 3 of 5 copies must be wrong to make an error, so the BER falls about 3 decades per 10 dB (diversity order 3), compared with 1 decade per 10 dB without coding.
- In the flat channel, coding does not help and is about 1.6 dB worse than no coding. All 256 subcarriers of one OFDM symbol have the same h, so the 5 copies fade together. There is no diversity to exploit, and the only effect left is that each coded bit has only about one fifth of the energy.

**Flat vs frequency-selective channel**
- Without coding the two curves are the same (2.33e-2 and 2.32e-2 at 10 dB). The average BER over Rayleigh fading does not depend on whether the fades are shared or independent across subcarriers.
- The difference between the channels appears only when the system can combine information from several subcarriers. With coding and interleaving, the frequency-selective channel acts like a diversity channel, while the flat channel does not.
- In flat fading a deep fade destroys a whole OFDM symbol at once, so errors come in bursts. In frequency-selective fading the errors are spread out and can be corrected.

**Conclusion**
- Plain BPSK over Rayleigh fading loses a lot of power. Repetition coding with interleaving recovers most of it, but only when the fading differs across subcarriers. This is the reason OFDM is combined with coding and interleaving over frequency-selective channels.

## Files delivered

- `OFDM/BPSK/BPSK_OFDM.m`
- `OFDM/results/BER_BPSK_OFDM.png`
- `OFDM/results/BPSK_OFDM_Comm.md`
