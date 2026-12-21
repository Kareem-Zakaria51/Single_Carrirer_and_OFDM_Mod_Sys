# BPSK OFDM — Part 3 notes

## Coding arrangement

The coded BPSK implementation uses rate-1/5 repetition coding. For each group
of five OFDM symbols, 255 information bits are collected (51 per symbol).
Each information bit is repeated five times, and the five copies are placed
in five different OFDM symbols. Each OFDM symbol therefore carries 255 coded
bits plus one zero pad bit, for 256 BPSK mapper inputs.

The receiver removes the pad bit and performs hard-decision majority decoding
across the five received copies. This arrangement can exploit time diversity
when the fading coefficients are independently regenerated from one OFDM
symbol to the next.

## Channel models

- **Flat Rayleigh:** one complex Rayleigh coefficient is shared by all
  subcarriers within an OFDM symbol; a new independent coefficient is
  generated for each OFDM symbol.
- **Frequency-selective Rayleigh:** each subcarrier has its own independent
  complex Rayleigh coefficient, applied in the frequency domain as required
  by the Part 3 assignment.

Both models use perfect channel knowledge at the receiver and zero-forcing
equalization.

## Energy bookkeeping

There are 51 information bits per coded OFDM symbol and 256 transmitted
BPSK mapper inputs (including the pad bit). The effective rate used for the
noise adjustment is therefore `R = 51/256`, and the channel SNR input is
`EbN0_dB + 10*log10(R)`. The cyclic prefix is excluded from the energy-per-bit
accounting.

## Theory

For uncoded coherent BPSK over Rayleigh fading:

`Pb = 0.5 * (1 - sqrt(gamma/(1+gamma)))`

For the coded case, under independent fading across the five copies, let `p`
be the uncoded Rayleigh BER at the per-copy SNR `gamma*R`. The hard majority
decoder BER is:

`Pcoded = 10*p^3*(1-p)^2 + 5*p^4*(1-p) + p^5`

The same coded expression applies to both channel models only under the
independent-fading assumptions represented by the simulation.

## Regenerate results

Run the updated `OFDM/BPSK/BPSK_OFDM.m` after adding the project's common
and single-carrier mapper/demapper folders to the MATLAB path (the script
adds these paths automatically when run from the project root). The existing
PNG in this archive predates the updated BPSK coding path and must be
regenerated before submission.
