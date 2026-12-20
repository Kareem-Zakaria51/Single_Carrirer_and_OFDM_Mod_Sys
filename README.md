
# Simulation of Single Carrier and OFDM Modulation Systems

<p align="center">

**Cairo University**  
Faculty of Engineering  
Electronics and Communications Department  

**Digital Communications – Course Project**  
**Third Year | Academic Year 2026–2027**

</p>

---

## 1. Project Overview

This project focuses on the simulation and performance evaluation of digital communication systems under different channel conditions and channel coding techniques.

The project explores both **Single Carrier** and **Orthogonal Frequency Division Multiplexing (OFDM)** systems, investigating the effects of modulation schemes, channel impairments, interleaving, and error-control coding on system performance.

The main objective is to evaluate system reliability using **Bit Error Rate (BER) versus Energy per Bit to Noise Power Spectral Density Ratio (\(E_b/N_0\))** curves and compare simulation results with theoretical expectations where applicable.

The project is divided into four main parts:

| Part | Description | Main Objective |
|:---:|---|---|
| 1 | Single Carrier over AWGN | Evaluate different digital modulation schemes under AWGN conditions. |
| 2 | Rayleigh Flat Fading | Investigate the effect of flat fading on digital modulation performance. |
| 3 | OFDM System | Implement and evaluate an OFDM transmission system with coding and interleaving. |
| 4 | Coded Modulation | Investigate the performance improvement achieved using error-control coding. |


---

## 2. Project Team

## 2. Project Team

| No. | Team Member | GitHub |
|:---:|---|---|
| 1 | Kareem Zakaria | [@Kareem-Zakaria51](https://github.com/Kareem-Zakaria51) |
| 2 | Fahd Mohamed | [@fahd-mohamed-17](https://github.com/fahd-mohamed-17) |
| 3 | Kareem Ashraf | [@kareem05-ash](https://github.com/kareem05-ash) |
---

## 3. Repository Structure

The project is organized into separate directories for each part, with shared functions placed in a common directory to improve code reusability and maintainability.

```text
Single_Carrirer_and_OFDM_Mod_Sys/
│
.
├── Coded_Mod
│   ├── BPSK_Hamming
│   │   ├── BPSK_Hamming_15_11.m
│   │   └── BPSK_Hamming_7_4.m
│   └── QAM16_BCH
│       └── QAM16_BCH.m
├── Common
│   ├── awgn_noise.m
│   ├── calculate_ber.m
│   ├── generate_bits.m
│   ├── plot_ber.m
│   └── theoretical_ber.m
├── OFDM
│   ├── BPSK
│   │   └── BPSK_OFDM.m
│   ├── Common
│   │   ├── deinterleaver.m
│   │   ├── flat_channel.m
│   │   ├── freq_selec_channel.m
│   │   ├── interleaver.m
│   │   ├── ofdm_chain.m
│   │   ├── ofdm_demod.m
│   │   ├── ofdm_mod.m
│   │   ├── ofdm_rep_decoder.m
│   │   ├── ofdm_rep_encoder.m
│   │   ├── rep_decoder.m
│   │   └── rep_encoder.m
│   └── QAM16
│       └── QAM16_OFDM.m
├── README.md
├── RayleighFlat
│   └── Channel
│       ├── BPSK_Rayleigh.m
│       ├── QAM16_Rayleigh.m
│       └── QPSK_Rayleigh.m
├── Single_Carrier
│   ├── BFSK_special
│   │   ├── BB_exp.m
│   │   ├── basis_funs.m
│   │   └── psd_bfsk.m
│   ├── demodulators
│   │   ├── demapper_16qam.m
│   │   ├── demapper_8psk.m
│   │   ├── demapper_bfsk.m
│   │   ├── demapper_bpsk.m
│   │   ├── demapper_qpsk_gray.m
│   │   └── demapper_qpsk_non_gray.m
│   ├── main_part1.m
│   └── modulators
│       ├── mapper_16qam.m
│       ├── mapper_8psk.m
│       ├── mapper_bfsk.m
│       ├── mapper_bpsk.m
│       ├── mapper_qpsk_gray.m
│       └── mapper_qpsk_non_gray.m
└── docs
    ├── Comments
    └── figueres
        ├── Coded_Mod
        ├── OFDM
        ├── Rayleigh
        └── Sin_car
```
---

## 4. Project Implementation

### Part 1 – Single Carrier System over AWGN

**Objective:** Simulate and evaluate different digital modulation schemes over an Additive White Gaussian Noise (AWGN) channel.

**Implemented Modulation Schemes:**
- Binary Phase Shift Keying (BPSK).
- Quadrature Phase Shift Keying (QPSK).
- 8-Phase Shift Keying (8PSK).
- 16-Quadrature Amplitude Modulation (16QAM).
- Binary Frequency Shift Keying (BFSK).

**Required Analysis:**
- Plot BER versus \(E_b/N_0\) for all modulation schemes.
- Compare simulated BER curves with theoretical performance.
- Investigate two different QPSK constellation mappings.
- Analyze the theoretical performance of BFSK.
- Calculate and plot the Power Spectral Density (PSD) of BFSK.

### Part 2 – Rayleigh Flat Fading Channel

**Objective:** Investigate the performance of digital modulation schemes under Rayleigh flat fading conditions.

**Implemented Modulation Schemes:**
- BPSK.
- QPSK.
- 16QAM.

**Channel Model:**

The received signal is modeled as:

\[
y=hx+n
\]

where:

- \(x\): Transmitted modulated symbol.
- \(h\): Complex Rayleigh fading coefficient.
- \(n\): Complex AWGN noise.
- \(y\): Received signal.

Perfect Channel State Information (CSI) is assumed at the receiver.

**Equalization:**

Zero-Forcing (ZF) equalization is applied using the known channel coefficient:

\[
x_{\mathrm{eq}}=\frac{y}{h}
\]

**Required Analysis:**
- Evaluate BER performance under Rayleigh flat fading.
- Plot BER versus \(E_b/N_0\).
- Compare the results with the corresponding AWGN simulations from Part 1.
- Investigate the impact of fading on different modulation schemes.

### Part 3 – OFDM System

**Objective:** Implement a complete Orthogonal Frequency Division Multiplexing (OFDM) transmission and reception chain and investigate the effects of channel conditions, coding, and interleaving.

**System Configuration:**
- 256-point IFFT and FFT.
- Cyclic Prefix (CP) insertion and removal.
- BPSK and 16QAM modulation.
- No coding and Rate-1/5 repetition coding.
- Interleaving and deinterleaving.
- Flat Rayleigh and frequency-selective channel models.

**Transmitter Processing:**

1. Channel encoding (optional).
2. Interleaving.
3. Digital modulation.
4. Serial-to-parallel conversion.
5. 256-point IFFT.
6. Cyclic Prefix insertion.
7. Transmission through the channel.

**Receiver Processing:**

1. Cyclic Prefix removal.
2. 256-point FFT.
3. Channel equalization using the assumed channel knowledge.
4. Demodulation.
5. Deinterleaving.
6. Channel decoding (when coding is enabled).
7. BER calculation.

**Required Simulation Scenarios:**

Each modulation scheme (BPSK and 16QAM) is evaluated under four scenarios:

| Channel Model | Coding Configuration |
|---|---|
| Flat Rayleigh | No coding |
| Flat Rayleigh | Rate-1/5 repetition code |
| Frequency Selective | No coding |
| Frequency Selective | Rate-1/5 repetition code |

**Required Analysis:**
- Compare BER performance under flat and frequency-selective fading.
- Investigate the performance improvement achieved using repetition coding.
- Evaluate the role of interleaving in distributing coded bits across different channel conditions.
- Compare the performance of BPSK and 16QAM.
- Present BER curves for all four scenarios for each modulation scheme.

### Part 4 – Coded Modulation

**Objective:** Evaluate the performance improvement achieved by incorporating error-control coding into digital communication systems.

**Implemented Coding Schemes:**

| Modulation | Channel Code | Code Parameters |
|---|---|---|
| BPSK | Hamming | (7,4) |
| BPSK | Hamming | (15,11) |
| 16QAM | BCH | (255,131) |

**Implementation Requirements:**
- Use MATLAB `encode` and `decode` functions.
- Evaluate the BER performance of each coding configuration.
- Calculate \(E_b/N_0\) with respect to information bits rather than coded bits.
- Compare coded and uncoded system performance.

**Required Theoretical Analysis:**
- Determine the minimum distance of the implemented codes.
- Explain their error-detection and error-correction capabilities.
- Evaluate the coding gain achieved by each scheme.
- Recommend a suitable coding configuration based on the simulation results.

---

## 5. Simulation Methodology

The following principles are applied throughout the project to ensure consistent and meaningful performance evaluation.

### 5.1 Baseband Simulation

All communication systems are simulated in the complex baseband domain. No RF carrier modulation or upconversion is performed.

### 5.2 Energy Normalization

The simulations use normalized signal energy.

For uncoded systems, the energy per information bit is normalized to:

\[
E_b=1
\]

For coded systems, the energy calculation accounts for the code rate so that \(E_b/N_0\) is consistently defined with respect to information bits.

### 5.3 BER Evaluation

The Bit Error Rate is calculated as:

\[
BER=\frac{\text{Number of Erroneous Bits}}
{\text{Total Number of Transmitted Information Bits}}
\]

### 5.4 Simulation Reliability

A sufficiently large number of transmitted bits is used to obtain reliable BER estimates.

Where applicable, simulations use predefined stopping criteria based on the number of observed errors and the maximum number of transmitted blocks.

### 5.5 Receiver Assumptions

- Perfect CSI is assumed in the Rayleigh fading simulations.
- Channel equalization is performed using the known channel response.
- Hard-decision decoding is used unless otherwise specified.
- The same \(E_b/N_0\) reference convention is maintained when comparing coded and uncoded systems.

---

## 6. Running the Simulations

Run each part independently from its corresponding directory.

### Part 1 – Single Carrier

```matlab
cd Part1_SingleCarrier
run('main_Part1.m')
```

### Part 2 – Rayleigh Flat Fading

```matlab
cd Part2_RayleighFlat

run('Member1_BPSK_Rayleigh.m')
run('Member2_QPSK_Rayleigh.m')
run('Member3_16QAM_Rayleigh.m')
```

### Part 3 – OFDM

```matlab
cd Part3_OFDM

addpath('Common_OFDM')

run('Member1_BPSK/main_BPSK_OFDM.m')
run('Member2_16QAM/main_16QAM_OFDM.m')
```

### Part 4 – Coded Modulation

```matlab
cd Part4_Coded_Modulation

run('main_BPSK_Hamming74.m')
run('main_BPSK_Hamming1511.m')
run('main_16QAM_BCH.m')
```

**Note:** Make sure the required MATLAB toolboxes are installed and the current working directory is set correctly before running the simulations.

---

## 7. Simulation Results

The BER performance curves and other generated figures are stored in the `docs/figures/` directory, organized by project part.

The results are used to:
- Evaluate the performance of different modulation schemes.
- Compare AWGN and Rayleigh fading channel conditions.
- Investigate the impact of OFDM, coding, and interleaving.
- Measure the performance improvement achieved through error-control coding.
- Verify the agreement between theoretical and simulated BER results where applicable.

---

## 8. Conclusion

This project provides a practical study of digital communication systems, starting with conventional single-carrier modulation and progressing toward multicarrier transmission and error-control coding.

Through the four implementation stages, different modulation schemes, channel models, and coding techniques are evaluated to understand their influence on communication reliability and overall system performance.

The project demonstrates the relationship between theoretical communication concepts and their practical implementation through MATLAB simulations.

---

