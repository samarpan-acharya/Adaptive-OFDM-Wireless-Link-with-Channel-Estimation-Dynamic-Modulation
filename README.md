Z# Adaptive OFDM Wireless Link with Channel Estimation & Dynamic Modulation

This project implements a modular physical-layer (PHY) baseband simulation of an Orthogonal Frequency-Division Multiplexing (OFDM) wireless transceiver in base MATLAB without external toolboxes. The design models an IEEE 802.11a / LTE-inspired $20\text{ MHz}$ baseband link operating across frequency-selective Rayleigh multipath channels, integrating Gray-coded QPSK/16-QAM modulation, 64-point IFFT/FFT framing, cyclic prefix (CP) guard intervals, pilot-aided least-squares channel estimation, Zero-Forcing (ZF) vs. MMSE frequency-domain equalization, and SNR-aware adaptive modulation.

---

## Project Overview

In broadband wireless links, multipath reflections cause frequency-selective fading and inter-symbol interference (ISI) across wideband signals. Simultaneously, static modulation schemes either drop packets during deep channel fades or waste available bandwidth when channel conditions are strong.

This project models and resolves both bottlenecks: an OFDM engine splits a $20\text{ MHz}$ channel into 64 orthogonal subcarriers protected by a 16-sample cyclic prefix, estimates per-subcarrier channel distortion via embedded pilot tones, equalizes the received symbols using noise-regularized MMSE filtering, and dynamically switches between **QPSK** ($24\text{ Mbps}$) and **16-QAM** ($48\text{ Mbps}$) based on instantaneous received SNR.

---

## Key Highlights

- Baseband OFDM transceiver implemented completely in standard MATLAB (`R2026a`) with zero external toolboxes (`erfc`-based analytical BER verification).
- Supports Gray-coded **QPSK** and **16-QAM** modulation normalized to unit average symbol energy ($E_s = 1$).
- Configurable 64-subcarrier resource grid ($48$ data subcarriers, $8$ pilot subcarriers, $8$ null/guard subcarriers) with a $16$-sample cyclic prefix ($T_{\text{sym}} = 4.0\ \mu\text{s}$).
- Pilot-aided channel estimation combining Least-Squares (LS) estimation at pilot indices with shape-preserving piecewise cubic (PCHIP) interpolation across data subcarriers.
- Comparative frequency-domain equalization implementing both **Zero-Forcing (ZF)** and SNR-regularized **MMSE** equalizers.
- Closed-loop **Adaptive Modulation and Coding (AMC)** controller that dynamically selects QPSK or 16-QAM to maximize throughput while maintaining target reliability.
---

## Implemented System & Subcarrier Numerology

### Transceiver Numerology

| Parameter | Specification |
|---|---|
| **Channel Bandwidth ($B$)** | $20\text{ MHz}$ ($T_s = 50\text{ ns}$) |
| **FFT Size ($N_{\text{FFT}}$)** | $64$ subcarriers ($\Delta f = 312.5\text{ kHz}$) |
| **Subcarrier Allocation** | $48$ Data + $8$ Pilots (`+1`) + $8$ Null/Guard |
| **Cyclic Prefix ($N_{\text{CP}}$)** | $16$ samples ($0.8\ \mu\text{s}$) |
| **Total OFDM Symbol Duration** | $80$ samples ($4.0\ \mu\text{s}$) |
| **Modulation Schemes** | Gray-coded QPSK ($24\text{ Mbps}$) & 16-QAM ($48\text{ Mbps}$) |
| **Channel Model** | 4-Tap Frequency-Selective Rayleigh Fading + AWGN |

### Equalization & Adaptation Strategies

| Stage | Technique | Trade-Off & Behavior |
|---|---|---|
| **Channel Estimation** | Pilot LS + PCHIP Interpolation | Estimates $\hat{H}[k_p] = Y[k_p]/X[k_p]$ across 8 pilots and interpolates smoothly across all 48 data tones. |
| **Zero-Forcing (ZF) FDE** | $\hat{X}_{\text{ZF}}[k] = Y[k] / \hat{H}[k]$ | Inverts channel response directly; amplifies noise severely during deep spectral nulls. |
| **MMSE FDE** | $\hat{X}_{\text{MMSE}}[k] = \frac{\hat{H}^*[k]}{\vert\hat{H}[k]\vert^2 + 1/\gamma_s} Y[k]$ | Regularizes inversion using instantaneous SNR ($\gamma_s = E_s/N_0$), preventing noise blow-up in deep fades. |
| **Link Adaptation (AMC)** | SNR Threshold Switching | Locks to **QPSK** ($1.20\text{ bps/Hz}$) in low SNR to prevent packet loss; upgrades to **16-QAM** ($2.40\text{ bps/Hz}$) in high SNR. |

---

## Design Flow

```text
Binary Payload Generation
          │
          ▼
Gray-Coded QAM Mapping (QPSK / 16-QAM, Es = 1)
          │
          ▼
64-Subcarrier Grid Framing (48 Data + 8 Pilots + 8 Nulls)
          │
          ▼
64-Point Unitary IFFT + 16-Sample Cyclic Prefix Insertion
          │
          ▼
4-Tap Rayleigh Multipath Fading Channel + AWGN
          │
          ▼
Cyclic Prefix Removal + 64-Point Unitary FFT
          │
          ▼
Pilot LS Channel Estimation + PCHIP Subcarrier Interpolation
          │
          ▼
Frequency-Domain Equalization (ZF vs. Regularized MMSE)
          │
          ▼
Hard-Decision Slicing, Gray Demapping & AMC Throughput Evaluation
```
---

## Simulation Results

### Bit Error Rate (BER) vs. $E_b/N_0$
Monte Carlo sweep across $40\text{ frames} \times 300\text{ OFDM symbols}$ verifying simulated AWGN curves against closed-form `erfc` bounds, and demonstrating MMSE equalization gain over Zero-Forcing under 4-tap Rayleigh multipath fading.

![BER vs Eb/N0](1_ber_vs_ebn0.png)

### Effective Link Throughput vs. SNR
Closed-loop link adaptation behavior showing robust QPSK operation ($24\text{ Mbps}$) at low SNR and automatic transition to 16-QAM ($48\text{ Mbps}$) above the switching threshold.

![Effective Throughput vs SNR](2_throughput_vs_snr.png)

### Spectral Efficiency vs. SNR
Net spectral efficiency accounting for cyclic prefix overhead ($64/80$) and packet error rate, scaling from $1.20\text{ bps/Hz}$ (QPSK) to $2.40\text{ bps/Hz}$ (16-QAM).

![Spectral Efficiency vs SNR](3_spectral_efficiency_vs_snr.png)

### 16-QAM Receiver Constellation Recovery ($E_b/N_0 = 20\text{ dB}$)
Side-by-side comparison of raw multipath-distorted subcarriers against pilot-estimated ZF and MMSE equalized constellations across 48 data tones.

![16-QAM Receiver Constellations](4_rx_constellations.png)
### Simulink System-Level Model
![Simulink OFDM Transceiver](Screenshot%202026-12-07%20194522.png)
```
---
```
## Performance Evaluation Summary

| Metric / Operating Regime | QPSK Mode | 16-QAM Mode |
|---|---|---|
| **Bits per Subcarrier** | $2\text{ bits/symbol}$ | $4\text{ bits/symbol}$ |
| **Payload Bits per OFDM Symbol** | $96\text{ bits}$ | $192\text{ bits}$ |
| **Peak Net Data Rate ($T_{\text{sym}} = 4.0\ \mu\text{s}$)** | $24.0\text{ Mbps}$ | $48.0\text{ Mbps}$ |
| **Peak Spectral Efficiency** | $1.20\text{ bps/Hz}$ | $2.40\text{ bps/Hz}$ |
| **Dominant Equalizer (Rayleigh)** | MMSE ($\approx 3\text{–}5\text{ dB}$ gain over ZF at $\text{BER} = 10^{-3}$) | MMSE (eliminates deep-fade error floor) |

---

## Verification Methodology

| Verification Test | Purpose |
|---|---|
| **AWGN Analytical Benchmark** | Validates baseband QPSK/16-QAM mapper, unitary IFFT/FFT scaling, and slicer against closed-form `erfc` $Q$-function theory. |
| **Pilot Interpolation Accuracy** | Evaluates LS + PCHIP channel tracking across frequency-selective 4-tap multipath channels using 8 known `+1` pilots. |
| **ZF vs. MMSE Stress Sweep** | Compares equalizer resilience under deep spectral nulls across $E_b/N_0 \in [0, 30]\text{ dB}$. |
| **AMC Switching Threshold Check** | Confirms glitch-free switching between QPSK and 16-QAM without throughput collapse near the transition boundary. |

---

## Tools Used

- **MATLAB (`R2026a`)** — Core baseband DSP, Monte Carlo transceiver simulation, and 300-DPI plot generation (zero external toolboxes).
- **Digital Signal Processing & Wireless PHY** — Unitary FFT/IFFT, cyclic prefix convolution diagonalization, Rayleigh multipath modeling, LS/PCHIP estimation, and MMSE equalization.

---

## Repository Structure

```text
Adaptive-OFDM-Wireless-Link-with-Channel-Estimation-Dynamic-Modulation/
├── main_ofdm_simulation.m      # Top-level Monte Carlo transceiver, AMC controller & plot export
├── qam_modulate.m              # Gray-coded QPSK & 16-QAM mapper (Es = 1 normalization)
├── qam_demodulate.m            # Hard-decision constellation slicer & Gray bit demapper
├── estimate_channel_pilots.m   # Least-squares pilot estimator + PCHIP subcarrier interpolation
├── equalize_fde.m              # Per-subcarrier ZF & SNR-regularized MMSE equalizers
├── 1_ber_vs_ebn0.png           # Simulated vs. theoretical BER curves (AWGN & Rayleigh)
├── 2_throughput_vs_snr.png     # Adaptive modulation net throughput curve (24 vs. 48 Mbps)
├── 3_spectral_efficiency_vs_snr.png # Net spectral efficiency vs. SNR (1.20 vs. 2.40 bps/Hz)
├── 4_rx_constellations.png     # 16-QAM raw vs. ZF vs. MMSE equalized constellations (20 dB)
└── README.md
```
## Author

**Samarpan Acharya**

B.Tech, Electronics and Communication Engineering

National Institute of Technology Rourkela

## License

This project is licensed under the **MIT License**.
