# Adaptive OFDM Wireless Transceiver with Pilot Channel Estimation & Dynamic Modulation

An end-to-end baseband **OFDM (Orthogonal Frequency-Division Multiplexing)** physical-layer transceiver built from scratch in pure MATLAB (zero external toolboxes). 

This project models how 4G LTE / 5G NR / Wi-Fi physical layers maintain reliable high-speed links across multipath fading channels: splitting a $20\text{ MHz}$ wideband channel into **64 orthogonal subcarriers**, absorbing multipath echoes via a **16-sample cyclic prefix**, tracking frequency-selective fading with **8 pilot beacons**, comparing **Zero-Forcing (ZF) vs. MMSE equalization**, and running an **SNR-aware link adaptation controller** that switches dynamically between **QPSK** and **16-QAM**.

---

## Why I Built This & The Engineering Trade-Offs

In urban wireless environments, signals reflect off buildings and arrive at the receiver as delayed, phase-rotated echoes (multipath fading). Pushing high-rate single-carrier symbols through this channel causes severe **Inter-Symbol Interference (ISI)**, while locking a transmitter onto a single modulation scheme creates a permanent trade-off:
- **Fixed QPSK** survives noisy cell-edge conditions, but leaves half the link capacity unused when the channel is clean.
- **Fixed 16-QAM** doubles bit-rate, but suffers heavy packet loss during deep fades or moderate SNR.

To solve both problems cleanly at the baseband level, this transceiver implements:
1. **Frequency-Domain Orthogonality + Cyclic Prefix:** Converts messy time-domain multipath convolution into 64 independent flat-fading scalar lanes.
2. **Pilot-Aided Channel Tracking:** Uses $12.5\%$ subcarrier overhead (8 pilots out of 64) to estimate the channel response across all 48 data lanes.
3. **Noise-Regularized Equalization (MMSE vs. ZF):** Demonstrates why naive channel inversion ($\hat{X} = Y/\hat{H}$) amplifies thermal noise during deep spectral nulls, and how MMSE regularization suppresses it.
4. **Closed-Loop Link Adaptation:** Monitors received SNR and switches modulation orders automatically so net throughput tracks the upper envelope from cell edge to base station.

---

## Baseband Signal Processing Pipeline

```text
  [Random Bits]
        │
        ▼
┌───────────────────┐   QPSK (2 b/sym, 1/√2) or 16-QAM (4 b/sym, 1/√10)
│  Gray QAM Mapper  │   Normalized so average symbol energy Es = 1
└─────────┬─────────┘
          │  48 Data Symbols
          ▼
┌───────────────────┐   Maps 48 Data + 8 Pilots (+1) + 8 Guard/DC Nulls
│ Subcarrier Mapper │──► 64-Point Frequency Grid (X[0] ... X[63])
└─────────┬─────────┘
          ▼
┌───────────────────┐   64-pt IFFT (√64 unitary scaling)
│  IFFT + Add CP    │──► Copies last 16 samples to front (80 samples, 4.0 µs)
└─────────┬─────────┘
          ▼
╔═══════════════════╗   4-Tap Rayleigh Multipath (Exponential PDP)
║ Wireless Channel  ║──► + Complex AWGN scaled to active subcarrier Eb/N0
╚═════════╤═════════╝
          ▼
┌───────────────────┐   Drops first 16 CP samples (eliminates ISI)
│ Strip CP + FFT    │──► 64-pt FFT back to frequency domain Y[k]
└─────────┬─────────┘
          │
          ├──────────────────────────┐
          ▼ (8 Pilot Lanes)          ▼ (48 Data Lanes)
┌───────────────────┐      ┌───────────────────┐
│ Pilot LS + PCHIP  │      │  FDE Equalizer    │
│  H_est = Yp / Xp  │─────►│  ZF vs. MMSE      │
└───────────────────┘      └─────────┬─────────┘
                                     ▼
                           ┌───────────────────┐
                           │ Hard-Decision     │──► [Recovered Bits & BER]
                           │ Gray Demapper     │
                           └───────────────────┘
---

### Part 2: System Numerology & Mathematical Formulation

```markdown
---

## System Numerology & Design Choices

Every frame follows an IEEE 802.11a / LTE-style 64-subcarrier structure over a **$B = 20\text{ MHz}$** channel ($T_s = 50\text{ ns}$):

| Design Parameter | Value | Engineering Rationale |
| :--- | :--- | :--- |
| **FFT / IFFT Size ($N_{\text{FFT}}$)** | `64` | Subcarrier spacing $\Delta f = 20\text{ MHz} / 64 = 312.5\text{ kHz}$ |
| **Data Subcarriers ($N_{\text{data}}$)** | `48` | Carries payload symbols (`75%` of total FFT bandwidth) |
| **Pilot Subcarriers ($N_{\text{pilot}}$)** | `8` | Hardcoded `+1` beacons spanning indices `[1, 9, 17, 25, 32, 40, 48, 56]` inside the active band to anchor edge interpolation without extrapolation drift |
| **Null / Guard Subcarriers** | `8` | DC null (index 33) + upper/lower guard bands (`1..4`, `62..64`) to prevent spectral roll-off |
| **Cyclic Prefix ($N_{\text{CP}}$)** | `16` samples ($0.8\ \mu\text{s}$) | Longer than the 4-tap channel delay spread ($0.2\ \mu\text{s}$), guaranteeing zero ISI |
| **Total Symbol Duration ($T_{\text{sym}}$)** | `80` samples ($4.0\ \mu\text{s}$) | Symbol rate = $250\text{ kSymbols/s}$ across 48 parallel data lanes |
| **Energy Normalization** | $E_s = 1$ | QPSK scaled by $1/\sqrt{2}$; 16-QAM scaled by $1/\sqrt{10}$ so SNR comparisons across modulations remain strictly equal-power |
| **Theoretical Verification** | Base `erfc` | Exact $Q(x) = \frac{1}{2}\text{erfc}(x/\sqrt{2})$ closed-form bounds computed without external toolboxes |

---

## Core Mathematical Formulation

1. **Circular Convolution Property (Post-CP Removal):**
   Because $N_{\text{CP}} \ge L_{\text{taps}}$, linear time-domain convolution becomes element-wise frequency multiplication:
   $$Y[k] = H[k]X[k] + W[k], \quad k \in \{0, \dots, 63\}$$

2. **Pilot Least-Squares Estimation & Interpolation:**
   $$\hat{H}[k_p] = \frac{Y[k_p]}{X[k_p]} \quad \xrightarrow{\text{PCHIP interpolation}} \quad \hat{H}[k_{\text{data}}]$$

3. **Zero-Forcing (ZF) vs. MMSE Equalization:**
   - **Zero-Forcing:** $\hat{X}_{\text{ZF}}[k] = \dfrac{Y[k]}{\hat{H}[k]}$ — inverts channel gain and phase exactly, but amplifies thermal noise when $\vert{}\hat{H}[k]\vert{} \ll 1$.
   - **MMSE:** $\hat{X}_{\text{MMSE}}[k] = \dfrac{\hat{H}^*[k]}{\vert{}\hat{H}[k]\vert{}^2 + \frac{1}{\text{SNR}}} Y[k]$ — regularizes the denominator with noise variance to prevent noise blow-up in deep fades.

4. **Effective Throughput & Spectral Efficiency (Accounting for CP & Packet Loss):**
   $$\eta = \frac{N_{\text{data}} \cdot \log_2(M)}{N_{\text{FFT}} + N_{\text{CP}}} \cdot (1 - \text{BER})^{N_{\text{pkt}}} \quad [\text{bps/Hz}], \qquad R = \eta \cdot B \quad [\text{Mbps}]$$
---

## Simulation Results & Analysis

### 1. Bit Error Rate (BER) vs. $E_b/N_0$ — Theory vs. Multipath Simulation
- **AWGN Validation:** Simulated QPSK and 16-QAM points match closed-form theoretical `erfc` curves across the sweep, confirming exact noise-power scaling ($E_s/N_0$ vs. $E_b/N_0$) and Gray bit mapping.
- **Multipath & Equalizer Gain:** Under 4-tap Rayleigh fading, MMSE consistently outperforms Zero-Forcing across medium-to-high $E_b/N_0$ by suppressing noise amplification on deeply faded subcarriers.

![BER vs Eb/N0](Results/1_ber_vs_ebn0.png)

---

### 2. SNR-Aware Link Adaptation: Effective Throughput & Spectral Efficiency
- **Low-SNR Regime (Cell Edge):** 16-QAM suffers heavy packet errors, collapsing its effective throughput near zero. The adaptive controller locks onto **QPSK**, maintaining reliable connectivity up to **$24\text{ Mbps}$** (**$1.20\text{ bps/Hz}$**).
- **High-SNR Regime (Near Base Station):** Once received SNR crosses the switching threshold, the controller upshifts to **16-QAM**, doubling peak throughput to **$48\text{ Mbps}$** (**$2.40\text{ bps/Hz}$**).

| Effective Throughput (Mbps) | Spectral Efficiency (bps/Hz) |
| :---: | :---: |
| ![Throughput vs SNR](Results/2_throughput_vs_snr.png) | ![Spectral Efficiency vs SNR](Results/3_spectral_efficiency_vs_snr.png) |

---

### 3. 16-QAM Constellation Recovery (@ $E_b/N_0 = 20\text{ dB}$)
- **Raw RX (Left):** Multipath taps rotate phases and scale amplitudes differently across subcarriers, scattering the 16-QAM constellation into an undecodable cloud.
- **After Pilot + ZF (Center) & Pilot + MMSE (Right):** Channel phase and gain distortion are removed across all 48 data lanes, restoring all 16 decision regions—with MMSE showing tighter symbol clustering around ideal grid points.

![RX Constellations](Results/4_rx_constellations.png)
---

## Codebase Structure & How to Run

```text
Adaptive-OFDM-Wireless-Link-with-Channel-Estimation-Dynamic-Modulation/
├── src/
│   ├── main_ofdm_simulation.m      # Full Monte Carlo transceiver, link adaptation & 300-DPI plot export
│   ├── qam_modulate.m              # Gray-coded QPSK & 16-QAM mapper with unit energy normalization
│   ├── qam_demodulate.m            # Hard-decision slicer & Gray bit demapper
│   ├── estimate_channel_pilots.m   # Least-squares pilot estimator + PCHIP subcarrier interpolation
│   └── equalize_fde.m              # Per-subcarrier Zero-Forcing & MMSE frequency-domain equalizers
├── Results/
│   ├── 1_ber_vs_ebn0.png
│   ├── 2_throughput_vs_snr.png
│   ├── 3_spectral_efficiency_vs_snr.png
│   └── 4_rx_constellations.png
└── README.md
