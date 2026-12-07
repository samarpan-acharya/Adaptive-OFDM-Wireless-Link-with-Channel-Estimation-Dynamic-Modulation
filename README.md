# Adaptive OFDM Baseband Transceiver: Pilot-Aided Channel Estimation & SNR-Aware Link Adaptation

A modular physical-layer (PHY) baseband simulation of an **Orthogonal Frequency-Division Multiplexing (OFDM)** wireless transceiver implemented in base MATLAB without external toolboxes.

The system models an IEEE 802.11a / LTE-inspired $20\text{ MHz}$ baseband link operating across frequency-selective Rayleigh multipath channels. It integrates Gray-coded **QPSK / 16-QAM** modulation, **64-point IFFT/FFT** framing, **cyclic prefix (CP)** inter-symbol interference (ISI) mitigation, **least-squares (LS) pilot channel estimation** with shape-preserving piecewise cubic interpolation, **Zero-Forcing (ZF) vs. MMSE** frequency-domain equalization (FDE), and closed-loop **Adaptive Modulation (AMC)** driven by instantaneous received SNR.

---

## System Architecture & Signal Flow

```text
  [Binary Payload]
         │
         ▼
┌─────────────────────┐   Gray-Coded Constellation Mapper
│   QAM Modulator     │   QPSK (1/√2) | 16-QAM (1/√10)  ──► Unit Energy (Es = 1)
└──────────┬──────────┘
           │  48 Data Symbols / Frame
           ▼
┌─────────────────────┐   Subcarrier Framing (N_FFT = 64)
│  Resource Grid Map  │   48 Data + 8 Pilots (+1) + 8 Guard/DC Nulls
└──────────┬──────────┘
           │
           ▼
┌─────────────────────┐   64-pt Unitary IFFT + Cyclic Prefix Insertion
│   OFDM Modulator    │   Prepends 16-sample CP (80 samples total, T_sym = 4.0 µs)
└──────────┬──────────┘
           │
           ▼
╔═════════════════════╗   4-Tap Frequency-Selective Rayleigh Fading Channel
║   Wireless Channel  ║   Exponential Power Delay Profile + Complex AWGN
╚══════════╤══════════╝
           │
           ▼
┌─────────────────────┐   CP Removal (16 samples) + 64-pt Unitary FFT
│  OFDM Demodulator   │   Diagonalizes Toeplitz channel matrix: Y[k] = H[k]X[k] + W[k]
└──────────┬──────────┘
           │
           ├─────────────────────────────┐
           ▼ (8 Pilot Subcarriers)       ▼ (48 Data Subcarriers)
┌─────────────────────┐       ┌─────────────────────┐
│ Channel Estimator   │       │ Frequency-Domain EQ │
│ LS + PCHIP Interp.  │──────►│ ZF vs. Regularized  │
│ H_hat[kp] = Yp / Xp │       │ MMSE Equalizer      │
└─────────────────────┘       └──────────┬──────────┘
                                         │
                                         ▼
                              ┌─────────────────────┐
                              │ Hard-Decision Slicer│
                              │  & Gray Demapper    │──► [Recovered Bitstream & BER]
                              └─────────────────────┘
---

### Part 2 (Paste Immediately Below Part 1 in `README.md`)

```markdown
---

## Mathematical Formulation

1. **Frequency-Domain Diagonalization (Post-CP Removal):**
   For $N_{\text{CP}} \ge L_{\text{taps}}$, cyclic prefix removal converts linear multipath convolution into per-subcarrier scalar multiplication:
   $$Y[k] = H[k]X[k] + W[k], \quad k \in \{0, 1, \dots, 63\}$$

2. **Pilot Least-Squares Estimation & Interpolation:**
   $$\hat{H}[k_p] = \frac{Y[k_p]}{X[k_p]}, \quad k_p \in \mathcal{P} \quad \xrightarrow{\text{PCHIP}} \quad \hat{H}[k], \quad k \in \mathcal{D}$$

3. **Frequency-Domain Equalization (ZF vs. MMSE):**
   $$\hat{X}_{\text{ZF}}[k] = \frac{Y[k]}{\hat{H}[k]}, \qquad \hat{X}_{\text{MMSE}}[k] = \frac{\hat{H}^*[k]}{\vert{}\hat{H}[k]\vert{}^2 + \frac{1}{\gamma_s}} Y[k]$$
   where $\gamma_s = E_s/N_0$ regularizes deep spectral nulls against noise enhancement.

4. **Closed-Form Theoretical Benchmarks (Base `erfc`):**
   $$P_{b,\text{QPSK}}^{\text{AWGN}} = Q\left(\sqrt{2\gamma_b}\right), \quad P_{b,\text{16QAM}}^{\text{AWGN}} = \frac{3}{4}Q\left(\sqrt{\frac{4}{5}\gamma_b}\right), \quad P_{b,\text{QPSK}}^{\text{Rayleigh}} = \frac{1}{2}\left(1 - \sqrt{\frac{\gamma_b}{1 + \gamma_b}}\right)$$

5. **Net Throughput & Spectral Efficiency:**
   $$\eta = \frac{N_{\text{data}} \log_2(M)}{N_{\text{FFT}} + N_{\text{CP}}} (1 - \text{BER})^{N_{\text{pkt}}} \quad [\text{bps/Hz}], \qquad R = \eta \cdot B \quad [\text{Mbps}]$$

---

## Performance Benchmarks

### 1. Bit Error Rate (BER) vs. $E_b/N_0$
Simulated AWGN curves align with closed-form `erfc` bounds across both QPSK and 16-QAM. Under 4-tap Rayleigh fading, MMSE equalization consistently outperforms Zero-Forcing by mitigating noise amplification in deep channel fades.

![BER vs Eb/N0](Results/1_ber_vs_ebn0.png)

### 2. SNR-Aware Link Adaptation: Effective Throughput & Spectral Efficiency
In low-SNR regimes, the link controller maintains **QPSK** (up to **$24\text{ Mbps}$** / **$1.20\text{ bps/Hz}$**) to prevent packet collapse. Above the switching threshold, it transitions to **16-QAM**, doubling peak throughput to **$48\text{ Mbps}$** (**$2.40\text{ bps/Hz}$**).

| Effective Throughput (Mbps) | Spectral Efficiency (bps/Hz) |
| :---: | :---: |
| ![Throughput vs SNR](Results/2_throughput_vs_snr.png) | ![Spectral Efficiency vs SNR](Results/3_spectral_efficiency_vs_snr.png) |

### 3. 16-QAM Receiver Constellation Recovery ($E_b/N_0 = 20\text{ dB}$)
Comparison of raw multipath-distorted symbols against pilot-estimated ZF and MMSE equalized outputs across 48 data subcarriers.

![RX Constellations](Results/4_rx_constellations.png)

---

## Repository Structure & Execution

```text
Adaptive-OFDM-Wireless-Link-with-Channel-Estimation-Dynamic-Modulation/
├── src/
│   ├── main_ofdm_simulation.m      # Monte Carlo transceiver, AMC controller & 300-DPI plot export
│   ├── qam_modulate.m              # Gray-coded QPSK & 16-QAM mapper (Es = 1 normalization)
│   ├── qam_demodulate.m            # Hard-decision constellation slicer & bit demapper
│   ├── estimate_channel_pilots.m   # LS pilot channel estimator + PCHIP subcarrier interpolation
│   └── equalize_fde.m              # Per-subcarrier ZF & MMSE frequency-domain equalizers
├── Results/
│   ├── 1_ber_vs_ebn0.png
│   ├── 2_throughput_vs_snr.png
│   ├── 3_spectral_efficiency_vs_snr.png
│   └── 4_rx_constellations.png
└── README.md
