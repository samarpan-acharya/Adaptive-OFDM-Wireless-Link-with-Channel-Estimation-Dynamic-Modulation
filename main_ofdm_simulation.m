%% Baseband Adaptive OFDM Wireless Transceiver Simulation
% Author: Samarpan Acharya | NIT Rourkela
clear; clc; close all; rng(42);

if ~exist('../results', 'dir'), mkdir('../results'); end

%% 1. System Parameters (64-Subcarrier Framing)
N_fft      = 64;                    % 64-point IFFT/FFT
N_cp       = 16;                    % Cyclic prefix (16 samples -> 80 total)
B_hz       = 20e6;                  % 20 MHz bandwidth (Ts = 50 ns, Tsym = 4.0 us)
T_sym      = (N_fft + N_cp) / B_hz; % 4.0 microseconds

% Subcarrier Allocation: 48 Data + 8 Pilots + 8 Guard/DC Nulls = 64
active_idx = [5:32, 34:61];                     % 56 active subcarriers (DC at 33, guards 1..4 & 62..64)
pilot_rel  = [1, 9, 17, 25, 32, 40, 48, 56];    % 8 pilots spanning edges to prevent extrapolation error
data_rel   = setdiff(1:56, pilot_rel);          % 48 data subcarriers
pilot_val  = ones(length(pilot_rel), 1);        % Hardcoded +1 pilot beacons

N_data     = length(data_rel);                  % 48 data lanes
N_sym      = 300;                               % OFDM symbols per frame
N_frames   = 40;                                % Independent multipath channel realizations
EbN0_dB    = 0:2:28;                            % Eb/N0 sweep (dB)
L_taps     = 4;                                 % 4-tap Rayleigh multipath channel
pdp        = exp(-0.8*(0:L_taps-1)); pdp = pdp / sum(pdp);

%% 2. Monte Carlo Simulation: QPSK vs 16-QAM (AWGN & Rayleigh + ZF/MMSE)
ber_awgn_qpsk     = zeros(size(EbN0_dB));
ber_awgn_16qam    = zeros(size(EbN0_dB));
ber_ray_qpsk_zf   = zeros(size(EbN0_dB));
ber_ray_qpsk_mmse = zeros(size(EbN0_dB));
ber_ray_16_zf     = zeros(size(EbN0_dB));
ber_ray_16_mmse   = zeros(size(EbN0_dB));

const_before_eq = []; const_after_zf = []; const_after_mmse = [];

for idx = 1:length(EbN0_dB)
    ebn0_lin = 10^(EbN0_dB(idx)/10);
    
    err_aq = 0; err_a16 = 0;
    err_rq_zf = 0; err_rq_mmse = 0;
    err_r16_zf = 0; err_r16_mmse = 0;
    tot_bits_q = 0; tot_bits_16 = 0;
    
    for f = 1:N_frames
        h = (randn(L_taps, 1) + 1j*randn(L_taps, 1)) / sqrt(2) .* sqrt(pdp.');
        
        for mod_order = [4, 16]
            k_bits = log2(mod_order);
            n_bits = N_data * N_sym * k_bits;
            tx_bits = randi([0 1], n_bits, 1);
            tx_syms = reshape(qam_modulate(tx_bits, mod_order), N_data, N_sym);
            
            % Map 48 data + 8 pilots onto 64-point grid
            X_grid = zeros(N_fft, N_sym);
            X_grid(active_idx(data_rel), :)  = tx_syms;
            X_grid(active_idx(pilot_rel), :) = repmat(pilot_val, 1, N_sym);
            
            % 64-pt IFFT + 16-sample Cyclic Prefix
            x_time = ifft(ifftshift(X_grid, 1), N_fft, 1) * sqrt(N_fft);
            x_cp   = [x_time(end-N_cp+1:end, :); x_time];
            tx_ser = x_cp(:);
            
            % Noise variance scaled to active subcarrier energy & bits/symbol
            EsN0_lin  = ebn0_lin * k_bits * (N_data / N_fft);
            noise_var = 1 / EsN0_lin;
            noise     = sqrt(noise_var / 2) * (randn(size(tx_ser)) + 1j*randn(size(tx_ser)));
            
            % --- Path A: Pure AWGN Channel ---
            rx_awgn = reshape(tx_ser + noise, N_fft + N_cp, N_sym);
            Y_awgn  = fftshift(fft(rx_awgn(N_cp+1:end, :), N_fft, 1), 1) / sqrt(N_fft);
            rx_bits_awgn = qam_demodulate(reshape(Y_awgn(active_idx(data_rel), :), [], 1), mod_order);
            
            % --- Path B: 4-Tap Rayleigh Multipath + AWGN ---
            rx_conv = filter(h, 1, tx_ser) + noise;
            rx_ray  = reshape(rx_conv, N_fft + N_cp, N_sym);
            Y_ray   = fftshift(fft(rx_ray(N_cp+1:end, :), N_fft, 1), 1) / sqrt(N_fft);
            
            % Frame-averaged pilot estimate across symbols (reduces pilot AWGN noise)
            Y_act_all = Y_ray(active_idx, :);
            H_pilots_avg = mean(Y_act_all(pilot_rel, :) ./ pilot_val, 2);
            H_est = interp1(pilot_rel, H_pilots_avg, data_rel, 'pchip').';
            
            Y_dat_all = Y_act_all(data_rel, :);
            rx_zf_syms   = equalize_fde(Y_dat_all, H_est, EsN0_lin, 'ZF');
            rx_mmse_syms = equalize_fde(Y_dat_all, H_est, EsN0_lin, 'MMSE');
            
            rx_bits_zf   = qam_demodulate(rx_zf_syms(:), mod_order);
            rx_bits_mmse = qam_demodulate(rx_mmse_syms(:), mod_order);
            
            if mod_order == 4
                err_aq      = err_aq      + sum(tx_bits ~= rx_bits_awgn);
                err_rq_zf   = err_rq_zf   + sum(tx_bits ~= rx_bits_zf);
                err_rq_mmse = err_rq_mmse + sum(tx_bits ~= rx_bits_mmse);
                tot_bits_q  = tot_bits_q  + n_bits;
            else
                err_a16      = err_a16      + sum(tx_bits ~= rx_bits_awgn);
                err_r16_zf   = err_r16_zf   + sum(tx_bits ~= rx_bits_zf);
                err_r16_mmse = err_r16_mmse + sum(tx_bits ~= rx_bits_mmse);
                tot_bits_16  = tot_bits_16  + n_bits;
                
                if EbN0_dB(idx) == 20 && f == 1
                    const_before_eq  = reshape(Y_dat_all(:, 1:15), [], 1);
                    const_after_zf   = reshape(rx_zf_syms(:, 1:15), [], 1);
                    const_after_mmse = reshape(rx_mmse_syms(:, 1:15), [], 1);
                end
            end
        end
    end
    ber_awgn_qpsk(idx)     = max(err_aq / tot_bits_q, 1e-6);
    ber_awgn_16qam(idx)    = max(err_a16 / tot_bits_16, 1e-6);
    ber_ray_qpsk_zf(idx)   = max(err_rq_zf / tot_bits_q, 1e-6);
    ber_ray_qpsk_mmse(idx) = max(err_rq_mmse / tot_bits_q, 1e-6);
    ber_ray_16_zf(idx)     = max(err_r16_zf / tot_bits_16, 1e-6);
    ber_ray_16_mmse(idx)   = max(err_r16_mmse / tot_bits_16, 1e-6);
end

%% 3. Closed-Form Theoretical Bounds (Base MATLAB erfc)
ebn0_lin_vec = 10.^(EbN0_dB / 10);
Q_func = @(x) 0.5 * erfc(x / sqrt(2));

theo_awgn_qpsk  = Q_func(sqrt(2 * ebn0_lin_vec));
theo_awgn_16qam = (3/4) * Q_func(sqrt((4/5) * ebn0_lin_vec));
theo_ray_qpsk   = 0.5 * (1 - sqrt(ebn0_lin_vec ./ (1 + ebn0_lin_vec)));

%% 4. SNR-Aware Link Adaptation (Smart Gearbox: QPSK <-> 16-QAM)
SNR_dB_sweep = 0:1:32;

% Map SNR to Eb/N0 for QPSK (2 bits/sym) and 16-QAM (4 bits/sym)
ber_q_interp  = interp1(EbN0_dB, ber_ray_qpsk_mmse, SNR_dB_sweep - 10*log10(2), 'pchip', 'extrap');
ber_16_interp = interp1(EbN0_dB, ber_ray_16_mmse,   SNR_dB_sweep - 10*log10(4), 'pchip', 'extrap');
ber_q_interp  = max(min(ber_q_interp, 0.5), 1e-6);
ber_16_interp = max(min(ber_16_interp, 0.5), 1e-6);

% Effective Throughput (Mbps) & Spectral Efficiency (bps/Hz)
tput_qpsk  = ((N_data * 2) / T_sym / 1e6) * (1 - ber_q_interp).^(N_data * 2);
tput_16qam = ((N_data * 4) / T_sym / 1e6) * (1 - ber_16_interp).^(N_data * 4);

% Adaptive selection: switch to 16-QAM when its net throughput exceeds QPSK
use_16qam     = tput_16qam > tput_qpsk;
tput_adaptive = max(tput_qpsk, tput_16qam);

se_qpsk     = tput_qpsk * 1e6 / B_hz;
se_16qam    = tput_16qam * 1e6 / B_hz;
se_adaptive = tput_adaptive * 1e6 / B_hz;

idx_switch = find(use_16qam, 1, 'first');
if isempty(idx_switch), idx_switch = 19; end
switch_snr = SNR_dB_sweep(idx_switch);
fprintf('Adaptive Gearbox Switch Threshold: SNR >= %d dB\n', switch_snr);

%% 5. Generate 4 Minimalist High-Contrast PNG Plots
set(0, 'DefaultAxesFontName', 'Helvetica', 'DefaultAxesFontSize', 10);

% --- PLOT 1: BER vs Eb/N0 (Simulated vs Theoretical AWGN & Rayleigh) ---
f1 = figure('Color', 'w', 'Position', [100 100 760 500]);
semilogy(EbN0_dB, theo_awgn_qpsk,  'k--', 'LineWidth', 1.4); hold on;
semilogy(EbN0_dB, ber_awgn_qpsk,   'ko',  'MarkerSize', 5, 'MarkerFaceColor', 'k');
semilogy(EbN0_dB, theo_awgn_16qam, '--',  'Color', [0.45 0.45 0.45], 'LineWidth', 1.4);
semilogy(EbN0_dB, ber_awgn_16qam,  's',   'Color', [0.45 0.45 0.45], 'MarkerSize', 5, 'MarkerFaceColor', [0.45 0.45 0.45]);
semilogy(EbN0_dB, theo_ray_qpsk,   'k:',  'LineWidth', 1.5);
semilogy(EbN0_dB, ber_ray_qpsk_zf, 'k^-', 'LineWidth', 1.2, 'MarkerSize', 5);
semilogy(EbN0_dB, ber_ray_qpsk_mmse,'kd-','LineWidth', 1.4, 'MarkerSize', 5, 'MarkerFaceColor', 'w');
semilogy(EbN0_dB, ber_ray_16_zf,   '^-',  'Color', [0.35 0.35 0.35], 'LineWidth', 1.2, 'MarkerSize', 5);
semilogy(EbN0_dB, ber_ray_16_mmse, 'd-',  'Color', [0.15 0.15 0.15], 'LineWidth', 1.5, 'MarkerSize', 5, 'MarkerFaceColor', [0.15 0.15 0.15]);
grid on; box on; ylim([1e-5 1]); xlim([0 28]);
xlabel('E_b / N_0 (dB)', 'FontWeight', 'bold');
ylabel('Bit Error Rate (BER)', 'FontWeight', 'bold');
title('OFDM BER Performance: Pilot Estimation & ZF vs. MMSE Equalization', 'FontWeight', 'bold');
legend({'Theory AWGN QPSK', 'Sim AWGN QPSK', 'Theory AWGN 16-QAM', 'Sim AWGN 16-QAM', ...
        'Theory Rayleigh QPSK', 'Sim Rayleigh QPSK (ZF)', 'Sim Rayleigh QPSK (MMSE)', ...
        'Sim Rayleigh 16-QAM (ZF)', 'Sim Rayleigh 16-QAM (MMSE)'}, ...
        'Location', 'southwest', 'FontSize', 8);
exportgraphics(f1, '../results/1_ber_vs_ebn0.png', 'Resolution', 300);

% --- PLOT 2: Effective Throughput (Mbps) vs SNR ---
f2 = figure('Color', 'w', 'Position', [120 120 720 440]);
plot(SNR_dB_sweep, tput_qpsk,     '--', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.5); hold on;
plot(SNR_dB_sweep, tput_16qam,    ':',  'Color', [0.3 0.3 0.3], 'LineWidth', 1.6);
plot(SNR_dB_sweep, tput_adaptive, 'k-', 'LineWidth', 2.4);
xline(switch_snr, 'k-.', sprintf('Switch @ %d dB', switch_snr), 'LabelVerticalAlignment', 'bottom', 'FontWeight', 'bold');
grid on; box on; ylim([0 52]); xlim([0 32]);
xlabel('Received SNR (dB)', 'FontWeight', 'bold');
ylabel('Effective Throughput (Mbps)', 'FontWeight', 'bold');
title('SNR-Aware Link Adaptation: Effective Throughput (B = 20 MHz)', 'FontWeight', 'bold');
legend({'Fixed QPSK (Max 24 Mbps)', 'Fixed 16-QAM (Max 48 Mbps)', 'Adaptive OFDM Link'}, 'Location', 'northwest');
exportgraphics(f2, '../results/2_throughput_vs_snr.png', 'Resolution', 300);

% --- PLOT 3: Spectral Efficiency (bps/Hz) vs SNR ---
f3 = figure('Color', 'w', 'Position', [140 140 720 440]);
plot(SNR_dB_sweep, se_qpsk,     '--', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.5); hold on;
plot(SNR_dB_sweep, se_16qam,    ':',  'Color', [0.3 0.3 0.3], 'LineWidth', 1.6);
plot(SNR_dB_sweep, se_adaptive, 'k-', 'LineWidth', 2.4);
xline(switch_snr, 'k-.', sprintf('Switch @ %d dB', switch_snr), 'LabelVerticalAlignment', 'bottom', 'FontWeight', 'bold');
grid on; box on; ylim([0 2.6]); xlim([0 32]);
xlabel('Received SNR (dB)', 'FontWeight', 'bold');
ylabel('Spectral Efficiency \eta (bps/Hz)', 'FontWeight', 'bold');
title('Spectral Efficiency Across SNR Regimes (48 Data / 80 Total Samples)', 'FontWeight', 'bold');
legend({'Fixed QPSK (Peak 1.20 bps/Hz)', 'Fixed 16-QAM (Peak 2.40 bps/Hz)', 'Adaptive OFDM Link'}, 'Location', 'northwest');
exportgraphics(f3, '../results/3_spectral_efficiency_vs_snr.png', 'Resolution', 300);

% --- PLOT 4: 16-QAM RX Constellations (Before vs ZF vs MMSE @ 20 dB) ---
f4 = figure('Color', 'w', 'Position', [160 160 900 320]);
subplot(1,3,1);
plot(real(const_before_eq), imag(const_before_eq), '.', 'Color', [0.35 0.35 0.35], 'MarkerSize', 7);
grid on; axis square; xlim([-2 2]); ylim([-2 2]);
title('Raw RX (Multipath Faded)'); xlabel('In-Phase (I)'); ylabel('Quadrature (Q)');

subplot(1,3,2);
plot(real(const_after_zf), imag(const_after_zf), 'k.', 'MarkerSize', 7);
grid on; axis square; xlim([-1.6 1.6]); ylim([-1.6 1.6]);
title('After Pilot + ZF Equalization'); xlabel('In-Phase (I)'); ylabel('Quadrature (Q)');

subplot(1,3,3);
plot(real(const_after_mmse), imag(const_after_mmse), 'k.', 'MarkerSize', 7);
grid on; axis square; xlim([-1.6 1.6]); ylim([-1.6 1.6]);
title('After Pilot + MMSE Equalization'); xlabel('In-Phase (I)'); ylabel('Quadrature (Q)');
exportgraphics(f4, '../results/4_rx_constellations.png', 'Resolution', 300);

disp('SUCCESS: All 4 PNG plots generated in ../results/');