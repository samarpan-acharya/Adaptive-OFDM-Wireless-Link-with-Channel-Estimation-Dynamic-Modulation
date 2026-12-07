function H_est_data = estimate_channel_pilots(Y_active, pilot_rel_idx, data_rel_idx, pilot_val)
% 1. Least-Squares estimate at the 8 known pilot subcarriers
H_pilots = Y_active(pilot_rel_idx) ./ pilot_val;

% 2. Linear interpolation across active subcarriers with edge extrapolation
H_interp = interp1(pilot_rel_idx, H_pilots, data_rel_idx, 'linear', 'extrap');
H_est_data = H_interp(:);
end