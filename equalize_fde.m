function X_hat = equalize_fde(Y_data, H_est, snr_linear, eq_type)
if strcmpi(eq_type, 'ZF')
    X_hat = Y_data ./ H_est;
elseif strcmpi(eq_type, 'MMSE')
    X_hat = (conj(H_est) ./ (abs(H_est).^2 + 1 / snr_linear)) .* Y_data;
else
    error('Equalizer must be ZF or MMSE.');
end
end