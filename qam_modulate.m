function symbols = qam_modulate(bits, M)
k = log2(M);
bitMatrix = reshape(bits, k, []).';
if M == 4
    % Gray-coded QPSK normalized by 1/sqrt(2)
    I = 1 - 2 * bitMatrix(:, 1);
    Q = 1 - 2 * bitMatrix(:, 2);
    symbols = (I + 1j * Q) / sqrt(2);
elseif M == 16
    % Gray-coded 16-QAM normalized by 1/sqrt(10)
    map = [-3, -1, 3, 1]; % Gray order for bits 00, 01, 10, 11
    idxI = bitMatrix(:, 1) * 2 + bitMatrix(:, 2) + 1;
    idxQ = bitMatrix(:, 3) * 2 + bitMatrix(:, 4) + 1;
    I = map(idxI).';
    Q = map(idxQ).';
    symbols = (I + 1j * Q) / sqrt(10);
else
    error('Supported modulation orders: 4 (QPSK) and 16 (16-QAM).');
end
end