function bits = qam_demodulate(symbols, M)
N = length(symbols);
if M == 4
    bits = zeros(N, 2);
    bits(:, 1) = real(symbols) < 0;
    bits(:, 2) = imag(symbols) < 0;
elseif M == 16
    bits = zeros(N, 4);
    s = symbols * sqrt(10);
    re = real(s); im = imag(s);
    bits(:, 1) = re > 0;                  % 0 for negative (-3,-1), 1 for positive (+3,+1)
    bits(:, 2) = abs(re) < 2;             % 0 for outer (±3), 1 for inner (±1)
    bits(:, 3) = im > 0;
    bits(:, 4) = abs(im) < 2;
else
    error('Supported modulation orders: 4 (QPSK) and 16 (16-QAM).');
end
bits = reshape(bits.', [], 1);
end