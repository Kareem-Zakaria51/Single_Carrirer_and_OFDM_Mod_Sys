function bits_hat = ofdm_demod(rx, modType, cpLen, H)
% OFDM_DEMOD  OFDM demodulator: remove CP -> 256-point FFT -> ZF equalisation -> demapper.
%   bits_hat = ofdm_demod(rx, modType, cpLen, H)
%   rx      : received serial signal, length nSym*(256+cpLen)
%   modType : 'BPSK' or '16QAM'
%   cpLen   : cyclic-prefix length
%   H       : channel frequency response, either
%               256 x nSym matrix (frequency selective, as returned by the channels),
%               1 x nSym vector  (one coefficient per OFDM symbol), or a scalar.
%   bits_hat: estimated bits, same ordering as the bits given to ofdm_mod
    N      = 256;
    symLen = N + cpLen;
    rx     = rx(:).';
    if mod(numel(rx), symLen) ~= 0
        error('ofdm_demod:length', 'Length must be a multiple of N + cpLen = %d.', symLen);
    end
    nSym = numel(rx) / symLen;

    R = reshape(rx, symLen, nSym);
    R = R(cpLen+1:end, :);                    % 1) remove cyclic prefix
    Y = fft(R, N, 1) / sqrt(N);               % 2) FFT (unitary, inverse of ofdm_mod)

    % Bring H to N x nSym
    if isscalar(H)
        H = H * ones(N, nSym);
    elseif size(H, 1) == 1 && numel(H) == nSym
        H = repmat(H, N, 1);
    elseif ~isequal(size(H), [N nSym])
        error('ofdm_demod:H', 'H must be scalar, 1 x nSym or %d x nSym.', N);
    end

    Xeq = Y ./ H;                             % 3) zero-forcing equalisation

    Xeq = Xeq(:).';                           % 4) demap (same order as the mapper)
    switch upper(strrep(modType, '-', ''))
        case 'BPSK',  bits_hat = demapper_bpsk(Xeq);
        case '16QAM', bits_hat = demapper_16qam(Xeq, 4 * numel(Xeq));
        otherwise, error('ofdm_demod:modType', 'Unknown modulation: %s', modType);
    end
end