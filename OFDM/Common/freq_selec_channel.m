function [rx, H] = freq_selec_channel(tx, cpLen)
% FREQ_SELEC_CHANNEL  Frequency-selective fading: every one of the 256
% sub-channels has its own independent Rayleigh coefficient, applied in the
% frequency domain.
%   [rx, H] = freq_selec_channel(tx, cpLen)
%   H(k,s) = (randn + 1j*randn)/sqrt(2) for subcarrier k of OFDM symbol s.
%   Steps per OFDM symbol: strip CP -> FFT -> multiply by H -> IFFT -> re-add CP
%   (equivalent to a circular convolution, i.e. a channel shorter than the CP).
%   rx : faded signal (no noise; add awgn_noise() afterwards)
%   H  : 256 x nSym frequency response (needed by ofdm_demod)
    N      = 256;
    symLen = N + cpLen;
    tx     = tx(:).';
    nSym   = numel(tx) / symLen;

    H = (randn(N, nSym) + 1j*randn(N, nSym)) / sqrt(2);

    T = reshape(tx, symLen, nSym);
    T = T(cpLen+1:end, :);                    % remove CP
    X = fft(T, N, 1) / sqrt(N);               % to frequency domain (unitary)
    Y = H .* X;                               % independent fading per subcarrier
    y = sqrt(N) * ifft(Y, N, 1);              % back to time domain
    y = [y(end-cpLen+1:end, :); y];           % re-add cyclic prefix
    rx = y(:).';
end