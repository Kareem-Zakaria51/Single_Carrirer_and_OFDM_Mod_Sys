function [rx, H] = flat_channel(tx, cpLen)
% FLAT_CHANNEL  Rayleigh flat fading: one complex coefficient per OFDM symbol.
%   [rx, H] = flat_channel(tx, cpLen)
%   h = (randn + 1j*randn)/sqrt(2),  E|h|^2 = 1. h is constant over the whole
%   OFDM symbol (including its CP) and independent from symbol to symbol.
%   rx : faded signal (no noise; add awgn_noise() afterwards)
%   H  : 256 x nSym frequency response (every column = that symbol's h)
    N      = 256;
    symLen = N + cpLen;
    tx     = tx(:).';
    nSym   = numel(tx) / symLen;
    h  = (randn(1, nSym) + 1j*randn(1, nSym)) / sqrt(2);
    T  = reshape(tx, symLen, nSym);
    rx = bsxfun(@times, T, h);                % multiply every column by its h
    rx = rx(:).';
    H  = repmat(h, N, 1);
end