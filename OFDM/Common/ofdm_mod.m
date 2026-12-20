function tx = ofdm_mod(bits, modType, cpLen)
% OFDM_MOD  OFDM modulator: mapper -> 256-point IFFT -> cyclic prefix.
%   tx = ofdm_mod(bits, modType, cpLen)
%   bits    : coded/interleaved bits; length must be a multiple of
%             256 (BPSK) or 1024 (16QAM) = one OFDM symbol.
%   modType : 'BPSK' or '16QAM' (Gray, Eb = 1, from your mapper_* functions)
%   cpLen   : cyclic-prefix length in samples
%   tx      : 1 x nSym*(256+cpLen) serial time-domain signal
%
%   The IFFT is scaled by sqrt(N) (unitary), so time samples have the same
%   average power as the frequency-domain symbols and the Eb/N0 bookkeeping
%   of awgn_noise() stays valid. The cyclic prefix is NOT counted in Eb.
    N    = 256;
    bits = bits(:).';
    switch upper(strrep(modType, '-', ''))
        case 'BPSK',  k = 1; symbols = mapper_bpsk(bits);
        case '16QAM', k = 4; symbols = mapper_16qam(bits);
        otherwise, error('ofdm_mod:modType', 'Unknown modulation: %s', modType);
    end
    bitsPerOFDM = N * k;
    if mod(numel(bits), bitsPerOFDM) ~= 0
        error('ofdm_mod:length', 'Number of bits must be a multiple of %d.', bitsPerOFDM);
    end
    nSym = numel(bits) / bitsPerOFDM;

    X   = reshape(symbols, N, nSym);          % column = one OFDM symbol (subcarriers 1..N)
    x   = sqrt(N) * ifft(X, N, 1);            % 256-point IFFT of every column
    xcp = [x(end-cpLen+1:end, :); x];         % prepend last cpLen samples (cyclic prefix)
    tx  = xcp(:).';                           % serialise
end