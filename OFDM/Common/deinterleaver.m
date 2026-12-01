function out = deinterleaver(bits, modType)
% DEINTERLEAVER  Inverse of interleaver(): write column by column, read row by row.
%   out = deinterleaver(bits, modType)   (same sizes as interleaver)
    [nRows, nCols] = interleaver_size(modType);
    blk  = nRows * nCols;
    bits = bits(:).';
    if mod(numel(bits), blk) ~= 0
        error('deinterleaver:length', 'Length must be a multiple of %d for %s.', blk, upper(modType));
    end
    nBlk = numel(bits) / blk;
    B   = reshape(bits, blk, nBlk);
    out = zeros(blk, nBlk);
    for b = 1:nBlk
        M = reshape(B(:, b), nRows, nCols);            % write COLUMN by column
        T = M.';                                       % read ROW by row
        out(:, b) = T(:);
    end
    out = out(:).';
end

function [nRows, nCols] = interleaver_size(modType)
    switch upper(strrep(modType, '-', ''))
        case 'BPSK',  nRows = 16; nCols = 16;
        case '16QAM', nRows = 32; nCols = 32;
        otherwise, error('deinterleaver:modType', 'Unknown modulation: %s', modType);
    end
end