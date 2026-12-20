function out = interleaver(bits, modType)
% INTERLEAVER  Block (matrix) interleaver: write row by row, read column by column.
%   out = interleaver(bits, modType)
%   modType : 'BPSK'  -> 16 x 16 matrix (256 bits per block)
%             '16QAM' -> 32 x 32 matrix (1024 bits per block)
%   The assignment specifies 32 x 16 for QPSK and 32 x 32 for 16-QAM;
%   it does not specify a BPSK interleaver size. This implementation keeps
%   the existing 16 x 16 BPSK block, exactly one OFDM symbol per block.
%   numel(bits) must be a multiple of the block size; each block is interleaved
%   independently.
%   NOTE: MATLAB's reshape fills column-wise, so the row-wise write is done as
%   reshape(...,nCols,nRows).' ; a plain reshape(bits,nRows,nCols) followed by a
%   column read would do nothing.
    [nRows, nCols] = interleaver_size(modType);
    blk  = nRows * nCols;
    bits = bits(:).';
    if mod(numel(bits), blk) ~= 0
        error('interleaver:length', 'Length must be a multiple of %d for %s.', blk, upper(modType));
    end
    nBlk = numel(bits) / blk;
    B   = reshape(bits, blk, nBlk);                    % one block per column
    out = zeros(blk, nBlk);
    for b = 1:nBlk
        M = reshape(B(:, b), nCols, nRows).';          % write ROW by row -> nRows x nCols
        out(:, b) = M(:);                              % read COLUMN by column
    end
    out = out(:).';
end

function [nRows, nCols] = interleaver_size(modType)
    switch upper(strrep(modType, '-', ''))
        case 'BPSK',  nRows = 16; nCols = 16;
        case '16QAM', nRows = 32; nCols = 32;
        otherwise, error('interleaver:modType', 'Unknown modulation: %s', modType);
    end
end