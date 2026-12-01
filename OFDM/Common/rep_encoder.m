function encoded = rep_encoder(bits)
% REP_ENCODER  Rate-1/5 repetition encoder.
%   encoded = rep_encoder(bits)
%   Every input bit is repeated 5 times in place: [b1 b2] -> [b1 b1 b1 b1 b1 b2 b2 b2 b2 b2]
%   bits    : vector of 0/1
%   encoded : 1 x 5*numel(bits) row vector
    R = 5;                                   % repetition factor
    bits = bits(:).';                        % force row vector
    encoded = kron(bits, ones(1, R));        % repeat each bit R times
end