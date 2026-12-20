function decoded = rep_decoder(rx_bits)
% REP_DECODER  Majority-logic (hard decision) decoder for the rate-1/5 repetition code.
%   decoded = rep_decoder(rx_bits)
%   Each group of 5 received bits is decoded as 1 if at least 3 of them are 1.
%   Trailing bits that do not fill a complete group of 5 (e.g. the zero padding
%   added to reach 256/1024 bits) are ignored.
    R = 5;
    rx_bits = rx_bits(:).';
    nGroups = floor(numel(rx_bits) / R);
    rx_bits = rx_bits(1:nGroups*R);                    % drop incomplete tail
    groups  = reshape(rx_bits, R, nGroups);            % one group per column
    decoded = double(sum(groups, 1) >= (R+1)/2);       % majority vote (>= 3 of 5)
end