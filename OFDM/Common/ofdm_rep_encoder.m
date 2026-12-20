
function coded = ofdm_rep_encoder(bits, modType, nSym)
% OFDM_REP_ENCODER
% Rate-1/5 repetition coding with copies distributed across
% five different OFDM symbols.
%
% BPSK:  51 information bits per OFDM symbol.
% 16QAM: 204 information bits per OFDM symbol.
%
% Each group of five OFDM symbols carries five sets of
% repetition copies, one copy per OFDM symbol.

    bits = bits(:).';

    switch upper(strrep(modType, '-', ''))
        case 'BPSK'
            Nbits = 256;
            infoPerSym = 51;
            R = 5;

        case '16QAM'
            Nbits = 1024;
            infoPerSym = 204;
            R = 5;

        otherwise
            error('Unsupported modulation.');
    end

    if mod(nSym, 5) ~= 0
        error('nSym must be a multiple of 5.');
    end

    if numel(bits) ~= infoPerSym*nSym
        error('Incorrect number of information bits.');
    end

    codedPerSym = R*infoPerSym;
    nGroups = nSym/5;

    B = reshape(bits, infoPerSym*5, nGroups);

    coded = zeros(Nbits, nSym);

    for g = 1:nGroups

        % Encode all information bits in this group.
        enc = rep_encoder(B(:,g).');

        % Five rows: one repetition copy per OFDM symbol.
        copies = reshape(enc, R, []);

        % Each column of the following matrix is one OFDM symbol.
        symbols = copies.';

        symbols = symbols(:);
        symbols = reshape(symbols, codedPerSym, R);

        for s = 1:R
            coded(:, (g-1)*R+s) = ...
                [symbols(:,s); zeros(Nbits-codedPerSym,1)];
        end
    end

    % Serialize OFDM symbols.
    coded = coded(:).';
end
