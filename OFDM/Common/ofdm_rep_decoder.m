function decoded = ofdm_rep_decoder(rxBits, modType, nSym)

    rxBits = rxBits(:).';

    switch upper(strrep(modType, '-', ''))
        case 'BPSK'
            Nbits = 256;
            infoPerSym = 51;

        case '16QAM'
            Nbits = 1024;
            infoPerSym = 204;

        otherwise
            error('Unsupported modulation.');
    end

    R = 5;
    codedPerSym = R*infoPerSym;
    infoPerGroup = R*infoPerSym;

    if mod(nSym, R) ~= 0
        error('nSym must be a multiple of 5.');
    end

    if numel(rxBits) ~= Nbits*nSym
        error('Incorrect received bit count.');
    end

    B = reshape(rxBits, Nbits, nSym);
    B = B(1:codedPerSym,:);

    nGroups = nSym/R;
    decoded = zeros(1, infoPerGroup*nGroups);

    for g = 1:nGroups

        block = B(:, (g-1)*R+1:g*R);

        % Restore five copies per information bit.
        copies = reshape(block(:), infoPerGroup, R).';

        % Hard majority decision.
        decodedBlock = double(sum(copies,1) >= 3);

        first = (g-1)*infoPerGroup + 1;
        last  = g*infoPerGroup;

        decoded(first:last) = decodedBlock;
    end
end
