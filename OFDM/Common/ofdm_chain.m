function [r, info] = ofdm_chain(coded, nSym, N, cpLen, nInfoCoded, modType, chan, EbN0_dB, noiseFree)
% OFDM_CHAIN  Full OFDM chain used by BPSK_OFDM.m.
%
% Coded transmission uses ofdm_rep_encoder/ofdm_rep_decoder:
% each information bit's five copies are transmitted in five consecutive
% OFDM symbols. Therefore nSym must be a multiple of five.
%
% chan = 'flat' or 'sel'; noiseFree = true bypasses channel and noise.
% r.tx and r.rx contain information bits (not coded/padded bits).

    if coded
        if mod(nSym, 5) ~= 0
            error('ofdm_chain:codingBlock', ...
                  'nSym must be a multiple of 5 for inter-symbol repetition coding.');
        end

        nInfo = nInfoCoded * nSym;
        info_bits = generate_bits(nInfo);

        % New arrangement: one copy of each bit in each of five OFDM symbols.
        coded_bits = ofdm_rep_encoder(info_bits, modType, nSym);

        % Effective information-bit rate, including the per-symbol pad bit(s).
        codeRate = nInfoCoded / N;
        EbN0_ch = EbN0_dB + 10*log10(codeRate);
    else
        info_bits  = generate_bits(N * nSym);
        coded_bits = info_bits;
        EbN0_ch    = EbN0_dB;
    end

    % Interleave each OFDM-symbol-sized block independently.
    tx = ofdm_mod(interleaver(coded_bits, modType), modType, cpLen);

    if strcmpi(chan, 'flat')
        [rx, H] = flat_channel(tx, cpLen);
    elseif strcmpi(chan, 'sel') || strcmpi(chan, 'freq-selective')
        [rx, H] = freq_selec_channel(tx, cpLen);
    else
        error('ofdm_chain:channel', 'Unknown channel type: %s', chan);
    end

    if noiseFree
        % Bypass fading and noise while preserving the same OFDM processing.
        rx = tx;
        H = 1;
    else
        rx = rx + awgn_noise(numel(rx), EbN0_ch);
    end

    % Receiver: FFT/equalization/demapping, then inverse interleaving.
    bits_hat = ofdm_demod(rx, modType, cpLen, H);
    bits_hat = deinterleaver(bits_hat, modType);

    if coded
        % Majority decision across the five independently faded copies.
        dec = ofdm_rep_decoder(bits_hat, modType, nSym);
    else
        dec = bits_hat;
    end

    r.tx = info_bits(:).';
    r.rx = dec(:).';
    info = r;
end
