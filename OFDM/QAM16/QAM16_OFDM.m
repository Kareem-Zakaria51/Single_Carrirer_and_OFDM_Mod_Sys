%% QAM16_OFDM.m  -  Part 3 (16-QAM in OFDM)
% BER vs Eb/N0 of Gray 16-QAM in a 256-subcarrier OFDM system, 4 cases:
%   1) Rayleigh flat fading,        no coding
%   2) Rayleigh flat fading,        rate-1/5 repetition code
%   3) Frequency-selective fading,  no coding
%   4) Frequency-selective fading,  rate-1/5 repetition code
%
% Chain (coded cases):
%   information bits -> ofdm_rep_encoder (copies spread across 5 OFDM symbols)
%   -> 4 zero pad bits per OFDM symbol -> interleaver (32x32)
%   -> 16-QAM mapper -> 256-pt IFFT + CP -> channel + AWGN
%   -> CP removal -> FFT -> ZF equalisation -> hard demapper
%   -> deinterleaver -> ofdm_rep_decoder (majority vote across 5 symbols) -> BER
% Bit bookkeeping (one OFDM symbol = 256 subcarriers x 4 bits = 1024 bits):
%   no coding : 1024 data bits per OFDM symbol
%   coded     : floor(1024/5) = 204 data bits -> 1020 coded bits -> +4 zero pad
%               bits = 1024 per OFDM symbol (the pad is removed before decoding
%               and is not part of the BER)
%
% Eb/N0 convention: Eb is the energy per INFORMATION bit. awgn_noise() assumes
% Eb = 1 per transmitted bit, so for the rate-1/5 code (5 transmitted bits per
% information bit) the noise is set at (Eb/N0 - 10*log10(5)) dB. This makes the
% coded and uncoded curves comparable at equal energy per information bit.
% The cyclic prefix is not counted in Eb (as in ofdm_mod). The 4 pad bits per
% OFDM symbol (0.4 % of the bits) are ignored in the energy accounting.

clear; clc; close all;

%% Paths  (script lives in OFDM/QAM16/; Common/ and OFDM/Common/ are both needed)
% The project root is found by walking up from this script's folder (or from the
% current folder if the script is run by pasting / "Run Section") until a folder
% containing both Common/ and OFDM/ is found. So the figure always lands in
% <root>/OFDM/results/, whatever the current folder is.
here = fileparts(mfilename('fullpath'));
if isempty(here), here = pwd; end
root = here;
while ~(exist(fullfile(root, 'Common'), 'dir') && exist(fullfile(root, 'OFDM'), 'dir')) ...
        && ~strcmp(root, fileparts(root))
    root = fileparts(root);
end
if ~(exist(fullfile(root, 'Common'), 'dir') && exist(fullfile(root, 'OFDM'), 'dir'))
    error('Project root (folder with Common/ and OFDM/) not found. Run the script from inside the project.');
end
ofdmDir = fullfile(root, 'OFDM');
addpath(fullfile(root,    'Common'));
addpath(fullfile(ofdmDir, 'Common'));
addpath(fullfile(root,    'Single_Carrier', 'modulators'));
addpath(fullfile(root,    'Single_Carrier', 'demodulators'));
outdir = fullfile(ofdmDir, 'results');
if ~exist(outdir, 'dir'), mkdir(outdir); end

%% Settings
EbN0_dB   = 0:2.5:35;          % recommended range 0 -> 30/35 dB
cpLen     = 16;                % cyclic prefix (samples). Does not affect BER here:
                               % the channels are applied per OFDM symbol (CP is
                               % removed before the FFT)
nSymBlock = 1000;              % OFDM symbols per Monte-Carlo block
minErrors = 500;               % a point stops after this many bit errors ...
minSymErr = 200;               % ... AND this many OFDM symbols containing an error
                               % (under fading, errors cluster in deep-fade symbols,
                               % so the bit-error count alone overstates accuracy)
maxSym    = 1e5;               % ... or after this many OFDM symbols (cap)
R         = 5;                 % repetition factor (rate 1/5)
bpsOFDM   = 1024;              % coded bits per OFDM symbol (256 x 4)
dataPerSym = floor(bpsOFDM / R);          % 204 data bits per OFDM symbol (coded)
padPerSym  = bpsOFDM - R*dataPerSym;      % 4 zero pad bits per OFDM symbol

if exist('OCTAVE_VERSION', 'builtin')
    randn('state', 2027); rand('state', 2027); %#ok<RAND>
else
    rng(2027);
end

caseName = {'Flat fading, no coding', 'Flat fading, rep. 1/5', ...
            'Freq.-selective, no coding', 'Freq.-selective, rep. 1/5'};
caseFlat  = [true  true  false false];
caseCoded = [false true  false true ];

%% Sanity checks (no noise, ideal channel)
tst  = generate_bits(bpsOFDM * 4);
txt  = ofdm_mod(tst, '16QAM', cpLen);
assert(calculate_ber(tst, ofdm_demod(txt, '16QAM', cpLen, 1)) == 0, ...
       'Noise-free OFDM round trip failed');
xs = mapper_16qam(tst);
fprintf('Mean symbol energy Es = %.4f (expected 4), Eb = %.4f (expected 1)\n', ...
        mean(abs(xs).^2), mean(abs(xs).^2) / 4);
<<<<<<< HEAD
dtst = generate_bits(dataPerSym * 4);
ctst = reshape(rep_encoder(dtst), R*dataPerSym, []);
ctst = [ctst; zeros(padPerSym, size(ctst, 2))];
itst = interleaver(ctst(:).', '16QAM');
dtst_hat = reshape(deinterleaver(itst, '16QAM'), bpsOFDM, []);
dtst_hat = rep_decoder(dtst_hat(1:R*dataPerSym, :));
assert(isequal(dtst_hat, dtst), 'Coding/interleaving round trip failed');
=======
nTestSym = 5;

dtst = generate_bits(dataPerSym*nTestSym);
ctst = ofdm_rep_encoder(dtst, '16QAM', nTestSym);
itst = interleaver(ctst, '16QAM');
dtst_hat = deinterleaver(itst, '16QAM');
dtst_hat = ofdm_rep_decoder(dtst_hat, '16QAM', nTestSym);
assert(isequal(dtst, dtst_hat), ...
       'Five-symbol repetition coding round-trip failed.');
>>>>>>> origin/main
fprintf('Round-trip checks passed.\n\n');

%% Monte-Carlo simulation
ber = nan(numel(caseName), numel(EbN0_dB));
for c = 1:numel(caseName)
    coded = caseCoded(c);
    for i = 1:numel(EbN0_dB)
        snr = EbN0_dB(i);
<<<<<<< HEAD
        if coded, snr = snr - 10*log10(R); end      % Eb per information bit
=======
        if coded
            codeRate = dataPerSym / bpsOFDM;
            snr = snr + 10*log10(codeRate);
        end
>>>>>>> origin/main
        nErr = 0; nBits = 0; nSymErr = 0; nSym = 0;
        while (nErr < minErrors || nSymErr < minSymErr) && nSym < maxSym
            % ---- transmitter ----
            if coded
                bits = generate_bits(dataPerSym * nSymBlock);
<<<<<<< HEAD
                enc  = reshape(rep_encoder(bits), R*dataPerSym, nSymBlock);
                enc  = [enc; zeros(padPerSym, nSymBlock)];   % 1020 -> 1024 per symbol
                txb  = interleaver(enc(:).', '16QAM');
=======
                txb = ofdm_rep_encoder(bits, '16QAM', nSymBlock);
                txb = interleaver(txb, '16QAM');
>>>>>>> origin/main
            else
                bits = generate_bits(bpsOFDM * nSymBlock);
                txb  = bits;
            end
            tx = ofdm_mod(txb, '16QAM', cpLen);

            % ---- channel + noise ----
            if caseFlat(c)
                [rx, H] = flat_channel(tx, cpLen);
            else
                [rx, H] = freq_selec_channel(tx, cpLen);
            end
            rx = rx + awgn_noise(numel(rx), snr);

            % ---- receiver ----
            rxb = ofdm_demod(rx, '16QAM', cpLen, H);
            if coded
<<<<<<< HEAD
                dec = reshape(deinterleaver(rxb, '16QAM'), bpsOFDM, nSymBlock);
                bits_hat = rep_decoder(dec(1:R*dataPerSym, :));   % drop pad, majority vote
=======
                rxb = deinterleaver(rxb, '16QAM');

                bits_hat = ofdm_rep_decoder(rxb, '16QAM', nSymBlock);
>>>>>>> origin/main
            else
                bits_hat = rxb;
            end

            e = reshape(bits(:) ~= bits_hat(:), [], nSymBlock);   % one column per OFDM symbol
            nErr    = nErr    + sum(e(:));
            nSymErr = nSymErr + sum(any(e, 1));
            nBits   = nBits   + numel(bits);
            nSym    = nSym    + nSymBlock;
        end
        ber(c, i) = nErr / nBits;
        fprintf('%-28s Eb/N0 = %5.1f dB | BER = %.3e | bits = %.1e | errors = %d | err. symbols = %d\n', ...
                caseName{c}, EbN0_dB(i), ber(c, i), nBits, nErr, nSymErr);
    end
end
ber(ber == 0) = NaN;          % no errors observed -> skip on the log axis

%% Theory (uncoded cases)
<<<<<<< HEAD
% Both fading channels give each bit an independent Rayleigh gain with ZF
% equalisation, so the uncoded curves must match the Rayleigh 16-QAM BER:
=======
% This expression is used only for the two uncoded cases. The coded cases
% use hard-decision majority decoding across five independently faded OFDM
% symbols; do not compare them against the uncoded theoretical expression.
% Both channel implementations have unit-average-power Rayleigh coefficients,
% so the uncoded average BER is the same for flat and selective fading:
>>>>>>> origin/main
%   Pb = 3/4 rq(0.4) + 1/2 rq(3.6) - 1/4 rq(10),  rq(m) = 0.5(1 - sqrt(m g/(1+m g)))
rq    = @(m, g) 0.5 * (1 - sqrt(m*g ./ (1 + m*g)));
ray16 = @(g) 0.75*rq(0.4, g) + 0.5*rq(3.6, g) - 0.25*rq(10, g);
gdB   = 0:0.1:35;
ber_th = ray16(10.^(gdB/10));
dev = max(abs(ber([1 3], :) - repmat(ray16(10.^(EbN0_dB/10)), 2, 1)) ./ ...
          repmat(ray16(10.^(EbN0_dB/10)), 2, 1), [], 2);
fprintf('\nMax |sim-theory|/theory (uncoded): flat %.1f %%, freq-selective %.1f %%\n', ...
        100*dev(1), 100*dev(2));

%% Plot
fig = figure('Visible', 'off', 'Position', [100 100 900 650]);
semilogy(gdB, ber_th, 'k--', 'LineWidth', 1.2, ...
         'DisplayName', 'Theory: uncoded Rayleigh 16-QAM'); hold on;
semilogy(EbN0_dB, ber(1,:), 'bo-', 'LineWidth', 1.4, 'MarkerFaceColor', 'b', ...
         'DisplayName', caseName{1});
semilogy(EbN0_dB, ber(2,:), 'b^-', 'LineWidth', 1.4, 'MarkerFaceColor', 'w', ...
         'DisplayName', caseName{2});
semilogy(EbN0_dB, ber(3,:), 'rs-', 'LineWidth', 1.4, 'MarkerFaceColor', 'r', ...
         'DisplayName', caseName{3});
semilogy(EbN0_dB, ber(4,:), 'rd-', 'LineWidth', 1.4, 'MarkerFaceColor', 'w', ...
         'DisplayName', caseName{4});
grid on; xlabel('E_b/N_0 (dB)  [per information bit]'); ylabel('BER');
title('16-QAM OFDM (256 subcarriers): flat vs frequency-selective Rayleigh, with/without 1/5 repetition code');
legend('Location', 'southwest');
axis([0 35 1e-6 1]);
imgFile = fullfile(outdir, 'BER_16QAM_OFDM.png');
print(fig, imgFile, '-dpng', '-r150');
fprintf('Figure saved to: %s\n', imgFile);
set(fig, 'Visible', 'on');

%% Summary: Eb/N0 needed for a target BER (linear interpolation in log10 BER)
fprintf('\n--- Eb/N0 (dB) needed for target BER ---\n');
tgts = [1e-2 1e-3 1e-4];
fprintf('%-28s', 'case');  fprintf('  BER=%.0e', tgts);  fprintf('\n');
need = nan(numel(caseName), numel(tgts));
for c = 1:numel(caseName)
    ok = ~isnan(ber(c,:));
    x = EbN0_dB(ok); y = log10(ber(c, ok));
    for t = 1:numel(tgts)
        j = find(y <= log10(tgts(t)), 1);
        if ~isempty(j) && j > 1
            need(c, t) = x(j-1) + (log10(tgts(t)) - y(j-1)) * (x(j) - x(j-1)) / (y(j) - y(j-1));
        end
    end
    fprintf('%-28s', caseName{c}); fprintf('  %8.1f', need(c, :)); fprintf('\n');
end

<<<<<<< HEAD
%% Comments (results of the run saved in ../results/BER_16QAM_OFDM.png)
% Eb/N0 [dB] needed (per information bit):
%                              BER=1e-2   1e-3    1e-4
%   Flat fading, no coding       16.8     26.7     > 35
%   Flat fading, rep. 1/5        18.2     28.1     > 35
%   Freq.-sel., no coding        16.8     26.9     > 35
%   Freq.-sel., rep. 1/5         12.4     16.9     20.7
%
% Channel effect (uncoded): flat and frequency-selective fading give the same
%   average BER, and both lie on the theoretical Rayleigh 16-QAM curve. With
%   ZF equalisation each bit sees a Rayleigh gain, so only the marginal fading
%   statistics matter. The curves fall by just 1 decade per 10 dB (diversity 1),
%   so ~27 dB is needed for BER 1e-3, far from the AWGN behaviour. The
%   difference is how errors are distributed: in flat fading a deep fade corrupts
%   a whole OFDM symbol (burst errors; the simulated flat curve is noisier because
%   only a few hundred independent fades are seen), while in frequency-selective
%   fading the errors are spread over many symbols.
% Coding gain, frequency-selective channel: the rate-1/5 repetition code gives
%   about 4.4 dB at BER 1e-2 and about 10 dB at 1e-3, and the gain keeps growing
%   (BER 1e-4 at 20.7 dB, ~1e-5 at 24 dB). The interleaver puts the 5 copies of a
%   bit 32 positions apart, i.e. on different subcarriers with independent fades, so
%   majority voting gives diversity (a decision fails only if >= 3 of 5 copies fail)
%   and the slope becomes much steeper. This happens even though each coded bit
%   has 7 dB less energy (Eb is per information bit).
% Coding gain, flat channel: there is none; the code costs about 1.4 dB (at 1e-2
%   and 1e-3). All 5 copies of a bit sit in the same OFDM symbol and see the same
%   fade, so there is no diversity to exploit: the code just splits the energy over
%   5 bits and hard majority voting recovers only part of that loss.
% Note: for frequency-selective + coding the BER falls below 1e-6 above ~27 dB;
%   points with no errors in 2e7 bits are not drawn.
=======
>>>>>>> origin/main
