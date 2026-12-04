%% BPSK_OFDM.m  -  Part 3 (BPSK in OFDM, 4 cases)
% BER of BPSK-OFDM (256 subcarriers, cyclic prefix) over
%   1) Rayleigh flat fading,        no coding
%   2) Rayleigh flat fading,        rate-1/5 repetition code
%   3) Frequency-selective fading,  no coding
%   4) Frequency-selective fading,  rate-1/5 repetition code
%
% Chain:  bits -> [rep. encoder + 1 zero] -> interleaver -> BPSK mapper
%         -> 256-pt IFFT -> cyclic prefix -> channel + AWGN
%         -> remove CP -> FFT -> ZF equalisation (H known) -> demapper
%         -> deinterleaver -> [majority decoder] -> BER
%
% Coded case (project PDF): 51 data bits -> x5 = 255 bits + 1 zero = 256
% bits per OFDM symbol. The zero is dropped by the decoder.
%
% Eb/N0 convention: Eb = energy per INFORMATION bit. Every transmitted BPSK
% symbol has energy 1, so with coding the energy per coded bit is
% Ec = Eb * (51/256) (about Eb/5) and the noise is scaled accordingly. The
% cyclic prefix is not counted in Eb (same as ofdm_mod.m).

clear; clc; close all;

%% Paths (find the folder that contains both Single_Carrier/ and OFDM/)
here = fileparts(mfilename('fullpath'));
if isempty(here), here = pwd; end
root = here;
while ~(exist(fullfile(root,'Single_Carrier'),'dir') && exist(fullfile(root,'OFDM'),'dir')) ...
        && ~strcmp(root, fileparts(root))
    root = fileparts(root);
end
if ~exist(fullfile(root,'OFDM'),'dir')
    error('Project root not found. Keep this script inside the project folder.');
end
addpath(fullfile(root, 'Common'));
addpath(fullfile(root, 'OFDM', 'Common'));
addpath(fullfile(root, 'Single_Carrier', 'modulators'));
addpath(fullfile(root, 'Single_Carrier', 'demodulators'));
outdir = fullfile(root, 'OFDM', 'results');
if ~exist(outdir, 'dir'), mkdir(outdir); end

%% Settings
modType    = 'BPSK';
N          = 256;                 % IFFT size = bits per OFDM symbol (BPSK)
cpLen      = 64;                  % cyclic prefix length (samples)
nInfoCoded = 51;                  % data bits per OFDM symbol with coding
EbN0_dB    = 0:2.5:30;            % recommended range 0 -> 30 dB
symPerBlk  = 1000;                % OFDM symbols per Monte-Carlo block
minErrors  = 500;                 % a point needs at least this many errors ...
minSymbols = 40000;               % ... AND at least this many OFDM symbols
maxSymbols = 80000;               % hard cap (very low BERs just show 0 errors)
% Why minSymbols: in flat fading one h is shared by a whole OFDM symbol, so
% errors come in bursts (one deep fade = about 100 errors). Stopping on the
% error count alone would give a biased, noisy BER.

if exist('OCTAVE_VERSION', 'builtin')
    randn('state', 2027); rand('state', 2027); %#ok<RAND>
else
    rng(2027);
end

% case table: {channel, coded?}
cases = struct('chan', {'flat','flat','sel','sel'}, 'coded', {false,true,false,true});
names = {'Flat, no coding', 'Flat, repetition 1/5', ...
         'Freq.-selective, no coding', 'Freq.-selective, repetition 1/5'};

%% Sanity checks
% (a) noise-free, no fading: both chains must give BER = 0
for c = [false true]
    [ib, ~] = ofdm_chain(c, 4, N, cpLen, nInfoCoded, modType, 'flat', 300, true);
    assert(all(ib.tx == ib.rx), 'Noise-free round trip failed (coded = %d)', c);
end
% (b) interleaver / deinterleaver are inverse
t = generate_bits(2*N);
assert(isequal(deinterleaver(interleaver(t, modType), modType), t), 'Interleaver mismatch');
% (c) mean power of the transmitted signal
tx_test = ofdm_mod(generate_bits(N*200), modType, cpLen);
fprintf('Mean power of OFDM samples (no CP counted in Eb) = %.3f (expected about 1)\n\n', ...
        mean(abs(tx_test).^2));

%% Monte-Carlo simulation
ber = nan(numel(cases), numel(EbN0_dB));
for c = 1:numel(cases)
    for i = 1:numel(EbN0_dB)
        nErr = 0; nBits = 0; nSymDone = 0;
        while ~((nErr >= minErrors && nSymDone >= minSymbols) || nSymDone >= maxSymbols)
            [r, ~] = ofdm_chain(cases(c).coded, symPerBlk, N, cpLen, nInfoCoded, ...
                                modType, cases(c).chan, EbN0_dB(i), false);
            nErr     = nErr  + sum(r.tx ~= r.rx);
            nBits    = nBits + numel(r.tx);
            nSymDone = nSymDone + symPerBlk;
        end
        ber(c, i) = nErr / nBits;
        fprintf('%-32s | Eb/N0 = %4.1f dB | BER = %.3e | OFDM symbols = %d | errors = %d\n', ...
                names{c}, EbN0_dB(i), ber(c,i), nSymDone, nErr);
    end
end

%% Theory (hard decisions, ZF, perfect CSI)
g    = 10.^(EbN0_dB/10);
R    = nInfoCoded / N;                                 % effective code rate (51/256, about 1/5)
rayB = @(gg) 0.5 * (1 - sqrt(gg ./ (1 + gg)));         % BPSK over Rayleigh
maj  = @(p) 10*p.^3.*(1-p).^2 + 5*p.^4.*(1-p) + p.^5;  % majority of 5: >= 3 errors
th_unc  = rayB(g);                                     % flat and freq-sel: same average BER
th_sel_c = maj(rayB(g*R));                             % 5 copies fade independently
t_ax = [0 logspace(-8, log10(60), 40000)];              % |h|^2 ~ Exp(1); log grid resolves deep fades
th_flat_c = zeros(size(g));
for i = 1:numel(g)
    pc = 0.5*erfc(sqrt(g(i)*R*t_ax));                  % Q(sqrt(2 Ec/N0 |h|^2))
    th_flat_c(i) = trapz(t_ax, maj(pc) .* exp(-t_ax)); % 5 copies share the SAME h
end
theory = [th_unc; th_flat_c; th_unc; th_sel_c];

%% Plot
col = {[0 0.45 0.74], [0.85 0.33 0.1], [0.47 0.67 0.19], [0.49 0.18 0.56]};
mk  = {'o', 's', '^', 'd'};
fig = figure('Visible', 'off', 'Position', [100 100 900 650]);
for c = 1:4
    sim = ber(c,:);  sim(sim == 0) = NaN;               % zero errors cannot be drawn on a log axis
    semilogy(EbN0_dB, sim, [mk{c} '-'], 'Color', col{c}, 'LineWidth', 1.5, ...
             'MarkerSize', 6 + 2*(c==1), 'MarkerFaceColor', col{c}, 'DisplayName', names{c}); hold on;
end
for c = 1:4
    semilogy(EbN0_dB, theory(c,:), '--', 'Color', col{c}, 'LineWidth', 1.1, 'HandleVisibility', 'off');
end
grid on; xlabel('E_b/N_0 (dB)'); ylabel('BER');
title('BPSK-OFDM over Rayleigh fading (markers: simulation, dashed: theory)');
legend('Location', 'southwest');
axis([0 30 1e-6 1]);
imgFile = fullfile(outdir, 'BER_BPSK_OFDM.png');
print(fig, imgFile, '-dpng', '-r150');
fprintf('\nFigure saved to: %s\n', imgFile);
set(fig, 'Visible', 'on');

%% Short report
fprintf('\n--- Summary: BER at selected Eb/N0 ---\n');
fprintf('%-32s', 'Case');
sel = [10 20 30];
for s = sel, fprintf(' | %2d dB     ', s); end, fprintf('\n');
for c = 1:4
    fprintf('%-32s', names{c});
    for s = sel
        fprintf(' | %.2e  ', ber(c, EbN0_dB == s));
    end
    fprintf('\n');
end
ok = theory >= 3e-4;      % compare only where the simulation has enough errors
fprintf('Max |sim-theory|/theory (points with theory BER >= 3e-4): %.1f %%\n', ...
        100*max(abs(ber(ok) - theory(ok)) ./ theory(ok)));

%% ======================= Local functions =======================
function [r, info] = ofdm_chain(coded, nSym, N, cpLen, nInfoCoded, modType, chan, EbN0_dB, noiseFree)
% One block of nSym OFDM symbols through the whole chain.
%   r.tx : information bits sent,  r.rx : information bits decoded
    if coded
        nInfo = nInfoCoded * nSym;
        info_bits = generate_bits(nInfo);
        enc = reshape(rep_encoder(info_bits), 5*nInfoCoded, nSym);   % 255 x nSym
        enc = [enc; zeros(N - 5*nInfoCoded, nSym)];                  % 1 zero -> 256 x nSym
        coded_bits = enc(:).';
        EbN0_ch = EbN0_dB + 10*log10(nInfoCoded / N);                % Ec/N0 = Eb/N0 * R
    else
        info_bits  = generate_bits(N * nSym);
        coded_bits = info_bits;
        EbN0_ch    = EbN0_dB;
    end

    tx = ofdm_mod(interleaver(coded_bits, modType), modType, cpLen);

    if strcmp(chan, 'flat')
        [rx, H] = flat_channel(tx, cpLen);
    else
        [rx, H] = freq_selec_channel(tx, cpLen);
    end
    if ~noiseFree
        rx = rx + awgn_noise(numel(rx), EbN0_ch);
    else
        rx = tx; H = 1;                                              % sanity check path
    end

    bits_hat = deinterleaver(ofdm_demod(rx, modType, cpLen, H), modType);
    if coded
        B = reshape(bits_hat, N, nSym);
        dec = rep_decoder(reshape(B(1:5*nInfoCoded, :), 1, []));     % drop the padding zero
    else
        dec = bits_hat;
    end
    r.tx = info_bits(:).';
    r.rx = dec(:).';
    info = r;
end