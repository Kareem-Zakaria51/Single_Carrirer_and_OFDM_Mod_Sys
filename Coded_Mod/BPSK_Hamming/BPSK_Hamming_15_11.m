%% BPSK_Hamming_15_11.m  -  Part 4 (BPSK with a (15,11) Hamming code)
% BER of BPSK over AWGN with a (15,11) Hamming code, hard-decision decoding.
%
%   info bits -> encode (15,11) -> BPSK mapper -> + AWGN -> BPSK demapper
%             -> decode -> BER (on the information bits)
%
% Eb/N0 refers to the energy per INFORMATION bit. awgn_noise() assumes that
% every transmitted symbol has energy 1, so the energy per coded bit is
% Ec = Eb * k/n = Eb * R and the noise is set at (Eb/N0 + 10*log10(R)) dB.
%
% encode()/decode() (Communications Toolbox) are used when available. If they
% are not installed, an equivalent systematic Hamming code is built by hand,
% so the script runs either way (the script prints which one is used).
%
% Results are written to <project>/Coded_Mod/results/ every time it runs:
%   BER_BPSK_Hamming_15_11.png   and   BPSK_Hamming_15_11_summary.txt

clear; clc; close all;

%% Paths (find the folder that contains Common/ and Coded_Mod/)
here = fileparts(mfilename('fullpath'));
if isempty(here), here = pwd; end
root = here;
while ~(exist(fullfile(root,'Common'),'dir') && exist(fullfile(root,'Coded_Mod'),'dir')) ...
        && ~strcmp(root, fileparts(root))
    root = fileparts(root);
end
if ~exist(fullfile(root,'Coded_Mod'),'dir')
    error('Project root not found. Keep this script inside the project folder.');
end
addpath(fullfile(root, 'Common'));
addpath(fullfile(root, 'Single_Carrier', 'modulators'));
addpath(fullfile(root, 'Single_Carrier', 'demodulators'));
outdir = fullfile(root, 'Coded_Mod', 'results');
if ~exist(outdir, 'dir'), mkdir(outdir); end

%% Settings
n = 15;  k = 11;  R = k/n;               % (n,k) Hamming code, rate R
EbN0_dB   = 0:1:10;
nCw       = 1e5;                         % codewords per Monte-Carlo block
minErrors = 200;                           % a point stops after this many errors ...
maxBits   = 2e7;                           % ... or after this many information bits

if exist('OCTAVE_VERSION', 'builtin')
    randn('state', 2027); rand('state', 2027); %#ok<RAND>
else
    rng(2027);
end

%% Use the toolbox encode/decode if it works, otherwise the built-in version
useTb = false;
if exist('encode', 'file') && exist('decode', 'file')
    try
        tmp   = encode(mod(1:2*k, 2).', n, k, 'hamming/binary');
        useTb = (numel(tmp) == 2*n);
    catch
        useTb = false;
    end
end
if useTb
    fprintf('Using the MATLAB encode/decode functions (hamming/binary).\n');
else
    fprintf('encode/decode not available: using the built-in systematic Hamming code.\n');
end

%% Code checks: minimum distance and single-error correction
M    = dec2bin(0:2^k-1) - '0';                         % all 2^k messages (one per row)
msgs = reshape(M.', 1, []);
CW   = reshape(ham_encode(msgs, n, k, useTb), n, []).';  % all 2^k codewords (one per row)
w    = sum(CW, 2);
dmin = min(w(w > 0));                                  % linear code: dmin = minimum weight
t    = floor((dmin - 1)/2);                            % guaranteed correctable errors
for p = 1:n                                            % flip every single bit of every codeword
    E = CW;  E(:, p) = 1 - E(:, p);
    dd = ham_decode(reshape(E.', 1, []), n, k, useTb);
    assert(isequal(dd, msgs), 'Single-error correction failed at position %d', p);
end
fprintf('(n,k) = (%d,%d): %d codewords, minimum distance dmin = %d, corrects t = %d error(s).\n\n', ...
        n, k, 2^k, dmin, t);

%% Monte-Carlo simulation
ber_unc = zeros(size(EbN0_dB));
ber_cod = zeros(size(EbN0_dB));
for i = 1:numel(EbN0_dB)
    % ---- uncoded BPSK (reference) ----
    nErr = 0; nBits = 0;
    while nErr < minErrors && nBits < maxBits
        bits = generate_bits(k*nCw);
        rx   = mapper_bpsk(bits) + awgn_noise(numel(bits), EbN0_dB(i));
        nErr  = nErr  + sum(bits ~= demapper_bpsk(rx));
        nBits = nBits + numel(bits);
    end
    ber_unc(i) = nErr / nBits;

    % ---- coded BPSK ----
    nErr = 0; nBits = 0;
    while nErr < minErrors && nBits < maxBits
        bits = generate_bits(k*nCw);                       % information bits
        c    = ham_encode(bits, n, k, useTb);              % coded bits
        rx   = mapper_bpsk(c) + awgn_noise(numel(c), EbN0_dB(i) + 10*log10(R));
        dec  = ham_decode(demapper_bpsk(rx), n, k, useTb);
        nErr  = nErr  + sum(bits ~= dec);
        nBits = nBits + numel(bits);
    end
    ber_cod(i) = nErr / nBits;
    fprintf('Eb/N0 = %4.1f dB | uncoded BER = %.3e | coded BER = %.3e\n', ...
            EbN0_dB(i), ber_unc(i), ber_cod(i));
end

%% Theory
Q       = @(x) 0.5*erfc(x/sqrt(2));
th_unc  = @(gdB) Q(sqrt(2*10.^(gdB/10)));                      % uncoded BPSK
th_cod  = @(gdB, nn, kk) hamming_ber_exact(gdB, nn, kk, Q);    % coded BPSK, hard decisions (exact)
fine    = 0:0.02:14;
th_74 = @(gdB) hamming_ber_exact(gdB, 7, 4, Q);                  % (7,4) for comparison

%% Plot
fig = figure('Visible', 'off', 'Position', [100 100 800 600]);
semilogy(EbN0_dB, nanmask(ber_unc), 'ko-', 'LineWidth', 1.3, 'MarkerFaceColor', 'k', ...
         'DisplayName', 'Uncoded BPSK (sim)'); hold on;
semilogy(fine, th_unc(fine), 'k--', 'LineWidth', 1.1, 'DisplayName', 'Uncoded BPSK (theory)');
semilogy(EbN0_dB, nanmask(ber_cod), 'bs-', 'LineWidth', 1.5, 'MarkerFaceColor', 'b', ...
         'DisplayName', sprintf('BPSK + (%d,%d) Hamming (sim)', n, k));
semilogy(fine, th_cod(fine, n, k), 'b--', 'LineWidth', 1.1, ...
         'DisplayName', sprintf('BPSK + (%d,%d) Hamming (theory)', n, k));
semilogy(fine, th_74(fine), 'r:', 'LineWidth', 1.3, 'DisplayName', '(7,4) Hamming (theory, for comparison)');
grid on; xlabel('E_b/N_0 (dB)  [per information bit]'); ylabel('BER');
title(sprintf('BPSK with a (%d,%d) Hamming code over AWGN', n, k));
legend('Location', 'southwest');
axis([0 EbN0_dB(end) 1e-6 1]);
imgFile = fullfile(outdir, 'BER_BPSK_Hamming_15_11.png');
print(fig, imgFile, '-dpng', '-r150');
set(fig, 'Visible', 'on');
fprintf('\nFigure saved to: %s\n', imgFile);

%% Numbers for the answers (from the theoretical curves, they match the simulation)
cross = fine(find(th_cod(fine, n, k) < th_unc(fine), 1));       % coded becomes better than uncoded
gain  = @(tgt, f) interp_x(th_unc(fine), fine, tgt) - interp_x(f(fine), fine, tgt);
g5    = gain(1e-5, @(x) th_cod(x, n, k));
g6    = gain(1e-6, @(x) th_cod(x, n, k));
gAsym = 10*log10(R*(t+1));                                      % asymptotic coding gain, hard decisions
g5_74    = interp_x(th_unc(fine), fine, 1e-5) - interp_x(th_74(fine), fine, 1e-5);
gAsym_74 = 10*log10((4/7)*2);

%% Write the summary file
sumFile = fullfile(outdir, 'BPSK_Hamming_15_11_summary.txt');
fid = fopen(sumFile, 'w');
fprintf(fid, 'BPSK with a (%d,%d) Hamming code over AWGN (hard-decision decoding)\n', n, k);
fprintf(fid, 'Eb/N0 is per information bit; code rate R = %d/%d = %.3f\n', k, n, R);
fprintf(fid, 'Encoder/decoder used: %s\n\n', ternary(useTb, 'MATLAB encode/decode', 'built-in systematic Hamming'));
fprintf(fid, 'Eb/N0(dB)  uncoded_BER   coded_BER\n');
for i = 1:numel(EbN0_dB)
    fprintf(fid, '%8.1f   %.3e    %.3e\n', EbN0_dB(i), ber_unc(i), ber_cod(i));
end
fprintf(fid, '\n(a) Minimum distance: dmin = %d (corrects %d error per codeword, detects %d).\n', dmin, t, dmin-1);
fprintf(fid, '    Asymptotic coding gain with hard decisions = 10*log10(R*(t+1)) = %.2f dB.\n', gAsym);
fprintf(fid, '    The coded curve is better than uncoded only above Eb/N0 = %.1f dB;\n', cross);
fprintf(fid, '    gain at BER 1e-5: %.2f dB, at BER 1e-6: %.2f dB.\n\n', g5, g6);
fprintf(fid, '(c) Recommendation (same energy per information bit, transmit time ignored):\n');
fprintf(fid, '    Yes, and it is a better choice than the (7,4) code: the gain at BER 1e-5 is %.2f dB\n', g5);
fprintf(fid, '    (against %.2f dB for (7,4)) and tends to %.2f dB (against %.2f dB), because the rate\n', g5_74, gAsym, gAsym_74);
fprintf(fid, '    is higher (R = %.2f, so each coded bit keeps more energy). The crossover with uncoded\n', R);
fprintf(fid, '    BPSK is at about %.1f dB, so below that the code still loses. It still corrects only\n', cross);
fprintf(fid, '    one error per codeword (dmin = %d), so the gain stays limited, and it costs %.2fx more\n', dmin, n/k);
fprintf(fid, '    transmit time (against %.2fx for (7,4)), which the question allows.\n', 7/4);
fclose(fid);
fprintf('Summary saved to: %s\n\n', sumFile);
type(sumFile);

%% ======================= Local functions =======================
function c = ham_encode(bits, n, k, useTb)
    bits = bits(:);
    if useTb
        c = encode(bits, n, k, 'hamming/binary');
    else
        [G, ~] = ham_matrices(n, k);
        U = reshape(bits, k, []).';
        C = mod(U*G, 2);
        c = reshape(C.', [], 1);
    end
    c = double(c(:).');
end

function d = ham_decode(r, n, k, useTb)
    r = r(:);
    if useTb
        d = decode(r, n, k, 'hamming/binary');
    else
        [~, H] = ham_matrices(n, k);
        m  = n - k;
        Rm = reshape(r, n, []).';                    % one received word per row
        S  = mod(Rm * H.', 2);                       % syndromes
        w2 = 2.^(m-1:-1:0);
        sidx   = S * w2.';                           % syndrome as an integer
        colval = w2 * H;                             % integer value of every column of H
        pos = zeros(1, 2^m);  pos(colval + 1) = 1:n; % syndrome -> error position
        bad = find(sidx > 0);
        Rm(sub2ind(size(Rm), bad, pos(sidx(bad) + 1).')) = ...
            1 - Rm(sub2ind(size(Rm), bad, pos(sidx(bad) + 1).'));
        D = Rm(:, 1:k);                              % systematic: information bits come first
        d = reshape(D.', [], 1);
    end
    d = double(d(:).');
end

function [G, H] = ham_matrices(n, k)
% Systematic Hamming code: H = [P' I], G = [I P]
    m = n - k;
    cols = 1:2^m-1;
    keep = false(size(cols));
    for j = 1:numel(cols), keep(j) = sum(bitget(cols(j), 1:m)) > 1; end
    nonunit = cols(keep);                            % columns of weight >= 2 (k of them)
    Pt = zeros(m, k);
    for j = 1:k, Pt(:, j) = bitget(nonunit(j), m:-1:1).'; end
    H = [Pt, eye(m)];
    G = [eye(k), Pt.'];
end

function pb = hamming_ber_exact(gdB, n, k, Q)
% Exact information-bit error probability of the (n,k) Hamming code with hard
% decisions and syndrome (single-error-correcting) decoding over BPSK/AWGN.
% p = Q(sqrt(2*R*Eb/N0)) is the raw coded-bit error probability. For a linear
% code the residual error after decoding depends only on the error pattern e,
% so every pattern is enumerated: residual = e + (coset leader of its syndrome),
% and the information-bit errors are the ones in the first k positions.
    [~, H] = ham_matrices(n, k);
    m  = n - k;
    w2 = 2.^(m-1:-1:0);
    E  = dec2bin(0:2^n-1) - '0';                     % all 2^n error patterns
    wt = sum(E, 2);
    S  = mod(E * H.', 2) * w2.';                     % syndromes
    colval = w2 * H;
    pos = zeros(1, 2^m);  pos(colval + 1) = 1:n;
    bad = find(S > 0);
    idx = sub2ind(size(E), bad, pos(S(bad) + 1).');
    E(idx) = 1 - E(idx);                             % residual error pattern
    ib = sum(E(:, 1:k), 2);                          % information-bit errors per pattern
    p  = Q(sqrt(2 * (k/n) * 10.^(gdB/10)));
    pb = zeros(size(p));
    for q = 1:numel(p)
        pb(q) = sum(p(q).^wt .* (1 - p(q)).^(n - wt) .* ib) / k;
    end
end

function y = nanmask(x)
% zero errors cannot be drawn on a log axis
    y = x;  y(y == 0) = NaN;
end

function x = interp_x(ber, gdB, target)
% Eb/N0 (dB) at which the (decreasing) curve ber reaches 'target'
    j = find(ber <= target, 1);
    if isempty(j) || j == 1, x = NaN; return; end
    x = gdB(j-1) + (log10(target) - log10(ber(j-1))) * (gdB(j) - gdB(j-1)) / (log10(ber(j)) - log10(ber(j-1)));
end

function s = ternary(c, a, b)
    if c, s = a; else, s = b; end
end
