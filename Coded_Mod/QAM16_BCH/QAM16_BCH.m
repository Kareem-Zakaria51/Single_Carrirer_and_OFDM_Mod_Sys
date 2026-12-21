%% QAM16_BCH.m  -  Part 4 (16-QAM with a (255,131) BCH code)
% BER of Gray 16-QAM over AWGN with a (255,131) BCH code (t = 18, hard-decision
% decoding), compared with encoded QPSK.
%
%   info bits -> BCH encode -> mapper -> + AWGN -> demapper -> BCH decode -> BER
%                                   (BER is measured on the INFORMATION bits)
%
% Curves simulated
%   A) 16-QAM + BCH(255,131)  rate 0.514   -> 2.06 information bits / symbol  (this task)
%   B) QPSK   + BCH(255,131)  rate 0.514   -> 1.03 information bits / symbol
%        same code as A: isolates the effect of the modulation
%   C) QPSK   + BCH(255,247)  rate 0.969   -> 1.94 information bits / symbol
%        highest-rate QPSK code, spectral efficiency closest to A: fair comparison at
%        (about) equal bandwidth / data rate
% Reference (theory, no coding): uncoded 16-QAM (4 bit/symbol) and QPSK (2 bit/symbol).
%
% Eb/N0 is the energy per INFORMATION bit. The mappers give Eb = 1 per transmitted
% (coded) bit and awgn_noise() assumes that, so with the code rate R = k/n the
% energy per coded bit is Ec = R*Eb and the noise is set at (Eb/N0 + 10*log10(R)) dB.
%
% encode()/decode() with 'bch/binary' (Communications Toolbox) are used when they
% work. Otherwise an equivalent systematic BCH(255,k) codec (Berlekamp-Massey,
% Chien search) is used, so the script runs either way. The script prints which.
%
% Results are written to <project>/Coded_Mod/results/ every time it runs:
%   BER_QAM16_BCH.png   and   QAM16_BCH_summary.txt   (numbers + comments)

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
n = 255;
EbN0_dB   = 0:0.5:12;
nCw       = 1000;                 % codewords per Monte-Carlo block
minErrors = 100;                  % a point stops after this many information-bit errors ...
maxBits   = 1e7;                  % ... or after this many information bits
                                  % (a curve stops once a capped point shows no error)

% name, k, modulation
cfg(1) = struct('name', '16-QAM + BCH(255,131)', 'k', 131, 'mod', '16qam');
cfg(2) = struct('name', 'QPSK + BCH(255,131)',   'k', 131, 'mod', 'qpsk');
cfg(3) = struct('name', 'QPSK + BCH(255,247)',   'k', 247, 'mod', 'qpsk');
nC = numel(cfg);

if exist('OCTAVE_VERSION', 'builtin')
    randn('state', 2027); rand('state', 2027); %#ok<RAND>
else
    rng(2027);
end

%% Code setup and checks
codes = cell(1, nC);
for c = 1:nC
    codes{c} = bch_setup(n, cfg(c).k);
    codes{c}.useTb = use_toolbox(n, cfg(c).k, codes{c}.t);
end
if all(cellfun(@(s) s.useTb, codes))
    fprintf('Using the MATLAB encode/decode functions (bch/binary).\n');
else
    fprintf('encode/decode (bch/binary) not available: using the built-in BCH codec.\n');
end
for c = [1 3]
    bc = codes{c};
    % noise-free round trip + correction of every pattern of up to t random errors
    msg = generate_bits(bc.k*50);
    cw  = bch_encode(msg, bc);
    assert(isequal(bch_decode(cw, bc), msg), 'Noise-free round trip failed (k=%d)', bc.k);
    W = reshape(cw, n, []);
    for e = 1:bc.t
        Wr = W;
        for q = 1:size(W, 2)
            p = randperm(n, e);  Wr(p, q) = 1 - Wr(p, q);
        end
        assert(isequal(bch_decode(Wr(:).', bc), msg), 'Failed to correct %d errors (k=%d)', e, bc.k);
    end
    fprintf('BCH(%d,%d): t = %d, rate R = %.3f. Round trip and correction of 1..%d errors verified.\n', ...
            n, bc.k, bc.t, bc.k/n, bc.t);
end
fprintf('\n');

%% Monte-Carlo simulation
ber = nan(nC, numel(EbN0_dB));
nbt = nan(nC, numel(EbN0_dB));            % information bits simulated per point
for c = 1:nC
    bc = codes{c};  k = bc.k;  R = k/n;
    for i = 1:numel(EbN0_dB)
        nErr = 0; nBits = 0;
        while nErr < minErrors && nBits < maxBits
            bits = generate_bits(k*nCw);                          % information bits
            cw   = bch_encode(bits, bc);                          % coded bits (n*nCw)
            if strcmp(cfg(c).mod, '16qam')
                s  = mapper_16qam(cw);
                rx = s + awgn_noise(numel(s), EbN0_dB(i) + 10*log10(R));
                rb = demapper_16qam(rx, numel(cw));
            else
                s  = mapper_qpsk_gray(cw);
                rx = s + awgn_noise(numel(s), EbN0_dB(i) + 10*log10(R));
                rb = demapper_qpsk_gray(rx, numel(cw));
            end
            dec   = bch_decode(rb, bc);
            nErr  = nErr  + sum(bits ~= dec);
            nBits = nBits + numel(bits);
        end
        ber(c, i) = nErr / nBits;  nbt(c, i) = nBits;
        fprintf('%-22s Eb/N0 = %4.1f dB | BER = %.3e | info bits = %.1e | errors = %d\n', ...
                cfg(c).name, EbN0_dB(i), ber(c, i), nBits, nErr);
        if nErr == 0, break; end          % past the waterfall: remaining points would be 0 too
    end
end
fprintf('\n');

%% Theory
Q     = @(x) 0.5*erfc(x/sqrt(2));
th_unc16  = @(gdB) (3/8)*erfc(sqrt(0.4*10.^(gdB/10)));         % uncoded 16-QAM (Gray)
th_uncQ   = @(gdB) Q(sqrt(2*10.^(gdB/10)));                     % uncoded QPSK
% Coded: bounded-distance decoding approximation (Proakis):
%   Pb ~ (1/n) * sum_{j>t} (j+t) C(n,j) p^j (1-p)^(n-j),   p = raw coded-bit error rate,
%   p = BER of the uncoded modulation at Ec/N0 = R*Eb/N0.
th_cod = @(gdB, bc, rawf) bch_ber_approx(rawf(gdB + 10*log10(bc.k/n)), n, bc.t);
fine  = 0:0.02:12;                % plotted theory curves
fineN = 0:0.02:20;                % grid for the numbers below (uncoded 16-QAM needs ~14 dB)
thCurve = cell(1, nC);
thCurve{1} = th_cod(fine, codes{1}, th_unc16);
thCurve{2} = th_cod(fine, codes{2}, th_uncQ);
thCurve{3} = th_cod(fine, codes{3}, th_uncQ);

%% Plot
col = {[0.80 0.10 0.10], [0.10 0.35 0.80], [0.05 0.60 0.30]};
mk  = {'o', 's', '^'};
fig = figure('Visible', 'off', 'Position', [100 100 850 620]);
for c = 1:nC
    semilogy(EbN0_dB, nanmask(ber(c,:)), [mk{c} '-'], 'Color', col{c}, 'LineWidth', 1.5, ...
             'MarkerFaceColor', col{c}, 'DisplayName', [cfg(c).name ' (sim)']); hold on;
end
for c = 1:nC
    semilogy(fine, thCurve{c}, '--', 'Color', col{c}, 'LineWidth', 1.0, ...
             'DisplayName', [cfg(c).name ' (approx. theory)']);
end
semilogy(fine, th_unc16(fine), ':', 'Color', [0.35 0.35 0.35], 'LineWidth', 1.4, ...
         'DisplayName', 'Uncoded 16-QAM (theory)');
semilogy(fine, th_uncQ(fine),  '-.', 'Color', [0.35 0.35 0.35], 'LineWidth', 1.2, ...
         'DisplayName', 'Uncoded QPSK (theory)');
grid on; xlabel('E_b/N_0 (dB)  [per information bit]'); ylabel('BER');
title('16-QAM with BCH(255,131) vs encoded QPSK, AWGN, hard-decision decoding');
legend('Location', 'southwest');
axis([0 EbN0_dB(end) 1e-6 1]);
imgFile = fullfile(outdir, 'BER_QAM16_BCH.png');
print(fig, imgFile, '-dpng', '-r150');
set(fig, 'Visible', 'on');
fprintf('Figure saved to: %s\n', imgFile);

%% Numbers for the comments (Eb/N0 needed for a target BER, from the simulated points)
tg   = [1e-3 1e-5];
need = nan(nC, numel(tg));
for c = 1:nC
    for q = 1:numel(tg)
        b = ber(c,:);  z = (b == 0);  b(z) = 0.5 ./ nbt(c, z);   % no error seen: use 0.5/Nbits
        need(c, q) = interp_x(b, EbN0_dB, tg(q));
    end
end
needU16 = arrayfun(@(t) interp_x(th_unc16(fineN), fineN, t), tg);
needUQ  = arrayfun(@(t) interp_x(th_uncQ(fineN),  fineN, t), tg);
spe = [4*131/n, 2*131/n, 2*247/n];                % information bits per symbol

%% Write the summary file
sumFile = fullfile(outdir, 'QAM16_BCH_summary.txt');
fid = fopen(sumFile, 'w');
fprintf(fid, '16-QAM with a (255,131) BCH code (t = 18) vs encoded QPSK, AWGN, hard-decision decoding\n');
fprintf(fid, 'Eb/N0 is per INFORMATION bit. Encoder/decoder: %s\n\n', ...
        ternary(all(cellfun(@(s) s.useTb, codes)), 'MATLAB encode/decode (bch/binary)', 'built-in BCH codec'));
fprintf(fid, 'Eb/N0(dB)');
for c = 1:nC, fprintf(fid, '  %-22s', cfg(c).name); end
fprintf(fid, '\n');
for i = 1:numel(EbN0_dB)
    fprintf(fid, '%8.1f ', EbN0_dB(i));
    for c = 1:nC, fprintf(fid, '  %-22s', sprintf('%.3e', ber(c, i))); end
    fprintf(fid, '\n');
end
fprintf(fid, '\nEb/N0 (dB) needed for a target BER (interpolated):\n');
fprintf(fid, '%-24s %10s %10s %14s\n', 'scheme', 'BER=1e-3', 'BER=1e-5', 'info bit/symbol');
for c = 1:nC
    fprintf(fid, '%-24s %10.2f %10.2f %14.2f\n', cfg(c).name, need(c,1), need(c,2), spe(c));
end
fprintf(fid, '%-24s %10.2f %10.2f %14.2f\n', 'Uncoded 16-QAM (theory)', needU16(1), needU16(2), 4);
fprintf(fid, '%-24s %10.2f %10.2f %14.2f\n', 'Uncoded QPSK (theory)',   needUQ(1),  needUQ(2),  2);

fprintf(fid, '\nComments\n--------\n');
fprintf(fid, '1) Coding gain of 16-QAM: BCH(255,131) lowers the Eb/N0 needed for BER 1e-5 from %.1f dB (uncoded) to %.1f dB, a gain of %.1f dB (%.1f dB at 1e-3). The curve is a steep waterfall: hard-decision decoding corrects up to t = 18 errors per 255-bit word, so the BER collapses once the raw coded-bit error rate drops below about t/n = 7 %%.\n', ...
        needU16(2), need(1,2), needU16(2)-need(1,2), needU16(1)-need(1,1));
fprintf(fid, '2) Same code, different modulation (16-QAM vs QPSK, both BCH(255,131)): 16-QAM carries %.2f information bits/symbol, twice QPSK (%.2f), but needs %.1f dB %s Eb/N0 at BER 1e-5 (%.1f dB at 1e-3): the usual price of a denser constellation, whose points are closer for the same Eb.\n', ...
        spe(1), spe(2), abs(need(1,2)-need(2,2)), ternary(need(1,2) >= need(2,2), 'more', 'less'), abs(need(1,1)-need(2,1)));
fprintf(fid, '3) Fair comparison at about the same data rate: QPSK + BCH(255,247) carries %.2f information bits/symbol (16-QAM + BCH(255,131): %.2f), the closest a QPSK code can come. At BER 1e-5 they need %.1f dB (QPSK) and %.1f dB (16-QAM), i.e. coded 16-QAM is %s by %.1f dB (QPSK %.1f dB vs 16-QAM %.1f dB at 1e-3). So at equal spectral efficiency the strong code does not buy 16-QAM an energy advantage over QPSK with a weak (t = 1) code: the two end up within about %.1f dB at 1e-5 (%.1f dB at 1e-3), and 16-QAM carries only %.0f %% more information per symbol while its decoder must correct t = 18 instead of t = 1 errors. Both are far better than uncoded 16-QAM (%.1f dB at 1e-5); uncoded QPSK (2 bit/symbol) needs %.1f dB.\n', ...
        spe(3), spe(1), need(3,2), need(1,2), ternary(need(1,2) < need(3,2), 'more energy-efficient', 'less energy-efficient'), abs(need(3,2)-need(1,2)), need(3,1), need(1,1), ...
        abs(need(3,2)-need(1,2)), abs(need(3,1)-need(1,1)), 100*(spe(1)/spe(3)-1), needU16(2), needUQ(2));
fprintf(fid, '4) Cost: relative to uncoded 16-QAM the code needs n/k = %.2f times more transmitted bits per information bit (%.2f instead of 4 information bits/symbol) and a t = 18 decoder. What is bought is the %.1f dB lower Eb/N0 at 1e-5 (and the very steep waterfall just above the threshold).\n', ...
        n/131, spe(1), needU16(2)-need(1,2));
fprintf(fid, '5) The dashed curves are the bounded-distance-decoding approximation (average raw bit error rate; 16-QAM bits do not all have the same error rate), so small differences from the simulation are expected, mostly near the waterfall.\n');
fclose(fid);
fprintf('Summary saved to: %s\n\n', sumFile);
type(sumFile);

%% ======================= Local functions =======================
function y = nanmask(x)
% zero errors cannot be drawn on a log axis
    y = x;  y(y == 0) = NaN;
end

function s = ternary(c, a, b)
    if c, s = a; else, s = b; end
end

function x = interp_x(ber, gdB, target)
% Eb/N0 (dB) at which the (decreasing) curve ber reaches 'target' (NaN if it never does)
    ok = ~isnan(ber) & ber > 0;
    ber = ber(ok);  gdB = gdB(ok);
    j = find(ber <= target, 1);
    if isempty(j) || j == 1, x = NaN; return; end
    x = gdB(j-1) + (log10(target) - log10(ber(j-1))) * (gdB(j) - gdB(j-1)) / (log10(ber(j)) - log10(ber(j-1)));
end

function pb = bch_ber_approx(p, n, t)
% Approximate information-bit error rate of a t-error-correcting (n,k) code with
% bounded-distance decoding: (1/n) * sum_{j=t+1..n} (j+t) * C(n,j) p^j (1-p)^(n-j)
    pb = zeros(size(p));
    j  = (t+1):n;
    lc = gammaln(n+1) - gammaln(j+1) - gammaln(n-j+1);          % log C(n,j)
    for q = 1:numel(p)
        pq = min(max(p(q), 1e-300), 1 - 1e-12);
        pb(q) = sum((j + t) .* exp(lc + j*log(pq) + (n-j)*log(1-pq))) / n;
    end
    pb = min(pb, 0.5);
end

%% ---- BCH wrapper: toolbox encode/decode or built-in codec ----
function ok = use_toolbox(n, k, t)
% true only if encode/decode 'bch/binary' exist AND behave (round trip + t errors)
    ok = false;
    if ~(exist('encode', 'file') && exist('decode', 'file')), return; end
    try
        msg = double(mod(floor((1:3*k) * 0.7071), 2));
        cw  = encode(msg(:), n, k, 'bch/binary');
        if numel(cw) ~= 3*n, return; end
        W = reshape(double(cw), n, []);
        for q = 1:3, p = randperm(n, t); W(p, q) = 1 - W(p, q); end    % t errors per word
        d = decode(W(:), n, k, 'bch/binary');
        ok = isequal(double(d(:)).', msg);
    catch
        ok = false;
    end
end

function c = bch_encode(bits, bc)
    if bc.useTb
        c = encode(bits(:), bc.n, bc.k, 'bch/binary');
    else
        U = reshape(bits, bc.k, []).';
        c = [U, mod(U * bc.P, 2)].';                % systematic: message first, parity last
    end
    c = double(c(:).');
end

function d = bch_decode(r, bc)
    if bc.useTb
        d = decode(r(:), bc.n, bc.k, 'bch/binary');
        d = double(d(:).');
        return;
    end
    n = bc.n;  t = bc.t;  tb = bc.tb;
    Rm = reshape(r, n, []).';                       % one received word per row
    nW = size(Rm, 1);
    Sb = mod(Rm * bc.B, 2);                         % syndrome bits  (nW x 8*2t)
    S  = zeros(nW, 2*t);                            % syndromes as field elements
    for j = 1:2*t
        S(:, j) = Sb(:, (j-1)*8 + (1:8)) * (2.^(0:7)).';
    end
    bad = find(any(S > 0, 2)).';
    for w = bad
        [Lam, L] = bch_bm(S(w, :), t, tb);
        if L < 1 || L > t, continue; end            % decoding failure: leave word unchanged
        e = 0:n-1;                                  % candidate error degrees
        acc = zeros(1, n);
        for i = 0:L
            if Lam(i+1) ~= 0
                idx = mod(tb.lg(Lam(i+1)+1) - e*i, 255);
                acc = bitxor(acc, tb.ex(idx+1));
            end
        end
        rts = find(acc == 0) - 1;                   % error degrees
        if numel(rts) ~= L, continue; end           % wrong root count: failure
        pos = n - rts;                              % vector position of every error
        Rm(w, pos) = 1 - Rm(w, pos);
    end
    d = reshape(Rm(:, 1:bc.k).', 1, []);
end

function [Lam, L] = bch_bm(S, t, tb)
% Berlekamp-Massey over GF(256). S(1..2t) = syndromes. Lam(i+1) = coefficient of x^i.
    Lam = zeros(1, 2*t+2);  Lam(1) = 1;
    B   = zeros(1, 2*t+2);  B(1)   = 1;
    L = 0;  m = 1;  b = 1;
    for nn = 1:2*t
        d = S(nn);
        if L > 0
            d = gf_xor_reduce([d, gf_mulv(Lam(2:L+1), S(nn-1:-1:nn-L), tb)]);
        end
        if d == 0
            m = m + 1;
        else
            Tm   = Lam;
            coef = gf_mulv(d, gf_inv(b, tb), tb);
            idx  = (m+1):numel(Lam);
            Lam(idx) = bitxor(Lam(idx), gf_mulv(coef*ones(1, numel(idx)), B(1:numel(idx)), tb));
            if 2*L <= nn - 1
                L = nn - L;  B = Tm;  b = d;  m = 1;
            else
                m = m + 1;
            end
        end
    end
end

function c = gf_mulv(a, b, tb)
    c = zeros(size(a));
    if isscalar(a) && ~isscalar(b), a = a*ones(size(b)); c = zeros(size(b)); end
    nz = (a ~= 0) & (b ~= 0);
    c(nz) = tb.ex(tb.lg(a(nz)+1) + tb.lg(b(nz)+1) + 1);
end

function y = gf_inv(a, tb)
    y = tb.ex(255 - tb.lg(a+1) + 1);
end

function r = gf_xor_reduce(v)
    v = v(:);
    bits = bitget(repmat(v, 1, 8), repmat(1:8, numel(v), 1));
    r = sum(mod(sum(bits, 1), 2) .* 2.^(0:7));
end

function tb = gf_tables()
% GF(2^8), primitive polynomial x^8+x^4+x^3+x^2+1 (285), the MATLAB default
    ex = zeros(1, 510);  lg = zeros(1, 256);  x = 1;
    for i = 0:254
        ex(i+1) = x;  lg(x+1) = i;
        x = bitshift(x, 1);
        if x >= 256, x = bitxor(x, 285); end
    end
    ex(256:510) = ex(1:255);
    tb.ex = ex;  tb.lg = lg;
end

function bc = bch_setup(n, k)
% Systematic narrow-sense binary BCH(n,k), n = 255. Builds the generator polynomial,
% the parity matrix P (k x (n-k)) and the syndrome matrix B (n x 8*2t).
    tb = gf_tables();
    covered = false(1, n);
    g = 1;                                          % generator, coefficients high -> low
    degAt = zeros(1, 80);  gAt = cell(1, 80);
    for tt = 1:80
        for i = (2*tt-1):(2*tt)
            if covered(i), continue; end
            e = i;  coset = [];
            while ~any(coset == e)
                coset(end+1) = e;                   %#ok<AGROW>
                e = mod(2*e, n);
            end
            covered(coset) = true;
            mp = 1;                                  % minimal polynomial prod (x + alpha^e)
            for ee = coset
                a  = tb.ex(mod(ee, 255) + 1);
                mp = bitxor([mp, 0], [0, gf_mulv(mp, a*ones(size(mp)), tb)]);
            end
            assert(all(mp <= 1), 'Minimal polynomial is not binary');
            g = mod(conv(g, mp), 2);
        end
        degAt(tt) = numel(g) - 1;  gAt{tt} = g;
    end
    t = find(degAt == n - k, 1, 'last');
    if isempty(t), error('No binary BCH code with (n,k) = (%d,%d).', n, k); end
    g = gAt{t};
    m = n - k;
    % parity of every message bit: x^(m+j) mod g
    rr = g(2:end);                                  % x^m mod g
    P = zeros(k, m);
    for j = 0:k-1
        P(k-j, :) = rr;                             % message bit k-j has degree j
        top = rr(1);
        rr = [rr(2:end), 0];
        if top, rr = mod(rr + g(2:end), 2); end
    end
    % syndrome matrix: bit p of the word has degree n-p
    B = zeros(n, 8*2*t);
    for j = 1:2*t
        for p = 1:n
            v = tb.ex(mod(j*(n-p), 255) + 1);
            B(p, (j-1)*8 + (1:8)) = bitget(v, 1:8);
        end
    end
    bc = struct('n', n, 'k', k, 't', t, 'g', g, 'P', P, 'B', B, 'tb', tb, 'useTb', false);
end
