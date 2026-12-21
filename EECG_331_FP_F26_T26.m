function main(parts, stopOnError)
%MAIN  Runs the whole project: Single Carrier / Rayleigh / OFDM / Coded modulation.
%
%   main                 runs all four parts, one after the other
%   main(2)              runs Part 2 only
%   main([1 3])          runs Parts 1 and 3
%   main(1:4, true)      stops at the first script that fails
%
% THIS IS A SINGLE, SELF-CONTAINED FILE. It needs no other project file: every
% function of the project (Common/, modulators, demodulators, BFSK_special,
% OFDM/Common, ...) and every part script is included below, copied unchanged
% except for the points listed under "What was changed".
%
%   Part 1 : Single carrier over AWGN       -> part1_single_carrier
%   Part 2 : Rayleigh flat fading           -> part2_bpsk_rayleigh, part2_qpsk_rayleigh,
%                                              part2_qam16_rayleigh
%   Part 3 : OFDM (4 cases per modulation)  -> part3_bpsk_ofdm, part3_qam16_ofdm
%   Part 4 : Coded modulation               -> part4_bpsk_hamming_7_4,
%                                              part4_bpsk_hamming_15_11, part4_qam16_bch
%
% Each part runs separately (its own random seed 2027, settings and output
% folder). A failure in one script does not stop the others unless
% stopOnError = true. Figures stay open; they are also saved as PNG files.
%
% Output folders (created next to this file):
%   Single_Carrier/results   RayleighFlat/results   OFDM/results   Coded_Mod/results
%
% What was changed compared with the separate project files:
%   * each part script became a function (so it cannot clear this file's
%     variables) and its "clear; clc; close all;" line was removed, which is also
%     why figures of earlier parts are no longer closed;
%   * the folder search / addpath code was replaced by proj_root() (the folder
%     of this file), because no other file has to be found any more;
%   * name clashes between helpers were resolved by renaming:
%       local ofdm_chain (BPSK_OFDM.m) -> bpsk_ofdm_chain
%       interleaver_size (deinterleaver.m) -> deinterleaver_size
%       interp_x (QAM16_BCH.m) -> bch_interp_x
%     and identical helpers shared by several scripts (nanmask, ternary,
%     ham_*, hamming_ber_exact) are defined only once.
%   * OFDM/QAM16/QAM16_OFDM.m contained six unresolved Git merge-conflict
%     blocks (<<<<<<< HEAD ... >>>>>>> origin/main) and could not run. They were
%     resolved by keeping the origin/main side: five-OFDM-symbol repetition coding
%     with ofdm_rep_encoder/ofdm_rep_decoder, the same scheme BPSK_OFDM.m and
%     OFDM/Common/ofdm_chain.m use. The old HEAD side (repetition inside a single
%     OFDM symbol) and its result comments were dropped.
%   Simulation parameters and algorithms are NOT changed.
%
% Requirements: MATLAB R2016b or newer (local functions in one file).
% Part 1 uses exportgraphics (R2020a or newer) to save its figures.

    if nargin < 1 || isempty(parts), parts = 1:4; end
    if nargin < 2 || isempty(stopOnError), stopOnError = false; end
    project_main(parts, stopOnError);   % the driver is at the END of this file
end



%==============================================================================
%  SHARED FUNCTIONS (Common/)
%==============================================================================


% ---- file: Common/awgn_noise.m ----
function n = awgn_noise(len, EbN0_dB)
% Complex AWGN for Eb = 1. Variance N0/2 per dimension.
    N0 = 1 / 10^(EbN0_dB/10);
    n  = sqrt(N0/2) * (randn(1,len) + 1j*randn(1,len));
end


% ---- file: Common/calculate_ber.m ----
function ber = calculate_ber(bits, bits_hat)
    ber = sum(bits(:) ~= bits_hat(:)) / numel(bits);
end


% ---- file: Common/generate_bits.m ----
function bits = generate_bits(N)
    bits = randi([0 1], 1, N);
end


% ---- file: Common/plot_ber.m ----
function plot_ber(EbN0_dB, ber_sim, scheme, style)
% Adds the simulated curve and the theoretical curve to the current figure.
    if nargin < 4, style = 'o-'; end
    semilogy(EbN0_dB, ber_sim, style, 'LineWidth', 1.3, ...
             'DisplayName', [upper(scheme) ' (sim)']); hold on;
    semilogy(EbN0_dB, theoretical_ber(scheme, EbN0_dB), '--', ...
             'LineWidth', 1.2, 'DisplayName', [upper(scheme) ' (theory)']);
    grid on; xlabel('E_b/N_0 (dB)'); ylabel('BER'); ylim([1e-5 1]);
    legend('Location','southwest');
end


% ---- file: Common/theoretical_ber.m ----

function ber = theoretical_ber(scheme, EbN0_dB)

    g = 10.^(EbN0_dB/10);
    Q = @(x) 0.5*erfc(x/sqrt(2));

    switch lower(scheme)

        case {'bpsk','qpsk','qpsk_gray'}
            ber = Q(sqrt(2*g));

        case 'qpsk_non_gray'
            p = Q(sqrt(2*g));
            ber = 1.5*p - p.^2;

        case 'bfsk'
            ber = Q(sqrt(g));

        case '8psk'
            ber = (2/3)*Q(sqrt(6*g)*sin(pi/8));

        case '16qam'
            ber = (3/8)*erfc(sqrt(0.4*g));

        otherwise
            error('Unknown modulation scheme: %s', scheme);
    end
end



%==============================================================================
%  PART 1 - SINGLE CARRIER OVER AWGN   (Single_Carrier/)
%==============================================================================


%% ---- Part 1 entry (was Single_Carrier/main_part1.m) ----

% ---- file: Single_Carrier/main_part1.m ----
function part1_single_carrier()
    %% main_Part1.m  

    %% Paths  (single-file version: every output folder is created next to this file)
    root = fullfile(proj_root(), 'Single_Carrier');

    %% Simulation parameters
    rng(2027,'twister');
    Nbits     = 1000008;      
    EbN0_dB   = 0:1:12;
    minErrors = 200;                     % keep adding blocks until this many errors are counted       
    maxBlocks = 20;                      % cap: 20 blocks = ~2e7 bits per Eb/N0 point

    resultsDir = fullfile(root,'results');
    if ~exist(resultsDir,'dir'), mkdir(resultsDir); end

    %% ---------------- Simulations ----------------
    BER_bpsk  = run_ber(@mapper_bpsk,           @demapper_bpsk,           EbN0_dB,Nbits,minErrors,maxBlocks);
    BER_qpsk2 = run_ber(@mapper_qpsk_gray,      @demapper_qpsk_gray,      EbN0_dB,Nbits,minErrors,maxBlocks);
    BER_qpsk3 = run_ber(@mapper_qpsk_non_gray,  @demapper_qpsk_non_gray,  EbN0_dB,Nbits,minErrors,maxBlocks);
    BER_8psk  = run_ber(@mapper_8psk,           @demapper_8psk,           EbN0_dB,Nbits,minErrors,maxBlocks);
    BER_16qam = run_ber(@mapper_16qam,          @demapper_16qam,          EbN0_dB,Nbits,minErrors,maxBlocks);
    BER_bfsk  = run_ber(@mapper_bfsk,           @demapper_bfsk,           EbN0_dB,Nbits,minErrors,maxBlocks);

    %% ---------------- Individual figures ----------------
    plot_single(EbN0_dB, BER_bpsk,  'bpsk',          'bo-', 'BER of BPSK over AWGN',                 'BER_BPSK',           resultsDir);
    plot_single(EbN0_dB, BER_qpsk2, 'qpsk_gray',     'bo-', 'BER of QPSK (Gray mapping, Fig. 2)',    'BER_QPSK_Gray',      resultsDir);
    plot_single(EbN0_dB, BER_qpsk3, 'qpsk_non_gray', 'rs-', 'BER of QPSK (Non-Gray mapping, Fig. 3)','BER_QPSK_NonGray',   resultsDir);
    plot_single(EbN0_dB, BER_8psk,  '8psk',          'm^-', 'BER of 8PSK over AWGN',                 'BER_8PSK',           resultsDir);
    plot_single(EbN0_dB, BER_16qam, '16qam',         'kd-', 'BER of 16QAM over AWGN',                'BER_16QAM',          resultsDir);
    plot_single(EbN0_dB, BER_bfsk,  'bfsk',          'gs-', 'BER of Coherent Orthogonal BFSK over AWGN','BER_BFSK',       resultsDir);

    %% ---------------- QPSK comparison (Gray vs Non-Gray) ----------------
    fig = figure; hold on; grid on;
    semilogy(EbN0_dB, BER_qpsk2, 'bo-', 'LineWidth',1.5,'MarkerSize',6);
    semilogy(EbN0_dB, BER_qpsk3, 'rs-', 'LineWidth',1.5,'MarkerSize',6);
    semilogy(EbN0_dB, theoretical_ber('qpsk_gray',EbN0_dB),     'b--','LineWidth',1.5);
    semilogy(EbN0_dB, theoretical_ber('qpsk_non_gray',EbN0_dB), 'r--','LineWidth',1.5);
    set(gca,'YScale','log'); ylim([1e-6 1]); xlim([0 12]);
    xlabel('E_b/N_0 (dB)'); ylabel('Bit Error Rate (BER)');
    title('QPSK Gray vs Non-Gray Encoding');
    legend('Gray (sim)','Non-Gray (sim)','Gray (theory)','Non-Gray (theory)','Location','southwest');
    save_fig(fig, fullfile(resultsDir,'BER_QPSK_comparison.png'));

    %% ---------------- Combined four-scheme figure ----------------
    fig = figure; hold on; grid on;
    plot_ber(EbN0_dB,BER_bpsk, 'bpsk', 'bo-');
    plot_ber(EbN0_dB,BER_qpsk2,'qpsk', 'rs-');
    plot_ber(EbN0_dB,BER_8psk, '8psk', 'm^-');
    plot_ber(EbN0_dB,BER_16qam,'16qam','kd-');
    set(gca,'YScale','log'); ylim([1e-6 1]); xlim([0 12]);
    xlabel('E_b/N_0 (dB)'); ylabel('BER');
    title('BER of BPSK, QPSK, 8PSK and 16QAM over AWGN');
    save_fig(fig, fullfile(resultsDir,'BER_all_schemes.png'));

    %% ---------------- Extra: BFSK vs BPSK (shows the 3 dB gap) ----------------
    fig = figure; hold on; grid on;
    plot_ber(EbN0_dB,BER_bpsk,'bpsk','bo-');
    plot_ber(EbN0_dB,BER_bfsk,'bfsk','gs-');
    set(gca,'YScale','log'); ylim([1e-6 1]); xlim([0 12]);
    xlabel('E_b/N_0 (dB)'); ylabel('BER');
    title('BFSK vs BPSK over AWGN');
    save_fig(fig, fullfile(resultsDir,'BER_BFSK_vs_BPSK.png'));

    %% ---------------- BFSK PSD ----------------
    psd_bfsk();
end

%% ======================= Local functions =======================

function ber = run_ber(mapfun, demapfun, EbN0_dB, Nbits, minErr, maxBlocks)
    ber = zeros(size(EbN0_dB));
    for k = 1:numel(EbN0_dB)
        errs = 0; tot = 0; blk = 0;
        while errs < minErr && blk < maxBlocks
            bits     = generate_bits(Nbits);
            s        = mapfun(bits);
            r        = s + awgn_noise(numel(s),EbN0_dB(k));
            bits_hat = demapfun(r);
            errs = errs + round(calculate_ber(bits,bits_hat)*numel(bits));
            tot  = tot  + numel(bits);
            blk  = blk + 1;
        end
        ber(k) = errs/tot;      
    end
end

function plot_single(EbN0_dB, BER, key, style, ttl, fname, outDir)
    fig = figure; hold on; grid on;
    semilogy(EbN0_dB, BER, style, 'LineWidth',1.5,'MarkerSize',6);
    semilogy(EbN0_dB, theoretical_ber(key,EbN0_dB), 'k--','LineWidth',1.5);
    set(gca,'YScale','log'); ylim([1e-6 1]); xlim([0 12]);
    xlabel('E_b/N_0 (dB)'); ylabel('BER'); title(ttl);
    legend('Simulation','Theory','Location','southwest');
    save_fig(fig, fullfile(outDir,[fname '.png']));
end

function save_fig(fig, path)
    try, theme(fig,'light'); catch, set(fig,'Color','w'); end   % light theme for the report
    drawnow;
    exportgraphics(fig, path, 'Resolution',200);
end



%% ---- modulators ----

% ---- file: Single_Carrier/modulators/mapper_bpsk.m ----
function symbols = mapper_bpsk(bits)
% BPSK mapper (Eb = 1): bit 0 -> -1, bit 1 -> +1
    symbols = 2*bits - 1;
end


% ---- file: Single_Carrier/modulators/mapper_qpsk_gray.m ----
function [symbols, nPad] = mapper_qpsk_gray(bits)
% MAPPER_QPSK_gray  Gray-mapped QPSK (project spec, Figure 2), baseband.
%
%   [symbols, nPad] = mapper_qpsk_gray(bits)
%
%   bits    : vector of 0/1, any orientation, any length.
%   symbols : 1 x Nsym complex row vector, Nsym = ceil(numel(bits)/2).
%   nPad    : number of zero bits appended so the length is a multiple of 2.
%             Pass the original bit count to the demapper to drop them again.
%
%   Constellation (b0 b1), from Figure 2:
%        01 (-1,+1)   |   11 (+1,+1)
%        -------------+-------------
%        00 (-1,-1)   |   10 (+1,-1)
%   b0 selects the sign of I, b1 the sign of Q  ->  Gray mapping.
%
%   Normalisation: |s|^2 = 2 for every point, so Es = 2 and
%   Eb = Es/2 = 1, which is what Common/awgn_noise.m assumes.
    k = 2;
    bits = bits(:).';
    if any(bits ~= 0 & bits ~= 1)
        error('mapper_qpsk_gray:badInput', 'bits must contain only 0 and 1.');
    end
    nPad = mod(-numel(bits), k);
    bits = [bits, zeros(1, nPad)];
    b = double(reshape(bits, k, []));
    symbols = (2*b(1,:) - 1) + 1j*(2*b(2,:) - 1);
end


% ---- file: Single_Carrier/modulators/mapper_qpsk_non_gray.m ----
function [symbols, nPad] = mapper_qpsk_non_gray(bits)
% MAPPER_QPSK_non_gray  Non-Gray QPSK (project spec, Figure 3), baseband.
%
%   [symbols, nPad] = mapper_qpsk_non_gray(bits)
%
%   Same interface and normalisation (Es = 2, Eb = 1) as mapper_qpsk_fig2.
%
%   Constellation (b0 b1), from Figure 3:
%        01 (-1,+1)   |   10 (+1,+1)
%        -------------+-------------
%        00 (-1,-1)   |   11 (+1,-1)
%   Vertical neighbours (01-00, 10-11) differ in ONE bit, but horizontal
%   neighbours (01-10, 00-11) differ in TWO bits -> not a Gray mapping.
%
%   Closed form:  I = sign(b0),   Q = sign(b0 XOR b1)
%   (check: 01 -> I-, Q+ ; 10 -> I+, Q+ ; 00 -> I-, Q- ; 11 -> I+, Q-).
    k = 2;
    bits = bits(:).';
    if any(bits ~= 0 & bits ~= 1)
        error('mapper_qpsk_non_gray:badInput', 'bits must contain only 0 and 1.');
    end
    nPad = mod(-numel(bits), k);
    bits = [bits, zeros(1, nPad)];
    b = double(reshape(bits, k, []));
    qbit = double(xor(b(1,:) > 0, b(2,:) > 0));
    symbols = (2*b(1,:) - 1) + 1j*(2*qbit - 1);
end


% ---- file: Single_Carrier/modulators/mapper_8psk.m ----
function symbols = mapper_8psk(bits)

    % Convert input to a row vector
    bits = double(bits(:).');

    % Validate binary input
    if any(bits ~= 0 & bits ~= 1)
        error('Input must contain binary bits.');
    end

    % Check that bit count is divisible by 3
    if mod(numel(bits),3) ~= 0
        error('8PSK requires a multiple of 3 bits.');
    end

    % Gray mapping: angle index -> decimal bit value
    k2val = [0 1 3 2 6 7 5 4];

    % Reverse mapping: decimal bit value -> angle index
    val2k = zeros(1,8);
    val2k(k2val + 1) = 0:7;

    % Group every 3 bits
    b = reshape(bits,3,[]);

    % Convert binary groups to decimal
    val = 4*b(1,:) + 2*b(2,:) + b(3,:);

    % Find corresponding constellation index
    k = val2k(val + 1);

    % Generate 8PSK symbols (Eb = 1)
    symbols = sqrt(3) * exp(1j*pi*k/4);

end


% ---- file: Single_Carrier/modulators/mapper_16qam.m ----
function [symbols, nPad] = mapper_16qam(bits)
% MAPPER_16QAM  Gray-mapped 16-QAM (project spec, Figure 2), baseband.
%
%   [symbols, nPad] = mapper_16qam(bits)
%
%   bits    : vector of 0/1, any orientation, any length.
%   symbols : 1 x Nsym complex row vector, Nsym = ceil(numel(bits)/4).
%   nPad    : zero bits appended to reach a multiple of 4.
%
%   Bit order b0 b1 b2 b3 (Figure 2):
%     b0 b1 -> I level,  b2 b3 -> Q level, with the SAME 2-bit Gray rule
%         00 -> -3,  01 -> -1,  11 -> +1,  10 -> +3
%     (figure: I columns left->right 00,01,11,10;
%              Q rows top->bottom 10,11,01,00, i.e. bottom->top 00,01,11,10).
%
%   Normalisation (Eb = 1 as required by Common/awgn_noise.m):
%     unscaled levels {+-1,+-3}: E|I|^2 = (1+9)/2 = 5 per axis, Es = 10.
%     Need Es = k*Eb = 4  ->  scale a = sqrt(4/10) = sqrt(0.4) ~ 0.6325,
%     so the per-axis levels are +-a and +-3a (= +-0.632, +-1.897).
%     (Note: +-1/sqrt(5), +-3/sqrt(5) would give Es = 2, i.e. Eb = 1/2.)
    k = 4;
    bits = bits(:).';
    if any(bits ~= 0 & bits ~= 1)
        error('mapper_16qam:badInput', 'bits must contain only 0 and 1.');
    end
    nPad = mod(-numel(bits), k);
    bits = [bits, zeros(1, nPad)];
    b = double(reshape(bits, k, []));
    lut = [-3, -1, 3, 1];                 % index = 2*bMSB + bLSB + 1
    a   = sqrt(0.4);
    symbols = a * (lut(2*b(1,:) + b(2,:) + 1) + 1j*lut(2*b(3,:) + b(4,:) + 1));
end


% ---- file: Single_Carrier/modulators/mapper_bfsk.m ----
function s = mapper_bfsk(bits)
% bit0 -> 1 (phi1), bit1 -> j (phi2), Eb = 1
    bits = bits(:).';
    s = (1 - bits) + 1j*bits;
end



%% ---- demodulators ----

% ---- file: Single_Carrier/demodulators/demapper_bpsk.m ----
function bits_hat = demapper_bpsk(rx)
% Hard decision, threshold = 0 on the real part
    bits_hat = double(real(rx) > 0);
end


% ---- file: Single_Carrier/demodulators/demapper_qpsk_gray.m ----
function bits = demapper_qpsk_gray(r, nBits)
% DEMAPPER_QPSK_FIG2  Hard-decision (minimum-distance) demapper, Figure 2 QPSK.
%
%   bits = demapper_qpsk_fig2(r)          -> 1 x 2*numel(r) bits
%   bits = demapper_qpsk_fig2(r, nBits)   -> first nBits bits (drops mapper padding)
%
%   For this constellation the minimum-distance decision regions are the four
%   quadrants, so the decision is a sign test on I and Q (vectorised, no loops):
%        b0 = (Re r > 0),   b1 = (Im r > 0).
%   (A tie, exactly 0, is decided as bit 0.)
    r = r(:).';
    bits = zeros(2, numel(r));
    bits(1,:) = real(r) > 0;
    bits(2,:) = imag(r) > 0;
    bits = bits(:).';
    if nargin >= 2 && ~isempty(nBits)
        if nBits > numel(bits)
            error('demapper_qpsk_fig2:nBits', 'nBits exceeds the available bits.');
        end
        bits = bits(1:nBits);
    end
end


% ---- file: Single_Carrier/demodulators/demapper_qpsk_non_gray.m ----
function bits = demapper_qpsk_non_gray(r, nBits)
% DEMAPPER_QPSK_FIG3  Hard-decision (minimum-distance) demapper, Figure 3 QPSK.
%
%   bits = demapper_qpsk_fig3(r)          -> 1 x 2*numel(r) bits
%   bits = demapper_qpsk_fig3(r, nBits)   -> first nBits bits (drops mapper padding)
%
%   Decision regions are still the four quadrants (same points as Figure 2),
%   so slice I and Q by sign and invert the labelling of mapper_qpsk_fig3:
%        sI = (Re r > 0),  sQ = (Im r > 0)
%        b0 = sI,          b1 = sI XOR sQ        (since Q = sign(b0 XOR b1)).
    r = r(:).';
    sI = real(r) > 0;
    sQ = imag(r) > 0;
    bits = zeros(2, numel(r));
    bits(1,:) = sI;
    bits(2,:) = xor(sI, sQ);
    bits = bits(:).';
    if nargin >= 2 && ~isempty(nBits)
        if nBits > numel(bits)
            error('demapper_qpsk_fig3:nBits', 'nBits exceeds the available bits.');
        end
        bits = bits(1:nBits);
    end
end


% ---- file: Single_Carrier/demodulators/demapper_8psk.m ----
function bits_hat = demapper_8psk(rx)
% Minimum-distance decision = nearest of 8 phases
    k2val = [0 1 3 2 6 7 5 4];
    ang = mod(angle(rx), 2*pi);
    k   = mod(round(ang/(pi/4)), 8);
    val = k2val(k + 1);

    b = [bitget(val,3); bitget(val,2); bitget(val,1)];   % MSB first
    bits_hat = reshape(b, 1, []);
end


% ---- file: Single_Carrier/demodulators/demapper_16qam.m ----
function bits = demapper_16qam(r, nBits)
% DEMAPPER_16QAM  Hard-decision (minimum-distance) demapper for 16-QAM.
%
%   bits = demapper_16qam(r)          -> 1 x 4*numel(r) bits (b0 b1 b2 b3 per symbol)
%   bits = demapper_16qam(r, nBits)   -> first nBits bits (drops mapper padding)
%
%   The constellation is a product of two 4-PAM axes, so the minimum-distance
%   decision is separable: slice each axis at 0 and +-2 (in units of a, where
%   a = sqrt(0.4) is the spacing/2 set in mapper_16qam). With x = Re(r)/a:
%        level  -3   -1   +1   +3        <-> bits  00  01  11  10
%        region x<-2  -2..0  0..2  x>2
%        first bit  = (x > 0)            (sign)
%        second bit = (|x| < 2)          (inner level)
%   The same rule is applied to y = Im(r)/a for b2 b3. Fully vectorised.
    a = sqrt(0.4);
    r = r(:).';
    x = real(r) / a;
    y = imag(r) / a;
    bits = zeros(4, numel(r));
    bits(1,:) = x > 0;
    bits(2,:) = abs(x) < 2;
    bits(3,:) = y > 0;
    bits(4,:) = abs(y) < 2;
    bits = bits(:).';
    if nargin >= 2 && ~isempty(nBits)
        if nBits > numel(bits)
            error('demapper_16qam:nBits', 'nBits exceeds the available bits.');
        end
        bits = bits(1:nBits);
    end
end


% ---- file: Single_Carrier/demodulators/demapper_bfsk.m ----
function bits_hat = demapper_bfsk(r)
% r : received complex samples (r1 + j*r2)
% decide bit 1 if the phi2 correlator output is larger than phi1
    bits_hat = double(imag(r(:).') > real(r(:).'));
end



%% ---- BFSK special ----

% ---- file: Single_Carrier/BFSK_special/psd_bfsk.m ----

function psd_bfsk()

    resultsDir = fullfile(proj_root(),'Single_Carrier','results');

    if ~exist(resultsDir,'dir')
        mkdir(resultsDir);
    end

    Nbits = 100008;
    Tb = 1;
    L = 32;
    fs = L/Tb;

    t = (0:L-1)'/L*Tb;

    s0 = sqrt(2/Tb)*exp(1j*2*pi*t/Tb);
    s1 = sqrt(2/Tb)*exp(1j*4*pi*t/Tb);

    bits = generate_bits(Nbits);

    x = zeros(L,Nbits);

    x(:,bits==0) = repmat(s0,1,sum(bits==0));
    x(:,bits==1) = repmat(s1,1,sum(bits==1));

    x = x(:);

    % Welch method
    W = 2048;
    overlap = 1024;
    nfft = 4096;

    if exist('pwelch','file') == 2 && ...
       exist('hamming','file') == 2

        [P,f] = pwelch(x,hamming(W),overlap,...
                       nfft,fs,'centered');

    else

        % Toolbox-independent Welch fallback

        win = 0.54 - 0.46*cos( ...
            2*pi*(0:W-1)'/(W-1));

        starts = 1:(W-overlap):(numel(x)-W+1);

        P = zeros(nfft,1);

        for m = 1:numel(starts)

            segment = x(starts(m):starts(m)+W-1);

            X = fftshift(fft(segment.*win,nfft));

            P = P + abs(X).^2/(fs*sum(win.^2));

        end

        P = P/numel(starts);

        f = (-nfft/2:nfft/2-1)'*fs/nfft;

    end

    figure;

    plot(f*Tb,10*log10(P/max(P)),'LineWidth',1.3);

    grid on;

    xlabel('Frequency x T_b');
    ylabel('Normalized PSD (dB)');
    title('PSD of baseband-equivalent BFSK');

    xlim([-4 8]);
    ylim([-60 5]);

saveas(gcf, fullfile(resultsDir,'PSD_BFSK.png'));

end


% ---- file: Single_Carrier/BFSK_special/BB_exp.m ----

function [sBB,t,fc] = BB_exp(Eb,Tb,nc,L)

    fc = nc/Tb;

    t = (0:L-1)/L*Tb;

    s1 = sqrt(2*Eb/Tb)*exp(1j*2*pi*t/Tb);
    s2 = sqrt(2*Eb/Tb)*exp(1j*4*pi*t/Tb);

    sBB = [s1; s2];

end


% ---- file: Single_Carrier/BFSK_special/basis_funs.m ----

function [phi,t] = basis_funs(nc,Tb,L)

    t = (0:L-1)/L*Tb;

    f1 = (nc+1)/Tb;
    f2 = (nc+2)/Tb;

    phi1 = sqrt(2/Tb)*cos(2*pi*f1*t);
    phi2 = sqrt(2/Tb)*cos(2*pi*f2*t);

    phi = [phi1; phi2];

end



%==============================================================================
%  PART 2 - RAYLEIGH FLAT FADING   (RayleighFlat/Channel/)
%==============================================================================


% ---- file: RayleighFlat/Channel/BPSK_Rayleigh.m ----
function part2_bpsk_rayleigh()
    %% BPSK_Rayleigh.m  -  Part 2 (BPSK)
    % BER of BPSK over a Rayleigh flat-fading channel with perfect channel
    % knowledge and zero-forcing equalisation.
    %
    %   y = h*x + n      h ~ CN(0,1) (E|h|^2 = 1), one h per symbol (fast fading)
    %   x_hat = y ./ h   ->  hard decision with demapper_bpsk
    %
    % Conventions (same as Part 1): Eb = 1, BPSK symbols are +-1 (Es = Eb = 1),
    % N0 = 1/(Eb/N0). awgn_noise() uses variance N0/2 per dimension.


    %% Paths  (single-file version: every output folder is created next to this file)
    root = proj_root();
    outdir = fullfile(root, 'RayleighFlat', 'results');
    if ~exist(outdir, 'dir'), mkdir(outdir); end

    %% Settings
    EbN0_dB   = 0:2.5:35;          % required range 0 -> 35 dB
    blockBits = 1e6;               % bits per Monte-Carlo block
    minErrors = 1000;              % stop a point after this many bit errors ...
    maxBits   = 5e7;               % ... or after this many bits
    k         = 1;                 % bits per BPSK symbol

    if exist('OCTAVE_VERSION', 'builtin')
        randn('state', 2027); rand('state', 2027); %#ok<RAND>
    else
        rng(2027);
    end

    %% Sanity checks (no noise, no fading)
    tst  = generate_bits(4000);
    xtst = mapper_bpsk(tst);
    assert(calculate_ber(tst, demapper_bpsk(xtst)) == 0, 'Noise-free round trip failed');
    fprintf('Mean symbol energy Es = %.4f (expected 1), Eb = %.4f (expected 1)\n', ...
            mean(abs(xtst).^2), mean(abs(xtst).^2) / k);

    %% Monte-Carlo simulation
    ber_sim = zeros(size(EbN0_dB));
    for i = 1:numel(EbN0_dB)
        nErr = 0; nBits = 0;
        while nErr < minErrors && nBits < maxBits
            bits = generate_bits(blockBits);
            x    = mapper_bpsk(bits);
            N    = numel(x);

            h = (randn(1, N) + 1j*randn(1, N)) / sqrt(2);   % Rayleigh, E|h|^2 = 1
            n = awgn_noise(N, EbN0_dB(i));                  % Eb = 1, N0 = 1/(Eb/N0)
            y = h .* x + n;

            x_eq     = y ./ h;                              % zero-forcing equalisation
            bits_hat = demapper_bpsk(x_eq);                 % threshold = 0

            nErr  = nErr  + sum(bits(:) ~= bits_hat(:));
            nBits = nBits + numel(bits);
        end
        ber_sim(i) = nErr / nBits;
        fprintf('Eb/N0 = %5.1f dB | BER = %.3e | bits = %.1e | errors = %d\n', ...
                EbN0_dB(i), ber_sim(i), nBits, nErr);
    end

    %% Theory
    % BPSK over Rayleigh: averaging Q(sqrt(2 g |h|^2)) over |h|^2 ~ Exp(1) gives
    %   Pb = 0.5*(1 - sqrt(g/(1+g))),   high-SNR approx: 1/(4 Eb/N0)
    ray_bpsk   = @(g) 0.5 * (1 - sqrt(g ./ (1 + g)));
    g          = 10.^(EbN0_dB/10);
    ber_ray    = ray_bpsk(g);                               % Rayleigh, BPSK
    ber_awgn   = theoretical_ber('bpsk', EbN0_dB);          % AWGN reference
    ber_awgn(ber_awgn <= 0) = NaN;                          % skip underflow on log axis
    ber_approx = 1 ./ (4*g);                                % high-SNR approximation

    %% Plot
    fig = figure('Visible', 'off', 'Position', [100 100 800 600]);
    semilogy(EbN0_dB, ber_sim,    'bo-', 'LineWidth', 1.4, 'MarkerFaceColor', 'b', ...
             'DisplayName', 'BPSK Rayleigh (simulated)'); hold on;
    semilogy(EbN0_dB, ber_ray,    'r--', 'LineWidth', 1.4, ...
             'DisplayName', 'BPSK Rayleigh (theory)');
    semilogy(EbN0_dB, ber_approx, 'm:',  'LineWidth', 1.2, ...
             'DisplayName', 'High-SNR approx. 1/(4E_b/N_0)');
    semilogy(EbN0_dB, ber_awgn,   'k-.', 'LineWidth', 1.2, ...
             'DisplayName', 'BPSK AWGN (theory)');
    grid on; xlabel('E_b/N_0 (dB)'); ylabel('BER');
    title('BPSK over Rayleigh flat fading, zero-forcing equalisation');
    legend('Location', 'southwest');
    axis([0 35 1e-6 1]);
    imgFile = fullfile(outdir, 'BER_BPSK_Rayleigh.png');
    print(fig, imgFile, '-dpng', '-r150');
    fprintf('Figure saved to: %s\n', imgFile);
    set(fig, 'Visible', 'on');                     % also show it on screen

    %% Short report
    fprintf('\n--- Summary ---\n');
    fine     = 0:0.01:50;
    ray_fine = ray_bpsk(10.^(fine/10));
    awg_fine = theoretical_ber('bpsk', fine);
    for tgt = [1e-2 1e-3 1e-4]
        iR = find(ray_fine <= tgt, 1);  iA = find(awg_fine <= tgt, 1);
        if ~isempty(iR) && ~isempty(iA)
            fprintf('BER = %.0e needs Eb/N0 = %.2f dB (Rayleigh) vs %.2f dB (AWGN): penalty %.1f dB\n', ...
                    tgt, fine(iR), fine(iA), fine(iR) - fine(iA));
        end
    end
    fprintf('Max |sim-theory|/theory over all points: %.1f %%\n', ...
            100*max(abs(ber_sim - ber_ray) ./ ber_ray));
end



% ---- file: RayleighFlat/Channel/QPSK_Rayleigh.m ----
function part2_qpsk_rayleigh()
    %% QPSK_Rayleigh.m  -  Part 2 (QPSK)
    % BER of Gray-mapped QPSK (Part 1, Figure 2) over a Rayleigh flat-fading
    % channel with perfect channel knowledge and zero-forcing equalisation.
    %
    %   y = h*x + n      h ~ CN(0,1) (E|h|^2 = 1), one h per symbol (fast fading)
    %   x_hat = y ./ h   ->  hard decision with demapper_qpsk_gray
    %
    % Conventions (same as Part 1): Eb = 1, so QPSK symbols are (+-1 +- 1j),
    % Es = 2, and N0 = 1/(Eb/N0). awgn_noise() already uses variance N0/2 per


    %% Paths  (single-file version: every output folder is created next to this file)
    root = proj_root();
    outdir = fullfile(root, 'RayleighFlat', 'results');
    if ~exist(outdir, 'dir'), mkdir(outdir); end

    %% Settings
    EbN0_dB     = 0:2.5:35;        % required range 0 -> 35 dB
    blockBits   = 1e6;             % bits per Monte-Carlo block (multiple of 2)
    minErrors   = 1000;            % stop a point after this many bit errors ...
    maxBits     = 5e7;             % ... or after this many bits
    k           = 2;               % bits per QPSK symbol
    assert(mod(blockBits, k) == 0, 'Number of bits must be a multiple of 2');

    if exist('OCTAVE_VERSION', 'builtin')
        randn('state', 2027); rand('state', 2027); %#ok<RAND>
    else
        rng(2027);
    end

    %% Sanity checks (no noise, no fading)
    tst  = generate_bits(1000);
    xtst = mapper_qpsk_gray(tst);
    assert(calculate_ber(tst, demapper_qpsk_gray(xtst)) == 0, ...
           'Noise-free round trip failed');
    fprintf('Mean symbol energy Es = %.4f (expected 2), Eb = %.4f (expected 1)\n', ...
            mean(abs(xtst).^2), mean(abs(xtst).^2) / k);

    %% Monte-Carlo simulation
    ber_sim = zeros(size(EbN0_dB));
    for i = 1:numel(EbN0_dB)
        nErr = 0; nBits = 0;
        while nErr < minErrors && nBits < maxBits
            bits = generate_bits(blockBits);
            x    = mapper_qpsk_gray(bits);
            N    = numel(x);

            h = (randn(1, N) + 1j*randn(1, N)) / sqrt(2);   % Rayleigh, E|h|^2 = 1
            n = awgn_noise(N, EbN0_dB(i));                  % Eb = 1, N0 = 1/(Eb/N0)
            y = h .* x + n;

            x_eq     = y ./ h;                              % zero-forcing equalisation
            bits_hat = demapper_qpsk_gray(x_eq);

            nErr  = nErr  + sum(bits(:) ~= bits_hat(:));
            nBits = nBits + numel(bits);
        end
        ber_sim(i) = nErr / nBits;
        fprintf('Eb/N0 = %5.1f dB | BER = %.3e | bits = %.1e | errors = %d\n', ...
                EbN0_dB(i), ber_sim(i), nBits, nErr);
    end

    %% Theory
    g          = 10.^(EbN0_dB/10);
    ber_ray    = 0.5 * (1 - sqrt(g ./ (1 + g)));            % Rayleigh, Gray QPSK
    ber_awgn   = theoretical_ber('qpsk', EbN0_dB);          % AWGN reference
    ber_awgn(ber_awgn <= 0) = NaN;                          % underflow -> skip on log axis
    ber_approx = 1 ./ (4*g);                                % high-SNR: 1/(4 Eb/N0)

    %% Plot
    fig = figure('Visible', 'off', 'Position', [100 100 800 600]);
    semilogy(EbN0_dB, ber_sim,    'bo-', 'LineWidth', 1.4, 'MarkerFaceColor', 'b', ...
             'DisplayName', 'QPSK Rayleigh (simulated)'); hold on;
    semilogy(EbN0_dB, ber_ray,    'r--', 'LineWidth', 1.4, ...
             'DisplayName', 'QPSK Rayleigh (theory)');
    semilogy(EbN0_dB, ber_approx, 'm:',  'LineWidth', 1.2, ...
             'DisplayName', 'High-SNR approx. 1/(4E_b/N_0)');
    semilogy(EbN0_dB, ber_awgn,   'k-.', 'LineWidth', 1.2, ...
             'DisplayName', 'QPSK AWGN (theory)');
    grid on; xlabel('E_b/N_0 (dB)'); ylabel('BER');
    title('QPSK (Gray) over Rayleigh flat fading, zero-forcing equalisation');
    legend('Location', 'southwest');
    axis([0 35 1e-6 1]);
    imgFile = fullfile(outdir, 'BER_QPSK_Rayleigh.png');
    print(fig, imgFile, '-dpng', '-r150');
    fprintf('Figure saved to: %s\n', imgFile);
    set(fig, 'Visible', 'on');                     % also show it on screen

    %% Short report 
    fprintf('\n--- Summary ---\n');
    fine     = 0:0.01:35;
    ray_fine = 0.5 * (1 - sqrt(10.^(fine/10) ./ (1 + 10.^(fine/10))));
    awg_fine = theoretical_ber('qpsk', fine);
    for tgt = [1e-2 1e-3 1e-4]
        iR = find(ray_fine <= tgt, 1);  iA = find(awg_fine <= tgt, 1);
        if ~isempty(iR) && ~isempty(iA)
            fprintf('BER = %.0e needs Eb/N0 = %.2f dB (Rayleigh) vs %.2f dB (AWGN): penalty %.1f dB\n', ...
                    tgt, fine(iR), fine(iA), fine(iR) - fine(iA));
        end
    end
    fprintf('Max |sim-theory|/theory over all points: %.1f %%\n', ...
            100*max(abs(ber_sim - ber_ray) ./ ber_ray));
end



% ---- file: RayleighFlat/Channel/QAM16_Rayleigh.m ----
function part2_qam16_rayleigh()
    %% 16QAM_Rayleigh.m  -  Part 2 (16-QAM)
    % BER of Gray-mapped 16-QAM (Part 1, Figure 2) over a Rayleigh flat-fading
    % channel with perfect channel knowledge and zero-forcing equalisation.
    %
    %   y = h*x + n      h ~ CN(0,1) (E|h|^2 = 1), one h per symbol (fast fading)
    %   x_hat = y ./ h   ->  hard decision with demapper_16qam
    %
    % Conventions (same as Part 1): Eb = 1, so Es = 4 (mapper levels
    % +-0.632, +-1.897), N0 = 1/(Eb/N0). awgn_noise() uses variance N0/2 per


    %% Paths  (single-file version: every output folder is created next to this file)
    root = proj_root();
    outdir = fullfile(root, 'RayleighFlat', 'results');
    if ~exist(outdir, 'dir'), mkdir(outdir); end

    %% Settings
    EbN0_dB   = 0:2.5:40;          % required range 0 -> 40 dB
    blockBits = 1e6;               % bits per Monte-Carlo block (multiple of 4)
    minErrors = 1000;              % stop a point after this many bit errors ...
    maxBits   = 5e7;               % ... or after this many bits
    k         = 4;                 % bits per 16-QAM symbol
    assert(mod(blockBits, k) == 0, 'Number of bits must be a multiple of 4');

    if exist('OCTAVE_VERSION', 'builtin')
        randn('state', 2027); rand('state', 2027); %#ok<RAND>
    else
        rng(2027);
    end

    %% Sanity checks (no noise, no fading)
    tst  = generate_bits(4000);
    xtst = mapper_16qam(tst);
    assert(calculate_ber(tst, demapper_16qam(xtst)) == 0, 'Noise-free round trip failed');
    fprintf('Mean symbol energy Es = %.4f (expected 4), Eb = %.4f (expected 1)\n', ...
            mean(abs(xtst).^2), mean(abs(xtst).^2) / k);

    %% Monte-Carlo simulation
    ber_sim = zeros(size(EbN0_dB));
    for i = 1:numel(EbN0_dB)
        nErr = 0; nBits = 0;
        while nErr < minErrors && nBits < maxBits
            bits = generate_bits(blockBits);
            x    = mapper_16qam(bits);
            N    = numel(x);

            h = (randn(1, N) + 1j*randn(1, N)) / sqrt(2);   % Rayleigh, E|h|^2 = 1
            n = awgn_noise(N, EbN0_dB(i));                  % Eb = 1, N0 = 1/(Eb/N0)
            y = h .* x + n;

            x_eq     = y ./ h;                              % zero-forcing equalisation
            bits_hat = demapper_16qam(x_eq);

            nErr  = nErr  + sum(bits(:) ~= bits_hat(:));
            nBits = nBits + numel(bits);
        end
        ber_sim(i) = nErr / nBits;
        fprintf('Eb/N0 = %5.1f dB | BER = %.3e | bits = %.1e | errors = %d\n', ...
                EbN0_dB(i), ber_sim(i), nBits, nErr);
    end

    %% Theory
    % Exact Gray 16-QAM over AWGN (per-axis 4-PAM, a^2 = 0.4 Eb):
    %   Pb = 3/4 Q(a/s) + 1/2 Q(3a/s) - 1/4 Q(5a/s),  (a/s)^2 = 0.8 Eb/N0
    % Averaging Q(sqrt(2 m g)) over |h|^2 ~ Exp(1) gives 0.5*(1 - sqrt(m g/(1+m g))),
    % with m = 0.4, 3.6, 10 for the three terms.
    rq      = @(m, g) 0.5 * (1 - sqrt(m*g ./ (1 + m*g)));
    ray16   = @(g) 0.75*rq(0.4, g) + 0.5*rq(3.6, g) - 0.25*rq(10, g);
    g          = 10.^(EbN0_dB/10);
    ber_ray    = ray16(g);                                  % Rayleigh, Gray 16-QAM
    ber_awgn   = theoretical_ber('16qam', EbN0_dB);         % AWGN reference
    ber_awgn(ber_awgn <= 0) = NaN;
    ber_approx = (0.75/0.4 + 0.5/3.6 - 0.25/10) ./ (4*g);   % high-SNR approx ~ 0.5/(Eb/N0)

    %% Plot
    fig = figure('Visible', 'off', 'Position', [100 100 800 600]);
    semilogy(EbN0_dB, ber_sim,    'bo-', 'LineWidth', 1.4, 'MarkerFaceColor', 'b', ...
             'DisplayName', '16-QAM Rayleigh (simulated)'); hold on;
    semilogy(EbN0_dB, ber_ray,    'r--', 'LineWidth', 1.4, ...
             'DisplayName', '16-QAM Rayleigh (theory)');
    semilogy(EbN0_dB, ber_approx, 'm:',  'LineWidth', 1.2, ...
             'DisplayName', 'High-SNR approx. \approx 0.5/(E_b/N_0)');
    semilogy(EbN0_dB, ber_awgn,   'k-.', 'LineWidth', 1.2, ...
             'DisplayName', '16-QAM AWGN (theory)');
    grid on; xlabel('E_b/N_0 (dB)'); ylabel('BER');
    title('16-QAM (Gray) over Rayleigh flat fading, zero-forcing equalisation');
    legend('Location', 'southwest');
    axis([0 40 1e-6 1]);
    imgFile = fullfile(outdir, 'BER_16QAM_Rayleigh.png');
    print(fig, imgFile, '-dpng', '-r150');
    fprintf('Figure saved to: %s\n', imgFile);
    set(fig, 'Visible', 'on');                     % also show it on screen

    %% Short report
    fprintf('\n--- Summary ---\n');
    fine     = 0:0.01:40;
    ray_fine = ray16(10.^(fine/10));
    awg_fine = theoretical_ber('16qam', fine);
    for tgt = [1e-2 1e-3 1e-4]
        iR = find(ray_fine <= tgt, 1);  iA = find(awg_fine <= tgt, 1);
        if ~isempty(iR) && ~isempty(iA)
            fprintf('BER = %.0e needs Eb/N0 = %.2f dB (Rayleigh) vs %.2f dB (AWGN): penalty %.1f dB\n', ...
                    tgt, fine(iR), fine(iA), fine(iR) - fine(iA));
        end
    end
    fprintf('Max |sim-theory|/theory over all points: %.1f %%\n', ...
            100*max(abs(ber_sim - ber_ray) ./ ber_ray));
end




%==============================================================================
%  PART 3 - OFDM   (OFDM/)
%==============================================================================


%% ---- OFDM common functions (OFDM/Common/) ----

% ---- file: OFDM/Common/rep_encoder.m ----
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


% ---- file: OFDM/Common/rep_decoder.m ----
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


% ---- file: OFDM/Common/ofdm_rep_encoder.m ----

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


% ---- file: OFDM/Common/ofdm_rep_decoder.m ----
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


% ---- file: OFDM/Common/interleaver.m ----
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


% ---- file: OFDM/Common/ofdm_mod.m ----
function tx = ofdm_mod(bits, modType, cpLen)
% OFDM_MOD  OFDM modulator: mapper -> 256-point IFFT -> cyclic prefix.
%   tx = ofdm_mod(bits, modType, cpLen)
%   bits    : coded/interleaved bits; length must be a multiple of
%             256 (BPSK) or 1024 (16QAM) = one OFDM symbol.
%   modType : 'BPSK' or '16QAM' (Gray, Eb = 1, from your mapper_* functions)
%   cpLen   : cyclic-prefix length in samples
%   tx      : 1 x nSym*(256+cpLen) serial time-domain signal
%
%   The IFFT is scaled by sqrt(N) (unitary), so time samples have the same
%   average power as the frequency-domain symbols and the Eb/N0 bookkeeping
%   of awgn_noise() stays valid. The cyclic prefix is NOT counted in Eb.
    N    = 256;
    bits = bits(:).';
    switch upper(strrep(modType, '-', ''))
        case 'BPSK',  k = 1; symbols = mapper_bpsk(bits);
        case '16QAM', k = 4; symbols = mapper_16qam(bits);
        otherwise, error('ofdm_mod:modType', 'Unknown modulation: %s', modType);
    end
    bitsPerOFDM = N * k;
    if mod(numel(bits), bitsPerOFDM) ~= 0
        error('ofdm_mod:length', 'Number of bits must be a multiple of %d.', bitsPerOFDM);
    end
    nSym = numel(bits) / bitsPerOFDM;

    X   = reshape(symbols, N, nSym);          % column = one OFDM symbol (subcarriers 1..N)
    x   = sqrt(N) * ifft(X, N, 1);            % 256-point IFFT of every column
    xcp = [x(end-cpLen+1:end, :); x];         % prepend last cpLen samples (cyclic prefix)
    tx  = xcp(:).';                           % serialise
end


% ---- file: OFDM/Common/ofdm_demod.m ----
function bits_hat = ofdm_demod(rx, modType, cpLen, H)
% OFDM_DEMOD  OFDM demodulator: remove CP -> 256-point FFT -> ZF equalisation -> demapper.
%   bits_hat = ofdm_demod(rx, modType, cpLen, H)
%   rx      : received serial signal, length nSym*(256+cpLen)
%   modType : 'BPSK' or '16QAM'
%   cpLen   : cyclic-prefix length
%   H       : channel frequency response, either
%               256 x nSym matrix (frequency selective, as returned by the channels),
%               1 x nSym vector  (one coefficient per OFDM symbol), or a scalar.
%   bits_hat: estimated bits, same ordering as the bits given to ofdm_mod
    N      = 256;
    symLen = N + cpLen;
    rx     = rx(:).';
    if mod(numel(rx), symLen) ~= 0
        error('ofdm_demod:length', 'Length must be a multiple of N + cpLen = %d.', symLen);
    end
    nSym = numel(rx) / symLen;

    R = reshape(rx, symLen, nSym);
    R = R(cpLen+1:end, :);                    % 1) remove cyclic prefix
    Y = fft(R, N, 1) / sqrt(N);               % 2) FFT (unitary, inverse of ofdm_mod)

    % Bring H to N x nSym
    if isscalar(H)
        H = H * ones(N, nSym);
    elseif size(H, 1) == 1 && numel(H) == nSym
        H = repmat(H, N, 1);
    elseif ~isequal(size(H), [N nSym])
        error('ofdm_demod:H', 'H must be scalar, 1 x nSym or %d x nSym.', N);
    end

    Xeq = Y ./ H;                             % 3) zero-forcing equalisation

    Xeq = Xeq(:).';                           % 4) demap (same order as the mapper)
    switch upper(strrep(modType, '-', ''))
        case 'BPSK',  bits_hat = demapper_bpsk(Xeq);
        case '16QAM', bits_hat = demapper_16qam(Xeq, 4 * numel(Xeq));
        otherwise, error('ofdm_demod:modType', 'Unknown modulation: %s', modType);
    end
end


% ---- file: OFDM/Common/flat_channel.m ----
function [rx, H] = flat_channel(tx, cpLen)
% FLAT_CHANNEL  Rayleigh flat fading: one complex coefficient per OFDM symbol.
%   [rx, H] = flat_channel(tx, cpLen)
%   h = (randn + 1j*randn)/sqrt(2),  E|h|^2 = 1. h is constant over the whole
%   OFDM symbol (including its CP) and independent from symbol to symbol.
%   rx : faded signal (no noise; add awgn_noise() afterwards)
%   H  : 256 x nSym frequency response (every column = that symbol's h)
    N      = 256;
    symLen = N + cpLen;
    tx     = tx(:).';
    nSym   = numel(tx) / symLen;
    h  = (randn(1, nSym) + 1j*randn(1, nSym)) / sqrt(2);
    T  = reshape(tx, symLen, nSym);
    rx = bsxfun(@times, T, h);                % multiply every column by its h
    rx = rx(:).';
    H  = repmat(h, N, 1);
end


% ---- file: OFDM/Common/freq_selec_channel.m ----
function [rx, H] = freq_selec_channel(tx, cpLen)
% FREQ_SELEC_CHANNEL  Frequency-selective fading: every one of the 256
% sub-channels has its own independent Rayleigh coefficient, applied in the
% frequency domain.
%   [rx, H] = freq_selec_channel(tx, cpLen)
%   H(k,s) = (randn + 1j*randn)/sqrt(2) for subcarrier k of OFDM symbol s.
%   Steps per OFDM symbol: strip CP -> FFT -> multiply by H -> IFFT -> re-add CP.
%   This is the simplified frequency-domain subcarrier-fading model explicitly
%   requested by the project. It does not construct a time-domain multipath
%   impulse response or model inter-symbol interference; the CP is retained as
%   part of the OFDM waveform but is not what creates the per-subcarrier fading..
%   rx : faded signal (no noise; add awgn_noise() afterwards)
%   H  : 256 x nSym frequency response (needed by ofdm_demod)
    N      = 256;
    symLen = N + cpLen;
    tx     = tx(:).';
    nSym   = numel(tx) / symLen;

    H = (randn(N, nSym) + 1j*randn(N, nSym)) / sqrt(2);

    T = reshape(tx, symLen, nSym);
    T = T(cpLen+1:end, :);                    % remove CP
    X = fft(T, N, 1) / sqrt(N);               % to frequency domain (unitary)
    Y = H .* X;                               % independent fading per subcarrier
    y = sqrt(N) * ifft(Y, N, 1);              % back to time domain
    y = [y(end-cpLen+1:end, :); y];           % re-add cyclic prefix
    rx = y(:).';
end


% ---- file: OFDM/Common/ofdm_chain.m ----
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


% ---- file: OFDM/Common/deinterleaver.m ----
function out = deinterleaver(bits, modType)
% DEINTERLEAVER  Inverse of interleaver(): write column by column, read row by row.
%   out = deinterleaver(bits, modType)   (same sizes as interleaver)
    [nRows, nCols] = deinterleaver_size(modType);
    blk  = nRows * nCols;
    bits = bits(:).';
    if mod(numel(bits), blk) ~= 0
        error('deinterleaver:length', 'Length must be a multiple of %d for %s.', blk, upper(modType));
    end
    nBlk = numel(bits) / blk;
    B   = reshape(bits, blk, nBlk);
    out = zeros(blk, nBlk);
    for b = 1:nBlk
        M = reshape(B(:, b), nRows, nCols);            % write COLUMN by column
        T = M.';                                       % read ROW by row
        out(:, b) = T(:);
    end
    out = out(:).';
end

function [nRows, nCols] = deinterleaver_size(modType)
    switch upper(strrep(modType, '-', ''))
        case 'BPSK',  nRows = 16; nCols = 16;
        case '16QAM', nRows = 32; nCols = 32;
        otherwise, error('deinterleaver:modType', 'Unknown modulation: %s', modType);
    end
end


% ---- file: OFDM/BPSK/BPSK_OFDM.m ----
function part3_bpsk_ofdm()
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


    %% Paths  (single-file version: every output folder is created next to this file)
    root = proj_root();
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
    [ib, ~] = bpsk_ofdm_chain(c, 5, N, cpLen, ...
     nInfoCoded, modType, 'flat', 300, true);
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
                [r, ~] = bpsk_ofdm_chain(cases(c).coded, symPerBlk, N, cpLen, nInfoCoded, ...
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
    g = 10.^(EbN0_dB/10);
    R = nInfoCoded/N;

    rayB = @(gg) 0.5*(1-sqrt(gg./(1+gg)));

    maj = @(p) 10*p.^3.*(1-p).^2 + ...
               5*p.^4.*(1-p) + p.^5;

    th_unc = rayB(g);
    th_coded = maj(rayB(g*R));

    theory = [th_unc;
              th_coded;
              th_unc;
              th_coded];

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
end

%% ======================= Local functions =======================

function [r, info] = bpsk_ofdm_chain(coded, nSym, N, cpLen, nInfoCoded, modType, chan, EbN0_dB, noiseFree)
% One block of nSym OFDM symbols through the whole chain.
%   r.tx : information bits sent,  r.rx : information bits decoded
    if coded
        nInfo = nInfoCoded * nSym;
        info_bits = generate_bits(nInfo);
        coded_bits = ofdm_rep_encoder(info_bits, 'BPSK', nSym);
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
        dec = ofdm_rep_decoder(bits_hat, 'BPSK', nSym);
    else
        dec = bits_hat;
    end
    r.tx = info_bits(:).';
    r.rx = dec(:).';
    info = r;
end


% ---- file: OFDM/QAM16/QAM16_OFDM.m ----
function part3_qam16_ofdm()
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


    %% Paths  (single-file version: every output folder is created next to this file)
    root = proj_root();
    ofdmDir = fullfile(root, 'OFDM');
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
    nTestSym = 5;

    dtst = generate_bits(dataPerSym*nTestSym);
    ctst = ofdm_rep_encoder(dtst, '16QAM', nTestSym);
    itst = interleaver(ctst, '16QAM');
    dtst_hat = deinterleaver(itst, '16QAM');
    dtst_hat = ofdm_rep_decoder(dtst_hat, '16QAM', nTestSym);
    assert(isequal(dtst, dtst_hat), ...
           'Five-symbol repetition coding round-trip failed.');
    fprintf('Round-trip checks passed.\n\n');

    %% Monte-Carlo simulation
    ber = nan(numel(caseName), numel(EbN0_dB));
    for c = 1:numel(caseName)
        coded = caseCoded(c);
        for i = 1:numel(EbN0_dB)
            snr = EbN0_dB(i);
            if coded
                codeRate = dataPerSym / bpsOFDM;
                snr = snr + 10*log10(codeRate);
            end
            nErr = 0; nBits = 0; nSymErr = 0; nSym = 0;
            while (nErr < minErrors || nSymErr < minSymErr) && nSym < maxSym
                % ---- transmitter ----
                if coded
                    bits = generate_bits(dataPerSym * nSymBlock);
                    txb = ofdm_rep_encoder(bits, '16QAM', nSymBlock);
                    txb = interleaver(txb, '16QAM');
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
                    rxb = deinterleaver(rxb, '16QAM');

                    bits_hat = ofdm_rep_decoder(rxb, '16QAM', nSymBlock);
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
    % This expression is used only for the two uncoded cases. The coded cases
    % use hard-decision majority decoding across five independently faded OFDM
    % symbols; do not compare them against the uncoded theoretical expression.
    % Both channel implementations have unit-average-power Rayleigh coefficients,
    % so the uncoded average BER is the same for flat and selective fading:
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
end




%==============================================================================
%  PART 4 - CODED MODULATION   (Coded_Mod/)
%==============================================================================


% ---- file: Coded_Mod/BPSK_Hamming/BPSK_Hamming_7_4.m ----
function part4_bpsk_hamming_7_4()
    %% BPSK_Hamming_7_4.m  -  Part 4 (BPSK with a (7,4) Hamming code)
    % BER of BPSK over AWGN with a (7,4) Hamming code, hard-decision decoding.
    %
    %   info bits -> encode (7,4) -> BPSK mapper -> + AWGN -> BPSK demapper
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
    %   BER_BPSK_Hamming_7_4.png   and   BPSK_Hamming_7_4_summary.txt


    %% Paths  (single-file version: every output folder is created next to this file)
    root = proj_root();
    outdir = fullfile(root, 'Coded_Mod', 'results');
    if ~exist(outdir, 'dir'), mkdir(outdir); end

    %% Settings
    n = 7;  k = 4;  R = k/n;               % (n,k) Hamming code, rate R
    EbN0_dB   = 0:1:10;
    nCw       = 2e5;                         % codewords per Monte-Carlo block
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


    %% Plot
    fig = figure('Visible', 'off', 'Position', [100 100 800 600]);
    semilogy(EbN0_dB, nanmask(ber_unc), 'ko-', 'LineWidth', 1.3, 'MarkerFaceColor', 'k', ...
             'DisplayName', 'Uncoded BPSK (sim)'); hold on;
    semilogy(fine, th_unc(fine), 'k--', 'LineWidth', 1.1, 'DisplayName', 'Uncoded BPSK (theory)');
    semilogy(EbN0_dB, nanmask(ber_cod), 'bs-', 'LineWidth', 1.5, 'MarkerFaceColor', 'b', ...
             'DisplayName', sprintf('BPSK + (%d,%d) Hamming (sim)', n, k));
    semilogy(fine, th_cod(fine, n, k), 'b--', 'LineWidth', 1.1, ...
             'DisplayName', sprintf('BPSK + (%d,%d) Hamming (theory)', n, k));

    grid on; xlabel('E_b/N_0 (dB)  [per information bit]'); ylabel('BER');
    title(sprintf('BPSK with a (%d,%d) Hamming code over AWGN', n, k));
    legend('Location', 'southwest');
    axis([0 EbN0_dB(end) 1e-6 1]);
    imgFile = fullfile(outdir, 'BER_BPSK_Hamming_7_4.png');
    print(fig, imgFile, '-dpng', '-r150');
    set(fig, 'Visible', 'on');
    fprintf('\nFigure saved to: %s\n', imgFile);

    %% Numbers for the answers (from the theoretical curves, they match the simulation)
    cross = fine(find(th_cod(fine, n, k) < th_unc(fine), 1));       % coded becomes better than uncoded
    gain  = @(tgt, f) interp_x(th_unc(fine), fine, tgt) - interp_x(f(fine), fine, tgt);
    g5    = gain(1e-5, @(x) th_cod(x, n, k));
    g6    = gain(1e-6, @(x) th_cod(x, n, k));
    gAsym = 10*log10(R*(t+1));                                      % asymptotic coding gain, hard decisions


    %% Write the summary file
    sumFile = fullfile(outdir, 'BPSK_Hamming_7_4_summary.txt');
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
    fprintf(fid, '(b) Recommendation (same energy per information bit, transmit time ignored):\n');
    fprintf(fid, '    Yes, but only for a modest gain and only at Eb/N0 above about %.1f dB. Below that the\n', cross);
    fprintf(fid, '    code is WORSE than uncoded BPSK: each coded bit gets only R = %.2f of the energy and a\n', R);
    fprintf(fid, '    single-error-correcting code cannot make up for it. Above the crossover the gain is\n');
    fprintf(fid, '    small (%.2f dB at 1e-5, tending to %.2f dB), because dmin = 3 corrects only one error.\n', g5, gAsym);
    fprintf(fid, '    The price is %.2fx more transmit time/bandwidth (n/k), which the question allows.\n', n/k);
    fclose(fid);
    fprintf('Summary saved to: %s\n\n', sumFile);
    type(sumFile);
end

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


% ---- file: Coded_Mod/BPSK_Hamming/BPSK_Hamming_15_11.m ----
function part4_bpsk_hamming_15_11()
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


    %% Paths  (single-file version: every output folder is created next to this file)
    root = proj_root();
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
end

%% ======================= Local functions =======================


% ---- file: Coded_Mod/QAM16_BCH/QAM16_BCH.m ----
function part4_qam16_bch()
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


    %% Paths  (single-file version: every output folder is created next to this file)
    root = proj_root();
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
            need(c, q) = bch_interp_x(b, EbN0_dB, tg(q));
        end
    end
    needU16 = arrayfun(@(t) bch_interp_x(th_unc16(fineN), fineN, t), tg);
    needUQ  = arrayfun(@(t) bch_interp_x(th_uncQ(fineN),  fineN, t), tg);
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
end

%% ======================= Local functions =======================

function x = bch_interp_x(ber, gdB, target)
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



%==============================================================================
%  MAIN  -  runs the four parts (called by main() at the top of this file)
%==============================================================================


function project_main(parts, stopOnError)
% Driver: runs the selected parts one after the other and prints a summary.

    if ~all(ismember(parts, 1:4))
        error('main:badPart', 'parts must be a subset of 1:4.');
    end

    % {part, display name, function handle}
    jobs = {
        1, 'Single carrier (AWGN)',   @part1_single_carrier
        2, 'BPSK  - Rayleigh flat',   @part2_bpsk_rayleigh
        2, 'QPSK  - Rayleigh flat',   @part2_qpsk_rayleigh
        2, '16QAM - Rayleigh flat',   @part2_qam16_rayleigh
        3, 'BPSK  - OFDM',            @part3_bpsk_ofdm
        3, '16QAM - OFDM',            @part3_qam16_ofdm
        4, 'BPSK + Hamming (7,4)',    @part4_bpsk_hamming_7_4
        4, 'BPSK + Hamming (15,11)',  @part4_bpsk_hamming_15_11
        4, '16QAM + BCH (255,131)',   @part4_qam16_bch
    };
    jobs = jobs(ismember(cell2mat(jobs(:,1)), parts), :);
    nJobs = size(jobs, 1);

    status  = cell(nJobs, 1);
    message = cell(nJobs, 1);
    elapsed = zeros(nJobs, 1);
    tAll = tic;

    for j = 1:nJobs
        fprintf('\n################################################################\n');
        fprintf('# [%d/%d] Part %d : %s\n', j, nJobs, jobs{j,1}, jobs{j,2});
        fprintf('################################################################\n');
        tJob = tic;
        try
            jobs{j,3}();
            status{j} = 'OK';
            message{j} = '';
        catch ME
            status{j} = 'FAILED';
            where = '';
            if ~isempty(ME.stack)
                where = sprintf('  (in %s, line %d)', ME.stack(1).name, ME.stack(1).line);
            end
            message{j} = [ME.message where];
            fprintf(2, '\n*** %s failed: %s\n', jobs{j,2}, message{j});
            if stopOnError
                elapsed(j) = toc(tJob);
                rethrow(ME);
            end
        end
        elapsed(j) = toc(tJob);
        drawnow;
    end

    fprintf('\n================================================================\n');
    fprintf('  SUMMARY  (total time %s)\n', fmt_time(toc(tAll)));
    fprintf('================================================================\n');
    fprintf('%-5s %-26s %-8s %s\n', 'Part', 'Script', 'Status', 'Time');
    for j = 1:nJobs
        fprintf('%-5d %-26s %-8s %s\n', jobs{j,1}, jobs{j,2}, status{j}, fmt_time(elapsed(j)));
        if ~strcmp(status{j}, 'OK'), fprintf('      -> %s\n', message{j}); end
    end
    fprintf('\nResults (PNG / TXT) are in:\n');
    fprintf('  %s\n', fullfile(proj_root(), 'Single_Carrier', 'results'));
    fprintf('  %s\n', fullfile(proj_root(), 'RayleighFlat',   'results'));
    fprintf('  %s\n', fullfile(proj_root(), 'OFDM',           'results'));
    fprintf('  %s\n', fullfile(proj_root(), 'Coded_Mod',      'results'));
    if any(~strcmp(status, 'OK'))
        warning('main:someFailed', '%d of %d scripts failed - see the summary above.', ...
                sum(~strcmp(status, 'OK')), nJobs);
    end
end

function r = proj_root()
% Folder that contains this file; all result folders are created here.
    r = fileparts(mfilename('fullpath'));
    if isempty(r), r = pwd; end
end

function s = fmt_time(sec)
    if sec < 60
        s = sprintf('%.1f s', sec);
    elseif sec < 3600
        s = sprintf('%d min %02d s', floor(sec/60), round(mod(sec,60)));
    else
        s = sprintf('%d h %02d min', floor(sec/3600), round(mod(sec,3600)/60));
    end
end