%% main.m  -  Runs ALL parts of the project in one go
% Single Carrier and OFDM Modulation Systems  (place this file in the project root)
%
%   Part 1 : Single Carrier over AWGN      Single_Carrier/main_part1.m
%   Part 2 : Rayleigh flat fading          RayleighFlat/Channel/{BPSK,QPSK,QAM16}_Rayleigh.m
%   Part 3 : OFDM                          OFDM/BPSK/BPSK_OFDM.m, OFDM/QAM16/QAM16_OFDM.m
%   Part 4 : Coded modulation              Coded_Mod/BPSK_Hamming/BPSK_Hamming_{7_4,15_11}.m
%                                          Coded_Mod/QAM16_BCH/QAM16_BCH.m
%
% Every part keeps its own settings, random seed (2027) and output folder
% (<part>/results/), so the results are identical to running each file alone.
%
% Why the scripts are launched through a local function (run_part):
% each part script begins with "clear; clc; close all;". A script run directly
% from here would wipe this file's variables. Inside a function, "clear" only
% affects the function's own workspace, so this file stays intact.
%
% Figures: each part script begins with "close all", which would close the
% previous part's figures. While main.m runs, a temporary "close.m" (created in
% the system temp folder, removed at the end) ignores "close all" calls, so
% EVERY figure from EVERY part stays open. Nothing in the project is changed.
% All figures are also saved as PNG files in the results folders.

clear; clc; close all;

%% ======================= User options =======================
runParts     = [1 2 3 4];   % which parts to run, e.g. [1 3] runs Part 1 and Part 3 only
stopOnError  = false;       % true: abort at the first failing script
keepFigures  = true;        % true: figures of earlier parts stay open while later parts run
% ============================================================

%% Project root (this file lives in the project root)
root = fileparts(mfilename('fullpath'));
if isempty(root), root = pwd; end

%% Script list: {part number, display name, relative path}
jobs = {
    1, 'Single carrier (AWGN)',      fullfile('Single_Carrier', 'main_part1.m')
    2, 'BPSK  - Rayleigh flat',      fullfile('RayleighFlat', 'Channel', 'BPSK_Rayleigh.m')
    2, 'QPSK  - Rayleigh flat',      fullfile('RayleighFlat', 'Channel', 'QPSK_Rayleigh.m')
    2, '16QAM - Rayleigh flat',      fullfile('RayleighFlat', 'Channel', 'QAM16_Rayleigh.m')
    3, 'BPSK  - OFDM',               fullfile('OFDM', 'BPSK', 'BPSK_OFDM.m')
    3, '16QAM - OFDM',               fullfile('OFDM', 'QAM16', 'QAM16_OFDM.m')
    4, 'BPSK + Hamming (7,4)',       fullfile('Coded_Mod', 'BPSK_Hamming', 'BPSK_Hamming_7_4.m')
    4, 'BPSK + Hamming (15,11)',     fullfile('Coded_Mod', 'BPSK_Hamming', 'BPSK_Hamming_15_11.m')
    4, '16QAM + BCH (255,131)',      fullfile('Coded_Mod', 'QAM16_BCH', 'QAM16_BCH.m')
};
jobs = jobs(ismember(cell2mat(jobs(:,1)), runParts), :);
nJobs = size(jobs, 1);

%% Check that every script exists before starting a long simulation
missing = {};
for j = 1:nJobs
    if ~exist(fullfile(root, jobs{j,3}), 'file')
        missing{end+1} = jobs{j,3}; %#ok<SAGROW>
    end
end
if ~isempty(missing)
    error('main:missingFile', ['Missing script(s):\n  %s\n' ...
          'Keep main.m in the project root (the folder that contains Common/, OFDM/, ...).'], ...
          strjoin(missing, sprintf('\n  ')));
end

%% Keep figures: temporary "close all" blocker (removed automatically at the end)
setappdata(0, 'main_keep_figs', false);
shimDir = '';
if keepFigures
    setappdata(0, 'main_orig_close', @close);          % handle to the real close()
    shimDir = fullfile(tempdir, ['main_shim_' char(randi([97 122], 1, 8))]);
    mkdir(shimDir);
    write_close_shim(fullfile(shimDir, 'close.m'));
    addpath(shimDir);
    setappdata(0, 'main_keep_figs', true);
end
cleanupObj = onCleanup(@() remove_shim(shimDir)); %#ok<NASGU>  % also runs on error / Ctrl-C once cleared

%% Run
status  = cell(nJobs, 1);
elapsed = zeros(nJobs, 1);
message = cell(nJobs, 1);
tAll = tic;

for j = 1:nJobs
    fprintf('\n');
    fprintf('################################################################\n');
    fprintf('# [%d/%d] Part %d : %s\n', j, nJobs, jobs{j,1}, jobs{j,2});
    fprintf('#         %s\n', jobs{j,3});
    fprintf('################################################################\n');

    tJob = tic;
    [ok, msg] = run_part(fullfile(root, jobs{j,3}));
    elapsed(j) = toc(tJob);
    message{j} = msg;

    if ok
        status{j} = 'OK';
    else
        status{j} = 'FAILED';
        fprintf(2, '\n*** %s failed: %s\n', jobs{j,2}, msg);
        if stopOnError
            error('main:partFailed', 'Stopped at "%s": %s', jobs{j,2}, msg);
        end
    end
end

remove_shim(shimDir);        % "close all" works normally again
drawnow;

%% Summary
fprintf('\n');
fprintf('================================================================\n');
fprintf('  SUMMARY  (total time %s)\n', fmt_time(toc(tAll)));
fprintf('================================================================\n');
fprintf('%-4s %-26s %-8s %s\n', 'Part', 'Script', 'Status', 'Time');
for j = 1:nJobs
    fprintf('%-4d %-26s %-8s %s\n', jobs{j,1}, jobs{j,2}, status{j}, fmt_time(elapsed(j)));
    if ~strcmp(status{j}, 'OK')
        fprintf('       -> %s\n', message{j});
    end
end
fprintf('\nResults (PNG / TXT) are in:\n');
fprintf('  %s\n', fullfile(root, 'Single_Carrier', 'results'));
fprintf('  %s\n', fullfile(root, 'RayleighFlat',   'results'));
fprintf('  %s\n', fullfile(root, 'OFDM',           'results'));
fprintf('  %s\n', fullfile(root, 'Coded_Mod',      'results'));

if any(~strcmp(status, 'OK'))
    warning('main:someFailed', '%d of %d scripts failed - see the summary above.', ...
            sum(~strcmp(status, 'OK')), nJobs);
end

%% ======================= Local functions =======================
function [ok, msg] = run_part(scriptPath)
% Run one part script in the workspace of THIS function. The script's own
% "clear" therefore cannot touch the caller's variables. Outputs are assigned
% after run() because the script may have cleared everything in here.
    try
        run(scriptPath);
        ok = true;  msg = '';
    catch ME
        ok = false; msg = ME.message;
    end
end

function write_close_shim(file)
% Writes a tiny close.m that ignores "close all" while main.m is running.
    fid = fopen(file, 'w');
    fprintf(fid, '%s\n', ...
        'function varargout = close(varargin)', ...
        '% temporary shim created by main.m - ignores "close all" only', ...
        'if isappdata(0,''main_keep_figs'') && getappdata(0,''main_keep_figs'') && ...', ...
        '        any(cellfun(@(a) (ischar(a) || isstring(a)) && strcmpi(char(a),''all''), varargin))', ...
        '    return', ...
        'end', ...
        'orig = getappdata(0,''main_orig_close'');', ...
        'if nargout > 0', ...
        '    [varargout{1:nargout}] = orig(varargin{:});', ...
        'else', ...
        '    orig(varargin{:});', ...
        'end');
    fclose(fid);
end

function remove_shim(shimDir)
    if isappdata(0, 'main_keep_figs'), setappdata(0, 'main_keep_figs', false); end
    if ~isempty(shimDir) && exist(shimDir, 'dir')
        warnState = warning('off', 'all');
        rmpath(shimDir);
        rmdir(shimDir, 's');
        warning(warnState);
    end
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