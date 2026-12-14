function tests = test_ieeglab_phase_bpc_gui
% pop_ieeglab_phase and pop_ieeglab_bpc from the command line (no dialog, no
% figure), and the values their figures draw. Headless.
tests = functiontests(localfunctions);
end

function setupOnce(tc)
root = fileparts(fileparts(mfilename('fullpath')));
tc.assumeNotEmpty(which('eeglab'), 'EEGLAB is not on the MATLAB path.');
if isempty(which('pop_loadset')), evalc('eeglab nogui'); end
addpath(root); addpath(fullfile(root, 'functions')); addpath(fullfile(root, 'tests'));
end

function test_pop_phase_history_replays(tc)
fs = 250; t = -1:1/fs:0.8; rng(1);
X = randn(3, numel(t), 12); X(1, t > 0.1, :) = X(1, t > 0.1, :) + cos(2*pi*8*t(t > 0.1));
EEG = local_eeg(X, fs, t);
[~, E, com] = evalc('pop_ieeglab_phase(EEG, ''freqs'', 6:2:10, ''band'', [6 10], ''window'', [200 600], ''n_perm'', 200, ''plot'', false)');
tc.verifyTrue(isfield(E.ieeglab, 'phase'));
tc.verifyEqual(com, ['EEG = pop_ieeglab_phase(EEG, ''freqs'', 6:2:10, ''band'', [6 10], ''window'', [200 600], ' ...
    '''n_perm'', 200, ''plot'', false);']);
evalc(com);                                                 % the history line re-runs the same analysis
tc.verifyEqual(EEG.ieeglab.phase.ppc_p, E.ieeglab.phase.ppc_p);
info = ieeglab_plot_phase(E, E.ieeglab.phase, 'draw', false);
tc.verifyEqual(info.channel, 'C1', 'The figure shows the contact with the strongest rise.');
end

function test_pop_bpc_and_figure_values(tc)
[EEG, ~, ~, ~] = local_bpc_data();
[~, E, com] = evalc('pop_ieeglab_bpc(EEG, ''channel'', ''B1'', ''window'', [50 1000], ''plot'', false)');
tc.verifyTrue(isfield(E.ieeglab, 'bpc'));
tc.verifyTrue(startsWith(com, 'EEG = pop_ieeglab_bpc(EEG, ''channel'', ''B1'''));
info = ieeglab_plot_bpc(E, E.ieeglab.bpc, 'draw', false);
tc.verifyEqual(sort(info.order(:))', 1:numel(E.ieeglab.bpc.sites));
tc.verifyEqual(info.site_position(1, :), [0.5 0 0], 'AbsTol', 1e-12, 'Site A1-A2 at the midpoint of A1 and A2.');
tc.verifyError(@() pop_ieeglab_bpc(EEG, 'window', [50 1000]), 'pop_ieeglab_bpc:channel');
end

function EEG = local_eeg(X, fs, t)
[C, T, N] = size(X);
EEG = eeg_emptyset();
EEG.srate = fs; EEG.nbchan = C; EEG.pnts = T; EEG.trials = N;
EEG.data = single(X); EEG.xmin = t(1); EEG.xmax = t(end); EEG.times = t * 1000;
EEG.chanlocs = struct('labels', arrayfun(@(c) sprintf('C%d', c), 1:C, 'UniformOutput', false), 'type', 'SEEG');
EEG.event = struct('type', {}, 'latency', {}, 'epoch', {});
i0 = find(t >= 0, 1);
for k = 1:N
    EEG.event(k) = struct('type', 'stim', 'latency', (k - 1) * T + i0, 'epoch', k);
    EEG.epoch(k).event = k; EEG.epoch(k).eventtype = {'stim'}; EEG.epoch(k).eventlatency = {0};
end
end

function [EEG, shapes, grp, siteNames] = local_bpc_data()
fs = 500; t = (-0.6:1/fs:1.2)'; rng(4);
S = [-exp(-((t - 0.10) / 0.03).^2), exp(-((t - 0.35) / 0.12).^2)];
shapes = struct('t', t * 1000, 's', S);
labels = [arrayfun(@(k) sprintf('A%d', k), 1:7, 'UniformOutput', false) {'B1'}];
siteNames = strings(6, 1); grp = zeros(6, 1);
for k = 1:6, siteNames(k) = sprintf('A%d-A%d', k, k + 1); grp(k) = ceil(k / 3); end
types = repelem(cellstr(siteNames), 8, 1);
N = numel(types); C = numel(labels);
X = randn(C, numel(t), N) * 0.3;
for i = 1:N
    k = find(siteNames == types{i});
    X(8, :, i) = X(8, :, i) + (1 + 0.2 * randn) * 3 * S(:, grp(k))';
end
EEG = eeg_emptyset();
EEG.srate = fs; EEG.nbchan = C; EEG.pnts = numel(t); EEG.trials = N;
EEG.data = single(X); EEG.xmin = t(1); EEG.xmax = t(end); EEG.times = t' * 1000;
EEG.chanlocs = struct('labels', labels, 'type', 'SEEG', 'X', num2cell([0:6 3]), 'Y', num2cell([zeros(1, 7) 10]), 'Z', 0);
EEG.event = struct('type', {}, 'latency', {}, 'epoch', {});
i0 = find(t >= 0, 1);
for k = 1:N
    EEG.event(k) = struct('type', types{k}, 'latency', (k - 1) * numel(t) + i0, 'epoch', k);
    EEG.epoch(k).event = k; EEG.epoch(k).eventtype = types(k); EEG.epoch(k).eventlatency = {0};
end
end
