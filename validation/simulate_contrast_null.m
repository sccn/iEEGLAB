function T = simulate_contrast_null(nContacts, nPerm, seed)
% simulate_contrast_null() - False positives of ieeglab_contrast on 1/f noise
%       without any difference of means: equal and unequal trial counts, the
%       same or a different variance in the two conditions, Welch's or the
%       pooled variance, clusters or the maximum statistic.
%
% Usage:
%   T = simulate_contrast_null               % 2000 contacts, 500 permutations: about 25 minutes
%   T = simulate_contrast_null(400, 200)
%
% Each contact is an independent simulation: noise with power 1/f, 100 Hz,
% epochs of -200 to 800 ms, the mean of -200 to 0 ms subtracted from each trial,
% 0 to 800 ms tested. The standard deviation of the first condition is sd_ratio
% times that of the second. T has one row per design and test, with the share of
% contacts below p = 0.05 (expected 0.05; its standard error is
% sqrt(0.05 x 0.95 / nContacts), 0.005 for 2000).
%
% Cedric Cannard, iEEGLAB, 2026

if nargin < 1 || isempty(nContacts), nContacts = 2000; end
if nargin < 2 || isempty(nPerm), nPerm = 500; end
if nargin < 3 || isempty(seed), seed = 2026; end
design = [20 20 1; 12 40 1; 40 40 2; 15 60 2; 60 15 2; 50 200 2; 100 400 2];   % trials of each condition, SD ratio
rows = {};
for d = 1:size(design, 1)
    rs = RandStream('mt19937ar', 'Seed', seed + d);
    EEG = local_noise(rs, 100, -20:80, nContacts, design(d, 1:2), design(d, 3));
    for variance = {'welch', 'pooled'}
        fp = zeros(1, 2); how = {'cluster', 'max'};
        for k = 1:2
            S = ieeglab_contrast(EEG, 'conditions', {'A', 'B'}, 'baseline', [-200 0], 'variance', variance{1}, ...
                'correct_time', how{k}, 'n_perm', nPerm, 'verbose', false);
            fp(k) = mean(S.contacts.p <= 0.05);
        end
        rows(end + 1, :) = [num2cell(design(d, :)) variance num2cell(fp)]; %#ok<AGROW>
        fprintf('%3d and %3d trials, SD ratio %g, %-6s: clusters %.3f, maximum %.3f\n', design(d, :), variance{1}, fp);
    end
end
T = cell2table(rows, 'VariableNames', {'n_first', 'n_second', 'sd_ratio', 'variance', 'false_positives_cluster', 'false_positives_max'});
end

function EEG = local_noise(rs, fs, samples, C, n, ratio)
nT = numel(samples); N = sum(n); L = 8 * nT;
f = [0:L/2, -(L/2 - 1):-1]' * fs / L;
g = max(abs(f), 0.5).^(-0.5);                                % amplitude: power falls as 1/f
lab = repelem([1 2], n); lab = lab(randperm(rs, N));
X = zeros(C, nT, N);
for k = 1:N
    y = real(ifft(fft(randn(rs, L, C)) .* g)); s = randi(rs, L - nT);
    X(:, :, k) = y(s + (1:nT), :)' * ratio^(lab(k) == 1);
end
types = {'A', 'B'};
EEG = struct('data', X, 'srate', fs, 'trials', N, 'pnts', nT, 'nbchan', C, 'times', samples / fs * 1000);
EEG.chanlocs = struct('labels', compose('C%d', 1:C));
EEG.event = struct('type', types(lab), 'latency', num2cell((0:N - 1) * nT + find(samples == 0)), 'epoch', num2cell(1:N));
EEG.epoch = struct('event', num2cell(1:N), 'eventtype', types(lab), 'eventlatency', 0);
end
