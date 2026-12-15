function tests = test_ieeglab_bpc
% Basis profile curves (ieeglab_bpc) on synthetic stimulation data with known
% response shapes. Headless.
tests = functiontests(localfunctions);
end

function setupOnce(tc)
root = fileparts(fileparts(mfilename('fullpath')));
tc.assumeNotEmpty(which('eeglab'), 'EEGLAB is not on the MATLAB path.');
if isempty(which('pop_loadset')), evalc('eeglab nogui'); end
addpath(root); addpath(fullfile(root, 'functions'));
end

function test_shapes_and_sites_recovered(tc)
% 12 sites in 4 groups of 3: shapes s1, s2, s3 (distinct) and -s1 at B1. The
% inverted group must form its own cluster (non-negative factorization), the
% curves must match the shapes, and a site that stimulates B1 is left out.
[EEG, shapes, grp, siteNames] = local_data();
[~, R] = evalc('ieeglab_bpc(EEG, ''B1'', ''window'', [50 1000])');
tc.verifyFalse(any(R.sites == "B1-B2"), 'Trials stimulating the channel itself are left out.');
tc.verifyEqual(numel(R.sites), 12);
canon = ieeglab_canonical_site(cellstr(siteNames), {EEG.chanlocs.labels});   % names as ieeglab_epoch_sites gives them
[~, ix] = ismember(R.sites, canon(:));
tc.verifyTrue(all(ix > 0));
cl = R.site_cluster;
tc.verifyTrue(all(cl > 0), 'Every site is assigned.');
for k = 1:4
    tc.verifyNumElements(unique(cl(grp(ix) == k)), 1, sprintf('Group %d forms one cluster.', k));
end
tc.verifyNumElements(unique(cl), 4, 'Four clusters: the inverted shape is its own.');
t = R.times(:);
for k = 1:4
    q = unique(cl(grp(ix) == k));
    s = interp1(shapes.t, shapes.s(:, k), t);
    r = corr(R.B(:, q), s);
    tc.verifyGreaterThan(r, 0.95, sprintf('Curve of group %d matches its shape.', k));
end
tc.verifyGreaterThan(min(R.trials.alpha), 0, 'Trials project positively on their curve.');
tc.verifyGreaterThan(mean(R.per_site.explained), 0.5);
end

function test_significance_matrix_by_hand(tc)
% X(n, m) recomputed with loops over trials, for a few pairs of sites.
[EEG, ~, ~, ~] = local_data();
[~, R] = evalc('ieeglab_bpc(EEG, ''B1'', ''window'', [50 1000], ''baseline'', [], ''n_runs'', 2)');
c = find(strcmp({EEG.chanlocs.labels}, 'B1'));
tIdx = EEG.times > 50 & EEG.times < 1000;                   % the samples at the limits are left out
sites = ieeglab_epoch_sites(EEG);
T = nan(numel(R.sites));
for n = 1:numel(R.sites)
    for m = 1:numel(R.sites)
        kn = find(sites == R.sites(n)); km = find(sites == R.sites(m));
        v = [];
        for k = kn
            a = double(EEG.data(c, tIdx, k)); a = a / norm(a);
            for l = km
                if l ~= k, v(end+1) = a * double(EEG.data(c, tIdx, l))'; end %#ok<AGROW>
            end
        end
        T(n, m) = mean(v) / (std(v) / sqrt(numel(v)));
    end
end
T(T < 0) = 0; T = T / max(T(:));
tc.verifyEqual(R.X, T, 'AbsTol', 1e-10);
end

function test_one_shape_is_reported(tc)
% Every site evokes the same shape: the sum rule stops at 2 curves and warns,
% the largest-overlap rule gives 1.
[EEG, ~, ~, siteNames] = local_data();
t = EEG.times / 1000; c = 14;
rng(8);
for k = 1:EEG.trials
    EEG.data(c, :, k) = single(0.3 * randn(1, EEG.pnts) + 3 * exp(-((t - 0.35) / 0.12).^2));
end
keep = ismember({EEG.event.type}, cellstr(siteNames));
tc.assumeTrue(nnz(keep) == 96);
tc.verifyWarning(@() ieeglab_bpc(EEG, 'B1', 'n_runs', 10, 'verbose', false), 'ieeglab_bpc:alike');
R = ieeglab_bpc(EEG, 'B1', 'overlap', 'max', 'n_runs', 10, 'verbose', false);
tc.verifySize(R.B, [numel(R.times) 1]);
tc.verifyTrue(all(R.site_cluster == 1));
end

function test_trials_baseline_and_random_stream(tc)
% Epochs that are not stimulation and sites with few trials are left out; a
% baseline of one sample is each trial's own value; rand goes on undisturbed.
[EEG, ~, ~, ~] = local_data();
for k = [1:8 89:91]                                         % A1-A2 becomes rest, A12-A13 keeps 5 trials
    EEG.event(k).type = 'rest'; EEG.epoch(k).eventtype = {'rest'};
end
rng(3); a = rand; rng(3);
R = ieeglab_bpc(EEG, 'B1', 'n_runs', 5, 'baseline', [-101 -99], 'verbose', false);
tc.verifyEqual(rand, a, 'The global random stream is left alone.');
tc.verifyFalse(any(R.sites == "rest"));
tc.verifyEqual(numel(R.sites), 11);
tc.verifyEqual(min(R.n_trials), 5);
R = ieeglab_bpc(EEG, 'B1', 'n_runs', 5, 'min_trials', 6, 'verbose', false);
tc.verifyEqual(numel(R.sites), 10);
% the trial's norm, rebuilt with its own baseline sample
R = ieeglab_bpc(EEG, 'B1', 'n_runs', 5, 'baseline', [-101 -99], 'verbose', false);
tIdx = ismember(EEG.times, R.times); b = find(abs(EEG.times + 100) < 1e-6);
k = find(R.trials.cluster > 0, 1); e = R.trials.epoch(k);
v = double(EEG.data(14, tIdx, e)) - double(EEG.data(14, b, e));
tc.verifyEqual(R.trials.alpha(k)^2 + R.trials.noise(k)^2, sum(v.^2), 'RelTol', 1e-10);
tc.verifyError(@() ieeglab_bpc(EEG, 'B1', 'n_runs', NaN), 'MATLAB:InputParser:ArgumentFailedValidation');
tc.verifyError(@() ieeglab_bpc(EEG, 99), 'ieeglab_bpc:channel');
end

function test_few_sites_each_with_its_shape(tc)
% Fewer sites than 9: each of 3 sites evokes its own shape, so 3 curves (the
% factorization must be able to start with as many components as sites)
[EEG, ~, grp] = local_data();
keep = ismember(string(cellfun(@(c) c{1}, {EEG.epoch.eventtype}, 'UniformOutput', false)), ["A1-A2" "A4-A5" "A7-A8"]);
EEG = pop_select(EEG, 'trial', find(keep));
R = ieeglab_bpc(EEG, 'B1', 'window', [50 1000], 'n_runs', 10, 'verbose', false);
tc.verifyNumElements(R.sites, 3);
tc.verifyNumElements(unique(R.site_cluster), 3, 'Three sites with three shapes give three curves.');
tc.verifyTrue(all(R.site_cluster > 0));
end

function [EEG, shapes, grp, siteNames] = local_data()
fs = 500; t = (-0.2:1/fs:1.2)'; rng(4);
s1 = -exp(-((t - 0.10) / 0.03).^2);
s2 = exp(-((t - 0.35) / 0.12).^2);
s3 = exp(-((t - 0.75) / 0.1).^2);                          % late, distinct from s1 and s2
S = [s1 s2 s3 -s1];
shapes = struct('t', t * 1000, 's', S);
labels = [arrayfun(@(k) sprintf('A%d', k), 1:13, 'UniformOutput', false) {'B1', 'B2'}];
siteNames = strings(12, 1); grp = zeros(12, 1);
for k = 1:12, siteNames(k) = sprintf('A%d-A%d', k, k + 1); grp(k) = ceil(k / 3); end
nTr = 8;
types = [repelem(cellstr(siteNames), nTr, 1); repmat({'B1-B2'}, nTr, 1)];   % B1-B2: enough trials to be kept, if not left out
N = numel(types); C = numel(labels);
X = randn(C, numel(t), N) * 0.3;
for i = 1:numel(types)
    k = find(siteNames == types{i});
    if ~isempty(k), X(14, :, i) = X(14, :, i) + (1 + 0.2 * randn) * 3 * S(:, grp(k))'; end
end
EEG = eeg_emptyset();
EEG.srate = fs; EEG.nbchan = C; EEG.pnts = numel(t); EEG.trials = N;
EEG.data = single(X); EEG.xmin = t(1); EEG.xmax = t(end); EEG.times = t' * 1000;
EEG.chanlocs = struct('labels', labels, 'type', 'SEEG');
EEG.event = struct('type', {}, 'latency', {}, 'epoch', {});
i0 = find(t >= 0, 1);
for k = 1:N
    EEG.event(k) = struct('type', types{k}, 'latency', (k - 1) * numel(t) + i0, 'epoch', k);
    EEG.epoch(k).event = k; EEG.epoch(k).eventtype = types(k); EEG.epoch(k).eventlatency = {0};
end
end
