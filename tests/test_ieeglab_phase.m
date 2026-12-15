function tests = test_ieeglab_phase
% Phase consistency and the phase-reset test (ieeglab_phase) on synthetic
% epochs with a known answer. Headless.
tests = functiontests(localfunctions);
end

function setupOnce(tc)
root = fileparts(fileparts(mfilename('fullpath')));
tc.assumeNotEmpty(which('eeglab'), 'EEGLAB is not on the MATLAB path.');
if isempty(which('pop_loadset')), evalc('eeglab nogui'); end
addpath(root); addpath(fullfile(root, 'functions'));
end

function test_reset_vs_added_response_vs_none(tc)
% Contact 1: an 8 Hz rhythm of random phase that resets at time 0 (same
% amplitude). Contact 2: the same rhythm, never reset. Contact 3: the rhythm
% plus an 8 Hz response phase-locked to time 0 (power rises too).
fs = 500; t = -1:1/fs:1; n = 40; rng(11);
X = zeros(3, numel(t), n);
post = t >= 0;
for i = 1:n
    ph = 2 * pi * rand(1, 3);
    X(1, :, i) = cos(2*pi*8*t + ph(1)) .* ~post + cos(2*pi*8*t) .* post;
    X(2, :, i) = cos(2*pi*8*t + ph(2));
    X(3, :, i) = cos(2*pi*8*t + ph(3)) + 2 * cos(2*pi*8*t) .* post .* (t < 0.8);
end
X = X + 0.5 * randn(size(X));
EEG = local_eeg(X, fs, t);
[~, S] = evalc('ieeglab_phase(EEG, ''freqs'', 6:2:10, ''band'', [6 10], ''window'', [250 600], ''n_perm'', 2000)');
tc.verifyTrue(S.ppc_significant(1) && S.phase_only(1), 'Contact 1 aligns without a rise of power.');
tc.verifyFalse(S.ppc_significant(2), 'Contact 2 never aligns.');
tc.verifyTrue(S.ppc_significant(3), 'Contact 3 aligns (an added response).');
tc.verifyFalse(S.phase_only(3), 'Contact 3: power rose too.');
tc.verifyLessThan(S.power_p(3), 0.05);
tc.verifyGreaterThan(S.power_p(1), 0.05, 'A reset keeps the power.');
% itpc in the window, contact 1, 8 Hz: near 1; contact 2: near chance
k = S.freqs == 8; w = S.times >= 250 & S.times <= 600;
tc.verifyGreaterThan(mean(S.itpc(1, k, w), 'all'), 0.8);
tc.verifyLessThan(mean(S.itpc(2, k, w), 'all'), 3 * S.chance(2));
end

function test_statistic_equals_paired_ppc_difference(tc)
% The swap statistic (linear in the swap signs) equals the mean, over the
% pairs tested, of PPC(window time) - PPC(baseline time) from S.ppc.
fs = 250; t = -1:1/fs:0.8; rng(3);
X = randn(4, numel(t), 15);
X(1, t > 0, :) = X(1, t > 0, :) + 0.8 * cos(2*pi*6*t(t > 0));
EEG = local_eeg(X, fs, t);
[~, S] = evalc('ieeglab_phase(EEG, ''freqs'', [5 6 7], ''band'', [5 7], ''window'', [200 500])');
P = S.pairs;
for c = 1:4
    d = arrayfun(@(r) S.ppc(c, P(r, 1), P(r, 2)) - S.ppc(c, P(r, 1), P(r, 3)), 1:size(P, 1));
    tc.verifyEqual(S.ppc_change(c), mean(d), 'AbsTol', 1e-10);
end
end

function test_null_false_positive_rate(tc)
% Noise only: uncorrected p below 0.05 at about 5 % of the contacts, and no
% contact survives the false discovery rate.
fs = 250; t = -1:1/fs:0.8; rng(5);
EEG = local_eeg(randn(80, numel(t), 20), fs, t);
[~, S] = evalc('ieeglab_phase(EEG, ''freqs'', 4:2:12, ''band'', [4 12], ''window'', [100 500], ''n_perm'', 1000)');
tc.verifyLessThan(mean(S.ppc_p < 0.05), 0.15);
tc.verifyGreaterThan(mean(S.ppc_p), 0.35);
tc.verifyLessThanOrEqual(nnz(S.ppc_significant), 1);
end

function test_null_with_brain_like_noise_and_a_short_baseline(tc)
% 1/f noise and a baseline shorter than the window: both tests keep their
% level, and no change of power appears (the low frequencies have fewer times).
fs = 250; t = -0.5:1/fs:1; C = 800; n = 24; rs = RandStream('mt19937ar', 'Seed', 12);
X = zeros(C, numel(t), n); L = 1024;
f = [0:L/2, -(L/2 - 1):-1]' * fs / L; g = max(abs(f), 0.5).^(-0.5);
for k = 1:n
    y = real(ifft(fft(randn(rs, L, C)) .* g)); s = randi(rs, L - numel(t));
    X(:, :, k) = y(s + (1:numel(t)), :)';
end
EEG = local_eeg(X, fs, t);
w = warning('off', 'ieeglab_phase:bandFreqs'); back = onCleanup(@() warning(w));
S = ieeglab_phase(EEG, 'n_perm', 500, 'verbose', false);
tc.verifyLessThan(mean(S.ppc_p <= 0.05), 0.08);             % 0.05 expected, standard error 0.008
tc.verifyGreaterThan(mean(S.ppc_p <= 0.05), 0.02);
tc.verifyLessThan(mean(S.power_p <= 0.05), 0.08);
tc.verifyLessThan(abs(mean(S.power_change_db)), 0.15);
tc.verifyFalse(any(S.band_freqs < 6), '4 Hz has no baseline time here.');
d = S.times(S.pairs(:, 2)) - S.times(S.pairs(:, 3));
tc.verifyLessThan(max(abs(d - S.lag_ms)), 1000 / fs + 1e-6, 'One lag for every pair.');
end

function test_few_trials_every_swap_and_trial_order(tc)
% 6 trials: the 64 swaps are all used, and p does not depend on the trials' order
fs = 250; t = -1:1/fs:0.8; rng(9);
X = randn(5, numel(t), 6); X(1, t > 0, :) = X(1, t > 0, :) + 3 * cos(2*pi*8*t(t > 0));
w = warning('off', 'ieeglab_phase:untestable'); back = onCleanup(@() warning(w));
A = ieeglab_phase(local_eeg(X, fs, t), 'window', [100 500], 'verbose', false);
B = ieeglab_phase(local_eeg(X(:, :, [4 6 1 3 2 5]), fs, t), 'window', [100 500], 'verbose', false);
tc.verifyEqual(A.n_perm, 63);
tc.verifyEqual(A.ppc_p, B.ppc_p, 'AbsTol', 1e-12);
tc.verifyEqual(A.power_p, B.power_p, 'AbsTol', 1e-12);
tc.verifyEqual(A.ppc_p(1), 1 / 64, 'AbsTol', 1e-12);
% 5 trials: power can never be significant, so nothing is called phase only
w2 = warning('off', 'ieeglab_phase:powerUntestable'); back2 = onCleanup(@() warning(w2));
D = ieeglab_phase(local_eeg(X(1, :, 1:5), fs, t), 'window', [100 500], 'verbose', false);
tc.verifyTrue(D.ppc_significant);
tc.verifyFalse(D.phase_only);
end

function test_blanked_flat_and_bad_contacts(tc)
fs = 250; t = -1:1/fs:0.8; rng(6);
X = randn(5, numel(t), 12); X(4, :, :) = 0; X(5, :, :) = 3.3;
X(1, t > 0, :) = X(1, t > 0, :) + 2 * cos(2*pi*8*t(t > 0));
X(:, t >= 0 & t <= 0.02, :) = NaN;                          % blanked in every trial
EEG = local_eeg(X, fs, t); EEG.data = double(EEG.data);
[EEG.chanlocs.status] = deal('good'); EEG.chanlocs(3).status = 'bad';
rng(3); a = rand; rng(3);
S = ieeglab_phase(EEG, 'window', [100 600], 'verbose', false);
tc.verifyEqual(rand, a, 'The global random stream is left alone.');
tc.verifyEqual(isnan(S.itpc_induced(1:3, :, :)), isnan(S.itpc(1:3, :, :)), 'Blanking does not empty the induced map.');
tc.verifyTrue(any(isfinite(S.itpc_induced(1, :))));
tc.verifyTrue(S.ppc_significant(1));
tc.verifyTrue(all(isnan(S.ppc_p(3:5))), 'Bad and flat contacts are not tested.');
tc.verifyEqual(S.ppc_p_fdr(1), min(1, 2 * S.ppc_p(1)), 'AbsTol', 1e-12, 'Two contacts in the correction.');
end

function test_options_are_checked(tc)
fs = 250; t = -1:1/fs:0.8; rng(6);
EEG = local_eeg(randn(2, numel(t), 8), fs, t);
bad = {{'alpha', 5}, {'n_perm', 0}, {'cycles', 0}, {'timestep', NaN}, {'window', [500 0]}, {'condition', {'a', 'b'}}};
for k = 1:numel(bad)
    tc.verifyError(@() ieeglab_phase(EEG, bad{k}{:}), 'MATLAB:InputParser:ArgumentFailedValidation');
end
tc.verifyError(@() ieeglab_phase(EEG, 'baseline', [-500 300]), 'ieeglab_phase:overlap');
tc.verifyWarning(@() ieeglab_phase(EEG, 'freqs', [8 10 300], 'band', [8 10], 'verbose', false), 'ieeglab_phase:freqs');
% one frequency: the figure's map is frequency x time
S = ieeglab_phase(EEG, 'freqs', 8, 'band', [8 8], 'verbose', false);
info = ieeglab_plot_phase(EEG, S, 'draw', false);
tc.verifySize(info.itpc, [1 numel(S.times)]);
end

function test_power_fall_is_not_phase_only(tc)
% A strong ongoing rhythm that stops at 0, replaced by a weaker phase-locked one:
% phase consistency rises while power falls, so the contact is not phase_only
fs = 250; t = -1:1/fs:1-1/fs; n = 30; rng(8);
X = 0.2 * randn(2, numel(t), n);
for k = 1:n
    X(:, :, k) = X(:, :, k) + 3 * cos(2 * pi * 8 * t + 2 * pi * rand) .* (t <= 0) ...
        + 0.8 * cos(2 * pi * 8 * t) .* (t > 0);
end
S = ieeglab_phase(local_eeg(X, fs, t), 'band', [6 10], 'verbose', false);
tc.verifyTrue(all(S.ppc_significant));
tc.verifyTrue(all(S.power_change_db < 0 & S.power_p <= 0.05));
tc.verifyFalse(any(S.phase_only), 'A significant fall of power is not phase only.');
end

function test_rereference_clears_old_results(tc)
fs = 250; t = -1:1/fs:0.8; rng(9);
EEG = local_eeg(randn(4, numel(t), 10), fs, t);
EEG.ieeglab.phase = struct('ppc_change', 1); EEG.ieeglab.bpc = struct('B', 1);
[~, E] = evalc('pop_ieeglab_reref(EEG, ''method'', ''car'')');
tc.verifyFalse(isfield(E.ieeglab, 'phase') || isfield(E.ieeglab, 'bpc'), 'Results of the old reference are removed.');
end

function test_ccep_needs_a_site_and_skips_stimulated(tc)
fs = 500; t = -1:1/fs:1; rng(2);
labels = {'RA1','RA2','RA3','RA4'};
EEG = local_eeg(randn(4, numel(t), 12), fs, t, labels, {'RA1-RA2', 'RA3-RA4'});
tc.verifyError(@() ieeglab_phase(EEG, 'verbose', false), 'ieeglab_phase:site');
[~, S] = evalc('ieeglab_phase(EEG, ''condition'', ''RA2-RA1'', ''n_perm'', 200)');
tc.verifyEqual(S.n_trials(3), 6);
tc.verifyTrue(all(isnan(S.ppc_p(1:2))), 'The stimulated contacts are not tested.');
tc.verifyTrue(all(isfinite(S.ppc_p(3:4))));
end

function EEG = local_eeg(X, fs, t, labels, epochTypes)
[C, T, N] = size(X);
if nargin < 4, labels = arrayfun(@(c) sprintf('C%d', c), 1:C, 'UniformOutput', false); end
if nargin < 5, epochTypes = {'stim'}; end
EEG = eeg_emptyset();
EEG.srate = fs; EEG.nbchan = C; EEG.pnts = T; EEG.trials = N;
EEG.data = single(X); EEG.xmin = t(1); EEG.xmax = t(end); EEG.times = t * 1000;
EEG.chanlocs = struct('labels', labels, 'type', 'SEEG');
EEG.event = struct('type', {}, 'latency', {}, 'epoch', {});
i0 = find(t >= 0, 1);
for k = 1:N
    ty = epochTypes{mod(k - 1, numel(epochTypes)) + 1};
    EEG.event(k) = struct('type', ty, 'latency', (k - 1) * T + i0, 'epoch', k);
    EEG.epoch(k).event = k; EEG.epoch(k).eventtype = {ty}; EEG.epoch(k).eventlatency = {0};
end
end
