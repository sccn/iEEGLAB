function tests = test_ieeglab_contrast
% Contrasts of conditions (ieeglab_contrast) against brute-force computations,
% on effects put in on purpose, and on 1/f noise without any. Headless.
tests = functiontests(localfunctions);
end

function setupOnce(tc)
root = fileparts(fileparts(mfilename('fullpath')));
tc.assumeNotEmpty(which('eeglab'), 'EEGLAB is not on the MATLAB path.');
if isempty(which('pop_loadset')), evalc('eeglab nogui'); end
addpath(root); addpath(fullfile(root, 'functions'));
end

% ------------------------------------------------------------- effects found

function test_evoked_difference_is_found_where_it_was_put(tc)
% Contact 2: faces 200-300 ms larger; contact 3: houses larger; others none
fs = 250; rs = RandStream('mt19937ar', 'Seed', 4);
[EEG, lab, t] = local_noise(rs, fs, [-0.4 0.8], 12, [30 45], 1);
in = t >= 200 & t <= 300;
EEG.data(2, in, lab == 1) = EEG.data(2, in, lab == 1) + 2.5;
EEG.data(3, in, lab == 2) = EEG.data(3, in, lab == 2) + 2.5;
S = ieeglab_contrast(EEG, 'conditions', {'face', 'house'}, 'n_perm', 1000, 'verbose', false);
T = S.contacts;
tc.verifyTrue(all(T.significant([2 3])));
tc.verifyLessThanOrEqual(nnz(T.significant), 3);
tc.verifyEqual(S.n_trials, [30 45]);
k = S.clusters.significant & strcmp(S.clusters.channel, 'C2');
tc.verifyEqual(S.clusters.sign(k), 1);
tc.verifyLessThan(abs(S.clusters.start_ms(k) - 200), 40);
tc.verifyLessThan(abs(S.clusters.end_ms(k) - 300), 40);
tc.verifyEqual(S.clusters.mean_diff(k), 2.5, 'AbsTol', 1);
tc.verifyEqual(S.clusters.sign(S.clusters.significant & strcmp(S.clusters.channel, 'C3')), -1);
tc.verifyEqual(S.diff(2, :), S.mean(2, :, 1) - S.mean(2, :, 2), 'AbsTol', 1e-12);
tc.verifyTrue(all(isnan(S.stat(:, S.times < 0)), 'all'), 'Nothing is tested before the window.');
% swapping the conditions only changes the signs
B = ieeglab_contrast(EEG, 'conditions', {'house', 'face'}, 'n_perm', 1000, 'verbose', false);
tc.verifyEqual(B.stat, -S.stat, 'AbsTol', 1e-10);
tc.verifyTrue(isequal(B.contacts.significant, T.significant));
% one-sided
P = ieeglab_contrast(EEG, 'conditions', {'face', 'house'}, 'n_perm', 1000, 'tail', 'positive', 'verbose', false);
tc.verifyTrue(P.contacts.significant(2) && ~P.contacts.significant(3));
tc.verifyTrue(all(P.clusters.sign == 1));
end

function test_power_difference_in_time_frequency_and_band(tc)
% Contact 1: a 90 Hz burst at 200-500 ms, larger for faces, random phase
fs = 500; rs = RandStream('mt19937ar', 'Seed', 6);
[EEG, lab, t] = local_noise(rs, fs, [-0.5 0.8], 5, [25 35], 1);
in = t >= 200 & t <= 500;
for k = find(lab == 1), EEG.data(1, in, k) = EEG.data(1, in, k) + cos(2*pi*90*t(in)/1000 + 2*pi*rand(rs)); end
B = ieeglab_contrast(EEG, 'conditions', {'face', 'house'}, 'measure', 'band', 'band', [80 100], 'n_perm', 500, 'verbose', false);
tc.verifyTrue(B.contacts.significant(1));
tc.verifyEqual(size(B.mean), [5 numel(B.times) 2]);
tc.verifyGreaterThan(B.contacts.cluster_diff(1), 3);
F = ieeglab_contrast(EEG, 'conditions', {'face', 'house'}, 'measure', 'timefreq', 'freqs', 10:10:150, 'n_perm', 500, 'verbose', false);
tc.verifyEqual(size(F.mean), [5 15 numel(F.times) 2]);
tc.verifyTrue(F.contacts.significant(1));
k = find(F.clusters.significant & strcmp(F.clusters.channel, 'C1'), 1);
tc.verifyEqual(F.clusters.peak_freq(k), 90);
tc.verifyTrue(F.clusters.peak_ms(k) > 200 && F.clusters.peak_ms(k) < 500);
tc.verifyEqual(squeeze(F.mask(1, 9, :))' & F.times > 300 & F.times < 400, F.times > 300 & F.times < 400);
% the band is the mean of its frequencies
Q = ieeglab_contrast(EEG, 'conditions', {'face', 'house'}, 'measure', 'timefreq', 'freqs', 80:5:100, 'n_perm', 20, 'verbose', false);
tc.verifyEqual(squeeze(mean(Q.mean(1, :, :, 1), 2))', B.mean(1, :, 1), 'AbsTol', 1e-5);
end

% ------------------------------------------------------ same as brute force

function test_every_label_assignment_against_brute_force(tc)
% 5 and 6 trials: all 462 assignments. Statistic, cluster p and max p computed
% one assignment at a time, with a naive t and a naive search for clusters.
rs = RandStream('mt19937ar', 'Seed', 8);
[EEG, lab, t] = local_noise(rs, 100, [-0.2 0.6], 4, [5 6], 1);
EEG.data(1, t > 200 & t < 350, lab == 1) = EEG.data(1, t > 200 & t < 350, lab == 1) + 2;
w = warning('off', 'ieeglab_contrast:untestable'); back = onCleanup(@() warning(w));
in = t >= 0; A = nchoosek(1:11, 5);
for variance = {'welch', 'pooled'}
    S = ieeglab_contrast(EEG, 'conditions', {'face', 'house'}, 'variance', variance{1}, 'verbose', false);
    X = ieeglab_contrast(EEG, 'conditions', {'face', 'house'}, 'variance', variance{1}, 'correct_time', 'max', 'verbose', false);
    tc.verifyTrue(S.exact); tc.verifyEqual(S.n_perm, 461); tc.verifyEqual(S.p_min, 1 / 462, 'RelTol', 1e-9);
    for c = 1:4
        Y = squeeze(double(EEG.data(c, in, [find(lab == 1) find(lab == 2)])))';
        m = zeros(size(A, 1), 1); mx = m;
        for k = 1:size(A, 1)
            z = local_t(Y(A(k, :), :), Y(setdiff(1:11, A(k, :)), :), variance{1});
            if k == 1, z0 = z; end
            m(k) = local_naive_mass(z, S.threshold); mx(k) = max(abs(z));
        end
        tc.verifyEqual(S.stat(c, in), z0, 'AbsTol', 1e-9);
        tc.verifyEqual(S.contacts.p(c), mean(m >= m(1) - 1e-9), 'AbsTol', 1e-12);
        tc.verifyEqual(X.contacts.p(c), mean(mx >= mx(1) - 1e-9), 'AbsTol', 1e-12);
    end
end
end

function test_time_frequency_clusters_against_brute_force(tc)
% The same on time-frequency maps: clusters joined in time and in frequency
rs = RandStream('mt19937ar', 'Seed', 9);
EEG = local_noise(rs, 200, [-0.4 0.6], 3, [5 5], 1);
w = warning('off', 'ieeglab_contrast:untestable'); back = onCleanup(@() warning(w));
args = {'conditions', {'face', 'house'}, 'measure', 'timefreq', 'freqs', 20:10:80, 'timestep', 20, 'cluster_alpha', 0.2, 'verbose', false};
S = ieeglab_contrast(EEG, args{:});
tc.verifyEqual(S.p_min, 2 / 252, 'RelTol', 1e-9, 'Equal counts: the mirrored assignment gives the same |t|.');
P = ieeglab_spectral(EEG, 'type', 'timefreq', 'freqs', 20:10:80, 'timestep', 20, 'norm', 'none', 'keeptrials', true, 'verbose', false);
L = 10 * log10(double(P.trials));
hw = (P.window_s(1) - 1/200) / 2 * 1000;
L = L - mean(L(:, :, P.times <= -hw + 1e-6 & P.times >= EEG.times(1) + hw - 1e-6, :), 3);
in = P.times >= 0 & all(isfinite(reshape(L(1, 1, :, :), numel(P.times), [])), 2)';
ty = string({EEG.epoch.eventtype}); tr = [find(ty == "face") find(ty == "house")];
A = nchoosek(1:10, 5);
for c = 1:3
    Y = permute(L(c, :, in, tr), [4 2 3 1]);                 % trials x freqs x times
    m = zeros(size(A, 1), 1);
    for k = 1:size(A, 1)
        z = local_t(Y(A(k, :), :), Y(setdiff(1:10, A(k, :)), :), 'welch');
        z = reshape(z, size(Y, 2), size(Y, 3));
        if k == 1, z0 = z; end
        m(k) = local_naive_mass(z, S.threshold);
    end
    tc.verifyEqual(reshape(S.stat(c, :, in), size(z0)), z0, 'AbsTol', 1e-4);   % single-trial power is single precision
    tc.verifyEqual(S.contacts.p(c), mean(m >= m(1) - 1e-6), 'AbsTol', 1e-12);
    tc.verifyEqual(max([0; abs(S.clusters.mass(strcmp(S.clusters.channel, EEG.chanlocs(c).labels)))]), m(1), 'AbsTol', 1e-3);
end
end

function test_three_conditions(tc)
% F of three conditions: pooled = classical one-way F; with two conditions'
% worth of data, Welch's F reduces to t^2; an effect in one is found
rs = RandStream('mt19937ar', 'Seed', 10);
[EEG, lab, t] = local_noise(rs, 100, [-0.2 0.6], 6, [12 18 25], 1);
EEG.data(1, t > 200 & t < 400, lab == 3) = EEG.data(1, t > 200 & t < 400, lab == 3) + 2;
S = ieeglab_contrast(EEG, 'n_perm', 500, 'conditions', {'face', 'house', 'tool'}, 'variance', 'pooled', 'verbose', false);
tc.verifyEqual(S.stat_name, 'F'); tc.verifyEmpty(S.diff);
Y = squeeze(double(EEG.data(2, :, :)))'; g = mean(Y); ssb = 0; ssw = 0;
for j = 1:3, y = Y(lab == j, :); ssb = ssb + size(y, 1) * (mean(y) - g).^2; ssw = ssw + sum((y - mean(y)).^2); end
F = (ssb / 2) ./ (ssw / (55 - 3));
tc.verifyEqual(S.stat(2, t >= 0), F(t >= 0), 'RelTol', 1e-9);
W = ieeglab_contrast(EEG, 'n_perm', 500, 'conditions', {'face', 'house', 'tool'}, 'verbose', false);
v = zeros(3, numel(t)); mu = v;                              % Welch (1951), written out
for j = 1:3, y = Y(lab == j, :); mu(j, :) = mean(y); v(j, :) = size(y, 1) ./ var(y); end
sw = sum(v); mm = sum(v .* mu) ./ sw; nn = [12; 18; 25];
lam = sum((1 - v ./ sw).^2 ./ (nn - 1));
Fw = (sum(v .* (mu - mm).^2) / 2) ./ (1 + 2 / 8 * lam);
d2 = 8 ./ (3 * lam);                                        % (K^2 - 1) / (3 lam)
pw = betainc(d2 ./ (d2 + 2 * Fw), d2 / 2, 1);               % upper tail of F(2, d2)
zw = sqrt(2) * erfcinv(2 * pw);                              % its z, exact
q = t >= 0 & pw > 1e-6 & pw < 0.5;
tc.verifyEqual(W.stat_name, 'z');
tc.verifyEqual(W.stat(2, q), zw(q), 'AbsTol', 0.03, 'Welch''s F as z (Paulson, 1942)');
tc.verifyGreaterThanOrEqual(min(W.stat(2, t >= 0)), 0, 'Small F: z clipped at 0, only large F count.');
for Q = {S, W}
    tc.verifyTrue(Q{1}.contacts.significant(1));
    tc.verifyLessThanOrEqual(nnz(Q{1}.contacts.significant), 2);
    tc.verifyTrue(all(isnan(Q{1}.contacts.window_diff)));
end
tc.verifyError(@() ieeglab_contrast(EEG, 'conditions', {'face', 'house', 'tool'}, 'tail', 'positive'), 'ieeglab_contrast:tail');
end

function test_trend_against_regression(tc)
% 'values': the slope over trials. Pooled = the ordinary least-squares t;
% Welch = the slope as a contrast of the condition means over its Welch
% standard error, as z on its Welch-Satterthwaite df; with blanked samples
% too. A slope put in contact 1 is found, with its size and sign
rs = RandStream('mt19937ar', 'Seed', 21);
types = {'g1', 'g2', 'g3', 'g4'}; v = [17 67 133 533];
[EEG, lab, t] = local_noise(rs, 100, [-0.2 0.6], 6, [14 20 26 18], 1, types);
in = t > 200 & t < 400;
EEG.data(1, in, :) = EEG.data(1, in, :) + reshape(0.004 * v(lab), 1, 1, []);
EEG.data(3, t > 300 & t < 350, find(lab == 2, 4)) = NaN;     % blanked: a point's trials differ
for how = {'pooled', 'welch'}
    S = ieeglab_contrast(EEG, 'conditions', types, 'values', v, 'variance', how{1}, 'n_perm', 500, 'verbose', false);
    tc.verifyEqual(S.values, v); tc.verifyEqual(S.stat_name, local_if(strcmp(how{1}, 'welch'), 'z', 't'));
    for c = [2 3]
        Y = squeeze(double(EEG.data(c, :, :)))';
        for k = find(t >= 0 & mod(t, 50) == 0)
            y = Y(:, k); ok = isfinite(y); x = v(lab(ok))'; y = y(ok);
            [b, tt] = local_ols(x, y, how{1}, v(lab(ok))');
            tc.verifyEqual(S.stat(c, k), tt, 'AbsTol', 1e-9, sprintf('%s, contact %d, %g ms', how{1}, c, t(k)));
            if c == 2, tc.verifyEqual(S.diff(c, k), b, 'AbsTol', 1e-12); end
        end
    end
    tc.verifyTrue(S.contacts.significant(1), how{1});
    tc.verifyLessThanOrEqual(nnz(S.contacts.significant), 2, how{1});
    tc.verifyEqual(S.contacts.window_diff(1), 0.004 * mean(in(t >= 0)), 'AbsTol', 0.002);
end
P = ieeglab_contrast(EEG, 'conditions', types, 'values', v, 'tail', 'positive', 'n_perm', 500, 'verbose', false);
N = ieeglab_contrast(EEG, 'conditions', types, 'values', v, 'tail', 'negative', 'n_perm', 500, 'verbose', false);
tc.verifyTrue(P.contacts.significant(1)); tc.verifyFalse(N.contacts.significant(1));
tc.verifyError(@() ieeglab_contrast(EEG, 'conditions', types, 'values', v(1:3)), 'ieeglab_contrast:values');
tc.verifyError(@() ieeglab_contrast(EEG, 'conditions', types, 'values', [1 1 1 1]), 'ieeglab_contrast:values');
end

function test_mean_over_the_window(tc)
% 'correct_time' 'mean': one test per contact, on each trial's mean over the
% window; the statistic is that of the means, the cluster covers the window
rs = RandStream('mt19937ar', 'Seed', 23);
[EEG, lab, t] = local_noise(rs, 100, [-0.2 0.6], 5, [25 35], 1);
EEG.data(1, t > 100 & t < 300, lab == 1) = EEG.data(1, t > 100 & t < 300, lab == 1) + 1;
S = ieeglab_contrast(EEG, 'conditions', {'face', 'house'}, 'window', [100 300], 'correct_time', 'mean', 'n_perm', 500, 'verbose', false);
in = t >= 100 & t <= 300;
for c = 1:5
    y = squeeze(mean(double(EEG.data(c, in, :)), 2));
    tc.verifyEqual(S.stat(c, in), repmat(local_t(y(lab == 1), y(lab == 2), 'welch'), 1, nnz(in)), 'AbsTol', 1e-9);
end
tc.verifyTrue(S.contacts.significant(1)); tc.verifyLessThanOrEqual(nnz(S.contacts.significant), 2);
k = strcmp(S.clusters.channel, 'C1');
tc.verifyEqual(nnz(k), 1); tc.verifyEqual([S.clusters.start_ms(k) S.clusters.end_ms(k)], [100 300]);
tc.verifyTrue(all(S.mask(1, in)) && ~any(S.mask(1, ~in)));
types = {'face', 'house', 'tool'};                            % with a trend
[EEG, lab] = local_noise(rs, 100, [-0.2 0.6], 3, [20 20 20], 1, types);
EEG.data(2, t > 100 & t < 300, :) = EEG.data(2, t > 100 & t < 300, :) + reshape(0.5 * lab, 1, 1, []);
S = ieeglab_contrast(EEG, 'conditions', types, 'values', [1 2 3], 'window', [100 300], 'correct_time', 'mean', 'n_perm', 500, 'verbose', false);
y = squeeze(mean(double(EEG.data(2, in, :)), 2));
[~, z] = local_ols(lab', y, 'welch', lab');
tc.verifyEqual(S.stat(2, find(in, 1)), z, 'AbsTol', 1e-9);
tc.verifyTrue(S.contacts.significant(2));
end

function test_null_trend_with_unequal_variances(tc)
% No slope, but the extreme values vary three times as much and have fewer
% trials: Welch's slope stays near its level (clusters 4.7% to 5.9%, maximum
% 5.9% to 8.8% over five such designs), the least-squares t does not
rs = RandStream('mt19937ar', 'Seed', 22);
types = {'g1', 'g2', 'g3', 'g4'};
[EEG, lab] = local_noise(rs, 100, [-0.2 0.8], 800, [10 40 40 10], 1, types);
EEG.data(:, :, lab == 1 | lab == 4) = 3 * EEG.data(:, :, lab == 1 | lab == 4);
for how = {'cluster', 'max'}
    W = ieeglab_contrast(EEG, 'conditions', types, 'values', 1:4, 'correct_time', how{1}, 'n_perm', 400, 'verbose', false);
    P = ieeglab_contrast(EEG, 'conditions', types, 'values', 1:4, 'correct_time', how{1}, 'n_perm', 400, 'variance', 'pooled', 'verbose', false);
    fp = mean(W.contacts.p <= 0.05);                         % standard error 0.008
    tc.verifyGreaterThan(fp, 0.025, how{1}); tc.verifyLessThan(fp, local_if(strcmp(how{1}, 'max'), 0.1, 0.075), how{1});
    tc.verifyGreaterThan(mean(P.contacts.p <= 0.05), 0.3, how{1});
end
end

function test_thresholds_without_a_toolbox(tc)
% Critical values of t and F (from published tables)
rs = RandStream('mt19937ar', 'Seed', 11);
EEG = local_noise(rs, 50, [-0.1 0.3], 1, [6 6 11], 1);
a = {'n_perm', 10, 'verbose', false, 'correct', 'none'};
w = warning('off', 'ieeglab_contrast:untestable'); back = onCleanup(@() warning(w));
S = ieeglab_contrast(EEG, 'conditions', {'face', 'house'}, a{:}, 'variance', 'pooled');
tc.verifyEqual(S.threshold, 2.228139, 'AbsTol', 1e-5, 't, 10 df, 0.05 two-sided');
S = ieeglab_contrast(EEG, 'conditions', {'face', 'house'}, 'tail', 'positive', a{:}, 'variance', 'pooled');
tc.verifyEqual(S.threshold, 1.812461, 'AbsTol', 1e-5, 't, 10 df, 0.05 one-sided');
S = ieeglab_contrast(EEG, 'conditions', {'face', 'house', 'tool'}, a{:}, 'variance', 'pooled');
tc.verifyEqual(S.threshold, 3.492828, 'AbsTol', 1e-5, 'F, 2 and 20 df, 0.05');
S = ieeglab_contrast(EEG, 'conditions', {'face', 'house'}, a{:});
tc.verifyEqual(S.threshold, 1.959964, 'AbsTol', 1e-5, 'Welch: z, 0.05 two-sided');
S = ieeglab_contrast(EEG, 'conditions', {'face', 'house', 'tool'}, a{:});
tc.verifyEqual(S.threshold, 1.644854, 'AbsTol', 1e-5, 'Welch: z, 0.05 one-sided (F)');
% Wallace's z against the exact one, 4 to 60 degrees of freedom
[tt, df] = ndgrid(linspace(0.5, 12, 60), [4 6 10 20 60]);
ze = sqrt(2) * erfcinv(betainc(df ./ (df + tt.^2), df / 2, 0.5));
zw = sqrt(df .* log1p(tt.^2 ./ df)) .* (8 * df + 1) ./ (8 * df + 3);
k = ze < 5; tc.verifyLessThan(max(abs(zw(k) - ze(k)) ./ ze(k)), 0.025, 'Within 2.5% of the exact z.');
end

% ------------------------------------------------------- nothing to be found

function test_null_evoked_with_1f_noise_and_unequal_trials(tc)
% 1/f noise, 12 against 40 trials, baseline removed (the variance grows after
% it): 5 % of the contacts below 0.05, whatever the correction over time
rs = RandStream('mt19937ar', 'Seed', 12);
EEG = local_noise(rs, 100, [-0.3 0.8], 800, [12 40], 1);
for how = {'cluster', 'max'}
    S = ieeglab_contrast(EEG, 'conditions', {'face', 'house'}, 'baseline', [-200 0], 'correct_time', how{1}, 'n_perm', 400, 'verbose', false);
    fp = mean(S.contacts.p <= 0.05);                          % standard error 0.008
    tc.verifyGreaterThan(fp, 0.025, how{1}); tc.verifyLessThan(fp, 0.075, how{1});
    tc.verifyLessThanOrEqual(nnz(S.contacts.significant), 3);
end
end

function test_null_power_with_1f_noise_and_unequal_trials(tc)
% The same for time-frequency power and band power, with a short baseline
rs = RandStream('mt19937ar', 'Seed', 13);
EEG = local_noise(rs, 200, [-0.4 0.7], 400, [10 30], 1);
S = ieeglab_contrast(EEG, 'conditions', {'face', 'house'}, 'measure', 'timefreq', 'freqs', 10:10:80, 'timestep', 20, 'n_perm', 300, 'verbose', false);
B = ieeglab_contrast(EEG, 'conditions', {'face', 'house'}, 'measure', 'band', 'band', [40 80], 'timestep', 20, 'n_perm', 300, 'verbose', false);
for Q = {S, B}
    fp = mean(Q{1}.contacts.p <= 0.05);                       % standard error 0.011
    tc.verifyGreaterThan(fp, 0.015, Q{1}.measure); tc.verifyLessThan(fp, 0.085, Q{1}.measure);
end
end

function test_null_with_unequal_trials_and_variances(tc)
% No difference of means, but the condition with fewer trials varies twice as
% much: Welch's t as z keeps its level, the pooled variance does not
rs = RandStream('mt19937ar', 'Seed', 14);
[EEG, lab] = local_noise(rs, 100, [-0.2 0.8], 800, [15 60], 1);
EEG.data(:, :, lab == 1) = 2 * EEG.data(:, :, lab == 1);
for how = {'cluster', 'max'}
    W = ieeglab_contrast(EEG, 'conditions', {'face', 'house'}, 'correct_time', how{1}, 'n_perm', 400, 'verbose', false);
    P = ieeglab_contrast(EEG, 'conditions', {'face', 'house'}, 'correct_time', how{1}, 'n_perm', 400, 'variance', 'pooled', 'verbose', false);
    tc.verifyLessThan(mean(W.contacts.p <= 0.05), 0.075, how{1});
    tc.verifyGreaterThan(mean(P.contacts.p <= 0.05), 0.15, how{1});
end
end

% ------------------------------------------------- contacts, trials, options

function test_bad_flat_and_blanked_contacts(tc)
rs = RandStream('mt19937ar', 'Seed', 15);
[EEG, lab, t] = local_noise(rs, 100, [-0.2 0.6], 6, [20 20], 1);
[EEG.chanlocs.status] = deal('good'); EEG.chanlocs(2).status = 'bad';
EEG.data(3, :, :) = 7;                                       % no signal
EEG.data(4, :, :) = NaN;
EEG.data(5, t > 100 & t < 150, :) = NaN;                     % blanked in every trial
EEG.data(5, t > 300 & t < 350, find(lab == 1, 17)) = NaN;    % and here in all but 3 trials of one condition
EEG.data(6, t > 300 & t < 350, find(lab == 1, 5)) = NaN;     % 15 trials left: tested
S = ieeglab_contrast(EEG, 'conditions', {'face', 'house'}, 'n_perm', 200, 'verbose', false);
tc.verifyTrue(all(isnan(S.contacts.p(2:4))) && all(isfinite(S.contacts.p([1 5 6]))));
tc.verifyTrue(~any(S.contacts.significant(2:4)) && ~any(S.contacts.testable(2:4)));
tc.verifyTrue(all(isfinite(S.mean(2, :, 1))), 'A bad contact is still shown.');
tc.verifyTrue(all(isnan(S.stat(5, (t > 100 & t < 150) | (t > 300 & t < 350)))));
tc.verifyTrue(all(isfinite(S.stat(6, t >= 0))));
y = squeeze(double(EEG.data(6, t == 320, :)));
tc.verifyEqual(S.stat(6, t == 320), local_t(y(lab' == 1 & isfinite(y)), y(lab == 2), 'welch'), 'AbsTol', 1e-9);
end

function test_conditions_patterns_pools_and_errors(tc)
rs = RandStream('mt19937ar', 'Seed', 16);
EEG = local_noise(rs, 100, [-0.2 0.6], 3, [10 10 10 10], 1, {'FACE-1', 'FACE-2', 'HOUSE-1', 'TOOL-1'});
a = {'n_perm', 50, 'verbose', false}; f = @(c, varargin) ieeglab_contrast(EEG, 'conditions', c, a{:}, varargin{:});
A = f({'FACE*', {'HOUSE-1', 'TOOL-1'}}, 'names', {'faces', 'things'});
B = f({{'FACE-1', 'FACE-2'}, {'HOUSE*', 'TOOL*'}});
tc.verifyEqual(A.n_trials, [20 20]); tc.verifyEqual(A.stat, B.stat);
tc.verifyEqual(A.conditions, {'faces', 'things'});
tc.verifyEqual(A.condition_types{1}, {'FACE-1', 'FACE-2'});
tc.verifyError(@() f({'FACE', 'HOUSE-1'}), 'ieeglab_contrast:noCondition');       % the whole name, not a part of it
tc.verifyError(@() f({'FACE*', 'FACE-1'}), 'ieeglab_contrast:overlap');
tc.verifyError(@() f({}), 'ieeglab_contrast:conditions');
tc.verifyError(@() f({'FACE-1'}), 'ieeglab_contrast:conditions');
tc.verifyError(@() f({'FACE-1', 'FACE-2'}, 'min_trials', 11), 'ieeglab_contrast:fewTrials');
tc.verifyError(@() f({'FACE-1', 'FACE-2'}, 'window', [5000 6000]), 'ieeglab_contrast:window');
tc.verifyError(@() f({'FACE-1', 'FACE-2'}, 'measure', 'timefreq', 'cycles', 50), 'ieeglab_spectral:epochTooShort');
tc.verifyError(@() f({'FACE-1', 'FACE-2'}, 'measure', 'band', 'band', [5 45], 'tf_window', 0.3), 'ieeglab_contrast:noBaseline');
tc.verifyError(@() f({'FACE-1', 'FACE-2'}, 'measure', 'spectrum'), 'MATLAB:InputParser:ArgumentFailedValidation');
C = EEG; C.trials = 1; C.data = EEG.data(:, :, 1); C.epoch = EEG.epoch(1);
tc.verifyError(@() ieeglab_contrast(C, 'conditions', {'FACE-1', 'FACE-2'}), 'ieeglab_contrast:needsEpochs');
end

function test_few_trials_are_said_not_testable(tc)
% 5 + 5 trials: the smallest p is 2/252, above 0.05/20: one contact alone
% cannot pass the correction over 20 contacts
rs = RandStream('mt19937ar', 'Seed', 17);
EEG = local_noise(rs, 100, [-0.2 0.4], 20, [5 5], 1);
w = warning('off', 'ieeglab_contrast:untestable'); back = onCleanup(@() warning(w));
S = ieeglab_contrast(EEG, 'conditions', {'face', 'house'}, 'correct', 'bonferroni', 'verbose', false);
tc.verifyFalse(any(S.contacts.testable));
tc.verifyFalse(any(S.contacts.significant));
end

function test_conditions_in_blocks_are_reported(tc)
rs = RandStream('mt19937ar', 'Seed', 18);
EEG = local_noise(rs, 100, [-0.2 0.4], 2, [20 20], 1);
run = @(E) ieeglab_contrast(E, 'conditions', {'face', 'house'}, 'n_perm', 20, 'correct', 'none', 'verbose', false);
w = warning('off', 'ieeglab_contrast:untestable'); back = onCleanup(@() warning(w));
tc.verifyWarningFree(@() run(EEG));
for k = 1:40, EEG.epoch(k).eventtype = 'face'; end
for k = 21:40, EEG.epoch(k).eventtype = 'house'; end
tc.verifyWarning(@() run(EEG), 'ieeglab_contrast:blocks');
end

function test_stimulated_contacts_are_not_tested(tc)
% CCEP data: the sites are the conditions; contacts of either site are left out
rs = RandStream('mt19937ar', 'Seed', 19);
EEG = local_noise(rs, 200, [-0.4 0.6], 6, [12 12], 1, {'RA1-RA2', 'RA3-RA4'});
for k = 1:6, EEG.chanlocs(k).labels = sprintf('RA%d', k); end
S = ieeglab_contrast(EEG, 'conditions', {'RA2-RA1', 'RA3-RA4'}, 'n_perm', 100, 'verbose', false);
tc.verifyTrue(S.ccep);
tc.verifyEqual(S.stimulated', [true true true true false false]);
tc.verifyTrue(all(isnan(S.contacts.p(1:4))) && all(isfinite(S.contacts.p(5:6))));
tc.verifyTrue(all(isnan(S.stat(5, S.times >= -5 & S.times <= 15))), 'The artifact is not tested.');
B = ieeglab_contrast(EEG, 'conditions', {'RA2-RA1', 'RA3-RA4'}, 'measure', 'band', 'band', [50 80], 'n_perm', 100, 'verbose', false);
tc.verifyTrue(all(isnan(B.contacts.p(1:4))) && all(isfinite(B.contacts.p(5:6))));
tc.verifyTrue(all(isnan(B.stat(5, B.times < 100))), 'Windows that reach the artifact are not tested.');
end

function test_seed_blocks_and_random_stream(tc)
% Same result with another block size; the global random stream is left alone
rs = RandStream('mt19937ar', 'Seed', 20);
EEG = local_noise(rs, 200, [-0.4 0.6], 5, [10 14], 1);
a = {'conditions', {'face', 'house'}, 'measure', 'timefreq', 'freqs', 20:20:80, 'n_perm', 300, 'verbose', false};
rng(3); s0 = rng;
A = ieeglab_contrast(EEG, a{:});
tc.verifyEqual(rng, s0);
B = ieeglab_contrast(EEG, a{:}, 'max_mb', 0.5);
tc.verifyEqual(B.contacts.p, A.contacts.p);
tc.verifyEqual(B.mean, A.mean, 'AbsTol', 1e-9);
end

function test_spectral_channels_option(tc)
rs = RandStream('mt19937ar', 'Seed', 21);
EEG = local_noise(rs, 200, [-0.4 0.6], 5, [6 6], 1);
for type = {'timefreq', 'spectrum'}
    a = {'type', type{1}, 'freqs', 20:20:80, 'band', [20 60], 'verbose', false};
    if strcmp(type{1}, 'spectrum'), a{4} = [2 80]; end
    A = ieeglab_spectral(EEG, a{:}); B = ieeglab_spectral(EEG, a{:}, 'channels', [4 2]);
    tc.verifyEqual(B.power, A.power([4 2], :, :), 'RelTol', 1e-9);
    tc.verifyEqual(B.labels, A.labels([4 2])); tc.verifyEqual(B.band_value, A.band_value([4 2]), 'RelTol', 1e-9);
end
tc.verifyError(@() ieeglab_spectral(EEG, 'channels', 9), 'ieeglab_spectral:channels');
end

% ------------------------------------------------- dialog line and figure

function test_pop_history_replays_and_figure_values(tc)
% The history line re-runs the same analysis (pooled conditions, patterns);
% the figure opens on the contact with the smallest p and draws its values
rs = RandStream('mt19937ar', 'Seed', 21);
[EEG, lab, t] = local_noise(rs, 100, [-0.2 0.6], 5, [15 12 14], 1, {'face-1', 'face-2', 'house'});
EEG.data(3, t > 150 & t < 350, lab <= 2) = EEG.data(3, t > 150 & t < 350, lab <= 2) + 1.5;
call = ['pop_ieeglab_contrast(EEG, ''conditions'', {''face*'', {''house''}}, ''names'', {''faces'', ''houses''}, ' ...
    '''n_perm'', 300, ''plot'', false)'];
[~, E, com] = evalc(call);
tc.verifyEqual(com, ['EEG = ' call ';']);
tc.verifyEqual(E.ieeglab.contrast.n_trials, [27 14]);
evalc(com);
tc.verifyEqual(EEG.ieeglab.contrast.contacts, E.ieeglab.contrast.contacts);
S = E.ieeglab.contrast;
info = ieeglab_plot_contrast(E, S, 'draw', false);
tc.verifyEqual(info.channel, 'C3');
tc.verifyTrue(all(info.clusters.significant) && height(info.clusters) >= 1);
tc.verifyEqual(info.all_stat, S.stat, 'Evoked responses: panel B is S.stat itself.');
tc.verifyEqual(info.all_significant, S.mask);
info = ieeglab_plot_contrast(E, S, 'draw', false, 'channel', 'C5');
tc.verifyEqual(info.index, 5);
tc.verifyError(@() ieeglab_plot_contrast(E, S, 'draw', false, 'channel', 'C9'), 'ieeglab_plot_contrast:channel');
% the tables go out with Export results
d = tempname; mkdir(d); gone = onCleanup(@() rmdir(d, 's'));
evalc('ieeglab_export(E, d, struct(''formats'', {{''tsv''}}, ''prefix'', ''x''))');
C = readtable(fullfile(d, 'x_desc-contrastcontacts_ieeglab.tsv'), 'FileType', 'text', 'Delimiter', '\t');
K = readtable(fullfile(d, 'x_desc-contrastclusters_ieeglab.tsv'), 'FileType', 'text', 'Delimiter', '\t');
tc.verifyEqual(height(C), 5); tc.verifyEqual(height(K), height(S.clusters));
tc.verifyEqual(C.p, S.contacts.p, 'RelTol', 1e-6);
% time-frequency: over frequency, the statistic farthest from 0 at each time
T = ieeglab_contrast(E, 'conditions', {'face*', 'house'}, 'measure', 'timefreq', 'freqs', 10:10:40, 'n_perm', 100, 'verbose', false);
info = ieeglab_plot_contrast(E, T, 'draw', false);
A = reshape(T.stat, size(T.stat, 1), numel(T.freqs), []); A(isnan(A)) = 0;
q = isfinite(info.all_stat) & ~info.all_significant;
B = squeeze(max(abs(A), [], 2));
tc.verifyEqual(abs(info.all_stat(q)), B(q), 'AbsTol', 1e-12);
end

% =============================== helpers ===============================

function t = local_t(a, b, variance)
% Pooled: Student's t. Welch: Welch's t as the z of the same p on the Welch-
% Satterthwaite degrees of freedom (Wallace, 1959)
na = size(a, 1); nb = size(b, 1);
if strcmp(variance, 'welch')
    ua = var(a, 0, 1) / na; ub = var(b, 0, 1) / nb;
    t = (mean(a, 1) - mean(b, 1)) ./ sqrt(ua + ub);
    df = (ua + ub).^2 ./ (ua.^2 / (na - 1) + ub.^2 / (nb - 1));
    t = sign(t) .* sqrt(df .* log1p(t.^2 ./ df)) .* (8 * df + 1) ./ (8 * df + 3);
else
    v = ((na - 1) * var(a, 0, 1) + (nb - 1) * var(b, 0, 1)) / (na + nb - 2) * (1 / na + 1 / nb);
    t = (mean(a, 1) - mean(b, 1)) ./ sqrt(v);
end
end

function [b, t] = local_ols(x, y, variance, g)
% Slope of y on x with an intercept, and its t: ordinary least squares
% (pooled), or Welch (1947): the slope as a contrast of the means of the groups
% g, its variance from each group's own, as z on Welch-Satterthwaite df
n = numel(y); D = [ones(n, 1) x]; beta = D \ y; e = y - D * beta; b = beta(2);
sxx = sum((x - mean(x)).^2);
if strcmp(variance, 'pooled')
    t = b / sqrt(sum(e.^2) / (n - 2) / sxx);
else
    u = 0; dd = 0;
    for k = unique(g)'
        yk = y(g == k); nk = numel(yk); ck = nk * (k - mean(x)) / sxx;
        uk = ck^2 * var(yk) / nk; u = u + uk; dd = dd + uk^2 / (nk - 1);
    end
    t = b / sqrt(u); df = u^2 / dd;
    t = sign(t) .* sqrt(df .* log1p(t.^2 ./ df)) .* (8 * df + 1) ./ (8 * df + 3);
end
end

function out = local_if(c, a, b)
if c, out = a; else, out = b; end
end

function big = local_naive_mass(z, thr)
% Heaviest cluster of a map, by flood fill; points touch along rows and columns
big = 0;
for s = [1 -1]
    left = s * z >= thr;
    while any(left(:))
        k = find(left, 1); todo = k; left(k) = false; m = 0;
        while ~isempty(todo)
            k = todo(end); todo(end) = []; m = m + abs(z(k));
            [r, c] = ind2sub(size(z), k);
            for d = [0 0 1 -1; 1 -1 0 0]
                q = [r c] + d';
                if all(q >= 1 & q <= size(z)) && left(q(1), q(2)), left(q(1), q(2)) = false; todo(end + 1) = sub2ind(size(z), q(1), q(2)); end %#ok<AGROW>
            end
        end
        big = max(big, m);
    end
end
end

function [EEG, lab, ms] = local_noise(rs, fs, lim, C, n, expo, types)
% Epochs of 1/f^expo noise (power), unit SD, conditions in random order
if nargin < 7, types = {'face', 'house', 'tool'}; end
t = round(lim(1) * fs):round(lim(2) * fs); N = sum(n); L = 8 * numel(t);
f = [0:L/2, -(L/2 - 1):-1]' * fs / L; g = max(abs(f), 0.5).^(-expo / 2);
X = zeros(C, numel(t), N);
for k = 1:N
    y = real(ifft(fft(randn(rs, L, C)) .* g)); s = randi(rs, L - numel(t));
    X(:, :, k) = y(s + (1:numel(t)), :)';
end
X = X / std(X(:));
lab = repelem(1:numel(n), n); lab = lab(randperm(rs, N));
ms = t / fs * 1000;
EEG = eeg_emptyset;
EEG.data = X; EEG.srate = fs; EEG.trials = N; EEG.pnts = numel(t); EEG.nbchan = C; EEG.times = ms;
EEG.xmin = ms(1) / 1000; EEG.xmax = ms(end) / 1000;
for c = 1:C, EEG.chanlocs(c).labels = sprintf('C%d', c); end
for k = 1:N
    EEG.event(k).type = types{lab(k)}; EEG.event(k).latency = (k - 1) * numel(t) + find(t == 0); EEG.event(k).epoch = k;
    EEG.epoch(k).event = k; EEG.epoch(k).eventtype = types{lab(k)}; EEG.epoch(k).eventlatency = 0;
end
end
