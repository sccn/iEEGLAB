function S = ieeglab_contrast(EEG, varargin)
% ieeglab_contrast() - Compare conditions at every contact, as ERPs are
%                      compared on the scalp: evoked responses, time-frequency
%                      power, or the power of a band, with permutation
%                      statistics over trials. Compute only;
%                      ieeglab_plot_contrast draws the result.
%
% Usage:
%   S = ieeglab_contrast(EEG, 'conditions', {'face', 'house'})                  % evoked responses
%   S = ieeglab_contrast(EEG, 'conditions', {'face', 'house'}, 'measure', 'band')     % 70-150 Hz
%   S = ieeglab_contrast(EEG, 'conditions', {'face', 'house'}, 'measure', 'timefreq', 'freqs', 4:2:40, 'cycles', 5)
%   S = ieeglab_contrast(EEG, 'conditions', {'face*', {'house', 'tool'}}, 'names', {'faces', 'things'})
%   S = ieeglab_contrast(EEG, 'conditions', {'face', 'house', 'tool'})          % three: does any differ?
%   S = ieeglab_contrast(EEG, 'conditions', {'gap1', 'gap2', 'gap3'}, 'values', log2([17 67 267]))   % a trend
%
% Options (name/value):
%   'conditions'  the conditions: one cell per condition, holding an event type
%                 (the event at time 0), a pattern with * ('FACES*'), or a cell of
%                 them to pool. CCEP data: stimulation sites. Differences are the
%                 first minus the second. Default: every event type, when there
%                 are two.
%   'names'       names of the conditions in figures and tables.
%   'measure'     'erp'      the data themselves, in uV (default)
%                 'timefreq' power at each frequency and time, dB
%                 'band'     power of a band over time, dB: the mean over its
%                            frequencies, each counting equally
%   'window'      [start end] ms tested. Default [0, end of the epoch].
%   'baseline'    [start end] ms, or 'none'. Subtracted from each trial: the mean
%                 of the data ('erp'), or of the dB power at that frequency, over
%                 the times whose whole window lies inside it. Default: 'none' for
%                 'erp' (Preprocess iEEG data has removed it already), [epoch
%                 start, 0] for power.
%   'band'        [low high] Hz, for 'band'. Default [70 150].
%   'freqs'       frequencies, Hz. Default 5:5:200 ('timefreq'), or those of them
%                 inside the band ('band'; every Hz when fewer than three are).
%   'tf_window', 'cycles', 'timestep'  as 'window', 'cycles' and 'timestep' of
%                 ieeglab_spectral (default: 0.2 s Hann window, every 10 ms).
%   'artifact_window'  CCEP data: [start end] ms around the pulse left out of the
%                 test. Default [-5 15]; [] keeps it.
%   'values'      one number per condition (a gap, a contrast level, a dose):
%                 instead of comparing the conditions, test the slope of the data
%                 on the value of each trial's condition, a linear regression over
%                 trials. diff and window_diff are then the slope, per unit of
%                 value. Default: none.
%   'tail'        two conditions, or 'values': 'both' (default), 'positive'
%                 (first above second, or a positive slope) or 'negative'.
%   'variance'    'welch' (default) or 'pooled' (the t and F of FieldTrip's
%                 indepsamplesT and indepsamplesF). See below.
%   'correct_time' correction over the times (and frequencies) of a contact:
%                 'cluster' (default), 'max', or 'mean': one test of the mean
%                 over the window (and the frequencies), as the mean amplitude
%                 of an ERP component.
%   'cluster_alpha' points with an uncorrected p below this form the clusters.
%                 Default 0.05.
%   'correct'     correction over contacts: 'fdr' (Benjamini-Hochberg, default),
%                 'by', 'bonferroni' or 'none'.
%   'alpha'       default 0.05
%   'n_perm'      permutations. Default 5000.
%   'min_trials'  fewest trials of a condition. Default 5.
%   'seed'        of the permutations. Default 1 (same result every run).
%   'max_mb'      memory per block, MB. Default 512.
%   'verbose'     default true
%
% The test. Trials are the unit, so the result is about this participant and
% these contacts. At each time (and frequency) the conditions are compared with
% Welch's t (two conditions) or Welch's F (more: does any condition differ?),
% each given as the z with the same p on its own Welch degrees of freedom
% (Wallace, 1959; Paulson, 1942). With 'values', the least-squares slope,
% which is a weighted sum of the condition means, over its standard error from
% each condition's own variance, on Welch-Satterthwaite degrees of freedom
% (Welch, 1947): with two conditions, Welch's t itself. 'pooled' gives the
% ordinary least-squares t (FieldTrip's indepsamplesregrT). The trials' condition labels are then shuffled, the same way for every
% contact, and the whole computation is repeated (Maris & Oostenveld, 2007).
%
%   Within a contact. 'cluster': neighbouring points (in time, and in frequency)
%   beyond the threshold, of the same sign, form a cluster; its mass is the sum
%   of their t (or F). Its p is the share of permutations whose largest cluster,
%   of either sign when 'tail' is 'both', is at least as heavy. 'max': each
%   point is compared with the largest t of each permutation. Both hold the
%   chance of any false result at a contact at alpha. A cluster says that the
%   conditions differ, not exactly when: its edges are not tested (Sassenhagen &
%   Draschkow, 2019). 'max' tests every point, with less power for long effects.
%
%   Over contacts. The p of a contact is that of its strongest cluster (or
%   point), corrected over contacts with 'correct'. At the R contacts kept out
%   of m tested, clusters are significant when their p is at most alpha R / m
%   (Benjamini & Bogomolov, 2014; alpha / m for 'bonferroni'): the choice of the
%   contacts is paid for, and the strongest cluster of a contact kept always
%   passes.
%
% Few or unequal trials. Every trial is used: a difference of means is not
% biased by unequal counts. With the pooled variance, a permutation test of the
% means is off its level when the counts and the variances both differ (the
% variability of brain responses often changes with the condition). Welch's t
% keeps it for enough trials (Janssen, 1997), and as z for fewer: on 1/f noise
% with 15 and 60 trials and twice the variance in the smaller condition, 5.8%
% of contacts passed at 0.05 with clusters of Welch's t and 9.2% with its
% maximum; with z, 4.8% and 5.3%. Pooled: 30% and 56%. Over seven designs (12
% to 400 trials, simulate_contrast_null), Welch's z gave 4.1% to 5.8%. For a
% trend ('values'), over five designs of 8 to 60 trials per condition with
% standard deviations up to three times larger in some conditions, Welch's slope
% gave 4.7% to 5.9% with clusters and 5.9% to 8.8% with the maximum statistic
% (most with 8 trials per condition); the least-squares t up to 50% and 79%. With few
% trials there
% are few ways to shuffle the labels: all of them are used when they are no more
% than n_perm + 1, and contacts whose smallest possible p cannot pass the
% correction are marked testable = false (ieeglab_testable).
%
% The labels must be exchangeable: conditions in random order. When they come in
% blocks, any slow change over the recording looks like a difference, and a
% warning says so.
%
% Contacts marked bad (chanlocs.status), without signal, or stimulated in one
% of the conditions (CCEP data) are not tested and not counted in the
% correction. NaN samples (blanked artifacts) are left out, trial by trial; a
% point needs 'min_trials' trials of every condition.
%
% Output S: measure, units, conditions (names), condition_types, labels,
% n_trials (per condition), times, freqs, mean (contacts x times x conditions,
% or contacts x freqs x times x conditions), sem (the same, not for
% 'timefreq'), diff (first minus second, or the slope with 'values'; else empty with
% more conditions), values, stat (z
% for Welch, t or F for pooled, at the points tested, NaN elsewhere), stat_name,
% threshold (that forms the clusters),
% mask (points of the significant clusters), cluster_level (largest p of a
% significant cluster), n_perm, exact, the options, and two tables:
%   contacts   channel, p (strongest cluster), p_adj, significant, testable,
%              window_diff (difference over the whole window, not selected: the
%              one to report as an effect size), and the strongest cluster's
%              start_ms, end_ms, cluster_diff.
%   clusters   every cluster: channel, sign, start_ms, end_ms, freq_low,
%              freq_high, peak_ms, peak_freq, mass, p, significant, mean_diff
%              (over its points: biased upward, since they were chosen for it).
% With 'max', the clusters are the runs of points that pass at their contact's
% level, with the smallest p among them; mass is the largest statistic. With
% 'mean', one cluster per contact covers the window; mass is its statistic.
%
% References:
%   Benjamini, Y., & Bogomolov, M. (2014). Selective inference on multiple
%   families of hypotheses. J. R. Stat. Soc. B, 76(1), 297-318.
%   https://doi.org/10.1111/rssb.12028
%   Janssen, A. (1997). Studentized permutation tests for non-i.i.d. hypotheses
%   and the generalized Behrens-Fisher problem. Stat. Probab. Lett., 36(1), 9-21.
%   https://doi.org/10.1016/S0167-7152(97)00043-6
%   Maris, E., & Oostenveld, R. (2007). Nonparametric statistical testing of EEG-
%   and MEG-data. J. Neurosci. Methods, 164(1), 177-190.
%   https://doi.org/10.1016/j.jneumeth.2007.03.024
%   Paulson, E. (1942). An approximate normalization of the analysis of variance
%   distribution. Ann. Math. Stat., 13(2), 233-235. https://doi.org/10.1214/aoms/1177731608
%   Sassenhagen, J., & Draschkow, D. (2019). Cluster-based permutation tests of
%   MEG/EEG data do not establish significance of effect latency or location.
%   Psychophysiology, 56(6), e13335. https://doi.org/10.1111/psyp.13335
%   Wallace, D. L. (1959). Bounds on normal approximations to Student's and the
%   chi-square distributions. Ann. Math. Stat., 30(4), 1121-1130.
%   https://doi.org/10.1214/aoms/1177706095
%   Welch, B. L. (1951). On the comparison of several mean values: An alternative
%   approach. Biometrika, 38(3-4), 330-336. https://doi.org/10.1093/biomet/38.3-4.330
%   Welch, B. L. (1947). The generalization of 'Student's' problem when several
%   different population variances are involved. Biometrika, 34(1-2), 28-35.
%   https://doi.org/10.1093/biomet/34.1-2.28
%
% Cedric Cannard, iEEGLAB, 2026

pos = @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0;
whole = @(x) pos(x) && x == round(x);
prob = @(x) pos(x) && x < 1;
pair = @(x) isnumeric(x) && numel(x) == 2 && all(isfinite(x)) && x(2) > x(1);
oneOf = @(list) @(x) (ischar(x) || isstring(x)) && any(strcmpi(x, list));
p = inputParser;
p.FunctionName = 'ieeglab_contrast';
p.addParameter('conditions', {}, @(x) iscell(x) || isstring(x));
p.addParameter('names', {}, @(x) iscell(x) || isstring(x));
p.addParameter('measure', 'erp', oneOf({'erp', 'timefreq', 'band'}));
p.addParameter('window', [], @(x) isempty(x) || pair(x));
p.addParameter('baseline', [], @(x) isempty(x) || pair(x) || ((ischar(x) || isstring(x)) && strcmpi(x, 'none')));
p.addParameter('band', [70 150], @(x) isempty(x) || pair(x));
p.addParameter('freqs', [], @(x) isempty(x) || (isnumeric(x) && all(isfinite(x(:)))));
p.addParameter('tf_window', [], @(x) isempty(x) || pos(x));
p.addParameter('cycles', [], @(x) isempty(x) || pos(x));
p.addParameter('timestep', 10, pos);
p.addParameter('artifact_window', [-5 15], @(x) isempty(x) || pair(x));
p.addParameter('values', [], @(x) isempty(x) || (isnumeric(x) && isvector(x) && all(isfinite(x))));
p.addParameter('tail', 'both', oneOf({'both', 'positive', 'negative'}));
p.addParameter('variance', 'welch', oneOf({'welch', 'pooled'}));
p.addParameter('correct_time', 'cluster', oneOf({'cluster', 'max', 'mean'}));
p.addParameter('cluster_alpha', 0.05, prob);
p.addParameter('correct', 'fdr', oneOf({'fdr', 'by', 'bonferroni', 'none'}));
p.addParameter('alpha', 0.05, prob);
p.addParameter('n_perm', 5000, whole);
p.addParameter('min_trials', 5, @(x) whole(x) && x >= 2);
p.addParameter('seed', 1);
p.addParameter('max_mb', 512, pos);
p.addParameter('verbose', true);
p.parse(varargin{:});
o = p.Results;
for f = {'measure', 'tail', 'variance', 'correct_time', 'correct'}, o.(f{1}) = lower(char(o.(f{1}))); end

if EEG.trials < 2
    error('ieeglab_contrast:needsEpochs', 'A contrast of conditions needs epoched data (Preprocess iEEG data, epoching).');
end
C = size(EEG.data, 1);
labels = {EEG.chanlocs.labels};
times = double(EEG.times(:))';

% ---------------- trials of each condition ----------------
isCCEP = strcmp(ieeglab_detect_mode(EEG), 'ccep');
[types, stimIdx] = ieeglab_epoch_sites(EEG);
[cond, names, condTypes] = local_conditions(types, o, isCCEP, EEG.chanlocs);
K = numel(names);
nC = accumarray(cond(cond > 0)', 1, [K 1])';
if any(nC < o.min_trials)
    error('ieeglab_contrast:fewTrials', 'Too few trials (at least %d per condition, ''min_trials''): %s.', o.min_trials, ...
        strjoin(compose('%s %d', string(names(:)), nC(:)), ', '));
end
trend = ~isempty(o.values);
if trend
    o.values = double(o.values(:))';
    if numel(o.values) ~= K
        error('ieeglab_contrast:values', 'Give one value per condition: %d conditions, %d values.', K, numel(o.values));
    end
    if numel(unique(o.values)) < 2, error('ieeglab_contrast:values', 'The values of the conditions must differ.'); end
end
if K > 2 && ~strcmp(o.tail, 'both') && ~trend
    error('ieeglab_contrast:tail', 'A one-sided test needs two conditions, or ''values'': with %d, F has no direction.', K);
end
[~, ep] = sort(cond); ep = ep(sum(cond == 0) + 1:end);        % epochs used, condition by condition (stable sort)
lab = cond(ep);
N = numel(ep);
local_check_order(cond(cond > 0), names, o.seed);

bad = false(C, 1);
if isfield(EEG.chanlocs, 'status')
    bad = cellfun(@(x) ~isempty(x) && strcmpi(char(string(x)), 'bad'), {EEG.chanlocs.status})';
end
stimC = false(C, 1);
if isCCEP, stimC(unique(vertcat(stimIdx{ep}))) = true; end
skip = bad | stimC;

% ---------------- window and baseline ----------------
if isempty(o.window), o.window = [0 times(end)]; end
if o.window(1) > times(end) || o.window(2) < times(1)
    error('ieeglab_contrast:window', 'The window %s ms lies outside the epoch (%g to %g ms).', mat2str(o.window), times(1), times(end));
end
step = 1000 / double(EEG.srate);
if o.window(1) < times(1) - step || o.window(2) > times(end) + step
    warning('ieeglab_contrast:windowClipped', 'The window %s ms goes beyond the epoch (%g to %g ms): only the part inside is tested.', ...
        mat2str(o.window), times(1), times(end));
end
isErp = strcmp(o.measure, 'erp');
noBase = ischar(o.baseline) || isstring(o.baseline) || (isempty(o.baseline) && isErp);
if noBase, o.baseline = 'none';
elseif isempty(o.baseline), o.baseline = [times(1) 0];
end
if ~noBase && o.baseline(2) > max(0, o.window(1))
    warning('ieeglab_contrast:baselineOverlap', 'The baseline %s ms holds times after the event: it removes part of the effect.', mat2str(o.baseline));
end

% ---------------- what is compared ----------------
D = struct('data', [], 'epochs', ep, 'o', o, 'noBase', noBase);  % what local_trials needs
if isErp
    toi = times; F = 1; freqs = []; units = 'uV';
    keepT = true(1, numel(toi));
    if isCCEP && ~isempty(o.artifact_window), keepT = toi < o.artifact_window(1) | toi > o.artifact_window(2); end
    if ~noBase
        D.inBase = toi >= o.baseline(1) & toi <= o.baseline(2);
        if ~any(D.inBase), error('ieeglab_contrast:noBaseline', 'No sample in the baseline %s ms.', mat2str(o.baseline)); end
    end
else
    units = 'dB';
    if strcmp(o.measure, 'band') && isempty(o.band), error('ieeglab_contrast:band', 'Give the band, [low high] Hz.'); end
    fAll = o.freqs;
    if isempty(fAll)
        fAll = 5:5:200;
        if strcmp(o.measure, 'band')
            fAll = fAll(fAll >= o.band(1) & fAll <= o.band(2));
            if numel(fAll) < 3, fAll = unique([o.band(1):o.band(2) o.band(2)]); end
        end
    elseif strcmp(o.measure, 'band')
        fAll = fAll(fAll >= o.band(1) & fAll <= o.band(2));
    end
    fAll = unique(double(fAll(:))');
    over = fAll >= double(EEG.srate) / 2 | fAll <= 0;
    if any(over) && ~all(over)
        warning('ieeglab_contrast:freqs', 'Frequencies left out (not between 0 and the Nyquist frequency, %g Hz): %s Hz.', ...
            double(EEG.srate) / 2, num2str(fAll(over)));
    end
    fAll = fAll(~over);
    if isempty(fAll), error('ieeglab_contrast:noFreqs', 'No frequency to analyse (band, ''freqs'', Nyquist frequency %g Hz).', double(EEG.srate) / 2); end
    % the epochs used, every contact: ieeglab_spectral needs the montage to know the stimulated contacts
    D.EEG = EEG; D.EEG.data = EEG.data(:, :, ep); D.EEG.trials = N; D.EEG.epoch = EEG.epoch(ep);
    D.freqs = fAll;
    P1 = local_power(D, 1);                                  % one contact: output times, frequencies
    toi = P1.times; freqs = P1.freqs;
    h = (P1.window_s - 1 / double(EEG.srate)) / 2 * 1000;    % half-window, ms
    if ~noBase
        D.inBase = toi >= o.baseline(1) + h(:) - 1e-6 & toi <= o.baseline(2) - h(:) + 1e-6;   % (freqs x times)
        none = ~any(D.inBase, 2);
        if all(none)
            error('ieeglab_contrast:noBaseline', ['No window fits inside the baseline %s ms: lengthen the epochs, shorten ' ...
                'the windows (''tf_window'', ''cycles''), or use ''baseline'', ''none''.'], mat2str(o.baseline));
        elseif any(none)
            warning('ieeglab_contrast:noBaselineFreq', 'No window fits inside the baseline %s ms at %s Hz: left out.', ...
                mat2str(o.baseline), num2str(freqs(none)));
            D.freqs = freqs(~none); freqs = D.freqs; D.inBase = D.inBase(~none, :);
        end
    end
    D.nF = numel(freqs);
    F = D.nF; if strcmp(o.measure, 'band'), F = 1; end
    keepT = true(1, numel(toi));
end
T = numel(toi);
inW = keepT & toi >= o.window(1) - 1e-6 & toi <= o.window(2) + 1e-6;
if ~any(inW), error('ieeglab_contrast:noWindow', 'No time to test in the window %s ms.', mat2str(o.window)); end
tw = find(inW); Tw = numel(tw);

% ---------------- permutations: the same for every contact ----------------
% G{j}: (patterns x trials), 1 where the trial is in condition j; row 1 is the data
nWays = exp(gammaln(N + 1) - sum(gammaln(nC + 1)));
exact = K == 2 && round(nWays) <= o.n_perm + 1;
if exact
    first = nchoosek(1:N, nC(1));                            % row 1: 1:nC(1), the data (trials are sorted)
    L = 2 * ones(size(first, 1), N);
    L(sub2ind(size(L), repmat((1:size(first, 1))', 1, nC(1)), first)) = 1;
else
    rs = RandStream('mt19937ar', 'Seed', o.seed);            % local: the global random stream is left alone
    [~, r] = sort(rand(rs, N, o.n_perm), 1);
    L = [lab; reshape(lab(r), N, o.n_perm)'];
end
nPat = size(L, 1);
% smallest p: relabelling conditions of equal size gives the same statistic (not when one-sided)
[~, ~, eq] = unique(nC);
same = prod(factorial(accumarray(eq(:), 1)));
if ~strcmp(o.tail, 'both') || trend, same = 1; end
pMin = same / nWays;
if ~exact, pMin = max(pMin, 1 / nPat); end

% ---------------- threshold of the points that form clusters ----------------
a = o.cluster_alpha; if (K == 2 || trend) && strcmp(o.tail, 'both'), a = a / 2; end
if strcmp(o.variance, 'welch')
    thr = sqrt(2) * erfcinv(2 * a);                          % z: the points whose own p is below cluster_alpha
elseif K == 2 || trend
    thr = local_tcrit(a, N - 2);
else
    thr = local_fcrit(a, K - 1, N - K);
end

% ---------------- contact by contact ----------------
M = nan(C, T * F, K); E = nan(C, T * F, K);
Z = nan(C, Tw * F);
pC = nan(C, 1); cl = cell(C, 1); cellP = cell(C, 1);
todo = find(~skip)';
nBlk = 1;
if ~isErp                                                    % contacts per call of ieeglab_spectral: single-trial power, single
    nBlk = max(1, floor(o.max_mb * 2^20 / (4 * 2 * D.nF * T * N)));
end
flat = false(C, 1);
for b0 = 1:nBlk:C                                            % every contact: bad ones are shown, not tested
    cc = b0:min(C, b0 + nBlk - 1);
    if isErp
        Yb = permute(double(EEG.data(cc, :, ep)), [3 2 1]);  % (trials x times x contacts)
        if ~noBase, Yb = Yb - mean(Yb(:, D.inBase, :), 2, 'omitnan'); end
    else
        Yb = local_power_trials(D, cc);                      % (trials x times*F x contacts), dB
    end
    for q = 1:numel(cc)
        c = cc(q);
        Y = Yb(:, :, q);
        for j = 1:K
            y = Y(lab == j, :); n = sum(isfinite(y), 1);
            M(c, :, j) = mean(y, 1, 'omitnan');
            E(c, :, j) = std(y, 0, 1, 'omitnan') ./ sqrt(n);
        end
        x = reshape(double(EEG.data(c, :, ep)), 1, []);
        flat(c) = ~(max(x) - min(x) > 1e-10 * max(abs(x)));  % no signal (also all NaN)
        if skip(c) || flat(c), continue; end
        W = reshape(Y, N, T, F); W = reshape(W(:, tw, :), N, Tw * F);   % the points tested, time first
        if strcmp(o.correct_time, 'mean')                    % one value per trial: its mean over the window
            [z, pc, cl{c}, cellP{c}] = local_contact(mean(W, 2, 'omitnan'), L, K, nC, [1 1], thr, o);
            z = repmat(z, 1, Tw * F); cellP{c} = repmat(cellP{c}, 1, Tw * F);
        else
            [z, pc, cl{c}, cellP{c}] = local_contact(W, L, K, nC, [Tw F], thr, o);
        end
        Z(c, :) = z; pC(c) = pc;
    end
end
skip = skip | flat | isnan(pC);

% ---------------- correction over contacts, then clusters of the contacts kept ----------------
ok = ~skip;
m = nnz(ok);
pAdj = nan(C, 1); testable = false(C, 1);
if m > 0
    pAdj(ok) = local_correct(pC(ok), o.correct);
    [testable(ok), msg] = ieeglab_testable(pC(ok), repmat(pMin, m, 1), ones(m, 1), @(x) local_correct(x, o.correct), o.alpha, 'contacts');
    if ~isempty(msg), warning('ieeglab_contrast:untestable', '%s', msg); end
end
sig = pAdj <= o.alpha;
testable = testable | sig;
R = nnz(sig);
switch o.correct
    case 'fdr',        level = o.alpha * R / m;
    case 'by',         level = o.alpha * R / (m * sum(1 ./ (1:m)));
    case 'bonferroni', level = o.alpha / m;
    case 'none',       level = o.alpha;
end
dif = []; if K == 2, dif = M(:, :, 1) - M(:, :, 2); end
if trend                                                     % slope over the trials, from the means: per unit of value
    dv = o.values - sum(nC .* o.values) / sum(nC);
    Mb = sum(M .* reshape(nC / sum(nC), 1, 1, K), 3);
    dif = sum((M - Mb) .* reshape(nC .* dv, 1, 1, K), 3) / sum(nC .* dv.^2);
end
[clusters, mask] = local_clusters(cl, cellP, Z, dif, sig, level, toi(tw), freqs, [T Tw F], tw, labels, o);

% ---------------- output ----------------
shape = @(A) reshape(A, C, T, []);                           % (contacts x times x conditions)
wd = nan(C, 1);
if ~isempty(dif)
    in = reshape(repmat(inW, 1, F), 1, T * F);
    wd = mean(dif(:, in), 2, 'omitnan');
end
full = nan(C, T * F); ix = reshape((0:F - 1) * T + tw(:), 1, []);
full(:, ix) = Z;
fm = false(C, T * F); fm(:, ix) = mask;
if strcmp(o.measure, 'timefreq')
    map = @(A) permute(reshape(A, C, T, F, []), [1 3 2 4]);  % (contacts x freqs x times x conditions)
    Mo = map(M); Eo = []; if ~isempty(dif), dif = map(dif); end
    full = map(full); fm = map(fm);
else
    Mo = shape(M); Eo = shape(E);
end
Tc = table(labels(:), pC, pAdj, sig, testable, wd, nan(C, 1), nan(C, 1), nan(C, 1), 'VariableNames', ...
    {'channel', 'p', 'p_adj', 'significant', 'testable', 'window_diff', 'start_ms', 'end_ms', 'cluster_diff'});
for c = find(sig)'                                           % its strongest cluster: smallest p, then largest mass
    k = find(strcmp(clusters.channel, labels{c}) & clusters.significant);
    if isempty(k), continue; end
    [~, b] = sortrows([clusters.p(k) -abs(clusters.mass(k))]);
    k = k(b(1));
    Tc.start_ms(c) = clusters.start_ms(k); Tc.end_ms(c) = clusters.end_ms(k); Tc.cluster_diff(c) = clusters.mean_diff(k);
end

S = struct('measure', o.measure, 'units', units, 'conditions', {names}, 'condition_types', {condTypes}, 'labels', {labels}, ...
    'n_trials', nC, 'times', toi, 'freqs', freqs, 'mean', Mo, 'sem', Eo, 'diff', dif, 'stat', full, ...
    'stat_name', local_if(strcmp(o.variance, 'welch'), 'z', local_if(K == 2 || trend, 't', 'F')), 'values', o.values, 'threshold', thr, 'mask', fm, 'contacts', Tc, 'clusters', clusters, 'cluster_level', level, ...
    'window', o.window, 'baseline', o.baseline, 'band', o.band, 'tail', o.tail, 'variance', o.variance, ...
    'correct_time', o.correct_time, 'cluster_alpha', o.cluster_alpha, 'correct', o.correct, 'alpha', o.alpha, ...
    'n_perm', nPat - 1, 'exact', exact, 'p_min', pMin, 'seed', o.seed, ...
    'bad', bad, 'stimulated', stimC, 'flat', flat, 'ccep', isCCEP);
if strcmp(o.measure, 'erp'), S.band = []; elseif strcmp(o.measure, 'timefreq'), S.band = []; end

if o.verbose
    what = struct('erp', 'evoked responses', 'timefreq', 'time-frequency power', 'band', sprintf('%g-%g Hz power', local_range(o.band)));
    fprintf('[contrast] %s: %s.\n', what.(o.measure), strjoin(compose('%s (%d trials)', string(names(:)), nC(:)), local_if(K == 2, ' against ', ', ')));
    fprintf('[contrast] %s ms, baseline %s; Welch or pooled: %s; %s over time, %s over contacts; %s.\n', mat2str(round(o.window, 1)), ...
        local_if(noBase, 'none', local_ms(o.baseline)), o.variance, local_if(strcmp(o.correct_time, 'max'), 'maximum statistic', local_if(strcmp(o.correct_time, 'mean'), 'mean over the window', 'clusters')), o.correct, ...
        local_if(exact, sprintf('all %d label assignments', nPat), sprintf('%d permutations', o.n_perm)));
    if trend
        fprintf('[contrast] Values %s: the slope differs from 0 at %d of %d contacts (alpha %g)%s.\n', mat2str(o.values, 4), R, m, o.alpha, ...
            local_top(Tc, 2, [units ' per unit']));
    else
        fprintf('[contrast] The conditions differ at %d of %d contacts (alpha %g)%s.\n', R, m, o.alpha, local_top(Tc, K, units));
    end
    if ~isempty(todo) && any(skip)
        fprintf('[contrast] Not tested: %d bad, %d stimulated, %d without signal.\n', nnz(bad), nnz(stimC & ~bad), nnz(skip & ~bad & ~stimC));
    end
    fprintf(['[contrast] Please cite: Maris, E., & Oostenveld, R. (2007). Nonparametric statistical testing of EEG- and\n' ...
             '           MEG-data. Journal of Neuroscience Methods, 164(1), 177-190.\n']);
end
end

% =============================== trials ===============================

function [cond, names, used] = local_conditions(types, o, isCCEP, chanlocs)
% cond: (1 x epochs) condition of each epoch, 0 for none; used: event types of each
u = unique(types(types ~= ""));
want = o.conditions;
if isstring(want), want = cellstr(want); end
want = reshape(want, 1, []);
if isempty(want)
    if numel(u) ~= 2
        error('ieeglab_contrast:conditions', 'Give the ''conditions'' to compare: the epochs hold %d event types (%s).', numel(u), ...
            strjoin(u(1:min(end, 12)), ', '));
    end
    want = cellstr(u);
end
K = numel(want);
if K < 2, error('ieeglab_contrast:conditions', 'A contrast needs at least two conditions.'); end
cond = zeros(1, numel(types)); names = cell(1, K); used = cell(1, K);
for j = 1:K
    w = want{j};
    if isnumeric(w), w = arrayfun(@num2str, w, 'UniformOutput', false); end     % numeric event codes
    w = strtrim(string(w)); w = w(:)';
    hit = false(1, numel(types));
    for s = w
        if contains(s, "*")
            re = regexptranslate('wildcard', char(s));
            h = ~cellfun(@isempty, regexp(cellstr(types), ['^' re '$'], 'once'));
            h = reshape(h, 1, []) & types ~= "";
        else
            if isCCEP, v = ieeglab_canonical_site(cellstr(s), chanlocs); else, v = s; end
            h = types == v;
        end
        if ~any(h)
            error('ieeglab_contrast:noCondition', 'No epoch of condition "%s". Event types of the epochs: %s%s.', s, ...
                strjoin(u(1:min(end, 12)), ', '), local_if(numel(u) > 12, ', ...', ''));
        end
        hit = hit | h;
    end
    if any(cond(hit) > 0)
        error('ieeglab_contrast:overlap', 'The same epochs are in two conditions (%s).', strjoin(unique(types(hit & cond > 0)), ', '));
    end
    cond(hit) = j;
    names{j} = char(strjoin(w, ' + '));
    used{j} = cellstr(unique(types(hit)));
end
if ~isempty(o.names)
    if numel(o.names) ~= K, error('ieeglab_contrast:names', 'Give one name per condition (%d).', K); end
    names = reshape(cellstr(o.names), 1, []);
end
if numel(unique(names)) < K, error('ieeglab_contrast:names', 'Two conditions have the same name.'); end
end

function local_check_order(seq, names, seed)
% Conditions in blocks: fewer changes of condition from trial to trial than in
% 1000 random orders (p = 1/1001) means the labels are not exchangeable.
rs = RandStream('mt19937ar', 'Seed', seed);
[~, r] = sort(rand(rs, numel(seq), 1000), 1);
changes = sum(diff(reshape(seq(r), numel(seq), 1000), 1, 1) ~= 0, 1);
if nnz(diff(seq) ~= 0) < min(changes)
    warning('ieeglab_contrast:blocks', ['The trials of %s come in blocks, not in random order. A slow change over the recording ' ...
        '(arousal, drift, electrode) then looks like a difference between conditions, and the permutation test cannot tell them apart.'], ...
        strjoin(string(names), ', '));
end
end

function P = local_power(D, ch)
% Single-trial power (uV^2) of contacts ch, from ieeglab_spectral
o = D.o;
P = ieeglab_spectral(D.EEG, 'type', 'timefreq', 'freqs', D.freqs, 'window', o.tf_window, 'cycles', o.cycles, 'timestep', o.timestep, ...
    'norm', 'none', 'band', [], 'artifact_window', o.artifact_window, 'keeptrials', true, 'channels', ch, 'max_mb', o.max_mb, 'verbose', false);
end

function Y = local_power_trials(D, ch)
% dB power minus the trial's baseline: (trials x times*freqs x contacts), or
% (trials x times x contacts) for a band. NaN where any frequency of the band
% is missing.
P = local_power(D, ch);
X = double(permute(P.trials, [4 3 2 1]));                    % (trials x times x freqs x contacts)
X(X <= 0) = NaN;
X = 10 * log10(X);
if ~D.noBase
    for k = 1:size(X, 3)
        X(:, :, k, :) = X(:, :, k, :) - mean(X(:, D.inBase(k, :), k, :), 2, 'omitnan');
    end
end
if strcmp(D.o.measure, 'band'), X = mean(X, 3); end
Y = reshape(X, size(X, 1), [], numel(ch));
end

% =============================== statistics ===============================

function [z, pc, cl, cellP] = local_contact(W, L, K, nC, grid, thr, o)
% One contact. W: (trials x points), points = times x freqs of grid, time first.
% L: (patterns x trials) condition of each trial, row 1 the data.
% z: statistic at each point; pc: p of the contact; cl: its clusters; cellP: p
% of each point ('max').
ok = isfinite(W);
keep = true(1, size(W, 2));
for j = 1:K, keep = keep & sum(ok(L(1, :) == j, :), 1) >= o.min_trials; end
W(~ok) = 0;
n = sum(ok, 1);
W = (W - sum(W, 1) ./ max(n, 1)) .* ok;                      % centred, so that the sums of squares lose no digits
tot = sum(W.^2, 1);
keep = keep & tot > 1e-20 * max([tot 0]);                    % a constant point has no statistic
z = nan(1, size(W, 2)); cellP = []; cl = struct('id', {}, 'mass', {}, 'p', {});
if ~any(keep), pc = NaN; return; end
kk = find(keep);
W = W(:, kk); ok = ok(:, kk); tot = tot(kk);
part = ~all(ok(:));                                          % some trials miss some points
W2 = W.^2; okd = double(ok);
if isempty(o.values) || strcmp(o.variance, 'welch')
    stat = @(Lb) local_stat(W, W2, okd, tot, Lb, K, nC, part, o.variance, o.values);
else
    stat = @(Lb) local_ols(W, okd, tot, Lb, o.values);
end
nPat = size(L, 1);
nb = max(1, floor(o.max_mb * 2^20 / (8 * 12 * numel(kk))));  % patterns per block
big = zeros(nPat, 1);
for b0 = 1:nb:nPat
    bb = b0:min(nPat, b0 + nb - 1);
    s = stat(L(bb, :));                                      % (patterns x points)
    switch o.tail
        case 'positive', s = max(s, 0);
        case 'negative', s = min(s, 0);
    end
    if b0 == 1
        z(kk) = stat(L(1, :));
        s1 = zeros(1, numel(z)); s1(kk) = s(1, :);
    end
    if ~strcmp(o.correct_time, 'cluster')
        big(bb) = max(abs(s), [], 2);
    else
        A = zeros(numel(z), numel(bb)); A(kk, :) = s';
        big(bb) = local_masses(A, grid, thr);
    end
end
at_least = @(v) mean(big >= v * (1 - 1e-9));                 % the data's own pattern is in big: p is never 0
pc = at_least(big(1));
if ~strcmp(o.correct_time, 'cluster')
    srt = sort(big);
    v = abs(s1(kk)) * (1 - 1e-9);
    cellP = nan(1, numel(z));
    cellP(kk) = arrayfun(@(x) nPat - nnz(srt < x), v) / nPat;
    cellP(s1 == 0) = NaN;
else
    [~, id, mass] = local_masses(s1', grid, thr);
    for k = 1:numel(mass)
        cl(k) = struct('id', find(id == k)', 'mass', mass(k) * local_sign(s1(find(id == k, 1))), 'p', at_least(mass(k)));
    end
end
end

function s = local_stat(W, W2, okd, tot, L, K, nC, part, variance, values)
% The statistic of each pattern (rows of L) at each point, by matrix products.
% The last condition's sums are the totals minus the others'.
J = size(L, 1); Q = size(W, 2);
Sg = cell(1, K); V = cell(1, K); n = cell(1, K);             % mean, variance and count of each condition
rs = zeros(J, Q); rq = repmat(tot, J, 1);
if part, rn = repmat(sum(okd, 1), J, 1); end
for j = 1:K
    if j < K
        G = double(L == j);
        a = G * W; b = G * W2;
        rs = rs - a; rq = rq - b;
        if part, n{j} = G * okd; rn = rn - n{j}; else, n{j} = nC(j); end
    else
        a = rs; b = rq;
        if part, n{j} = rn; else, n{j} = nC(j); end
    end
    Sg{j} = a ./ n{j};
    V{j} = max(b - a .* Sg{j}, 0) ./ (n{j} - 1);
end
tiny = 1e-12 * tot ./ max(sum(okd, 1) - 1, 1);               % a variance of zero (rounding) would give an infinite statistic
if ~isempty(values)                                          % slope: a linear contrast of the means, Welch (1947)
    nt = 0; m = 0;
    for j = 1:K, nt = nt + n{j}; m = m + n{j} * values(j); end
    m = m ./ nt; sxx = 0;
    for j = 1:K, sxx = sxx + n{j} .* (values(j) - m).^2; end
    b = 0; v = 0; dd = 0;
    for j = 1:K
        c = n{j} .* (values(j) - m) ./ sxx;                  % weight of the mean: the least-squares slope
        u = c.^2 .* V{j} ./ n{j};
        b = b + c .* Sg{j}; v = v + u; dd = dd + u.^2 ./ max(n{j} - 1, 1);
    end
    v = max(v, tiny .* max(sum(okd, 1), 1) ./ max(sxx, realmin));
    s = local_t2z(b ./ sqrt(v), v.^2 ./ max(dd, realmin));   % on its Welch-Satterthwaite df
elseif K == 2
    if strcmp(variance, 'welch')
        a1 = V{1} ./ n{1}; a2 = V{2} ./ n{2}; v = max(a1 + a2, tiny);
        df = v.^2 ./ max(a1.^2 ./ (n{1} - 1) + a2.^2 ./ (n{2} - 1), realmin);   % Welch-Satterthwaite
        s = local_t2z((Sg{1} - Sg{2}) ./ sqrt(v), df);
    else
        v = ((n{1} - 1) .* V{1} + (n{2} - 1) .* V{2}) ./ (n{1} + n{2} - 2) .* (1 ./ n{1} + 1 ./ n{2});
        s = (Sg{1} - Sg{2}) ./ sqrt(max(v, tiny));
    end
else
    nt = 0; for j = 1:K, nt = nt + n{j}; end
    if strcmp(variance, 'pooled')
        within = 0; between = 0;                             % the grand mean is 0: the data are centred
        for j = 1:K, within = within + (n{j} - 1) .* V{j}; between = between + n{j} .* Sg{j}.^2; end
        s = (between / (K - 1)) ./ max(within ./ (nt - K), tiny);
    else                                                     % Welch (1951)
        sw = 0; sm = 0; w = cell(1, K);
        for j = 1:K, w{j} = n{j} ./ max(V{j}, tiny); sw = sw + w{j}; sm = sm + w{j} .* Sg{j}; end
        sm = sm ./ sw; num = 0; lam = 0;
        for j = 1:K
            num = num + w{j} .* (Sg{j} - sm).^2;
            lam = lam + (1 - w{j} ./ sw).^2 ./ (n{j} - 1);
        end
        s = (num / (K - 1)) ./ (1 + 2 * (K - 2) / (K^2 - 1) * lam);
        s = local_f2z(s, K - 1, (K^2 - 1) ./ (3 * lam));      % Welch's F on its degrees of freedom, as z
    end
end
s(~isfinite(s)) = 0;                                         % a condition with fewer than 2 values at this point
end

function s = local_ols(W, okd, tot, L, v)
% 'values' with 'pooled': the ordinary least-squares t of the slope of the data
% on the value of each trial's condition (FieldTrip's indepsamplesregrT), for
% each pattern (rows of L) at each point. W is centred over the trials present
% at each point (sum 0), tot its sum of squares.
X = v(L);                                                    % (patterns x trials): value of each trial
x0 = X(1, :); X = (X - mean(x0)) / std(x0);                  % centred and scaled
n = sum(okd, 1);
S1 = X * okd; m = S1 ./ n;                                   % mean value over the trials present
Sxx = max(X.^2 * okd - m .* S1, 0);
Sxy = X * W;                                                 % sum (x - m) y = sum x y, as sum y = 0
b = Sxy ./ Sxx;
rss = max(tot - b .* Sxy, 0);
s = b .* Sxx ./ sqrt(max(rss .* Sxx ./ max(n - 2, 1), 1e-12 * tot .* Sxx ./ max(n, 1)));
s(~isfinite(s) | Sxx <= 0) = 0;
end

function [big, id, mass] = local_masses(A, grid, thr)
% Clusters of points beyond the threshold, of the same sign, that touch in time
% or in frequency. A: (points x patterns), points = times x freqs, time first.
% big: largest |mass| of each pattern; id: cluster of each point (0 = none);
% mass: |mass| of each cluster. Runs along time are found at once; runs of
% neighbouring frequencies that overlap are joined as a graph.
J = size(A, 2);
X = reshape(A, grid(1), grid(2) * J);                        % one column per frequency and pattern
sg = (X >= thr) - (X <= -thr);
on = sg ~= 0;
big = zeros(J, 1); id = zeros(size(A)); mass = zeros(0, 1);
if ~any(on, 'all'), return; end
start = on; start(2:end, :) = on(2:end, :) & sg(2:end, :) ~= sg(1:end - 1, :);
run = cumsum(start(:)); nRun = run(end); run(~on) = 0;
runs = reshape(run, grid(1), grid(2), J);
comp = (1:nRun)'; nComp = nRun;
if grid(2) > 1
    s3 = reshape(sg, grid(1), grid(2), J);
    lo = runs(:, 1:end - 1, :); hi = runs(:, 2:end, :);
    link = lo > 0 & hi > 0 & s3(:, 1:end - 1, :) == s3(:, 2:end, :);
    e = [lo(link) hi(link)];
    if ~isempty(e)
        e = e([true; any(diff(e, 1, 1) ~= 0, 2)], :);        % once per pair of runs
        comp = conncomp(graph(e(:, 1), e(:, 2), [], nRun))';
        nComp = max(comp);
    end
end
v = abs(X(on));
g = comp(run(on));
mass = accumarray(g, v, [nComp 1]);
col = repmat(reshape(repmat(1:J, grid(2), 1), 1, []), grid(1), 1);
pat = zeros(nComp, 1); pat(g) = col(on);
big = accumarray(pat, mass, [J 1], @max);
if nargout > 1, id(on) = g; end
end

function [Tcl, mask] = local_clusters(cl, cellP, Z, dif, sig, level, toi, freqs, sz, tw, labels, o)
% Table of the clusters of every contact, and the points of the significant ones
T = sz(1); Tw = sz(2); F = sz(3);
mask = false(numel(cl), Tw * F);
rows = {};
ix = reshape((0:F - 1) * T + tw(:), 1, []);                  % points tested, in the full time axis
if strcmp(o.measure, 'timefreq'), fq = freqs; else, fq = NaN; end
for c = 1:numel(cl)
    if ~strcmp(o.correct_time, 'cluster')
        if isempty(cellP{c}), continue; end
        lim = local_if(sig(c), level, 0);
        pass = cellP{c} <= lim;
        A = Z(c, :); A(isnan(A)) = 0;
        [~, id, ms] = local_masses((sign(A) .* pass)', [Tw F], 0.5);
        list = struct('id', {}, 'mass', {}, 'p', {});
        for k = 1:numel(ms)
            q = find(id == k)'; [~, b] = max(abs(A(q)));
            list(k) = struct('id', q, 'mass', A(q(b)), 'p', min(cellP{c}(q)));
        end
    else
        list = cl{c};
    end
    d = nan(1, Tw * F);
    if ~isempty(dif), d = dif(c, ix); end
    for k = 1:numel(list)
        q = list(k).id;
        [ti, fi] = ind2sub([Tw F], q);
        [~, b] = max(abs(Z(c, q)));
        s = sig(c) && list(k).p <= level * (1 + 1e-9);
        if s, mask(c, q) = true; end
        rows(end + 1, :) = {labels{c}, sign(list(k).mass), toi(min(ti)), toi(max(ti)), fq(min(fi)), fq(max(fi)), toi(ti(b)), fq(fi(b)), ...
            list(k).mass, list(k).p, s, mean(d(q), 'omitnan')}; %#ok<AGROW>
    end
end
vn = {'channel', 'sign', 'start_ms', 'end_ms', 'freq_low', 'freq_high', 'peak_ms', 'peak_freq', 'mass', 'p', 'significant', 'mean_diff'};
if isempty(rows)
    Tcl = table('Size', [0 12], 'VariableTypes', {'cell', 'double', 'double', 'double', 'double', 'double', 'double', 'double', 'double', 'double', ...
        'logical', 'double'}, 'VariableNames', vn);
else
    Tcl = cell2table(rows, 'VariableNames', vn);
end
end

function z = local_t2z(t, df)
% The z with the same p as t on df degrees of freedom (Wallace, 1959): within
% 2% of the exact z for df >= 4 and |z| < 5 (0.01 for df >= 6 and |z| < 3),
% and monotone. The permutations then compare statistics on one scale, whatever
% the variances and counts; betainc would be exact but 20 times slower.
z = sign(t) .* sqrt(df .* log1p(t.^2 ./ df)) .* (8 * df + 1) ./ (8 * df + 3);
end

function z = local_f2z(f, d1, d2)
% The z with the same upper-tail p as F on (d1, d2) degrees of freedom
% (Paulson, 1942), not below 0: only large F count against equal means. Within
% 0.025 of the exact z near the threshold (z = 1.645) for d2 >= 4.
a = 2 ./ (9 * d1); b = 2 ./ (9 * d2); c = f.^(1 / 3);
z = max(0, ((1 - b) .* c - (1 - a)) ./ sqrt(a + b .* c.^2));
end

function t = local_tcrit(a, df)
% t with upper-tail probability a (tinv needs a toolbox)
x = betaincinv(2 * a, df / 2, 0.5);
t = sqrt(df * (1 - x) / x);
end

function f = local_fcrit(a, d1, d2)
% F with upper-tail probability a
x = betaincinv(a, d1 / 2, d2 / 2, 'upper');
f = d2 / d1 * x / (1 - x);
end

function padj = local_correct(p, method)
% Adjusted p over contacts, as ieeglab_band_stats
n = numel(p);
padj = p;
switch method
    case 'bonferroni'
        padj = min(1, p * n);
    case {'fdr', 'by'}
        [ps, ord] = sort(p(:));
        q = ps .* n ./ (1:n)';
        if strcmp(method, 'by'), q = q * sum(1 ./ (1:n)); end
        padj(ord) = min(1, flipud(cummin(flipud(q))));
end
end

% =============================== text ===============================

function s = local_top(T, K, units)
% The contacts with the smallest p, then the largest difference over the window
s = '';
t = T(T.significant, :);
if isempty(t), return; end
[~, o] = sortrows([t.p -abs(t.window_diff)]);
t = t(o(1:min(end, 8)), :);
if K == 2, s = compose('%s %+.2g %s', string(t.channel), t.window_diff, units); else, s = string(t.channel); end
s = [': ' char(strjoin(s, ', ')) local_if(nnz(T.significant) > 8, ', ...', '')];
end

function s = local_sign(x)
if x < 0, s = -1; else, s = 1; end
end

function r = local_range(b)
if isempty(b), r = [NaN NaN]; else, r = b; end
end

function s = local_ms(b)
if isnumeric(b), s = [mat2str(round(b, 1)) ' ms']; else, s = char(b); end
end

function s = local_if(c, a, b)
if c, s = a; else, s = b; end
end
