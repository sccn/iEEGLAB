function out = adaptation_brands_ds004194(dataDir, nPerm, nBoot, nNull)
% adaptation_brands_ds004194() - Short-term adaptation to repeated images in
% ds004194, with iEEGLAB, against the findings of Brands et al. (2024).
%
% Usage:
%   out = adaptation_brands_ds004194(dataDir)            % 5000 permutations, 1000 bootstraps
%   out = adaptation_brands_ds004194(dataDir, 2000, 500)
%   out = adaptation_brands_ds004194(dataDir, 5000, 1000, 0)  % without the null check
%
% Data: as compare_brands_ds004194 (OpenNeuro ds004194, sub-p11 to sub-p14, task
% sixcatloctemporal, and the authors' derivatives
% derivatives/Brandsetal2024TemporalAdaptationECoG/data_subjects/
% electrodes_visuallyResponsive_manuallyAssigned.txt and
% electrodes_categorySelective_0-5.txt).
%
% Half of the trials show one image twice, 133 ms each, with one of six gaps
% (17, 33, 67, 133, 267 and 533 ms; events *-TWOPULSE-1 to -6). The response to
% the second image is smaller than to the first (repetition suppression), and
% recovers as the gap grows. Brands et al. reported, without numbers in the text:
% recovery that grows with the gap; responses in V1-V3 nearly recovered at 533
% ms while ventral and lateral occipitotemporal cortex (VOTC, LOTC) are still
% suppressed; and more suppression when the repeated image is of the contact's
% preferred category.
%
% Power: 50-200 Hz (0.1 s Hann windows, every 10 ms), geometric mean over 50 to
% 200 Hz without the line-noise harmonics, relative to its mean over the trials
% from -150 to -50 ms, as a fraction (Brands et al.: percent change).
%
% 1. A test over trials (ieeglab_contrast, every contact). Each two-image
%    trial is paired with a one-image 133 ms trial of the same category (at
%    random), both read from the second image's onset: their difference is the
%    response to the second image, trial by trial. Its mean from 0 to 500 ms is
%    tested against log2 of the gap ('values', 'correct_time' 'mean'),
%    one-sided: does the second response grow with the gap? Welch's slope,
%    false discovery rate over each participant's contacts. The one-image
%    trials are reused at every gap. The level of this test is checked on
%    nNull (default 5) random splits of the one-image trials in two halves,
%    the same test on their differences, where nothing grows with the gap
%    (out.null). (The total response of a two-image
%    trial does not do: two images 17 ms apart act as one longer image, and the
%    response grows less than in proportion to duration.)
% 2. Brands et al.'s recovery, on averages (not a test), at the contacts they
%    found visually responsive. The response to the
%    first image is the mean of the one-image 133 ms trials and of the two-image
%    trials before their second image; the response to the second image is the
%    two-image mean minus it, from the second onset. Recovery = its area from 0
%    to 580 ms over that of the first response. Per area, electrodes are
%    resampled (nBoot bootstraps), their time courses averaged, then recovery
%    computed, as in Brands et al.'s code (mkFigure5_6.py). Median and 68%
%    interval. Most V1-V3 contacts are in sub-p14 and most LOTC contacts in
%    sub-p11, so a difference between areas pooled over participants is also
%    a difference between participants: out.by_subject gives each
%    participant's recovery per area (per contact, averaged over gaps).
% 3. Preferred against non-preferred, at the contacts Brands et al. found
%    selective (d' >= 0.5): recovery averaged over the gaps, from the trials of
%    the preferred category and from those of the category with the smallest
%    one-image response (0 to 500 ms, scrambled images left out; Brands et al.:
%    the smallest d'). That category is chosen on the one-image trials of the
%    other durations, which do not enter the recovery: chosen on the same
%    trials, its first response is smaller by chance and its recovery larger.
%
% Output: out.null (subject, split, contacts, p < 0.05, significant after
% the correction), out.trend (every contact: subject, contact, area, responsive, p,
% p_adj, significant, slope of the second response per doubling of the gap,
% as a fraction of the baseline power), out.recovery (area,
% gap, median, low, high), out.overall (area: recovery averaged over gaps),
% out.by_subject (area, subject, contacts, median recovery averaged over gaps),
% out.preferred (preferred / nonpreferred: median, low, high; diff: preferred
% minus non-preferred, paired over the resampled contacts), out.n (contacts per
% area), out.curves (each contact's first and second responses).
%
% References:
%   Brands, A. M., et al. (2024). PLOS Computational Biology, 20(5), e1012161.
%   Groen, I., et al. (2025). Visual ECoG dataset (3.0.0). OpenNeuro.
%
% Cedric Cannard, iEEGLAB, 2026

if nargin < 2 || isempty(nPerm), nPerm = 5000; end
if nargin < 3 || isempty(nBoot), nBoot = 1000; end
if nargin < 4 || isempty(nNull), nNull = 5; end
subs = {'sub-p11', 'ses-nyuecog04'; 'sub-p12', 'ses-nyuecog01'; 'sub-p13', 'ses-nyuecog01'; 'sub-p14', 'ses-nyuecog01'};
cats = {'FACES', 'BODIES', 'BUILDINGS', 'OBJECTS', 'SCENES', 'SCRAMBLED'};
gaps = [17 33 67 133 267 533];                               % ms; the first image lasts 133 ms
der = fullfile(dataDir, 'derivatives', 'Brandsetal2024TemporalAdaptationECoG', 'data_subjects');
V = local_read(fullfile(der, 'electrodes_visuallyResponsive_manuallyAssigned.txt'));
B = local_read(fullfile(der, 'electrodes_categorySelective_0-5.txt'));
freqs = setdiff(50:10:200, [60 120 180]);
tau = 0:10:580;                                              % ms after an image onset: 300 samples at 512 Hz, as Brands et al.

rows = {}; curves = {}; nul = {};
conds = arrayfun(@(k) sprintf('gap%d', k), 1:6, 'UniformOutput', false);
for s = 1:size(subs, 1)
    EEG = local_epochs(dataDir, subs{s, 1}, subs{s, 2});
    lab = {EEG.chanlocs.labels}';
    [Y, t] = local_broadband(EEG, freqs);                    % (contacts x times x epochs)
    types = string(ieeglab_epoch_sites(EEG));
    % ---- 1. test over trials: second responses, paired ----
    E2 = local_pairs(EEG, Y, t, types, cats, gaps, 0);
    test = ['ieeglab_contrast(E2, ''conditions'', conds, ''values'', log2(gaps), ''window'', [0 500], ' ...
        '''correct_time'', ''mean'', ''tail'', ''positive'', ''n_perm'', nPerm)'];
    [~, S] = evalc(test);
    for r = 1:nNull                                          % the same test where nothing grows with the gap
        E2 = local_pairs(EEG, Y, t, types, cats, gaps, r);
        [~, S0] = evalc(test);
        nul(end + 1, :) = {subs{s, 1}, r, nnz(~isnan(S0.contacts.p)), nnz(S0.contacts.p < 0.05), nnz(S0.contacts.significant)}; %#ok<AGROW>
    end
    fprintf('%s: %d pairs per gap; the second response grows with the gap at %d of %d contacts\n', subs{s, 1}, ...
        round(mean(S.n_trials)), nnz(S.contacts.significant), nnz(~isnan(S.contacts.p)));
    [area, resp] = local_area(V, subs{s, 1}, lab);
    for e = 1:numel(lab)
        rows(end + 1, :) = {subs{s, 1}, lab{e}, area{e}, resp(e), S.contacts.p(e), S.contacts.p_adj(e), ...
            S.contacts.significant(e), S.contacts.window_diff(e)}; %#ok<AGROW>
    end
    % ---- 2, 3. Brands et al.'s recovery at their visually responsive contacts ----
    for e = find(resp)'
        pref = local_pref(B, subs{s, 1}, lab{e});
        sets = {'all', true(size(types))};
        if ~isempty(pref)
            sets(end + 1, :) = {'preferred', startsWith(types, [pref '-'])}; %#ok<AGROW>
            sets(end + 1, :) = {'nonpreferred', startsWith(types, [local_least(squeeze(Y(e, :, :)), t, types, cats) '-'])}; %#ok<AGROW>
        end
        for k = 1:size(sets, 1)
            [first, second] = local_isolate(squeeze(Y(e, :, :)), t, types, sets{k, 2}, gaps, tau);
            curves(end + 1, :) = {subs{s, 1}, lab{e}, area{e}, sets{k, 1}, first, second}; %#ok<AGROW>
        end
    end
    clear EEG E2 Y
end
out.null = cell2table(nul, 'VariableNames', {'subject', 'split', 'contacts', 'p05', 'significant'});
if nNull > 0
    fprintf('Null (one-image trials in two halves, %d splits): %d of %d contact tests at p < 0.05, %d significant\n', ...
        nNull, sum(out.null.p05), sum(out.null.contacts), sum(out.null.significant));
end
out.trend = cell2table(rows, 'VariableNames', {'subject', 'contact', 'area', 'responsive', 'p', 'p_adj', 'significant', 'slope_per_doubling'});

% ---------------- recovery per area, bootstrap over contacts ----------------
cv = cell2table(curves, 'VariableNames', {'subject', 'contact', 'area', 'trials', 'first', 'second'});
out.curves = cv;
rs = RandStream('mt19937ar', 'Seed', 1);
areas = {'V1-V3', 'VOTC', 'LOTC'};
rec = {}; ov = {}; nA = zeros(1, 3);
for a = 1:3
    k = find(strcmp(cv.area, areas{a}) & strcmp(cv.trials, 'all'));
    nA(a) = numel(k);
    if isempty(k), continue; end
    R = local_boot(cv(k, :), nBoot, rs);                     % (bootstraps x gaps)
    for g = 1:6, rec(end + 1, :) = [areas(a), {gaps(g)}, num2cell(prctile(R(:, g), [50 16 84]))]; end %#ok<AGROW>
    ov(end + 1, :) = [areas(a), num2cell(prctile(mean(R, 2), [50 16 84]))]; %#ok<AGROW>
end
out.recovery = cell2table(rec, 'VariableNames', {'area', 'gap_ms', 'median', 'low', 'high'});
out.overall = cell2table(ov, 'VariableNames', {'area', 'median', 'low', 'high'});
out.n = array2table(nA, 'VariableNames', strrep(areas, '-', '_'));
bs = {};
for a = 1:3
    for s = 1:size(subs, 1)
        k = find(strcmp(cv.area, areas{a}) & strcmp(cv.trials, 'all') & strcmp(cv.subject, subs{s, 1}));
        if isempty(k), continue; end
        r = arrayfun(@(i) mean(trapz(cv.second{i}, 2)) / trapz(local_row(cv.first, i)), k);
        bs(end + 1, :) = {areas{a}, subs{s, 1}, numel(k), median(r)}; %#ok<AGROW>
    end
end
out.by_subject = cell2table(bs, 'VariableNames', {'area', 'subject', 'n_contacts', 'median_recovery'});
pf = {};
kp = find(strcmp(cv.trials, 'preferred')); kn = find(strcmp(cv.trials, 'nonpreferred'));
if ~isempty(kp)
    st = rs.State; Rp = mean(local_boot(cv(kp, :), nBoot, rs), 2);
    rs.State = st; Rn = mean(local_boot(cv(kn, :), nBoot, rs), 2);   % the same contacts drawn for both
    pf = {'preferred', numel(kp), prctile(Rp, 50), prctile(Rp, 16), prctile(Rp, 84);
          'nonpreferred', numel(kn), prctile(Rn, 50), prctile(Rn, 16), prctile(Rn, 84);
          'diff', numel(kp), prctile(Rp - Rn, 50), prctile(Rp - Rn, 2.5), prctile(Rp - Rn, 97.5)};
end
out.preferred = cell2table(pf, 'VariableNames', {'trials', 'n_contacts', 'median', 'low', 'high'});
T = out.trend;
for a = 1:3
    k = strcmp(T.area, areas{a}) & T.responsive;
    fprintf('%-6s %2d responsive contacts: the second response grows with the gap at %d; median slope %.3f per doubling\n', areas{a}, ...
        nnz(k), nnz(k & T.significant), median(T.slope_per_doubling(k), 'omitnan'));
end
disp(out.overall); disp(out.by_subject); disp(out.preferred)
end

% --------------------------------------------------------------------------
function [Y, t] = local_broadband(EEG, freqs)
% Single-trial 50-200 Hz power of every contact: each frequency relative to its
% mean over the trials from -150 to -50 ms, geometric mean over frequencies, then
% relative to the mean of that over the same times, minus 1
C = EEG.nbchan; blk = 32; Y = [];
for c0 = 1:blk:C
    cc = c0:min(C, c0 + blk - 1);
    P = ieeglab_spectral(EEG, 'type', 'timefreq', 'freqs', freqs, 'window', 0.1, 'timestep', 10, 'norm', 'none', 'band', [], ...
        'keeptrials', true, 'channels', cc, 'verbose', false);
    X = double(P.trials);                                    % (contacts x freqs x times x epochs)
    X(X <= 0) = NaN;
    t = P.times(:)';
    inB = t >= -150 & t <= -50;
    X = X ./ mean(X(:, :, inB, :), [3 4], 'omitnan');        % each frequency on the same scale
    G = exp(mean(log(X), 2, 'omitnan'));                     % broadband: geometric mean over frequencies
    G = G ./ mean(G(:, :, inB, :), [3 4], 'omitnan') - 1;    % then relative to its own baseline (a log mean is below 1)
    if isempty(Y), Y = nan(C, numel(t), EEG.trials); end
    Y(cc, :, :) = permute(G, [1 3 4 2]);
end
end

function E2 = local_pairs(EEG, Y, t, types, cats, gaps, split)
% Epochs of second responses: each two-image trial minus a one-image 133 ms
% trial of the same category, both from the second onset (-100 to 500 ms).
% split > 0: a null instead, one half of the one-image trials minus the other
% half, split at random (seed split) at each gap
rs = RandStream('mt19937ar', 'Seed', max(1, split) + 100 * (split > 0));
tau = -100:10:500; on2 = 133 + gaps;
D = {}; lab = [];
for c = 1:numel(cats)
    one = find(types == [cats{c} '-ONEPULSE-4']);
    for g = 1:6
        if split > 0
            q = one(randperm(rs, numel(one))); n = floor(numel(one) / 2); two = q(1:n); o = q(n + 1:2 * n);
        else
            two = find(types == sprintf('%s-TWOPULSE-%d', cats{c}, g));
            n = min(numel(one), numel(two)); o = one(randperm(rs, numel(one), n)); two = two(randperm(rs, numel(two), n));
        end
        A = interp1(t, permute(Y(:, :, two), [2 1 3]), on2(g) + tau);   % (tau x contacts x pairs)
        R = interp1(t, permute(Y(:, :, o), [2 1 3]), on2(g) + tau);
        D{end + 1} = permute(A - R, [2 1 3]); lab = [lab repmat(g, 1, n)]; %#ok<AGROW>
    end
end
D = cat(3, D{:}); N = size(D, 3);
o = randperm(rs, N); D = D(:, :, o); lab = lab(o);           % in random order, as the trials were
E2 = eeg_emptyset;
E2.data = single(D); E2.srate = 100; E2.trials = N; E2.pnts = numel(tau); E2.nbchan = size(D, 1); E2.times = tau;
E2.xmin = tau(1) / 1000; E2.xmax = tau(end) / 1000; E2.chanlocs = EEG.chanlocs;
for k = 1:N
    ty = sprintf('gap%d', lab(k));
    E2.event(k).type = ty; E2.event(k).latency = (k - 1) * numel(tau) + find(tau == 0); E2.event(k).epoch = k;
    E2.epoch(k).event = k; E2.epoch(k).eventtype = ty; E2.epoch(k).eventlatency = 0;
end
end

function [first, second] = local_isolate(y, t, types, keep, gaps, tau)
% y: (times x epochs) of one contact. first: the response to the first image
% at tau; second: (gaps x tau) the response to the second image from its onset.
one = keep & endsWith(types, '-ONEPULSE-4');                 % one image, 133 ms
num = sum(y(:, one), 2, 'omitnan'); den = sum(isfinite(y(:, one)), 2);
on2 = 133 + gaps;
for g = 1:6                                                  % two-image trials, before their second image
    k = keep & endsWith(types, sprintf('-TWOPULSE-%d', g));
    before = t(:) < on2(g);
    num = num + sum(y(:, k), 2, 'omitnan') .* before; den = den + sum(isfinite(y(:, k)), 2) .* before;
end
ref = num ./ den;                                            % response to one image, every time
first = interp1(t, ref, tau);
second = nan(6, numel(tau));
for g = 1:6
    k = keep & endsWith(types, sprintf('-TWOPULSE-%d', g));
    d = mean(y(:, k), 2, 'omitnan') - ref;
    second(g, :) = interp1(t, d, on2(g) + tau);
end
end

function c = local_least(y, t, types, cats)
% The category, scrambled images left out, with the smallest one-image response,
% from the one-image trials other than 133 ms (those enter the recovery)
in = t >= 0 & t <= 500; m = inf(1, numel(cats));
for k = 1:numel(cats)
    if strcmp(cats{k}, 'SCRAMBLED'), continue; end
    sel = startsWith(types, [cats{k} '-ONEPULSE']) & ~endsWith(types, '-ONEPULSE-4');
    m(k) = mean(y(in, sel), 'all', 'omitnan');
end
[~, k] = min(m); c = cats{k};
end

function R = local_boot(cv, nBoot, rs)
% Recovery at each gap: contacts resampled, time courses averaged, then the
% area of the second response over that of the first (Brands et al., 2024)
F = cv.first; if iscell(F), F = vertcat(F{:}); end         % (contacts x tau)
S = cat(3, cv.second{:});                                    % (gaps x tau x contacts)
n = size(F, 1); R = zeros(nBoot, 6);
for b = 1:nBoot
    k = randi(rs, n, n, 1);
    f = mean(F(k, :), 1, 'omitnan'); s = mean(S(:, :, k), 3, 'omitnan');
    R(b, :) = trapz(s, 2)' / trapz(f);
end
end

function r = local_row(F, i)
if iscell(F), r = F{i}; else, r = F(i, :); end
end

function [area, resp] = local_area(V, sub, lab)
area = repmat({''}, numel(lab), 1); resp = false(numel(lab), 1);
for e = 1:numel(lab)
    i = find(strcmp(V.subject, sub) & strcmp(V.electrode, lab{e}), 1);
    if ~isempty(i), area{e} = V.varea{i}; resp(e) = true; end
end
end

function EEG = local_epochs(dataDir, sub, ses)
d = fullfile(dataDir, sub, ses, 'ieeg');
runs = dir(fullfile(d, '*task-sixcatloctemporal*_ieeg.vhdr'));
assert(~isempty(runs), 'No sixcatloctemporal run in %s', d);
for r = 1:numel(runs)
    [~, E] = evalc('ieeglab_import(fullfile(d, runs(r).name))');
    E = ieeglab_load(E, struct('event_field', 'trial_name'));
    [~, E] = evalc(['ieeglab_preprocess(E, struct(''apply_notch'', true, ''notch'', [60 120 180], ''apply_epoch'', true, ' ...
        '''epoch_window'', [-500 1500], ''remove_bad_channels'', true, ''apply_baseline'', true, ''baseline_period'', [-200 0]))']);
    ALL(r) = E; %#ok<AGROW>
end
if numel(ALL) > 1, [~, EEG] = evalc('pop_mergeset(ALL, 1:numel(ALL), 0)'); else, EEG = ALL; end
[~, EEG] = evalc('pop_ieeglab_reref(EEG, ''method'', ''car'')');
fprintf('%s: %d runs, %d contacts, %d epochs\n', sub, numel(runs), EEG.nbchan, EEG.trials);
end

function T = local_read(f)
% The authors' tables: a header line, then one row per electrode, space-separated
L = splitlines(strtrim(fileread(f)));
h = strsplit(strtrim(L{1}));
C = cellfun(@(x) strsplit(strtrim(x)), L(2:end), 'UniformOutput', false);
T = struct();
for k = 1:numel(h), T.(h{k}) = cellfun(@(c) c{k + 1}, C, 'UniformOutput', false); end   % column 1: row number
end

function p = local_pref(T, sub, contact)
p = '';
i = find(strcmp(T.subject, sub) & strcmp(T.electrode, contact), 1);
if ~isempty(i), p = T.preferred_cat{i}; end
end
