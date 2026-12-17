function out = validate_contrast_ds004194(dataDir, nPerm)
% validate_contrast_ds004194() - Contrast of conditions (ieeglab_contrast)
%       against FieldTrip's ft_timelockstatistics and ft_freqstatistics on a
%       public visual experiment: OpenNeuro ds004194 (Groen et al., 2022; Brands
%       et al., 2024), participant p12, six image categories.
%
% Usage:
%   out = validate_contrast_ds004194('C:\data\ds004194')          % about 20 minutes
%   out = validate_contrast_ds004194('C:\data\ds004194', 500)     % fewer permutations
%   EEG = validate_contrast_ds004194('C:\data\ds004194', 'data')  % the preprocessed epochs only
%
% Download (165 MB): the files of sub-p12/ses-nyuecog01/ieeg whose names hold
% "sixcatloctemporal", its electrodes.tsv and coordsystem.json, from
%   https://openneuro.org/datasets/ds004194   (CC0)
% Needs FieldTrip (EEGLAB's Fieldtrip-lite plugin is enough) and, as EEGLAB
% itself to read the recording, the bva-io plugin.
%
% Why this dataset: raw BIDS data (BrainVision), ECoG and depth contacts, bad
% contacts labelled, categories in random order, 96 trials each; and faces
% against buildings is a difference known to exist in ventral visual cortex.
%
% Three comparisons:
%   1  Same trials, same statistic. The epochs prepared by iEEGLAB go through
%      both: faces (96 trials) against buildings (96), and faces against the five
%      other categories (480), for evoked responses, 70-150 Hz power over time
%      and time-frequency power. Pooled variance, clusters: the t values, the
%      mass of every cluster, its p and the contacts below 0.05.
%   2  Each toolbox from the raw files with its own functions: reading, line
%      noise (iEEGLAB: sines fitted; FieldTrip: band-stop filters), common
%      average, epochs, baseline, transform, statistics.
%   3  Welch's variance (iEEGLAB's default) against the pooled one.
% Two-sided, FieldTrip compares positive clusters with the largest positive
% cluster of each permutation and negative with negative, and doubles the p
% (cfg.correcttail = 'prob'); iEEGLAB compares each cluster with the largest of
% either sign. These are two definitions, so their p differ. One-sided (faces
% above buildings) they are one definition: the p then differ only by the
% random permutations (out.one_sided, in standard errors of their difference).
%
% Output out: tables same_input, one_sided, whole_path and welch, and the
% contrasts.
%
% Cedric Cannard, iEEGLAB, 2026

if nargin < 2 || isempty(nPerm), nPerm = 2000; end
onlyData = ischar(nPerm) || isstring(nPerm);
ieegDir = fullfile(dataDir, 'sub-p12', 'ses-nyuecog01', 'ieeg');
runs = dir(fullfile(ieegDir, '*task-sixcatloctemporal*_ieeg.vhdr'));
assert(numel(runs) == 4, 'Expected the 4 runs of task sixcatloctemporal in %s', ieegDir);
EEG = local_ieeglab_epochs(ieegDir, runs);
if onlyData, out = EEG; return; end

ftPath = which('ft_defaults');
if isempty(ftPath)                                           % EEGLAB's plugin, when not on the path
    g = dir(fullfile(fileparts(which('eeglab')), 'plugins', 'Fieldtrip*', 'ft_defaults.m'));
    assert(~isempty(g), 'FieldTrip is needed (EEGLAB: File > Manage EEGLAB extensions > Fieldtrip-lite).');
    addpath(g(1).folder);
end
ft_defaults;
ft_warning('off', 'all');

window = [0 800]; base = [-300 0]; freqs = 70:10:150; tfFreqs = [8:4:40 50:10:150];
contrasts = {{'FACES*', 'BUILDINGS*'}, {'FACES*', {'BODIES*', 'BUILDINGS*', 'OBJECTS*', 'SCENES*', 'SCRAMBLED*'}}};
tags = {'faces - buildings', 'faces - others'};
names = {{'faces', 'buildings'}, {'faces', 'others'}};

% ---------------- 1. the same trials ----------------
data = local_to_fieldtrip(EEG);
rows = {}; out = struct(); welch = {}; onesided = {};
for c = 1:2
    cond = local_design(EEG, contrasts{c});
    for measure = {'erp', 'band', 'timefreq'}
        a = {'conditions', contrasts{c}, 'names', names{c}, 'measure', measure{1}, 'window', window, 'n_perm', nPerm, 'verbose', false};
        switch measure{1}
            case 'erp',      a = [a {'baseline', 'none'}]; %#ok<AGROW> removed in the preprocessing
            case 'band',     a = [a {'baseline', base, 'band', [70 150], 'freqs', freqs}]; %#ok<AGROW>
            case 'timefreq', a = [a {'baseline', base, 'freqs', tfFreqs, 'timestep', 20}]; %#ok<AGROW>
        end
        t0 = tic; P = ieeglab_contrast(EEG, a{:}, 'variance', 'pooled'); tP = toc(t0);
        W = ieeglab_contrast(EEG, a{:});
        X = local_ft_input(EEG, data, measure{1}, P, a);                % the same trials, the same values
        t0 = tic; F = local_fieldtrip(X, cond, measure{1}, P, nPerm); tF = toc(t0);
        rows(end + 1, :) = [tags(c) measure {P.n_trials} local_compare(P, F) {tP tF}]; %#ok<AGROW>
        welch(end + 1, :) = [tags(c) measure {nnz(P.contacts.significant) nnz(W.contacts.significant) ...
            nnz(P.contacts.significant & W.contacts.significant)}]; %#ok<AGROW>
        if c == 1                                            % one-sided: both toolboxes use the same distribution
            P1 = ieeglab_contrast(EEG, a{:}, 'variance', 'pooled', 'tail', 'positive');
            F1 = local_fieldtrip(X, cond, measure{1}, P1, nPerm, 1);
            ok = isfinite(P1.contacts.p) & isfinite(F1.p);
            dp = P1.contacts.p(ok) - F1.p(ok);              % two independent sets of permutations:
            pm = (P1.contacts.p(ok) + F1.p(ok)) / 2;         % standard error of their difference
            se = sqrt(2 * pm .* (1 - pm) / nPerm + 1e-12);
            onesided(end + 1, :) = {measure{1}, nnz(ok), median(abs(dp)), max(abs(dp)), max(abs(dp) ./ se), ...
                nnz(P1.contacts.p(ok) <= 0.05), nnz(F1.p(ok) <= 0.05)}; %#ok<AGROW>
        end
        key = matlab.lang.makeValidName([strrep(tags{c}, ' - ', '_') '_' measure{1}]);
        out.contrasts.(key) = W;
    end
end
out.same_input = cell2table(rows, 'VariableNames', {'contrast', 'measure', 'trials', 'max_diff_t', 'contacts', 'clusters', 'clusters_same_points', ...
    'max_rel_diff_mass', 'median_diff_p', 'max_diff_p', 'contacts_p05_ieeglab', 'contacts_p05_fieldtrip', 'same_decision', 'seconds_ieeglab', 'seconds_fieldtrip'});
out.one_sided = cell2table(onesided, 'VariableNames', {'measure', 'contacts', 'median_diff_p', 'max_diff_p', 'max_diff_in_se', ...
    'contacts_p05_ieeglab', 'contacts_p05_fieldtrip'});
out.welch = cell2table(welch, 'VariableNames', {'contrast', 'measure', 'significant_pooled', 'significant_welch', 'both'});
fprintf('\n1. Same trials, same statistic (pooled variance, %d permutations):\n', nPerm); disp(out.same_input);
fprintf('   One-sided (faces above buildings), where both p have one definition:\n'); disp(out.one_sided);

% ---------------- 2. each toolbox from the raw files ----------------
raw = local_fieldtrip_from_raw(ieegDir, runs, {EEG.chanlocs(~local_bad(EEG)).labels});
condR = local_category_design(raw.trialname);
rows = {};
for measure = {'erp', 'band'}
    a = {'conditions', contrasts{1}, 'names', names{1}, 'measure', measure{1}, 'window', window, 'n_perm', nPerm, 'verbose', false, 'variance', 'pooled'};
    if strcmp(measure{1}, 'band'), a = [a {'baseline', base, 'freqs', freqs}]; end %#ok<AGROW>
    P = ieeglab_contrast(EEG, a{:});
    F = local_fieldtrip(local_ft_own(raw, measure{1}, P, base), condR, measure{1}, P, nPerm);
    X = local_compare(P, F);
    good = isfinite(P.stat) & isfinite(F.t);
    r = corrcoef(P.stat(good), F.t(good));
    rows(end + 1, :) = [tags(1) measure {r(1, 2)} X(2) X(8:10)]; %#ok<AGROW>
end
out.whole_path = cell2table(rows, 'VariableNames', {'contrast', 'measure', 'r_t', 'contacts', 'contacts_p05_ieeglab', 'contacts_p05_fieldtrip', 'same_decision'});
fprintf('2. Each toolbox from the raw files:\n'); disp(out.whole_path);
fprintf('3. Contacts after the false discovery rate, pooled or Welch variance (iEEGLAB):\n'); disp(out.welch);
end

% =============================== iEEGLAB ===============================

function EEG = local_ieeglab_epochs(d, runs)
for r = 1:numel(runs)
    E = ieeglab_import(fullfile(d, runs(r).name));
    E = ieeglab_load(E, struct('event_field', 'trial_name'));
    E = ieeglab_preprocess(E, struct('apply_notch', true, 'notch', [60 120 180], 'apply_epoch', true, 'epoch_window', [-500 1000], ...
        'apply_car', true, 'car_method', 'car', 'apply_baseline', true, 'baseline_method', 'mean', 'baseline_period', [-200 0]));
    if r == 1, ALL = E; else, ALL(r) = E; end %#ok<AGROW>
end
EEG = pop_mergeset(ALL, 1:numel(runs), 0);
EEG.setname = 'ds004194 sub-p12 six categories';
EEG = eeg_checkset(EEG, 'eventconsistency');
end

function b = local_bad(EEG)
b = strcmpi({EEG.chanlocs.status}, 'bad');
end

function cond = local_design(EEG, want)
% 1 and 2 for the trials of the two conditions, 0 for the others
cond = local_category_design(ieeglab_epoch_sites(EEG));
if numel(want{2}) == 5, cond(cond == 0) = 2; end
end

function cond = local_category_design(types)
cond = zeros(1, numel(types));
cond(startsWith(string(types), 'FACES')) = 1;
cond(startsWith(string(types), 'BUILDINGS')) = 2;
end

% =============================== FieldTrip ===============================

function data = local_to_fieldtrip(EEG)
good = ~local_bad(EEG);
data = struct('label', {reshape({EEG.chanlocs(good).labels}, [], 1)}, 'fsample', EEG.srate);
for k = 1:EEG.trials
    data.trial{k} = double(EEG.data(good, :, k)); data.time{k} = EEG.times / 1000;
end
data.sampleinfo = (0:EEG.trials - 1)' * EEG.pnts + [1 EEG.pnts];
end

function data = local_fieldtrip_from_raw(d, runs, good)
% The recording read, filtered, re-referenced and cut by FieldTrip alone
all = cell(1, numel(runs)); names = {};
for r = 1:numel(runs)
    f = fullfile(d, runs(r).name);
    ev = readtable(strrep(f, '_ieeg.vhdr', '_events.tsv'), 'FileType', 'text', 'Delimiter', '\t');
    cfg = []; cfg.dataset = f; cfg.continuous = 'yes';
    cfg.bsfilter = 'yes'; cfg.bsfreq = [58 62; 118 122; 178 182]; cfg.feedback = 'no';
    [~, x] = evalc('ft_preprocessing(cfg)');
    x.label = regexprep(x.label, '(?<=\D)(\d)$', '0$1');     % G1 -> G01, as in channels.tsv
    cfg = []; cfg.channel = good; cfg.reref = 'yes'; cfg.refchannel = 'all'; cfg.refmethod = 'avg'; cfg.feedback = 'no';
    [~, x] = evalc('ft_preprocessing(cfg, x)');
    s = round(ev.onset * x.fsample) + 1;
    cfg = []; cfg.trl = [s + round(-0.5 * x.fsample), s + round(x.fsample) - 1, repmat(round(-0.5 * x.fsample), numel(s), 1)];
    [~, x] = evalc('ft_redefinetrial(cfg, x)');
    cfg = []; cfg.demean = 'yes'; cfg.baselinewindow = [-0.2 0]; cfg.feedback = 'no';
    [~, all{r}] = evalc('ft_preprocessing(cfg, x)');
    names = [names; ev.trial_name]; %#ok<AGROW>
end
cfg = []; cfg.keepsampleinfo = 'no';
[~, data] = evalc('ft_appenddata(cfg, all{:})');
[~, k] = ismember(good, data.label);
for q = 1:numel(data.trial), data.trial{q} = data.trial{q}(k, :); end
data.label = data.label(k);
data.trialname = names;
end

function X = local_ft_input(EEG, data, measure, P, a)
% FieldTrip structure holding exactly what ieeglab_contrast tests: the epochs
% ('erp'), or iEEGLAB's single-trial dB power minus each trial's baseline
if strcmp(measure, 'erp')
    cfg = []; cfg.keeptrials = 'yes'; cfg.feedback = 'no';
    [~, X] = evalc('ft_timelockanalysis(cfg, data)');
    return
end
o = struct('timestep', 10);
for k = 1:2:numel(a), o.(a{k}) = a{k + 1}; end
good = find(~local_bad(EEG));
Q = ieeglab_spectral(EEG, 'type', 'timefreq', 'freqs', P.freqs(:)', 'timestep', o.timestep, 'norm', 'none', ...
    'band', [], 'keeptrials', true, 'channels', good, 'verbose', false);
L = 10 * log10(double(Q.trials));                            % contacts x freqs x times x trials
h = (Q.window_s(:) - 1 / EEG.srate) / 2 * 1000;
inB = Q.times >= o.baseline(1) + h - 1e-6 & Q.times <= o.baseline(2) - h + 1e-6;   % freqs x times
for k = 1:size(L, 2), L(:, k, :, :) = L(:, k, :, :) - mean(L(:, k, inB(k, :), :), 3, 'omitnan'); end
L = permute(L, [4 1 2 3]);                                   % trials x contacts x freqs x times
X = struct('label', {data.label}, 'time', Q.times / 1000);
if strcmp(measure, 'band')
    X.trial = reshape(mean(L, 3), size(L, 1), size(L, 2), []); X.dimord = 'rpt_chan_time';
else
    X.freq = Q.freqs(:)'; X.powspctrm = L; X.dimord = 'rpt_chan_freq_time';
end
end

function X = local_ft_own(data, measure, P, base)
% FieldTrip's own transform: mtmconvol, Hann taper of 0.2 s, dB, baseline
if strcmp(measure, 'erp')
    cfg = []; cfg.keeptrials = 'yes'; cfg.feedback = 'no';
    [~, X] = evalc('ft_timelockanalysis(cfg, rmfield(data, ''trialname''))');
    return
end
cfg = []; cfg.method = 'mtmconvol'; cfg.output = 'pow'; cfg.taper = 'hanning'; cfg.keeptrials = 'yes'; cfg.pad = 'nextpow2';
cfg.foi = 70:10:150; cfg.t_ftimwin = 0.2 * ones(1, numel(cfg.foi)); cfg.toi = -0.5:0.01:1; cfg.feedback = 'no';
[~, X] = evalc('ft_freqanalysis(cfg, rmfield(data, ''trialname''))');
L = 10 * log10(X.powspctrm);                                  % trials x contacts x freqs x times
inB = X.time >= (base(1) + 100) / 1000 - 1e-6 & X.time <= (base(2) - 100) / 1000 + 1e-6;
L = L - mean(L(:, :, :, inB), 4, 'omitnan');
X = struct('label', {X.label}, 'time', X.time, 'trial', reshape(mean(L, 3), size(L, 1), size(L, 2), []), 'dimord', 'rpt_chan_time');
end

function F = local_fieldtrip(X, cond, measure, P, nPerm, tail)
% ft_timelockstatistics or ft_freqstatistics, one contact at a time (clusters
% within a contact, as iEEGLAB). F.t on P's grid.
if nargin < 6, tail = 0; end
use = find(cond > 0); cond = cond(use);
if isfield(X, 'trial'), X.trial = X.trial(use, :, :); par = 'trial'; fun = @ft_timelockstatistics;
else, X.powspctrm = X.powspctrm(use, :, :, :); par = 'powspctrm'; fun = @ft_freqstatistics;
end
rng(1);
[~, loc] = ismember(X.label, P.labels);
F = struct('t', nan(size(P.stat)), 'p', nan(numel(P.labels), 1), 'clusters', {cell(numel(P.labels), 1)});
in = squeeze(any(any(isfinite(P.stat), 1), 2)); if ~strcmp(measure, 'timefreq'), in = any(isfinite(P.stat), 1); end
in = reshape(in, 1, []);
for c = 1:numel(X.label)
    cfg = []; cfg.parameter = par; cfg.method = 'montecarlo'; cfg.statistic = 'indepsamplesT'; cfg.correctm = 'cluster';
    cfg.channel = X.label(c); cfg.neighbours = []; cfg.latency = P.times([find(in, 1) find(in, 1, 'last')]) / 1000;   % the times tested
    cfg.clusteralpha = 0.05; cfg.tail = tail; cfg.clustertail = tail; cfg.alpha = 0.05;
    if tail == 0, cfg.correcttail = 'prob'; end
    cfg.numrandomization = nPerm; cfg.design = cond; cfg.ivar = 1; cfg.feedback = 'no';
    [~, st] = evalc('fun(cfg, X)');
    cl = zeros(0, 3); id = zeros(size(st.stat));              % sign, mass, p
    for s = {'pos', 'neg'}
        f = [s{1} 'clusters'];
        if ~isfield(st, f) || isempty(st.(f)), continue; end
        lm = st.([f 'labelmat']);
        for q = 1:numel(st.(f))
            cl(end + 1, :) = [1 - 2 * strcmp(s{1}, 'neg'), st.(f)(q).clusterstat, st.(f)(q).prob]; %#ok<AGROW>
            id(lm == q) = size(cl, 1);
        end
    end
    k = loc(c);
    if strcmp(measure, 'timefreq')
        F.t(k, :, in) = st.stat; F.id{k} = squeeze(id);
    else
        F.t(k, in) = st.stat; F.id{k} = id;
    end
    F.clusters{k} = cl;
    F.p(k) = min([1; cl(:, 3)]);
end
end

function r = local_compare(P, F)
% t values, clusters (matched by sign and mass), p and decisions of each contact
dt = max(abs(P.stat(:) - F.t(:)), [], 'omitnan');
nCl = 0; same = 0; dm = 0; dp = [];
for k = reshape(find(isfinite(P.contacts.p) & isfinite(F.p)), 1, [])
    q = strcmp(P.clusters.channel, P.labels{k});
    a = [P.clusters.mass(q) P.clusters.p(q)]; b = F.clusters{k};
    nCl = nCl + size(a, 1);
    dp(end + 1) = abs(P.contacts.p(k) - F.p(k)); %#ok<AGROW>
    if size(a, 1) ~= size(b, 1) || isempty(a), continue; end
    [ma, oa] = sort(a(:, 1)); [mb, ~] = sort(b(:, 2)); %#ok<ASGLU>
    rel = abs(ma - mb) ./ abs(mb);
    same = same + nnz(rel < 1e-3); dm = max(dm, max(rel));
end
ok = isfinite(P.contacts.p) & isfinite(F.p);
pa = P.contacts.p(ok) <= 0.05; pb = F.p(ok) <= 0.05;
r = {dt, nnz(ok), nCl, same, dm, median(dp), max(dp), nnz(pa), nnz(pb), nnz(pa == pb)};
end
