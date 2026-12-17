function out = compare_brands_ds004194(dataDir, nPerm)
% compare_brands_ds004194() - Category-selective contacts of ds004194 found by
% iEEGLAB's condition contrasts, against those published by Brands et al. (2024).
%
% Usage:
%   out = compare_brands_ds004194(dataDir)          % 5000 permutations
%   out = compare_brands_ds004194(dataDir, 2000)
%
% Data: OpenNeuro ds004194 (Groen et al., 2025), the four participants of
% Brands et al. (2024), task sixcatloctemporal:
%   sub-p11/ses-nyuecog04, sub-p12, sub-p13 and sub-p14 /ses-nyuecog01 (ieeg
%   folder: the runs with their channels.tsv and events.tsv, and the session's
%   electrodes.tsv), and the authors' derivatives
%   derivatives/Brandsetal2024TemporalAdaptationECoG/data_subjects/
%   electrodes_categorySelective_0-5.txt, _0-75.txt, _1-0.txt and
%   electrodes_visuallyResponsive_manuallyAssigned.txt.
%
% Each participant goes through the steps of the tutorial page (line noise,
% epochs, bad channels, merged runs, common average), keeping the trials of one
% image (the duration trials, as Brands et al.). Each category is then tested
% against the other five, one-sided (more 50-200 Hz power for that category,
% 0 to 600 ms, baseline -300 to 0 ms), with the false discovery rate over the
% contacts of the participant. A contact is selective for a category when that
% test is significant; its preferred category is the one with the largest
% difference over the window.
%
% Brands et al. selected their contacts differently: d' between the averaged
% response to one category and to the others, computed over the time points of
% the average (not over trials), at thresholds 0.5, 0.75 and 1, among the
% contacts they judged visually responsive; broadband 50-200 Hz from 10 Hz
% Hilbert bands, common average per electrode group, percent change from -100
% to 0 ms. The two lists answer different questions (is the difference larger
% than the trial-to-trial variation, or than the variation over time), so they
% are compared, not expected to be equal.
%
% Output out.contacts: per participant and contact tested (bad channels removed), the authors' preferred
% category at each threshold, whether they found the contact visually
% responsive, iEEGLAB's significant categories and preferred category.
% out.summary: per threshold, how many of the authors' selective contacts
% iEEGLAB finds selective for the same category.
%
% References:
%   Brands, A. M., et al. (2024). PLOS Computational Biology, 20(5), e1012161.
%   Groen, I., et al. (2025). Visual ECoG dataset (3.0.0). OpenNeuro.
%
% Cedric Cannard, iEEGLAB, 2026

if nargin < 2 || isempty(nPerm), nPerm = 5000; end
subs = {'sub-p11', 'ses-nyuecog04'; 'sub-p12', 'ses-nyuecog01'; 'sub-p13', 'ses-nyuecog01'; 'sub-p14', 'ses-nyuecog01'};
cats = {'FACES', 'BODIES', 'BUILDINGS', 'OBJECTS', 'SCENES', 'SCRAMBLED'};
der = fullfile(dataDir, 'derivatives', 'Brandsetal2024TemporalAdaptationECoG', 'data_subjects');
thr = {'0-5', '0-75', '1-0'};
for k = 1:3, B.(['d' strrep(thr{k}, '-', '_')]) = local_read(fullfile(der, sprintf('electrodes_categorySelective_%s.txt', thr{k}))); end
V = local_read(fullfile(der, 'electrodes_visuallyResponsive_manuallyAssigned.txt'));

rows = {};
for s = 1:size(subs, 1)
    EEG = local_epochs(dataDir, subs{s, 1}, subs{s, 2});
    lab = {EEG.chanlocs.labels}';
    diffs = nan(EEG.nbchan, numel(cats)); sig = false(EEG.nbchan, numel(cats));
    for c = 1:numel(cats)
        others = cellfun(@(x) [x '-ONEPULSE*'], setdiff(cats, cats(c), 'stable'), 'UniformOutput', false);
        [~, S] = evalc(['ieeglab_contrast(EEG, ''conditions'', {[cats{c} ''-ONEPULSE*''], others}, ''measure'', ''band'', ' ...
            '''band'', [50 200], ''window'', [0 600], ''baseline'', [-300 0], ''tail'', ''positive'', ''n_perm'', nPerm)']);
        diffs(:, c) = S.contacts.window_diff; sig(:, c) = S.contacts.significant;
        fprintf('%s %-9s %3d trials against %3d: %d of %d contacts\n', subs{s, 1}, cats{c}, S.n_trials(1), S.n_trials(2), ...
            nnz(sig(:, c)), nnz(~isnan(S.contacts.p)));
    end
    for e = 1:EEG.nbchan
        d = diffs(e, :); d(~sig(e, :)) = -Inf; [m, pc] = max(d);
        pref = ''; if isfinite(m), pref = cats{pc}; end
        rows(end + 1, :) = {subs{s, 1}, lab{e}, local_pref(B.d0_5, subs{s, 1}, lab{e}), local_pref(B.d0_75, subs{s, 1}, lab{e}), ...
            local_pref(B.d1_0, subs{s, 1}, lab{e}), any(strcmp(V.subject, subs{s, 1}) & strcmp(V.electrode, lab{e})), ...
            strjoin(cats(sig(e, :)), ' '), pref}; %#ok<AGROW>
    end
    clear EEG
end
out.contacts = cell2table(rows, 'VariableNames', {'subject', 'contact', 'brands_d0_5', 'brands_d0_75', 'brands_d1', ...
    'brands_responsive', 'ieeglab_significant', 'ieeglab_preferred'});

% The authors' selective contacts: found by iEEGLAB for the same category?
T = out.contacts; key = strcat(T.subject, '/', T.contact); sm = {};
for k = 1:3
    Bk = B.(['d' strrep(thr{k}, '-', '_')]);
    [inData, w] = ismember(strcat(Bk.subject, '/', Bk.electrode), key);
    same = false(size(inData)); pref = same;
    for q = find(inData)'
        same(q) = any(strcmp(Bk.preferred_cat{q}, strsplit(T.ieeglab_significant{w(q)})));
        pref(q) = strcmp(Bk.preferred_cat{q}, T.ieeglab_preferred{w(q)});
    end
    col = T.(['brands_d' strrep(strrep(thr{k}, '-0', ''), '-', '_')]);
    only = cellfun(@isempty, col) & ~cellfun(@isempty, T.ieeglab_preferred);
    sm(end + 1, :) = {str2double(strrep(thr{k}, '-', '.')), numel(inData), nnz(inData), nnz(same), nnz(pref), nnz(only), ...
        nnz(only & T.brands_responsive)}; %#ok<AGROW>
end
out.summary = cell2table(sm, 'VariableNames', {'d_prime', 'brands_selective', 'in_data', 'ieeglab_same_category', ...
    'ieeglab_same_preferred', 'ieeglab_only', 'ieeglab_only_responsive_for_brands'});
disp(out.summary)
end

% --------------------------------------------------------------------------
function EEG = local_epochs(dataDir, sub, ses)
d = fullfile(dataDir, sub, ses, 'ieeg');
runs = dir(fullfile(d, '*task-sixcatloctemporal*_ieeg.vhdr'));
assert(~isempty(runs), 'No sixcatloctemporal run in %s', d);
for r = 1:numel(runs)
    [~, E] = evalc('ieeglab_import(fullfile(d, runs(r).name))');
    E = ieeglab_load(E, struct('event_field', 'trial_name'));
    [~, E] = evalc(['ieeglab_preprocess(E, struct(''apply_notch'', true, ''notch'', [60 120 180], ''apply_epoch'', true, ' ...
        '''epoch_window'', [-500 1000], ''remove_bad_channels'', true, ''apply_baseline'', true, ''baseline_period'', [-200 0]))']);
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
if ~isfield(T, 'preferred_cat'), return; end
i = find(strcmp(T.subject, sub) & strcmp(T.electrode, contact), 1);
if ~isempty(i), p = T.preferred_cat{i}; end
end
