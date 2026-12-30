function [EEG, com] = ieeglab_stats_subject(EEG, opt)
% ieeglab_stats_subject() - Within-subject CCEP analysis in one step: N1
%                           detection, Canonical Response Parameterization,
%                           the connectivity matrix, and export.
%
% Usage:
%   EEG = ieeglab_stats_subject(EEG)          % dialog
%   EEG = ieeglab_stats_subject(EEG, opt)     % headless
%
% Every stage can be switched on or off (dialog checkboxes, or these fields):
%   .run_n1        N1 amplitude and latency per site x contact. Default: on for ECoG
%                  CCEP data only. N1 detection is an ECoG measure; on sEEG the
%                  response is described by CRP, and asking for N1 there warns.
%   .run_crp       Canonical Response Parameterization. Default: on, except for ECoG
%                  CCEP data, where the measure is N1 (CRP can be ticked as well).
%   .run_matrix    connectivity matrix, sites x contacts. Default: on for CCEP data.
%                  Built from THIS call's results: its source stage is run too.
%   .matrix_source 'n1' or 'crp' - which detector defines a response. Default
%                  'n1' for ECoG, 'crp' for sEEG.
%   .export_dir    write TSV/JSON/MAT results there. '' (default) = no export.
%   .plot          CRP summary and connectivity-matrix figures. Default: on in
%                  the dialog, off when opt is passed, so scripts stay headless.
%
% The dataset afterwards holds exactly this call's results: a stage that is
% switched off has its earlier results removed, so plots, exports and the
% history line never mix two analyses.
%
% Shared:  .alpha (0.05)  .correct ('fdr' Benjamini-Hochberg | 'by' Benjamini-Yekutieli |
%          'bonferroni' | 'none')  .min_trials (5, at least 2)
%          .exclude_stim (true)  .n_perm (1000)  .verbose (true)
%          .seed (0) of the permutations, so the same data give the same results
%          .correct_scope  CRP: 'subject' (default) corrects across all tested
%          pairs of the dataset, as the HAPwave analyses; 'site' across the
%          contacts of each site. N1 is always corrected within each site.
% CRP:     .crp_window  [15 1000] ms, after the stimulation artifact, as in the
%          published CRP analyses (Miller et al., 2023; Ojeda Valencia et al.,
%          2023): the samples after 15 ms up to 1000 ms, as in the authors'
%          code. Clipped to the end of the epoch, with a warning.
% N1:      .n1_window   [10 100] ms   .n1_baseline [-500 -10] ms
%          .n1_method   'permutation' (default) | 'sd'   .n1_threshold 3.4 (sd only)
%          .n1_polarity 'negative' (default, as erdetect) | 'abs' | 'positive'
%          .n1_min_baseline_sd  50 uV (floor on the baseline SD, as erdetect)
%          .n1_peak_from 'median' (default: the peak measured from the median of
%                       the average's baseline, valid without baseline
%                       correction) | 'zero' (as erdetect). See ieeglab_detect_n1.
%
% CRP significance (.crp_test): run_CRP chooses the response duration tau_R as
% the argmax of the mean cross-projection profile, so a t-test at tau_R is
% biased by that choice (on pure noise it rejects far above its nominal rate).
% The default p-value, 'permutation', comes instead from a sign-flip
% permutation null in which the SAME selection - the maximum of the profile
% over all durations - is repeated for every permutation. Exact for up to 9
% trials, where p cannot fall below 2/2^K (0.0625 with 5 trials); sampled above
% that, where it cannot fall below 1/(n_perm + 1). A pair that cannot reach
% significance after correction is marked testable = false and counts as not
% tested (ieeglab_testable). 'ttest' uses run_CRP's one-sided t-test at tau_R (p_value_tR), the
% test of the published HAPwave analyses (Ojeda Valencia et al., 2023, with
% Benjamini-Yekutieli FDR across all pairs: correct = 'by'), for replication.
%
% Results also hold the values the HAPwave figures report: the median
% coefficient of determination (cod) and the mean alpha prime (alpha_prime,
% the weight of the shape per sample, uV).
%
% Results:
%   EEG.ieeglab.stats.table   CRP per site x contact: tR_ms, explained_var, cod, alpha_prime,
%                             snr, p, p_adj, significant, n_trials, p_min (smallest p
%                             possible), testable (see ieeglab_testable)
%   EEG.ieeglab.stats.crp     full run_CRP output per site x contact
%   EEG.ieeglab.n1            N1 results (see ieeglab_detect_n1)
%   EEG.ieeglab.ccep_matrix   connectivity matrix (see ieeglab_ccep_matrix)
%
% Methods:
%   CRP - Miller KJ, et al. (2023). PLoS Comput Biol 19(5):e1011105.
%   N1  - van Blooijs D, et al. (2018). Hum Brain Mapp 39(11):4611-4622.
%
% Cedric Cannard, iEEGLAB, 2026

com = '';
if nargin < 1 || isempty(EEG)
    error('ieeglab_stats_subject:noData', 'No dataset provided.');
end
interactive = (nargin < 2 || isempty(opt));
if interactive, opt = struct(); end

isCCEP = strcmp(ieeglab_detect_mode(EEG), 'ccep');
isECoG = local_is_ecog(EEG);
def = struct('run_n1',isCCEP && isECoG, 'run_crp',~(isCCEP && isECoG), 'run_matrix',isCCEP, ...
    'matrix_source',iff(isECoG,'n1','crp'), 'n1_polarity','negative', 'n1_min_baseline_sd',50, ...
    'export_dir','', 'plot',interactive, 'alpha',0.05, 'correct','fdr', 'min_trials',5, ...
    'exclude_stim',true, 'n_perm',1000, 'verbose',true, 'crp_window',[15 1000], ...
    'n1_window',[10 100], 'n1_baseline',[-500 -10], 'n1_method','permutation', 'n1_threshold',3.4, ...
    'n1_peak_from','median', 'crp_test','permutation', 'correct_scope','subject', 'seed',0);
fn = fieldnames(def);
for ii = 1:numel(fn)
    if ~isfield(opt, fn{ii}) || (isempty(opt.(fn{ii})) && ~ischar(def.(fn{ii})))
        opt.(fn{ii}) = def.(fn{ii});
    end
end
for f = {'matrix_source','correct','n1_method','n1_polarity','n1_peak_from','export_dir','crp_test','correct_scope'}
    opt.(f{1}) = char(string(opt.(f{1})));
end
opt.crp_test = lower(opt.crp_test); opt.correct_scope = lower(opt.correct_scope); opt.n1_peak_from = lower(opt.n1_peak_from);
if ~any(strcmp(opt.n1_peak_from, {'median','zero'}))      % checked before the CRP runs, not after
    error('ieeglab_stats_subject:badPeakFrom', 'n1_peak_from must be ''median'' or ''zero''; got ''%s''.', opt.n1_peak_from);
end
if ~any(strcmp(opt.crp_test, {'permutation','ttest'}))
    error('ieeglab_stats_subject:badTest', 'crp_test must be ''permutation'' or ''ttest''; got ''%s''.', opt.crp_test);
end
if ~any(strcmp(opt.correct_scope, {'subject','site'}))
    error('ieeglab_stats_subject:badScope', 'correct_scope must be ''subject'' or ''site''; got ''%s''.', opt.correct_scope);
end

% ---------------- preconditions ----------------
if EEG.trials < 2
    error('ieeglab_stats_subject:notEpoched', ...
        ['CCEP analysis needs epoched data with at least 2 trials (this dataset has %d). ' ...
         'Run "Preprocess iEEG data" with epoching enabled first.'], EEG.trials);
end
if ~isfield(EEG,'times') || numel(EEG.times) ~= size(EEG.data,2)
    error('ieeglab_stats_subject:noTimes', 'EEG.times does not match the data.');
end

% ---------------- dialog ----------------
if interactive
    opt = local_dialog(EEG, opt, isCCEP);
    if isempty(opt), return; end
end
if opt.min_trials < 2
    warning('ieeglab_stats_subject:minTrials', 'min_trials raised to 2: a site needs at least two trials.');
    opt.min_trials = 2;
end

% The matrix is built from this call's detector results
if opt.run_matrix
    switch lower(opt.matrix_source)
        case 'n1'
            if ~opt.run_n1 && opt.verbose
                fprintf('[CCEP] The N1 matrix needs N1 results from this analysis; running N1.\n');
            end
            opt.run_n1 = true;
        case 'crp'
            if ~opt.run_crp && opt.verbose
                fprintf('[CCEP] The CRP matrix needs CRP results from this analysis; running CRP.\n');
            end
            opt.run_crp = true;
        otherwise
            error('ieeglab_stats_subject:badSource', 'matrix_source must be ''n1'' or ''crp''.');
    end
end

% ---------------- the dataset holds only this call's results ----------------
if ~isfield(EEG,'ieeglab') || isempty(EEG.ieeglab), EEG.ieeglab = struct(); end
stale = {};
if isfield(EEG.ieeglab,'ccep_matrix'), stale{end+1} = 'ccep_matrix'; end
if ~opt.run_n1  && isfield(EEG.ieeglab,'n1'),    stale{end+1} = 'n1'; end
if ~opt.run_crp && isfield(EEG.ieeglab,'stats'), stale{end+1} = 'stats'; end
if ~isempty(stale)
    EEG.ieeglab = rmfield(EEG.ieeglab, stale);
end

% ---------------- CRP ----------------
if opt.run_crp
    EEG = local_crp(EEG, opt);
end

% ---------------- N1 ----------------
if opt.run_n1
    if ~isECoG
        warning('ieeglab_stats_subject:n1NotECoG', ...
            ['N1 detection is an ECoG measure; these data are not ECoG (channel types). ' ...
             'On sEEG, describe the responses with CRP (run_crp) and build the matrix from it ' ...
             '(matrix_source = ''crp'').']);
    end
    EEG = ieeglab_detect_n1(EEG, struct('n1_window', opt.n1_window, 'baseline', opt.n1_baseline, ...
        'method', opt.n1_method, 'threshold', opt.n1_threshold, 'n_perm', opt.n_perm, ...
        'alpha', opt.alpha, 'correct', opt.correct, 'min_trials', opt.min_trials, ...
        'exclude_stim', opt.exclude_stim, 'polarity', opt.n1_polarity, ...
        'min_baseline_sd', opt.n1_min_baseline_sd, 'peak_from', opt.n1_peak_from, ...
        'verbose', opt.verbose, 'seed', opt.seed));
end

% ---------------- connectivity matrix ----------------
if opt.run_matrix
    try
        EEG = ieeglab_ccep_matrix(EEG, struct('source', opt.matrix_source, 'compute_missing', false, ...
            'plot', false, 'verbose', opt.verbose));
    catch ME
        warning('ieeglab_stats_subject:matrixFailed', 'Connectivity matrix not built: %s', ME.message);
        if isfield(EEG.ieeglab,'ccep_matrix'), EEG.ieeglab = rmfield(EEG.ieeglab, 'ccep_matrix'); end
    end
end

% ---------------- figures ----------------
if opt.plot
    if opt.run_crp && isfield(EEG.ieeglab,'stats') && ~isempty(EEG.ieeglab.stats.table)
        local_plot_crp(EEG.ieeglab.stats.table, opt);
    end
    if isfield(EEG.ieeglab,'ccep_matrix') && ~isempty(EEG.ieeglab.ccep_matrix)
        ieeglab_plot_ccep_matrix(EEG.ieeglab.ccep_matrix);
    end
end

% ---------------- export ----------------
% A failed export must not cost the analysis: the analysed EEG is still returned.
if ~isempty(opt.export_dir)
    try
        ieeglab_export(EEG, opt.export_dir, struct('verbose', opt.verbose));
    catch ME
        warning('ieeglab_stats_subject:exportFailed', 'Results computed but not exported: %s', ME.message);
    end
end

replay = opt; replay.plot = false;       % replay headless
com = sprintf('EEG = ieeglab_stats_subject(EEG, %s);', ieeglab_literal(replay));
end

% ========================== stages ==========================

function EEG = local_crp(EEG, opt)
rs = RandStream('mt19937ar', 'Seed', opt.seed);       % same permutations every run
tt_s = double(EEG.times(:))' / 1000;
if opt.crp_window(2) > EEG.times(end) + 1500/EEG.srate   % EEGLAB ends epochs one sample early (and rounds)
    warning('ieeglab_stats_subject:crpWindowClipped', ...
        ['CRP window [%g %g] ms ends after the epoch (%g ms): CRP uses [%g %g] ms, so responses ' ...
         'lasting longer are cut. Epoch to at least %g ms to avoid this.'], ...
        opt.crp_window(1), opt.crp_window(2), EEG.times(end), opt.crp_window(1), EEG.times(end), ...
        opt.crp_window(2));
end
% Samples after the window start, up to its end, as the authors' code (t > start
% & t <= end); the tolerance keeps a sample that falls on the start out of it
% whatever the rounding of EEG.times.
tol = 1e-3 / EEG.srate;
pick = tt_s > opt.crp_window(1)/1000 + tol & tt_s <= opt.crp_window(2)/1000 + tol;
if nnz(pick) < 10
    error('ieeglab_stats_subject:shortWindow', ...
        ['CRP window [%g %g] ms selects only %d samples of the epoch ' ...
         '(epoch spans [%g %g] ms at %g Hz). CRP needs at least 10.'], ...
        opt.crp_window(1), opt.crp_window(2), nnz(pick), EEG.times(1), EEG.times(end), EEG.srate);
end
t_win = tt_s(pick);

labels = string({EEG.chanlocs.labels});
[sites, stimIdxEp] = ieeglab_epoch_sites(EEG);
[uSites, ~, grp] = unique(sites);
isBadCh = false(1, EEG.nbchan);
if isfield(EEG.chanlocs,'status')
    isBadCh = cellfun(@(x) ~isempty(x) && strcmpi(char(x),'bad'), {EEG.chanlocs.status});
end
if opt.verbose
    fprintf('[CRP] %d site(s)/condition(s), %d channel(s), window [%g %g] ms, %d permutations.\n', ...
        numel(uSites), EEG.nbchan, opt.crp_window(1), opt.crp_window(2), opt.n_perm);
end

rows = {};
crpAll = struct('site',{},'channel',{},'parms',{},'projs',{});
nSkipped = 0;
for g = 1:numel(uSites)
    tr = find(grp == g);
    if numel(tr) < opt.min_trials
        nSkipped = nSkipped + 1;
        if opt.verbose
            fprintf('[CRP] site %-14s skipped (%d trials < %d)\n', char(uSites(g)), numel(tr), opt.min_trials);
        end
        continue
    end
    stimIdx = [];
    if opt.exclude_stim, stimIdx = unique(vertcat(stimIdxEp{tr})); end

    pvals = nan(EEG.nbchan,1);
    tmp   = cell(EEG.nbchan,1);
    for ch = 1:EEG.nbchan
        if ismember(ch, stimIdx) || isBadCh(ch), continue; end
        V = reshape(double(EEG.data(ch, pick, tr)), nnz(pick), numel(tr));   % time x trials
        if nnz(all(isfinite(V), 1)) < opt.min_trials, continue; end
        try
            [parms, projs] = run_CRP(V, t_win, struct('verbose', false));
        catch ME
            warning('ieeglab_stats_subject:crpFailed', 'CRP failed for %s / %s: %s', ...
                char(uSites(g)), labels(ch), ME.message);
            continue
        end
        if isempty(parms) || ~isfield(parms,'tR') || isempty(parms.tR) || isempty(projs.S_all), continue; end
        if strcmp(opt.crp_test, 'ttest')
            p = projs.p_value_tR; K = numel(parms.al);  % as published (biased by the choice of tau_R)
        else
            [p, K] = local_crp_perm_p(projs.S_all, opt.n_perm, rs);
        end
        if ~isfinite(p), continue; end               % not testable: left out, not "no response"
        pvals(ch) = p;
        tmp{ch} = struct('parms',parms, 'projs',projs, 'K',K);
    end

    padj = local_correct(pvals, opt.correct);       % per site; replaced below for 'subject'
    for ch = 1:EEG.nbchan
        if isempty(tmp{ch}), continue; end
        q = tmp{ch};
        snr = NaN;
        if isfield(q.parms,'Vsnr') && ~isempty(q.parms.Vsnr), snr = mean(q.parms.Vsnr,'omitnan'); end
        rows(end+1,:) = { char(uSites(g)), char(labels(ch)), q.parms.tR*1000, ...
            mean(q.parms.expl_var,'omitnan'), median(q.parms.cod,'omitnan'), mean(q.parms.al_p,'omitnan'), ...
            snr, pvals(ch), padj(ch), padj(ch) < opt.alpha, q.K }; %#ok<AGROW>
        crpAll(end+1) = struct('site',char(uSites(g)),'channel',char(labels(ch)), ...
            'parms',q.parms,'projs',q.projs); %#ok<AGROW>
    end
end

if isempty(rows)
    warning('ieeglab_stats_subject:noResults', ...
        ['No CRP fits succeeded. Usually too few trials per stimulation site ' ...
         '(minimum %d) or a response window outside the epoch.'], opt.min_trials);
    T = table();
else
    T = cell2table(rows, 'VariableNames', ...
        {'site','channel','tR_ms','explained_var','cod','alpha_prime','snr','p','p_adj','significant','n_trials'});
    if strcmp(opt.correct_scope, 'subject')        % all pairs of the dataset, as the HAPwave figures
        T.p_adj = local_correct(T.p, opt.correct);
        T.significant = T.p_adj < opt.alpha;
        family = ones(height(T), 1);
    else
        [~, ~, family] = unique(string(T.site));
    end
    T.p_min = zeros(height(T), 1);                 % no floor for the t-test
    if strcmp(opt.crp_test, 'permutation')
        exact = 2.^T.n_trials <= opt.n_perm + 1;
        T.p_min(:) = 1 / (opt.n_perm + 1);
        T.p_min(exact) = 2 ./ 2.^T.n_trials(exact);  % s and -s give the same statistic
    end
    [testable, msg] = ieeglab_testable(T.p, T.p_min, family, @(x) local_correct(x, opt.correct), opt.alpha);
    T.testable = testable;
    if ~isempty(msg), warning('ieeglab_stats_subject:untestable', '%s', msg); end
    T = sortrows(T, {'site','channel'});
end
EEG = ieeglab_check_results(EEG, 'store');
EEG.ieeglab.stats = struct('table', T, 'crp', crpAll, 'opt', opt);
if isfield(EEG.ieeglab,'ccep_matrix') && isfield(EEG.ieeglab.ccep_matrix,'source') ...
        && strcmp(EEG.ieeglab.ccep_matrix.source, 'crp')
    EEG.ieeglab = rmfield(EEG.ieeglab, 'ccep_matrix');
end
if opt.verbose && ~isempty(T)
    testName = 'selection-corrected permutation test';
    if strcmp(opt.crp_test, 'ttest'), testName = 't-test at tau_R, as published'; end
    fprintf('[CRP] %d significant of %d site-contact pairs (%s, %s across %s, alpha=%g).', ...
        sum(T.significant), height(T), testName, opt.correct, ...
        iff(strcmp(opt.correct_scope, 'subject'), 'all pairs', 'the contacts of each site'), opt.alpha);
    if nSkipped, fprintf(' %d site(s) skipped for too few trials.', nSkipped); end
    fprintf('\n');
    wEnd = min(opt.crp_window(2), EEG.times(end) + 1500/EEG.srate);
    atEnd = T.significant & T.tR_ms >= wEnd - 6000/EEG.srate;   % within one projection step (5 samples)
    if any(atEnd)
        fprintf(['[CRP] %d significant pair(s) last until the end of the window (%g ms): ' ...
                 'their responses may be longer than the window.\n'], nnz(atEnd), wEnd);
    end
end
end

function w = local_crp_window(w, EEG)
% The window the analysis will use: cut at the epoch end, one sample of tolerance
% because EEGLAB ends a [-1000 1000] ms epoch one sample before 1000 ms.
if w(2) > EEG.times(end) + 1500/EEG.srate, w(2) = round(EEG.times(end), 1); end
end

function [p, K] = local_crp_perm_p(S_all, nPerm, rs)
% Sign-flip null for the CRP statistic, with the duration selection repeated.
%
% S_all holds, for every candidate duration j, the K^2-K off-diagonal
% semi-normalised cross-projections P_ab = <v_a/|v_a|, v_b> in column-major
% order (as run_CRP builds them). Flipping the sign of trials by s multiplies
% P_ab by s_a*s_b, so the mean projection for duration j under s is
%     (s' * Q_j * s) / (K^2 - K),   Q_j = P_j with a zero diagonal.
% run_CRP picks tau_R as the duration with the largest mean projection; the
% statistic is that maximum, and the null takes the maximum over durations
% again for every sign pattern.
nPairs = size(S_all, 1);
K = round((1 + sqrt(1 + 4*nPairs)) / 2);
p = NaN;
if K < 2 || K*(K-1) ~= nPairs || any(~isfinite(S_all(:))), return; end
off = find(~eye(K));
if 2^K <= nPerm + 1
    B = dec2bin(0:2^K-1, K) == '1';
    S = double(~B') * 2 - 1;             % column 1 is all +1 (observed)
    exact = true;
else
    S = [ones(K,1), (randi(rs, 2, K, nPerm) * 2 - 3)];
    exact = false;
end
% s' * Q_j * s = sum over off-diagonal (a,b) of S_all(ab, j) s_a s_b: every
% duration and sign pattern in one product, (M x pairs) * (pairs x patterns).
% s and -s (and a pattern drawn twice) have the same statistic: each distinct
% pattern is computed once and copied, so that such ties stay exact (a product
% may round identical columns differently, and a tie with the observed data
% counts towards p)
[a, b] = ind2sub([K K], off);
[Su, ~, iu] = unique((S .* S(1, :)).', 'rows', 'stable');   % one representative of s and -s
best = max(S_all.' * (Su(:, a).' .* Su(:, b).'), [], 1) / nPairs;
best = best(iu(:)');
if exact
    p = mean(best >= best(1));
else
    p = (1 + sum(best(2:end) >= best(1))) / numel(best);
end
end

function opt = local_dialog(EEG, opt, isCCEP)
defDir = '';
R = ieeglab_recording(EEG);
if ~isempty(R.folders), defDir = fullfile(R.folders{1}, 'derivatives', 'ieeglab'); end
    function browse(src, ~)
        d = uigetdir(pwd, 'Folder for the exported results');
        if isequal(d, 0), return; end
        set(findobj(ancestor(src,'figure'), 'tag', 'exportDir'), 'string', d);
    end
ccepOn = iff(isCCEP, 'on', 'off');
on = @(tf) iff(tf, 'on', 'off');
srcs = {'crp','n1'};
iSrc = find(strcmpi(srcs, opt.matrix_source), 1); if isempty(iSrc), iSrc = 1; end
corrs = {'fdr','by','bonferroni','none'};
iCorr = find(strcmpi(corrs, opt.correct), 1); if isempty(iCorr), iCorr = 1; end
cb = @(h, ~) local_dialog_update(h);
w = [0.08 1.1 0.6];                       % indented option row
bold = @(s) {'style' 'text' 'string' s 'fontweight' 'bold'};
note = @(s) {'style' 'text' 'string' s};
ccepNote = '';
if ~isCCEP, ccepNote = ' (needs CCEP data: event types naming contact pairs)'; end
uigeom = {1, 1, w, w, 1, w, ...                    % measures
          1, 1, w, ...                             % matrix
          1, [1.18 0.6], [1.18 0.6], [1.18 0.6], [1.18 0.6], 1, ...   % statistics
          1, 1, 1, [0.08 0.25 0.85 0.2]};          % output
uilist = { ...
    bold('Measures (per stimulation site x recording contact)'), ...
    {'style' 'checkbox' 'string' 'CRP: response duration, shape and explained variance (Miller et al., 2023); for sEEG and ECoG' ...
        'value' opt.run_crp 'tag' 'runCRP' 'callback' cb}, ...
    note(''), {'style' 'text' 'string' 'Response window, ms (starts after the artifact)' 'tag' 'lbl_crpWin' 'enable' on(opt.run_crp)}, ...
        {'style' 'edit' 'string' num2str(local_crp_window(opt.crp_window, EEG)) 'tag' 'crpWin' 'enable' on(opt.run_crp)}, ...
    note(''), {'style' 'text' 'string' 'Significance test' 'tag' 'lbl_crpTest' 'enable' on(opt.run_crp)}, ...
        {'style' 'popupmenu' 'string' {'Permutation (accounts for choosing tau_R)','t-test at tau_R (as in HAPwave)'} ...
        'value' 1 + strcmp(opt.crp_test, 'ttest') 'tag' 'crpTest' 'enable' on(opt.run_crp)}, ...
    {'style' 'checkbox' 'string' ['N1: amplitude and latency of the first negative peak (van Blooijs et al., 2018); an ECoG measure' ccepNote] ...
        'value' opt.run_n1 'tag' 'runN1' 'enable' ccepOn 'callback' cb}, ...
    note(''), {'style' 'text' 'string' 'Search window, ms' 'tag' 'lbl_n1Win' 'enable' on(isCCEP && opt.run_n1)}, ...
        {'style' 'edit' 'string' num2str(opt.n1_window) 'tag' 'n1Win' 'enable' on(isCCEP && opt.run_n1)}, ...
    bold('Connectivity matrix'), ...
    {'style' 'checkbox' 'string' ['Build the sites x contacts matrix of significant responses' ccepNote] ...
        'value' isCCEP && opt.run_matrix 'tag' 'runMat' 'enable' ccepOn 'callback' cb}, ...
    note(''), {'style' 'text' 'string' 'Responses defined by (that measure is run too)' 'tag' 'lbl_matSrc' 'enable' on(isCCEP && opt.run_matrix)}, ...
        {'style' 'popupmenu' 'string' {'CRP (sEEG)','N1 (ECoG)'} 'value' iSrc 'tag' 'matSrc' 'enable' on(isCCEP && opt.run_matrix) 'callback' cb}, ...
    bold('Statistics (both measures)'), ...
    {'style' 'text' 'string' 'Significance level (alpha)'}, {'style' 'edit' 'string' num2str(opt.alpha) 'tag' 'alpha'}, ...
    {'style' 'text' 'string' 'Multiple-comparison correction'}, ...
        {'style' 'popupmenu' 'string' {'FDR (Benjamini-Hochberg)','FDR, any dependence (Benjamini-Yekutieli)','Bonferroni','None'} 'value' iCorr 'tag' 'corr'}, ...
    {'style' 'text' 'string' 'CRP: correct across (N1: always within each site)'}, ...
        {'style' 'popupmenu' 'string' {'All tested pairs of the dataset','The contacts of each site'} ...
        'value' 1 + strcmp(opt.correct_scope, 'site') 'tag' 'scope'}, ...
    {'style' 'text' 'string' 'Minimum trials per stimulation site (2 or more)'}, {'style' 'edit' 'string' num2str(opt.min_trials) 'tag' 'minTr'}, ...
    {'style' 'checkbox' 'string' 'Do not test the stimulated pair for its own site (it records the artifact)' 'value' opt.exclude_stim 'tag' 'exclStim'}, ...
    bold('Output'), ...
    {'style' 'checkbox' 'string' 'Plot figures' 'value' 1 'tag' 'doPlot'}, ...
    {'style' 'checkbox' 'string' 'Export results (TSV / JSON / MAT) to a folder' 'value' 0 'tag' 'doExport' 'callback' cb}, ...
    note(''), {'style' 'text' 'string' 'Folder' 'tag' 'lbl_exportDir' 'enable' 'off'}, ...
        {'style' 'edit' 'string' defDir 'tag' 'exportDir' 'horizontalalignment' 'left' 'enable' 'off'}, ...
        {'style' 'pushbutton' 'string' 'Browse...' 'callback' @browse 'tag' 'browse' 'enable' 'off'} };
assert(numel(uilist) == sum(cellfun(@numel, uigeom)), 'ieeglab_stats_subject: dialog geometry and controls disagree');
[res, ~, ~, out] = inputgui('geometry', uigeom, 'uilist', uilist, 'minwidth', 700, ...
    'title', 'iEEGLAB - CCEP analysis', 'helpcom', 'pophelp(''ieeglab_stats_subject'');');
if isempty(res), opt = []; return; end
opt.crp_window   = str2num(out.crpWin); %#ok<ST2NM>
if isCCEP, opt.n1_window = str2num(out.n1Win); end %#ok<ST2NM>
opt.alpha        = str2double(out.alpha);
opt.min_trials   = str2double(out.minTr);
opt.correct      = corrs{out.corr};
opt.correct_scope = iff(out.scope == 2, 'site', 'subject');
opt.crp_test     = iff(out.crpTest == 2, 'ttest', 'permutation');
opt.exclude_stim = logical(out.exclStim);
opt.run_n1       = isCCEP && logical(out.runN1);
opt.run_crp      = logical(out.runCRP);
opt.run_matrix   = isCCEP && logical(out.runMat);
opt.matrix_source = srcs{out.matSrc};
opt.plot         = logical(out.doPlot);
opt.export_dir   = '';
if logical(out.doExport), opt.export_dir = strtrim(out.exportDir); end
if ~opt.run_crp && ~opt.run_n1
    error('ieeglab_stats_subject:nothingToRun', 'Tick CRP or N1: no measure was selected.');
end
if numel(opt.crp_window) < 2 || opt.crp_window(2) <= opt.crp_window(1)
    error('ieeglab_stats_subject:badWindow', 'CRP window must be [start stop] ms with stop > start; got %s.', mat2str(opt.crp_window));
end
if ~isfinite(opt.alpha) || opt.alpha <= 0 || opt.alpha >= 1
    error('ieeglab_stats_subject:badAlpha', 'alpha must be between 0 and 1; got %s.', out.alpha);
end
if ~isfinite(opt.min_trials) || opt.min_trials < 2
    error('ieeglab_stats_subject:badMinTrials', 'Minimum trials must be 2 or more; got %s.', out.minTr);
end
if logical(out.doExport) && isempty(opt.export_dir)
    error('ieeglab_stats_subject:noExportDir', 'Export is ticked but no folder was given.');
end
end

function local_dialog_update(h)
% Keep the CCEP dialog consistent: the matrix's measure is always ticked, and
% options of unticked steps are greyed out.
fig = ancestor(h, 'figure');
get1 = @(t) findobj(fig, 'tag', t);
val  = @(t) get(get1(t), 'value');
srcTag = {'runCRP', 'runN1'};
if val('runMat')
    s = val('matSrc'); other = 3 - s;
    if any(strcmp(get(h, 'tag'), {'runMat', 'matSrc'}))
        set(get1(srcTag{s}), 'value', 1);             % the matrix needs its measure
    elseif ~val(srcTag{s})
        if val(srcTag{other}) && strcmp(get(get1(srcTag{other}), 'enable'), 'on')
            set(get1('matSrc'), 'value', other);      % measure unticked: use the other one
        else
            set(get1('runMat'), 'value', 0);          % no measure left for the matrix
        end
    end
end
st = @(tf) iff(tf, 'on', 'off');
en = @(t) strcmp(get(get1(t), 'enable'), 'on');
set([get1('crpWin') get1('lbl_crpWin') get1('crpTest') get1('lbl_crpTest')], 'enable', st(val('runCRP')));
set([get1('n1Win') get1('lbl_n1Win')], 'enable', st(en('runN1') && val('runN1')));
set([get1('matSrc') get1('lbl_matSrc')], 'enable', st(en('runMat') && val('runMat')));
set([get1('exportDir') get1('lbl_exportDir') get1('browse')], 'enable', st(val('doExport')));
end

function local_plot_crp(T, opt)
% Left: response duration of the significant pairs. Right: explained variance,
% significant vs not. Explained variance is far from 0 without any response
% (about 0.45 on stimulation-free HAPwave epochs), so the non-significant pairs
% are shown as its reference.
sig = T(T.significant,:);
ieeglab_figure('Name','CRP summary', 'Position', [100 100 900 360]);
subplot(1,2,1);
if isempty(sig)
    text(0.5,0.5,'No significant responses','HorizontalAlignment','center'); axis off
else
    histogram(sig.tR_ms, max(8, round(sqrt(height(sig)))));
    if isfield(opt,'crp_window'), xlim(opt.crp_window); end
    xlabel('\tau_R, response end (ms after stimulus)','FontWeight','bold');
    ylabel('Significant site-contact pairs','FontWeight','bold');
    box on
end
nTested = height(T);
if ismember('testable', T.Properties.VariableNames), nTested = nnz(T.testable); end   % as the CCEP matrix
title(sprintf('CRP: %d significant of %d tested (%s, \\alpha=%g)', height(sig), nTested, opt.correct, opt.alpha), ...
    'FontWeight','normal');
subplot(1,2,2);
if ismember('explained_var', T.Properties.VariableNames) && any(isfinite(T.explained_var))
    edges = 0:0.05:1;
    ns = T.explained_var(~T.significant & isfinite(T.explained_var));
    hold on
    h = gobjects(0); lg = {};
    if ~isempty(ns)
        h(end+1) = histogram(ns, edges, 'FaceColor', [0.55 0.55 0.55], 'FaceAlpha', 0.5, 'EdgeColor', 'none');
        lg{end+1} = sprintf('not significant (n=%d)', numel(ns));
    end
    if ~isempty(sig)
        h(end+1) = histogram(sig.explained_var(isfinite(sig.explained_var)), edges, ...
            'FaceColor', [0.05 0.40 0.47], 'FaceAlpha', 0.55);
        lg{end+1} = sprintf('significant (n=%d)', height(sig));
    end
    if ~isempty(ns)   % outline on top: the not-significant bars stay visible behind the significant ones
        histogram(ns, edges, 'DisplayStyle', 'stairs', 'EdgeColor', [0.3 0.3 0.3], 'LineWidth', 1.2);
    end
    legend(h, lg, 'Location', 'northwest', 'Box', 'off');
    xlim([0 1]);
    xlabel('Explained variance (fraction, per pair: mean over trials)','FontWeight','bold');
    ylabel('Site-contact pairs','FontWeight','bold');
    title('CRP explained variance', 'FontWeight','normal');
    box on
else
    text(0.5,0.5,'No explained variance','HorizontalAlignment','center'); axis off
end
end

function padj = local_correct(p, method)
padj = p;
ok = ~isnan(p);
n = sum(ok);
if n == 0, return; end
switch lower(method)
    case 'bonferroni'
        padj(ok) = min(1, p(ok) * n);
    case {'fdr', 'by'}
        [ps, ord] = sort(p(ok));
        q = ps(:) .* n ./ (1:n)';
        if strcmpi(method, 'by'), q = q * sum(1 ./ (1:n)); end   % Benjamini-Yekutieli: any dependence
        q = min(1, flipud(cummin(flipud(q))));
        tmp = nan(n,1); tmp(ord) = q;
        padj(ok) = tmp;
    case 'none'
    otherwise
        warning('ieeglab_stats_subject:badCorrection', 'Unknown correction "%s"; reporting uncorrected p.', method);
end
end

function out = iff(c, a, b)
if c, out = a; else, out = b; end
end

function tf = local_is_ecog(EEG)
% ECoG when ECOG channels outnumber SEEG ones (BIDS channel types).
tf = false;
if ~isfield(EEG,'chanlocs') || ~isfield(EEG.chanlocs,'type'), return; end
ty = upper(cellfun(@(x) char(string(x)), {EEG.chanlocs.type}, 'UniformOutput', false));
tf = nnz(strcmp(ty,'ECOG')) > nnz(strcmp(ty,'SEEG'));
end
