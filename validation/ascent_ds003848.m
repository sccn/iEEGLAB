function T = ascent_ds003848(dataDir, outDir, varargin)
% ascent_ds003848() - Fuzzy entropy and aperiodic activity of every ECoG contact
%       in NREM and REM sleep of the same night, with ASCENT through iEEGLAB
%       (ieeglab_ascent), on a public dataset: OpenNeuro ds003848 (RESPect
%       long-term recordings; Demuru et al., 2022).
%
% Usage:
%   T = ascent_ds003848('C:\data\ds003848', 'C:\out\ascent_ds003848')
%   T = ascent_ds003848(dataDir, outDir, 'epoch', 30, 'max_epochs', 10)
%
% Download (about 8 GB, CC0), from https://openneuro.org/datasets/ds003848:
% for sub-RESP0521 (task-Sleep_run-030344) and sub-RESP0699 (task-sleep_run-030608),
% the files of ses-1/ieeg of that run (.vhdr, .vmrk, .eeg, channels.tsv,
% events.tsv, ieeg.json), electrodes.tsv and coordsystem.json, and for the brain
% maps the pial surface in derivatives/surfaces/sub-<label>. Needs the ASCENT
% plugin (2.2 or later) and EEGLAB's BrainVision reader (bva-io).
%
% Why this dataset: overnight ECoG at 2048 Hz in which clinicians scored NREM
% and REM sleep (events.tsv, trial_type "sleep", sub_type NREM or REM, and the
% 10-min "sws selection" and "rem selection" they picked as representative).
% The two participants used are the ones of the dataset whose night holds both
% stages (RESP0699 has both selections, RESP0521 only the REM one). The aperiodic exponent is steeper in NREM than in REM sleep, in ECoG
% and depth recordings (Lendner et al., 2020), and entropy lower (e.g. Miskovic
% et al., 2019): two known effects, within one night and the same contacts.
%
% Epochs: for each stage, the scored interval used is the clinicians'
% selection if there is one ("sws selection", "rem selection"), else the
% longest scored interval of that stage. It is cut into consecutive 'epoch'-s
% epochs (default 30 s, the length of a scoring epoch) that overlap no
% annotated artefact; both stages get the same number of epochs, at most
% 'max_epochs' (default 10). Each epoch is computed on its own (ASCENT before
% 2.5 would join epochs end to end) and each contact's value is the median over
% its epochs.
%
% Steps, the same for both stages:
%   1  ieeglab_import of the interval (ECOG contacts), 2 s added on both sides
%      and removed after step 4; contacts marked bad in channels.tsv, flat, or
%      of extreme variance (ieeglab_bad_channels, robust z > 5) removed, and
%      only the contacts good in both stages kept.
%   2  Line noise at 50, 100 and 150 Hz removed by fitted sines (ieeglab_line_noise).
%   3  Common average of the good contacts (ieeglab_car, 'car').
%   4  Resampled to 256 Hz (ASCENT's reference rate).
%   5  ieeglab_ascent on each epoch: FuzzEn (m = 2, r = .15 SD, n = 2, tau = 1
%      sample, 3.9 ms) and the aperiodic fit (knee model, 1-45 Hz; and a fixed
%      fit at 30-45 Hz, Lendner et al.'s range).
%
% Statistics: per participant, contacts paired between the stages (signed-rank
% test, two-sided). Contacts share the epochs and the common average, so this p
% describes the recording; the epoch-level comparison (median over contacts of
% each epoch, 10 against 10) is in the epoch values. Each stage is one block of
% consecutive epochs, so the stage is also a time of night. With two
% participants there is no test across participants.
%
% Output: T, one row per contact and stage (also outDir/ascent_ds003848_contacts.csv),
% the per-participant summary (outDir/ascent_ds003848_subjects.csv), the epochs
% used (outDir/ascent_ds003848_epochs.csv), each contact's values in each epoch
% (outDir/ascent_ds003848_epoch_values.csv, with the epoch's SD in microvolts),
% each contact's median spectrum over the epochs of each stage
% (outDir/ascent_ds003848_psd.csv, knee-fit range), the figure (outDir/ascent_ds003848.png
% and .fig) and, per participant, the REM - NREM difference of the 30-45 Hz
% exponent and of FuzzEn on the cortex (outDir/ascent_ds003848_<sub>_<measure>_brain.png).
%
% Cedric Cannard, iEEGLAB, 2026

p = inputParser;
p.addParameter('epoch', 30);
p.addParameter('max_epochs', 10);
p.addParameter('subjects', {'RESP0521', 'RESP0699'});
p.addParameter('min_contacts', 10);
p.addParameter('plot', true);
p.addParameter('parallel', false);   % true: ASCENT's parfor over contacts
p.parse(varargin{:});
opt = p.Results;
if ~exist(outDir, 'dir'), mkdir(outDir); end
stages = {'NREM', 'REM'};
pad = 2;                              % s read on both sides, removed after resampling
rows = {}; erows = {}; vrows = {}; prows = {}; psd = struct('subject', {}, 'freqs', {}, 'nrem', {}, 'rem', {});
for s = 1:numel(opt.subjects)
    sub = opt.subjects{s};
    f = local_find_run(dataDir, sub);
    ev = readtable(strrep(f, '_ieeg.vhdr', '_events.tsv'), 'FileType', 'text', 'Delimiter', '\t', ...
        'TextType', 'string', 'TreatAsMissing', 'n/a');
    [ep, src] = local_epochs(ev, opt.epoch, opt.max_epochs);
    fprintf('\n=== %s (%s): %d epochs of %g s per stage; NREM from %s, REM from %s\n', ...
        sub, local_base(f), size(ep{1}, 1), opt.epoch, src{1}, src{2});
    E = cell(1, 2); bad = cell(1, 2);
    for k = 1:2
        win = [ep{k}(1, 1) - pad, ep{k}(end, 2) + pad];
        [E{k}, bad{k}] = local_read(f, win);
    end
    common = intersect({E{1}.chanlocs(~bad{1}).labels}, {E{2}.chanlocs(~bad{2}).labels}, 'stable');
    if numel(common) < opt.min_contacts
        fprintf('=== %s left out: %d contact(s) good in both stages\n', sub, numel(common));
        continue
    end
    n = numel(common);
    val = struct('fuzzen', nan(n, 2), 'exponent_knee', nan(n, 2), 'offset_knee', nan(n, 2), ...
        'knee_hz', nan(n, 2), 'timescale_ms', nan(n, 2), 'r2_knee', nan(n, 2), ...
        'exponent_30_45', nan(n, 2), 'r2_30_45', nan(n, 2));
    rcar = nan(1, 2); P = cell(1, 2);
    for k = 1:2
        [~, ord] = ismember(common, {E{k}.chanlocs.labels});
        E{k} = pop_select(E{k}, 'channel', ord);
        [E{k}, rcar(k)] = local_prep(E{k}, pad);
        t0 = ep{k}(1, 1);
        ne = size(ep{k}, 1);
        V = structfun(@(x) nan(n, ne), val, 'UniformOutput', false);
        Pk = [];
        for e = 1:ne
            a = round((ep{k}(e, 1) - t0) * E{k}.srate) + 1;
            X = pop_select(E{k}, 'point', [a, a + round(opt.epoch * E{k}.srate) - 1]);
            X.event = []; X.urevent = [];
            [~, Rf] = ieeglab_ascent(X, 'measure', 'FuzzEn', 'm', 2, 'r', 0.15, 'n', 2, 'tau', 1, 'parallel', opt.parallel);
            [~, Rk] = ieeglab_ascent(X, 'measure', 'Aperiodic', 'aperiodicmode', 'knee', 'freqrange', [1 45], 'parallel', opt.parallel);
            [~, Rx] = ieeglab_ascent(X, 'measure', 'Aperiodic', 'aperiodicmode', 'fixed', 'freqrange', [30 45], 'parallel', opt.parallel);
            V.fuzzen(:, e) = Rf.value;
            V.exponent_knee(:, e) = Rk.exponent;  V.offset_knee(:, e) = Rk.offset;
            V.knee_hz(:, e) = Rk.knee_hz;         V.timescale_ms(:, e) = Rk.timescale_ms;
            V.r2_knee(:, e) = Rk.r_squared;
            V.exponent_30_45(:, e) = Rx.exponent; V.r2_30_45(:, e) = Rx.r_squared;
            Pk = cat(3, Pk, Rk.psd);
            vrows{end+1} = table(repmat(string(sub), n, 1), repmat(string(stages{k}), n, 1), repmat(e, n, 1), ...
                string(common(:)), std(double(X.data), 0, 2), Rf.value(:), Rk.exponent(:), Rk.knee_hz(:), Rk.r_squared(:), ...
                Rx.exponent(:), Rx.r_squared(:), 'VariableNames', {'subject', 'stage', 'epoch', 'contact', 'sd_uv', ...
                'fuzzen', 'exponent_knee', 'knee_hz', 'r2_knee', 'exponent_30_45', 'r2_30_45'}); %#ok<AGROW>
            erows{end+1} = table(string(sub), string(stages{k}), e, ep{k}(e, 1), ep{k}(e, 2), ...
                'VariableNames', {'subject', 'stage', 'epoch', 'onset_s', 'offset_s'}); %#ok<AGROW>
        end
        for v = fieldnames(val)'
            val.(v{1})(:, k) = median(V.(v{1}), 2, 'omitnan');
        end
        P{k} = struct('freqs', Rk.freqs, 'psd', median(Pk, 3));
        prows{end+1} = [table(repmat(string(sub), n, 1), repmat(string(stages{k}), n, 1), string(common(:)), ...
            'VariableNames', {'subject', 'stage', 'contact'}), ...
            array2table(P{k}.psd, 'VariableNames', strrep(compose('f%.2f', Rk.freqs(:)'), '.', 'p'))]; %#ok<AGROW>
        fprintf('  %s: %d epochs, median correlation between contacts after CAR %.2f\n', stages{k}, ne, rcar(k));
    end
    psd(end+1) = struct('subject', string(sub), 'freqs', P{1}.freqs, 'nrem', P{1}.psd, 'rem', P{2}.psd); %#ok<AGROW>
    if opt.plot, local_brain(E{1}, f, sub, val, outDir); end
    for k = 1:2
        rows{end+1} = table(repmat(string(sub), n, 1), repmat(string(stages{k}), n, 1), string(common(:)), ...
            repmat(rcar(k), n, 1), val.fuzzen(:, k), val.exponent_knee(:, k), val.offset_knee(:, k), ...
            val.knee_hz(:, k), val.timescale_ms(:, k), val.r2_knee(:, k), val.exponent_30_45(:, k), val.r2_30_45(:, k), ...
            'VariableNames', {'subject', 'stage', 'contact', 'car_r', 'fuzzen', 'exponent_knee', 'offset_knee', ...
            'knee_hz', 'timescale_ms', 'r2_knee', 'exponent_30_45', 'r2_30_45'}); %#ok<AGROW>
    end
end
T = vertcat(rows{:});
writetable(T, fullfile(outDir, 'ascent_ds003848_contacts.csv'));
writetable(vertcat(erows{:}), fullfile(outDir, 'ascent_ds003848_epochs.csv'));
writetable(vertcat(vrows{:}), fullfile(outDir, 'ascent_ds003848_epoch_values.csv'));
writetable(vertcat(prows{:}), fullfile(outDir, 'ascent_ds003848_psd.csv'));
S = local_summary(T);
writetable(S, fullfile(outDir, 'ascent_ds003848_subjects.csv'));
disp(S);
if opt.plot, local_figure(T, S, psd, outDir); end
end

function f = local_find_run(dataDir, sub)
% The participant's sleep run (task Sleep or sleep) whose events hold NREM and REM.
d = dir(fullfile(dataDir, ['sub-' sub], 'ses-*', 'ieeg', sprintf('sub-%s_*task-*leep*_ieeg.vhdr', sub)));
for i = 1:numel(d)
    f = fullfile(d(i).folder, d(i).name);
    ev = strrep(f, '_ieeg.vhdr', '_events.tsv');
    if ~exist(ev, 'file'), continue, end
    txt = fileread(ev);
    if (contains(txt, sprintf('sleep\tNREM')) || contains(txt, 'sws selection')) && ...
            (contains(txt, sprintf('sleep\tREM')) || contains(txt, 'rem selection'))
        return
    end
end
error('ascent_ds003848:noRun', 'No sleep run of sub-%s in %s has both NREM and REM scored.', sub, dataDir);
end

function [ep, src] = local_epochs(ev, len, maxN)
% ep{k}: [onset offset] of the epochs of stage k (NREM, REM), in s.
sel = {'sws selection', 'rem selection'}; st = {'NREM', 'REM'};
art = ev(ev.trial_type == "artefact", :);
art = [art.onset, art.onset + art.duration];
ep = cell(1, 2); src = cell(1, 2);
for k = 1:2
    I = ev(ev.trial_type == sel{k}, :);
    src{k} = sprintf('"%s"', sel{k});
    if isempty(I)
        I = ev(ev.trial_type == "sleep" & ev.sub_type == st{k}, :);
        src{k} = sprintf('the longest scored %s interval', st{k});
    end
    if isempty(I), error('ascent_ds003848:noStage', 'No %s interval is scored.', st{k}); end
    [~, j] = max(I.duration);
    a = I.onset(j); b = a + I.duration(j);
    on = a:len:(b - len);
    E = [on(:), on(:) + len];
    clean = ~any(E(:, 1) < art(:, 2)' & E(:, 2) > art(:, 1)', 2);
    ep{k} = E(clean, :);
    src{k} = sprintf('%s, %.0f-%.0f s', src{k}, a, b);
end
n = min([size(ep{1}, 1), size(ep{2}, 1), maxN]);
if n < 1, error('ascent_ds003848:noEpoch', 'No artefact-free epoch in one of the stages.'); end
ep = cellfun(@(x) x(1:n, :), ep, 'UniformOutput', false);
end

function [EEG, bad] = local_read(f, win)
% Contacts bad in channels.tsv, flat, or of extreme variance (robust z of the
% log SD above 5, ieeglab_bad_channels): one contact far off would otherwise
% enter every contact through the common average.
EEG = ieeglab_import(f, 'time_range', win, 'verbose', false);
tsv = strrep(f, '_ieeg.vhdr', '_channels.tsv');
[~, B] = ieeglab_bad_channels(EEG, struct('channels_tsv', tsv, 'auto_detect', true, ...
    'action', 'mark', 'verbose', false));
bad = B.status == "bad";
if any(bad)
    fprintf('[%s %.0f-%.0f s] bad: %s\n', EEG.setname, win, strjoin(B.label(bad) + " (" + B.reason(bad) + ")", ', '));
end
end

function [EEG, rcar] = local_prep(EEG, pad)
% rcar: median correlation between contacts after the common average, a check
% that no contact far off dominates the average (it is near 0 otherwise).
EEG = ieeglab_line_noise(EEG, struct('freqs', [50 100 150], 'verbose', false));
EEG = ieeglab_car(EEG, struct('car_method', 'car'));
[pr, qr] = rat(256 / EEG.srate, 1e-5);
X = resample(double(EEG.data)', pr, qr)';
n = round(pad * 256);
X = X(:, n + 1:end - n);                                 % the resampling filter's edges
EEG.data = X; EEG.pnts = size(X, 2); EEG.srate = 256; EEG.xmin = 0; EEG.xmax = (EEG.pnts - 1) / 256;
EEG.times = []; EEG.event = []; EEG.urevent = [];
EEG = eeg_checkset(EEG);
C = corr(EEG.data');
rcar = median(C(triu(true(size(C)), 1)));
end

function S = local_summary(T)
subs = unique(T.subject, 'stable');
vars = {'fuzzen', 'exponent_knee', 'exponent_30_45', 'timescale_ms'};
S = table(subs, 'VariableNames', {'subject'});
S.contacts = zeros(numel(subs), 1);
for v = vars
    S.([v{1} '_nrem']) = nan(numel(subs), 1);
    S.([v{1} '_rem']) = nan(numel(subs), 1);
    S.([v{1} '_diff']) = nan(numel(subs), 1);
    S.([v{1} '_lower_in_rem']) = nan(numel(subs), 1);
    S.([v{1} '_p']) = nan(numel(subs), 1);
end
for i = 1:numel(subs)
    a = T(T.subject == subs(i) & T.stage == "NREM", :);
    b = T(T.subject == subs(i) & T.stage == "REM", :);
    assert(isequal(a.contact, b.contact));
    S.contacts(i) = height(a);
    for v = vars
        x = a.(v{1}); y = b.(v{1}); ok = isfinite(x) & isfinite(y);
        S.([v{1} '_nrem'])(i) = median(x(ok));
        S.([v{1} '_rem'])(i) = median(y(ok));
        S.([v{1} '_diff'])(i) = median(y(ok) - x(ok));
        S.([v{1} '_lower_in_rem'])(i) = mean(y(ok) < x(ok));
        if nnz(ok) > 5, S.([v{1} '_p'])(i) = signrank(y(ok), x(ok)); end
    end
end
end

function local_figure(T, S, psd, outDir)
% One row per participant: median spectra, and each contact's value in NREM and REM.
vars = {'fuzzen', 'exponent_knee', 'exponent_30_45'};
names = {'Fuzzy entropy', 'Exponent (knee fit, 1-45 Hz)', 'Exponent (30-45 Hz)'};
ns = height(S);
fig = figure('Color', 'w', 'Position', [100 100 1300 330 * ns]);
cN = [0.2 0.35 0.6]; cR = [0.8 0.35 0.2];
for i = 1:ns
    ax = subplot(ns, 4, 4 * (i - 1) + 1);
    j = find([psd.subject] == S.subject(i), 1);
    loglog(ax, psd(j).freqs, median(psd(j).nrem, 1), 'Color', cN, 'LineWidth', 1.2); hold(ax, 'on');
    loglog(ax, psd(j).freqs, median(psd(j).rem, 1), 'Color', cR, 'LineWidth', 1.2);
    xline(ax, [30 45], ':', 'Color', [.5 .5 .5]);
    xlim(ax, psd(j).freqs([1 end])); set(ax, 'TickDir', 'out', 'Box', 'off');
    xlabel(ax, 'Frequency (Hz)'); ylabel(ax, 'Power (\muV^2/Hz)');
    title(ax, sprintf('%s: median over %d contacts', S.subject(i), S.contacts(i)), 'FontWeight', 'normal');
    legend(ax, {'NREM', 'REM'}, 'Box', 'off', 'Location', 'southwest');
    for m = 1:3
        ax = subplot(ns, 4, 4 * (i - 1) + 1 + m); hold(ax, 'on');
        a = T.(vars{m})(T.subject == S.subject(i) & T.stage == "NREM");
        b = T.(vars{m})(T.subject == S.subject(i) & T.stage == "REM");
        plot(ax, [1 2], [a b]', '-', 'Color', [.75 .75 .75]);
        plot(ax, ones(size(a)), a, 'o', 'Color', cN, 'MarkerSize', 3);
        plot(ax, 2 * ones(size(b)), b, 'o', 'Color', cR, 'MarkerSize', 3);
        plot(ax, [1 2], [median(a, 'omitnan') median(b, 'omitnan')], '-k', 'LineWidth', 2);
        set(ax, 'XTick', [1 2], 'XTickLabel', {'NREM', 'REM'}, 'XLim', [.6 2.4], 'TickDir', 'out');
        pv = S.([vars{m} '_p'])(i);
        title(ax, sprintf('%s (p %s)', names{m}, local_p(pv)), 'FontWeight', 'normal');
    end
end
exportgraphics(fig, fullfile(outDir, 'ascent_ds003848.png'), 'Resolution', 200);
savefig(fig, fullfile(outDir, 'ascent_ds003848.fig'));
end

function local_brain(EEG, f, sub, val, outDir)
% REM minus NREM at each contact on the participant's pial surface
% (electrodes.tsv, in the space of the participant's T1; surfaces from
% derivatives/surfaces). Skipped when either is missing.
d = fileparts(f);
et = dir(fullfile(d, sprintf('sub-%s_*electrodes.tsv', sub)));
root = fileparts(fileparts(fileparts(fileparts(f))));
sf = dir(fullfile(root, 'derivatives', 'surfaces', ['sub-' sub], '**', '*pial*.surf.gii'));
sf = sf(~contains({sf.folder}, '_post'));                % the surface before resection
if isempty(et) || isempty(sf)
    fprintf('  %s: no electrodes.tsv or pial surface, no brain map\n', sub);
    return
end
el = readtable(fullfile(et(1).folder, et(1).name), 'FileType', 'text', 'Delimiter', '\t', 'TreatAsMissing', 'n/a'); %#ok<NASGU> used in evalc
evalc('EEG = get_elec_coor(EEG, el);');
surf = fullfile({sf.folder}, {sf.name});
for m = {'exponent_30_45', 'fuzzen'}
    v = val.(m{1})(:, 2) - val.(m{1})(:, 1);
    c = max(abs(v), [], 'omitnan') * [-1 1];
    ieeglab_topoplot(EEG, v, 'surf_files', surf, 'clim', c, 'style', 'surface', ...
        'title', sprintf('%s: %s, REM - NREM', sub, strrep(m{1}, '_', ' ')));
    fig = gcf;
    ax = findobj(fig, 'Type', 'axes', '-not', 'Tag', 'ieeglab_slice');
    x = median([EEG.chanlocs.X], 'omitnan');             % lateral view of the implanted side
    for a = ax(:)', view(a, 90 * sign(x + (x == 0)), 0); end
    title(ax(end), sprintf('%s: %s, REM - NREM', sub, strrep(m{1}, '_', ' ')), 'FontWeight', 'normal');
    exportgraphics(fig, fullfile(outDir, sprintf('ascent_ds003848_%s_%s_brain.png', sub, m{1})), 'Resolution', 150);
    close(fig);
end
end

function s = local_p(p)
if ~isfinite(p), s = 'n/a'; elseif p < .001, s = '< .001'; else, s = sprintf('= %.3f', p); end
end

function b = local_base(f)
[~, b] = fileparts(f);
end
