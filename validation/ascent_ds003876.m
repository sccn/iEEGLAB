function T = ascent_ds003876(dataDir, outDir, varargin)
% ascent_ds003876() - Fuzzy entropy and aperiodic activity of every ECoG contact
%       awake and asleep, with ASCENT through iEEGLAB (ieeglab_ascent), on a
%       public dataset: OpenNeuro ds003876 (Li et al., 2021; Gunnarsdottir et
%       al., 2022), the 10 participants with an awake and an asleep clip.
%
% Usage:
%   T = ascent_ds003876('C:\data\ds003876', 'C:\out\ascent_ds003876')
%   T = ascent_ds003876(dataDir, outDir, 'seconds', 60, 'subjects', {'pt1'})
%
% Download (about 1.1 GB, CC0): for sub-jh103, jh105, pt1, pt2 and pt3, the files of ses-extraoperative/ieeg whose names hold
% "interictalawake" or "interictalasleep" (run-01), from
%   https://openneuro.org/datasets/ds003876
% Needs the ASCENT plugin (2.2 or later) and EEGLAB's EDF reader (Biosig).
%
% Why this dataset: interictal ECoG at 1000 Hz from the same contacts awake and
% asleep, contacts labelled bad and seizure-onset zone (SOZ) in channels.tsv.
% Sleep, compared with wakefulness, is expected to steepen the aperiodic
% exponent (Lendner et al., 2020) and to lower entropy (e.g. Miskovic et al.,
% 2019): two known effects, within participants.
%
% Steps, the same for both clips of a participant:
%   1  ieeglab_import (ECOG and SEEG channels); contacts marked bad in
%      channels.tsv, flat, or of extreme variance (ieeglab_bad_channels,
%      robust z > 5) removed, and only the contacts good in both clips kept.
%   2  Line noise at 60, 120 and 180 Hz removed by fitted sines
%      (ieeglab_line_noise).
%   3  Common average of the good contacts (ieeglab_car, 'car').
%   4  Resampled to 256 Hz (ASCENT's reference rate; resample, ratio within 1e-5), and the
%      first 'seconds' s kept (default 60 s, the length of the shortest clip).
%   5  ieeglab_ascent: FuzzEn (m = 2, r = .15 SD, n = 2, tau = 1 sample, 3.9 ms)
%      and the aperiodic fit (knee model, 1-45 Hz; and a fixed fit at 30-45 Hz,
%      Lendner et al.'s range).
%
% Statistics: per participant, contacts paired between the clips (signed-rank
% test, two-sided); across participants, the median of each participant's
% contact differences (signed-rank test over 10 participants, and the count).
%
% Participants: the five of NIH and JHH with both clips. The five of the Miami
% centre (umf001-005) are not used: in umf001 and umf003 every contact has a
% comb of regularly spaced zeros in its spectrum above 10 Hz and offsets of
% about 3.5 mV, which no cortical signal produces; umf002's two clips are the
% same file (identical checksums); umf004's asleep clip lasts 47 s; umf005 has
% one usable contact. Given in 'subjects', a participant is still left out when
% the two clips hold the same data, a clip is shorter than 'seconds', fewer than
% 'min_contacts' contacts are good in both, or the recording cannot be read
% (outDir/ascent_ds003876_excluded.csv).
%
% The knee is reported only where it falls inside the fitted 1-45 Hz.
%
% Output: T, one row per contact and clip (also outDir/ascent_ds003876_contacts.csv),
% the per-participant summary (outDir/ascent_ds003876_subjects.csv) and the
% figure (outDir/ascent_ds003876.png and .fig).
%
% Cedric Cannard, iEEGLAB, 2026

p = inputParser;
p.addParameter('seconds', 60);
p.addParameter('subjects', {'jh103','jh105','pt1','pt2','pt3'});
p.addParameter('min_contacts', 10);
p.addParameter('plot', true);
p.addParameter('parallel', false);   % true: ASCENT's parfor over contacts
p.parse(varargin{:});
opt = p.Results;
if ~exist(outDir, 'dir'), mkdir(outDir); end
states = {'interictalawake', 'interictalasleep'};
rows = {}; excluded = cell(0, 2);
for s = 1:numel(opt.subjects)
    sub = opt.subjects{s};
    E = cell(1, 2); soz = cell(1, 2); bad = cell(1, 2); rcar = nan(1, 2);
    try
        for k = 1:2
            f = fullfile(dataDir, ['sub-' sub], 'ses-extraoperative', 'ieeg', ...
                sprintf('sub-%s_ses-extraoperative_task-%s_run-01_ieeg.edf', sub, states{k}));
            [E{k}, soz{k}, bad{k}] = local_read(f);
        end
    catch ME
        fprintf('\n=== %s left out: the recording could not be read (%s)\n', sub, ME.message);
        excluded(end+1, :) = {string(sub), "not read: " + string(ME.message)}; %#ok<AGROW>
        continue
    end
    if isequal(size(E{1}.data), size(E{2}.data)) && isequal(E{1}.data, E{2}.data)
        fprintf('\n=== %s left out: the awake and asleep clips hold the same data\n', sub);
        excluded(end+1, :) = {string(sub), "identical clips"}; %#ok<AGROW>
        continue
    end
    dur = cellfun(@(x) x.pnts / x.srate, E);
    if any(dur < opt.seconds)
        fprintf('\n=== %s left out: a clip is shorter than %g s (%s s)\n', sub, opt.seconds, mat2str(round(dur)));
        excluded(end+1, :) = {string(sub), sprintf("clip of %.0f s", min(dur))}; %#ok<AGROW>
        continue
    end
    % contacts good in both clips, in the same order
    common = intersect({E{1}.chanlocs(~bad{1}).labels}, {E{2}.chanlocs(~bad{2}).labels}, 'stable');
    common = setdiff(common, [{E{1}.chanlocs(bad{1}).labels}, {E{2}.chanlocs(bad{2}).labels}], 'stable');
    if numel(common) < opt.min_contacts
        fprintf('\n=== %s left out: %d contact(s) good in both clips\n', sub, numel(common));
        excluded(end+1, :) = {string(sub), sprintf("%d good contacts", numel(common))}; %#ok<AGROW>
        continue
    end
    for k = 1:2
        [~, ord] = ismember(common, {E{k}.chanlocs.labels});
        E{k} = pop_select(E{k}, 'channel', ord);
        assert(isequal({E{k}.chanlocs.labels}, common(:)') || isequal({E{k}.chanlocs.labels}', common(:)));
        soz{k} = soz{k}(ord);
        [E{k}, rcar(k)] = local_prep(E{k}, opt.seconds);
    end
    fprintf('\n=== %s: %d contacts (%d SOZ), %g s per clip; median correlation between contacts after CAR %.2f, %.2f\n', ...
        sub, numel(common), nnz(soz{1}), opt.seconds, rcar);
    for k = 1:2
        [~, Rf] = ieeglab_ascent(E{k}, 'measure', 'FuzzEn', 'm', 2, 'r', 0.15, 'n', 2, 'tau', 1, 'parallel', opt.parallel);
        [~, Rk] = ieeglab_ascent(E{k}, 'measure', 'Aperiodic', 'aperiodicmode', 'knee', 'freqrange', [1 45], 'parallel', opt.parallel);
        [~, Rx] = ieeglab_ascent(E{k}, 'measure', 'Aperiodic', 'aperiodicmode', 'fixed', 'freqrange', [30 45], 'parallel', opt.parallel);
        n = numel(common);
        rows{end+1} = table(repmat(string(sub), n, 1), repmat(string(erase(states{k}, 'interictal')), n, 1), ...
            string(common(:)), soz{k}(:), repmat(rcar(k), n, 1), Rf.value, Rk.exponent, Rk.offset, Rk.knee_hz, Rk.timescale_ms, ...
            Rk.r_squared, Rx.exponent, Rx.r_squared, ...
            'VariableNames', {'subject','state','contact','soz','car_r','fuzzen','exponent_knee','offset_knee', ...
            'knee_hz','timescale_ms','r2_knee','exponent_30_45','r2_30_45'}); %#ok<AGROW>
    end
end
T = vertcat(rows{:});
writetable(T, fullfile(outDir, 'ascent_ds003876_contacts.csv'));
S = local_summary(T);
writetable(S, fullfile(outDir, 'ascent_ds003876_subjects.csv'));
disp(S);
if ~isempty(excluded)
    X = cell2table(excluded, 'VariableNames', {'subject', 'reason'});
    writetable(X, fullfile(outDir, 'ascent_ds003876_excluded.csv'));
    disp(X);
end
local_group(S);
if opt.plot, local_figure(T, S, outDir); end
end

function [EEG, soz, bad] = local_read(f)
% Contacts bad in channels.tsv, flat, or of extreme variance (robust z of the
% log SD above 5, ieeglab_bad_channels): one contact far off would otherwise
% enter every contact through the common average.
EEG = ieeglab_import(f, 'verbose', false);
tsv = strrep(f, '_ieeg.edf', '_channels.tsv');
C = readtable(tsv, 'FileType', 'text', 'Delimiter', '\t', 'TextType', 'string');
[tf, loc] = ismember(upper(string({EEG.chanlocs.labels})), upper(C.name));
assert(all(tf), 'ascent_ds003876: contacts missing from %s', tsv);
soz = C.soz(loc) == "yes";
[~, B] = ieeglab_bad_channels(EEG, struct('channels_tsv', tsv, 'auto_detect', true, ...
    'action', 'mark', 'verbose', false));
bad = B.status == "bad";
if any(bad)
    fprintf('[%s] bad: %s\n', EEG.setname, strjoin(B.label(bad) + " (" + B.reason(bad) + ")", ', '));
end
end

function [EEG, rcar] = local_prep(EEG, seconds)
% rcar: median correlation between contacts after the common average, a check
% that no contact far off dominates the average (it is near 0 otherwise).
EEG = ieeglab_line_noise(EEG, struct('freqs', [60 120 180], 'verbose', false));
EEG = ieeglab_car(EEG, struct('car_method', 'car'));
% pop_resample fails on the umf rates (999.41, 1024.60 Hz: P*Q of its exact ratio
% exceeds 2^31); a ratio within 1e-5 of 256/srate is used (rate off by < 0.004%)
[pr, qr] = rat(256 / EEG.srate, 1e-5);
X = resample(double(EEG.data)', pr, qr)';
EEG.data = X; EEG.pnts = size(X, 2); EEG.srate = 256; EEG.xmin = 0; EEG.xmax = (EEG.pnts - 1) / 256;
EEG.times = []; EEG.event = []; EEG.urevent = [];
EEG = eeg_checkset(EEG);
n = round(seconds * EEG.srate);
if EEG.pnts < n, error('ascent_ds003876: %s is shorter than %g s.', EEG.setname, seconds); end
EEG = pop_select(EEG, 'point', [1 n]);
if ~isempty(EEG.event)                                  % the cut at the end is no break in the data
    EEG.event(strcmp({EEG.event.type}, 'boundary') & [EEG.event.latency] >= EEG.pnts) = [];
end
EEG.data = double(EEG.data);
C = corr(EEG.data');
rcar = median(C(triu(true(size(C)), 1)));
end

function S = local_summary(T)
subs = unique(T.subject, 'stable');
vars = {'fuzzen', 'exponent_knee', 'exponent_30_45', 'timescale_ms'};
S = table(subs, 'VariableNames', {'subject'});
S.contacts = zeros(numel(subs), 1);
S.soz = zeros(numel(subs), 1);
for v = vars
    S.([v{1} '_awake']) = nan(numel(subs), 1);
    S.([v{1} '_asleep']) = nan(numel(subs), 1);
    S.([v{1} '_diff']) = nan(numel(subs), 1);
    S.([v{1} '_p']) = nan(numel(subs), 1);
end
for i = 1:numel(subs)
    a = T(T.subject == subs(i) & T.state == "awake", :);
    b = T(T.subject == subs(i) & T.state == "asleep", :);
    assert(isequal(a.contact, b.contact));
    S.contacts(i) = height(a);
    S.soz(i) = nnz(a.soz);
    for v = vars
        x = a.(v{1}); y = b.(v{1}); ok = isfinite(x) & isfinite(y);
        S.([v{1} '_awake'])(i) = median(x(ok));
        S.([v{1} '_asleep'])(i) = median(y(ok));
        S.([v{1} '_diff'])(i) = median(y(ok) - x(ok));
        if nnz(ok) > 5, S.([v{1} '_p'])(i) = signrank(y(ok), x(ok)); end
    end
end
end

function local_group(S)
fprintf('\nAcross %d participants (median of each participant''s asleep - awake differences):\n', height(S));
for v = {'fuzzen', 'exponent_knee', 'exponent_30_45', 'timescale_ms'}
    d = S.([v{1} '_diff']);
    fprintf('  %-15s median %+.4f, %d of %d negative, %d of %d with p < .05; signed-rank p = %.4f\n', v{1}, ...
        median(d, 'omitnan'), nnz(d < 0), nnz(isfinite(d)), nnz(S.([v{1} '_p']) < .05), height(S), signrank(d));
end
end

function local_figure(T, S, outDir)
fig = figure('Color', 'w', 'Position', [100 100 1100 380]);
vars = {'fuzzen', 'exponent_knee', 'exponent_30_45'};
names = {'Fuzzy entropy', 'Aperiodic exponent (knee fit, 1-45 Hz)', 'Aperiodic exponent (30-45 Hz)'};
for j = 1:3
    ax = subplot(1, 3, j); hold(ax, 'on');
    for i = 1:height(S)
        a = T.(vars{j})(T.subject == S.subject(i) & T.state == "awake");
        b = T.(vars{j})(T.subject == S.subject(i) & T.state == "asleep");
        plot(ax, [1 2], [median(a, 'omitnan') median(b, 'omitnan')], '-o', 'Color', [.4 .4 .4], ...
            'MarkerFaceColor', [.4 .4 .4], 'MarkerSize', 4);
    end
    set(ax, 'XTick', [1 2], 'XTickLabel', {'Awake', 'Asleep'}, 'XLim', [.6 2.4], 'TickDir', 'out');
    ylabel(ax, 'Median over contacts'); title(ax, names{j}, 'FontWeight', 'normal');
end
exportgraphics(fig, fullfile(outDir, 'ascent_ds003876.png'), 'Resolution', 200);
savefig(fig, fullfile(outDir, 'ascent_ds003876.fig'));
end
