function info = ieeglab_plot_contrast(EEG, S, varargin)
% ieeglab_plot_contrast() - Figure of a contrast of conditions
%                           (ieeglab_contrast).
%
% Usage:
%   ieeglab_plot_contrast(EEG, EEG.ieeglab.contrast)
%   ieeglab_plot_contrast(EEG, S, 'channel', 'G12')
%   info = ieeglab_plot_contrast(EEG, S, 'draw', false)      % values only
%
% Options:
%   'channel'  contact shown in detail (label or index). Default: the contact with
%              the strongest difference (smallest p, then heaviest cluster).
%   'brain'    with coordinates and two conditions, also draw the difference of
%              each significant contact on the brain (ieeglab_topoplot). Default true.
%   'draw'     default true.
%
% Evoked responses and band power:
%   A  The average of each condition at that contact, with its standard error
%      over trials. Grey: the significant clusters.
%   B  the statistic of every contact over time (S.stat_name: z of Welch's t
%      or F, or t or F with the pooled variance). Full colour: significant clusters;
%      pale: not significant. A star marks the significant contacts.
% Time-frequency power:
%   the map of each condition at that contact, then their difference (F with
%   more than two conditions), the significant clusters outlined; and for every
%   contact, the strongest statistic over frequency at each time.
%
% The brain shows the mean difference over each contact's strongest cluster
% (contacts.cluster_diff): where the conditions differ, and in which
% direction. It was chosen for being large; contacts.window_diff was not.
%
% Cedric Cannard, iEEGLAB, 2026

ieeglab_check_results(EEG, S);
p = inputParser;
p.addParameter('channel', []);
p.addParameter('brain', true);
p.addParameter('draw', true);
p.parse(varargin{:});
o = p.Results;
labels = S.labels; C = numel(labels); K = numel(S.conditions);
trend = local_is_trend(S);
isTF = strcmp(S.measure, 'timefreq');

% ---------------- contact ----------------
if isempty(o.channel)
    pp = S.contacts.p; pp(isnan(pp)) = Inf;
    big = zeros(C, 1);
    for c = 1:C
        m = abs(S.clusters.mass(strcmp(S.clusters.channel, labels{c})));
        if ~isempty(m), big(c) = max(m); end
    end
    [~, r] = sortrows([pp -big]);
    c = r(1);
elseif ischar(o.channel) || isstring(o.channel)
    c = find(strcmpi(labels, char(o.channel)), 1);
    if isempty(c), error('ieeglab_plot_contrast:channel', 'No contact "%s".', char(o.channel)); end
else
    c = o.channel;
    if ~(isscalar(c) && c >= 1 && c <= C && c == round(c)), error('ieeglab_plot_contrast:channel', '''channel'' is a label or an index from 1 to %d.', C); end
end

% every contact over time: over the frequencies, the statistic farthest from 0
if isTF
    A = reshape(S.stat, C, numel(S.freqs), []); A0 = A; A0(isnan(A0)) = 0;
    [~, k] = max(abs(A0), [], 2);
    [ci, ti] = ndgrid(1:C, 1:size(A, 3));
    all_t = reshape(A(sub2ind(size(A), ci(:), k(:), ti(:))), C, []);
    all_sig = reshape(any(S.mask, 2), C, []);
    % where a cluster is significant, the statistic of that cluster
    B = A0; B(~S.mask) = 0; [~, k] = max(abs(B), [], 2);
    inC = reshape(A(sub2ind(size(A), ci(:), k(:), ti(:))), C, []);
    all_t(all_sig) = inC(all_sig);
else
    all_t = S.stat; all_sig = S.mask;
end
k = strcmp(S.clusters.channel, labels{c}) & S.clusters.significant;
v = S.contacts.cluster_diff; v(~S.contacts.significant) = NaN;
info = struct('channel', labels{c}, 'index', c, 'clusters', S.clusters(k, :), 'all_stat', all_t, 'all_significant', all_sig, 'brain_values', v);
if ~o.draw, return; end

col = [0 0.447 0.698; 0.835 0.369 0; 0 0.620 0.451; 0.8 0.475 0.655; 0.35 0.35 0.35; 0.6 0.45 0.1];
col = [col; 0.5 * lines(max(0, K - 6))];
switch S.measure
    case 'erp',      what = 'Evoked response (\muV)'; ttl = 'Evoked responses';
    case 'band',     what = sprintf('%g-%g Hz power (dB)', S.band); ttl = sprintf('%g-%g Hz power', S.band);
    case 'timefreq', what = 'Power (dB)'; ttl = 'Time-frequency power';
end
if ischar(S.baseline), base = ''; else, base = sprintf(', baseline %g to %g ms', round(S.baseline)); end
nS = nnz(S.contacts.significant); nT = nnz(~isnan(S.contacts.p));
pTxt = 'not tested'; if ~isnan(S.contacts.p(c)), pTxt = sprintf('p = %.2g, corrected %.2g', S.contacts.p(c), S.contacts.p_adj(c)); end
versus = strjoin(S.conditions, ' - ');
if K > 2, versus = strjoin(S.conditions, ', '); end
if trend, versus = sprintf('slope over %s (values %s)', strjoin(S.conditions, ', '), mat2str(S.values, 3)); end

if ~isTF
    f = ieeglab_figure('Name', sprintf('%s: %s', ttl, versus), 'Position', [80 80 1250 560]);
    tl = tiledlayout(f, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    title(tl, sprintf('%s: %s%s', ttl, versus, base), 'Interpreter', 'none');
    ax = nexttile(tl); hold(ax, 'on');
    M = reshape(S.mean(c, :, :), [], K); E = reshape(S.sem(c, :, :), [], K);
    lo = min(M - E, [], 'all', 'omitnan'); hi = max(M + E, [], 'all', 'omitnan');
    if ~(hi > lo), lo = -1; hi = 1; end
    yl = [lo hi] + [-0.06 0.06] * (hi - lo);
    half = median(diff(S.times)) / 2;
    sg = S.mask(c, :); d = diff([false sg false]); st = find(d == 1); en = find(d == -1) - 1;
    for q = 1:numel(st)
        x = [S.times(st(q)) - half, S.times(en(q)) + half];
        patch(ax, x([1 2 2 1]), yl([1 1 2 2]), [0.90 0.90 0.90], 'EdgeColor', 'none', 'HandleVisibility', 'off');
    end
    h = gobjects(1, K);
    for j = 1:K
        local_band(ax, S.times, M(:, j)', E(:, j)', col(j, :));
        h(j) = plot(ax, S.times, M(:, j), 'Color', col(j, :), 'LineWidth', 1.6);
    end
    plot(ax, [0 0], yl, 'k:', 'HandleVisibility', 'off'); plot(ax, S.times([1 end]), [0 0], 'k:', 'HandleVisibility', 'off');
    xlim(ax, S.times([1 end])); ylim(ax, yl); box(ax, 'off'); set(ax, 'Layer', 'top');
    xlabel(ax, 'Time (ms)'); ylabel(ax, what);
    title(ax, sprintf('A  %s (%s)', labels{c}, pTxt), 'Interpreter', 'none', 'FontWeight', 'normal');
    legend(ax, h, compose('%s (%d trials)', string(S.conditions(:)), S.n_trials(:)), 'Location', 'northeast', 'Box', 'off', 'Interpreter', 'none');
    local_contacts(nexttile(tl), S, all_t, all_sig, sprintf('B  %d of %d contacts differ', nS, nT));
else
    nP = K + 2; nCol = ceil(nP / 2);
    f = ieeglab_figure('Name', sprintf('%s: %s', ttl, versus), 'Position', [60 60 max(1100, 520 * nCol) 780]);
    tl = tiledlayout(f, 2, nCol, 'TileSpacing', 'compact', 'Padding', 'compact');
    title(tl, sprintf('%s: %s%s, contact %s (%s)', ttl, versus, base, labels{c}, pTxt), 'Interpreter', 'none');
    M = reshape(S.mean(c, :, :, :), numel(S.freqs), numel(S.times), K);
    lim = max(abs(M(:)), [], 'omitnan');
    letter = 'A':'Z';
    for j = 1:K
        if ischar(S.baseline)                                % dB power itself: its own range
            cl = [min(M(:), [], 'omitnan') max(M(:), [], 'omitnan')]; cm = parula(256);
        else
            cl = [-lim lim]; cm = local_diverging(256);
        end
        local_map(nexttile(tl), S, M(:, :, j), cl, cm, sprintf('%s  %s (%d trials)', letter(j), S.conditions{j}, S.n_trials(j)), what, []);
    end
    sg = reshape(S.mask(c, :, :), numel(S.freqs), []);
    if K == 2 || trend
        D = reshape(S.diff(c, :, :), numel(S.freqs), []); m = max(abs(D(:)), [], 'omitnan');
        nm = {'Difference', 'Difference (dB)'}; if trend, nm = {'Slope', 'Slope (dB per unit)'}; end
        local_map(nexttile(tl), S, D, [-m m], local_diverging(256), sprintf('%s  %s, significant clusters outlined', letter(K + 1), nm{1}), nm{2}, sg);
    else
        D = reshape(S.stat(c, :, :), numel(S.freqs), []); m = max(D(:), [], 'omitnan'); if ~(m > 0), m = 1; end
        local_map(nexttile(tl), S, D, [0 m], parula(256), sprintf('%s  %s, significant clusters outlined', letter(K + 1), local_stat_label(S, false)), ...
            local_stat_label(S, false), sg);
    end
    local_contacts(nexttile(tl), S, all_t, all_sig, sprintf('%s  %d of %d contacts differ', letter(K + 2), nS, nT));
end

% ---------------- brain ----------------
if o.brain && (K == 2 || trend) && C > 2 && isfield(EEG.chanlocs, 'X') && numel(EEG.chanlocs) == C && ...
        any(~cellfun(@isempty, {EEG.chanlocs.X})' & isfinite(v))
    ieeglab_topoplot(EEG, v, 'title', sprintf('%s, %s (%s), strongest cluster of the %d significant contacts', ttl, versus, S.units, nS));
end
end

function local_band(ax, t, m, e, col)
% Mean +- standard error, one patch per stretch without NaN
ok = isfinite(m) & isfinite(e);
d = diff([false ok false]); a = find(d == 1); b = find(d == -1) - 1;
for q = 1:numel(a)
    ii = a(q):b(q);
    patch(ax, [t(ii) fliplr(t(ii))], [m(ii) - e(ii), fliplr(m(ii) + e(ii))], col, 'EdgeColor', 'none', 'FaceAlpha', 0.22, 'HandleVisibility', 'off');
end
end

function local_contacts(ax, S, Z, sg, ttl)
% Every contact over time; what is not significant is pale
C = size(Z, 1);
in = S.times >= S.window(1) - 1e-6 & S.times <= S.window(2) + 1e-6;
imagesc(ax, S.times, 1:C, Z, 'AlphaData', isfinite(Z) .* (0.25 + 0.75 * sg));
m = max(abs(Z(:)), [], 'omitnan'); if ~(m > 0), m = 1; end
if numel(S.conditions) > 2 && ~local_is_trend(S)            % F, or its z: large values only
    h = linspace(0, 1, 256)'; cm = (1 - h) .* [1 1 1] + h .* [0.70 0.09 0.17]; cl = [0 m];
else
    cm = local_diverging(256); cl = [-m m];
end
colormap(ax, cm); clim(ax, cl);                              % before the colour bar (see ieeglab_plot_spectral)
set(ax, 'Color', 'w', 'YDir', 'reverse', 'Layer', 'top');
lab = S.labels; s = S.contacts.significant;
lab(s) = strcat(lab(s), ' *');
tk = 1:C; tl = lab;
if C > 60                                                    % only the significant contacts are named
    tk = find(s)';
    if numel(tk) > 60 || isempty(tk)
        tk = unique(round(linspace(1, C, 30))); tl = lab(tk);
    else                                                     % neighbours share one label: no overlap
        g = cumsum([1 diff(tk) > 2]);
        tl = arrayfun(@(k) [strjoin(S.labels(tk(g == k)), ', ') ' *'], 1:g(end), 'UniformOutput', false);
        tk = arrayfun(@(k) mean(tk(g == k)), 1:g(end));
    end
else
    tl = lab(tk);
end
set(ax, 'YTick', tk, 'YTickLabel', tl, 'TickLabelInterpreter', 'none', 'FontSize', max(5, min(9, round(420 / max(numel(tk), 1)))));
hold(ax, 'on');
if S.window(1) <= 0, xline(ax, 0, 'k:'); end
if any(in), xlim(ax, [S.times(find(in, 1)) S.times(find(in, 1, 'last'))]); end
cb = colorbar(ax); cb.Label.String = local_stat_label(S);
xlabel(ax, 'Time (ms)'); ylabel(ax, 'Contact');
title(ax, [ttl ' (*)'], 'FontWeight', 'normal');
box(ax, 'off');
end

function s = local_stat_label(S, over)
if local_is_trend(S), s = sprintf('%s of the slope', S.stat_name);
elseif numel(S.conditions) == 2, s = sprintf('%s (%s - %s)', S.stat_name, S.conditions{:});
elseif strcmp(S.stat_name, 'z'), s = 'z of Welch''s F';
else, s = 'F';
end
if (nargin < 2 || over) && strcmp(S.measure, 'timefreq'), s = [s ', strongest over frequency']; end
end

function local_map(ax, S, Z, cl, cm, ttl, unit, sg)
nF = numel(S.freqs);                                         % rows 1:nF, labelled: any spacing of the frequencies is drawn right
imagesc(ax, S.times, 1:nF, Z, 'AlphaData', ~isnan(Z));
axis(ax, 'xy'); ylim(ax, [0.5 nF + 0.5]);
if ~(cl(2) > cl(1)), cl = [-1 1]; end
tk = unique(round(linspace(1, nF, min(nF, 8))));
set(ax, 'YTick', tk, 'YTickLabel', compose('%.4g', S.freqs(tk)), 'Color', [0.92 0.92 0.92], 'Layer', 'top');
colormap(ax, cm); clim(ax, cl);
hold(ax, 'on');
xline(ax, 0, 'k:');
if ~isempty(sg) && any(sg(:)), local_outline(ax, S.times, sg); end
xlabel(ax, 'Time (ms)'); ylabel(ax, 'Frequency (Hz)'); title(ax, ttl, 'Interpreter', 'none', 'FontWeight', 'normal');
cb = colorbar(ax); cb.Label.String = unit;
box(ax, 'off');
end

function local_outline(ax, t, sg)
% The edges of the significant points, along the sides of the pixels
[nF, nT] = size(sg);
h = median(diff(t)) / 2;
P = false(nF + 2, nT + 2); P(2:end - 1, 2:end - 1) = sg;
[r, c] = find(P(2:end - 1, 1:end - 1) ~= P(2:end - 1, 2:end));      % vertical sides, left of point c
x = [t - h, t(end) + h];
plot(ax, [x(c); x(c)], [r' - 0.5; r' + 0.5], 'k', 'LineWidth', 1.2, 'HandleVisibility', 'off');
[r, c] = find(P(1:end - 1, 2:end - 1) ~= P(2:end, 2:end - 1));      % horizontal sides, below point r
plot(ax, [t(c) - h; t(c) + h], [r' - 0.5; r' - 0.5], 'k', 'LineWidth', 1.2, 'HandleVisibility', 'off');
end

function cm = local_diverging(n)
% blue - white - red
h = floor(n / 2);
b = [0.13 0.40 0.67]; r = [0.70 0.09 0.17]; w = [1 1 1];
cm = [b + (w - b) .* linspace(0, 1, h)'; r + (w - r) .* linspace(1, 0, n - h)'];
end

function t = local_is_trend(S)
t = isfield(S, 'values') && ~isempty(S.values);
end
