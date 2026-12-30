function info = ieeglab_plot_phase(EEG, S, varargin)
% ieeglab_plot_phase() - Figure of phase consistency across trials
%                        (ieeglab_phase).
%
% Usage:
%   ieeglab_plot_phase(EEG, EEG.ieeglab.phase)
%   ieeglab_plot_phase(EEG, S, 'channel', 'RA7')
%   info = ieeglab_plot_phase(EEG, S, 'draw', false)        % values only
%
% Options:
%   'channel'  contact of the time-frequency maps. Default: the contact with
%              the strongest rise of phase consistency (smallest p).
%   'draw'     default true.
%
% Panels:
%   A  Inter-trial phase coherence of that contact over time and frequency; the
%      grey line on the colour bar is its chance level for this number of
%      trials (sqrt(pi)/2/sqrt(n)); the dashed box is the window and the
%      frequencies of the band tested.
%   B  The same after the average of the trials is subtracted from each one
%      (induced coherence). Its chance level is lower than in A (about half,
%      for random phases), so no chance level is marked.
%   C  Power relative to the baseline, dB.
%   D  Every contact: rise of phase consistency (PPC, window minus baseline)
%      against the change of band power (dB). Filled: phase consistency rose
%      (FDR); black edge: without a significant change of power
%      (phase reset, or a response too weak for its power to show).
%
% Cedric Cannard, iEEGLAB, 2026

ieeglab_check_results(EEG, S);
p = inputParser;
p.addParameter('channel', []);
p.addParameter('draw', true);
p.parse(varargin{:});
o = p.Results;
labels = S.labels;
if isempty(o.channel)
    pp = S.ppc_p; pp(isnan(pp)) = Inf;
    [~, c] = min(pp - 1e-9 * max(0, S.ppc_change));         % ties: the largest rise
    if ~isfinite(pp(c)), c = 1; end
elseif ischar(o.channel) || isstring(o.channel)
    c = find(strcmpi(labels, char(o.channel)), 1);
    if isempty(c), error('ieeglab_plot_phase:channel', 'No contact "%s".', char(o.channel)); end
else
    c = o.channel;
end
one = @(M) reshape(M(c, :, :), numel(S.freqs), numel(S.times));      % freqs x times, also with one frequency
info = struct('channel', labels{c}, 'times', S.times, 'freqs', S.freqs, ...
    'itpc', one(S.itpc), 'itpc_induced', one(S.itpc_induced), 'power', one(S.power), 'chance', S.chance(c), ...
    'ppc_change', S.ppc_change, 'power_change_db', S.power_change_db, ...
    'significant', S.ppc_significant, 'phase_only', S.phase_only);
if ~o.draw, return; end

cond = S.condition; if isempty(cond), cond = 'every epoch'; end
f = ieeglab_figure('Name', sprintf('Phase consistency: %s, %s', cond, labels{c}), 'Position', [80 80 1250 780]);
tl = tiledlayout(f, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, sprintf('%s: %s, %d trials, band %g-%g Hz, window %g-%g ms against baseline %g-%g ms', ...
    cond, labels{c}, S.n_trials(c), S.band_freqs([1 end]), S.window, S.baseline), 'Interpreter', 'none');
cmax = max([info.itpc(:); info.itpc_induced(:); 2 * info.chance], [], 'omitnan');
local_map(nexttile(tl), S, info.itpc, [0 cmax], parula(256), 'A  Inter-trial phase coherence', info.chance);
local_map(nexttile(tl), S, info.itpc_induced, [0 cmax], parula(256), 'B  Induced (average response subtracted)', []);   % no chance mark: subtracting the average lowers it
pm = max(abs(info.power(:)), [], 'omitnan'); if ~(pm > 0), pm = 1; end
local_map(nexttile(tl), S, info.power, [-pm pm], local_diverging(256), 'C  Power relative to baseline (dB)', []);

ax = nexttile(tl); hold(ax, 'on');
x = S.power_change_db; y = S.ppc_change; ok = isfinite(x) & isfinite(y);
sig = S.ppc_significant(:) & ok(:); rs = S.phase_only(:) & ok(:);
scatter(ax, x(ok & ~sig), y(ok & ~sig), 28, [0.6 0.6 0.6]);
scatter(ax, x(sig & ~rs), y(sig & ~rs), 40, [0.84 0.37 0], 'filled');
scatter(ax, x(rs), y(rs), 48, [0 0.45 0.70], 'filled', 'MarkerEdgeColor', 'k', 'LineWidth', 1);
if ok(c), plot(ax, x(c), y(c), 'ko', 'MarkerSize', 12, 'LineWidth', 1.2); end
xline(ax, 0, ':'); yline(ax, 0, ':');
xlabel(ax, 'Band power change (dB, window minus baseline)');
ylabel(ax, 'Phase consistency change (PPC)');
title(ax, sprintf('D  %d of %d contacts: phase aligns; %d without a significant power change', nnz(sig), nnz(ok), nnz(rs)));
legend(ax, {'not significant', 'phase rises, power changes', 'phase only (no significant power change)'}, 'Location', 'best', 'Box', 'off');
box(ax, 'off');
end

function local_map(ax, S, Z, cl, cm, ttl, chance)
nF = numel(S.freqs);                                        % rows 1:nF, labelled: any spacing of the frequencies is drawn right
imagesc(ax, S.times, 1:nF, Z, 'AlphaData', ~isnan(Z));
axis(ax, 'xy'); ylim(ax, [0.5 nF + 0.5]);
tk = unique(round(linspace(1, nF, min(nF, 8))));
set(ax, 'YTick', tk, 'YTickLabel', arrayfun(@(x) sprintf('%.4g', x), S.freqs(tk), 'UniformOutput', false)); colormap(ax, cm); clim(ax, cl);
hold(ax, 'on');
in = find(ismember(S.freqs, S.band_freqs));                 % the frequencies tested
rectangle(ax, 'Position', [S.window(1), in(1) - 0.5, diff(S.window), in(end) - in(1) + 1], 'LineStyle', '--', 'EdgeColor', 'k');
xline(ax, 0, 'k:');
xlabel(ax, 'Time (ms)'); ylabel(ax, 'Frequency (Hz)'); title(ax, ttl);
cb = colorbar(ax);
if ~isempty(chance)
    tk = cb.Ticks; tk = tk(abs(tk - chance) > 0.06 * diff(cl));   % no tick label under the chance one
    cb.Ticks = unique(sort([tk chance]));
    cb.TickLabels = arrayfun(@(t) local_tick(t, chance), cb.Ticks, 'UniformOutput', false);
end
end

function s = local_tick(t, chance)
if abs(t - chance) < 1e-12, s = sprintf('chance %.2f', chance); else, s = sprintf('%.2g', t); end
end

function cm = local_diverging(n)
% blue - white - red
h = floor(n / 2);
b = [0.13 0.40 0.67]; r = [0.70 0.09 0.17]; w = [1 1 1];
cm = [b + (w - b) .* linspace(0, 1, h)'; r + (w - r) .* linspace(1, 0, n - h)'];
end
