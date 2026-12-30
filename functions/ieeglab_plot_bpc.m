function info = ieeglab_plot_bpc(EEG, R, varargin)
% ieeglab_plot_bpc() - Figure of the basis profile curves of one recording
%                      channel (ieeglab_bpc), laid out as figures 3 and 4 of
%                      Miller et al. (2021).
%
% Usage:
%   ieeglab_plot_bpc(EEG, EEG.ieeglab.bpc)
%   info = ieeglab_plot_bpc(EEG, R, 'draw', false)          % values only
%
% Panels:
%   A  Significance matrix of the stimulation sites (t-values of the
%      single-trial cross-projections, negative set to 0, scaled to 1), sites
%      ordered by cluster; lines separate the clusters.
%   B  The basis profile curves (unit norm), one colour per curve.
%   C  Each site's mean signal-to-noise (projection weight over residual), in
%      the colour of its curve; no bar when no curve took it (last). A star:
%      p < 0.05 (one-sample t-test over its trials, uncorrected).
%   D  Electrodes (grey), the recording channel (black), and each site at the
%      midpoint of its two contacts (after a bipolar montage, the mean of the
%      channels that use them), in the colour of its curve, its size
%      growing with the signal-to-noise. Needs contact coordinates.
%
% Reference: Miller, K. J., Muller, K.-R., & Hermes, D. (2021). PLOS
% Computational Biology, 17(9), e1008710. https://doi.org/10.1371/journal.pcbi.1008710
%
% Cedric Cannard, iEEGLAB, 2026

ieeglab_check_results(EEG, R);
p = inputParser;
p.addParameter('draw', true);
p.parse(varargin{:});
o = p.Results;
Q = size(R.B, 2);
cl = R.site_cluster;
snr = R.per_site.snr;
key = cl; key(key == 0) = Q + 1;                             % unassigned last
[~, ord] = sortrows([key -snr]);
labels = {EEG.chanlocs.labels};
xyz = nan(numel(labels), 3);
if isfield(EEG.chanlocs, 'X')
    for c = 1:numel(labels)
        cc = EEG.chanlocs(c);
        if ~isempty(cc.X) && ~isempty(cc.Y) && ~isempty(cc.Z), xyz(c, :) = double([cc.X cc.Y cc.Z]); end
    end
end
[~, sIdx] = ieeglab_canonical_site(cellstr(R.sites), EEG.chanlocs);
pos = nan(numel(R.sites), 3);
for n = 1:numel(R.sites)
    [in, k] = ismember(upper(strtrim(strsplit(char(R.sites(n)), '-'))), upper(strtrim(labels)));
    if ~all(in), k = sIdx{n}; end                           % derived channels: those that use the contacts
    if ~isempty(k), pos(n, :) = mean(xyz(k, :), 1, 'omitnan'); end
end
info = struct('order', ord, 'site_position', pos, 'colors', local_colors(Q));
if ~o.draw, return; end

col = info.colors;
f = ieeglab_figure('Name', sprintf('Basis profile curves: %s', R.channel), 'Position', [80 80 1250 800]);
tl = tiledlayout(f, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, sprintf('%s: %d basis profile curves from %d sites (%d trials), %.0f-%.0f ms', R.channel, Q, ...
    numel(R.sites), sum(R.n_trials), R.window), 'Interpreter', 'none');

ax = nexttile(tl);
imagesc(ax, R.X(ord, ord)); axis(ax, 'square'); colormap(ax, parula(256)); clim(ax, [0 1]); colorbar(ax);
hold(ax, 'on');
brk = find(diff(key(ord))) + 0.5;
for b = brk', xline(ax, b, 'w', 'LineWidth', 1.5); yline(ax, b, 'w', 'LineWidth', 1.5); end
n = numel(R.sites);
if n <= 40
    set(ax, 'XTick', 1:n, 'XTickLabel', cellstr(R.sites(ord)), 'YTick', 1:n, 'YTickLabel', cellstr(R.sites(ord)), ...
        'TickLabelInterpreter', 'none', 'FontSize', 7);
    xtickangle(ax, 90);
end
title(ax, 'A  Significance matrix of the sites');

ax = nexttile(tl); hold(ax, 'on');
for q = 1:Q, plot(ax, R.times, R.B(:, q), 'Color', col(q, :), 'LineWidth', 2); end
yline(ax, 0, ':');
xlabel(ax, 'Time from the pulse (ms)'); ylabel(ax, 'Weight (unit-norm curve)');
legend(ax, arrayfun(@(q) sprintf('curve %d (%d sites)', q, nnz(cl == q)), 1:Q, 'UniformOutput', false), ...
    'Location', 'best', 'Box', 'off');
title(ax, 'B  Basis profile curves'); box(ax, 'off');

ax = nexttile(tl); hold(ax, 'on');
for i = 1:n
    s = ord(i);
    if cl(s) == 0, continue; end
    bar(ax, i, snr(s), 0.8, 'FaceColor', col(cl(s), :), 'EdgeColor', 'none');
    if R.per_site.p(s) < 0.05, text(ax, i, max(snr(s), 0), '*', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom'); end
end
if n <= 40
    set(ax, 'XTick', 1:n, 'XTickLabel', cellstr(R.sites(ord)), 'TickLabelInterpreter', 'none', 'FontSize', 7);
    xtickangle(ax, 90);
end
xlim(ax, [0 n + 1]); xlabel(ax, 'Stimulation site, by curve'); ylabel(ax, 'Signal-to-noise (alpha / |residual|)');
title(ax, 'C  Each site''s weight on its curve (* p < 0.05)'); box(ax, 'off');

ax = nexttile(tl); hold(ax, 'on');
if all(isnan(xyz(:)))
    text(ax, 0.5, 0.5, 'No contact coordinates', 'HorizontalAlignment', 'center'); axis(ax, 'off');
else
    plot3(ax, xyz(:, 1), xyz(:, 2), xyz(:, 3), '.', 'Color', [0.7 0.7 0.7], 'MarkerSize', 10);
    rc = find(strcmp(labels, R.channel), 1);
    if ~isempty(rc), plot3(ax, xyz(rc, 1), xyz(rc, 2), xyz(rc, 3), 'kp', 'MarkerSize', 16, 'MarkerFaceColor', 'k'); end
    sm = max(snr(cl > 0), [], 'omitnan'); if ~(sm > 0), sm = 1; end
    for s = find(cl > 0 & all(isfinite(pos), 2))'
        sz = 30 + 250 * max(snr(s), 0) / sm;
        scatter3(ax, pos(s, 1), pos(s, 2), pos(s, 3), sz, col(cl(s), :), 'filled', 'MarkerEdgeColor', 'k');
    end
    axis(ax, 'equal', 'tight'); view(ax, 3); grid(ax, 'on');
    xlabel(ax, 'x (mm)'); ylabel(ax, 'y (mm)'); zlabel(ax, 'z (mm)');
end
title(ax, 'D  Sites by curve (star: recording channel)');
end

function c = local_colors(Q)
% Okabe-Ito order (distinguishable with colour-vision deficiencies)
base = [0 114 178; 230 159 0; 0 158 115; 204 121 167; 86 180 233; 213 94 0; 240 228 66; 0 0 0] / 255;
c = [base; 0.85 * hsv(max(0, Q - size(base, 1)))];
c = c(1:Q, :);
end
