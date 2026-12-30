function ieeglab_plot_spectral(EEG, S, varargin)
% ieeglab_plot_spectral() - Draw the result of ieeglab_spectral.
%
% Usage:
%   ieeglab_plot_spectral(EEG, S)
%   ieeglab_plot_spectral(EEG, S, 'channel', 'RA3')       % one contact's time-frequency map
%   ieeglab_plot_spectral(EEG, S, 'brain', false)
%
% Spectrum: the spectrum of every contact (log power), their median in black,
% bad contacts dashed, the band shaded.
% Time-frequency: the normalized time-frequency map (one contact, or the
% average of the good contacts) and the band power of every contact over time;
% then, when the contacts have coordinates, the band value of each contact on
% the brain (ieeglab_topoplot). With band-power statistics in S.stats
% (pop_ieeglab_spectral 'stats'), significant contacts are starred and the
% brain shows only them.
%
% Options:
%   'channel'  contact label or index for the time-frequency map. Default: the
%              average of the good contacts
%   'clim'     colour limits of the time-frequency map
%   'brain'    draw the band value on the brain. Default true
%
% Cedric Cannard, iEEGLAB, 2026

ieeglab_check_results(EEG, S);
p = inputParser;
p.addParameter('channel', []);
p.addParameter('clim', []);
p.addParameter('brain', true);
p.parse(varargin{:});
o = p.Results;
good = ~S.bad & S.n_trials > 0;
cond = '';
if ~isempty(S.condition), cond = sprintf(' - %s', S.condition); end
bandTxt = '';
if ~isempty(S.band), bandTxt = sprintf('%g-%g Hz', S.band(1), S.band(2)); end
% band-power statistics (pop_ieeglab_spectral 'stats'): significant contacts
hasStats = isfield(S, 'stats') && istable(S.stats) && height(S.stats) == numel(S.labels);
sig = false(numel(S.labels), 1);
if hasStats, sig = S.stats.significant; end

if strcmp(S.type, 'spectrum')
    ieeglab_figure('Name', 'iEEG power spectra', 'Position', [80 80 820 520]);
    ax = axes; hold(ax, 'on');
    if ~isempty(S.band)
        yl = [min(S.power(:), [], 'omitnan') max(S.power(:), [], 'omitnan')];
        if all(isfinite(yl)) && yl(1) > 0
            patch(ax, S.band([1 2 2 1]), yl([1 1 2 2]), [1 0.9 0.6], 'EdgeColor', 'none', 'FaceAlpha', 0.5);
        end
    end
    plot(ax, S.freqs, S.power(good, :)', 'Color', [0.55 0.65 0.8]);
    if any(S.bad), plot(ax, S.freqs, S.power(S.bad, :)', '--', 'Color', [0.85 0.35 0.3]); end
    plot(ax, S.freqs, median(S.power(good, :), 1, 'omitnan'), 'k', 'LineWidth', 2);
    set(ax, 'YScale', 'log'); box(ax, 'on'); grid(ax, 'on');
    xlabel(ax, 'Frequency (Hz)', 'FontWeight', 'bold'); ylabel(ax, 'Power (\muV^2/Hz)', 'FontWeight', 'bold');
    title(ax, sprintf('Power spectrum of %d channels (median in black)%s', nnz(good), cond), 'FontWeight', 'normal');
    xlim(ax, [S.freqs(1) S.freqs(end)]);
    what = 'Band power (\muV^2)';
else
    switch S.norm
        case 'db',        unit = 'Power (dB vs baseline)';
        case 'relchange', unit = 'Power (relative change vs baseline)';
        case 'ratio',     unit = 'Power (ratio to baseline)';
        otherwise,        unit = 'Power (\muV^2)';
    end
    if isempty(o.channel)
        M = reshape(mean(S.tf(good, :, :), 1, 'omitnan'), numel(S.freqs), numel(S.times));
        who = sprintf('average of %d channels', nnz(good));
    else
        c = o.channel;
        if ~isnumeric(c), c = find(strcmpi(S.labels, char(c)), 1); end
        if isempty(c), error('ieeglab_plot_spectral:noChannel', 'No contact %s.', char(string(o.channel))); end
        M = reshape(S.tf(c, :, :), numel(S.freqs), numel(S.times));
        who = S.labels{c};
    end
    ieeglab_figure('Name', 'iEEG time-frequency', 'Position', [80 80 1100 480]);
    ax1 = subplot(1, 2, 1);
    fy = S.freqs;
    if numel(fy) < 3 || all(abs(diff(fy, 2)) < 1e-6 * max(fy))
        imagesc(ax1, S.times, fy, M, 'AlphaData', isfinite(M));
    else                                             % imagesc spaces rows evenly: label them
        imagesc(ax1, S.times, 1:numel(fy), M, 'AlphaData', isfinite(M));
        tk = unique(round(linspace(1, numel(fy), min(numel(fy), 10))));
        set(ax1, 'YTick', tk, 'YTickLabel', compose('%g', fy(tk)));
    end
    axis(ax1, 'xy'); set(ax1, 'Color', [0.9 0.9 0.9]);
    cl = o.clim;
    if isempty(cl)
        m = max(abs(M(:)), [], 'omitnan');
        if ~strcmp(S.norm, 'none') && ~strcmp(S.norm, 'ratio') && isfinite(m) && m > 0, cl = [-m m]; end
    end
    if ~isempty(cl), caxis(ax1, cl); end %#ok<CAXIS>
    % colour map and limits before the colour bar: changing the map of an axes
    % that already has one warns "MapColorSpace/ColorBar: Attempt to modify the
    % tree during an update traversal" (R2024a, Apple Silicon)
    colormap(ax1, parula);
    local_zero_line(ax1);
    cb = colorbar(ax1); cb.Label.String = unit;
    xlabel(ax1, 'Time (ms)', 'FontWeight', 'bold'); ylabel(ax1, 'Frequency (Hz)', 'FontWeight', 'bold');
    title(ax1, sprintf('%s%s', who, cond), 'FontWeight', 'normal');

    ax2 = subplot(1, 2, 2);
    B = S.band_tc;
    imagesc(ax2, S.times, 1:size(B, 1), B, 'AlphaData', isfinite(B));
    set(ax2, 'Color', [0.9 0.9 0.9]);
    m = max(abs(B(:)), [], 'omitnan');
    if ~strcmp(S.norm, 'none') && ~strcmp(S.norm, 'ratio') && isfinite(m) && m > 0, caxis(ax2, [-m m]); end %#ok<CAXIS>
    colormap(ax2, parula);
    local_zero_line(ax2);
    lab = S.labels;
    if hasStats, lab(sig) = strcat(lab(sig), ' *'); end
    if size(B, 1) <= 60, set(ax2, 'YTick', 1:size(B, 1), 'YTickLabel', lab, 'FontSize', 7); end
    cb = colorbar(ax2); cb.Label.String = unit;
    xlabel(ax2, 'Time (ms)', 'FontWeight', 'bold'); ylabel(ax2, 'Channel', 'FontWeight', 'bold');
    t2 = sprintf('Band %s, every channel', bandTxt);
    if hasStats
        t2 = sprintf('%s (* %g-%g Hz differs from baseline, %g-%g ms)', t2, S.stats_opt.band, S.stats_opt.window);
    end
    title(ax2, t2, 'FontWeight', 'normal');
    what = sprintf('%s, %g to %g ms', unit, S.band_window(1), S.band_window(2));
end

% ---------------- band value on the brain ----------------
if o.brain && any(isfinite(S.band_value)) && isfield(EEG.chanlocs, 'X') && EEG.nbchan == numel(S.band_value) ...
        && any(arrayfun(@(c) ~isempty(c.X), EEG.chanlocs))
    v = S.band_value;
    if strcmp(S.type, 'spectrum'), v = log10(v); what = 'log10 band power (\muV^2)'; end
    if hasStats && ismember('band_db', S.stats.Properties.VariableNames)
        % the tested change (mean over epochs of window minus baseline, dB): the
        % colour then agrees with the test, which the band average need not
        v = S.stats.band_db;
        bandTxt = sprintf('%g-%g Hz', S.stats_opt.band(1), S.stats_opt.band(2));
        what = sprintf('change from baseline (dB), %g to %g ms', S.stats_opt.window(1), S.stats_opt.window(2));
        nTested = nnz(~isnan(S.stats.p));
        if any(sig)                                  % the others grey, as untested ones
            v(~sig) = NaN;
            what = sprintf('%s; the %d of %d contacts that differ from baseline', what, nnz(sig), nTested);
        else
            what = sprintf('%s; none of %d contacts differs from baseline', what, nTested);
        end
    end
    ieeglab_topoplot(EEG, v, 'title', sprintf('Band %s: %s%s', bandTxt, what, cond));
end
end

function local_zero_line(ax)
hold(ax, 'on');
yl = ylim(ax);
plot(ax, [0 0], yl, 'k--', 'LineWidth', 1);
hold(ax, 'off');
end
