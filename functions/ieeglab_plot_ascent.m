function fig = ieeglab_plot_ascent(EEG, measure, varargin)
% ieeglab_plot_ascent() - Draw one ASCENT value per contact (ieeglab_ascent):
%                         on the brain when the contacts have coordinates,
%                         otherwise as bars grouped by lead.
%
% Usage:
%   ieeglab_plot_ascent(EEG)                       % the last measure computed
%   ieeglab_plot_ascent(EEG, 'FuzzEn')
%   ieeglab_plot_ascent(EEG, 'Aperiodic', 'value', 'timescale_ms')
%   ieeglab_plot_ascent(EEG, 'Aperiodic', 'style', 'bars')
%
% Options:
%   'value'   for Aperiodic: 'exponent' (default), 'offset', 'knee_hz',
%             'timescale_ms' or 'r_squared'
%   'style'   'auto' (default: brain when coordinates exist, else bars),
%             'brain' or 'bars'. The brain map is drawn by ieeglab_topoplot;
%             pass its options after these (e.g. 'clim', [1 3]).
%
% Seizure-onset-zone contacts (chanlocs.clinical_zone, ieeglab_bad_channels)
% are drawn in red in the bar chart. For Aperiodic, a second panel shows each
% contact's power spectrum and their median.
%
% Cedric Cannard, iEEGLAB, 2026

EEG = ieeglab_check_results(EEG);
if ~isfield(EEG, 'ieeglab') || ~isfield(EEG.ieeglab, 'ascent') || isempty(fieldnames(EEG.ieeglab.ascent))
    error('ieeglab_plot_ascent:none', 'No ASCENT result in EEG.ieeglab.ascent: run ieeglab_ascent first.');
end
if nargin < 2 || isempty(measure)
    f = fieldnames(EEG.ieeglab.ascent); measure = f{end};
end
if ~isfield(EEG.ieeglab.ascent, measure)
    error('ieeglab_plot_ascent:measure', 'No %s result; computed: %s.', measure, strjoin(fieldnames(EEG.ieeglab.ascent), ', '));
end
R = EEG.ieeglab.ascent.(measure);
what = 'value'; style = 'auto'; rest = {};
for i = 1:2:numel(varargin)
    switch lower(varargin{i})
        case 'value', what = varargin{i + 1};
        case 'style', style = lower(varargin{i + 1});
        otherwise, rest = [rest varargin(i:i + 1)]; %#ok<AGROW>
    end
end
if strcmp(what, 'value')
    v = R.value; lab = R.unit;
else
    if ~isfield(R, what), error('ieeglab_plot_ascent:value', 'No field %s in the %s result.', what, measure); end
    v = R.(what); lab = strrep(what, '_', ' ');
end
v = double(v(:));
now = cellfun(@(c) char(string(c)), {EEG.chanlocs.labels}, 'UniformOutput', false);
if isfield(R, 'labels') && ~isequal(now(:), R.labels(:))       % contacts removed, added or moved since: by label
    [there, at] = ismember(now, R.labels);
    if any(there) && numel(unique(R.labels)) == numel(R.labels) && numel(unique(at(there))) == nnz(there)
        w = nan(EEG.nbchan, 1); w(there) = v(at(there)); v = w;
        if isfield(R, 'psd'), R.psd = R.psd(ismember(find(R.computed), at), :); end
        if ~all(there), fprintf('[ascent] No %s result for %s.\n', measure, strjoin(now(~there), ', ')); end
    elseif any(there)
        v = [];                                                % a label is there twice: whose value?
    end
end
if numel(v) ~= EEG.nbchan
    error('ieeglab_plot_ascent:channels', 'The contacts of the result (%d) are not those of the dataset (%d): recompute it.', ...
        numel(R.value), EEG.nbchan);
end
ttl = sprintf('%s (ASCENT %s), %d contacts', measure, R.ascent_version, nnz(isfinite(v)));
if ~strcmp(lab, measure), ttl = sprintf('%s: %s', ttl, lab); end

hasXYZ = isfield(EEG.chanlocs, 'X') && any(arrayfun(@(c) ~isempty(c.X) && ~isnan(c.X), EEG.chanlocs(isfinite(v))));
if strcmp(style, 'brain') || (strcmp(style, 'auto') && hasXYZ)
    if ~hasXYZ, error('ieeglab_plot_ascent:noCoords', 'No contact has coordinates: use ''style'', ''bars''.'); end
    ieeglab_topoplot(EEG, v, 'title', ttl, rest{:});
    fig = gcf;
    return
end

% bars, contacts grouped by lead
labels = {EEG.chanlocs.labels};
[lead, num] = ieeglab_lead_number(labels);
ok = find(isfinite(v))';
[~, o] = sortrows(table(lead(ok)', num(ok)', ok'));
ok = ok(o);
soz = false(1, EEG.nbchan);
if isfield(EEG.chanlocs, 'clinical_zone')
    z = lower(string(cellfun(@(c) char(strjoin(string(c))), {EEG.chanlocs.clinical_zone}, 'UniformOutput', false)));
    soz = contains(z, "soz") | contains(z, "seizure");
end
isAp = strcmp(measure, 'Aperiodic') && isfield(R, 'psd');
fig = figure('Color', 'w', 'Name', ttl, 'NumberTitle', 'off', 'Position', [100 100 1100 420]);
if isAp, ax = subplot(1, 3, [1 2]); else, ax = axes(fig); end
hold(ax, 'on');
b = bar(ax, 1:numel(ok), v(ok), 'FaceColor', 'flat', 'EdgeColor', 'none');
b.CData = repmat([.35 .45 .6], numel(ok), 1);
b.CData(soz(ok), :) = repmat([.8 .2 .2], nnz(soz(ok)), 1);
% lead separators
L = lead(ok);
edges = find(L(2:end) ~= L(1:end - 1)) + .5;
for e = edges, xline(ax, e, ':', 'Color', [.7 .7 .7]); end
fin = v(ok);
if ~isempty(fin) && min(fin) < max(fin)
    pad = .05 * (max(fin) - min(fin)); ylim(ax, [min(fin) - pad, max(fin) + pad]);
end
set(ax, 'XTick', 1:numel(ok), 'XTickLabel', labels(ok), 'TickLabelInterpreter', 'none', 'TickDir', 'out', ...
    'XLim', [.4 numel(ok) + .6]);
if numel(ok) > 30, ax.FontSize = 7; end
xtickangle(ax, 90);
ylabel(ax, lab);
t = ttl; if any(soz(ok)), t = sprintf('%s (red: seizure-onset zone)', ttl); end
title(ax, t, 'FontWeight', 'normal', 'Interpreter', 'none');
if isAp
    ax2 = subplot(1, 3, 3); hold(ax2, 'on');
    P = R.psd; f = R.freqs;
    loglog(ax2, f, P', 'Color', [.75 .75 .75]);
    loglog(ax2, f, median(P, 1), 'k', 'LineWidth', 1.5);
    set(ax2, 'XScale', 'log', 'YScale', 'log', 'TickDir', 'out');
    xlabel(ax2, 'Frequency (Hz)'); ylabel(ax2, 'Power (\muV^2/Hz)');
    title(ax2, 'Spectra (black: median)', 'FontWeight', 'normal');
    xlim(ax2, [f(1) f(end)]);
end
end
