function [EEG, com] = pop_ieeglab_bpc(EEG, varargin)
% pop_ieeglab_bpc() - Basis profile curves of one recording channel
%                     (ieeglab_bpc, Miller et al., 2021), with a figure
%                     (ieeglab_plot_bpc).
%
% Usage:
%   [EEG, com] = pop_ieeglab_bpc(EEG)                          % dialog
%   EEG = pop_ieeglab_bpc(EEG, 'channel', 'RA7')
%   EEG = pop_ieeglab_bpc(EEG, 'channel', 'RA7', 'window', [15 1000], 'plot', false)
%
% Options: 'channel' (required on the command line), those of ieeglab_bpc, and
%   'plot'   draw the figure. Default true.
%
% Needs epoched stimulation data. The result goes to EEG.ieeglab.bpc (see
% ieeglab_bpc for its fields), to plot again or export:
%   ieeglab_plot_bpc(EEG, EEG.ieeglab.bpc)
%
% Cedric Cannard, iEEGLAB, 2026

com = '';
ieeglab_require_data(EEG, 'pop_ieeglab_bpc');
if EEG.trials < 2 || ~strcmp(ieeglab_detect_mode(EEG), 'ccep')
    error('pop_ieeglab_bpc:needsCCEP', ['Basis profile curves need epoched stimulation data (Preprocess iEEG ' ...
        'data with epoching): they group the trials by stimulation site.']);
end
if nargin < 2
    args = local_dialog(EEG);
    if isempty(args), return; end
else
    args = varargin;
end
if mod(numel(args), 2), error('pop_ieeglab_bpc:args', 'Options come in name/value pairs.'); end
names = lower(cellfun(@char, args(1:2:end), 'UniformOutput', false));
vals = args(2:2:end);
k = find(strcmp(names, 'channel'));
if isempty(k), error('pop_ieeglab_bpc:channel', 'Give the recording channel: ''channel'', ''RA7''.'); end
channel = vals{k(end)};
doPlot = true;
kp = find(strcmp(names, 'plot')); if ~isempty(kp), doPlot = logical(vals{kp(end)}); end
keep = ~ismember(names, {'plot', 'channel'});
cargs = reshape([args(1:2:end); args(2:2:end)], 1, []);
cargs = cargs(repelem(keep, 2));

R = ieeglab_bpc(EEG, channel, cargs{:});
if ~isfield(EEG, 'ieeglab') || ~isstruct(EEG.ieeglab), EEG.ieeglab = struct(); end
EEG.ieeglab.bpc = R;
if doPlot, ieeglab_plot_bpc(EEG, R); end

parts = cell(1, numel(names));
for i = 1:numel(names)
    parts{i} = sprintf('''%s'', %s', names{i}, local_literal(vals{i}));
end
com = sprintf('EEG = pop_ieeglab_bpc(EEG, %s);', strjoin(parts, ', '));
end

function args = local_dialog(EEG)
args = {};
labels = {EEG.chanlocs.labels};
good = true(size(labels));
if isfield(EEG.chanlocs, 'status')
    good = ~cellfun(@(x) ~isempty(x) && strcmpi(char(string(x)), 'bad'), {EEG.chanlocs.status});
end
labels = labels(good);
t1 = round(double(EEG.times(end)));
w = [1.3 0.7];
uigeom = {w, 1, w, w, w, w, w, w, [1 1]};
uilist = { ...
    {'style' 'text' 'string' 'Recording channel'}, {'style' 'popupmenu' 'string' labels 'tag' 'channel'}, ...
    {'style' 'text' 'string' 'Every stimulation site''s trials at this channel; trials that stimulate it are left out.'}, ...
    {'style' 'text' 'string' 'Window after the pulse, ms'}, {'style' 'edit' 'string' sprintf('15 %d', min(1000, t1)) 'tag' 'window'}, ...
    {'style' 'text' 'string' 'Baseline subtracted from each trial (mean), ms; empty = none'}, ...
        {'style' 'edit' 'string' '-500 -50' 'tag' 'baseline'}, ...
    {'style' 'text' 'string' 'Starting number of curves (empty = 9, or the number of sites)'}, {'style' 'edit' 'string' '' 'tag' 'q_start'}, ...
    {'style' 'text' 'string' 'Fewer curves until their overlap is at most'}, ...
        {'style' 'popupmenu' 'string' {'Sum 1 (authors'' code)', 'Largest 0.5 (paper)'} 'tag' 'overlap'}, ...
    {'style' 'text' 'string' 'Random starts of each factorization'}, {'style' 'edit' 'string' '20' 'tag' 'n_runs'}, ...
    {'style' 'text' 'string' 'Sites need at least this many trials'}, {'style' 'edit' 'string' '5' 'tag' 'min_trials'}, ...
    {'style' 'checkbox' 'string' 'Plot' 'value' 1 'tag' 'plot'}, {'style' 'text' 'string' ''}};
assert(numel(uilist) == sum(cellfun(@numel, uigeom)), 'pop_ieeglab_bpc: dialog geometry and controls disagree');
[res, ~, ~, out] = inputgui('geometry', uigeom, 'uilist', uilist, 'minwidth', 560, ...
    'title', 'iEEGLAB - Basis profile curves (Miller et al., 2021)', 'helpcom', 'pophelp(''pop_ieeglab_bpc'');');
if isempty(res), return; end
win = local_numbers(out.window);
if numel(win) ~= 2 || ~(win(2) > win(1)), error('pop_ieeglab_bpc:window', 'Enter the window as "start end" in ms, e.g. 15 1000.'); end
bl = local_numbers(out.baseline);
if ~(isempty(bl) || (numel(bl) == 2 && bl(2) > bl(1)))
    error('pop_ieeglab_bpc:baseline', 'Enter the baseline as "start end" in ms, e.g. -500 -50, or leave it empty.');
end
ov = {'sum', 'max'};
args = {'channel', labels{out.channel}, 'window', win, 'baseline', bl, 'overlap', ov{out.overlap}, ...
    'n_runs', local_whole(out.n_runs, 'Random starts', 1), 'min_trials', local_whole(out.min_trials, 'Trials per site', 2)};
if ~isempty(strtrim(out.q_start)), args = [args {'q_start', local_whole(out.q_start, 'Starting number of curves', 1)}]; end
args = [args {'plot', logical(out.plot)}];
end

function v = local_numbers(s)
% Numbers typed with or without brackets and commas; NaN when the text is not numbers
s = strtrim(regexprep(s, '[\[\],;]', ' '));
if isempty(s), v = []; else, v = str2double(strsplit(s)); end
end

function x = local_whole(s, what, least)
x = str2double(s);
if ~(isscalar(x) && isfinite(x) && x >= least && x == round(x))
    error('pop_ieeglab_bpc:number', '%s: enter a whole number, %d or more (got "%s").', what, least, s);
end
end

function s = local_literal(v)
if ischar(v) || isstring(v)
    s = ['''' strrep(char(v), '''', '''''') ''''];
elseif isempty(v)
    s = '[]';
else
    s = mat2str(v);
    if isnumeric(v) && ~isequaln(str2num(s), double(v)), s = mat2str(double(v), 17); end %#ok<ST2NM> exact replay
end
end
