function [EEG, com] = pop_ieeglab_ascent(EEG, varargin)
% pop_ieeglab_ascent() - Entropy, fractal dimension or aperiodic activity of
%                        each contact with the ASCENT plugin, drawn on the brain
%                        (or by lead without coordinates).
%
% Usage:
%   [EEG, com] = pop_ieeglab_ascent(EEG)                          % dialog
%   EEG = pop_ieeglab_ascent(EEG, 'measure', 'FuzzEn')
%   EEG = pop_ieeglab_ascent(EEG, 'measure', 'Aperiodic', 'plot', false)
%
% Options: those of ieeglab_ascent, plus
%   'plot'   draw the values (ieeglab_plot_ascent). Default true
%
% When ASCENT is not installed, or older than 2.2, the dialog offers to
% install the latest release from EEGLAB's extension manager.
%
% Cedric Cannard, iEEGLAB, 2026

com = '';
ieeglab_require_data(EEG, 'pop_ieeglab_ascent');
if ~local_ascent_ready(nargin < 2), return; end

if nargin < 2
    args = local_dialog(EEG);
    if isempty(args), return; end
else
    args = varargin;
end
if mod(numel(args), 2), error('pop_ieeglab_ascent:args', 'Options come in name/value pairs.'); end
names = lower(cellfun(@char, args(1:2:end), 'UniformOutput', false));
doPlot = true;
k = find(strcmp(names, 'plot')); if ~isempty(k), doPlot = logical(args{2 * k(end)}); end
keep = ~strcmp(names, 'plot');
cargs = reshape([args(1:2:end); args(2:2:end)], 1, []);
cargs = cargs(repelem(keep, 2));

[EEG, R] = ieeglab_ascent(EEG, cargs{:});
if doPlot, ieeglab_plot_ascent(EEG, R.measure); end

parts = cell(1, numel(args) / 2);
for i = 1:numel(parts)
    parts{i} = sprintf('''%s'', %s', names{i}, local_literal(args{2 * i}));
end
com = sprintf('EEG = pop_ieeglab_ascent(EEG, %s);', strjoin(parts, ', '));
end

function ok = local_ascent_ready(interactive)
% ASCENT on the path and 2.2 or later; otherwise offer to install it (dialog)
% or explain how (command line).
ok = true;
f = which('eegplugin_ascent');
v = '';
if ~isempty(f) && exist('ascent_compute', 'file')
    t = regexp(fileread(f), 'vers\s*=\s*''([\d.]+)''', 'tokens', 'once');
    if ~isempty(t), v = t{1}; else, v = '0'; end
end
if ~isempty(v)
    a = str2double(strsplit(v, '.')); a(end+1:2) = 0;
    if a(1) > 2 || (a(1) == 2 && a(2) >= 2), return; end
end
if ~interactive
    return                      % ieeglab_ascent gives the error and the command to install
end
if ~isempty(v)
    % an update replaces the old folder: the extension manager does that, an
    % install next to it would leave two versions on the path
    res = questdlg2(sprintf(['ASCENT %s is installed; iEEGLAB needs 2.2 or later. Open the EEGLAB ' ...
        'extension manager to update it?'], v), 'iEEGLAB - ASCENT plugin', 'Cancel', 'Open', 'Open');
    ok = false;
    if strcmpi(res, 'Open'), evalin('base', 'plugin_menu(PLUGINLIST);'); end
    return
end
msg = ['Entropy and aperiodic measures are computed by the ASCENT plugin, which is not installed. ' ...
    'Download and install its latest release from the EEGLAB extension manager now?'];
res = questdlg2(msg, 'iEEGLAB - ASCENT plugin', 'Cancel', 'Install', 'Install');
if ~strcmpi(res, 'Install'), ok = false; return; end
try
    ok = plugin_askinstall('ASCENT', [], true) == 1;
catch ME
    ok = false;
    errordlg2(sprintf('ASCENT could not be installed (%s). Use File > Manage EEGLAB extensions.', ME.message), ...
        'iEEGLAB - ASCENT plugin');
end
ok = ok && exist('ascent_compute', 'file') == 2;
end

function args = local_dialog(EEG)
args = {};
measures = {'FuzzEn', 'SampEn', 'HigFracDim', 'FracDim', 'Aperiodic'};
labels = {'Fuzzy entropy (FuzzEn)', 'Sample entropy (SampEn)', 'Higuchi fractal dimension', ...
    'Box-counting fractal dimension', 'Aperiodic activity (exponent, offset, knee)'};
modes = {'knee', 'fixed'};
w = [1.3 0.7];
uigeom = {[0.6 1.4], 1, w, w, w, w, 1, w, w, 1, [1 1], 1};
uilist = { ...
    {'style' 'text' 'string' 'Measure'}, {'style' 'popupmenu' 'string' labels 'tag' 'measure'}, ...
    {'style' 'text' 'string' 'Entropy' 'fontweight' 'bold'}, ...
    {'style' 'text' 'string' 'Embedding dimension m'}, {'style' 'edit' 'string' '2' 'tag' 'm'}, ...
    {'style' 'text' 'string' 'Similarity bound r (fraction of the SD)'}, {'style' 'edit' 'string' '0.15' 'tag' 'r'}, ...
    {'style' 'text' 'string' 'Time lag tau (samples)'}, {'style' 'edit' 'string' '1' 'tag' 'tau'}, ...
    {'style' 'text' 'string' 'Fuzzy power n (FuzzEn)'}, {'style' 'edit' 'string' '2' 'tag' 'n'}, ...
    {'style' 'text' 'string' 'Aperiodic activity' 'fontweight' 'bold'}, ...
    {'style' 'text' 'string' 'Model'}, {'style' 'popupmenu' 'string' {'Knee (intracranial spectra bend)', 'Fixed (single power law)'} 'tag' 'mode'}, ...
    {'style' 'text' 'string' 'Frequency range, Hz'}, {'style' 'edit' 'string' '1 45' 'tag' 'freqrange'}, ...
    {'style' 'text' 'string' sprintf(['Computed on the %d contacts not marked bad, at %g Hz. Values depend on the rate and the ' ...
        'length of the data: compare at equal rate and duration, after removing line noise.'], ...
        nnz(~local_bad(EEG)), EEG.srate)}, ...
    {'style' 'checkbox' 'string' 'Plot' 'value' 1 'tag' 'plot'}, {'style' 'text' 'string' ''}, ...
    {'style' 'text' 'string' 'ASCENT: Cannard & Delorme (2026), Entropy 28(12), 1301.'} };
assert(numel(uilist) == sum(cellfun(@numel, uigeom)), 'pop_ieeglab_ascent: dialog geometry and controls disagree');
[res, ~, ~, out] = inputgui('geometry', uigeom, 'uilist', uilist, 'minwidth', 560, ...
    'title', 'iEEGLAB - Entropy and aperiodic activity (ASCENT)', 'helpcom', 'pophelp(''pop_ieeglab_ascent'');');
if isempty(res), return; end
measure = measures{out.measure};
args = {'measure', measure};
if strcmp(measure, 'Aperiodic')
    fr = str2num(out.freqrange); %#ok<ST2NM>
    if numel(fr) ~= 2 || fr(1) >= fr(2), error('pop_ieeglab_ascent:freqrange', 'Enter the frequency range as two numbers, e.g. 1 45.'); end
    args = [args {'aperiodicmode', modes{out.mode}, 'freqrange', fr}];
elseif any(strcmp(measure, {'FuzzEn', 'SampEn'}))
    args = [args {'m', str2double(out.m), 'r', str2double(out.r), 'tau', str2double(out.tau)}];
    if strcmp(measure, 'FuzzEn'), args = [args {'n', str2double(out.n)}]; end
end
args = [args {'plot', logical(out.plot)}];
end

function b = local_bad(EEG)
b = false(1, EEG.nbchan);
if isfield(EEG.chanlocs, 'status')
    b = strcmpi(cellfun(@(s) char(string(s)), {EEG.chanlocs.status}, 'UniformOutput', false), 'bad');
end
end

function s = local_literal(v)
if ischar(v) || (isstring(v) && isscalar(v))
    s = ['''' strrep(char(v), '''', '''''') ''''];
elseif iscell(v)
    s = ['{' strjoin(cellfun(@local_literal, v, 'UniformOutput', false), ', ') '}'];
else
    s = mat2str(v);
end
end
