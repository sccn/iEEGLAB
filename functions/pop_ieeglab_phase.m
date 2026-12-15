function [EEG, com] = pop_ieeglab_phase(EEG, varargin)
% pop_ieeglab_phase() - Phase consistency across trials, with a test of
%                       phase and power (ieeglab_phase) and a figure
%                       (ieeglab_plot_phase).
%
% Usage:
%   [EEG, com] = pop_ieeglab_phase(EEG)                        % dialog
%   EEG = pop_ieeglab_phase(EEG, 'condition', 'RA2-RA3')
%   EEG = pop_ieeglab_phase(EEG, 'condition', 'target', 'band', [4 8], 'window', [0 400], 'plot', false)
%
% Options: those of ieeglab_phase, plus
%   'plot'     draw the figure. Default true.
%   'channel'  contact of the figure's time-frequency maps. Default: the one
%              with the strongest rise of phase consistency.
%
% The result goes to EEG.ieeglab.phase (see ieeglab_phase for its fields), to
% plot again or export:
%   ieeglab_plot_phase(EEG, EEG.ieeglab.phase)
%
% Cedric Cannard, iEEGLAB, 2026

com = '';
ieeglab_require_data(EEG, 'pop_ieeglab_phase');
if EEG.trials < 2
    error('pop_ieeglab_phase:needsEpochs', 'Phase consistency across trials needs epoched data (Preprocess iEEG data, epoching).');
end
if nargin < 2
    args = local_dialog(EEG);
    if isempty(args), return; end
else
    args = varargin;
end
if mod(numel(args), 2), error('pop_ieeglab_phase:args', 'Options come in name/value pairs.'); end
names = lower(cellfun(@char, args(1:2:end), 'UniformOutput', false));
vals = args(2:2:end);
doPlot = true; channel = [];
k = find(strcmp(names, 'plot')); if ~isempty(k), doPlot = logical(vals{k(end)}); end
k = find(strcmp(names, 'channel')); if ~isempty(k), channel = vals{k(end)}; end
keep = ~ismember(names, {'plot', 'channel'});
cargs = reshape([args(1:2:end); args(2:2:end)], 1, []);
cargs = cargs(repelem(keep, 2));

S = ieeglab_phase(EEG, cargs{:});
if ~isfield(EEG, 'ieeglab') || ~isstruct(EEG.ieeglab), EEG.ieeglab = struct(); end
EEG.ieeglab.phase = S;
if doPlot, ieeglab_plot_phase(EEG, S, 'channel', channel); end

parts = cell(1, numel(names));
for i = 1:numel(names)
    parts{i} = sprintf('''%s'', %s', names{i}, local_literal(vals{i}));
end
com = sprintf('EEG = pop_ieeglab_phase(EEG%s);', strjoin(strcat({', '}, parts), ''));
end

function args = local_dialog(EEG)
args = {};
[mode, ~] = ieeglab_detect_mode(EEG);
isCCEP = strcmp(mode, 'ccep');
s = unique(ieeglab_epoch_sites(EEG));
s = cellstr(s(s ~= ""));
if isCCEP
    if isempty(s), error('pop_ieeglab_phase:noSites', 'No stimulation site found in the epochs.'); end
    conds = s; condLbl = 'Stimulation site (each site evokes its own response)';
else
    conds = [{'(all epochs)'} s]; condLbl = 'Condition (event at time 0)';
end
t1 = round(double(EEG.times(end)));
baseStr = sprintf('%g 0', round(double(EEG.times(1))));   % left unchanged: the start of the epoch, as the command line
w = [1.3 0.7];
uigeom = {w, 1, w, w, w, 1, w, w, w, w, 1, [1 1], 1};
uilist = { ...
    {'style' 'text' 'string' condLbl}, {'style' 'popupmenu' 'string' conds 'tag' 'cond'}, ...
    {'style' 'text' 'string' 'Time-frequency transform' 'fontweight' 'bold'}, ...
    {'style' 'text' 'string' 'Frequencies, Hz'}, {'style' 'edit' 'string' '4:2:30' 'tag' 'freqs'}, ...
    {'style' 'text' 'string' 'Cycles per frequency (fewer fit a short baseline)'}, {'style' 'edit' 'string' '3' 'tag' 'cycles'}, ...
    {'style' 'text' 'string' 'Time step, ms'}, {'style' 'edit' 'string' '10' 'tag' 'timestep'}, ...
    {'style' 'text' 'string' 'Test' 'fontweight' 'bold'}, ...
    {'style' 'text' 'string' 'Band tested, Hz'}, {'style' 'edit' 'string' '4 12' 'tag' 'band'}, ...
    {'style' 'text' 'string' 'Window tested, ms'}, {'style' 'edit' 'string' sprintf('%d %d', 0, min(500, t1)) 'tag' 'window'}, ...
    {'style' 'text' 'string' 'Baseline, ms (whole windows inside it only)'}, {'style' 'edit' 'string' baseStr 'tag' 'baseline'}, ...
    {'style' 'text' 'string' 'Permutations, and false discovery rate over contacts'}, ...
    {'style' 'edit' 'string' '10000 0.05' 'tag' 'perm'}, ...
    {'style' 'text' 'string' 'Phase up without power: a phase reset, or a response too weak for its power to show.'}, ...
    {'style' 'checkbox' 'string' 'Plot' 'value' 1 'tag' 'plot'}, {'style' 'text' 'string' ''}, ...
    {'style' 'text' 'string' 'Stimulation data: the stimulated contacts are not tested.'}};
assert(numel(uilist) == sum(cellfun(@numel, uigeom)), 'pop_ieeglab_phase: dialog geometry and controls disagree');
[res, ~, ~, out] = inputgui('geometry', uigeom, 'uilist', uilist, 'minwidth', 560, ...
    'title', 'iEEGLAB - Phase consistency across trials', 'helpcom', 'pophelp(''pop_ieeglab_phase'');');
if isempty(res), return; end
freqs = str2num(out.freqs); %#ok<ST2NM>
if isempty(freqs), error('pop_ieeglab_phase:freqs', 'Enter the frequencies, e.g. 4:2:30.'); end
pr = sscanf(out.perm, '%f')';
if numel(pr) ~= 2 || pr(1) < 1 || pr(1) ~= round(pr(1)) || pr(2) <= 0 || pr(2) >= 1
    error('pop_ieeglab_phase:perm', 'Enter the number of permutations and the FDR level (between 0 and 1), e.g. 10000 0.05.');
end
args = {'freqs', freqs, 'cycles', local_number(out.cycles, 'Cycles'), 'timestep', local_number(out.timestep, 'Time step'), ...
    'band', local_pair(out.band, 'Band', true), 'window', local_pair(out.window, 'Window'), ...
    'n_perm', pr(1), 'alpha', pr(2)};
if ~strcmp(strtrim(out.baseline), baseStr), args = [args {'baseline', local_pair(out.baseline, 'Baseline')}]; end
if isCCEP || out.cond > 1, args = [{'condition', conds{out.cond}} args]; end
args = [args {'plot', logical(out.plot)}];
end

function x = local_number(s, what)
x = str2double(s);
if ~(isscalar(x) && isfinite(x) && x > 0)
    error('pop_ieeglab_phase:number', '%s: enter one positive number (got "%s").', what, s);
end
end

function v = local_pair(s, what, sameOk)
% sameOk: the two numbers may be equal (a band of one frequency)
v = str2double(strsplit(strtrim(regexprep(s, '[\[\],;]', ' '))));     % with or without brackets
if nargin < 3, sameOk = false; end
if numel(v) ~= 2 || any(~isfinite(v)) || v(2) < v(1) || (~sameOk && v(2) == v(1))
    error('pop_ieeglab_phase:pair', '%s: enter two increasing numbers, e.g. 0 500.', what);
end
end

function s = local_literal(v)
if iscell(v)
    s = ['{' strjoin(cellfun(@local_literal, v, 'UniformOutput', false), ', ') '}'];
elseif ischar(v) || isstring(v)
    s = ['''' strrep(char(v), '''', '''''') ''''];
elseif islogical(v) && isscalar(v)
    s = mat2str(v);
elseif isnumeric(v) && isvector(v) && numel(v) > 2 && v(2) ~= v(1) ...
        && isequal(str2num(sprintf('%s:%s:%s', mat2str(v(1)), mat2str(v(2) - v(1)), mat2str(v(end)))), v(:)') %#ok<ST2NM>
    s = sprintf('%s:%s:%s', mat2str(v(1)), mat2str(v(2) - v(1)), mat2str(v(end)));   % a regular list, e.g. 4:2:30
else
    s = local_num(v);
end
end

function s = local_num(v)
% Shortest text that gives the number back exactly, so that the history replays it
s = mat2str(v);
if isnumeric(v) && ~isequaln(str2num(s), double(v)), s = mat2str(double(v), 17); end %#ok<ST2NM>
end
