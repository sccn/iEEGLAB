function [EEG, com] = pop_ieeglab_contrast(EEG, varargin)
% pop_ieeglab_contrast() - Compare conditions at every contact: evoked
%                          responses, band power or time-frequency power, with
%                          permutation statistics over trials
%                          (ieeglab_contrast) and a figure
%                          (ieeglab_plot_contrast).
%
% Usage:
%   [EEG, com] = pop_ieeglab_contrast(EEG)                        % dialog
%   EEG = pop_ieeglab_contrast(EEG, 'conditions', {'face', 'house'})
%   EEG = pop_ieeglab_contrast(EEG, 'conditions', {'FACES*', 'BUILDINGS*'}, 'measure', 'band', 'band', [70 150])
%
% In the dialog, pick the conditions in the list or type them, separated by
% commas. The first minus the second is tested; with three or more, whether any
% differs. A * stands for any text (FACES*), and ' + ' pools event types
% (house + tool).
%
% Options: those of ieeglab_contrast, plus
%   'plot'     draw the figure. Default true.
%   'channel'  contact shown in detail. Default: the one with the strongest
%              difference.
%
% The result goes to EEG.ieeglab.contrast (see ieeglab_contrast for its
% fields), to plot again or save:
%   ieeglab_plot_contrast(EEG, EEG.ieeglab.contrast, 'channel', 'G12')
%   writetable(EEG.ieeglab.contrast.contacts, 'contacts.tsv', 'FileType', 'text', 'Delimiter', '\t')
%
% Cedric Cannard, iEEGLAB, 2026

com = '';
ieeglab_require_data(EEG, 'pop_ieeglab_contrast');
if EEG.trials < 2
    error('pop_ieeglab_contrast:needsEpochs', 'A contrast of conditions needs epoched data (Preprocess iEEG data, epoching).');
end
if nargin < 2
    args = local_dialog(EEG);
    if isempty(args), return; end
else
    args = varargin;
end
if mod(numel(args), 2), error('pop_ieeglab_contrast:args', 'Options come in name/value pairs.'); end
names = lower(cellfun(@char, args(1:2:end), 'UniformOutput', false));
vals = args(2:2:end);
doPlot = true; channel = [];
k = find(strcmp(names, 'plot')); if ~isempty(k), doPlot = logical(vals{k(end)}); end
k = find(strcmp(names, 'channel')); if ~isempty(k), channel = vals{k(end)}; end
keep = ~ismember(names, {'plot', 'channel'});
cargs = reshape([args(1:2:end); args(2:2:end)], 1, []);
cargs = cargs(repelem(keep, 2));

S = ieeglab_contrast(EEG, cargs{:});
if ~isfield(EEG, 'ieeglab') || ~isstruct(EEG.ieeglab), EEG.ieeglab = struct(); end
EEG.ieeglab.contrast = S;
if doPlot, ieeglab_plot_contrast(EEG, S, 'channel', channel); end

parts = cell(1, numel(names));
for i = 1:numel(names)
    parts{i} = sprintf('''%s'', %s', names{i}, local_literal(vals{i}));
end
com = sprintf('EEG = pop_ieeglab_contrast(EEG%s);', strjoin(strcat({', '}, parts), ''));
end

function args = local_dialog(EEG)
args = {};
s = ieeglab_epoch_sites(EEG);
types = unique(s(s ~= ""));
if numel(types) < 2
    error('pop_ieeglab_contrast:oneCondition', 'The epochs hold %d event type(s): a contrast needs two conditions.', numel(types));
end
n = arrayfun(@(u) nnz(s == u), types);
t0 = round(double(EEG.times(1))); t1 = round(double(EEG.times(end)));
fmax = min(200, floor(double(EEG.srate) / 2) - 1);
band = [70 150]; if band(2) > fmax, band = [max(1, round(fmax / 2)) fmax]; end
w = [1.3 0.7];
measures = {'erp', 'band', 'timefreq'};
over = {'cluster', 'max', 'mean'}; corr = {'fdr', 'by', 'bonferroni', 'none'};
onMeasure = @(h, ~) local_measure_changed(h, measures, t0);
onList = @(h, ~) set(findall(ancestor(h, 'figure'), 'tag', 'conds'), 'string', strjoin(types(get(h, 'value')), ', '));
uigeom = {1, 1, [0.5 1.5], w, 1, w, w, w, 1, w, w, w, 1, w, w, w, 1, 1};
uivert = [1, min(6, max(3, numel(types))), ones(1, 16)];
uilist = { ...
    {'style' 'text' 'string' 'Conditions (trials): select two to compare, or more to test whether any differs' 'fontweight' 'bold'}, ...
    {'style' 'listbox' 'string' cellstr(compose('%s (%d)', types(:), n(:))) 'tag' 'list' 'min' 0 'max' 2 'value' [1 2] 'callback' onList}, ...
    {'style' 'text' 'string' 'Or type them'}, {'style' 'edit' 'string' char(strjoin(types(1:2), ', ')) 'tag' 'conds' ...
        'tooltipstring' 'Separated by commas, first minus second. FACES* takes every type that starts with FACES; house + tool pools two types.'}, ...
    {'style' 'text' 'string' 'Values of the conditions: test a trend (empty: compare them)'}, {'style' 'edit' 'string' '' 'tag' 'values' ...
        'tooltipstring' 'One number per condition, e.g. the gap in ms: the slope of the data on it, over trials. log2([17 33 67]) for a log scale.'}, ...
    {'style' 'text' 'string' 'What is compared' 'fontweight' 'bold'}, ...
    {'style' 'text' 'string' 'Measure'}, {'style' 'popupmenu' 'string' {'Evoked response (uV)', 'Power of a band (dB)', 'Time-frequency power (dB)'} 'tag' 'measure' 'callback' onMeasure}, ...
    {'style' 'text' 'string' 'Window tested, ms'}, {'style' 'edit' 'string' sprintf('0 %d', t1) 'tag' 'window'}, ...
    {'style' 'text' 'string' 'Baseline removed from each trial, ms (empty: none)'}, {'style' 'edit' 'string' '' 'tag' 'baseline'}, ...
    {'style' 'text' 'string' 'Power' 'fontweight' 'bold'}, ...
    {'style' 'text' 'string' 'Band, Hz'}, {'style' 'edit' 'string' sprintf('%g %g', band) 'tag' 'band' 'enable' 'off'}, ...
    {'style' 'text' 'string' 'Frequencies, Hz'}, {'style' 'edit' 'string' sprintf('5:5:%d', 5 * floor(fmax / 5)) 'tag' 'freqs' 'enable' 'off'}, ...
    {'style' 'text' 'string' 'Window of the transform: seconds, or cycles (e.g. "5 cycles")'}, {'style' 'edit' 'string' '0.2' 'tag' 'win' 'enable' 'off'}, ...
    {'style' 'text' 'string' 'Permutation test (trials)' 'fontweight' 'bold'}, ...
    {'style' 'text' 'string' 'Correction over time (and frequency)'}, {'style' 'popupmenu' 'string' {'Clusters', 'Maximum statistic', 'Mean over the window (one test)'} 'tag' 'over'}, ...
    {'style' 'text' 'string' 'Correction over contacts'}, {'style' 'popupmenu' 'string' {'False discovery rate (BH)', 'False discovery rate (BY)', 'Bonferroni', 'None'} 'tag' 'corr'}, ...
    {'style' 'text' 'string' 'Permutations, and significance level'}, {'style' 'edit' 'string' '5000 0.05' 'tag' 'perm'}, ...
    {'style' 'checkbox' 'string' 'Plot' 'value' 1 'tag' 'plot'}, ...
    {'style' 'text' 'string' 'Bad contacts, and those stimulated in a condition, are not tested.'}};
assert(numel(uilist) == sum(cellfun(@numel, uigeom)), 'pop_ieeglab_contrast: dialog geometry and controls disagree');
[res, ~, ~, out] = inputgui('geometry', uigeom, 'geomvert', uivert, 'uilist', uilist, 'minwidth', 620, ...
    'title', 'iEEGLAB - Compare conditions', 'helpcom', 'pophelp(''pop_ieeglab_contrast'');');
if isempty(res), return; end

m = measures{out.measure};
picked = cellstr(types(out.list));                           % as selected in the list: a name may hold a comma
if numel(picked) > 1 && strcmp(out.conds, strjoin(picked, ', ')), conds = reshape(picked, 1, []); else, conds = local_split(out.conds); end
args = {'conditions', conds, 'measure', m, 'window', local_pair(out.window, 'Window')};
if ~isempty(strtrim(out.values))
    vals = str2num(out.values); %#ok<ST2NM>
    if isempty(vals) || numel(vals) ~= numel(conds) || any(~isfinite(vals))
        error('pop_ieeglab_contrast:values', 'Enter one value per condition (%d), e.g. 17 33 67, or leave it empty.', numel(conds));
    end
    args = [args {'values', vals}];
end
if isempty(strtrim(out.baseline)), args = [args {'baseline', 'none'}];
else, args = [args {'baseline', local_pair(out.baseline, 'Baseline')}];
end
if strcmp(m, 'band'), args = [args {'band', local_pair(out.band, 'Band')}]; end
if strcmp(m, 'timefreq')
    freqs = str2num(out.freqs); %#ok<ST2NM>
    if isempty(freqs), error('pop_ieeglab_contrast:freqs', 'Enter the frequencies, e.g. 5:5:200.'); end
    args = [args {'freqs', freqs}];
end
if ~strcmp(m, 'erp'), args = [args local_transform(out.win)]; end
pr = sscanf(out.perm, '%f')';
if numel(pr) ~= 2 || pr(1) < 1 || pr(1) ~= round(pr(1)) || pr(2) <= 0 || pr(2) >= 1
    error('pop_ieeglab_contrast:perm', 'Enter the number of permutations and the level (between 0 and 1), e.g. 5000 0.05.');
end
args = [args {'correct_time', over{out.over}, 'correct', corr{out.corr}, 'n_perm', pr(1), 'alpha', pr(2), 'plot', logical(out.plot)}];
end

function local_measure_changed(h, measures, t0)
% Boxes used by the measure, and the baseline that suits it
f = ancestor(h, 'figure'); m = measures{get(h, 'value')};
onOff = {'off', 'on'};
set(findall(f, 'tag', 'band'), 'enable', onOff{1 + strcmp(m, 'band')});
set(findall(f, 'tag', 'freqs'), 'enable', onOff{1 + strcmp(m, 'timefreq')});
set(findall(f, 'tag', 'win'), 'enable', onOff{1 + ~strcmp(m, 'erp')});
b = findall(f, 'tag', 'baseline');
if strcmp(m, 'erp'), set(b, 'string', ''); elseif isempty(strtrim(get(b, 'string'))), set(b, 'string', sprintf('%d 0', t0)); end
end

function c = local_split(s)
% 'FACES*, house + tool' -> {'FACES*', {'house', 'tool'}}
c = strtrim(strsplit(strtrim(char(s)), ','));
c = c(~cellfun(@isempty, c));
if numel(c) < 2, error('pop_ieeglab_contrast:conditions', 'Select or type at least two conditions, separated by commas.'); end
for k = 1:numel(c)
    q = strtrim(strsplit(c{k}, ' + '));
    if numel(q) > 1, c{k} = q; end
end
end

function a = local_transform(s)
% '0.2' -> a fixed window in seconds; '5 cycles' -> cycles at each frequency
t = regexp(strtrim(s), '^([\d.]+)\s*(s|sec|seconds|c|cycles?)?$', 'tokens', 'once');
v = NaN; if ~isempty(t), v = str2double(t{1}); end
if ~(v > 0), error('pop_ieeglab_contrast:transform', 'Window of the transform: seconds (0.2) or cycles (5 cycles), got "%s".', s); end
if startsWith(t{2}, 'c'), a = {'cycles', v}; else, a = {'tf_window', v}; end
end

function v = local_pair(s, what)
v = str2double(strsplit(strtrim(regexprep(s, '[\[\],;]', ' '))));     % with or without brackets
if numel(v) ~= 2 || ~(v(2) > v(1))
    error('pop_ieeglab_contrast:pair', '%s: enter two increasing numbers, e.g. 0 500.', what);
end
end

function s = local_literal(v)
if iscell(v)
    s = ['{' strjoin(cellfun(@local_literal, reshape(v, 1, []), 'UniformOutput', false), ', ') '}'];
elseif isstring(v) && ~isscalar(v)
    s = local_literal(cellstr(v));
elseif ischar(v) || isstring(v)
    s = ['''' strrep(char(v), '''', '''''') ''''];
elseif islogical(v) && isscalar(v)
    s = mat2str(v);
elseif isnumeric(v) && isvector(v) && numel(v) > 2 && v(2) ~= v(1) ...
        && isequal(str2num(sprintf('%s:%s:%s', mat2str(v(1)), mat2str(v(2) - v(1)), mat2str(v(end)))), v(:)') %#ok<ST2NM>
    s = sprintf('%s:%s:%s', mat2str(v(1)), mat2str(v(2) - v(1)), mat2str(v(end)));   % a regular list, e.g. 4:2:30
else
    s = mat2str(v);
    if isnumeric(v) && ~isequaln(str2num(s), double(v)), s = mat2str(double(v), 17); end %#ok<ST2NM> exact, so that the history replays it
end
end
