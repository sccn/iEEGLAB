function [EEG, old] = ieeglab_check_results(EEG, how)
% ieeglab_check_results() - Leave out the results that no longer describe the
%                           data because a step outside iEEGLAB changed them
%                           (Tools > Re-reference the data, a filter, epochs
%                           rejected by hand, a line of a script).
%
% Usage:
%   EEG = ieeglab_check_results(EEG)             % before results are drawn, exported or built upon
%   EEG = ieeglab_check_results(EEG, 'store')    % before a new result is stored in EEG.ieeglab
%   [~, old] = ieeglab_check_results(EEG, 'quiet')
%   ieeglab_check_results(EEG, S)                % before S is drawn: an error when it is an old result of EEG
%
% iEEGLAB's own steps remove the results themselves (ieeglab_clear_results).
% EEGLAB's do not know them, so when a result is stored, a summary of the data is
% kept beside it, in EEG.ieeglab.results_of: size, sampling rate, first time and
% one number per contact, made from all samples or, in datasets of more than 20
% million values, from as many spread over the data (a shorter edit between them is
% not seen). When the data no longer give the same summary, the results are removed
% from the dataset returned here, with a warning that names them. 'store' also notes
% the summary of the data as they are now.
%
% old names the results that were removed ({} when they are all current). Contacts
% removed, added or renamed do not count as a change. Results stored by an iEEGLAB
% that kept no summary are taken as current. EEG.ascent, which the ASCENT plugin
% writes itself, is left as it is.
%
% Cedric Cannard, iEEGLAB, 2026

if nargin < 2, how = 'warn'; end
old = {};
store = ischar(how) && strcmp(how, 'store');
if ~isfield(EEG, 'ieeglab') || ~isstruct(EEG.ieeglab), EEG.ieeglab = struct(); end
noted = isfield(EEG.ieeglab, 'results_of') && ~isempty(EEG.ieeglab.results_of);
if ~store && ~noted, return; end

if noted
    S = EEG.ieeglab.results_of;
    now = local_summary(EEG, S.samples);
end
if noted && ~local_same(S, now)
    own = isfield(EEG, 'ascent');                      % ASCENT may have run again since: not ours to judge
    if own, a = EEG.ascent; EEG.ascent = []; end
    D = EEG.ieeglab;
    [EEG, old] = ieeglab_clear_results(EEG, false);
    if own, EEG.ascent = a; end
    if isstruct(how)                                   % drawn from a variable: is it one of the dataset's?
        f = struct2cell(D);
        if ~any(cellfun(@(r) isequaln(r, how), f)), old = {}; end
    end
    if ~isempty(old) && isstruct(how)
        error('ieeglab_check_results:old', ['The data were changed outside iEEGLAB after this result was computed, ' ...
            'and it no longer describes them. Run the analysis again.']);
    elseif ~isempty(old) && ~strcmp(how, 'quiet')
        warning('ieeglab_check_results:old', ['The data were changed outside iEEGLAB after these results were ' ...
            'computed, and they no longer describe them: %s. Run the analysis again.'], strjoin(old, ', '));
    end
end
if store, EEG.ieeglab.results_of = local_summary(EEG, max(10000, floor(2e7 / max(1, size(EEG.data, 1))))); end
end

function S = local_summary(EEG, samples)
% Single, as pop_saveset writes the data: the same after the dataset is saved and opened.
% The weights cos(j^2) hold every frequency: with those of one rhythm, cos(j), a filter
% that spares it (a notch) would change nothing
n = size(EEG.data, 2) * size(EEG.data, 3);
k = unique(round(linspace(1, n, min(n, samples))));
a = zeros(size(EEG.data, 1), 1); b = a;
for i = 1:100000:numel(k)                              % in blocks: little memory, also for data on disk
    j = i:min(i + 99999, numel(k));
    x = double(single(EEG.data(:, k(j))));
    x(~isfinite(x)) = 0;
    a = a + x * cos(j .^ 2)'; b = b + sum(x .^ 2, 2);
end
labels = cellfun(@(c) char(string(c)), {EEG.chanlocs.labels}, 'UniformOutput', false);
S = struct('size', [size(EEG.data, 2) size(EEG.data, 3)], 'srate', EEG.srate, 'xmin', EEG.xmin, ...
    'labels', {labels}, 'samples', samples, 'sum', a', 'norm', sqrt(b)');
end

function tf = local_same(S, T)
tf = isequal(S.size, T.size) && abs(S.srate - T.srate) <= 1e-9 * T.srate && abs(S.xmin - T.xmin) <= 1e-6 / T.srate;
if ~tf, return; end
near = @(i, j) abs(S.sum(i) - T.sum(j)) <= 1e-6 * T.norm(j);    % single precision moves it by about 1e-7 of the norm
known = ismember(T.labels, S.labels);
if ~any(known), S.labels(:) = {''}; T.labels(:) = {''}; known(:) = true; end      % all renamed: the values tell
for j = find(known)
    tf = any(near(strcmp(S.labels, T.labels{j}), j));  % a label can be there twice
    if ~tf, return; end
end
end
