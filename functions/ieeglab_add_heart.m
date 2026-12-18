function EEG = ieeglab_add_heart(EEG, verbose)
% ieeglab_add_heart() - Put the heart channels that ieeglab_import kept aside
%                       (EEG.ieeglab.heart: ECG, EKG, PPG) back into the dataset
%                       as channels, for a plugin that needs them (BrainBeats
%                       does this itself).
%
% Usage:
%   EEG = ieeglab_add_heart(EEG)
%   EEG = ieeglab_add_heart(EEG, false)        % quiet
%
% ieeglab_import reads the heart channels with the contacts but keeps them out
% of the channels, so that no iEEGLAB step (bad channels, filters, common
% average, montages, statistics) treats them as contacts. They keep the
% recording's sampling rate and are not filtered. Here they are resampled to
% the dataset's rate when it changed (ieeglab_preprocess's downsampling, or
% pop_resample), with pop_resample as the contacts were, and appended after
% the contacts with their type (ECG, PPG).
% EEG.ieeglab.heart is then removed, so that they are not added twice.
%
% The data must be continuous and cover the same time as when they were
% imported: an epoched dataset, or one with a stretch cut out, stops with an
% error (import again, or add the heart channels before cutting).
%
% Cedric Cannard, iEEGLAB, 2026

if nargin < 2, verbose = true; end
if ~isfield(EEG, 'ieeglab') || ~isstruct(EEG.ieeglab) || ~isfield(EEG.ieeglab, 'heart') || isempty(EEG.ieeglab.heart)
    if verbose, fprintf('[heart] No heart channel kept aside (EEG.ieeglab.heart): nothing to add.\n'); end
    return
end
H = EEG.ieeglab.heart;
if EEG.trials > 1
    error('ieeglab_add_heart:epoched', ['The heart channels can only be added to continuous data (this dataset ' ...
        'has %d epochs): add them before epoching.'], EEG.trials);
end
X = double(H.data);
if abs(H.srate - EEG.srate) > 1e-6 * EEG.srate
    % the resampler of the contacts (pop_resample), so that both keep the same timing
    T = eeg_emptyset();
    T.data = X; T.nbchan = size(X, 1); T.pnts = size(X, 2); T.trials = 1; T.srate = H.srate; T.xmin = 0;
    T.chanlocs = struct('labels', cellstr(H.labels));
    [~, T] = evalc('pop_resample(eeg_checkset(T), EEG.srate)');
    X = double(T.data); clear T
end
d = size(X, 2) - EEG.pnts;
if abs(d) > max(2, ceil(1e-4 * EEG.pnts))
    error('ieeglab_add_heart:length', ['The heart channels cover %.3f s and the data %.3f s: the data were cut ' ...
        'after the import. Add the heart channels before cutting, or import again.'], size(X, 2) / EEG.srate, EEG.pnts / EEG.srate);
end
if d > 0
    X = X(:, 1:EEG.pnts);
elseif d < 0
    X(:, end+1:EEG.pnts) = repmat(X(:, end), 1, -d);
end
labels = cellstr(H.labels);
dup = ismember(lower(labels), lower({EEG.chanlocs.labels}));
if any(dup)
    warning('ieeglab_add_heart:exists', 'Already a channel, not added again: %s', strjoin(labels(dup), ', '));
end
n0 = EEG.nbchan;
add = find(~dup);
EEG.data(n0 + (1:numel(add)), :) = cast(X(add, :), 'like', EEG.data);
for k = 1:numel(add)
    EEG.chanlocs(n0 + k).labels = labels{add(k)};
    EEG.chanlocs(n0 + k).type = H.types{add(k)};
end
EEG.nbchan = size(EEG.data, 1);
EEG.ieeglab = rmfield(EEG.ieeglab, 'heart');
EEG = eeg_checkset(EEG);
if verbose && ~isempty(add)
    fprintf('[heart] Added %s as channel(s) %s.\n', strjoin(labels(add), ', '), mat2str(n0 + (1:numel(add))));
end
