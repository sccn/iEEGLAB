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
% imported: every heartbeat after a cut would be late by the length of the cut.
% An epoched dataset, or one with a stretch cut out, stops with an error: import
% again, or add the heart channels before cutting. Breaks that the recording
% itself has (pauses, rows of events.tsv) are not cuts.
%
% A cut is recognised by its 'boundary' event and by the number of samples. In
% resampled data whose cut lost its own event (deleted, or merged with a pause of
% the recording), the rounding of the resampler can hide a cut shorter than two
% samples at the new rate: the heartbeats are then off by less than one sample
% (three samples and 1.5 when the data were resampled in two or three steps).
% When the data were downsampled and then upsampled, these are samples of the
% lowest rate and the heartbeats can be off by the whole cut, which can be longer
% if the recording has pauses (one more sample for each).
% EEGLAB itself deletes the event of a cut or a pause shorter than one sample at
% the new rate when it is the first event of the dataset.
%
% It also stops when it cannot tell where the heartbeats fall: data with breaks
% that were resampled and whose boundary events were deleted or do not fall where
% one resampling puts them (several steps), and some data downsampled and then
% upsampled. Add the heart channels before resampling such data.
%
% Cedric Cannard, iEEGLAB, 2026

if nargin < 2, verbose = true; end
if ~isfield(EEG, 'ieeglab') || ~isstruct(EEG.ieeglab) || ~isfield(EEG.ieeglab, 'heart') || isempty(EEG.ieeglab.heart)
    if verbose, fprintf('[heart] No heart channel kept aside (EEG.ieeglab.heart): nothing to add.\n'); end
    return
end
H = EEG.ieeglab.heart;
labels = cellstr(H.labels);
dup = ismember(lower(labels), lower({EEG.chanlocs.labels}));
if any(dup)
    warning('ieeglab_add_heart:exists', 'Already a channel, not added again: %s', strjoin(labels(dup), ', '));
    if all(dup), EEG.ieeglab = rmfield(EEG.ieeglab, 'heart'); return; end
end
if EEG.trials > 1
    error('ieeglab_add_heart:epoched', ['The heart channels can only be added to continuous data (this dataset ' ...
        'has %d epochs): add them before epoching.'], EEG.trials);
end
% Breaks (latency, duration): those of the data now, and those the recording had.
% The first imports with heart channels did not note them: possible now if the
% data still have the rate and the length of the recording.
[~, B] = ieeglab_heart_breaks(EEG);
whole = EEG.srate == H.srate && EEG.pnts == size(H.data, 2);  % or a cut made up by samples added in two resamplings
noted = true; breaks = zeros(0, 2);
if isfield(H, 'breaks'), breaks = H.breaks;
elseif whole, breaks = B;
else, noted = false;
end

% EEGLAB gives the boundary event of a cut the length of the cut as duration.
% The recording's own can have one too (EDF+ annotations).
own = breaks(:, 2)' * EEG.srate / H.srate;
isCut = B(:, 2) > 0 & ~any(abs(B(:, 2) - own) <= 1e-6 * own, 2);
if any(isCut)
    c = B(find(isCut, 1), :) / EEG.srate;
    error('ieeglab_add_heart:cut', ['The data have a boundary event of %.4g s at %.3f s that the import did not note. ' ...
        'EEGLAB marks a cut this way, and the heartbeats after a cut would be shifted. Add the heart channels ' ...
        'before cutting (ieeglab_add_heart), or import again.'], c(2), c(1));
end

% The event of a cut may be gone: count the samples. pop_resample works between
% the breaks and rounds every stretch up, so the heart channels are resampled
% with the same breaks, and data that were not cut are never shorter than them.
% Resampled in several steps, the data can be longer by a sample or two: at their
% end without breaks (the last value is held), but at every break otherwise, and
% the heartbeats would drift.
[X, at] = local_resample(H, EEG.srate, breaks(:, 1)');
extra = EEG.pnts - size(X, 2);
hasBreaks = any(breaks(:, 1) > 1) || any(B(:, 1) > 1);        % an event on the first sample breaks nothing
if extra < 0 && ~any(breaks(:, 1) > 1)
    error('ieeglab_add_heart:length', ['The data are %d sample(s) (%.4g s) shorter than the heart channels: a stretch ' ...
        'was cut out after the import, and the heartbeats would be shifted. Add the heart channels before cutting ' ...
        '(ieeglab_add_heart), or import again.'], -extra, -extra / EEG.srate);
end
spare = 0;
if noted && ~hasBreaks, spare = 2; end
if extra < 0 || extra > spare
    error('ieeglab_add_heart:length', ['The heartbeats could be shifted: the data have %d samples, the heart channels ' ...
        '%d at the same rate. The data were resampled in several steps, the recording has breaks (boundary events) ' ...
        'that were deleted or were not noted by the import, or a stretch was cut out or added. Import again, and add ' ...
        'the heart channels (ieeglab_add_heart) before resampling or cutting.'], EEG.pnts, size(X, 2));
end
% A cut over a pause of the recording takes its unknown duration (NaN), and a cut
% can be as long as a break of the recording: a break that is not where the
% recording has one can be a cut. Those of events.tsv (0) cannot.
lost = B(:, 2) ~= 0 & B(:, 1) > 1 & ~any(abs(B(:, 1) - at) < 0.5, 2);
if any(lost)
    error('ieeglab_add_heart:breaks', ['The heartbeats could be shifted: the data have a break (boundary event) at ' ...
        '%.3f s that the import did not note there. Import again, and add the heart channels (ieeglab_add_heart) ' ...
        'before resampling or cutting.'], B(find(lost, 1), 1) / EEG.srate);
end
% The samples that several resamplings add at the breaks can make up for a cut whose
% event was deleted: every break of the recording must still be there, in its place
% (not in data as long as the recording: their events may have been replaced)
gone = ~whole & at > 1 & at <= size(X, 2) & ~any(abs(B(:, 1) - at) < 0.5, 1);
if any(gone)
    error('ieeglab_add_heart:breaks', ['The heartbeats could be shifted: the recording has a break at %.3f s, and the ' ...
        'data no boundary event there. It was deleted, or the data were resampled in several steps or cut. Import ' ...
        'again, and add the heart channels (ieeglab_add_heart) before resampling or cutting.'], at(find(gone, 1)) / EEG.srate);
end
X(:, end+1:EEG.pnts) = repmat(X(:, end), 1, extra);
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
end

function [X, at] = local_resample(H, srate, breaks)
% The heart channels at the dataset's rate, with the resampler of the contacts
% (pop_resample), so that both keep the same timing, and where the breaks fall
X = double(H.data); at = breaks;
if abs(H.srate - srate) <= 1e-6 * srate, return; end
T = eeg_emptyset();
T.data = X; T.nbchan = size(X, 1); T.pnts = size(X, 2); T.trials = 1; T.srate = H.srate; T.xmin = 0;
T.chanlocs = struct('labels', cellstr(H.labels));
if ~isempty(breaks), T.event = struct('type', 'boundary', 'latency', num2cell(breaks)); end
[~, T] = evalc('pop_resample(eeg_checkset(T), srate)');
X = double(T.data);
if ~isempty(breaks), at = reshape([T.event.latency], 1, []); end
end
