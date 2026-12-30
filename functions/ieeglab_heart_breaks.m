function [EEG, B] = ieeglab_heart_breaks(EEG)
% ieeglab_heart_breaks() - Note where the recording itself has breaks, beside
%                          the heart channels that ieeglab_import kept aside.
%
% Usage:
%   EEG = ieeglab_heart_breaks(EEG)
%   [EEG, B] = ieeglab_heart_breaks(EEG)       % and the breaks the data have now
%
% A recording can hold breaks of its own ('boundary' events: pauses of a
% BrainVision recording, annotations of an EDF+ file, rows of events.tsv).
% ieeglab_add_heart has to tell them from a stretch cut out later, and
% pop_resample works between them, so the heart channels must be resampled with
% the same ones to stay on the contacts.
%
% EEG.ieeglab.heart.breaks and B hold one row per break: its latency and its
% duration, in samples. The duration is NaN when not known (BrainVision), and 0
% for a row of events.tsv, which its tsv_row already tells from a cut.
% ieeglab_import and ieeglab_load call this function. Nothing is noted once the
% data have another rate or another length than the heart channels.
%
% Cedric Cannard, iEEGLAB, 2026

B = zeros(0, 2);
if ~isfield(EEG, 'ieeglab') || ~isfield(EEG.ieeglab, 'heart') || isempty(EEG.ieeglab.heart), return; end
if ~isempty(EEG.event)
    b = EEG.event(eeg_findboundaries(EEG.event));
    B = zeros(numel(b), 2);
    for k = 1:numel(b)
        B(k, 1) = b(k).latency;
        listed = isfield(b, 'tsv_row') && any(isfinite(b(k).tsv_row));
        if ~listed && isfield(b, 'duration') && ~isempty(b(k).duration), B(k, 2) = b(k).duration; end
    end
end
H = EEG.ieeglab.heart;
if EEG.trials == 1 && EEG.srate == H.srate && EEG.pnts == size(H.data, 2), EEG.ieeglab.heart.breaks = B; end
end
