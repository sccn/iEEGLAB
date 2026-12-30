function [EEG, removed] = ieeglab_clear_results(EEG, verbose)
% ieeglab_clear_results() - Remove the results computed on the data, for a step
%                           that has just changed them (new reference, filter,
%                           baseline, epochs, rejected trials): they describe
%                           the data as they were, and would be drawn, exported
%                           or built upon as if current.
%
% Usage:
%   EEG = ieeglab_clear_results(EEG)
%   EEG = ieeglab_clear_results(EEG, false)     % without the line below
%   [EEG, removed] = ieeglab_clear_results(EEG) % and the names of what was removed
%
% Removed from EEG.ieeglab: stats (CRP), n1, ccep_matrix, spectral, bpc, phase,
% contrast and ascent. EEG.ascent, where the ASCENT plugin keeps its own
% outputs, is emptied too, also when they were computed outside iEEGLAB: they
% are measures of the same old data. The records of what was done to the data
% (opt, car, montage, blank, line_noise, bad_channels, rejected_trials, ...) stay.
% When there was something to remove, one line in the command window names it.
%
% Every function that changes the values in EEG.data calls this one, when they did
% change. Removing contacts or adding the heart channels alone does not: the values
% of the others are still right.
% An analysis that stores a new result in EEG.ieeglab adds its field here, and
% calls ieeglab_check_results(EEG, 'store') first: after a step outside iEEGLAB,
% which cannot call this function, that summary of the data tells old results.
%
% Cedric Cannard, iEEGLAB, 2026

if nargin < 2 || isempty(verbose), verbose = true; end
% field of EEG.ieeglab, and its name for the user
R = {'stats', 'CRP'; 'n1', 'N1'; 'ccep_matrix', 'CCEP matrix'; 'spectral', 'spectra'; ...
     'bpc', 'basis profile curves'; 'phase', 'phase consistency'; ...
     'contrast', 'condition contrast'; 'ascent', 'ASCENT measures'};
had = false(size(R, 1), 1);
if isfield(EEG, 'ieeglab') && isstruct(EEG.ieeglab)
    had = isfield(EEG.ieeglab, R(:, 1));
    if any(had), EEG.ieeglab = rmfield(EEG.ieeglab, R(had, 1)); end
    % what was measured on the same data, without a line: the summary of ieeglab_check_results,
    % and the contacts whose baseline was not flat (ieeglab_preprocess lists them anew)
    EEG.ieeglab = rmfield(EEG.ieeglab, intersect(fieldnames(EEG.ieeglab), {'results_of', 'baseline_not_flat'}));
end
% Emptied, not removed: when a dataset without the field is stored over one that
% has it, eeg_store keeps the old dataset's field and returns it in EEG
if isfield(EEG, 'ascent') && ~isempty(EEG.ascent)
    EEG.ascent = [];
    had(strcmp(R(:, 1), 'ascent')) = true;
end
removed = R(had, 2)';
if verbose && any(had)
    fprintf('[results] The data changed: results computed before are removed (%s). Run the analysis again.\n', ...
        strjoin(removed, ', '));
end
end
