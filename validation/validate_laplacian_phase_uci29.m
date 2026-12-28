function out = validate_laplacian_phase_uci29(dataDir)
% validate_laplacian_phase_uci29() - On FieldTrip's intracranial tutorial
%       dataset (SubjectUCI29; Stolk et al., 2018): iEEGLAB's Laplacian
%       reference against FieldTrip's, and its phase consistency across trials
%       against a direct computation and EEGLAB's inter-trial coherence.
%
% Usage:
%   out = validate_laplacian_phase_uci29('C:\data\SubjectUCI29')
%
% dataDir holds SubjectUCI29_data.mat and SubjectUCI29_elec_acpc_fr.mat, from
% download.fieldtriptoolbox.org/tutorial/human_ecog/SubjectUCI29/.
%
% Laplacian. FieldTrip's montage 'laplace' (ft_prepare_montage) takes the
% contacts of one lead in order and subtracts from each the mean of its two
% neighbours, at the ends its one neighbour. Its lines build the matrix here,
% one lead at a time, so FieldTrip need not be installed.
%
% Phase, two checks at the same frequencies and times:
%   - the phase of every trial and window is recomputed by a direct Fourier sum,
%     and from it the inter-trial coherence (length of the mean unit vector) and
%     the pairwise phase consistency (Vinck et al., 2010) by its definition, the
%     mean cosine of the phase difference over every pair of trials;
%   - EEGLAB's timefreq (the function behind newtimef) with one Hann window
%     ('cycles', 0) gives its inter-trial coherence. It is not expected to be
%     identical: EEGLAB removes the mean of each window before the taper and its
%     windows hold an even number of samples, one fewer than iEEGLAB's.
%
% Output out: laplacian (channels, largest difference relative to the largest
% value), phase (one row per frequency: values compared, largest difference from
% the direct computation, r and largest difference from EEGLAB).
%
% Cedric Cannard, iEEGLAB, 2026

f = @(n) fullfile(dataDir, ['SubjectUCI29_' n '.mat']);
EEG = ieeglab_import_fieldtrip(f('data'), 'elec', f('elec_acpc_fr'), 'types', {'LPG*', 'ECOG'; 'LTG*', 'ECOG'; '*', 'SEEG'});
D = pop_select(EEG, 'channel', find(~startsWith({EEG.chanlocs.labels}, {'LPG', 'LTG'})));

% ---------------- Laplacian ----------------
L = pop_ieeglab_reref(D, 'method', 'laplacian');
lab = {D.chanlocs.labels};
lead = regexprep(lab, '\d+$', ''); num = str2double(regexprep(lab, '^.*\D', ''));
R = nan(size(D.data));
for u = unique(lead, 'stable')
    k = find(strcmp(lead, u{1})); [~, o] = sort(num(k)); k = k(o);
    R(k, :) = local_fieldtrip_laplace(numel(k)) * reshape(double(D.data(k, :, :)), numel(k), []);
end
[in, loc] = ismember({L.chanlocs.labels}, lab);
d = reshape(double(L.data), L.nbchan, []) - R(loc(in), :);
out.laplacian = struct('contacts', numel(lab), 'channels', L.nbchan, 'leads', numel(unique(lead)), ...
    'max_rel_diff', max(abs(d(:))) / max(abs(R(:))));
fprintf('Laplacian: %d contacts on %d leads, %d channels; largest difference from FieldTrip''s montage %.1e of the largest value.\n', ...
    out.laplacian.contacts, out.laplacian.leads, out.laplacian.channels, out.laplacian.max_rel_diff);

% ---------------- phase consistency ----------------
fs = D.srate; n = D.trials; out.phase = table();
X = permute(double(D.data), [2 1 3]);
X = X - mean(X, 1);                                         % each trial demeaned, as ieeglab_phase
for winS = [0.3 0.2 0.1]
    W = 2 * round(winS * fs / 2);                           % EEGLAB's window, samples; iEEGLAB's has one more
    fr = 3 * fs / W;                                        % 3 cycles: a frequency of EEGLAB's FFT
    S = [];
    evalc(['S = ieeglab_phase(D, ''freqs'', fr, ''cycles'', W / fs * fr, ''band'', [fr - 1 fr + 1], ' ...
        '''window'', [0 500], ''timestep'', 20, ''n_perm'', 10);']);
    v = find(any(~isnan(squeeze(S.itpc(:, 1, :))), 1));
    itc = squeeze(S.itpc(:, 1, v)); ppc = squeeze(S.ppc(:, 1, v));
    tk = (-W / 2:W / 2)'; hann = 0.5 - 0.5 * cos(2 * pi * (1:W + 1)' / (W + 2));
    [itcD, ppcD, itcE] = deal(zeros(size(itc)));
    for j = 1:numel(v)                                      % direct Fourier sum of each window
        at = round((S.times(v(j)) - D.times(1)) / 1000 * fs) + 1;
        z = reshape(sum(X(at + tk, :, :) .* (hann .* exp(-2i * pi * fr * tk / fs)), 1), D.nbchan, n);
        z = z ./ abs(z);
        itcD(:, j) = abs(mean(z, 2));
        for a = 1:n - 1                                     % every pair of trials
            ppcD(:, j) = ppcD(:, j) + sum(real(z(:, a) .* conj(z(:, a + 1:end))), 2) / (n * (n - 1) / 2);
        end
    end
    for c = 1:D.nbchan                                      % EEGLAB
        Z = []; fq = []; tt = [];
        x = reshape(double(D.data(c, :, :)), D.pnts, n);
        evalc(['[Z, fq, tt] = timefreq(x, fs, ''cycles'', 0, ''winsize'', W, ''padratio'', 1, ' ...
            '''tlimits'', [D.times(1) D.times(end)], ''timesout'', S.times(v), ''freqs'', [fr - 1 fr + 1]);']);
        [df, kf] = min(abs(fq - fr));
        assert(df < 1e-6 && numel(tt) == numel(v) && max(abs(tt(:)' - S.times(v))) < 500 / fs, 'EEGLAB: other frequency or times');
        z = reshape(Z(kf, :, :), numel(tt), n);
        itcE(c, :) = abs(mean(z ./ abs(z), 2))';
    end
    r = corrcoef(itc(:), itcE(:));
    out.phase = [out.phase; table(fr, W / fs, numel(itc), max(abs(itc(:) - itcD(:))), max(abs(ppc(:) - ppcD(:))), ...
        r(1, 2), max(abs(itc(:) - itcE(:))), median(abs(itc(:) - itcE(:))), 'VariableNames', {'freq', 'window_s', ...
        'values', 'itc_vs_direct', 'ppc_vs_direct', 'r_eeglab', 'max_diff_eeglab', 'median_diff_eeglab'})];
end
fprintf('Phase consistency on the %d depth contacts, %d trials:\n', D.nbchan, n);
disp(out.phase);
end

function tra = local_fieldtrip_laplace(n)
% FieldTrip, ft_prepare_montage, case 'laplace' (GPL-3): the matrix of one lead
tra = diag(-0.5 * ones(n - 1, 1), 1) + diag(-0.5 * ones(n - 1, 1), -1) + diag(ones(n, 1), 0);
tra(1, 2) = -1;
tra(end, end - 1) = -1;
end
