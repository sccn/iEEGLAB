function [EEG, info] = ieeglab_icaref(EEG, opt)
% ieeglab_icaref() - ICA-based re-referencing of iEEG (Michelmann et al., 2018).
%
% Usage:
%   EEG = ieeglab_icaref(EEG)
%   [EEG, info] = ieeglab_icaref(EEG, opt)
%
% Independent component analysis unmixes the linear superposition of sources on
% the contacts, which is what re-referencing tries to undo. Following the
% procedure of Michelmann et al. (2018, steps 1-3 and 4a):
%   1. ICA (EEGLAB's runica) on the good contacts, fitted on a copy of the data
%      high-passed at 1 Hz (as the authors' script; the design of FieldTrip's
%      default filter, with longer padding at the edges); the unmixing is then
%      applied to the unfiltered data;
%   2. for every column of the absolute mixing matrix (the component's weights
%      on the contacts), a chi-square statistic of its departure from a uniform
%      distribution, with one degree of freedom fewer than contacts (the
%      expected weight is the column's own mean), as the authors' code
%      (exampleICAreref.m);
%   3. components whose weights are uniform (p > opt.p_broad, default 0.2) are
%      "broad": the reference and other shared signals. They are discarded;
%   4. the local components are projected back to the contacts.
% The result keeps the channel representation; its rank drops by the number of
% broad components. Results computed before are removed (ieeglab_clear_results),
% unless every component is broad: the data are then returned unchanged.
%
% The projection mixes all contacts, so on CCEP epochs the stimulated contacts
% would carry their artifact into every other contact. In the epochs of each
% site they are left out: for the projection only, the mixing matrix predicts
% them from the other contacts. They keep their own signal, minus what the
% projection takes out of that prediction.
%
% Options (fields of opt):
%   .rank        number of components. Default [] = the effective rank of the
%                data used for the fit, estimated from the eigenvalues of its
%                covariance (a common average or a derivation lowers it). Give it
%                explicitly when it is known.
%   .p_broad     chi-square p-value above which a component counts as broad.
%                Default 0.2, as in the paper.
%   .weights     how the absolute mixing weights are scaled before the
%                chi-square. 'fieldtrip' (default): as the authors' code, which
%                takes the mixing matrix from FieldTrip's ft_componentanalysis;
%                FieldTrip divides runica's sphering matrix by its norm
%                (normalisesphere 'yes', its default), which multiplies the mixing
%                matrix by that norm (2 / sqrt of the smallest eigenvalue of the
%                data covariance), so the statistic does not depend on the data's
%                units. With fewer components than contacts (runica's PCA
%                reduction, e.g. after a common average) the norm is that of the
%                reduced data's sphering matrix (2 / sqrt of the smallest kept
%                eigenvalue), as runica's own sphere is then the identity.
%                'normalized': each column divided by its mean, so the
%                test measures only how unevenly the component is spread over the
%                contacts (chi2 = n x CV^2 of the weights). It flags far more
%                components as broad: 45 of 56 against 0 on FieldTrip's UCI29
%                depth leads, 49 of 198 against 14 on ds004696 sub-02, where it
%                removed most of the signal and made contacts without a published
%                response respond. 'raw': the mixing matrix as runica gives it
%                (units of the data: on microvolt iEEG nearly every component
%                tests as local).
%   .fit_window  [start end] ms of each epoch used to estimate the unmixing.
%                Default for CCEP data: the pre-stimulus part, from the epoch
%                start to -50 ms, so the stimulation artifact cannot drive the
%                decomposition; for other data, the whole epoch. The unmixing
%                is then applied to every sample.
%   .max_fit_samples  continuous data: at most this many samples, evenly
%                spaced, estimate the unmixing (ICA is spatial: the order of
%                samples does not matter). Default max(100000, 20 x contacts^2).
%
%   .fit_highpass  cutoff (Hz) of the high-pass applied to the copy of the data
%                the unmixing is fitted on. Default 1, as the authors' script and
%                the usual practice for ICA: slow drifts are large and not
%                stationary, and degrade the decomposition. Zero-phase
%                Butterworth, order 6 (ieeglab_highpass, the design of FieldTrip's
%                default);
%                on epochs, each epoch's fit window is filtered on its own, so
%                the stimulation never enters the filter. The re-referenced data
%                stay unfiltered. 0 fits on the data as they are (e.g. already
%                high-passed).
%
% Continuous data are accepted, except stimulation (CCEP) data, whose pulses
% would drive the decomposition: segment those first.
%   .extended    runica 'extended' option. Default 1 (as pop_runica).
%   .reproducible  true (default) runs runica with its random seed fixed
%                ('rndreset' 'no'), so the same data give the same result; false
%                lets runica seed from the clock, as by default in EEGLAB.
%   .bad_channels  indices or labels to leave out (untouched). Channels with
%                chanlocs.status 'bad' are always left out.
%   .decomposition  the info output of an earlier run on the same data: its
%                mixing and unmixing are used instead of running ICA again, so
%                another .weights or .p_broad can be tried without refitting.
%                Its channels must be the good contacts of EEG.
%   .verbose     default true
%
% Output info: rank, n_components, broad (logical per component), chi2, p,
% mixing (contacts x components) and unmixing, sphere_norm, channels (the
% contacts used), fit_window_ms, fit_highpass.
%
% Reference:
%   Michelmann, S., Treder, M. S., Griffiths, B., Kerren, C., Roux, F.,
%   Wimber, M., Rollings, D., Sawlani, V., Chelvarajah, R., Gollwitzer, S.,
%   Kreiselmeyer, G., Hamer, H., Bowman, H., Staresina, B., & Hanslmayr, S.
%   (2018). Data-driven re-referencing of intracranial EEG based on independent
%   component analysis (ICA). Journal of Neuroscience Methods, 307, 125-137.
%
% Cedric Cannard, iEEGLAB, 2026

if nargin < 2 || isempty(opt), opt = struct(); end
def = struct('rank', [], 'p_broad', 0.2, 'weights', 'fieldtrip', 'fit_window', [], 'fit_highpass', 1, ...
    'extended', 1, 'reproducible', true, ...
    'bad_channels', [], 'verbose', true, 'max_fit_samples', [], 'decomposition', []);
for f = fieldnames(def)'
    if ~isfield(opt, f{1}), opt.(f{1}) = def.(f{1}); end
end
opt.weights = lower(char(opt.weights));
if ~ismember(opt.weights, {'fieldtrip', 'normalized', 'raw'})
    error('ieeglab_icaref:weights', 'weights must be ''fieldtrip'' (default), ''normalized'' or ''raw''.');
end
if isempty(opt.fit_highpass), opt.fit_highpass = 0; end
if ~(isscalar(opt.fit_highpass) && isfinite(opt.fit_highpass) && opt.fit_highpass >= 0 && ...
        opt.fit_highpass < EEG.srate / 2)
    error('ieeglab_icaref:fitHighpass', 'fit_highpass must be 0 (none) or a cutoff below %g Hz.', EEG.srate / 2);
end
if isempty(which('runica'))
    error('ieeglab_icaref:noRunica', 'runica (EEGLAB) is not on the path. Start EEGLAB first.');
end
continuous = size(EEG.data, 3) == 1 && (~isfield(EEG, 'epoch') || isempty(EEG.epoch));
if continuous && strcmp(ieeglab_detect_mode(EEG), 'ccep')
    error('ieeglab_icaref:ccepContinuous', ...
        ['On continuous stimulation data the pulses would drive the decomposition. Segment the data ' ...
         'first: the unmixing is then fitted on the pre-stimulus part of each epoch.']);
end

% ---- channels: good contacts only
labels = {EEG.chanlocs.labels};
bad = false(1, EEG.nbchan);
if isfield(EEG.chanlocs, 'status')
    bad = cellfun(@(x) ~isempty(x) && strcmpi(char(string(x)), 'bad'), {EEG.chanlocs.status});
end
if ~isempty(opt.bad_channels)
    if isnumeric(opt.bad_channels), bad(opt.bad_channels) = true;
    else, bad(ismember(lower(labels), lower(cellstr(opt.bad_channels)))) = true; end
end
% A sample blanked with NaN on every contact costs no contact; any other
% non-finite sample does, as the projection would spread it to all of them
notFinite = ~isfinite(EEG.data);
notFinite = notFinite(~bad, :, :);
blanked = all(notFinite, 1);
bad(~bad) = reshape(any(any(notFinite & ~blanked, 2), 3), 1, []);
good = find(~bad);
nGood = numel(good);
if nGood < 3
    error('ieeglab_icaref:tooFewChannels', 'ICA re-referencing needs at least 3 good contacts (%d here).', nGood);
end

if ~isempty(opt.decomposition)
    % ---- an earlier decomposition of the same data
    D = opt.decomposition;
    if ~isequal(cellstr(D.channels(:))', labels(good))
        error('ieeglab_icaref:decomposition', ...
            'The decomposition was fitted on other contacts than the good contacts of this dataset.');
    end
    U = D.unmixing; A = D.mixing; sNorm = D.sphere_norm;
    r = size(U, 1); estRank = D.estimated_rank; opt.fit_window = D.fit_window_ms;
    if isfield(D, 'fit_highpass'), opt.fit_highpass = D.fit_highpass; else, opt.fit_highpass = 0; end
    if ~continuous, X = double(EEG.data); end
    prevThreads = maxNumCompThreads;
else
    % ---- samples used to estimate the unmixing
    t = double(EEG.times(:))';
    if isempty(opt.fit_window)
        if strcmp(ieeglab_detect_mode(EEG), 'ccep')
            opt.fit_window = [t(1) -50];
        else
            opt.fit_window = [t(1) t(end)];
        end
    end
    fitIdx = t >= opt.fit_window(1) & t <= opt.fit_window(2) & ~any(blanked, 3);
    if nnz(fitIdx) < 10
        error('ieeglab_icaref:fitWindow', 'The fit window [%g %g] ms holds fewer than 10 samples.', opt.fit_window);
    end
    hp = opt.fit_highpass > 0;
    if continuous
        % evenly spaced samples, without copying the whole recording to double;
        % with the high-pass, a few contacts at a time are filtered whole
        if isempty(opt.max_fit_samples), opt.max_fit_samples = max(1e5, 20 * nGood^2); end
        idx = find(fitIdx);
        idx = idx(1:ceil(numel(idx) / opt.max_fit_samples):end);
        if hp
            Xfit = zeros(nGood, numel(idx));
            for c0 = 1:8:nGood
                rows = c0:min(nGood, c0 + 7);
                Y = ieeglab_highpass(EEG.data(good(rows), :), EEG.srate, opt.fit_highpass);
                Xfit(rows, :) = Y(:, idx);
            end
            clear Y
        else
            Xfit = double(EEG.data(good, idx));
        end
    else
        X = double(EEG.data);
        if hp
            % each epoch's fit window filtered on its own (the samples after it,
            % such as the stimulation, never enter the filter)
            % (in blocks of epochs: the padded copy is three times the window)
            win = find(t >= opt.fit_window(1) & t <= opt.fit_window(2));
            Xw = zeros(nGood, numel(win), size(X, 3));
            for e0 = 1:32:size(X, 3)
                ee = e0:min(size(X, 3), e0 + 31);
                Xw(:, :, ee) = ieeglab_highpass(X(good, win, ee), EEG.srate, opt.fit_highpass);
            end
            Xfit = reshape(Xw(:, fitIdx(win), :), nGood, []);
            clear Xw
        else
            Xfit = reshape(X(good, fitIdx, :), nGood, []);
        end
    end

    % ---- effective rank of the data used for the fit
    ev = sort(eig(cov(Xfit')), 'descend');
    estRank = nnz(ev > ev(1) * 1e-7);
    r = opt.rank;
    if isempty(r), r = estRank; end
    r = min(r, nGood);
    if r > estRank
        warning('ieeglab_icaref:rankAboveEstimate', ...
            'Requested %d components but the data have an estimated rank of %d; ICA may be unstable.', r, estRank);
    end
    nSamp = size(Xfit, 2);
    if nSamp < 20 * r^2 && opt.verbose
        fprintf('[ICA ref] %d samples for %d components (fewer than the 20 x rank^2 often recommended).\n', nSamp, r);
    end

    % ---- ICA
    % runica works on small matrices, where multithreaded BLAS is much slower than
    % one thread (about 100 times on a busy 16-thread machine); restore afterwards.
    % runica switches the global generator to its own legacy state: restore it too.
    prevRng = rng;
    prevThreads = maxNumCompThreads(1);
    cleanup = onCleanup(@() local_restore(prevRng, prevThreads));
    args = {'extended', opt.extended, 'verbose', 'off', 'rndreset', iff(opt.reproducible, 'no', 'yes')};
    if r < nGood, args = [args {'pca', r}]; end
    [~, w, s] = evalc('runica(Xfit, args{:})');
    U = w * s;                          % r x nGood unmixing
    A = pinv(U);                        % nGood x r mixing: column k = component k on the contacts
    if r < nGood
        % after its PCA reduction runica returns an identity sphere; the sphering
        % matrix of the reduced data (2 x inverse square root of their covariance,
        % whose eigenvalues are the r largest of ev) has norm 2 / sqrt(ev(r))
        sNorm = 2 / sqrt(max(ev(r), ev(1) * eps));
    else
        sNorm = norm(s);                % = 2 / sqrt(ev(end))
    end
end

% ---- broadness: chi-square of |mixing weights| against their mean, df = contacts - 1
aw = abs(A);
switch opt.weights
    case 'normalized', aw = aw ./ mean(aw, 1);           % mean 1 per column: unit-free
    case 'fieldtrip',  aw = aw * sNorm;                  % FieldTrip's unit-norm sphere: unit-free
    case 'raw'                                           % as the weights come (units of the data)
end
e = mean(aw, 1);
chi2 = sum((aw - e).^2, 1) ./ e;
p = gammainc(chi2 / 2, (nGood - 1) / 2, 'upper');   % chi-square upper tail, df nGood - 1
broad = p > opt.p_broad;
if all(broad)
    warning('ieeglab_icaref:allBroad', 'All %d components are broad (p > %g); the data are left unchanged.', r, opt.p_broad);
    broad(:) = false;
    keepAll = true;
else
    keepAll = false;
end

% ---- back-project the local components onto the contacts, every sample
if ~keepAll
    P = A(:, ~broad) * U(~broad, :);        % nGood x nGood projector
    if continuous
        % block by block in the data's class, with all BLAS threads again
        maxNumCompThreads(prevThreads);
        for b0 = 1:2^20:EEG.pnts
            k = b0:min(EEG.pnts, b0 + 2^20 - 1);
            EEG.data(good, k) = cast(P * double(EEG.data(good, k)), 'like', EEG.data);
        end
    else
        [epochs, left] = local_site_epochs(EEG, good);
        for g = 1:numel(epochs)
            tr = epochs{g};
            Y = local_project(reshape(X(good, :, tr), nGood, []), P, A, left{g});
            X(good, :, tr) = reshape(Y, nGood, EEG.pnts, numel(tr));
        end
        EEG.data = cast(X, 'like', EEG.data);
    end
end
EEG.ref = 'ICA re-referencing (Michelmann et al., 2018)';
info = struct('method', 'ica', 'rank', r, 'estimated_rank', estRank, 'n_components', r, ...
    'broad', broad, 'chi2', chi2, 'p', p, 'p_broad', opt.p_broad, 'weights', opt.weights, ...
    'mixing', A, 'unmixing', U, 'sphere_norm', sNorm, 'channels', {labels(good)}, ...
    'fit_window_ms', opt.fit_window, 'fit_highpass', opt.fit_highpass, 'reproducible', opt.reproducible);
if ~isfield(EEG, 'ieeglab'), EEG.ieeglab = struct(); end
EEG.ieeglab.car = info;
if ~keepAll, EEG = ieeglab_clear_results(EEG, opt.verbose); end   % computed before this reference
if opt.verbose
    fprintf(['[ICA ref] %d good contacts, rank %d (estimated %d); %d of %d components broad ' ...
        '(p > %g) removed; fit on %g to %g ms%s.\n'], nGood, r, estRank, nnz(broad), r, opt.p_broad, opt.fit_window, ...
        iff(opt.fit_highpass > 0, sprintf(', high-passed at %g Hz', opt.fit_highpass), ''));
end
end

function [epochs, left] = local_site_epochs(EEG, good)
% The epochs of each stimulation site and which of the good contacts it stimulates.
% Data without stimulation: one group, every epoch, no contact left out.
epochs = {1:EEG.trials};
left = {false(numel(good), 1)};
if ~strcmp(ieeglab_detect_mode(EEG), 'ccep'), return; end
[sites, stimIdx] = ieeglab_epoch_sites(EEG);
[~, ~, grp] = unique(sites);
epochs = accumarray(grp(:), (1:EEG.trials)', [], @(x) {x'});
left = cell(size(epochs));
for g = 1:numel(epochs)
    left{g} = ismember(good(:), vertcat(stimIdx{epochs{g}}));
end
end

function Y = local_project(Z, P, A, left)
% Z: (contacts x samples). Contacts in left do not enter the projection: the model
% predicts them from the others, and they keep what is theirs alone.
if ~any(left), Y = P * Z; return; end
own = Z(left, :);
Z(left, :) = A(left, :) * (pinv(A(~left, :)) * Z(~left, :));
Y = P * Z;
Y(left, :) = own - (Z(left, :) - Y(left, :));
end

function local_restore(prevRng, prevThreads)
rng(prevRng);
maxNumCompThreads(prevThreads);
end

function out = iff(c, a, b)
if c, out = a; else, out = b; end
end
