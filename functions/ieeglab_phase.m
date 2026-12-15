function S = ieeglab_phase(EEG, varargin)
% ieeglab_phase() - Phase consistency across trials: after the event, do the
%                   trials' phases align more than in the baseline, and does
%                   power rise too? Compute only.
%
% Usage:
%   S = ieeglab_phase(EEG)                                   % task data, every epoch
%   S = ieeglab_phase(EEG, 'condition', 'target')            % one condition
%   S = ieeglab_phase(EEG, 'condition', 'RA1-RA2')           % CCEP: one stimulation site
%   S = ieeglab_phase(EEG, 'freqs', 4:1:12, 'band', [4 8], 'window', [0 400])
%
% Options (name/value):
%   'freqs'      frequencies (Hz). Default 4:2:30.
%   'cycles'     cycles of the Hann-tapered sinusoid at each frequency (window
%                = cycles / frequency). Default 3, so that low frequencies fit
%                in the baseline of 1 s epochs.
%   'timestep'   ms between output times. Default 10.
%   'baseline'   [start end] ms; only times whose whole window lies inside it.
%                Default [epoch start, 0].
%   'window'     [start end] ms of the times tested after the event. Default
%                [0 500]. Each time is the centre of its analysis window (cycles /
%                frequency long): the first times also hold samples from before
%                the event.
%   'band'       [low high] Hz tested. Default [4 12].
%   'condition'  the epochs of one condition (event type at time 0), or for
%                CCEP data one stimulation site (required there: different
%                sites evoke different responses). Default: every epoch.
%   'artifact_window'  CCEP: [start end] ms around the pulse; times whose window
%                overlaps it are left out. Default [-5 15]; [] keeps them.
%   'n_perm'     swap permutations. Default 10000 (all 2^n swaps of n trials when
%                there are no more than that). The smallest p is 1/(n_perm+1):
%                with 1000 and 200 contacts, a rise at 3 contacts could not pass
%                the false discovery rate.
%   'alpha'      false discovery rate over contacts. Default 0.05.
%   'seed'       random seed of the permutations. Default 2026.
%   'max_mb'     memory per block of epochs, MB. Default 512.
%   'verbose'    default true.
%
% Phase is that of the data convolved with Hann-tapered complex sinusoids, as
% ieeglab_spectral's time-frequency power. Two measures of how well the phases
% of the trials agree, at every contact, frequency and time:
%   itpc   inter-trial phase coherence, |mean of the unit phase vectors|. It is
%          biased upward with few trials (chance about sqrt(pi)/2/sqrt(n)).
%   ppc    pairwise phase consistency (Vinck et al., 2010): the mean cosine of
%          the phase difference over all pairs of trials, unbiased by the
%          number of trials (0 for random phases).
% itpc_induced is the coherence after the average of the trials (the evoked
% response) is subtracted from each one. It is given for inspection only: a
% perfect phase reset is itself an average response, so subtracting it
% removes the reset too.
%
% The test. Each time of the window (in the band) is paired with the baseline
% time that comes a fixed lag before it. The lag is the same for every pair and
% frequency, the one that keeps the most pairs: window times whose partner falls
% outside the baseline are left out (n_pairs: kept and possible; a short
% baseline keeps fewer). With one lag, the paired times of the window and of the
% baseline are the same pattern moved in time, so that without an effect, and
% with activity whose statistics do not change over the epoch, a trial's window
% and baseline values are exchangeable. A permutation swaps them, trial by
% trial, with probability 1/2, and recomputes the PPC of the window minus that
% of the baseline, averaged over the pairs (one-sided: a rise). With unit phase
% vectors a (window) and b (baseline), PPC(a) - PPC(b) = 4 Re(conj(E) H) /
% (n(n-1)), where E = sum((a + b)/2) does not change under swaps and
% H = sum(+-(a - b)/2): the statistic is linear in the swap signs, so every
% permutation is one matrix product. The false discovery rate is controlled over
% contacts (Benjamini & Hochberg, 1995). The same swap test on each trial's
% power (10 log10, window minus baseline time, mean over the same pairs,
% two-sided) tells whether power changed too.
%
% The swap test assumes that the ongoing activity has the same spectrum in the
% window and in the baseline. When a rhythm stops at the event (desynchronisation),
% the baseline's PPC varies more than the window's and the test gives more false
% positives: in simulations with a strong 8 Hz rhythm that stops at 0 and no phase
% locking, 14 to 17% of contacts had p < 0.05. Read a rise of phase consistency
% together with power_change_db: a contact whose power changed significantly, in
% either direction, is never marked phase_only.
%
% Phase reset or added response? A reset of the ongoing activity aligns the
% phases without raising power (Sauseng et al., 2007); a response added to it
% raises both. phase_only marks the contacts whose phase consistency rises
% significantly while power does not change significantly. It is compatible with a phase reset but
% does not show one: a response too weak, or trials too few, for the rise of
% power to be detected gives the same result. Read it with power_change_db. In
% simulations with an added response and no reset, most contacts were marked at
% intermediate amplitudes, and fewer as the response grew.
%
% Output S: freqs, times, labels, condition, n_trials, chance (expected itpc
% for random phases), itpc, itpc_induced, ppc (contacts x freqs x times), power
% (10 log10 power relative to baseline, contacts x freqs x times), band, window,
% baseline, pairs (frequency index, window time index, baseline time index of
% each pair tested), n_pairs, lag_ms, band_freqs (frequencies of the band that
% have pairs), and per contact: ppc_change (window minus baseline, band), ppc_p,
% ppc_p_fdr, ppc_significant, power_change_db, power_p, phase_only, testable
% (false: too few trials for the correction, see ieeglab_testable). These are
% NaN (false) for the contacts stimulated at the chosen site, marked bad
% (chanlocs.status), without signal, or with fewer than 3 trials.
%
% References:
%   Benjamini, Y., & Hochberg, Y. (1995). Controlling the false discovery
%   rate. J. R. Stat. Soc. B, 57(1), 289-300.
%   Sauseng, P., Klimesch, W., Gruber, W. R., Hanslmayr, S., Freunberger, R., &
%   Doppelmayr, M. (2007). Are event-related potential components generated
%   by phase resetting of brain oscillations? A critical discussion.
%   Neuroscience, 146(4), 1435-1444. https://doi.org/10.1016/j.neuroscience.2007.03.014
%   Vinck, M., van Wingerden, M., Womelsdorf, T., Fries, P., & Pennartz, C. M. A.
%   (2010). The pairwise phase consistency: A bias-free measure of rhythmic
%   neuronal synchronization. NeuroImage, 51(1), 112-122.
%   https://doi.org/10.1016/j.neuroimage.2010.01.073
%
% Cedric Cannard, iEEGLAB, 2026

pos = @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0;
pair = @(x) isnumeric(x) && numel(x) == 2 && all(isfinite(x)) && x(2) > x(1);
p = inputParser;
p.FunctionName = 'ieeglab_phase';
p.addParameter('freqs', 4:2:30, @(x) isnumeric(x) && ~isempty(x) && all(isfinite(x(:))));
p.addParameter('cycles', 3, pos);
p.addParameter('timestep', 10, pos);
p.addParameter('baseline', [], @(x) isempty(x) || pair(x));
p.addParameter('window', [0 500], pair);
p.addParameter('band', [4 12], @(x) isnumeric(x) && numel(x) == 2 && x(2) >= x(1));
p.addParameter('condition', '', @(x) (ischar(x) && (isrow(x) || isempty(x))) || (isstring(x) && isscalar(x)));
p.addParameter('artifact_window', [-5 15], @(x) isempty(x) || pair(x));
p.addParameter('n_perm', 10000, @(x) pos(x) && x == round(x));
p.addParameter('alpha', 0.05, @(x) pos(x) && x < 1);
p.addParameter('seed', 2026);
p.addParameter('max_mb', 512, pos);
p.addParameter('verbose', true);
p.parse(varargin{:});
o = p.Results;

epoched = EEG.trials > 1 || (isfield(EEG, 'epoch') && ~isempty(EEG.epoch));
if ~epoched
    error('ieeglab_phase:needsEpochs', 'Phase consistency across trials needs epoched data.');
end
fs = double(EEG.srate);
[C, T, N] = size(EEG.data);
labels = {EEG.chanlocs.labels};
times = double(EEG.times(:))';

% ---------------- epochs and contacts ----------------
[mode, ~] = ieeglab_detect_mode(EEG);
isCCEP = strcmp(mode, 'ccep');
[sites, stimIdx] = ieeglab_epoch_sites(EEG);
condition = string(o.condition);
if isCCEP && condition == ""
    u = unique(sites);
    if isscalar(u), condition = u;
    else
        error('ieeglab_phase:site', ['Stimulation data: give ''condition'', one stimulation site (each site ' ...
            'evokes its own response). Sites: %s'], strjoin(u(1:min(end, 12)), ', '));
    end
end
keep = true(1, N);
if condition ~= ""
    want = condition;
    if isCCEP, want = ieeglab_canonical_site({char(condition)}, EEG.chanlocs); end
    keep = sites == want;
    if ~any(keep), error('ieeglab_phase:noCondition', 'No epoch of condition "%s".', condition); end
end
ep = find(keep);
n = numel(ep);
stimC = false(C, 1);
if isCCEP, stimC(unique(vertcat(stimIdx{ep}))) = true; end
if n < 3, error('ieeglab_phase:fewTrials', 'Only %d epochs: phase consistency needs at least 3.', n); end

% ---------------- frequencies, windows, times ----------------
freqs = double(o.freqs(:))';
out = ~(freqs > 0 & freqs < fs / 2);
if any(out) && ~all(out)
    warning('ieeglab_phase:freqs', 'Frequencies left out (not between 0 and the Nyquist frequency, %g Hz): %s Hz.', fs / 2, num2str(freqs(out)));
end
freqs = freqs(~out);
if isempty(freqs), error('ieeglab_phase:noFreqs', 'No frequency between 0 and %g Hz.', fs / 2); end
F = numel(freqs);
hL = round(o.cycles ./ freqs * fs / 2);
Lw = 2 * hL + 1;
toi = times(1):o.timestep:times(end);
sIdx = unique(min(T, max(1, round((toi - times(1)) / 1000 * fs) + 1)));
toi = times(sIdx);
Nt = numel(sIdx);
valid = (sIdx - hL(:) >= 1) & (sIdx + hL(:) <= T);           % (n_freq x n_times)
halfMs = hL / fs * 1000;
if isCCEP && ~isempty(o.artifact_window)
    valid = valid & ~(toi - halfMs(:) <= o.artifact_window(2) & toi + halfMs(:) >= o.artifact_window(1));
end
if isempty(o.baseline), o.baseline = [times(1) min(0, o.window(1))]; end
if o.baseline(2) > o.window(1)
    error('ieeglab_phase:overlap', 'The baseline %s ms must end before the window %s ms starts.', mat2str(o.baseline), mat2str(o.window));
end
if o.window(1) < times(1) || o.window(2) > times(end) + 1000 / fs
    warning('ieeglab_phase:window', 'The window %s ms goes beyond the epoch (%g to %g ms): only the part inside is tested.', ...
        mat2str(o.window), times(1), times(end));
end
inBase = valid & toi >= o.baseline(1) + halfMs(:) & toi <= o.baseline(2) - halfMs(:);
inWin = valid & toi >= o.window(1) & toi <= o.window(2);
inBand = freqs >= o.band(1) & freqs <= o.band(2);
if ~any(inBand), error('ieeglab_phase:band', 'No analysed frequency in the band %s Hz.', mat2str(o.band)); end
if ~any(any(inBase(inBand, :))) || ~any(any(inWin(inBand, :)))
    error('ieeglab_phase:noWindow', ['No time of the band %s Hz has its whole window inside the baseline %s ms, ' ...
        'or none lies in the window %s ms: lengthen the epochs or use fewer cycles.'], ...
        mat2str(o.band), mat2str(o.baseline), mat2str(o.window));
end

% kernels: Hann-tapered complex sinusoids, FFT once (as ieeglab_spectral)
nfft = local_fastlen(T + max(Lw) - 1);
Hf = zeros(nfft, F);
for k = 1:F
    w = 0.5 - 0.5 * cos(2 * pi * (1:Lw(k))' / (Lw(k) + 1));
    tk = (-hL(k):hL(k))' / fs;
    Hf(:, k) = fft(w .* exp(1i * 2 * pi * freqs(k) * tk), nfft);
end

% ---------------- pass 1: sums over trials ----------------
% X: (T x C*n) per block; coefficients (n_valid x C*n) per frequency
X = double(EEG.data(:, :, ep));
amp = max(abs(X), [], [2 3]);                                % (C x 1): a coefficient below 1e-10 of it is rounding noise
X = X - mean(X, 2, 'omitnan');                              % each trial demeaned
erp = mean(X, 3, 'omitnan');                                % (C x T), the evoked response
erp(isnan(erp)) = 0;                                        % samples blanked in every trial: their windows are left out below
nanAny = any(isnan(X(:)));
coefErp = local_coef(reshape(erp', T, C), Hf, hL, sIdx, valid, nfft, false, amp');   % {F}: (n_valid x C)
perEpoch = 4 * 16 * nfft * C;
nB = max(1, floor(o.max_mb * 2^20 / perEpoch));
Su = zeros(C, F, Nt); Si = zeros(C, F, Nt); Pw = zeros(C, F, Nt); K = zeros(C, F, Nt);
for b0 = 1:nB:n
    tr = b0:min(n, b0 + nB - 1); m = numel(tr);
    Z = reshape(permute(X(:, :, tr), [2 1 3]), T, C * m);
    [cf, clean] = local_coef(Z, Hf, hL, sIdx, valid, nfft, nanAny, repmat(amp', 1, m));
    for k = 1:F
        v = find(valid(k, :));
        if isempty(v), continue; end
        c3 = reshape(cf{k}, numel(v), C, m);
        ok3 = reshape(clean{k}, numel(v), C, m);
        mag = abs(c3);
        u = c3 ./ max(mag, realmin); u(~ok3) = 0;
        ci = c3 - reshape(coefErp{k}, numel(v), C, 1);        % induced: the evoked response removed
        ui = ci ./ max(abs(ci), realmin); ui(~ok3) = 0;
        pw = mag.^2; pw(~ok3) = 0;
        Su(:, k, v) = Su(:, k, v) + reshape(sum(u, 3)', C, 1, numel(v));
        Si(:, k, v) = Si(:, k, v) + reshape(sum(ui, 3)', C, 1, numel(v));
        Pw(:, k, v) = Pw(:, k, v) + reshape(sum(pw, 3)', C, 1, numel(v));
        K(:, k, v)  = K(:, k, v)  + reshape(sum(ok3, 3)', C, 1, numel(v));
    end
end
Kc = max(K, 1);
itpc = abs(Su) ./ Kc; itpcI = abs(Si) ./ Kc;
ppc = (abs(Su).^2 - K) ./ max(K .* (K - 1), 1);              % mean cos over pairs = (|sum|^2 - n) / (n(n-1))
P = Pw ./ Kc;
bad = K < 3 | repmat(reshape(~valid, 1, F, Nt), C, 1, 1);
itpc(bad) = NaN; itpcI(bad) = NaN; ppc(bad) = NaN; P(bad) = NaN;
Bp = nan(C, F);
for k = 1:F
    if any(inBase(k, :)), Bp(:, k) = mean(P(:, k, inBase(k, :)), 3, 'omitnan'); end
end
powRel = 10 * log10(P ./ Bp);

% ---------------- pass 2: paired window and baseline times, band only ----------------
% one lag (output steps) for every pair and frequency: the one that keeps the most pairs
kb = find(inBand);
cnt = arrayfun(@(L) nnz(inWin(kb, 1 + L:Nt) & inBase(kb, 1:Nt - L)), 1:Nt - 1);
[nPair, lag] = max(cnt);
if isempty(nPair) || nPair == 0
    error('ieeglab_phase:noPairs', ['No time of the window %s ms can be paired with a baseline time (%s ms) at any frequency of ' ...
        'the band: lengthen the epochs or use fewer cycles.'], mat2str(o.window), mat2str(o.baseline));
end
[q1, t1] = find(inWin(kb, 1 + lag:Nt) & inBase(kb, 1:Nt - lag));
pk = reshape(kb(q1), [], 1); pb_ = t1(:); pw_ = pb_ + lag;       % frequency, baseline time, window time
[pk, oo] = sort(pk); pb_ = pb_(oo); pw_ = pw_(oo);
nPoss = nnz(inWin(kb, :));
bandF = freqs(unique(pk));
if numel(bandF) < numel(kb)
    warning('ieeglab_phase:bandFreqs', ['No pair of window and baseline times at %s Hz (the analysis window, cycles / frequency, is ' ...
        'too long for this baseline or window): the test uses %s Hz.'], num2str(setdiff(freqs(kb), bandF)), num2str(bandF));
end
dPhase = nan(C, n); dPow = nan(C, n);
nC = max(1, floor(o.max_mb * 2^20 / (n * (4 * 16 * nfft + 4 * 16 * nPair))));   % contacts per block
for c0 = 1:nC:C
    cc = c0:min(C, c0 + nC - 1); m = numel(cc);
    Z = reshape(permute(X(cc, :, :), [2 1 3]), T, m * n);
    [cf, clean] = local_coef(Z, Hf(:, kb), hL(kb), sIdx, valid(kb, :), nfft, nanAny, repmat(amp(cc)', 1, n));
    A = zeros(m, n, nPair); B = zeros(m, n, nPair);          % unit phase vectors, 0 where not clean
    dL = nan(m, n, nPair);                                   % power change of the pair, dB
    for j = 1:numel(kb)
        k = kb(j); v = find(valid(k, :)); q = find(pk == k);
        if isempty(q), continue; end
        [~, rw] = ismember(pw_(q), v); [~, rb] = ismember(pb_(q), v);
        c3 = reshape(cf{j}, numel(v), m, n); ok3 = reshape(clean{j}, numel(v), m, n);
        both = ok3(rw, :, :) & ok3(rb, :, :);                % trial clean at both times of the pair
        mag = max(abs(c3), realmin); u = c3 ./ mag;
        a3 = u(rw, :, :); a3(~both) = 0; A(:, :, q) = permute(a3, [2 3 1]);
        a3 = u(rb, :, :); a3(~both) = 0; B(:, :, q) = permute(a3, [2 3 1]);
        l3 = 20 * log10(mag(rw, :, :) ./ mag(rb, :, :)); l3(~both) = NaN; dL(:, :, q) = permute(l3, [2 3 1]);
    end
    Kp = sum(A ~= 0, 2);                                     % (m x 1 x nPair) trials of each pair
    E = sum(A + B, 2) / 2;
    wq = 4 ./ (Kp .* (Kp - 1)); wq(Kp < 3) = 0;
    nq = sum(Kp >= 3, 3);                                    % pairs counted, per contact
    d = sum(real(conj(E) .* (A - B) / 2) .* wq, 3) ./ max(nq, 1);   % (m x n): sum over trials = PPC change
    d(nq == 0, :) = NaN;
    dPhase(cc, :) = d;
    dPow(cc, :) = mean(dL, 3, 'omitnan');                    % per trial change of power over the pairs, dB
end
clear A B dL
nTr = sum(isfinite(dPow), 2);

% ---------------- swap permutations: a sign per trial ----------------
exact = 2^n <= o.n_perm + 1;
if exact
    Sg = 1 - 2 * (dec2bin(0:2^n - 1, n) == '1');             % every swap; the first row is the data
else
    rs = RandStream('mt19937ar', 'Seed', o.seed);            % local: the global random stream is left alone
    Sg = [ones(1, n); 1 - 2 * (rand(rs, o.n_perm, n) > 0.5)];
end
pPhase = local_signflip(dPhase, Sg, 'right');
pPow = local_signflip(dPow, Sg, 'both');
bad = false(C, 1);
if isfield(EEG.chanlocs, 'status')
    bad = cellfun(@(x) ~isempty(x) && strcmpi(char(string(x)), 'bad'), {EEG.chanlocs.status})';
end
skip = stimC | bad | nTr < 3 | all(isnan(dPhase), 2);
pPhase(skip) = NaN; pPow(skip) = NaN;
pFdr = nan(C, 1); testable = false(C, 1);
ok = ~isnan(pPhase);
pFdr(ok) = local_bh(pPhase(ok));
pMin = 2 .^ -nTr;                                            % smallest p with these trials, one-sided
if ~exact, pMin = max(pMin, 1 / (o.n_perm + 1)); end
if any(ok)
    [testable(ok), msg] = ieeglab_testable(pPhase(ok), pMin(ok), ones(nnz(ok), 1), @local_bh, o.alpha, 'contacts');
    if ~isempty(msg), warning('ieeglab_phase:untestable', '%s', msg); end
end
chg = sum(dPhase, 2, 'omitnan'); chg(skip) = NaN;
pchg = mean(dPow, 2, 'omitnan'); pchg(skip) = NaN;
sig = pFdr <= o.alpha;
powTestable = 2 * pMin <= o.alpha;                           % two-sided: with 5 trials power can never be significant
if any(sig & ~powTestable)
    warning('ieeglab_phase:powerUntestable', 'Too few trials for the test of power to reach %g: no contact is marked phase_only.', o.alpha);
end
phaseOnly = sig & powTestable & ~(pPow <= o.alpha);      % power neither rose nor fell

S = struct('freqs', freqs, 'times', toi, 'labels', {labels}, 'condition', char(condition), ...
    'n_trials', nTr, 'chance', sqrt(pi) / 2 ./ sqrt(max(nTr, 1)), ...
    'itpc', itpc, 'itpc_induced', itpcI, 'ppc', ppc, 'power', powRel, ...
    'band', o.band, 'window', o.window, 'baseline', o.baseline, 'cycles', o.cycles, ...
    'band_freqs', bandF, 'lag_ms', (toi(1 + lag) - toi(1)), 'n_pairs', [nPair nPoss], ...
    'ppc_change', chg, 'ppc_p', pPhase, 'ppc_p_fdr', pFdr, 'ppc_significant', sig, ...
    'power_change_db', pchg, 'power_p', pPow, 'phase_only', phaseOnly, 'n_perm', size(Sg, 1) - 1, 'testable', testable, ...
    'pairs', [pk pw_ pb_], ...
    'stimulated', stimC, 'bad', bad, 'ccep', isCCEP);
if o.verbose
    fprintf('[phase] %s: %d epochs, band %s Hz, window %s ms against baseline %s ms.\n', ...
        iff_str(condition == "", 'every epoch', char(condition)), n, mat2str(o.band), mat2str(o.window), mat2str(o.baseline));
    fprintf('[phase] Tested at %s Hz: %d of %d window times (over frequencies) have a baseline time %g ms before.\n', ...
        num2str(bandF), nPair, nPoss, S.lag_ms);
    fprintf('[phase] Phase consistency rose at %d of %d contacts (FDR %g); without a significant change of power at %d.\n', ...
        nnz(sig), nnz(ok), o.alpha, nnz(phaseOnly));
    fprintf(['[phase] Please cite: Vinck, M., et al. (2010). The pairwise phase consistency. NeuroImage, 51(1), 112-122;\n' ...
             '        Sauseng, P., et al. (2007). Are event-related potential components generated by phase resetting\n' ...
             '        of brain oscillations? Neuroscience, 146(4), 1435-1444.\n']);
end
end

% =============================== helpers ===============================

function [cf, clean] = local_coef(Z, Hf, hL, sIdx, valid, nfft, nanAny, amp)
% Coefficients at the valid output times of each frequency: cf{k} (n_valid x
% columns of Z); clean{k} false where the window touches a NaN sample, or where
% the coefficient is rounding noise against the column's amplitude amp (flat contact)
F = size(Hf, 2);
cf = cell(1, F); clean = cell(1, F);
if nanAny
    isN = isnan(Z); Z(isN) = 0;
    Mf = fft(double(isN), nfft);
end
Zf = fft(Z, nfft);
for k = 1:F
    v = find(valid(k, :));
    if isempty(v), continue; end
    Y = ifft(Zf .* Hf(:, k));
    cf{k} = Y(sIdx(v) + hL(k), :);
    if nanAny
        Lk = 2 * hL(k) + 1;
        nN = real(ifft(Mf .* fft(ones(Lk, 1), nfft)));
        clean{k} = nN(sIdx(v) + hL(k), :) < 0.5;          % as ieeglab_spectral
    else
        clean{k} = true(size(cf{k}));
    end
    clean{k} = clean{k} & abs(cf{k}) > 1e-10 * hL(k) * amp;
end
end

function p = local_signflip(D, Sg, tail)
% Permutation p per row of D (contacts x trials), a sum over trials of terms
% whose sign a swap flips; the first pattern is the data. NaN counts as 0.
D(isnan(D)) = 0;
null = Sg * D.';                                             % (patterns x contacts): one product for all
obs = null(1, :);
switch tail
    case 'right', p = mean(null >= obs - 1e-12 * abs(obs), 1)';
    case 'both',  p = mean(abs(null) >= abs(obs) - 1e-12 * abs(obs), 1)';
end
end

function q = local_bh(p)
% Benjamini-Hochberg adjusted p
[ps, o] = sort(p(:));
m = numel(ps);
qs = min(1, flipud(cummin(flipud(ps .* m ./ (1:m)'))));
q = zeros(size(p)); q(o) = qs;
end

function s = iff_str(c, a, b)
if c, s = a; else, s = b; end
end

function n = local_fastlen(n)
while any(factor(n) > 7), n = n + 1; end
end
