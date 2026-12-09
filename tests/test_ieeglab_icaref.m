function tests = test_ieeglab_icaref
% ICA re-referencing (ieeglab_icaref, Michelmann et al., 2018) on simulated
% contacts: local sources that spread to their neighbours, plus a reference
% signal added equally to every contact. Headless.
tests = functiontests(localfunctions);
end

function setupOnce(tc)
root = fileparts(fileparts(mfilename('fullpath')));
tc.assumeNotEmpty(which('eeglab'), 'EEGLAB is not on the MATLAB path.');
if isempty(which('runica')), evalc('eeglab nogui'); end
addpath(root); addpath(fullfile(root, 'functions'));
end

function test_removes_the_shared_reference(tc)
[E, S, r] = local_sim(8, 0);
X0 = reshape(double(E.data), E.nbchan, []);
[~, E2, info] = evalc('ieeglab_icaref(E, struct(''verbose'', false))');
X1 = reshape(double(E2.data), E2.nbchan, []);
before = arrayfun(@(k) abs(corr(X0(k,:)', r)), 1:E.nbchan);
after  = arrayfun(@(k) abs(corr(X1(k,:)', r)), 1:E.nbchan);
own    = arrayfun(@(k) corr(X1(k,:)', S(k,:)'), 1:size(S, 1));   % contacts with a source
tc.verifyGreaterThanOrEqual(nnz(info.broad), 1, 'The reference must be found as a broad component.');
tc.verifyGreaterThan(min(before), 0.4, 'Simulation check: every contact carries the reference.');
tc.verifyLessThan(max(after), 0.1, 'The reference must be gone from every contact.');
tc.verifyGreaterThan(min(own), 0.9, 'Each contact must still carry its own local source.');
tc.verifyEqual(E2.ref, 'ICA re-referencing (Michelmann et al., 2018)');
end

function test_rank_is_estimated(tc)
% An average-referenced input has one dimension fewer than it has contacts
[E, ~, ~] = local_sim(8, 0);
X = double(E.data); X = X - mean(X, 1); E.data = single(X);
[~, ~, info] = evalc('ieeglab_icaref(E, struct(''verbose'', false))');
tc.verifyEqual(info.estimated_rank, 7);
tc.verifyEqual(info.rank, 7);
[~, ~, info] = evalc('ieeglab_icaref(E, struct(''rank'', 6, ''verbose'', false))');
tc.verifyEqual(info.rank, 6, 'An explicit rank must be used as given.');
end

function test_broadness_does_not_depend_on_units(tc)
% The same data in volts instead of microvolts must give the same statistic,
% with FieldTrip's scaling (the default) and normalized weights, at full rank
% and after a common average (one component fewer than contacts: runica's PCA).
[E, ~, ~] = local_sim(8, 0);
C = E; X = double(E.data); C.data = single(X - mean(X, 1));
for d = {E, C}
    D = d{1}; V = D; V.data = D.data * 1e-6;
    for w = {'fieldtrip', 'normalized'}
        o = struct('weights', w{1}, 'verbose', false);
        [~, ~, a] = evalc('ieeglab_icaref(D, o)');
        [~, ~, b] = evalc('ieeglab_icaref(V, o)');
        msg = sprintf('%s, rank %d', w{1}, a.rank);
        tc.verifyEqual(b.chi2, a.chi2, 'RelTol', 1e-3, msg);
        tc.verifyEqual(b.broad, a.broad, msg);
    end
end
end

function test_fieldtrip_scaling_is_the_default(tc)
[E, ~, ~] = local_sim(8, 0);
[~, ~, info] = evalc('ieeglab_icaref(E, struct(''verbose'', false))');
tc.verifyEqual(info.weights, 'fieldtrip');
[~, ~, f] = evalc('ieeglab_icaref(E, struct(''weights'', ''fieldtrip'', ''decomposition'', info, ''verbose'', false))');
tc.verifyEqual(f.chi2, info.chi2, 'RelTol', 1e-12);
tc.verifyError(@() ieeglab_icaref(E, struct('weights', 'other', 'verbose', false)), 'ieeglab_icaref:weights');
end

function test_sphere_norm_after_pca(tc)
% With one component fewer than contacts, the scaling is the norm of the sphering
% matrix of the reduced data: what runica returns when given only those r dimensions.
[E, ~, ~] = local_sim(8, 0);
X = double(E.data); E.data = single(X - mean(X, 1));
[~, ~, info] = evalc('ieeglab_icaref(E, struct(''verbose'', false))');
tc.verifyEqual(info.rank, 7);
fit = E.times >= info.fit_window_ms(1) & E.times <= info.fit_window_ms(2);
Xf = reshape(ieeglab_highpass(E.data(:, fit, :), E.srate, info.fit_highpass), E.nbchan, []);
[V, ev] = eig(cov(Xf')); [~, k] = sort(diag(ev), 'descend'); V = V(:, k(1:7));
prev = rng;                                    % runica leaves the legacy generator on
[~, ~, s] = evalc('runica(V'' * Xf, ''extended'', 1, ''verbose'', ''off'', ''maxsteps'', 2)');
rng(prev);
tc.verifyEqual(info.sphere_norm, norm(s), 'RelTol', 1e-6);
end

function test_an_earlier_decomposition_is_reused(tc)
% Another scaling on an earlier decomposition gives what a new fit with that
% scaling gives (the fit is reproducible), and contacts that differ are refused.
[E, ~, ~] = local_sim(8, 0);
[~, ~, a] = evalc('ieeglab_icaref(E, struct(''verbose'', false))');
[~, B, b] = evalc('ieeglab_icaref(E, struct(''weights'', ''normalized'', ''verbose'', false))');
[~, C, c] = evalc('ieeglab_icaref(E, struct(''weights'', ''normalized'', ''decomposition'', a, ''verbose'', false))');
tc.verifyEqual(c.broad, b.broad);
tc.verifyEqual(c.unmixing, a.unmixing);
tc.verifyEqual(double(C.data), double(B.data), 'AbsTol', 1e-4);
E.chanlocs(2).status = 'bad';
tc.verifyError(@() ieeglab_icaref(E, struct('decomposition', a, 'verbose', false)), 'ieeglab_icaref:decomposition');
end

function test_bad_channels_are_left_out(tc)
[E, ~, ~] = local_sim(8, 0);
E.chanlocs(3).status = 'bad';
X0 = double(E.data(3, :, :));
[~, E2, info] = evalc('ieeglab_icaref(E, struct(''verbose'', false))');
tc.verifyEqual(double(E2.data(3, :, :)), X0, 'A bad contact must be left untouched.');
tc.verifyFalse(ismember('C3', info.channels));
end

function test_same_through_the_dialog_function(tc)
[E, ~, ~] = local_sim(8, 0);
[~, A] = evalc('ieeglab_icaref(E, struct(''verbose'', false))');
[~, B, com] = evalc('pop_ieeglab_reref(E, ''method'', ''ica'')');
tc.verifyEqual(double(B.data), double(A.data), 'AbsTol', 1e-4);
tc.verifyTrue(contains(com, '''method'', ''ica'''));
tc.verifyTrue(contains(com, '''weights'', ''fieldtrip'''), 'FieldTrip''s scaling is the default.');
[~, An] = evalc('ieeglab_icaref(E, struct(''weights'', ''normalized'', ''verbose'', false))');
[~, Bn] = evalc('pop_ieeglab_reref(E, ''method'', ''ica'', ''weights'', ''normalized'')');
tc.verifyEqual(double(Bn.data), double(An.data), 'AbsTol', 1e-4);
tc.verifyError(@() pop_ieeglab_reref(E, 'method', 'ica', 'weights', 'other'), 'pop_ieeglab_reref:weights');
end

function test_stimulated_contacts_stay_out_of_the_others(tc)
% An artifact on the stimulated contacts, in the epochs of their site, must
% reach no other contact.
[E, ~, r] = local_sim(8, 0);
E = local_ccep(E);
tc.assumeEqual(ieeglab_detect_mode(E), 'ccep');
[~, A] = evalc('ieeglab_icaref(E, struct(''verbose'', false))');
post = E.times > 0;
tr = 1:2:E.trials;                                   % the epochs of site C2-C3
Bad = E;
Bad.data([2 3], post, tr) = Bad.data([2 3], post, tr) + 5000;
[~, B] = evalc('ieeglab_icaref(Bad, struct(''verbose'', false))');
others = [1 4:8];
tc.verifyEqual(double(B.data(others, :, :)), double(A.data(others, :, :)), 'AbsTol', 1e-2);
gap = double(B.data([2 3], post, tr)) - double(A.data([2 3], post, tr));
tc.verifyEqual(gap, 5000 * ones(size(gap)), 'AbsTol', 1e-2, 'They keep their own artifact.');
% The reference still leaves the epochs in which contacts were left out
Y = reshape(double(A.data(others, :, tr)), numel(others), []);
R = reshape(r, E.pnts, E.trials);
R = reshape(R(:, tr), [], 1);
tc.verifyLessThan(max(abs(corr(Y', R))), 0.25);
end

function test_blanked_samples_cost_no_contact(tc)
% Blanking by NaN writes NaN into every contact: not a reason to leave them out
[E, ~, ~] = local_sim(8, 0);
E = local_ccep(E);
gap = E.times >= 0 & E.times < 10;
E.data(:, gap, :) = NaN;
[~, A, info] = evalc('ieeglab_icaref(E, struct(''verbose'', false))');
tc.verifyNumElements(info.channels, 8);
tc.verifyTrue(all(isnan(A.data(:, gap, :)), 'all'));
tc.verifyTrue(all(isfinite(A.data(:, ~gap, :)), 'all'));
end

function test_highpass_response(tc)
% ieeglab_highpass: FieldTrip's default Butterworth (order 6, two passes):
% -6 dB at the cutoff, drifts removed, the band above kept; same as butter +
% filtfilt away from the edges when the Signal Processing Toolbox is there.
fs = 500; t = (0:60 * fs - 1) / fs; mid = 10 * fs:50 * fs;
gain = @(f) local_amp(ieeglab_highpass(sin(2 * pi * f * t), fs, 1), f, t, mid);
tc.verifyEqual(gain(1), 0.5, 'AbsTol', 0.02, '-6 dB at the cutoff after two passes');
tc.verifyLessThan(gain(0.2), 1e-3, 'Drifts are removed');
tc.verifyEqual(gain(10), 1, 'AbsTol', 1e-3, 'The band above is kept');
X = randn(3, numel(t)); X(2, 100) = NaN;
Y = ieeglab_highpass(X, fs, 1);
tc.verifyTrue(isnan(Y(2, 100)) && nnz(isnan(Y)) == 1, 'Only the non-finite sample stays NaN');
tc.verifyEqual(size(ieeglab_highpass(randn(2, 300, 4), fs, 1)), [2 300 4], 'Epochs filtered along time');
E = randn(2, 300, 4); Y3 = ieeglab_highpass(E, fs, 1);
tc.verifyEqual(Y3(:, :, 3), ieeglab_highpass(E(:, :, 3), fs, 1), 'AbsTol', 1e-12, 'Each epoch on its own');
% the edges of a short epoch (a CCEP fit window: 0.95 s at 2048 Hz, shorter than
% the cutoff's period): an offset and a slow drift are removed up to the ends,
% and a 30 Hz signal is kept there (without the padding, errors of 0.6)
fe = 2048; te = (0:1945) / fe; s30 = sin(2 * pi * 30 * te + 0.7);
tc.verifyLessThan(max(abs(ieeglab_highpass(50 + s30, fe, 1) - s30)), 0.15, 'Offset removed up to the edges');
tc.verifyLessThan(max(abs(ieeglab_highpass(s30 + 5 * sin(2 * pi * 0.2 * te + 1), fe, 1) - s30)), 0.5, ...
    'A 0.2 Hz drift reduced at least tenfold up to the edges');
if exist('butter', 'file') == 2 && license('test', 'Signal_Toolbox')
    [z, p, k] = butter(6, 1 / (fs / 2), 'high');    % sections: the (b, a) form loses digits here
    [sos, g] = zp2sos(z, p, k);
    x = randn(1, numel(t));
    ref = filtfilt(sos, g, x - mean(x));
    y = ieeglab_highpass(x, fs, 1);
    tc.verifyLessThan(max(abs(y(mid) - ref(mid))) / max(abs(ref(mid))), 1e-6);
end
end

function test_fit_on_highpassed_copy_data_unfiltered(tc)
% The unmixing is fitted on a 1 Hz high-passed copy (default): the same
% decomposition as a fit on data high-passed beforehand, applied to the
% unfiltered data (the output is the projector times the input).
[E, ~, ~] = local_sim(8, 0);
t = (0:E.pnts * E.trials - 1) / E.srate;
E.data = E.data + single(reshape((1:E.nbchan)' * 20 .* sin(2 * pi * 0.1 * t), E.nbchan, E.pnts, E.trials));
[~, A, info] = evalc('ieeglab_icaref(E, struct(''verbose'', false))');
tc.verifyEqual(info.fit_highpass, 1);
H = E; H.data = single(ieeglab_highpass(E.data, E.srate, 1));
[~, ~, h] = evalc('ieeglab_icaref(H, struct(''fit_highpass'', 0, ''verbose'', false))');
tc.verifyEqual(h.fit_highpass, 0);
tc.verifyEqual(info.unmixing, h.unmixing, 'RelTol', 1e-3, 'Fitted on the high-passed copy');
X0 = reshape(double(E.data), E.nbchan, []);
P = info.mixing(:, ~info.broad) * info.unmixing(~info.broad, :);
tc.verifyEqual(reshape(double(A.data), E.nbchan, []), P * X0, 'AbsTol', 1e-2, 'Applied to the unfiltered data');
tc.verifyError(@() ieeglab_icaref(E, struct('fit_highpass', -1)), 'ieeglab_icaref:fitHighpass');
[~, ~, com] = evalc('pop_ieeglab_reref(E, ''method'', ''ica'', ''fit_highpass'', 0)');
tc.verifyTrue(contains(com, '''fit_highpass'', 0'));
end

function test_fit_does_not_see_the_stimulation(tc)
% CCEP epochs: only the pre-stimulus window is filtered and fitted, so the
% samples after it cannot change the decomposition
[E, ~, ~] = local_sim(8, 0);
E = local_ccep(E);
[~, ~, a] = evalc('ieeglab_icaref(E, struct(''verbose'', false))');
B = E; post = B.times > -50;
B.data(:, post, :) = B.data(:, post, :) + 3000 * single(randn(size(B.data(:, post, :))));
[~, ~, b] = evalc('ieeglab_icaref(B, struct(''verbose'', false))');
tc.verifyEqual(b.unmixing, a.unmixing, 'AbsTol', 1e-9);
end

% -------------------------------------------------------------------------
function m = local_amp(y, f, t, mid)
% amplitude of the sinusoid of frequency f in y over the samples mid
c = [sin(2 * pi * f * t(mid)); cos(2 * pi * f * t(mid))]' \ y(mid)';
m = hypot(c(1), c(2));
end

function E = local_ccep(E)
% Two stimulation sites taking turns, as pop_epoch records them
sites = {'C2-C3', 'C5-C6'};
i0 = find(E.times >= 0, 1);
E.event = struct('type', {}, 'latency', {}, 'epoch', {});
for n = 1:E.trials
    s = sites{mod(n - 1, 2) + 1};
    E.event(n) = struct('type', s, 'latency', (n - 1) * E.pnts + i0, 'epoch', n);
    E.epoch(n).event = n; E.epoch(n).eventtype = {s}; E.epoch(n).eventlatency = {0};
end
end

function [E, S, r] = local_sim(nCh, seed)
% nCh-1 local sources (Laplacian, non-Gaussian) on contacts 1..nCh-1, each
% strongest on its own contact and decaying to the neighbours, plus one
% reference signal added equally to all contacts: as many sources as contacts,
% so ICA can separate them.
rng(seed);
srate = 500; nT = 500; nTr = 40; t = (0:nT-1) / srate * 1000 - 400;
n = nT * nTr; nS = nCh - 1;
S = sign(randn(nS, n)) .* -log(rand(nS, n)) * 10;             % Laplacian, 10 uV
S = filter(ones(1,3)/3, 1, S, [], 2);                          % mild smoothing
r = filter(ones(1,5)/5, 1, sign(randn(1, n)) .* rand(1, n).^3 * 30, [], 2)';
A = zeros(nCh, nS);
for k = 1:nS, A(:, k) = 0.3 .^ abs((1:nCh)' - k); end          % spread to neighbours
X = A * S + ones(nCh, 1) * r';
E = eeg_emptyset;
E.data = single(reshape(X, nCh, nT, nTr));
E.srate = srate; E.nbchan = nCh; E.pnts = nT; E.trials = nTr;
E.xmin = t(1)/1000; E.xmax = t(end)/1000; E.times = t; E.ref = 'common';
E.chanlocs = struct('labels', arrayfun(@(k) sprintf('C%d', k), 1:nCh, 'UniformOutput', false), ...
    'status', repmat({'good'}, 1, nCh));
end
