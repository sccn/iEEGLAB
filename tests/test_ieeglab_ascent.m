function tests = test_ieeglab_ascent
% Compute-only tests of the ASCENT bridge (ieeglab_ascent, pop_ieeglab_ascent).
% Skipped when the ASCENT plugin is not on the path.
tests = functiontests(localfunctions);
end

function setupOnce(tc)
tc.assumeTrue(exist('ascent_compute', 'file') == 2, 'ASCENT plugin not on the path');
end

function EEG = local_dataset(X, fs)
% minimal continuous dataset, contacts G1..Gn typed ECOG, no coordinates
[n, p] = size(X);
EEG = eeg_emptyset();
EEG.data = X; EEG.nbchan = n; EEG.pnts = p; EEG.trials = 1; EEG.srate = fs;
EEG.xmin = 0; EEG.xmax = (p - 1) / fs; EEG.times = (0:p - 1) / fs * 1000;
EEG.chanlocs = struct('labels', compose('G%d', 1:n), 'type', 'ECOG');
EEG.setname = 'test'; EEG.filename = ''; EEG.filepath = '';
end

function test_entropy_order_and_excluded_contacts(tc)
fs = 256; t = (0:30 * fs - 1) / fs;
rng(3);
X = [randn(1, numel(t)); sin(2 * pi * 10 * t) + .05 * randn(1, numel(t)); randn(1, numel(t)); zeros(1, numel(t))];
EEG = local_dataset(X, fs);
EEG.chanlocs(3).status = 'bad';
[EEG, R] = ieeglab_ascent(EEG, 'measure', 'FuzzEn', 'parallel', false);
tc.verifyEqual(R.computed', [true true false false]);      % bad and flat contacts left out
tc.verifyTrue(all(isnan(R.value(3:4))));
tc.verifyGreaterThan(R.value(1), 3 * R.value(2));          % white noise far above a noisy sine
tc.verifyEqual(EEG.ieeglab.ascent.FuzzEn.value, R.value);
tc.verifyEqual(R.srate, fs); tc.verifyEqual(R.seconds, 30);
end

function test_channels_option(tc)
fs = 256; rng(4);
EEG = local_dataset(randn(3, 20 * fs), fs);
[~, R] = ieeglab_ascent(EEG, 'measure', 'SampEn', 'channels', {'G2'}, 'parallel', false);
tc.verifyEqual(R.computed', [false true false]);
tc.verifyTrue(isfinite(R.value(2)));
tc.verifyError(@() ieeglab_ascent(EEG, 'measure', 'SampEn', 'channels', {'X9'}), 'ieeglab_ascent:channels');
tc.verifyError(@() ieeglab_ascent(EEG, 'measure', 'RCMFE'), 'ieeglab_ascent:measure');
end

function test_knee_frequency_of_ar1_noise(tc)
% AR(1) noise x(t) = a x(t-1) + e has a Lorentzian spectrum 1 / (fk^2 + f^2)
% (exponent 2) with fk = -ln(a) fs / (2 pi): its timescale is -1 / (fs ln a).
fs = 256; a = 0.8; rng(5);
fk = -log(a) * fs / (2 * pi);                                % 9.1 Hz
e = randn(4, 240 * fs);
X = filter(1, [1 -a], e, [], 2);
EEG = local_dataset(X, fs);
[~, R] = ieeglab_ascent(EEG, 'measure', 'Aperiodic', 'aperiodicmode', 'knee', 'freqrange', [1 60], ...
    'maxpeaks', 0, 'parallel', false);
tc.verifyEqual(R.exponent, 2 * ones(4, 1), 'AbsTol', 0.25);
tc.verifyEqual(R.knee_hz, fk * ones(4, 1), 'RelTol', 0.25);
tc.verifyEqual(R.timescale_ms, 1000 / (2 * pi * fk) * ones(4, 1), 'RelTol', 0.25);
tc.verifyGreaterThan(min(R.r_squared), 0.9);
% fixed mode: no knee
[~, Rf] = ieeglab_ascent(EEG, 'measure', 'Aperiodic', 'aperiodicmode', 'fixed', 'freqrange', [30 60], ...
    'maxpeaks', 0, 'parallel', false);
tc.verifyTrue(all(isnan(Rf.knee_hz)));
tc.verifyGreaterThan(min(Rf.exponent), 1.2);                % steep above the knee
end

function test_pop_history(tc)
fs = 256; rng(6);
EEG = local_dataset(randn(2, 20 * fs), fs);
[EEG2, com] = pop_ieeglab_ascent(EEG, 'measure', 'FuzzEn', 'm', 2, 'parallel', false, 'plot', false);
tc.verifyTrue(isfield(EEG2.ieeglab.ascent, 'FuzzEn'));
tc.verifySubstring(com, 'pop_ieeglab_ascent(EEG, ''measure'', ''FuzzEn''');
EEG3 = EEG;
EEG = EEG3; eval(com);                                       % the history re-runs
tc.verifyEqual(EEG.ieeglab.ascent.FuzzEn.value, EEG2.ieeglab.ascent.FuzzEn.value);
end
