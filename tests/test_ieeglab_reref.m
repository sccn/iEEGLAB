function tests = test_ieeglab_reref
% iEEG re-referencing as its own step (pop_ieeglab_reref, issue #11). Headless.
tests = functiontests(localfunctions);
end

function setupOnce(tc)
root = fileparts(fileparts(mfilename('fullpath')));
tc.assumeNotEmpty(which('eeglab'), 'EEGLAB is not on the MATLAB path.');
if isempty(which('pop_loadset')), evalc('eeglab nogui'); end
addpath(root); addpath(fullfile(root, 'functions'));
d = fullfile(root, 'tutorial', 'seeg');
EEG = pop_loadset('filename','sub-02_ses-ieeg01_task-ccep_run-01_ieeg.set','filepath',d);
[~, EEG] = evalc('ieeglab_load(EEG, struct())');
tc.TestData.EEG = EEG;
tc.TestData.pre = struct('apply_highpass',true,'highpass',0.5,'apply_notch',false,'apply_lowpass',false, ...
    'apply_ds',false,'apply_epoch',true,'epoch_window',[-500 1000],'remove_bad_channels',true, ...
    'apply_baseline',true,'baseline_period',[-500 -50],'plot',false,'verbose',false);
end

function test_same_as_inside_preprocessing(tc)
% Re-referencing after baseline correction must equal re-referencing before it
% (the order ieeglab_preprocess uses), for CARLA and for the plain average.
for m = {'carla', 'car'}
    a = tc.TestData.pre; a.apply_car = true; a.car_method = m{1};
    rng(1); [~, A] = evalc('ieeglab_preprocess(tc.TestData.EEG, a)');
    b = tc.TestData.pre; b.apply_car = false;
    [~, B] = evalc('ieeglab_preprocess(tc.TestData.EEG, b)');
    rng(1); [~, B, com] = evalc('pop_ieeglab_reref(B, ''method'', m{1})');
    % single-precision data: tolerance scaled to its rounding step (CI on Linux
    % rounds differently from Windows), near the artifact values reach 3e4 uV
    tol = 8 * double(eps(single(max(abs(A.data(:))))));
    tc.verifyEqual(double(B.data), double(A.data), 'AbsTol', tol, ...
        sprintf('%s after baseline differs from %s inside preprocessing.', m{1}, m{1}));
    tc.verifyEqual(B.ref, A.ref);
    tc.verifyTrue(contains(com, ['''method'', ''' m{1} '''']), 'The history line must replay the method.');
end
end

function test_varsubset_after_baseline_warns(tc)
% 'varsubset' ranks contacts by their variance over all trials, offsets
% included, so after a baseline it is not the same as before it: a warning
% says so. The route the warning gives (no baseline, re-reference, then the
% baseline alone) equals re-referencing inside preprocessing, without a warning.
b = tc.TestData.pre; b.apply_car = false;
[~, B] = evalc('ieeglab_preprocess(tc.TestData.EEG, b)');
tc.verifyWarning(@() pop_ieeglab_reref(B, 'method', 'varsubset'), 'pop_ieeglab_reref:varsubsetAfterBaseline');
a = tc.TestData.pre; a.apply_car = true; a.car_method = 'varsubset';
[~, A] = evalc('ieeglab_preprocess(tc.TestData.EEG, a)');
c = tc.TestData.pre; c.apply_car = false; c.apply_baseline = false;
[~, C] = evalc('ieeglab_preprocess(tc.TestData.EEG, c)');
lastwarn('');
[~, C] = evalc('pop_ieeglab_reref(C, ''method'', ''varsubset'')');
[~, id] = lastwarn;
tc.verifyNotEqual(id, 'pop_ieeglab_reref:varsubsetAfterBaseline', 'No warning before the baseline.');
[~, C] = evalc(['ieeglab_preprocess(C, struct(''apply_baseline'', true, ''baseline_period'', [-500 -50], ' ...
    '''plot'', false, ''verbose'', false))']);
tol = 8 * double(eps(single(max(abs(A.data(:))))));
tc.verifyEqual(double(C.data), double(A.data), 'AbsTol', tol, ...
    'Re-referencing before a separate baseline step differs from re-referencing inside preprocessing.');
tc.verifyEqual(C.ref, A.ref);
end

function test_needs_epochs(tc)
tc.verifyError(@() pop_ieeglab_reref(tc.TestData.EEG, 'method', 'car'), 'pop_ieeglab_reref:notEpoched');
end

function test_rejects_bad_options(tc)
b = tc.TestData.pre; b.apply_car = false;
[~, B] = evalc('ieeglab_preprocess(tc.TestData.EEG, b)');
tc.verifyError(@() pop_ieeglab_reref(B, 'method', 'surface_laplacian'), 'pop_ieeglab_reref:method');
tc.verifyError(@() pop_ieeglab_reref(B, 'method', 'montage'), 'pop_ieeglab_reref:noMontage');
tc.verifyError(@() pop_ieeglab_reref(B, 'method', 'varsubset', 'fraction', 2), 'pop_ieeglab_reref:fraction');
tc.verifyError(@() pop_ieeglab_reref(B, 'window', [10 300]), 'pop_ieeglab_reref:unknownOption');
end

function test_method_defaults_not_inherited(tc)
% Each method's published defaults: values remembered from a run with another
% method (CARLA: 10-300 ms, 2 neighbours) must not carry over to varsubset, and
% the history line replays the neighbours whatever the method.
b = tc.TestData.pre; b.apply_car = false;
[~, B] = evalc('ieeglab_preprocess(tc.TestData.EEG, b)');
[~, R1, com1] = evalc('pop_ieeglab_reref(B, ''method'', ''carla'')');
tc.verifyEqual(R1.ieeglab.car.neighbors, 2);
tc.verifyTrue(contains(com1, '''neighbors'', 2'));
[~, R2, com2] = evalc('pop_ieeglab_reref(R1, ''method'', ''varsubset'')');
tc.verifyEqual(R2.ieeglab.car.neighbors, 0);
tc.verifyEqual(R2.ieeglab.car.timewin_ms, [15 500]);
tc.verifyTrue(contains(com2, '''neighbors'', 0') && contains(com2, '[15 500]'));
end

function test_neighbors_left_out(tc)
% 'neighbors', n keeps the contacts within n of the stimulated pair (same lead)
% out of every site's reference, as the CARLA publication scripts do.
b = tc.TestData.pre; b.apply_car = false;
[~, B] = evalc('ieeglab_preprocess(tc.TestData.EEG, b)');
[~, R0] = evalc('pop_ieeglab_reref(B, ''method'', ''car'')');
[~, R2, com] = evalc('pop_ieeglab_reref(B, ''method'', ''car'', ''neighbors'', 2)');
tc.verifyTrue(contains(com, '''neighbors'', 2'), 'The history line must replay the option.');
[lead, num] = local_lead_number({B.chanlocs.labels});
for g = R2.ieeglab.car.groups
    tok = regexp(g.site, '([A-Za-z]+)(\d+)', 'tokens');
    near = false(size(lead));
    for t = 1:numel(tok)
        near = near | (lead == upper(tok{t}{1}) & abs(num - str2double(tok{t}{2})) <= 2);
    end
    tc.verifyEmpty(intersect(g.reference, {B.chanlocs(near).labels}), ...
        sprintf('Site %s: a contact within 2 of the stimulated pair is in the reference.', g.site));
    g0 = R0.ieeglab.car.groups(strcmp({R0.ieeglab.car.groups.site}, g.site));
    tc.verifyEqual(sort(g.reference(:)), sort(setdiff(g0.reference, {B.chanlocs(near).labels})'), ...
        'Only the neighbours may leave the plain common average.');
end
tc.verifyError(@() pop_ieeglab_reref(B, 'method', 'car', 'neighbors', -1), 'pop_ieeglab_reref:neighbors');
end

function test_continuous_car_and_ica(tc)
% Continuous data without stimulation: the common average and ICA are offered.
% Seven good contacts share a reference signal (equal weight on each) on top
% of their own sources; LA8 is marked bad.
fs = 500; T = 60 * fs; rng(4);
common = 3 * randn(1, T).^3;                      % super-Gaussian, as ICA needs
S = randn(6, T).^3 .* (1 + (0:5)' / 5);              % own sources, 1 to 2 x
X = [S; 0.5 * S(6, :)] + common;                   % 7 contacts, 7 sources
X(8, :) = 10 * randn(1, T);
EEG = eeg_emptyset();
EEG.srate = fs; EEG.nbchan = 8; EEG.pnts = T; EEG.trials = 1;
EEG.data = single(X); EEG.xmin = 0; EEG.xmax = (T - 1) / fs; EEG.times = (0:T-1) / fs * 1000;
for c = 8:-1:1, cl(c) = struct('labels', sprintf('LA%d', c), 'type', 'SEEG', 'status', 'good'); end
cl(8).status = 'bad';
EEG.chanlocs = cl;

[~, B, com] = evalc('pop_ieeglab_reref(EEG, ''method'', ''car'')');
ref = mean(double(EEG.data(1:7, :)), 1);
tc.verifyEqual(double(B.data), double(EEG.data) - ref, 'AbsTol', 1e-4, 'Every channel minus the mean of the 7 good ones.');
tc.verifyEqual(B.ref, 'CAR');
tc.verifyTrue(contains(com, '''car'''));

[~, I] = evalc('pop_ieeglab_reref(EEG, ''method'', ''ica'')');
r0 = abs(corr(double(EEG.data(1:7, :))', common'));
r1 = abs(corr(double(I.data(1:7, :))', common'));
tc.verifyGreaterThan(min(r0), 0.5);
tc.verifyLessThan(max(r1), 0.2, 'The shared reference signal must be removed.');
tc.verifyEqual(I.data(8, :), EEG.data(8, :), 'The bad contact must be left untouched.');
tc.verifyError(@() pop_ieeglab_reref(EEG, 'method', 'carla'), 'pop_ieeglab_reref:notEpoched');

% the ICA options are kept on the dataset for the window; a later run of another method keeps them apart
[~, I2] = evalc('pop_ieeglab_reref(EEG, ''method'', ''ica'', ''rank'', 7, ''p_broad'', 0.3, ''weights'', ''raw'')');
tc.verifyEqual(I2.ieeglab.opt.ica_rank, 7);
tc.verifyEqual(I2.ieeglab.opt.ica_p_broad, 0.3);
tc.verifyEqual(I2.ieeglab.opt.ica_weights, 'raw');
tc.verifyEqual(I2.ieeglab.opt.car_method, 'ica');
[~, C2] = evalc('pop_ieeglab_reref(I2, ''method'', ''car'')');
tc.verifyEqual(C2.ieeglab.opt.car_method, 'car');
end

function test_continuous_long_recording_blocks(tc)
% Continuous data longer than one block (2^20 samples): the common average and
% the ICA back-projection are the same on every block, across the boundary.
fs = 1000; T = 2^20 + 5000; rng(11);
common = 3 * randn(1, T).^3;
S = randn(5, T).^3 .* (1 + (0:4)' / 4);
X = [S; 0.5 * S(5, :)] + common;
EEG = eeg_emptyset();
EEG.srate = fs; EEG.nbchan = 6; EEG.pnts = T; EEG.trials = 1;
EEG.data = single(X); EEG.xmin = 0; EEG.xmax = (T - 1) / fs; EEG.times = (0:T-1) / fs * 1000;
for c = 6:-1:1, cl(c) = struct('labels', sprintf('LA%d', c), 'type', 'SEEG', 'status', 'good'); end
EEG.chanlocs = cl;
[~, B] = evalc('pop_ieeglab_reref(EEG, ''method'', ''car'')');
tc.verifyEqual(double(B.data), double(EEG.data) - mean(double(EEG.data), 1), 'AbsTol', 1e-3);
[~, I] = evalc('pop_ieeglab_reref(EEG, ''method'', ''ica'')');
info = I.ieeglab.car;
A = info.mixing; U = pinv(A);
P = A(:, ~info.broad) * U(~info.broad, :);
k = [1:10, 2^20 - 5:2^20 + 5, T - 9:T];                     % both sides of the block boundary
tc.verifyEqual(double(I.data(:, k)), P * double(EEG.data(:, k)), 'AbsTol', 1e-3);
end

function test_continuous_car_ignores_nan(tc)
% Continuous common average: a NaN sample in one contact is left out of the
% average, as on epoched data, instead of turning every contact to NaN.
fs = 500; T = 5000; rng(16);
EEG = eeg_emptyset();
EEG.srate = fs; EEG.nbchan = 4; EEG.pnts = T; EEG.trials = 1;
X = randn(4, T); X(2, 100:110) = NaN;
EEG.data = single(X); EEG.xmin = 0; EEG.xmax = (T - 1) / fs; EEG.times = (0:T-1) / fs * 1000;
for c = 4:-1:1, cl(c) = struct('labels', sprintf('LA%d', c), 'type', 'SEEG', 'status', 'good'); end
EEG.chanlocs = cl;
[~, B] = evalc('pop_ieeglab_reref(EEG, ''method'', ''car'')');
tc.verifyTrue(all(isfinite(B.data([1 3 4], :)), 'all'));
tc.verifyEqual(double(B.data(1, 105)), X(1, 105) - mean(X([1 3 4], 105)), 'AbsTol', 1e-5);
end

function test_results_of_the_old_reference_are_removed(tc)
% Every result stored on the dataset describes the data before the new
% reference, the ASCENT measures included (set by hand: ASCENT is not needed),
% whether re-referenced from the menu function or by the functions it calls.
% What was done to the data stays on record.
E = local_with_results(local_epochs(tc));
kept = setdiff(fieldnames(E.ieeglab), local_results());
for m = {'car', 'ica', 'bipolar', 'laplacian'}
    [~, R] = evalc('pop_ieeglab_reref(E, ''method'', m{1})');
    tc.verifyFalse(any(isfield(R.ieeglab, local_results())), [m{1} ': a result of the old reference stays.']);
    tc.verifyTrue(isempty(R.ascent), [m{1} ': the values in ASCENT''s own field stay.']);
    tc.verifyError(@() ieeglab_plot_ascent(R), 'ieeglab_plot_ascent:none');
    lost = setdiff(kept, [fieldnames(R.ieeglab); {'baseline_not_flat'}]);        % measured on the old data
    tc.verifyFalse(isfield(R.ieeglab, 'baseline_not_flat'));
    tc.verifyEmpty(lost, [m{1} ': records other than results must stay.']);
end
[~, R] = evalc('ieeglab_car(E, struct(''car_method'', ''car''))');
tc.verifyFalse(any(isfield(R.ieeglab, local_results())), 'ieeglab_car called directly.');
[~, R0] = evalc('ieeglab_car(E, struct(''car_method'', ''none''))');
tc.verifyTrue(all(isfield(R0.ieeglab, local_results())), 'Unchanged data keep their results.');

% stored over the old dataset, as the EEGLAB menu does: the old values do not come back
[~, ALLEEG] = evalc('eeg_store([], E, 1)');
[~, ~, S] = evalc('eeg_store(ALLEEG, R, 1)');
tc.verifyTrue(isempty(S.ascent), 'eeg_store brought the old ASCENT values back.');
end

function test_preprocessing_removes_results_of_the_old_data(tc)
% The steps of ieeglab_preprocess change the data too. Without such a step, or
% when only contacts are removed, the results still describe the data.
E = local_with_results(local_epochs(tc));
steps = struct('reference', struct('apply_car', true, 'car_method', 'car'), ...
    'lowpass', struct('apply_lowpass', true, 'lowpass', 30), ...
    'line_noise', struct('apply_notch', true, 'notch', 60), ...
    'baseline', struct('apply_baseline', true, 'baseline_period', [-400 -100]), ...
    'blanking', struct('apply_blank', true), ...
    'resampling', struct('apply_ds', true, 'downsample', 128), ...
    'epochs', struct('apply_epoch', true, 'epoch_window', [-400 800]), ...
    'trials', struct('reject_trials', true, 'reject_z', 0.5, 'reject_frac', 0.5));
for s = fieldnames(steps)'
    o = steps.(s{1}); o.plot = false; o.verbose = false;
    [~, P] = evalc('ieeglab_preprocess(E, o)');
    tc.verifyFalse(any(isfield(P.ieeglab, local_results())), [s{1} ': a result of the old data stays.']);
    tc.verifyTrue(isempty(P.ascent), s{1});
end
o = struct('bad_channels', {{'RA14'}}, 'remove_bad_channels', true, 'plot', false, 'verbose', false);
[~, P] = evalc('ieeglab_preprocess(E, o)');
tc.verifyEqual(P.nbchan, E.nbchan - 1);
tc.verifyTrue(all(isfield(P.ieeglab, local_results())), 'A contact removed: the values of the others are still right.');
end

function test_continuous_steps_remove_results_and_say_so(tc)
% One step at a time on continuous data, where the filters run. Preprocessed
% quietly before, the menu function still names what it removes
C = tc.TestData.EEG; C.event = []; C.urevent = [];
C.data = C.data(:, 1:min(end, 20 * round(C.srate))); C.pnts = size(C.data, 2); [~, C] = evalc('eeg_checkset(C)');
C.ieeglab.opt.verbose = false; C.ieeglab.spectral = struct('placeholder', true);
q = @(varargin) struct('verbose', false, varargin{:});
steps = {'high-pass', @() ieeglab_preprocess(C, q('apply_highpass', true, 'highpass', 1)); ...
    'notch', @() ieeglab_preprocess(C, q('apply_notch', true, 'notch', 60, 'line_method', 'notch')); ...
    'common average', @() ieeglab_car(C, q('car_method', 'car')); ...
    'from the menu', @() pop_ieeglab_reref(C, 'method', 'car')};
for s = 1:size(steps, 1)
    [txt, X] = evalc('steps{s, 2}()');
    tc.verifyFalse(isequal(X.data, C.data), steps{s, 1});
    tc.verifyFalse(isfield(X.ieeglab, 'spectral'), steps{s, 1});
    tc.verifyEqual(contains(txt, '[results]'), s == 4, steps{s, 1});
end
end

function test_unchanged_data_keep_their_results(tc)
% No step, or steps that are skipped (256 Hz: nothing at or above 128 Hz can be
% filtered) or that find their work done already
E = local_with_results(local_epochs(tc));
steps = struct('none', struct(), ...
    'lowpass', struct('apply_lowpass', true, 'lowpass', 200), ...
    'line_fit', struct('apply_notch', true, 'notch', 200), ...
    'notch', struct('apply_notch', true, 'notch', [128 200], 'line_method', 'notch'), ...
    'same_epochs', struct('apply_epoch', true, 'epoch_window', [-500 1000]), ...
    'same_baseline', struct('apply_baseline', true, 'baseline_period', [-500 -50]));
tol = 8 * eps(max(abs(E.data(:))));
for s = fieldnames(steps)'
    o = steps.(s{1}); o.plot = false; o.verbose = false;
    [~, P] = evalc('ieeglab_preprocess(E, o)');
    tc.verifyEqual(P.data, E.data, 'AbsTol', tol, s{1});
    tc.verifyTrue(all(isfield(P.ieeglab, local_results())), [s{1} ': unchanged data keep their results.']);
    tc.verifyEqual(P.ascent, E.ascent, s{1});
end
% as many epochs cut again, but not the same: one pulse listed twice, one missing
B = E; ep = [B.event.epoch];
B.event(end+1) = B.event(find(ep == 1, 1));
B.event(ep == 10) = [];
[~, B] = evalc('eeg_checkset(B, ''eventconsistency'')');
[~, P] = evalc('ieeglab_preprocess(B, struct(''apply_epoch'', true, ''epoch_window'', [-500 1000], ''verbose'', false))');
tc.verifyEqual(size(P.data), size(E.data));
tc.verifyFalse(isequal(P.data, E.data));
tc.verifyFalse(any(isfield(P.ieeglab, local_results())), 'Other epochs, though as many.');
% a baseline that is small beside an artifact in its window
B = E; B.data = B.data + 1; k = find(B.times >= -300, 1); B.data(:, k, :) = B.data(:, k, :) + 1e6;
[~, P] = evalc('ieeglab_rm_baseline(B)');
tc.verifyFalse(any(isfield(P.ieeglab, local_results())), 'An offset of 1 uV was removed.');
% ICA with every component broad returns the data as they were, alone and from
% the menu function, which then removes a baseline that is already zero
[~, P] = evalc('ieeglab_icaref(E, struct(''p_broad'', -1, ''verbose'', false))');
tc.verifyEqual(P.data, E.data);
tc.verifyTrue(all(isfield(P.ieeglab, local_results())), 'ICA, all components broad.');
[~, P] = evalc('pop_ieeglab_reref(E, ''method'', ''ica'', ''weights'', ''normalized'', ''p_broad'', 1e-300)');
tc.verifyTrue(all(P.ieeglab.car.broad == false) && isequal(size(P.data), size(E.data)));
tc.verifyEqual(P.data, E.data, 'AbsTol', tol);
tc.verifyTrue(all(isfield(P.ieeglab, local_results())), 'ICA from the menu, all components broad.');
end

function test_functions_called_directly_remove_old_results(tc)
% The functions behind ieeglab_preprocess, called from a script: results go when
% the data change, and stay when they do not
E = local_with_results(local_epochs(tc));
E.ieeglab.opt.verbose = false;
q = @(varargin) struct('verbose', false, varargin{:});
B = E; B.ieeglab.opt.baseline_period = [-400 -100];
site = ieeglab_site_tokens(E.epoch(1).eventtype, {E.chanlocs.labels});
stim = cellstr(string(site)); stim = stim(1);
gone = { ...
    'baseline',     @() ieeglab_rm_baseline(B); ...
    'line noise',   @() ieeglab_line_noise(E, q('freqs', 60)); ...
    'blanking',     @() ieeglab_blank_stim(E, q('blank_method', 'linear')); ...
    'trials',       @() ieeglab_reject_trials(E, q('z', 0.5, 'frac', 0.5)); ...
    'bad site',     @() ieeglab_bad_channels(E, q('channels_tsv', '', 'bad_channels', {stim}, 'action', 'mark'))};
for k = 1:size(gone, 1)
    [~, P] = evalc('gone{k, 2}()');
    tc.verifyFalse(isequaln(P.data, E.data), [gone{k, 1} ': check that the data changed.']);
    tc.verifyFalse(any(isfield(P.ieeglab, local_results())), [gone{k, 1} ': a result of the old data stays.']);
    tc.verifyTrue(isempty(P.ascent), gone{k, 1});
end
[~, Bl] = evalc('ieeglab_blank_stim(E, q(''blank_method'', ''linear''))');
Bl = local_with_results(Bl);
kept = { ...
    'baseline removed already', @() ieeglab_rm_baseline(E); ...
    'line above Nyquist',       @() ieeglab_line_noise(E, q('freqs', 200)); ...
    'blanked already',          @() ieeglab_blank_stim(Bl, q('blank_method', 'linear')); ...
    'trials marked',            @() ieeglab_reject_trials(E, q('z', 0.5, 'frac', 0.5, 'action', 'mark')); ...
    'no outlier trial',         @() ieeglab_reject_trials(E, q('z', 1e6)); ...
    'contact removed',          @() ieeglab_bad_channels(E, q('channels_tsv', '', 'bad_channels', {{'RA14'}}))};
for k = 1:size(kept, 1)
    [~, P] = evalc('kept{k, 2}()');
    tc.verifyTrue(all(isfield(P.ieeglab, local_results())), [kept{k, 1} ': the results still describe the data.']);
    tc.verifyFalse(isempty(P.ascent), kept{k, 1});
end
end

function test_removed_results_are_named_once(tc)
% One line names what was removed, however many steps change the data; nothing is
% printed without results, or when verbose is off
E = local_epochs(tc);
o = struct('apply_lowpass', true, 'lowpass', 30, 'apply_car', true, 'car_method', 'car', ...
    'apply_baseline', true, 'baseline_period', [-400 -100], 'plot', false, 'verbose', true);
R = E; R.ieeglab.n1 = struct('placeholder', true); R.ascent = struct('FuzzEn', NaN);
txt = regexprep(evalc('ieeglab_preprocess(R, o);'), '\s+', ' ');     % output lines can wrap
tc.verifyEqual(count(txt, '[results]'), 1);
tc.verifySubstring(txt, '(N1, ASCENT measures)');
tc.verifyEqual(count(evalc('ieeglab_preprocess(E, o);'), '[results]'), 0, 'No result, no line.');
o.verbose = false;
tc.verifyEqual(count(evalc('ieeglab_preprocess(R, o);'), '[results]'), 0, 'verbose off.');
end

function test_results_are_old_after_a_step_of_eeglab(tc)
% EEGLAB's own steps do not know iEEGLAB's results: they are told from the data
E = local_analysed(tc);
d = tempname; c = onCleanup(@() rmdir(d, 's')); mkdir(d);
steps = {'reference', @(X) pop_reref(X, []); 'filter', @(X) pop_eegfiltnew(X, 'hicutoff', 30); ...
    'resampling', @(X) pop_resample(X, 128); 'trials', @(X) pop_select(X, 'notrial', 3); ...
    'window', @(X) pop_select(X, 'time', [-0.4 0.8]); 'baseline', @(X) pop_rmbase(X, [-400 -100]); ...
    'one contact', @(X) local_line(X, 5, 1); 'one trial of a contact', @(X) local_line(X, 5, 7)};
for s = 1:size(steps, 1)
    g = steps{s, 2}; [~, X] = evalc('g(E)');
    tc.verifyTrue(all(isfield(X.ieeglab, {'n1', 'ccep_matrix', 'ascent'})), 'EEGLAB leaves them.');
    tc.verifyFalse(ieeglab_matrix_current(X), steps{s, 1});
    [out, err] = evalc('local_error(@() ieeglab_plot_ascent(X))');
    tc.verifyEqual(err, 'ieeglab_plot_ascent:none', steps{s, 1});
    out = regexprep(out, '\s+', ' ');
    tc.verifySubstring(out, 'changed outside iEEGLAB'); tc.verifySubstring(out, 'N1, CCEP matrix, ASCENT measures');
    [out, f] = evalc('ieeglab_export(X, d)');
    tc.verifySubstring(regexprep(out, '\s+', ' '), 'changed outside iEEGLAB');
    tc.verifyFalse(any(contains(f, {'desc-n1', 'desc-ccep'})), [steps{s, 1} ': exported as current.']);
    tc.verifyError(@() ieeglab_ccep_matrix(X, struct('compute_missing', false, 'verbose', false)), 'ieeglab_ccep_matrix:noN1');
end
% the next analysis removes the others, and is current
[~, X] = evalc('pop_reref(E, [])');
[~, X] = evalc('pop_ieeglab_spectral(X, ''type'', ''spectrum'', ''plot'', false)');
tc.verifyFalse(any(isfield(X.ieeglab, {'n1', 'ccep_matrix', 'ascent'})));
[~, old] = ieeglab_check_results(X); tc.verifyEmpty(old);
tc.verifyFalse(isempty(X.ascent), 'ASCENT writes its own field, perhaps since the change.');
% a result of the dataset drawn from a variable, and one that is not the dataset's
[~, Y] = evalc('pop_eegfiltnew(X, ''hicutoff'', 30)');
tc.verifyError(@() ieeglab_plot_spectral(Y, Y.ieeglab.spectral), 'ieeglab_check_results:old');
for f = {@ieeglab_plot_bpc, @ieeglab_plot_contrast, @ieeglab_plot_phase}
    tc.verifyError(@() f{1}(Y, Y.ieeglab.spectral), 'ieeglab_check_results:old');
end
[~, Y] = evalc('pop_eegfiltnew(E, ''hicutoff'', 30)');
tc.verifyError(@() ieeglab_plot_ccep_matrix(Y, 'response', 'draw', false), 'ieeglab_check_results:old');
[~, info] = ieeglab_plot_ccep_matrix(E, 'response', 'draw', false); tc.verifyNotEmpty(info.sites);
% a notch of EEGLAB on continuous data, all samples compared
C = tc.TestData.EEG; C.event = []; C.urevent = []; [~, C] = evalc('ieeglab_check_results(eeg_checkset(C), ''store'')');
C.ieeglab.spectral = struct('placeholder', true);
for f0 = [50 60 120 180]
    [~, Y] = evalc('pop_eegfiltnew(C, ''locutoff'', f0 - 1, ''hicutoff'', f0 + 1, ''revfilt'', 1)');
    [~, old] = ieeglab_check_results(Y, 'quiet'); tc.verifyNotEmpty(old, sprintf('%g Hz notch', f0));
end
% an edit of 2 ms in one trial
Y = E; k = find(Y.times >= 100, 1); Y.data(3, k:k + ceil(0.002 * Y.srate), 5) = 0;
[~, old] = ieeglab_check_results(Y, 'quiet'); tc.verifyNotEmpty(old);
tc.verifyEmpty(evalc('ieeglab_check_results(Y, struct(''other'', 1));'));
end

function test_results_stay_current_when_the_data_do(tc)
E = local_analysed(tc);
d = tempname; c = onCleanup(@() rmdir(d, 's')); mkdir(d);
D = E; D.data = double(D.data) * (1 + 1e-9);             % digits that a file does not keep
[~, D] = evalc('ieeglab_check_results(ieeglab_clear_results(D), ''store'')'); D.ieeglab.n1 = E.ieeglab.n1;
R = E; for k = 1:R.nbchan, R.chanlocs(k).labels = ['c' R.chanlocs(k).labels]; end
G = E; for k = 1:2:G.nbchan, G.chanlocs(k).labels = string(G.chanlocs(k).labels); end
B = E; B.data(3, :) = NaN; [~, B] = evalc('ieeglab_check_results(ieeglab_clear_results(B), ''store'')'); B.ieeglab.n1 = E.ieeglab.n1;
same = {'saved and opened', @() local_reopened(E, d); 'saved from double', @() local_reopened(D, d); ...
    'stored as new', @() local_stored(E); 'contacts removed', @() pop_select(E, 'nochannel', [2 5]); ...
    'renamed', @() R; 'labels as strings', @() G; 'a channel added', @() local_added(E); 'a contact of NaN', @() B; ...
    'events edited', @() pop_editeventvals(E, 'changefield', {1, 'type', 'other'})};
for s = 1:size(same, 1)
    g = same{s, 2}; [~, X] = evalc('g()');
    [~, old] = ieeglab_check_results(X);
    tc.verifyEmpty(old, same{s, 1}); tc.verifyTrue(isfield(X.ieeglab, 'n1'), same{s, 1});
end
O = E; O.ieeglab = rmfield(O.ieeglab, 'results_of'); O.data = -O.data;
[~, old] = ieeglab_check_results(O); tc.verifyEmpty(old, 'Stored by an iEEGLAB that kept no summary.');
end

function E = local_analysed(tc)
% N1 and matrix computed; the ASCENT measure is a placeholder (ASCENT is not needed)
E = local_epochs(tc);
[~, E] = evalc('ieeglab_detect_n1(E, struct(''method'', ''sd'', ''verbose'', false))');
[~, E] = evalc('ieeglab_ccep_matrix(E, struct(''verbose'', false))');
[~, E] = evalc('ieeglab_check_results(E, ''store'')');
E.ieeglab.ascent = struct('FuzzEn', struct('value', nan(E.nbchan, 1)));
E.ascent = struct('FuzzEn', NaN);
end

function X = local_line(X, ch, tr)
% a gain of 1% on a contact (tr = 1), or a line over 200 ms of one trial, as an artifact is bridged
k = X.times >= 100 & X.times <= 300;
if tr == 1, X.data(ch, :, :) = X.data(ch, :, :) * 1.01; else, X.data(ch, k, tr) = linspace(X.data(ch, find(k, 1), tr), 0, nnz(k)); end
end

function X = local_reopened(X, d)
X = pop_saveset(X, 'filename', 'x.set', 'filepath', d); %#ok<NASGU>
X = pop_loadset('filename', 'x.set', 'filepath', d);
end

function X = local_stored(X)
[~, X] = eeg_store([], X);
end

function X = local_added(X)
X.data(end+1, :, :) = 1; X.chanlocs(end+1).labels = 'ECG'; X.nbchan = X.nbchan + 1; X = eeg_checkset(X);
end

function id = local_error(f)
id = '';
try f(); catch ME, id = ME.identifier; end
end

function f = local_results()
f = {'stats', 'n1', 'ccep_matrix', 'spectral', 'bpc', 'phase', 'contrast', 'ascent'};
end

function E = local_epochs(tc)
% the tutorial epochs at 256 Hz, not re-referenced
p = tc.TestData.pre; p.apply_car = false; p.apply_ds = true; p.downsample = 256;
[~, E] = evalc('ieeglab_preprocess(tc.TestData.EEG, p)');
end

function E = local_with_results(E)
% placeholders in the fields where the analyses store their results
for f = local_results(), E.ieeglab.(f{1}) = struct('placeholder', true); end
E.ieeglab.ascent = struct('FuzzEn', struct('value', nan(E.nbchan, 1)));
E.ascent = struct('FuzzEn', struct('data', nan(E.nbchan, 1)));
end

function [lead, num] = local_lead_number(labels)
lead = string(upper(regexprep(labels, '\d+$', '')));
num = cellfun(@(s) str2double(regexp(s, '\d+$', 'match', 'once')), labels);
end
