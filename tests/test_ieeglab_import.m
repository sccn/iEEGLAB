function tests = test_ieeglab_import
% ieeglab_import: reading part of a raw recording (channel types, stimulation
% sites, time range) and loading its sidecars afterwards. Headless.
tests = functiontests(localfunctions);
end

function setupOnce(tc)
root = fileparts(fileparts(mfilename('fullpath')));
tc.assumeNotEmpty(which('eeglab'), 'EEGLAB is not on the MATLAB path.');
if isempty(which('pop_loadset')), evalc('eeglab nogui'); end
addpath(root); addpath(fullfile(root, 'functions'));
tc.TestData.dir = fullfile(root, 'tutorial', 'seeg');
tc.TestData.set = fullfile(tc.TestData.dir, 'sub-02_ses-ieeg01_task-ccep_run-01_ieeg.set');
tc.TestData.O = pop_loadset('filename', 'sub-02_ses-ieeg01_task-ccep_run-01_ieeg.set', ...
    'filepath', tc.TestData.dir, 'verbose', 'off');
tc.TestData.tmp = tempname; mkdir(tc.TestData.tmp);
end

function teardownOnce(tc)
if isfolder(tc.TestData.tmp), rmdir(tc.TestData.tmp, 's'); end
end

function test_info_reads_no_data(tc)
info = ieeglab_import(tc.TestData.set, 'info', true);
tc.verifyEqual(info.labels, {tc.TestData.O.chanlocs.labels});
tc.verifyEqual(info.srate, tc.TestData.O.srate);
tc.verifyEqual(info.pnts, tc.TestData.O.pnts);
tc.verifyEqual(info.sites, {'RA2-RA3','RA3-RA4','RA4-RA5'});
tc.verifyEqual(sum(info.site_counts), 34);
tc.verifyTrue(all(strcmp(info.types, 'SEEG')));
end

function test_whole_recording_is_single_and_identical(tc)
O = tc.TestData.O;
[~, E, com] = evalc('ieeglab_import(tc.TestData.set)');
tc.verifyClass(E.data, 'single');
tc.verifyEqual(E.data, single(O.data));
tc.verifyEqual({E.chanlocs.labels}, {O.chanlocs.labels});
tc.verifyEqual(E.subject, 'sub-02');
tc.verifySubstring(com, 'ieeglab_import(');
EEG = [];
evalc(com);                                          % the history line runs
tc.verifyEqual(EEG.data, E.data);
end

function test_sites_read_only_their_stretch(tc)
% Only the stretch around the pulses of one site, and after loading the
% sidecars only that site's events, at the right samples.
O = tc.TestData.O;
[~, E] = evalc('ieeglab_import(tc.TestData.set, ''sites'', {''RA3-RA4''})');
s0 = E.etc.ieeglab_import.first_sample;
tc.verifyLessThan(E.pnts, O.pnts / 2);
tc.verifyEqual(E.data, single(O.data(:, s0 + (1:E.pnts))));
[~, L] = evalc('ieeglab_load(E, struct(''event_field'', ''electrical_stimulation_site''))');
ty = cellfun(@(x) char(string(x)), {L.event.type}, 'UniformOutput', false);
tc.verifyEqual(unique(ty), {'RA3-RA4'});
ev = readtable(fullfile(tc.TestData.dir, 'sub-02_ses-ieeg01_task-ccep_run-01_events.tsv'), 'FileType','text', 'Delimiter','\t');
on = ev.onset(strcmp(ev.electrical_stimulation_site, 'RA3-RA4') & ~strcmpi(ev.status, 'bad'));
tc.verifyEqual(numel(L.event), numel(on));
tc.verifyEqual(([L.event.latency] - 1) / L.srate + s0 / L.srate, on', 'AbsTol', 0.5 / L.srate);
end

function test_time_range_shifts_events(tc)
[~, E] = evalc('ieeglab_import(tc.TestData.set, ''time_range'', [30 90])');
tc.verifyEqual(E.pnts, 60 * E.srate);
tc.verifyEqual(E.etc.ieeglab_import.onset_shift_s, 30);
[~, L] = evalc('ieeglab_load(E, struct(''event_field'', ''electrical_stimulation_site''))');
ev = readtable(fullfile(tc.TestData.dir, 'sub-02_ses-ieeg01_task-ccep_run-01_events.tsv'), 'FileType','text', 'Delimiter','\t');
in = ev.onset >= 30 & ev.onset <= 90 - 1 / E.srate & ~strcmpi(ev.status, 'bad') & ~strcmpi(ev.electrical_stimulation_site, 'n/a');
tc.verifyEqual(numel(L.event), nnz(in));
tc.verifyEqual(([L.event.latency] - 1) / L.srate, ev.onset(in)' - 30, 'AbsTol', 0.5 / L.srate);
end

function test_stretch_without_events(tc)
% A stretch of the recording where no event can be placed loads as continuous
% data: either no row of events.tsv falls in it, or the rows that do have no
% value in the event column (one such row stopped ieeglab_load). The breaks of
% the data are kept. Simulated signals.
fs = 200; n = 60 * fs;
d = fullfile(tc.TestData.tmp, 'noevents'); mkdir(d);
S = eeg_emptyset();
S.data = single([sin(2 * pi * 7 * (0:n-1) / fs); cos(2 * pi * 11 * (0:n-1) / fs)]);
S.nbchan = 2; S.pnts = n; S.trials = 1; S.srate = fs; S.xmin = 0;
S.chanlocs = struct('labels', {'LA1', 'LA2'});
S = eeg_checkset(S);
evalc('pop_saveset(S, ''filename'', ''sub-01_task-sim_ieeg.set'', ''filepath'', d)');
local_write(fullfile(d, 'sub-01_task-sim_channels.tsv'), sprintf('name\ttype\nLA1\tSEEG\nLA2\tSEEG\n'));
local_write(fullfile(d, 'sub-01_task-sim_electrodes.tsv'), sprintf('name\tx\ty\tz\nLA1\t1\t0\t0\nLA2\t2\t0\t0\n'));
local_write(fullfile(d, 'sub-01_task-sim_events.tsv'), ...
    ['onset' 9 'duration' 9 'trial_type' 9 'electrical_stimulation_site' 10 ...
     '5' 9 '2' 9 'sleep' 9 'n/a' 10 ...
     '25' 9 '2' 9 'sleep' 9 'n/a' 10 '28' 9 '2' 9 'sleep' 9 'n/a' 10 ...
     '50' 9 '0' 9 'stim' 9 'LA1-LA2' 10]);
f = fullfile(d, 'sub-01_task-sim_ieeg.set');
% stretch, rows of events.tsv in it, what the command window says
cases = {[0 10],  1, 'No event placed: no event in these data has a value in column "electrical_stimulation_site"'
         [20 30], 2, 'No event placed: no event in these data has a value in column "electrical_stimulation_site"'
         [10 20], 0, '0 of 4 events fall in it'};
for c = 1:size(cases, 1)
    [~, E] = evalc('ieeglab_import(f, ''time_range'', cases{c, 1})');
    msg = sprintf('%d row(s) in the stretch', cases{c, 2});
    [out, L] = evalc('ieeglab_load(E, struct())');
    tc.verifySubstring(regexprep(out, '\s+', ' '), cases{c, 3}, msg);
    tc.verifyEmpty(L.event, msg);
    tc.verifyEqual(height(L.ieeglab.opt.events), 0, msg);
    tc.verifyEqual(L.data, E.data, msg);
    tc.verifyEqual(ieeglab_detect_mode(L), 'continuous', msg);
    % the breaks of the data (as BrainVision files give them) stay, at their place,
    % also after a second load, and when a type of event is asked for
    B = E; B.event = struct('type', 'boundary', 'latency', {400.5, 1000.5, 1500.5}, 'duration', NaN);
    [~, L] = evalc('ieeglab_load(B, struct())');
    [~, L2] = evalc('ieeglab_load(L, struct())');
    [~, L3] = evalc('ieeglab_load(B, struct(''event_to_keep'', {{''LA1-LA2''}}))');
    for X = {L, L2, L3}
        tc.verifyEqual({X{1}.event.type}, repmat({'boundary'}, 1, 3), msg);
        tc.verifyEqual([X{1}.event.latency], [400.5 1000.5 1500.5], msg);
        tc.verifyEqual(height(X{1}.ieeglab.opt.events), 0, msg);
    end
    % the next step says that there are no events, and goes on
    opt = struct('apply_epoch', true, 'plot', false);
    P = tc.verifyWarning(@() local_quiet_preprocess(L, opt), 'ieeglab_preprocess:continuousMode', msg);
    tc.verifyEqual(P.trials, 1, msg);
end
% one row without a value, in a file without a duration column
g = fullfile(d, 'noduration.tsv');
local_write(g, sprintf('onset\ttrial_type\n5\tn/a\n50\tsleep\n'));
[~, E] = evalc('ieeglab_import(f, ''time_range'', [0 10])');
[~, L] = evalc('ieeglab_load(E, struct(''events_tsv'', g))');
tc.verifyEmpty(L.event);
E.event = struct('type', 'boundary', 'latency', {400.5, 1000.5}, 'duration', NaN);
[~, L] = evalc('ieeglab_load(E, struct(''events_tsv'', g))');
tc.verifyEqual([L.event.latency], [400.5 1000.5]);
% the same rows are placed with a column that has values
[~, E] = evalc('ieeglab_import(f, ''time_range'', [20 30])');
[~, L] = evalc('ieeglab_load(E, struct(''event_field'', ''trial_type''))');
tc.verifyEqual({L.event.type}, {'sleep', 'sleep'});
tc.verifyEqual([L.event.latency], [5 8] * fs + 1);
end

function EEG = local_quiet_preprocess(EEG, opt)
[~, EEG] = evalc('ieeglab_preprocess(EEG, opt)');
end

function test_channel_types_and_labels(tc)
% Brain channels only by default; 'all' and explicit labels otherwise.
d = fullfile(tc.TestData.tmp, 'types'); copyfile(tc.TestData.dir, d);
f = fullfile(d, 'sub-02_ses-ieeg01_task-ccep_run-01_channels.tsv');
ct = readtable(f, 'FileType','text', 'Delimiter','\t', 'TextType','char');
ct.type(2) = {'EEG'}; ct.type(5) = {'ECG'};
writetable(ct, f, 'FileType','text', 'Delimiter','\t');
setf = fullfile(d, 'sub-02_ses-ieeg01_task-ccep_run-01_ieeg.set');
[~, E] = evalc('ieeglab_import(setf, ''time_range'', [0 2])');
tc.verifyEqual({E.chanlocs.labels}, ct.name(setdiff(1:height(ct), [2 5]))');
tc.verifyEqual(E.etc.ieeglab_import.recording_channels, ct.name', ...
    'Every channel of the recording, in channels.tsv order (the blocks of varsubset).');
[~, E] = evalc('ieeglab_import(setf, ''time_range'', [0 2], ''types'', ''all'')');
tc.verifyEqual(E.nbchan, height(ct));
[~, E] = evalc('ieeglab_import(setf, ''time_range'', [0 2], ''types'', {''EEG'',''ECG''})');
tc.verifyEqual({E.chanlocs.labels}, ct.name([2 5])');
[~, E] = evalc('ieeglab_import(setf, ''time_range'', [0 2], ''channels'', {''RA3'',''RA1''})');
tc.verifyEqual({E.chanlocs.labels}, {'RA3','RA1'});
tc.verifyEqual(E.data, single(tc.TestData.O.data([3 1], 1:2 * E.srate)));
tc.verifyError(@() ieeglab_import(setf, 'types', {'DBS'}, 'verbose', false), 'ieeglab_import:noType');
tc.verifyError(@() ieeglab_import(setf, 'sites', {'ZZ1-ZZ2'}, 'verbose', false), 'ieeglab_import:unknownSite');
end

function test_labels_that_differ_by_leading_zeros(tc)
% The recording says RA1, the sidecars RA01 (as in ds004194): the channel takes
% the sidecars' name, and its data stay its own
O = tc.TestData.O;
d = fullfile(tc.TestData.tmp, 'zeros'); mkdir(d);
E = O; E.data = E.data(1:4, 1:1000); E.pnts = 1000; E.nbchan = 4; E.chanlocs = E.chanlocs(1:4); E.event = []; E.urevent = [];
new = {'G1', 'G10', 'H2', 'H02'}; [E.chanlocs.labels] = new{:};
E = eeg_checkset(E);
evalc('pop_saveset(E, ''filename'', ''sub-01_task-x_ieeg.set'', ''filepath'', d)');
local_write(fullfile(d, 'sub-01_task-x_channels.tsv'), sprintf('name\ttype\nG01\tECOG\nG10\tECOG\nH02\tSEEG\n'));
[~, I] = evalc('ieeglab_import(fullfile(d, ''sub-01_task-x_ieeg.set''))');
tc.verifyEqual({I.chanlocs.labels}, {'G01', 'G10', 'H02'}, 'H2 stays apart from H02, which has its own row.');
tc.verifyEqual(I.data, single(E.data([1 2 4], :)));
end

function test_labels_with_a_system_prefix(tc)
% The recording says POL G1 (Nihon Kohden EDF, as in ds003876), the sidecars G1:
% the types of channels.tsv apply, so the ECG channel is left out
O = tc.TestData.O;
d = fullfile(tc.TestData.tmp, 'prefix'); mkdir(d);
E = O; E.data = E.data(1:4, 1:1000); E.pnts = 1000; E.nbchan = 4; E.chanlocs = E.chanlocs(1:4); E.event = []; E.urevent = [];
new = {'POL G1', 'POL G2', 'POL EKG1', 'EEG H1'}; [E.chanlocs.labels] = new{:};
E = eeg_checkset(E);
evalc('pop_saveset(E, ''filename'', ''sub-01_task-y_ieeg.set'', ''filepath'', d)');
local_write(fullfile(d, 'sub-01_task-y_channels.tsv'), sprintf('name\ttype\nG1\tECOG\nG2\tECOG\nEKG1\tECG\nH1\tSEEG\n'));
[~, I] = evalc('ieeglab_import(fullfile(d, ''sub-01_task-y_ieeg.set''))');
tc.verifyEqual({I.chanlocs.labels}, {'G1', 'G2', 'H1'});
tc.verifyEqual(I.data, single(E.data([1 2 4], :)));
end

function test_edf_subset_of_channels(tc)
% EDF read through pop_biosig: a subset of the channels (types of channels.tsv),
% each with its own data, including a quiet last channel (pop_biosig takes such
% a channel for a trigger channel)
tc.assumeTrue(exist('pop_writeeeg', 'file') == 2 && exist('sopen', 'file') == 2, 'Biosig not installed');
d = fullfile(tc.TestData.tmp, 'edf'); mkdir(d);
fs = 256; n = 20 * fs; rng(7);
X = 100 * randn(5, n); X(5, :) = 50 * round(sin(2 * pi * (1:n) / fs));   % few distinct values
E = eeg_emptyset(); E.data = X; E.nbchan = 5; E.pnts = n; E.trials = 1; E.srate = fs; E.xmin = 0;
E.chanlocs = struct('labels', {'POL G1', 'POL G2', 'POL EKG1', 'POL G3', 'POL G4'});
E = eeg_checkset(E);
f = fullfile(d, 'sub-01_task-rest_ieeg.edf');
evalc('pop_writeeeg(E, f, ''TYPE'', ''EDF'')');
local_write(fullfile(d, 'sub-01_task-rest_channels.tsv'), ...
    sprintf('name\ttype\nG1\tECOG\nG2\tECOG\nEKG1\tECG\nG3\tECOG\nG4\tECOG\n'));
[~, I] = evalc('ieeglab_import(f)');
tc.verifyEqual({I.chanlocs.labels}, {'G1', 'G2', 'G3', 'G4'});
tc.verifyEqual(I.pnts, n);
tc.verifyEqual(double(I.data), X([1 2 4 5], :), 'AbsTol', 0.05 * max(abs(X(:))) / 100);   % EDF stores 16 bits
% the ECG channel is kept aside, not as a channel, and put back on request
tc.verifyEqual(I.ieeglab.heart.labels, {'EKG1'});
tc.verifyEqual(I.ieeglab.heart.types, {'ECG'});
tc.verifyEqual(double(I.ieeglab.heart.data), X(3, :), 'AbsTol', 0.05 * max(abs(X(:))) / 100);
A = ieeglab_add_heart(I, false);
tc.verifyEqual({A.chanlocs.labels}, {'G1', 'G2', 'G3', 'G4', 'EKG1'});
tc.verifyEqual(A.chanlocs(5).type, 'ECG');
tc.verifyEqual(double(A.data(5, :)), X(3, :), 'AbsTol', 0.05 * max(abs(X(:))) / 100);
tc.verifyFalse(isfield(A.ieeglab, 'heart'));
% after downsampling: resampled to the new rate, same time course
[~, R] = evalc('pop_resample(I, 128)');
R = ieeglab_add_heart(R, false);
tc.verifyEqual(R.nbchan, 5);
tc.verifyEqual(size(R.data, 2), R.pnts);
[~, x2] = evalc('pop_resample(setfield(setfield(setfield(I, ''data'', single(X(3, :))), ''nbchan'', 1), ''chanlocs'', struct(''labels'', ''x'')), 128)');
tc.verifyGreaterThan(corr(double(R.data(5, :))', double(x2.data)'), 0.99);
% cut or epoched data: refused
C = I; C.data = C.data(:, 1:end-fs); C.pnts = size(C.data, 2);
tc.verifyError(@() ieeglab_add_heart(C, false), 'ieeglab_add_heart:length');
% 'heart', false: nothing kept aside
[~, J] = evalc('ieeglab_import(f, ''heart'', false)');
tc.verifyFalse(isfield(J, 'ieeglab') && isfield(J.ieeglab, 'heart'));
end

function test_mef3_round_trip(tc)
% A small MEF3 session written here, read back by type and by site: values,
% channel order (channels.tsv, not the file's own) and window.
tc.assumeTrue(ieeglab_is_mex('read_mef_ts_data'), 'MEF3 reader not compiled for this platform.');
tc.assumeTrue(ieeglab_is_mex('write_mef_ts_segment_data'), 'MEF3 writer not compiled for this platform.');
tc.assumeNotEmpty(which('writeMef3'), 'MEF3 plugin not installed.');
d = fullfile(tc.TestData.tmp, 'mef'); mkdir(d);
fs = 1000; n = 30 * fs;
names = {'LB1','LA2','EKG','LA1'};                   % file order differs from channels.tsv below
x = round(1000 * sin((1:n) / 37));
data = [x; -x; 2 * x; x + 5];
sess = fullfile(d, 'sub-01_task-ccep_run-01_ieeg.mefd');
evalc('writeMef3(sess, data, fs, names)');
local_write(fullfile(d, 'sub-01_task-ccep_run-01_channels.tsv'), ...
    sprintf('name\ttype\tunits\nLA1\tSEEG\tuV\nLA2\tSEEG\tuV\nLB1\tSEEG\tuV\nEKG\tECG\tuV\n'));
local_write(fullfile(d, 'sub-01_task-ccep_run-01_events.tsv'), ...
    sprintf('onset\tduration\telectrical_stimulation_site\n5\t0\tLA1-LA2\n10\t0\tLA1-LA2\n20\t0\tLB1-LA1\n25\t0\tLB1-LA1\n'));
local_write(fullfile(d, 'sub-01_electrodes.tsv'), ...
    sprintf('name\tx\ty\tz\tsize\nLA1\t1\t0\t0\t1\nLA2\t2\t0\t0\t1\nLB1\t3\t0\t0\t1\n'));
info = ieeglab_import(sess, 'info', true);
tc.verifyEqual(info.labels, {'LA1','LA2','LB1','EKG'});
tc.verifyEqual(info.pnts, n);
tc.verifyEqual(info.sites, {'LA1-LA2','LA1-LB1'}, 'A site is named whatever the polarity.');
[~, E] = evalc('ieeglab_import(sess)');
tc.verifyEqual({E.chanlocs.labels}, {'LA1','LA2','LB1'});
tc.verifyEqual(double(E.data), data([4 2 1], :), 'AbsTol', 1e-3);
[~, E] = evalc('ieeglab_import(sess, ''sites'', {''LB1-LA1''}, ''pad'', [2 2])');
tc.verifyEqual(E.etc.ieeglab_import.first_sample, 18 * fs);
tc.verifyEqual(E.pnts, 9 * fs);
tc.verifyEqual(double(E.data), data([4 2 1], 18 * fs + (1:9 * fs)), 'AbsTol', 1e-3);
tc.verifyEqual(double(E.ieeglab.heart.data), data(3, 18 * fs + (1:9 * fs)), 'AbsTol', 1e-3);   % ECG over the same window
[~, L] = evalc('ieeglab_load(E, struct(''event_field'', ''electrical_stimulation_site''))');
tc.verifyEqual([L.event.latency], [2 7] * fs + 1);
tc.verifyEqual([L.chanlocs.X], [1 2 3]);
end

function local_write(f, txt)
fid = fopen(f, 'w'); fwrite(fid, txt, 'char'); fclose(fid);
end
