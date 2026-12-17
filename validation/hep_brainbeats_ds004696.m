function out = hep_brainbeats_ds004696(dataDir, sub, outDir, nShifts)
% hep_brainbeats_ds004696() - Heartbeat-evoked responses (HEP, HRSP, HRPC) of
% one ds004696 participant at rest: iEEGLAB preprocessing, then BrainBeats.
%
% Usage:
%   out = hep_brainbeats_ds004696(dataDir)                 % sub-07
%   out = hep_brainbeats_ds004696(dataDir, '01', outDir)
%   out = hep_brainbeats_ds004696(dataDir, '07', outDir, 200)   % + 200 shifted beat trains
%
% Data: OpenNeuro ds004696 (Ojeda Valencia et al., 2024), sub-XX/ses-ieeg01/ieeg
% (MEF3 recording, channels.tsv, events.tsv, electrodes.tsv). Requires
% BrainBeats with intracranial EEG support (bb_is_ieeg, 'hep_winsor').
%
% The stretch before the first stimulation pulse is imported (SEEG and ECG),
% high-passed at 0.5 Hz, line noise fitted at 60 Hz, the contacts marked bad
% removed (the ECG is set aside before), re-referenced to a bipolar montage,
% the ECG put back and the data resampled to 512 Hz. BrainBeats then finds the
% R-peaks, epochs -300 to 600 ms, winsorizes each pair at 10 robust SD, and tests
% the HEP against 1000 surrogate heartbeat trains, the HRSP and HRPC against 100,
% with the maximum statistic over pairs, latencies (and frequencies).
%
% Checks of what the family-wise pairs show: their Destrieux labels, the HEP
% before the R-peak, the correlation of their HEP with the ECG average, and the
% pairwise phase consistency (4-6 Hz) of the heartbeats with and without the
% HEP subtracted. With nShifts > 0, the heartbeat train is shifted circularly
% (15 s to duration - 15 s) nShifts times and the HEP test repeated: the share
% of shifts with any family-wise point is the false-positive rate.
%
% Output out: numbers of the paper (section 3.9) and out.fig, the data of its
% figure, also written to outDir as sub-XX_hep_fig.json.

if nargin < 2 || isempty(sub), sub = '07'; end
if nargin < 3 || isempty(outDir), outDir = pwd; end
if nargin < 4, nShifts = 0; end
if isempty(which('bb_is_ieeg')), error('BrainBeats with intracranial EEG support is not on the path.'); end
ieeg = fullfile(dataDir, sprintf('sub-%s', sub), 'ses-ieeg01', 'ieeg');
f = fullfile(ieeg, sprintf('sub-%s_ses-ieeg01_task-ccep_run-01_ieeg.mefd', sub));
ev = readtable(strrep(f, '_ieeg.mefd', '_events.tsv'), 'FileType','text', 'Delimiter','\t');
t1 = min(ev.onset) - 1;

% iEEGLAB: import, load, preprocess (ECG set aside), bipolar montage
EEG = ieeglab_import(f, 'types', {'SEEG','ECG'}, 'time_range', [0 t1]);
EEG = ieeglab_load(EEG, struct());
isE = ismember(upper({EEG.chanlocs.type}), {'ECG','EKG'});
ECG = pop_select(EEG, 'channel', find(isE));
S = pop_select(EEG, 'nochannel', find(isE));
S = ieeglab_preprocess(S, struct('apply_highpass',true, 'highpass',0.5, 'apply_notch',true, 'notch',60, ...
    'line_method','fit', 'remove_bad_channels',true, 'apply_epoch',false, 'apply_car',false, ...
    'apply_baseline',false, 'plot',false));
B = ieeglab_apply_montage(S, ieeglab_montage(S, 'bipolar'), false);
B.data(end+1,:) = ECG.data(1,:);
B.chanlocs(end+1).labels = ECG.chanlocs(1).labels; B.chanlocs(end).type = 'ECG';
B.nbchan = size(B.data,1); B = eeg_checkset(B);
B = pop_resample(B, 512); fs = B.srate;
B.filename = ''; B.filepath = ''; B.setname = sprintf('ds004696_sub-%s_rest_bipolar', sub);

% BrainBeats
HEP = brainbeats_process(B, 'analysis','hep', 'heart_signal','ecg', 'heart_channels',{ECG.chanlocs(1).labels}, ...
    'clean_eeg',false, 'hep_surrogates',100, 'keep_heart',true, 'vis_cleaning',false, 'vis_outputs',false, ...
    'save',false, 'gong',false);
bb = HEP.brainbeats; Sg = bb.surrogate; th = bb.hrsp.hep_times(:)';
lab = {HEP.chanlocs(1:end-1).labels};
sig = Sg.hep.p_tmax < .05;

% Regions of the pairs (Destrieux labels of both contacts)
el = readtable(fullfile(ieeg, sprintf('sub-%s_ses-ieeg01_electrodes.tsv', sub)), 'FileType','text', ...
    'Delimiter','\t', 'TextType','string');
region = cell(size(lab));
for k = 1:numel(lab)
    p = strsplit(lab{k}, '-');
    r = arrayfun(@(c) el.Destrieux_label_text(el.name == c), string(p), 'UniformOutput', false);
    r(cellfun(@isempty, r)) = {"n/a"}; region{k} = char(strjoin([r{:}], ' / '));
end

% Single heartbeats (winsorized as BrainBeats does) for the checks
X = double(B.data(1:end-1,:));
med = median(X, 2); sd = 1.4826 * median(abs(X - med), 2);
X = min(max(X, med - 10*sd), med + 10*sd);
beats = bb.hrsp.beats(:);
ecg = trimmean(double(HEP.data(end,:,:)), 20, 3); te = HEP.times;
hep = Sg.hep.real;
fw = find(any(sig, 2))';
out = struct('sub', sub, 'seconds', t1, 'pairs', numel(lab), 'beats', numel(beats), ...
    'clipped', 100 * mean(bb.preprocessings.hep_winsor.clipped), 'threshold', Sg.hep.tmax_thresh, ...
    'points', nnz(sig), 'points_total', numel(sig), 'hrsp_points', nnz(Sg.hrsp_induced.p_tmax < .05), ...
    'hrpc_points', nnz(Sg.hrpc.p_tmax < .05));
mR = te >= 0 & te <= 600;
for q = 1:numel(fw)
    k = fw(q); tt = th(sig(k,:)); [~, i] = max(abs(Sg.hep.z(k,:)));
    out.contacts(q) = struct('pair', lab{k}, 'region', region{k}, 'points', nnz(sig(k,:)), 'from_ms', min(tt), ...
        'to_ms', max(tt), 'peak_z', Sg.hep.z(k,i), 'peak_ms', th(i), 'peak_uv', hep(k,i), ...
        'prestim_min_z', min(Sg.hep.z(k, th < 0)), 'prestim_max_z', max(Sg.hep.z(k, th < 0)), ...
        'r_ecg', corr(interp1(th, hep(k,:), te(mR), 'linear', 'extrap')', ecg(mR)'), ...
        'hrpc_points', nnz(Sg.hrpc.p_tmax(k,:,:) < .05), 'ppc5', NaN, 'ppc5_minus_hep', NaN);
    % pairwise phase consistency at 5 Hz, 100-300 ms, with and without the HEP subtracted
    w = round(-1*fs):round(1.3*fs); t2 = w/fs*1000;
    b = beats(beats + w(1) >= 1 & beats + w(end) <= size(X,2));
    E = reshape(X(k, b + w), numel(b), []); N = size(E,1);
    sg = 3/(2*pi*5); tw = -3*sg:1/fs:3*sg; wv = exp(2i*pi*5*tw) .* exp(-tw.^2/(2*sg^2));
    ppc = @(D) (abs(sum(conv2(D, wv, 'same') ./ abs(conv2(D, wv, 'same')), 1)).^2 - N) / (N*(N-1));
    m = t2 >= 100 & t2 <= 300;
    v = ppc(E); out.contacts(q).ppc5 = mean(v(m));
    v = ppc(E - mean(E,1)); out.contacts(q).ppc5_minus_hep = mean(v(m));
end
[~, iR] = max(abs(ecg(te > -50 & te < 50))); tw = te(te > -50 & te < 50); out.ecg_r_ms = tw(iR);
w = te >= 150 & te <= 450; [~, iT] = max(abs(ecg(w))); tw = te(w); out.ecg_t_ms = tw(iT);
out.prestim_max_abs_z = max(abs(Sg.hep.z(:, th < 0)), [], 'all');

% Without clipping: kurtosis of the pairs and the threshold of the maximum statistic
X0 = double(B.data(1:end-1,:)); out.kurtosis_median = median(kurtosis(X0, 1, 2));
[~, s0] = compute_hep_tf(X0, fs, beats, [-300 600], struct('tf', false, 'nSurr', 1000, 'nSurrHep', 1000, ...
    'hep_times', HEP.times, 'allBeats', beats));
out.threshold_unclipped = s0.hep.tmax_thresh; out.points_unclipped = nnz(s0.hep.p_tmax < .05); clear X0 s0

% Heartbeat train shifted in time: false positives of the family-wise test
if nShifts > 0
    n = size(X,2); shifts = round(linspace(15, n/fs - 15, nShifts) * fs);
    nfp = zeros(1, nShifts); tv = HEP.times;
    parfor j = 1:nShifts
        b = sort(mod(beats - 1 + shifts(j), n - 2*fs) + fs);
        opts = struct('tf', false, 'nSurr', 1000, 'nSurrHep', 1000, 'hep_times', tv, 'allBeats', b);
        [~, s] = compute_hep_tf(X, fs, b, [-300 600], opts);
        nfp(j) = nnz(s.hep.p_tmax < .05);
    end
    out.shifts = nShifts; out.shifts_with_points = nnz(nfp);
end

% Figure data (validation/figures/figures_hep.py draws it)
tfc = unique([fw, find(any(Sg.hrpc.p_tmax < .05, [2 3]))']);
if isempty(tfc), tfc = find(strcmp(lab, bb.roi.channels{1})); end
sq = @(A, k) squeeze(A(k,:,:));
out.fig = struct('sub', sub, 'labels', {lab}, 'region', {region}, 'hep_times', th, 'z', Sg.hep.z, 'sig', double(sig), ...
    'hep', hep, 'null_lo', Sg.hep.null_lo, 'null_hi', Sg.hep.null_hi, 'tmax_thresh', Sg.hep.tmax_thresh, ...
    'ecg_times', te, 'ecg', ecg, 'ntrials', HEP.trials, 'tf_times', bb.hrsp.times(:)', 'freqs', bb.hrsp.freqs(:)', ...
    'tf_contacts', tfc - 1, ...
    'hrsp', {arrayfun(@(k) sq(bb.hrsp.hrsp_induced, k), tfc, 'UniformOutput', false)}, ...
    'hrpc', {arrayfun(@(k) sq(bb.hrsp.hrpc, k), tfc, 'UniformOutput', false)}, ...
    'hrsp_sig', {arrayfun(@(k) double(sq(Sg.hrsp_induced.p_tmax, k) < .05), tfc, 'UniformOutput', false)}, ...
    'hrpc_sig', {arrayfun(@(k) double(sq(Sg.hrpc.p_tmax, k) < .05), tfc, 'UniformOutput', false)});
if ~exist(outDir, 'dir'), mkdir(outDir); end
fid = fopen(fullfile(outDir, sprintf('sub-%s_hep_fig.json', sub)), 'w'); fwrite(fid, jsonencode(out.fig)); fclose(fid);
fid = fopen(fullfile(outDir, sprintf('sub-%s_hep_numbers.json', sub)), 'w'); fwrite(fid, jsonencode(rmfield(out, 'fig'))); fclose(fid);
