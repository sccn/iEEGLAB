function [EEG, R] = ieeglab_ascent(EEG, varargin)
% ieeglab_ascent() - Entropy, fractal and aperiodic measures of each contact,
%                    computed by the ASCENT plugin (Cannard & Delorme, 2026).
%
% Usage:
%   EEG      = ieeglab_ascent(EEG)                               % fuzzy entropy
%   EEG      = ieeglab_ascent(EEG, 'measure', 'SampEn', 'm', 2, 'r', 0.15)
%   EEG      = ieeglab_ascent(EEG, 'measure', 'Aperiodic')       % knee fit, 1-45 Hz
%   [EEG, R] = ieeglab_ascent(EEG, 'measure', 'Aperiodic', 'aperiodicmode', 'fixed', ...
%                             'freqrange', [30 45])
%
% Inputs:
%   'measure'   one value per contact: 'FuzzEn' (default), 'SampEn',
%               'HigFracDim', 'FracDim' or 'Aperiodic'. Every other option is
%               passed to ascent_compute (see its help: 'm', 'r', 'tau', 'n',
%               'freqrange', 'winsec', 'aperiodicmode', 'maxpeaks', ...).
%   'channels'  contacts to compute: labels or indices. Default: every
%               contact not marked bad (chanlocs.status, ieeglab_bad_channels).
%
% iEEG defaults, which differ from ASCENT's (scalp EEG):
%   - no ASCENT figure ('vis', false): ASCENT draws scalp maps, which have no
%     meaning for intracranial contacts. Use ieeglab_plot_ascent, which draws
%     the values on the brain, or as bars by lead without coordinates.
%   - the dataset on disk is never rewritten ('save', 'never'), and no spectral
%     covariates are computed ('spectralcovariates', false).
%   - Aperiodic: knee model ('aperiodicmode', 'knee') from 1 to 45 Hz, below
%     the mains frequency and its filter edges. The intracranial spectrum
%     bends at a knee of a few to 20 Hz (Miller et al., 2009; Gao et al., 2020),
%     so a single power law over a broad range gives an exponent that depends
%     on the range. For the 30-45 Hz exponent of Gao et al. (2017) and Lendner
%     et al. (2020), pass 'aperiodicmode', 'fixed', 'freqrange', [30 45].
%
% Outputs:
%   EEG.ieeglab.ascent.(measure) = R, and ASCENT's own outputs in
%   EEG.ascent.(measure) (computed contacts only). R has:
%     .measure, .labels (all contacts), .computed (logical, nbchan x 1)
%     .value       nbchan x 1, NaN for contacts not computed. For Aperiodic,
%                  the exponent.
%     .unit        what .value is
%     Aperiodic only, each nbchan x 1: .exponent, .offset, .knee_hz (frequency
%     of the knee, knee^(1/exponent); NaN in fixed mode, and when the knee
%     falls outside the fitted frequencies, where the fit does not identify it),
%     .timescale_ms (1000 / (2 pi knee_hz), Gao et al., 2020), .r_squared of
%     the fit, and .freqs, .psd (computed contacts) for the figures.
%     .params      the options given to ascent_compute
%     .ascent_version, .srate, .seconds (data length)
%
% Entropy and fractal values depend on the sampling rate and the data length:
% compare contacts, states or participants at the same rate and duration
% (resample with pop_resample, crop with pop_select). ASCENT's reference rate
% is 256 Hz. Remove line noise first (ieeglab_line_noise): a 60 Hz sine lowers
% entropy.
%
% ASCENT is installed from EEGLAB's extension manager: pop_ieeglab_ascent asks
% to install it, or to update a version older than 2.2.
%
% Reference: Cannard, C., & Delorme, A. (2026). Entropy, 28(12), 1301.
% https://doi.org/10.3390/e28121301
%
% Cedric Cannard, iEEGLAB, 2026

ieeglab_require_data(EEG, 'ieeglab_ascent');
ver = ieeglab_ascent_version();
if isempty(ver)
    error('ieeglab_ascent:notInstalled', ['The ASCENT plugin is not installed. Install it from ' ...
        'File > Manage EEGLAB extensions, or from the iEEGLAB menu (Entropy and aperiodic activity), ' ...
        'or run: plugin_askinstall(''ASCENT'', [], true)']);
end
if local_older(ver, '2.2')
    error('ieeglab_ascent:oldVersion', ['ASCENT %s is installed; iEEGLAB needs 2.2 or later. Update it ' ...
        'from File > Manage EEGLAB extensions, or run: plugin_askinstall(''ASCENT'', [], true)'], ver);
end

if mod(numel(varargin), 2), error('ieeglab_ascent:args', 'Options come in name/value pairs.'); end
names = lower(cellfun(@char, varargin(1:2:end), 'UniformOutput', false));
vals = varargin(2:2:end);
measure = 'FuzzEn'; chans = [];
k = find(strcmp(names, 'measure')); if ~isempty(k), measure = char(vals{k(end)}); end
k = find(strcmp(names, 'channels')); if ~isempty(k), chans = vals{k(end)}; end
allowed = {'FuzzEn', 'SampEn', 'HigFracDim', 'FracDim', 'Aperiodic'};
m = find(strcmpi(allowed, measure), 1);
if isempty(m)
    error('ieeglab_ascent:measure', ['''measure'' is one of %s. The multiscale measures (MSE, mMSE, RCMFE, ...) ' ...
        'can be run with ascent_compute directly.'], strjoin(allowed, ', '));
end
measure = allowed{m};
keep = ~ismember(names, {'measure', 'channels'});
pass = reshape([varargin(1:2:end); varargin(2:2:end)], 1, []);
pass = pass(repelem(keep, 2));
pnames = names(keep);

% iEEG defaults, each overridden by the caller's value
def = {'vis', false; 'save', 'never'; 'spectralcovariates', false; 'progress', false};
if strcmp(measure, 'Aperiodic')
    def = [def; {'aperiodicmode', 'knee'; 'freqrange', [1 45]}];
end
for i = 1:size(def, 1)
    if ~any(strcmp(pnames, def{i, 1})), pass = [pass def(i, :)]; end %#ok<AGROW>
end
if ~any(strcmp(pnames, 'parallel')), pass = [pass {'parallel', local_has_pool()}]; end
args = pass;

% contacts
labels = {EEG.chanlocs.labels};
if isempty(chans)
    good = true(1, EEG.nbchan);
    if isfield(EEG.chanlocs, 'status')
        good = ~strcmpi(cellfun(@(s) char(string(s)), {EEG.chanlocs.status}, 'UniformOutput', false), 'bad');
    end
    idx = find(good);
elseif islogical(chans)
    idx = reshape(find(chans), 1, []);
elseif isnumeric(chans)
    idx = reshape(chans, 1, []);
else
    [tf, idx] = ismember(lower(string(chans)), lower(string(labels)));
    if ~all(tf), error('ieeglab_ascent:channels', 'Unknown contact(s): %s', strjoin(string(chans(~tf)), ', ')); end
    idx = reshape(idx, 1, []);
end
if isempty(idx), error('ieeglab_ascent:noChannels', 'No contact to compute (all are marked bad?).'); end

flat = false(1, EEG.nbchan);
X = reshape(EEG.data(idx, :, :), numel(idx), []);
flat(idx) = ~(max(X, [], 2) > min(X, [], 2))';
if any(flat(idx))
    fprintf('[ascent] %d flat contact(s) left out: %s\n', nnz(flat), strjoin(labels(flat), ', '));
    idx = idx(~flat(idx));
end
if EEG.trials > 1 && local_older(ver, '2.5')
    warning('ieeglab_ascent:epochs', ['ASCENT %s joins the %d epochs end to end; from 2.5 on, the entropy ' ...
        'templates stay within each epoch.'], ver, EEG.trials);
end
if any(strcmp(pnames, 'chanlist')), error('ieeglab_ascent:chanlist', 'Use ''channels'', not ''chanlist''.'); end

fprintf('[ascent] %s on %d contacts, %g Hz, %.1f s (ASCENT %s)\n', measure, numel(idx), EEG.srate, ...
    EEG.pnts * EEG.trials / EEG.srate, ver);
E = EEG;
E.filename = ''; E.filepath = '';                      % never written back
E = ascent_compute(E, 'measure', measure, 'chanlist', labels(idx), args{:});
A = E.ascent.(measure);
EEG.ascent.(measure) = A;

R = struct('measure', measure, 'labels', {labels(:)}, 'computed', false(EEG.nbchan, 1), ...
    'value', nan(EEG.nbchan, 1), 'unit', '', 'params', {args}, 'ascent_version', ver, ...
    'srate', EEG.srate, 'seconds', EEG.pnts * EEG.trials / EEG.srate);
R.computed(idx) = true;
if strcmp(measure, 'Aperiodic')
    D = A.data;
    R.exponent = nan(EEG.nbchan, 1); R.offset = R.exponent; R.knee_hz = R.exponent;
    R.timescale_ms = R.exponent; R.r_squared = R.exponent;
    R.exponent(idx) = D.exponent; R.offset(idx) = D.offset;
    R.freqs = D.freqs; R.psd = D.psd;
    [kn, r2] = local_fit_details(D, A, args);
    if ~isempty(r2), R.r_squared(idx) = r2; end
    if ~isempty(kn)
        fk = kn(:) .^ (1 ./ D.exponent(:));            % knee frequency: P halves its plateau there
        % a knee outside the fitted frequencies is not identified by the fit
        out = ~(kn(:) > 0) | ~isfinite(fk) | fk < D.freqs(1) | fk > D.freqs(end);
        if any(out)
            fprintf('[ascent] knee outside %g-%g Hz (not identified) for %d of %d contacts: knee_hz and timescale_ms NaN\n', ...
                D.freqs(1), D.freqs(end), nnz(out), numel(fk));
        end
        fk(out) = NaN;
        R.knee_hz(idx) = fk;
        R.timescale_ms(idx) = 1000 ./ (2 * pi * fk);
    end
    R.value = R.exponent;
    R.unit = 'aperiodic exponent';
else
    v = A.data;
    if isstruct(v), error('ieeglab_ascent:output', 'Unexpected output of ASCENT for %s.', measure); end
    R.value(idx) = v(:, 1);
    R.unit = measure;
end
if ~isfield(EEG, 'ieeglab') || ~isstruct(EEG.ieeglab), EEG.ieeglab = struct(); end
if ~isfield(EEG.ieeglab, 'ascent') || ~isstruct(EEG.ieeglab.ascent), EEG.ieeglab.ascent = struct(); end
EEG.ieeglab.ascent.(measure) = R;
end

function v = ieeglab_ascent_version()
% Version from eegplugin_ascent.m (vers = 'x.y'), '' when ASCENT is not on the path.
v = '';
f = which('eegplugin_ascent');
if isempty(f) || ~exist('ascent_compute', 'file'), return; end
t = regexp(fileread(f), 'vers\s*=\s*''([\d.]+)''', 'tokens', 'once');
if ~isempty(t), v = t{1}; else, v = '0'; end
end

function tf = local_older(v, ref)
a = str2double(strsplit(v, '.')); b = str2double(strsplit(ref, '.'));
n = max(numel(a), numel(b)); a(end+1:n) = 0; b(end+1:n) = 0;
d = find(a ~= b, 1);
tf = ~isempty(d) && a(d) < b(d);
end

function tf = local_has_pool()
% ASCENT's parallel option opens a pool when none is open; use it only when
% one is already open or the toolbox is licensed.
tf = false;
try
    tf = ~isempty(ver('parallel')) && license('test', 'Distrib_Computing_Toolbox');
catch
end
end

function [knee, r2] = local_fit_details(D, A, args)
% ASCENT keeps the exponent and offset; the knee and the fit quality are
% recomputed with its own fit (compute_AperiodicFit, same options) on its PSD.
knee = []; r2 = [];
if ~exist('compute_AperiodicFit', 'file'), return; end
P = A.params;
o = {};
map = {'aperiodicMode', 'AperiodicMode'; 'maxPeaks', 'MaxPeaks'; 'minPeakHeight', 'MinPeakHeight'; ...
       'peakThreshold', 'PeakThreshold'; 'peakWidthLimits', 'PeakWidthLimits'; 'fitFreqRange', 'FreqRange'};
for i = 1:size(map, 1)
    if isfield(P, map{i, 1}) && ~isempty(P.(map{i, 1})), o = [o {map{i, 2}, P.(map{i, 1})}]; end %#ok<AGROW>
end
if ~any(strcmp(o(1:2:end), 'FreqRange'))
    k = find(strcmpi(args(1:2:end), 'freqrange'), 1, 'last');
    if ~isempty(k), o = [o {'FreqRange', args{2 * k}}]; end
end
try
    [ex, ~, info] = compute_AperiodicFit(D.freqs, D.psd, o{:}, 'Parallel', false, 'Progress', false);
catch ME
    warning('ieeglab_ascent:fitDetails', 'Knee and fit quality not available (%s).', ME.message);
    return
end
if max(abs(ex(:) - D.exponent(:)), [], 'omitnan') > 1e-6
    warning('ieeglab_ascent:refit', 'The refit for the knee differs from ASCENT''s exponent (max %.2g).', ...
        max(abs(ex(:) - D.exponent(:))));
end
if isfield(info, 'r_squared'), r2 = local_num(info.r_squared); end
if isfield(info, 'knee') && strcmpi(local_mode(P, args), 'knee')
    knee = cellfun(@(k) local_pick(k, 2), info.knee);
end
end

function m = local_mode(P, args)
m = 'fixed';
if isfield(P, 'aperiodicMode') && ~isempty(P.aperiodicMode), m = P.aperiodicMode; return; end
k = find(strcmpi(args(1:2:end), 'aperiodicmode'), 1, 'last');
if ~isempty(k), m = args{2 * k}; end
end

function v = local_num(c)
if iscell(c), v = cellfun(@(x) local_pick(x, 1), c); else, v = double(c(:)); end
end

function x = local_pick(v, i)
if numel(v) >= i, x = double(v(i)); else, x = NaN; end
end
