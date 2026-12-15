function R = ieeglab_bpc(EEG, channel, varargin)
% ieeglab_bpc() - Basis profile curves (Miller et al., 2021): the few response
%                 shapes that stimulation of different sites evokes at one
%                 recording channel, and which sites evoke each. Compute only.
%
% Usage:
%   R = ieeglab_bpc(EEG, 'RA3')
%   R = ieeglab_bpc(EEG, 'RA3', 'window', [50 1000], 'q_start', 10)
%
% Inputs:
%   EEG      epoched stimulation (CCEP) data, one epoch per pulse.
%   channel  the recording channel: a label or an index.
%
% Options (name/value):
%   'window'     [start end] ms after the pulse. Default [15 1000], as the
%                authors' code (the paper's example used 50-2000 ms); cut to
%                the end of the epochs. As in their code, the samples nearest to
%                the two limits are left out.
%   'baseline'   [start end] ms: each trial's mean over it is subtracted first,
%                as the authors' code (limits left out). Default [-500 -50]; [] = none (data
%                already baseline-corrected stay as they are).
%   'q_start'    number of components to start the factorization with.
%                Default 9, as the authors' notebook, or the number of sites
%                if fewer.
%   'overlap'    how the components overlap, from the rows of H (unit norm):
%                'sum' (default, the authors' code) sums the upper off-diagonal
%                of H H'; 'max' (the rule written in the paper) takes its
%                largest element. The sum cannot exceed 1 with 2 components,
%                so 'sum' never gives fewer than 2 curves (with 3 sites or more),
%                even when every site evokes the same shape: the function
%                warns when its 2 curves overlap, and 'max' can give 1.
%   'z_max'      the components are reduced until the overlap is at most
%                this. Default 1 for 'sum', 0.5 for 'max'.
%   'n_runs'     random starts of each factorization; the lowest error is
%                kept. Default 20, as the authors' code.
%   'tol'        convergence: relative change of the error below this.
%                Default 1e-6, ten times smaller than in the authors' code:
%                with theirs the factorization can stop early enough for a site
%                at the border of two clusters to change cluster with the seed.
%                'max_iter' default 10000.
%   'min_trials' sites with fewer usable trials are left out. Default 5. With 2
%                trials a site's own t-value only measures whether the two have
%                the same amplitude, and can dominate the matrix.
%   'seed'       random seed of the starts. Default 2021.
%   'verbose'    default true.
%
% Method (Miller et al., 2021). V holds the single trials at the channel in the
% window (time x trials), each labelled by its stimulation site; trials in which
% the channel itself was stimulated are left out. Each trial, scaled to unit
% norm, is projected on every other trial: P(k,l) = sum_t V_k(t) V_l(t) / |V_k|.
% For each pair of sites n, m, the projections between their trials (k ~= l)
% give a t-value (mean over standard error); negative t-values are set to 0
% and the matrix is scaled to a maximum of 1 (the significance matrix X).
% Non-negative matrix factorization X ~ W H (multiplicative updates, rows of H
% of unit norm) is run from several random starts, and the number of
% components Q is reduced by one until the rows of H overlap no more than
% z_max (the sum of the off-diagonal of H H' at most 1, as the authors' code;
% the paper writes its largest element below 0.5).
% Each site goes to the component with its largest weight in H, if that weight
% exceeds 1 / (2 sqrt(N)) for N sites. For each cluster, the basis profile
% curve B is the first principal direction of its trials (linear kernel PCA,
% computed here as the first left singular vector of V), of unit norm, its
% sign set so that the trials project positively. Each trial of the cluster is
% then V_k = alpha_k B + e_k: projection weight alpha_k = B' V_k, noise
% |e_k|, signal-to-noise alpha_k / |e_k|, explained variance 1 - |e_k|^2/|V_k|^2.
%
% Output R:
%   channel, times (ms), sites (N x 1 string), n_trials (per site)
%   X                significance matrix (N x N), W (N x Q), H (Q x N),
%                    error (|X - WH|^2), overlap (of the rows of H: their sum or
%                    largest element, see 'overlap')
%   site_cluster     N x 1, the cluster of each site (0 = none)
%   B                time x Q basis profile curves (unit norm)
%   trials           table: epoch, site, cluster, alpha, noise, snr, explained
%   per_site         table: site, cluster, n_trials, alpha, snr, explained
%                    (means over the site's trials), p (one-sample t-test of
%                    the trials' signal-to-noise against 0), residual_corr (mean
%                    correlation between the residuals of its trials: structure
%                    the curve leaves)
%
% Reference:
%   Miller, K. J., Muller, K.-R., & Hermes, D. (2021). Basis profile curve
%   identification to understand electrical stimulation effects in human
%   brain networks. PLOS Computational Biology, 17(9), e1008710.
%   https://doi.org/10.1371/journal.pcbi.1008710
%
% Cedric Cannard, iEEGLAB, 2026

whole = @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x >= 1 && x == round(x);
pos = @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0;
pair = @(x) isnumeric(x) && numel(x) == 2 && all(isfinite(x)) && x(2) > x(1);
p = inputParser;
p.FunctionName = 'ieeglab_bpc';
p.addParameter('window', [15 1000], pair);
p.addParameter('baseline', [-500 -50], @(x) isempty(x) || pair(x));
p.addParameter('overlap', 'sum', @(x) any(strcmpi(x, {'sum', 'max'})));
p.addParameter('q_start', [], @(x) isempty(x) || whole(x));
p.addParameter('z_max', [], @(x) isempty(x) || pos(x));
p.addParameter('n_runs', 20, whole);
p.addParameter('tol', 1e-6, pos);
p.addParameter('max_iter', 10000, whole);
p.addParameter('min_trials', 5, @(x) whole(x) && x >= 2);
p.addParameter('seed', 2021);
p.addParameter('verbose', true);
p.parse(varargin{:});
o = p.Results;
if isempty(o.z_max), o.z_max = 1; if strcmpi(o.overlap, 'max'), o.z_max = 0.5; end; end

if EEG.trials < 2, error('ieeglab_bpc:needsEpochs', 'Basis profile curves need epoched stimulation data.'); end
[mode, info] = ieeglab_detect_mode(EEG);
if ~strcmp(mode, 'ccep')
    error('ieeglab_bpc:needsCCEP', 'Basis profile curves group trials by stimulation site: these data are not stimulation data.');
end
labels = {EEG.chanlocs.labels};
if ischar(channel) || isstring(channel)
    c = find(strcmpi(labels, char(channel)), 1);
    if isempty(c), error('ieeglab_bpc:channel', 'No channel "%s".', char(channel)); end
else
    c = channel;
    if ~(isscalar(c) && c >= 1 && c <= numel(labels) && c == round(c))
        error('ieeglab_bpc:channel', 'Give the channel as a label or an index from 1 to %d.', numel(labels));
    end
end
times = double(EEG.times(:));
% One thread: the matrices are small, and on a busy computer the synchronization
% of MATLAB's threads can take far longer than the products.
nThreads = maxNumCompThreads(1);
restoreThreads = onCleanup(@() maxNumCompThreads(nThreads));

win = o.window;
if win(1) >= times(end), error('ieeglab_bpc:window', 'The window starts at %g ms, after the end of the epochs (%g ms).', win(1), times(end)); end
[~, i1] = min(abs(times - win(1))); [~, i2] = min(abs(times - win(2)));
win(2) = min(win(2), times(end));                           % cut to the end of the epochs
tIdx = (i1 + 1:i2 - 1)';                                    % the authors' bpcVoltage
if numel(tIdx) < 3, error('ieeglab_bpc:window', 'The window %s ms holds fewer than 3 samples.', mat2str(win)); end

% ---------------- trials at the channel, by site ----------------
[sites, stimIdx] = ieeglab_epoch_sites(EEG);
V = reshape(double(EEG.data(c, tIdx, :)), numel(tIdx), []);  % (T x K)
if ~isempty(o.baseline)
    bIdx = times > o.baseline(1) & times < o.baseline(2);
    if ~any(bIdx), error('ieeglab_bpc:baseline', 'No sample in the baseline %s ms.', mat2str(o.baseline)); end
    V = V - mean(reshape(double(EEG.data(c, bIdx, :)), nnz(bIdx), []), 1, 'omitnan');
end
isPair = ismember(sites, ieeglab_canonical_site(cellstr(info.pair_types), EEG.chanlocs));   % not rest or task epochs
use = isPair & ~cellfun(@(s) any(s == c), stimIdx) & all(isfinite(V), 1) & vecnorm(V) > 0;
[u, ~, g] = unique(sites(use));
cnt = accumarray(g(:), 1);
okSite = cnt >= o.min_trials;
ep = find(use);
keepT = okSite(g);
ep = ep(keepT);
newIdx = cumsum(okSite(:));
g = newIdx(g(keepT));                                       % site of each kept trial, 1..N
keptSites = u(okSite(:)');
N = numel(keptSites);
if N < 2, error('ieeglab_bpc:fewSites', 'Fewer than 2 stimulation sites with %d usable trials at %s.', o.min_trials, labels{c}); end
V = V(:, ep);
K = numel(ep);

% ---------------- significance matrix ----------------
Vn = V ./ vecnorm(V);                                       % unit-norm trials
P = Vn.' * V;                                               % (K x K): P(k,l) = trial k (unit) projected on trial l
G = sparse(1:K, g, 1, K, N);                                % trial-to-site indicator
off = ~eye(K);
S1 = full(G.' * (P .* off) * G);                            % sums of the projections, k ~= l
S2 = full(G.' * (P.^2 .* off) * G);                         % sums of squares
Cn = full(G.' * double(off) * G);                           % counts
mu = S1 ./ Cn;
sd = sqrt(max(S2 - Cn .* mu.^2, 0) ./ (Cn - 1));
X = mu ./ (sd ./ sqrt(Cn));
X(~isfinite(X)) = 0;
X(X < 0) = 0;
if max(X(:)) <= 0
    error('ieeglab_bpc:noStructure', 'No pair of sites gives consistent responses at %s (every t-value is 0 or negative).', labels{c});
end
X = X / max(X(:));

% ---------------- NNMF, reducing the number of components ----------------
rs = RandStream('mt19937ar', 'Seed', o.seed);                % local: the global random stream is left alone
if isempty(o.q_start), o.q_start = min(9, N); end
Q = max(1, min(o.q_start, N));
while true
    [W, H, best] = local_nnmf(X, Q, o.tol, o.max_iter, o.n_runs, rs);
    HH = H * H.';
    up = HH(triu(true(Q), 1));
    if strcmpi(o.overlap, 'sum'), z = sum(up); else, z = max([up; 0]); end
    if z <= o.z_max || Q == 1, break; end
    Q = Q - 1;
end

clear restoreThreads

% winner-take-all over components, then the threshold 1/(2 sqrt(N))
[hmax, qmax] = max(H, [], 1);
siteCl = qmax(:) .* (hmax(:) > 1 / (2 * sqrt(N)));
got = unique(siteCl(siteCl > 0));                           % components that no site goes to are no curves
if numel(got) < Q
    [~, siteCl] = ismember(siteCl, got);
    W = W(:, got); H = H(got, :); Q = numel(got);
    HH = H * H.'; up = HH(triu(true(Q), 1));                % overlap of the curves kept
    if strcmpi(o.overlap, 'sum'), z = sum(up); else, z = max([up; 0]); end
end
if Q == 2 && strcmpi(o.overlap, 'sum') && z > 0.5
    warning('ieeglab_bpc:alike', ['The 2 curves at %s overlap (%.2f): the sites may evoke one response shape. The sum rule ' ...
        'cannot give fewer than 2 curves; ''overlap'', ''max'' can.'], labels{c}, z);
end

% ---------------- curves and projections ----------------
T = numel(tIdx);
B = nan(T, Q);
cl = siteCl(g);                                             % cluster of each trial
alpha = nan(K, 1); noise = nan(K, 1);
for q = 1:Q
    kq = find(cl == q);
    if isempty(kq), continue; end
    [U, ~, ~] = svd(V(:, kq), 'econ');                      % first principal direction (kernel PCA)
    b = U(:, 1);
    a = b.' * V(:, kq);
    if sum(a) < 0, b = -b; a = -a; end
    B(:, q) = b;
    alpha(kq) = a(:);
    noise(kq) = vecnorm(V(:, kq) - b * a).';
end
energy = vecnorm(V).'.^2;
snr = alpha ./ noise;
expl = 1 - noise.^2 ./ energy;

trials = table(ep(:), keptSites(g)', cl, alpha, noise, snr, expl, ...
    'VariableNames', {'epoch', 'site', 'cluster', 'alpha', 'noise', 'snr', 'explained'});
nT = accumarray(g, 1, [N 1]);
mA = accumarray(g, alpha, [N 1], @mean, NaN);
mS = accumarray(g, snr, [N 1], @mean, NaN);
mE = accumarray(g, expl, [N 1], @mean, NaN);
pS = nan(N, 1);
for n = 1:N                                                 % one-sample t-test of alpha/noise, as the authors' code
    x = snr(g == n);
    if siteCl(n) > 0 && numel(x) >= 2
        tval = mean(x) / (std(x) / sqrt(numel(x)));
        pS(n) = 2 * local_tcdf(-abs(tval), numel(x) - 1);
    end
end
rc = nan(N, 1);
for n = 1:N
    kn = find(g == n);
    if siteCl(n) == 0 || numel(kn) < 2, continue; end
    E = V(:, kn) - B(:, siteCl(n)) * alpha(kn).';
    Cc = corrcoef(E);
    rc(n) = mean(Cc(~eye(numel(kn))));
end
perSite = table(keptSites(:), siteCl, nT, mA, mS, pS, mE, rc, ...
    'VariableNames', {'site', 'cluster', 'n_trials', 'alpha', 'snr', 'p', 'explained', 'residual_corr'});

R = struct('channel', labels{c}, 'times', times(tIdx).', 'window', win, 'sites', keptSites(:), ...
    'n_trials', nT, 'X', X, 'W', W, 'H', H, 'error', best, 'overlap', z, ...
    'site_cluster', siteCl, 'B', B, 'trials', trials, 'per_site', perSite);
if o.verbose
    fprintf('[bpc] %s: %d trials from %d sites, window %s ms: %d basis profile curves; %d of %d sites assigned.\n', ...
        labels{c}, K, N, mat2str(win), Q, nnz(siteCl), N);
    fprintf(['[bpc] Please cite: Miller, K. J., Muller, K.-R., & Hermes, D. (2021). Basis profile curve identification\n' ...
             '      to understand electrical stimulation effects in human brain networks. PLOS Comput Biol, 17(9), e1008710.\n']);
end
end

function p = local_tcdf(t, df)
% Student t cumulative distribution (no toolbox), for t <= 0
p = 0.5 * betainc(df ./ (df + t.^2), df / 2, 0.5);
end

function [Wb, Hb, best] = local_nnmf(X, Q, tol, maxIter, nRuns, rs)
% X ~ W H from nRuns random starts, the one of lowest error: multiplicative
% updates (Lee & Seung), rows of H of unit norm, as in Miller et al. (2021).
% The starts run together, one page each; a start stops when its error changes by less than tol.
[N, M] = size(X);
W = rand(rs, N, Q, nRuns); H = rand(rs, Q, M, nRuns);
err = inf(1, 1, nRuns);
best = Inf; Wb = W(:, :, 1); Hb = H(:, :, 1);
for it = 1:maxIter
    Wt = pagetranspose(W);
    H = H .* pagemtimes(Wt, X) ./ max(pagemtimes(pagemtimes(Wt, W), H), realmin);
    s = sqrt(sum(H.^2, 2)); s(s == 0) = 1;                  % (Q x 1 x runs)
    H = H ./ s; W = W .* pagetranspose(s);
    Ht = pagetranspose(H);
    W = W .* pagemtimes(X, Ht) ./ max(pagemtimes(W, pagemtimes(H, Ht)), realmin);
    e = sum((X - pagemtimes(W, H)).^2, [1 2]);
    done = abs(err - e) ./ max(e, realmin) < tol | it == maxIter;
    if any(done)
        ed = e; ed(~done) = Inf;
        [e1, r] = min(ed(:));
        if e1 < best, best = e1; Wb = W(:, :, r); Hb = H(:, :, r); end
        W = W(:, :, ~done); H = H(:, :, ~done); e = e(~done);
        if isempty(e), break; end
    end
    err = reshape(e, 1, 1, []);
end
end
