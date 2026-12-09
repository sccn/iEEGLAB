function S = tfce_schemes_ds004696(dsDir, outDir, schemes, sub, opt)
% tfce_schemes_ds004696() - Which site-contact pairs of a ds004696 participant
%       respond, with each re-referencing scheme, when CRP's response duration
%       is replaced by threshold-free cluster enhancement (TFCE) along time,
%       with exact sign-flip tests over the trials. Pairs are those of the
%       paper (the limbic family), so that only the test along time changes.
%
% Usage:
%   S = tfce_schemes_ds004696(dsDir, 'C:\data\ref_compare_sub02')
%   S = tfce_schemes_ds004696(dsDir, outDir, {'car', 'hapwave'}, 'sub-05')
%
% dsDir    the ds004696 BIDS folder (for the published CRP)
% outDir   the folder of compare_references_ds004696: preprocessed.mat, its
%          ica_decomposition.mat and pairs_<scheme>.tsv are read. Writes
%          tfce_<scheme>.tsv (site, channel, n_trials, n_draws, tfce_max, p,
%          p_adj, significant, p_adj_by, significant_by, onset_ms, peak_ms,
%          sign) and tfce_summary.json.
%          A scheme whose table exists is not run again.
% schemes  default: the six of compare_references_ds004696
% sub      default 'sub-02'
% opt      .max_exact (8192: every sign pattern when 2^(K-1) is at most this),
%          .n_perm (5000 random draws otherwise), .window ([15 1000] ms),
%          .baseline ([-500 -50] ms), .bin_ms (4), .E (0.5), .H (2), .dh (0.2),
%          .alpha (0.05), .seed (2026), .block_rows (20000)
%
% Method. Pairs: those of ds004696_published (stimulated contacts left out).
% Each trial, minus its median over the baseline, is averaged in bins of about
% 4 ms over the window. At each bin, a one-sample t over the trials of the site;
% TFCE (Smith & Nichols, 2009) along time, for the positive and the negative
% part separately: the sum over thresholds h of extent^E x h^H x dh, the extent
% being the number of consecutive bins above h. Null of a pair: the largest
% |TFCE| over its bins when the signs of the site's trials are flipped. With K
% trials there are 2^(K-1) distinct patterns up to a global sign (which leaves
% |TFCE| unchanged); all of them are used when they are at most max_exact (the
% test is then exact and its smallest p is 2/2^K), otherwise n_perm random ones
% and the data. p of a pair: the share of patterns whose maximum reaches the
% pair's largest |TFCE|; it is corrected over time, and across pairs with the
% Benjamini-Hochberg adjustment (significant), iEEGLAB's default for CRP's
% permutation p; the Benjamini-Yekutieli adjustment the paper applies to its
% parametric CRP p is given too (significant_by), but with exact p it decides
% all or nothing: with 8 to 10 trials p cannot fall below 1/128 to 1/512, and
% BY accepts such a p only when about m x sum(1/i) x p / 0.05 pairs reach it
% (sub-01: 70 of 157), so one scheme can find 0 pairs and the next 95. onset_ms
% is the first bin whose own p (against the same null) is at most the largest p
% that BH accepts. t uses the sign-flip invariance sum((s x)^2) = sum(x^2),
% exact in double precision.
% Why per pair and not a maximum over the participant: with about 10 trials a
% site's smallest attainable p is about 0.002, so no family-wise correction over
% 50 sites can reach 0.05, and patterns that flip one trial of a strong response
% keep most of it, which puts the participant's strongest responses in a
% participant-wide null.
%
% References:
%   Benjamini, Y., & Hochberg, Y. (1995). Controlling the false discovery rate:
%     A practical and powerful approach to multiple testing. Journal of the
%     Royal Statistical Society: Series B, 57(1), 289-300.
%   Benjamini, Y., & Yekutieli, D. (2001). The control of the false discovery
%     rate in multiple testing under dependency. The Annals of Statistics,
%     29(4), 1165-1188.
%   Smith, S. M., & Nichols, T. E. (2009). Threshold-free cluster enhancement:
%     Addressing problems of smoothing, threshold dependence and localisation
%     in cluster inference. NeuroImage, 44(1), 83-98.
%
% Cedric Cannard, iEEGLAB, 2026

t00 = tic;
allSchemes = {'none', 'car', 'hapwave', 'carla', 'ica', 'ica_fieldtrip'};
if nargin < 3 || isempty(schemes), schemes = allSchemes; end
if nargin < 4 || isempty(sub), sub = 'sub-02'; end
if nargin < 5, opt = struct(); end
def = struct('max_exact', 8192, 'n_perm', 5000, 'window', [15 1000], 'baseline', [-500 -50], 'bin_ms', 4, ...
    'E', 0.5, 'H', 2, 'dh', 0.2, 'alpha', 0.05, 'seed', 2026, 'block_rows', 20000);
for f = fieldnames(def)', if ~isfield(opt, f{1}), opt.(f{1}) = def.(f{1}); end, end
schemes = cellstr(schemes);
stem = [sub '_ses-ieeg01_task-ccep_run-01'];
fprintf('%s TFCE\n', sub);

L = load(fullfile(outDir, 'preprocessed.mat'), 'EEG'); EEG0 = L.EEG; clear L
[sites, stimIdx] = ieeglab_epoch_sites(EEG0);
labels = string({EEG0.chanlocs.labels});
pub = ds004696_published(load(fullfile(dsDir, 'derivatives', 'stats', sub, [stem '_crp.mat'])));
pk = split(pub.key, "|", 2);                                        % site, contact
uSites = unique(pk(:, 1), 'stable');
uSites = uSites(ismember(uSites, sites));
fDec = fullfile(outDir, 'ica_decomposition.mat');

for s = 1:numel(schemes)
    sc = schemes{s};
    fT = fullfile(outDir, ['tfce_' sc '.tsv']);
    if isfile(fT), fprintf('%s: done before\n', sc); continue; end
    t0 = tic;
    switch sc
        case 'none',    EEG = EEG0;
        case 'car',     [~, EEG] = evalc('pop_ieeglab_reref(EEG0, ''method'', ''car'')');
        case 'hapwave', [~, EEG] = evalc('pop_ieeglab_reref(EEG0, ''method'', ''varsubset'', ''fraction'', 0.2)');
        case 'carla',   [~, EEG] = evalc('pop_ieeglab_reref(EEG0, ''method'', ''carla'')');
        case {'ica', 'ica_fieldtrip'}
            Ld = load(fDec, 'info');
            if ~isfield(Ld.info, 'fit_highpass') || Ld.info.fit_highpass ~= 1
                error('tfce:decomposition', '%s was fitted without the 1 Hz high-pass.', fDec);
            end
            o = struct('weights', local_if(strcmp(sc, 'ica'), 'normalized', 'fieldtrip'), 'decomposition', Ld.info); %#ok<NASGU>
            [~, EEG] = evalc('ieeglab_icaref(EEG0, o)'); clear Ld
    end
    if ~isequal(string({EEG.chanlocs.labels}), labels), error('tfce:channels', '%s changed the channels.', sc); end

    % bins of the window, and the baseline samples
    tb = EEG.times >= opt.baseline(1) & EEG.times <= opt.baseline(2);
    w = find(EEG.times >= opt.window(1) & EEG.times <= opt.window(2));
    bw = max(1, round(opt.bin_ms / 1000 * EEG.srate));
    nB = floor(numel(w) / bw); w = w(1:nB * bw);
    binMs = mean(reshape(EEG.times(w), bw, nB), 1);

    % per site: the family's contacts, observed signed TFCE and each contact's null
    rng(opt.seed, 'twister');
    rows = cell(numel(uSites), 1); pBin = cell(numel(uSites), 1);
    for g = 1:numel(uSites)
        tr = find(sites == uSites(g)); K = numel(tr);
        c = find(ismember(labels, pk(pk(:, 1) == uSites(g), 2)));
        c = setdiff(c, unique(vertcat(stimIdx{tr})));
        if isempty(c) || K < 2, continue; end
        X = double(EEG.data(c, :, tr));
        X = X(:, w, :) - median(X(:, tb, :), 2, 'omitnan');                 % contacts x samples x trials
        X = reshape(mean(reshape(X, numel(c), bw, nB, K), 2), numel(c), nB, K);   % contacts x bins x trials
        if K - 1 <= log2(opt.max_exact)                                      % every pattern, trial 1 kept
            Sg = [ones(2 ^ (K - 1), 1), 1 - 2 * (dec2bin(0:2 ^ (K - 1) - 1, K - 1) == '1')];
        else                                                                 % draw 1: the data as they are
            Sg = [ones(1, K); 2 * (rand(opt.n_perm - 1, K) > 0.5) - 1];
        end
        [T, nullC] = local_site(X, Sg, opt);
        A = abs(T); n = numel(c);
        pB = zeros(n, nB);
        for i = 1:n, pB(i, :) = mean(nullC(:, i) >= A(i, :), 1); end        % corrected over this pair's bins
        [am, ip] = max(A, [], 2);
        rows{g} = table(repmat(uSites(g), n, 1), labels(c)', repmat(K, n, 1), repmat(size(Sg, 1), n, 1), am, ...
            min(pB, [], 2), binMs(ip)', sign(T(sub2ind(size(T), (1:n)', ip))), ...
            'VariableNames', {'site', 'channel', 'n_trials', 'n_draws', 'tfce_max', 'p', 'peak_ms', 'sign'});
        pBin{g} = pB;
    end
    R = vertcat(rows{:}); pB = vertcat(pBin{:});
    R.p_adj = local_fdr(R.p, false); R.significant = double(R.p_adj < opt.alpha);
    R.p_adj_by = local_fdr(R.p, true); R.significant_by = double(R.p_adj_by < opt.alpha);
    R.onset_ms = nan(height(R), 1);
    if any(R.significant)
        pStar = max(R.p(R.significant == 1));
        for i = find(R.significant)', R.onset_ms(i) = binMs(find(pB(i, :) <= pStar, 1)); end
    end
    R.scheme = repmat(string(sc), height(R), 1);
    R = R(:, {'site', 'channel', 'n_trials', 'n_draws', 'tfce_max', 'p', 'p_adj', 'significant', ...
        'p_adj_by', 'significant_by', 'onset_ms', ...
        'peak_ms', 'sign', 'scheme'});
    writetable(R, fT, 'FileType', 'text', 'Delimiter', '\t');
    fprintf('%s: %d of %d pairs respond (BH %.2f; %d with BY; %d of %d published pairs tested), %.0f s\n', sc, ...
        nnz(R.significant), height(R), opt.alpha, nnz(R.significant_by), height(R), numel(pub.key), toc(t0));
    clear EEG
end

% ---------------- summary: every table present ----------------
done = allSchemes(cellfun(@(x) isfile(fullfile(outDir, ['tfce_' x '.tsv'])), allSchemes));
S = struct([]);
for s = 1:numel(done)
    R = readtable(fullfile(outDir, ['tfce_' done{s} '.tsv']), 'FileType', 'text', 'Delimiter', '\t', 'TextType', 'string');
    key = R.site + "|" + R.channel;
    [~, j] = ismember(key, pub.key);
    a = R.significant == 1; b = pub.significant(j) == 1;
    x = struct('scheme', done{s}, 'pairs_tested', height(R), 'pairs_significant', nnz(a), ...
        'pairs_significant_by', nnz(R.significant_by == 1), ...
        'published_significant', nnz(b), 'same_decision_pct', 100 * mean(a == b), ...
        'significant_both', nnz(a & b), 'significant_only_tfce', nnz(a & ~b), 'significant_only_published', nnz(~a & b), ...
        'onset_median_ms', median(R.onset_ms(a), 'omitnan'), 'pairs_exact', nnz(R.n_draws == 2 .^ (R.n_trials - 1)), ...
        'crp_pairs', NaN, 'crp_significant', NaN, 'same_as_crp_pct', NaN);
    fC = fullfile(outDir, ['pairs_' done{s} '.tsv']);
    if isfile(fC)                    % the scheme's own CRP decision, as compare_references reports it
        C = readtable(fC, 'FileType', 'text', 'Delimiter', '\t', 'TextType', 'string');
        [inC, k] = ismember(key, string(C.site) + "|" + string(C.channel));
        ok = inC; ok(inC) = ~isnan(C.significant(k(inC)));
        cs = C.significant(k(ok)) == 1;
        x.crp_pairs = nnz(ok); x.crp_significant = nnz(cs);
        x.same_as_crp_pct = 100 * mean(a(ok) == cs);
    end
    S = [S, x]; %#ok<AGROW>
end
info = struct('max_exact', opt.max_exact, 'n_perm', opt.n_perm, 'window_ms', opt.window, 'baseline_ms', opt.baseline, ...
    'bin_ms', opt.bin_ms, 'E', opt.E, 'H', opt.H, 'dh', opt.dh, 'alpha', opt.alpha, 'seed', opt.seed, ...
    'published_pairs', numel(pub.key), 'schemes', S);
fid = fopen(fullfile(outDir, 'tfce_summary.json'), 'w'); fprintf(fid, '%s', jsonencode(info, 'PrettyPrint', true)); fclose(fid);
if ~isempty(S), disp(struct2table(S)); end
fprintf('Done in %.0f min.\n', toc(t00) / 60);
end

function [T, nullC] = local_site(X, Sg, opt)
% X: contacts x bins x trials. Sg: draws x trials (+-1), draw 1 all ones.
% T: signed TFCE of the data (contacts x bins); nullC: per draw and contact, the
% largest |TFCE| over bins (draws x contacts).
[C, B, K] = size(X);
Xm = reshape(permute(X, [3 1 2]), K, C * B);        % trials x (contacts, bins), contacts fastest
Q = sum(Xm .^ 2, 1);                                % invariant under sign flips
J = size(Sg, 1); nullC = zeros(J, C); T = [];
nb = max(1, floor(opt.block_rows / C));
for j0 = 1:nb:J
    jj = j0:min(J, j0 + nb - 1);
    M = (Sg(jj, :) * Xm) / K;                       % permuted means, draws x (contacts, bins)
    v = (Q - K * M .^ 2) / (K - 1);
    t = M ./ sqrt(max(v, 0) / K); t(~isfinite(t)) = 0;
    t = reshape(t, numel(jj) * C, B);               % rows: (draw, contact), draw fastest
    tf = local_tfce(max(t, 0), opt) - local_tfce(max(-t, 0), opt);
    nullC(jj, :) = max(reshape(abs(tf), numel(jj), C, B), [], 3);
    if j0 == 1, T = reshape(tf(1:numel(jj):end, :), C, B); end   % draw 1, every contact
end
end

function q = local_fdr(p, by)
% Benjamini-Hochberg adjusted p; Benjamini-Yekutieli when by (the authors'
% fdr_bh(p, alpha, 'dep'))
m = numel(p); q = p;
if m == 0, return; end
[ps, o] = sort(p(:));
a = ps * m ./ (1:m)';
if by, a = a * sum(1 ./ (1:m)); end
q(o) = min(1, flipud(cummin(flipud(a))));
end

function s = local_tfce(t, opt)
% TFCE along dimension 2 of nonnegative t (rows independent): sum over h of
% extent(h)^E h^H dh, extent = length of the run of bins above h holding the bin
% Rows sorted by their maximum, so that each threshold works on the rows that
% reach it only (a prefix that shrinks as h rises)
[rmax, o] = sort(max(t, [], 2), 'descend');
t = t(o, :); s = zeros(size(t));
for h = opt.dh:opt.dh:rmax(1)
    n = find(rmax >= h, 1, 'last');
    m = t(1:n, :) >= h;
    c = cumsum(m, 2); f = c - cummax(c .* ~m, 2);                       % run length up to here
    mb = fliplr(m); cb = cumsum(mb, 2); b = fliplr(cb - cummax(cb .* ~mb, 2));   % and from here on
    s(1:n, :) = s(1:n, :) + max(f + b - 1, 0) .^ opt.E * (h ^ opt.H * opt.dh);   % 0 outside the runs
end
s(o, :) = s;
end

function s = local_if(c, a, b)
if c, s = a; else, s = b; end
end
