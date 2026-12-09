function pub = ds004696_published(P)
% ds004696_published() - The published CRP decisions of a ds004696 participant
%       (Ojeda Valencia et al., 2023), as the paper makes them.
%
% Usage:
%   pub = ds004696_published(load('<sub>_ses-ieeg01_task-ccep_run-01_crp.mat'))
%
% Every pair of the published CRP whose recording contact and stimulated site
% (either of its contacts) lie in the paper's limbic areas, as the authors'
% figure scripts select them (HAPwave, pcc_fig4_sigCCEPs.m: area codes of the
% hippocampus, amygdala, anterior and posterior cingulate, both hemispheres).
% The other pairs of the derivative file (sub-02: site ROP1-ROP2 and contact
% ROP1, 45 pairs) are not part of the paper's results and are left out. The
% decision: p at tau_R, Benjamini-Yekutieli adjustment over these pairs (the
% authors' fdr_bh(p, 0.05, 'dep')), below 0.05.
%
% Output pub: key ("site|contact", the site in iEEGLAB's canonical form), p,
% p_adj, significant (1/0), tR_ms; n_outside, the pairs left out.
%
% Cedric Cannard, iEEGLAB, 2026

codes = [12123 53 54 12108 12109 12110 12106 12107 59 11123 17 18 11108 11109 11110 11106 11107 10];
chanIn = ismember(P.channel_areas(:), codes);
key = strings(0, 1); p = []; tR = []; nOut = 0;
for s = 1:numel(P.average_ccep_names)
    cs = ieeglab_canonical_site(P.average_ccep_names(s), P.channel_names);
    siteIn = any(ismember(P.average_ccep_areas(s, :), codes));
    for ch = 1:size(P.crp_out, 1)
        Q = P.crp_out(ch, s);
        if isempty(Q.crp_parms) || ~isfield(Q.crp_projs, 'p_value_tR'), continue; end
        if ~(siteIn && chanIn(ch)), nOut = nOut + 1; continue; end
        key(end + 1, 1) = cs(1) + "|" + string(P.channel_names{ch}); %#ok<AGROW>
        p(end + 1, 1) = Q.crp_projs.p_value_tR; %#ok<AGROW>
        tR(end + 1, 1) = Q.crp_parms.tR * 1000; %#ok<AGROW>
    end
end
m = numel(p); [ps, o] = sort(p);
q = ps * m * sum(1 ./ (1:m)) ./ (1:m)';
q = min(1, flipud(cummin(flipud(q))));
padj = zeros(m, 1); padj(o) = q;
pub = struct('key', key, 'p', p, 'p_adj', padj, 'significant', double(padj < 0.05), 'tR_ms', tR, ...
    'n_outside', nOut);
end
