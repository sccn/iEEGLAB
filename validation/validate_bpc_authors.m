function R = validate_bpc_authors(EEG, channel, outFile, varargin)
% validate_bpc_authors() - Basis profile curves of one channel with
%                          ieeglab_bpc, and the same trials written for the
%                          authors' code (validate_bpc_authors.py).
%
% Usage:
%   R = validate_bpc_authors(EEG, 'LA7', 'bpc_LA7.mat')
%   then, in a shell:
%   python -I validate_bpc_authors.py <bpc_jupyter folder> bpc_LA7.mat
%
% EEG      epoched stimulation data, re-referenced as wanted.
% channel  the recording channel.
% outFile  the .mat file for the Python script: Vpre (trials x time, the whole
%          epochs before baseline), tt (s), epoch_s and base_s (window and
%          baseline, s), grp (site of each trial), and iEEGLAB's results: times, X,
%          Bm (curves), site_cluster, rs (sites), snr, pS, err (factorization).
% Other options go to ieeglab_bpc. The authors' code:
% github.com/MultimodalNeuroimagingLab/bpc_jupyter (Python translation of
% K. J. Miller's MATLAB). Data: any CCEP dataset; ds004696 sub-02 in iEEGLAB's
% comparison (README, Validation).
%
% Cedric Cannard, iEEGLAB, 2026

R = ieeglab_bpc(EEG, channel, varargin{:});
c = find(strcmpi({EEG.chanlocs.labels}, R.channel), 1);
p = inputParser; p.KeepUnmatched = true;
p.addParameter('baseline', [-500 -50]); p.addParameter('window', [15 1000]); p.parse(varargin{:});
Vpre = double(permute(EEG.data(c, :, R.trials.epoch), [3 2 1])); %#ok<NASGU> the trials used, whole epochs
grp = cellstr(R.trials.site); tt = double(EEG.times) / 1000; %#ok<NASGU>
epoch_s = p.Results.window / 1000; base_s = p.Results.baseline / 1000; times = R.times; %#ok<NASGU>
X = R.X; Bm = R.B; site_cluster = R.site_cluster; rs = cellstr(R.sites); %#ok<NASGU>
snr = R.per_site.snr; pS = R.per_site.p; err = R.error; %#ok<NASGU>
save(outFile, 'Vpre', 'tt', 'epoch_s', 'base_s', 'grp', 'times', 'X', 'Bm', 'site_cluster', 'rs', 'snr', 'pS', 'err', '-v7');
end
