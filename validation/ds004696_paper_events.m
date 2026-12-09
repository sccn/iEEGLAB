function f = ds004696_paper_events(evTsv, outDir)
% ds004696_paper_events() - The events of a ds004696 recording that the paper
%       analysed (Ojeda Valencia et al., 2023): only the stimulations at 4.0 or
%       6.0 mA (the authors' pcc_Allstats_CRP.m: bids_clipEvents(events_table,
%       'electrical_stimulation_current', {'4.0 mA', '6.0 mA'})).
%
% Usage:
%   f = ds004696_paper_events(eventsTsv, outDir)
%
% Writes outDir/paper_events.tsv, a copy of events.tsv in which the events at
% other currents are marked status 'bad' (ieeglab_load drops them; a status
% column is added when missing), and returns its path; returns '' when every
% event is kept. Use it as ieeglab_load's events_tsv option.
%
% Cedric Cannard, iEEGLAB, 2026

f = '';
L = splitlines(string(fileread(evTsv))); L(strtrim(L) == "") = [];
H = strip(split(L(1), sprintf('\t'))', '"');
iC = find(H == "electrical_stimulation_current"); iS = find(H == "electrical_stimulation_site");
if isempty(iC) || isempty(iS)
    warning('ds004696_paper_events:currents', 'No stimulation current or site column in %s: every event kept.', evTsv);
    return
end
if numel(L) < 2, return; end
R = strings(numel(L) - 1, numel(H));            % row by row: a row may lack trailing fields
for k = 2:numel(L)
    v = split(L(k), sprintf('\t'))';
    n = min(numel(v), numel(H));
    R(k - 1, 1:n) = v(1:n);
end
iSt = find(H == "status");
if isempty(iSt), H(end + 1) = "status"; R(:, end + 1) = "good"; iSt = numel(H); end
good = lower(strtrim(strip(R(:, iSt), '"'))) ~= "bad";
drop = good & ~ismember(strtrim(strip(R(:, iC), '"')), ["4.0 mA", "6.0 mA"]);
if ~any(drop), return; end
[s, ~, j] = unique(R(drop, iS) + " at " + R(drop, iC));
fprintf('Left out as the paper (not 4.0 or 6.0 mA): %s\n', strjoin(s + " x" + accumarray(j, 1), ', '));
R(drop, iSt) = "bad";
f = fullfile(outDir, 'paper_events.tsv');
fid = fopen(f, 'w');
fprintf(fid, '%s\n', join([H; R], sprintf('\t'), 2));
fclose(fid);
end
