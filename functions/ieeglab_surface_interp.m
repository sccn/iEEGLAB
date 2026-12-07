function [vv, covered, W, nearIdx, nearDist] = ieeglab_surface_interp(vertices, xyz, vals, radius, power)
% ieeglab_surface_interp() - Paint values of contacts onto a cortical surface, as
%                            FieldTrip's ft_sourceplot with cfg.method 'surface'
%                            and cfg.interpmethod 'sphere_weighteddistance'.
%
% Usage:
%   vv = ieeglab_surface_interp(g.vertices, xyz, vals)          % radius 8 mm
%   [vv, covered, W, nearIdx, nearDist] = ieeglab_surface_interp(V, xyz, vals, radius, power)
%
% Inputs:
%   vertices - nv x 3 surface vertices (mm)
%   xyz      - nc x 3 contact positions (mm), in the space of the vertices
%   vals     - nc x k values (one column per map); a contact with a NaN value or
%              coordinate takes no part
%   radius   - mm, default 8 (FieldTrip's human ECoG tutorial)
%   power    - inverse-distance exponent, default 1 (FieldTrip's default)
%
% Outputs:
%   vv       - nv x k: each vertex gets the average of the contacts closer than
%              radius, weighted by 1/distance^power; NaN where no contact is that
%              close (FieldTrip: private/interp_ungridded.m)
%   covered  - nv x 1 logical, vertices with at least one contact in range
%   W        - nv x nc sparse weights, rows of covered vertices summing to 1, so
%              W * vals gives another map of the same contacts (0, not NaN, at
%              vertices that are not covered)
%   nearIdx  - nc x 1 index of each contact's nearest vertex (NaN without one)
%   nearDist - nc x 1 distance to it (mm)
%
% Distances come from one matrix product per block of vertices, so a 150 000-
% vertex hemisphere and a few hundred contacts take well under a second and a
% few tens of MB.
%
% Cedric Cannard, iEEGLAB, 2026

if nargin < 4 || isempty(radius), radius = 8; end
if nargin < 5 || isempty(power),  power  = 1; end
V = double(vertices);
P = double(xyz);
nv = size(V, 1); nc = size(P, 1);
if isvector(vals) && size(vals, 1) ~= nc, vals = vals(:); end   % a row of nc values; one contact may have k maps
vals = double(vals);
if size(vals, 1) ~= nc
    error('ieeglab_surface_interp:size', '%d contacts but %d rows of values.', nc, size(vals, 1));
end

use = all(isfinite(P), 2) & all(isfinite(vals), 2);    % contacts that take part
ui = find(use);
Pu = P(use, :);                                         % Pu: (nu x 3)
nu = numel(ui);

p2 = sum(Pu.^2, 2)';                                    % (1 x nu)
rows = cell(0, 1); cols = rows; dist = rows;
nearIdx = nan(nc, 1); nearDist = inf(nc, 1);
okNear = all(isfinite(P), 2);
Pn = P(okNear, :); pn2 = sum(Pn.^2, 2)';
nearIdxN = nan(1, size(Pn, 1)); nearD2N = inf(1, size(Pn, 1));
blk = max(1, floor(4e6 / max(nu + size(Pn, 1), 1)));   % about 32 MB of distances per block
for i0 = 1:blk:nv
    idx = i0:min(nv, i0 + blk - 1);
    Vi = V(idx, :);                                     % Vi: (nb x 3)
    v2 = sum(Vi.^2, 2);
    if nu > 0
        d = sqrt(max(v2 + p2 - 2 * (Vi * Pu'), 0));     % (nb x nu), as interp_ungridded
        [r, c] = find(d < radius);
        r = r(:); c = c(:);                             % columns even when the block is one vertex
        dd = d(sub2ind(size(d), r, c));
        rows{end+1, 1} = reshape(idx(r), [], 1); %#ok<AGROW> (idx(r) is a row unless idx is a scalar)
        cols{end+1, 1} = c;       %#ok<AGROW>
        dist{end+1, 1} = dd(:) + eps('double'); %#ok<AGROW>
    end
    if ~isempty(Pn)
        d2 = v2 + pn2 - 2 * (Vi * Pn');                 % (nb x nn) squared distances
        [m, k] = min(d2, [], 1);
        better = m < nearD2N;
        nearD2N(better) = m(better);
        nearIdxN(better) = idx(k(better));
    end
end
nearIdx(okNear) = nearIdxN;
nearDist(okNear) = sqrt(max(nearD2N, 0));
nearDist(~okNear) = NaN;

r = vertcat(rows{:}); c = vertcat(cols{:}); d = vertcat(dist{:});
if isempty(r), r = zeros(0, 1); c = r; d = r; end
w = d.^(-power);
s = accumarray(r, w, [nv 1]);                           % total weight per vertex
covered = s > 0;
w = w ./ s(r);                                          % rows sum to 1 where covered
W = sparse(r, ui(c), w, nv, nc);
vv = sparse(r, c, w, nv, nu) * vals(use, :);
vv = full(vv);
vv(~covered, :) = NaN;
end
