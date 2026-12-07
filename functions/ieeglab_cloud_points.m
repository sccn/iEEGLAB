function [P, C, owner, info] = ieeglab_cloud_points(xyz, vals, clim, cmap, varargin)
% ieeglab_cloud_points() - Points of the clouds that show one value per contact,
%                          as FieldTrip's ft_plot_cloud (cfg.method 'cloud' of
%                          ft_sourceplot), in 3D or in one slice plane.
%
% Usage:
%   [P, C] = ieeglab_cloud_points(xyz, vals, clim, cmap)        % 3D clouds
%   [P, C, owner, info] = ieeglab_cloud_points(..., 'ori', 'y', 'slicepos', -19)   % 2D slice
%   scatter3(P(:,1), P(:,2), P(:,3), 4, C, '.')
%
% Inputs:
%   xyz   - nc x 3 contact positions (mm); NaN rows and NaN values are skipped
%   vals  - nc x 1 values
%   clim  - [low high] colour limits
%   cmap  - n x 3 colour map
% Options (FieldTrip's defaults):
%   'radius'      largest cloud radius, mm (4)
%   'rmin'        smallest cloud radius, mm (1)
%   'density'     points per mm^3 in 3D, per mm^2 in a slice (20)
%   'ptgradient'  point radius = radius * rand^ptgradient (0.5: denser at the centre)
%   'max_points'  cap on the total; the density is lowered evenly above it (300000)
%   'ori', 'slicepos'  a plane ('x', 'y' or 'z' at this coordinate, mm): each cloud
%                 that reaches it becomes a disc of its cross-section there
%   'seed'        random seed (0); the clouds are the same on every call
%
% Outputs:
%   P      - N x 3 points
%   C      - N x 3 colours: the contact's colour at the centre, fading to white at
%            the edge (ft_plot_cloud's 'colorgrad' 'white')
%   owner  - N x 1 contact of each point
%   info   - .radius (nc x 1, NaN for skipped contacts), .density (as used)
%
% The radius grows with the size of the value: with signed limits, |value| /
% max(|clim|) (large positive and large negative values both stand out); with
% limits of one sign, the distance from the limit nearer zero, so with [-1500 0]
% a value of -1500 gets the largest cloud. Values beyond the
% limits are drawn as the nearest limit (size and colour). A 'radius' below
% 'rmin' gives every cloud that radius.
%
% Cedric Cannard, iEEGLAB, 2026

p = inputParser;
p.addParameter('radius', 4);
p.addParameter('rmin', 1);
p.addParameter('density', 20);
p.addParameter('ptgradient', 0.5);
p.addParameter('max_points', 3e5);
p.addParameter('ori', '');
p.addParameter('slicepos', []);
p.addParameter('seed', 0);
p.parse(varargin{:});
o = p.Results;

xyz = double(xyz); vals = double(vals(:));
nc = size(xyz, 1);
ok = all(isfinite(xyz), 2) & isfinite(vals);
clim = double(clim);
if clim(2) <= clim(1), clim = clim(1) + [-1 1]; end

% radius from the size of the value
if clim(1) < 0 && clim(2) > 0
    s = abs(vals) / max(abs(clim));
elseif clim(2) <= 0                                     % negative limits: the more negative, the larger
    s = (clim(2) - vals) / (clim(2) - clim(1));
else
    s = (vals - clim(1)) / (clim(2) - clim(1));
end
s = min(max(s, 0), 1);
rmin = min(o.rmin, o.radius);                           % never larger for smaller values
rad = rmin + (o.radius - rmin) * s;
rad(~ok) = NaN;

% colour of each contact
n = size(cmap, 1);
k = 1 + round((vals - clim(1)) / (clim(2) - clim(1)) * (n - 1));
k = min(max(k, 1), n);
k(~ok) = 1;
col = cmap(k, :);

inSlice = ~isempty(o.ori);
if inSlice
    ax = find(strcmpi(o.ori, {'x', 'y', 'z'}), 1);
    if isempty(ax) || isempty(o.slicepos)
        error('ieeglab_cloud_points:slice', '''ori'' must be x, y or z, with a ''slicepos''.');
    end
    dpl = abs(xyz(:, ax) - o.slicepos);
    rc = sqrt(max(rad.^2 - dpl.^2, 0));                % cross-section radius in the plane
    rc(~(ok & dpl < rad)) = 0;
    npts = o.density * pi * rc.^2;
else
    rc = rad; rc(~ok) = 0;
    npts = o.density * 4/3 * pi * rc.^3;
end
dens = o.density;
if sum(npts) > o.max_points
    f = o.max_points / sum(npts);
    npts = npts * f; dens = dens * f;
end
npts = round(npts);
info = struct('radius', rad, 'density', dens);

N = sum(npts);
P = zeros(N, 3); C = zeros(N, 3); owner = zeros(N, 1);
rs = RandStream('mt19937ar', 'Seed', o.seed);           % leaves the global generator alone
at = 0;
for c = find(npts(:)' > 0)
    m = npts(c);
    r = sort(rc(c) * rand(rs, m, 1).^o.ptgradient);     % inside out, as ft_plot_cloud
    az = 2 * pi * rand(rs, m, 1);
    if inSlice
        u = r .* cos(az); v = r .* sin(az);
        q = zeros(m, 3);
        other = setdiff(1:3, ax);
        q(:, other(1)) = xyz(c, other(1)) + u;
        q(:, other(2)) = xyz(c, other(2)) + v;
        q(:, ax) = o.slicepos;
    else
        el = asin(2 * rand(rs, m, 1) - 1);
        [x, y, z] = sph2cart(az, el, r);
        q = xyz(c, :) + [x y z];
    end
    t = linspace(0, 1, m)' * (m > 1);                    % centre: the colour; edge: white (one point: the colour)
    rows = at + (1:m);
    P(rows, :) = q;
    C(rows, :) = col(c, :) .* (1 - t) + t;
    owner(rows) = c;
    at = at + m;
end
end
