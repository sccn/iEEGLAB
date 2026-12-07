function tests = test_ieeglab_brain_maps
% Values on the brain as FieldTrip draws them: painted on the cortex
% (ieeglab_surface_interp), clouds around contacts (ieeglab_cloud_points) and
% slices through a mesh (ieeglab_mesh_slice). Compute only, no figure.
tests = functiontests(localfunctions);
end

function setupOnce(tc)
root = fileparts(fileparts(mfilename('fullpath')));
addpath(root); addpath(fullfile(root, 'functions'));
tc.assumeNotEmpty(which('ieeglab_surface_interp'));
end

function test_surface_interp_matches_fieldtrip_formula(tc)
% FieldTrip's sphere_weighteddistance (private/interp_ungridded.m), computed
% vertex by vertex: the contacts closer than the radius, weights 1/(d + eps),
% normalised; no contact in range gives no value. One contact has a NaN value
% and must take no part; two maps at once.
rng(11);
V = 40 * (rand(3000, 3) - 0.5);                    % vertices in a 40 mm cube
P = 30 * (rand(25, 3) - 0.5);                      % contacts
vals = [randn(25, 1), rand(25, 1)];
vals(7, 1) = NaN;                                   % no value: excluded from both maps
R = 8;
[vv, covered, W, nIdx, nD] = ieeglab_surface_interp(V, P, vals, R);
ref = nan(size(V, 1), 2);
use = all(isfinite(vals), 2);
for i = 1:size(V, 1)
    d = sqrt(sum((P - V(i, :)).^2, 2));
    sel = d < R & use;
    if any(sel)
        w = 1 ./ (d(sel) + eps('double'));
        ref(i, :) = (w' * vals(sel, :)) / sum(w);
    end
end
tc.verifyEqual(covered, all(isfinite(ref), 2), 'Covered vertices: a contact closer than the radius.');
tc.verifyEqual(vv, ref, 'AbsTol', 1e-10);
tc.verifyEqual(full(W(covered, use)) * vals(use, :), ref(covered, :), 'AbsTol', 1e-10, 'W reproduces the map.');
tc.verifyEqual(full(sum(W(covered, :), 2)), ones(nnz(covered), 1), 'AbsTol', 1e-12);
tc.verifyEqual(nnz(W(:, ~use)), 0, 'The contact without a value has no weight.');
% nearest vertex of each contact, by brute force
for c = 1:size(P, 1)
    [m, k] = min(sum((V - P(c, :)).^2, 2));
    tc.verifyEqual(nIdx(c), k);
    tc.verifyEqual(nD(c), sqrt(m), 'AbsTol', 1e-9);
end
% larger radius covers at least as much; a contact on a vertex dominates it
[~, cov2] = ieeglab_surface_interp(V, P, vals(:, 2), 2 * R);
tc.verifyTrue(all(cov2(covered)));
V(1, :) = P(3, :);
v1 = ieeglab_surface_interp(V, P, vals(:, 2), R);
tc.verifyEqual(v1(1), vals(3, 2), 'RelTol', 1e-6);
end

function test_surface_interp_blocks_and_power(tc)
% Many vertices (several blocks of the distance computation) and power 2: the
% same as computing every distance at once.
rng(12);
V = 60 * (rand(5e5, 3) - 0.5);
P = 50 * (rand(40, 3) - 0.5);
v = randn(40, 1);
vv = ieeglab_surface_interp(V, P, v, 6, 2);
idx = randperm(size(V, 1), 2000);
d = sqrt(sum((permute(V(idx, :), [1 3 2]) - permute(P, [3 1 2])).^2, 3));   % (2000 x 40)
w = (d + eps('double')).^-2 .* (d < 6);
ref = (w * v) ./ sum(w, 2);                          % NaN where no contact in range
tc.verifyEqual(vv(idx), ref, 'AbsTol', 1e-10);
end

function test_surface_interp_one_vertex_block(tc)
% A block of one vertex (a one-vertex mesh, or the last block of a mesh one
% vertex longer than a multiple of the block size) with several contacts in range.
P = [1 0 0; 0 2 0; 20 0 0];
v = [1; 3; 5];
ref = (1 / (1 + eps) + 3 / (2 + eps)) / (1 / (1 + eps) + 1 / (2 + eps));
tc.verifyEqual(ieeglab_surface_interp([0 0 0], P, v), ref, 'AbsTol', 1e-12);
% 200 contacts: blocks of 10000 vertices, so the 10001st is alone in its block
P = [P(1:2, :); 500 + (1:198)' * [1 1 1]];
v = [1; 3; (1:198)'];
V = [1000 + (1:10000)' * [0 0 1]; 0 0 0];
vv = ieeglab_surface_interp(V, P, v);
tc.verifyEqual(vv(end), ref, 'AbsTol', 1e-12);
tc.verifyTrue(all(isnan(vv(1:end-1))));
% one contact with two maps: a row of k values is that contact's k maps
tc.verifyEqual(ieeglab_surface_interp([0 0 0; 1 0 0], [0 0 0], [1 2], 8), [1 2; 1 2], 'AbsTol', 1e-12);
end

function test_cloud_points_3d(tc)
% Radius from rmin to radius with the size of the value; every point inside its
% contact's cloud; the centre takes the contact's colour, the edge white; the
% same clouds on every call, and the global random generator left alone.
xyz = [0 0 0; 20 0 0; 0 20 0; 0 0 20; NaN 0 0];
v = [-2; -0.5; 0; 2; 1];
cmap = parula(64);
rng(3); before = rand(1, 3); rng(3);
[P, C, owner, info] = ieeglab_cloud_points(xyz, v, [-2 2], cmap);
tc.verifyEqual(rand(1, 3), before, 'The global generator is untouched.');
tc.verifyEqual(info.radius(1:4), [4; 1 + 3 * 0.25; 1; 4], 'AbsTol', 1e-12);
tc.verifyTrue(isnan(info.radius(5)), 'No coordinates: no cloud.');
tc.verifyFalse(any(owner == 5));
r = sqrt(sum((P - xyz(owner, :)).^2, 2));
tc.verifyLessThanOrEqual(r, info.radius(owner) + 1e-12);
for c = 1:4
    rows = find(owner == c);
    k = min(max(1 + round((v(c) + 2) / 4 * 63), 1), 64);
    tc.verifyEqual(C(rows(1), :), cmap(k, :), 'AbsTol', 1e-12, 'Centre: the value''s colour.');
    tc.verifyEqual(C(rows(end), :), [1 1 1], 'AbsTol', 1e-12, 'Edge: white.');
    tc.verifyEqual(numel(rows), round(20 * 4/3 * pi * info.radius(c)^3), 'AbsTol', 1);
end
[P2, C2] = ieeglab_cloud_points(xyz, v, [-2 2], cmap);
tc.verifyEqual(P2, P); tc.verifyEqual(C2, C);
[P3, ~, ~, i3] = ieeglab_cloud_points(xyz, v, [-2 2], cmap, 'max_points', 1000);
tc.verifyLessThanOrEqual(size(P3, 1), 1000 + 4);
tc.verifyLessThan(i3.density, 20);
end

function test_cloud_points_slice(tc)
% In a slice: every point on the plane, within the cross-section of its cloud
% (sqrt(r^2 - d^2)); a cloud that does not reach the plane gives no point.
xyz = [0 0 0; 10 1 0; 0 -3.5 5; 0 9 0];
v = [2; 2; 2; 2];                                   % all radius 4
[P, ~, owner] = ieeglab_cloud_points(xyz, v, [0 2], gray(16), 'ori', 'y', 'slicepos', 0);
tc.verifyEqual(P(:, 2), zeros(size(P, 1), 1));
tc.verifyEqual(unique(owner)', [1 2 3], 'The cloud 9 mm away does not reach the plane.');
rc = sqrt(16 - xyz(:, 2).^2);
r = sqrt((P(:, 1) - xyz(owner, 1)).^2 + (P(:, 3) - xyz(owner, 3)).^2);
tc.verifyLessThanOrEqual(r, rc(owner) + 1e-12);
tc.verifyError(@() ieeglab_cloud_points(xyz, v, [0 2], gray(16), 'ori', 'w', 'slicepos', 0), ...
    'ieeglab_cloud_points:slice');
end

function test_cloud_points_small_radius_and_one_point(tc)
% A largest radius below rmin never makes larger values smaller; a cloud of one
% point takes the value's colour, not the white of an edge.
xyz = [0 0 0; 20 0 0];
[~, ~, ~, info] = ieeglab_cloud_points(xyz, [0; 2], [0 2], gray(16), 'radius', 0.5);
tc.verifyEqual(info.radius, [0.5; 0.5], 'AbsTol', 1e-12);
% negative limits (N1 amplitudes): the more negative, the larger the cloud
[~, ~, ~, info] = ieeglab_cloud_points([0 0 0; 10 0 0; 20 0 0], [-200; -100; -10], [-200 0], gray(16));
tc.verifyEqual(info.radius, [4; 2.5; 1 + 3 * 0.05], 'AbsTol', 1e-12);
[~, ~, ~, info] = ieeglab_cloud_points([0 0 0; 10 0 0], [-10; -5], [-10 -5], gray(16));
tc.verifyEqual(info.radius, [4; 1], 'AbsTol', 1e-12);
cmap = parula(16);
[P, C] = ieeglab_cloud_points([0 0 0], 2, [0 2], cmap, 'radius', 1, 'density', 0.25);
tc.verifyEqual(size(P, 1), 1);
tc.verifyEqual(C, cmap(16, :), 'AbsTol', 1e-12);
end

function test_mesh_slice_sphere(tc)
% A sphere cut through its centre: one segment per crossing triangle, every
% point on the plane and on the sphere's edges (between the inscribed and the
% true radius); a plane beyond the sphere cuts nothing.
[x, y, z] = sphere(60);
fv = surf2patch(30 * x, 30 * y, 30 * z, 'triangles');
A = fv.vertices(fv.faces(:, 1), :); B = fv.vertices(fv.faces(:, 2), :); C = fv.vertices(fv.faces(:, 3), :);
fv.faces = fv.faces(vecnorm(cross(B - A, C - A, 2), 2, 2) > 1e-9, :);   % surf2patch leaves zero-area triangles at the poles
seg = ieeglab_mesh_slice(fv.vertices, fv.faces, 'y', 0.3);
tc.verifyNotEmpty(seg);
pts = seg(all(isfinite(seg), 2), :);
tc.verifyEqual(pts(:, 2), 0.3 * ones(size(pts, 1), 1), 'AbsTol', 1e-12);
rr = sqrt(sum(pts.^2, 2));
tc.verifyLessThanOrEqual(rr, 30 + 1e-9);
tc.verifyGreaterThan(rr, 30 * cos(pi / 60) - 0.5);
tc.verifyEqual(sum(isnan(seg(:, 1))), size(seg, 1) / 3, 'Every third row separates segments.');
s = fv.vertices(:, 2) - 0.3; ab = s >= 0;
nCross = nnz(any(ab(fv.faces), 2) & ~all(ab(fv.faces), 2));
tc.verifyEqual(size(seg, 1), 3 * nCross);
L = sqrt(sum((seg(2:3:end, :) - seg(1:3:end, :)).^2, 2));
tc.verifyGreaterThan(L, 0, 'No segment of zero length (the same cut edge twice).');
tc.verifyEqual(sum(L), 2 * pi * sqrt(30^2 - 0.3^2), 'RelTol', 0.01, 'The segments go round the cut circle.');
tc.verifyEmpty(ieeglab_mesh_slice(fv.vertices, fv.faces, 'y', 40));
tc.verifyError(@() ieeglab_mesh_slice(fv.vertices, fv.faces, 'q', 0), 'ieeglab_mesh_slice:ori');
end

function test_topoplot_style_checked(tc)
% A wrong style, slice, slice count, orientation or radius is refused before
% anything is drawn.
E = struct('nbchan', 3, 'chanlocs', struct('labels', {'A1', 'A2', 'A3'}, 'X', {0, 10, 20}, ...
    'Y', {0, 0, 0}, 'Z', {0, 0, 0}, 'type', {'SEEG', 'SEEG', 'SEEG'}));
tc.verifyError(@() ieeglab_topoplot(E, [1; 2; 3], 'draw', false, 'style', 'blob'), 'ieeglab_topoplot:style');
tc.verifyError(@() ieeglab_topoplot(E, [1; 2; 3], 'draw', false, 'slice', '3d'), 'ieeglab_topoplot:slice');
for n = {0, 5, 1.5, 'two'}
    tc.verifyError(@() ieeglab_topoplot(E, [1; 2; 3], 'draw', false, 'nslices', n{1}), 'ieeglab_topoplot:nslices');
end
tc.verifyError(@() ieeglab_topoplot(E, [1; 2; 3], 'draw', false, 'ori', 'q'), 'ieeglab_topoplot:ori');
tc.verifyError(@() ieeglab_topoplot(E, [1; 2; 3], 'draw', false, 'cloudradius', 0), 'ieeglab_topoplot:radius');
tc.verifyError(@() ieeglab_topoplot(E, [1; 2; 3], 'draw', false, 'sphereradius', -1), 'ieeglab_topoplot:radius');
tc.verifyError(@() ieeglab_topoplot(E, [1; 2; 3], 'draw', false, 'cloudradius', Inf), 'ieeglab_topoplot:radius');
tc.verifyError(@() ieeglab_topoplot(E, [1; 2; 3], 'draw', false, 'sphereradius', Inf), 'ieeglab_topoplot:radius');
for cl = {[5 5], 3, [2 1], [0 NaN], 'ab'}
    tc.verifyError(@() ieeglab_topoplot(E, [1; 2; 3], 'draw', false, 'clim', cl{1}), 'ieeglab_topoplot:clim');
end
[~, info] = ieeglab_topoplot(E, [1; 2; 3], 'draw', false, 'clim', [-1500 0]);
tc.verifyEqual(info.clim, [-1500 0]);
vals = ieeglab_topoplot(E, [1; 2; 3], 'draw', false, 'style', 'cloud', 'slice', '2d');
tc.verifyEqual(vals, [1; 2; 3]);
end
