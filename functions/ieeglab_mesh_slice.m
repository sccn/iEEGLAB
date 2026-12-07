function seg = ieeglab_mesh_slice(vertices, faces, ori, pos)
% ieeglab_mesh_slice() - Outline of a triangle mesh cut by an axis-aligned plane.
%
% Usage:
%   seg = ieeglab_mesh_slice(g.vertices, g.faces, 'y', -19);
%   plot(seg(:,1), seg(:,3), 'k')          % a coronal outline: x horizontal, z vertical
%
% Inputs:
%   vertices - nv x 3 (mm); faces - nf x 3, 1-based
%   ori      - 'x', 'y' or 'z': the plane is that coordinate = pos (mm)
% Output:
%   seg      - (3 * nseg) x 3: one segment per triangle the plane crosses, as two
%              points and a row of NaN, ready for plot/line; empty if none
%
% Each crossing edge is cut where the plane meets it (linear interpolation). A
% vertex exactly on the plane counts as above it, so every crossing triangle has
% exactly two cut edges; one that only touches the plane at a vertex, or a
% triangle of zero area, gives a segment of zero length, which draws nothing.
%
% Cedric Cannard, iEEGLAB, 2026

ax = find(strcmpi(ori, {'x', 'y', 'z'}), 1);
if isempty(ax), error('ieeglab_mesh_slice:ori', 'ori must be x, y or z.'); end
V = double(vertices); F = double(faces);
s = V(:, ax) - pos;                                     % signed distance to the plane
above = s >= 0;
cross = any(above(F), 2) & ~all(above(F), 2);           % triangles with vertices on both sides
F = F(cross, :);
nt = size(F, 1);
if nt == 0, seg = zeros(0, 3); return; end

E = {F(:, [1 2]), F(:, [2 3]), F(:, [3 1])};            % the three edges of each triangle
pts = nan(nt, 3, 3);                                    % (triangle, edge, xyz)
hit = false(nt, 3);
for e = 1:3
    a = E{e}(:, 1); b = E{e}(:, 2);
    h = above(a) ~= above(b);
    t = s(a(h)) ./ (s(a(h)) - s(b(h)));                 % where the plane cuts a->b
    pts(h, e, :) = reshape(V(a(h), :) + t .* (V(b(h), :) - V(a(h), :)), [], 1, 3);
    hit(:, e) = h;
end
% exactly two edges of a crossing triangle are cut
[~, order] = sort(~hit, 2);                             % cut edges first
i1 = sub2ind([nt 3], (1:nt)', order(:, 1));
i2 = sub2ind([nt 3], (1:nt)', order(:, 2));
P2 = reshape(pts, nt * 3, 3);                           % row (edge-1)*nt + triangle
seg = nan(3 * nt, 3);
seg(1:3:end, :) = P2(i1, :);
seg(2:3:end, :) = P2(i2, :);
end
