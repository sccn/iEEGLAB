function [vals, info] = ieeglab_topoplot(EEG, what, varargin)
% ieeglab_topoplot() - Plot one value per electrode on the brain: the iEEG
%                      counterpart of EEGLAB's topoplot.
%
% Usage:
%   ieeglab_topoplot(EEG, 120)                        % trial-mean amplitude at 120 ms
%   ieeglab_topoplot(EEG, [100 150])                  % mean over 100-150 ms
%   ieeglab_topoplot(EEG, values)                     % any per-channel vector (nbchan x 1)
%   ieeglab_topoplot(EEG, 'in_degree')                % from the CCEP connectivity matrix
%   ieeglab_topoplot(EEG, 'n1_amplitude', 'site','RA1-RA2')   % responses to one site
%   ieeglab_topoplot(EEG, 'n1_latency',   'site','RA1-RA2')
%   [vals, info] = ieeglab_topoplot(..., 'draw', false)       % compute only
%   ieeglab_topoplot(EEG, values, 'style', 'surface')         % painted on the cortex
%   ieeglab_topoplot(EEG, values, 'style', 'cloud', 'slice', '2d')   % clouds and 2 slices
%
% Options:
%   'draw'        default true
%   'site'        stimulation site. Required for the n1_* / crp_* values; for a
%                 latency or window it restricts the average to that site's trials
%   'sig_only'    per-site metrics: show only significant responses; tested pairs
%                 without one are drawn grey like untested ones. Default true, as
%                 in ieeglab_plot_ccep_matrix
%   'surf_files'  surfaces to draw under the electrodes (as in ieeglab_vis_elec);
%                 defaults to the ones chosen earlier, stored in EEG.ieeglab.opt
%   'clim'        colour limits
%   'title'       figure title
%   'style'       how the values are drawn, as FieldTrip's ft_sourceplot:
%                 'auto' (default): grid and strip contacts (BIDS type ECOG) painted
%                   on the cortex when the brain surfaces are known, every other
%                   contact as a cloud
%                 'surface': every contact painted on the cortex (cfg.method
%                   'surface', cfg.interpmethod 'sphere_weighteddistance'): each
%                   vertex closer than 'sphereradius' to a contact takes their
%                   average weighted by 1/distance (ieeglab_surface_interp); the
%                   rest of the cortex stays grey. The contacts are black dots,
%                   drawn on the surface at their nearest point. A contact
%                   farther than 'sphereradius' from every vertex would paint
%                   nothing: it is drawn as a cloud, with a warning (also in 'auto')
%                 'cloud': a cloud of points around each contact (cfg.method
%                   'cloud'), its colour the value and its size the size of the
%                   value, fading to white at the edge (ieeglab_cloud_points); a
%                   small black dot marks each contact, so values near zero
%                   (the smallest, white clouds) still show where they are
%                 'dots': each contact a coloured dot (iEEGLAB 1.3 and before)
%   'sphereradius' mm, for 'surface' (default 8, FieldTrip's ECoG tutorial)
%   'cloudradius' largest cloud radius, mm (default 4, FieldTrip's default)
%   'slice'       '2d' adds slices through the clouds beside the 3D view, with the
%                 outline of the brain surfaces (cfg.slice '2d'); default 'none'
%   'nslices'     number of slices, 1 to 4 (default 2), placed where the clouds cover the
%                 most area, at least the cloud diameter apart
%   'ori'         slice orientation: 'y' coronal (default), 'x' sagittal, 'z' axial
%
% Why not topoplot: EEGLAB's topoplot interpolates values across a 2D scalp.
% Depth and grid electrodes are not on a scalp, and interpolating between a
% contact in the hippocampus and one in white matter produces a picture of
% nothing. The values stay at the contacts: on the cortex only within a few mm of
% a grid or strip contact, around each depth contact otherwise.
% ieeglab_is_ieeg() identifies datasets that should be routed here instead of
% topoplot.
%
% Channels without coordinates are skipped; channels with a NaN value are
% drawn small and grey (white on the cortex), so "no value" stays distinct from
% "value near zero".
%
% Latency and window maps on CCEP data leave out, for every contact, the trials
% in which that contact was itself stimulated - its own stimulation artifact
% would otherwise dominate the map (N1 and CRP exclude them the same way).
%
% Cedric Cannard, iEEGLAB, 2026

p = inputParser;
p.addParameter('draw', true);
p.addParameter('site', '');
p.addParameter('surf_files', {});
p.addParameter('clim', []);
p.addParameter('title', '');
p.addParameter('sig_only', true);
p.addParameter('style', 'auto');
p.addParameter('sphereradius', 8);
p.addParameter('cloudradius', 4);
p.addParameter('slice', 'none');
p.addParameter('nslices', 2);
p.addParameter('ori', 'y');
p.parse(varargin{:});
o = p.Results;
style = lower(char(o.style));
if ~ismember(style, {'auto', 'surface', 'cloud', 'dots'})
    error('ieeglab_topoplot:style', 'Style must be auto, surface, cloud or dots (got "%s").', style);
end
sliceMode = lower(char(o.slice));
if ~ismember(sliceMode, {'none', '2d'})
    error('ieeglab_topoplot:slice', 'Slice must be ''none'' or ''2d'' (got "%s").', sliceMode);
end
if ~(isscalar(o.nslices) && isnumeric(o.nslices) && o.nslices == round(o.nslices) && o.nslices >= 1 && o.nslices <= 4)
    error('ieeglab_topoplot:nslices', '''nslices'' must be 1, 2, 3 or 4.');
end
if ~any(strcmpi(char(o.ori), {'x', 'y', 'z'}))
    error('ieeglab_topoplot:ori', '''ori'' must be x, y or z.');
end
if ~(isscalar(o.sphereradius) && isnumeric(o.sphereradius) && isfinite(o.sphereradius) && o.sphereradius > 0 && ...
        isscalar(o.cloudradius) && isnumeric(o.cloudradius) && isfinite(o.cloudradius) && o.cloudradius > 0)
    error('ieeglab_topoplot:radius', '''sphereradius'' and ''cloudradius'' must be positive numbers (mm).');
end
if ~isempty(o.clim) && ~(isnumeric(o.clim) && numel(o.clim) == 2 && all(isfinite(o.clim)) && o.clim(1) < o.clim(2))
    error('ieeglab_topoplot:clim', '''clim'' must be [low high], two finite numbers with low < high.');
end

C = EEG.nbchan;
labels = {EEG.chanlocs.labels};
usedSite = false;   % whether the values are specific to o.site (for the title)
ownStim = false;    % whether own-stimulation trials were left out

% ---------- values ----------
if isnumeric(what) && numel(what) == C && C > 2
    vals = double(what(:));
    desc = 'value';
elseif isnumeric(what) && any(numel(what) == [1 2])
    if ~isfield(EEG,'times') || numel(EEG.times) ~= size(EEG.data,2)
        error('ieeglab_topoplot:noTimes', 'A latency needs EEG.times matching the data.');
    end
    w = double(what(:))';
    t0 = double(EEG.times(1)); t1 = double(EEG.times(end));
    if any(w < t0 | w > t1)
        error('ieeglab_topoplot:latencyOutside', ...
            'Latency %s ms is outside the epoch [%g %g] ms.', mat2str(w), t0, t1);
    end
    if numel(w) == 1
        [~, idx] = min(abs(double(EEG.times) - w));
        desc = sprintf('Amplitude at %g ms (\\muV)', EEG.times(idx));
    else
        idx = find(EEG.times >= min(w) & EEG.times <= max(w));
        if isempty(idx)
            error('ieeglab_topoplot:emptyWindow', 'No sample between %g and %g ms at %g Hz.', min(w), max(w), EEG.srate);
        end
        desc = sprintf('Mean amplitude %g-%g ms (\\muV)', min(w), max(w));
    end
    tr = 1:size(EEG.data,3);
    if ~isempty(o.site)
        if EEG.trials < 2
            error('ieeglab_topoplot:notEpoched', '''site'' needs epoched data.');
        end
        sites = ieeglab_epoch_sites(EEG);
        cs = ieeglab_canonical_site({char(o.site)}, EEG.chanlocs);
        tr = find(sites == cs(1));
        if isempty(tr)
            error('ieeglab_topoplot:unknownSite', 'No epoch was stimulated at "%s". Sites: %s', ...
                char(o.site), strjoin(cellstr(unique(sites)), ', '));
        end
        usedSite = true;
    end
    D = double(EEG.data(:, idx, tr));
    if EEG.trials > 1 && strcmp(ieeglab_detect_mode(EEG), 'ccep')
        [~, stimIdx] = ieeglab_epoch_sites(EEG);
        for k = 1:numel(tr)
            sIdx = stimIdx{tr(k)};
            if ~isempty(sIdx), D(sIdx, :, k) = NaN; end
        end
        ownStim = true;
    end
    vals = reshape(mean(mean(D, 3, 'omitnan'), 2, 'omitnan'), [], 1);
elseif ischar(what) || isstring(what)
    [vals, desc] = local_named_value(EEG, char(what), o.site, o.sig_only);
    usedSite = ~isempty(o.site) && ~any(strcmpi(char(what), {'in_degree','indegree'}));
else
    error('ieeglab_topoplot:badInput', ...
        ['Second argument must be a latency in ms, a [start stop] window, a vector with one ' ...
         'value per channel (%d), or a named metric such as ''in_degree''.'], C);
end
vals = vals(:);

% ---------- coordinates ----------
xyz = nan(C, 3);
for c = 1:C
    cl = EEG.chanlocs(c);
    if isfield(cl,'X') && ~isempty(cl.X) && ~isempty(cl.Y) && ~isempty(cl.Z)
        xyz(c,:) = double([cl.X cl.Y cl.Z]);
    end
end
hasXYZ = all(isfinite(xyz), 2);
if ~any(hasXYZ)
    error('ieeglab_topoplot:noCoordinates', ...
        'No channel has 3D coordinates. Load an electrodes.tsv first (iEEGLAB > Load).');
end

info = struct('values', vals, 'xyz', xyz, 'labels', {labels}, 'has_xyz', hasXYZ, ...
    'has_value', isfinite(vals), 'description', desc);
if isempty(o.clim)
    v = vals(hasXYZ & isfinite(vals));
    if isempty(v), info.clim = [0 1];
    elseif all(v >= 0), info.clim = [0 max(v)];
    else, m = max(abs(v)); info.clim = [-m m];
    end
    if info.clim(1) == info.clim(2), info.clim = info.clim + [-1 1]; end
else
    info.clim = o.clim;
end
info.title = o.title;
if isempty(info.title)
    info.title = desc;
    if usedSite, info.title = sprintf('%s - stimulation of %s', desc, char(o.site)); end
    if ownStim, info.title = {info.title, 'each contact''s own stimulation trials excluded'}; end
end
if ~o.draw, return; end

% ---------- draw ----------
withSlices = strcmp(sliceMode, '2d');
if withSlices
    fig = ieeglab_figure('Name', 'iEEGLAB electrode values', 'Position', [80 80 1150 620]);
    ax3 = axes(fig, 'Position', [0.02 0.12 0.55 0.80]);
else
    fig = ieeglab_figure('Name', 'iEEGLAB electrode values');
    ax3 = axes(fig);
end
hold(ax3, 'on')
surfFiles = o.surf_files;
useTemplate = isempty(surfFiles) && isfield(EEG,'ieeglab') && isfield(EEG.ieeglab,'opt') && ...
    isfield(EEG.ieeglab.opt,'brain') && strcmp(EEG.ieeglab.opt.brain, 'template');   % chosen in Choose brain surfaces
if isempty(surfFiles) && ~useTemplate, surfFiles = ieeglab_remembered_surfaces(EEG); end   % as chosen in Choose brain surfaces
if isempty(surfFiles) && ~useTemplate       % none chosen: the brain matching the coordinates' space
    [surfFiles, bi] = ieeglab_brain_surfaces(EEG, 'check_fit', false);
    fprintf('[topoplot] %s\n', bi.message);
end
if ischar(surfFiles) || isstring(surfFiles), surfFiles = cellstr(surfFiles); end
meshes = {};
for k = 1:numel(surfFiles)
    fk = char(surfFiles{k});
    if exist(fk,'file') ~= 2                      % a bare name: next to the recording
        R = ieeglab_recording(EEG);
        cand = fullfile(R.folders, fk);
        cand = cand(cellfun(@(f) exist(f,'file') == 2, cand));
        if ~isempty(cand), fk = cand{1}; end
    end
    if exist(fk,'file') == 2
        try
            meshes{end+1} = ieeglab_read_gifti(fk); %#ok<AGROW>
        catch ME
            warning('ieeglab_topoplot:surface', 'Could not read %s: %s', fk, ME.message);
        end
    end
end
if info.clim(1) < 0 && info.clim(2) > 0          % signed values: blue - white - red, white at 0
    h = 128; up = linspace(0,1,h)'; dn = flipud(up);
    cmap = [[up up ones(h,1)]; [ones(h,1) dn dn]];
else
    cmap = parula(256);
end

% Which contacts go where. Grids and strips (BIDS type ECOG) lie on the cortex:
% their values are painted on it. Depth contacts are inside the brain: a cloud
% around each, which a surface would hide.
ok = hasXYZ & isfinite(vals);
isGrid = local_is_grid(EEG);
surfSet = false(C, 1); inCloud = false(C, 1); asDot = false(C, 1);   % surfSet: contacts on the cortex
switch style
    case 'auto',    surfSet = hasXYZ & isGrid & ~isempty(meshes); inCloud = ok & ~surfSet;
    case 'surface', surfSet = hasXYZ & ~isempty(meshes);          inCloud = ok & ~surfSet;
        if isempty(meshes)
            warning('ieeglab_topoplot:noSurface', ['Painting values on the cortex needs the participant''s ' ...
                'surfaces (iEEGLAB > Choose brain surfaces); drawing clouds instead.']);
        end
    case 'cloud',   inCloud = ok;
    case 'dots',    asDot = ok;
end
onSurf = surfSet & ok;
info.on_surface = onSurf; info.in_cloud = inCloud;

if ~isempty(meshes)
    ieeglab_check_coords(xyz(hasXYZ,:), meshes);
    alpha = 0.1;                                  % glass brain around dots
    if any(inCloud), alpha = 0.03; end            % fainter around clouds, which are sparse
    if any(surfSet), alpha = 1; if any(inCloud), alpha = 0.45; end, end
    snap = xyz; snapD = inf(C, 1);                % surface contacts' markers, on the surface
    vSurf = nan(C, 1); vSurf(onSurf) = vals(onSurf);
    hms = gobjects(0);
    for k = 1:numel(meshes)
        g = meshes{k};
        axes(ax3); %#ok<LAXES> ieeg_RenderGifti draws in the current axes
        hm = ieeg_RenderGifti(g, ieeglab_surface_sulc(g));
        hms(end+1) = hm; %#ok<AGROW>
        if any(surfSet)
            [vv, cov, ~, nIdx, nD] = ieeglab_surface_interp(g.vertices, xyz, vSurf, o.sphereradius);
            cdat = get(hm, 'FaceVertexCData');
            cdat(cov, :) = cmap(local_cindex(vv(cov), info.clim, size(cmap,1)), :);
            set(hm, 'FaceVertexCData', cdat);
            nrm = local_vertex_normals(g);
            for j = find(surfSet)'
                if isfinite(nIdx(j)) && nD(j) < snapD(j)
                    snapD(j) = nD(j);
                    snap(j, :) = g.vertices(nIdx(j), :) + nrm(nIdx(j), :);   % 1 mm above the surface
                end
            end
        end
        hm.FaceAlpha = alpha;
    end
    far = snapD >= o.sphereradius; snap(far, :) = xyz(far, :);   % not near a surface: where it is
    moved = onSurf & far;                         % no vertex in reach: nothing painted, so a cloud instead
    if any(moved)
        lab = {EEG.chanlocs.labels};
        warning('ieeglab_topoplot:farFromSurface', ['%d contact(s) lie farther than %g mm from the cortex, ' ...
            'so nothing is painted for them; drawn as clouds instead: %s'], nnz(moved), o.sphereradius, ...
            strjoin(lab(moved), ', '));
        onSurf(moved) = false; surfSet(moved) = false; inCloud(moved) = true;
        info.on_surface = onSurf; info.in_cloud = inCloud;
        if ~any(surfSet), set(hms, 'FaceAlpha', 0.03);    % nothing painted: glass brain around clouds
        elseif alpha == 1, set(hms, 'FaceAlpha', 0.45);   % see the clouds through the cortex
        end
    end
else
    % No subject surfaces: a template glass brain, so the contacts are not
    % floating in empty space. Subject-space coordinates will not line up with it.
    axes(ax3); %#ok<LAXES>
    xyz = xyz * ieeglab_draw_template_brain(xyz);
    snap = xyz;
    note = 'template brain: approximate (iEEGLAB > Choose brain surfaces)';
    [~, bi] = ieeglab_brain_surfaces(EEG, 'check_fit', false);
    if ~bi.template_ok, note = 'template brain: participant coordinates will not line up (iEEGLAB > Choose brain surfaces)'; end
    info.title = [cellstr(info.title), {note}];
end
nv = hasXYZ & ~isfinite(vals) & ~surfSet;
if any(nv)                                        % no value: small and grey
    scatter3(ax3, xyz(nv,1), xyz(nv,2), xyz(nv,3), 12, [0.6 0.6 0.6], 'filled');
end
nvs = hasXYZ & ~isfinite(vals) & surfSet;
if any(nvs)                                       % on the grey cortex: white, outlined
    scatter3(ax3, snap(nvs,1), snap(nvs,2), snap(nvs,3), 14, [1 1 1], 'filled', 'MarkerEdgeColor', [0.2 0.2 0.2]);
end
if any(onSurf)
    scatter3(ax3, snap(onSurf,1), snap(onSurf,2), snap(onSurf,3), 14, 'k', 'filled');
end
if any(inCloud)                                   % black: has a value, as on the cortex
    scatter3(ax3, xyz(inCloud,1), xyz(inCloud,2), xyz(inCloud,3), 8, 'k', 'filled');
    [P, Cc, ~, ci] = ieeglab_cloud_points(xyz(inCloud,:), vals(inCloud), info.clim, cmap, 'radius', o.cloudradius);
    scatter3(ax3, P(:,1), P(:,2), P(:,3), 10, Cc, '.');
end
if any(asDot)
    scatter3(ax3, xyz(asDot,1), xyz(asDot,2), xyz(asDot,3), 60, cmap(local_cindex(vals(asDot), info.clim, size(cmap,1)), :), ...
        'filled', 'MarkerEdgeColor', [0.2 0.2 0.2]);
end
colormap(ax3, cmap);
caxis(ax3, info.clim); %#ok<CAXIS> works before R2022a
axis(ax3, 'equal', 'off');
viewSet = hasXYZ;
if any(surfSet), viewSet = surfSet; end           % face the grids when they are painted
[az, el] = ieeglab_brain_view(EEG, xyz(viewSet,:));   % sEEG: front, slightly above; ECoG: face-on
axes(ax3); %#ok<LAXES>
if exist('ieeg_viewLight','file'), ieeg_viewLight(az, el); else, view(az, el); end
camzoom(ax3, 1.4);                                % the automatic view leaves room to rotate the whole box
title(ax3, info.title, 'Interpreter','tex', 'FontWeight','normal');
info.slicepos = [];
if withSlices
    cb = colorbar(ax3, 'southoutside'); ylabel(cb, desc);
    if any(inCloud)
        info.slicepos = local_slices(fig, xyz(inCloud,:), vals(inCloud), ci.radius, info.clim, cmap, ...
            meshes, o.ori, o.nslices, o.cloudradius);
    else
        warning('ieeglab_topoplot:noCloud', 'No contact is drawn as a cloud, so there is nothing to slice.');
    end
else
    cb = colorbar(ax3); ylabel(cb, desc);
end
ieeglab_rotate3d(fig);
r3 = rotate3d(fig);
for a = findobj(fig, 'Type', 'axes', 'Tag', 'ieeglab_slice')'
    setAllowAxesRotate(r3, a, false);             % the slices stay flat
end
end

% ======================= helpers =======================

function tf = local_is_grid(EEG)
% Grid and strip contacts: BIDS channel type ECOG.
tf = false(EEG.nbchan, 1);
if isfield(EEG.chanlocs, 'type')
    ty = cellfun(@(x) char(string(x)), {EEG.chanlocs.type}, 'UniformOutput', false);
    tf = strcmpi(ty(:), 'ECOG');
end
end

function k = local_cindex(v, clim, n)
% Row of the colour map for each value, clipped to the limits.
k = 1 + round((double(v) - clim(1)) / (clim(2) - clim(1)) * (n - 1));
k = min(max(k, 1), n);
end

function N = local_vertex_normals(g)
% Unit outward normals at the vertices (area-weighted face normals).
V = double(g.vertices); F = double(g.faces); nv = size(V, 1);
Nf = cross(V(F(:,2),:) - V(F(:,1),:), V(F(:,3),:) - V(F(:,1),:), 2);
N = zeros(nv, 3);
for c = 1:3
    N(:, c) = accumarray(F(:), repmat(Nf(:, c), 3, 1), [nv 1]);
end
N = N ./ max(vecnorm(N, 2, 2), eps);
if mean(sum(N .* (V - mean(V, 1)), 2)) < 0, N = -N; end   % faces wound inwards
end

function pos = local_slices(fig, xyz, vals, rad, clim, cmap, meshes, ori, nslices, rmax)
% Slices through the clouds, right of the 3D view (ft_plot_cloud, slice '2d'):
% at the planes where the clouds' cross-sections cover the most area, at least
% one cloud diameter apart, each with the outline of the brain surfaces.
ax = find(strcmpi(ori, {'x', 'y', 'z'}), 1);
if isempty(ax), error('ieeglab_topoplot:ori', '''ori'' must be x, y or z.'); end
other = setdiff(1:3, ax);
names = 'xyz';
c = xyz(:, ax);
cand = floor(min(c - rad)):ceil(max(c + rad));          % 1 mm steps
area = sum(pi * max(rad'.^2 - (cand(:) - c').^2, 0), 2);   % (ncand x ncontacts) -> ncand
pos = [];
for s = 1:nslices
    [best, i] = max(area);
    if isempty(best) || best <= 0, break; end
    pos(end+1) = cand(i); %#ok<AGROW>
    area(abs(cand - cand(i)) < 2 * rmax) = 0;
end
pos = sort(pos);
ns = numel(pos);
h = 0.80 / max(ns, 1);
for s = 1:ns
    axS = axes(fig, 'Position', [0.63 0.12 + (ns - s) * h + 0.06 0.33 h - 0.10], 'Tag', 'ieeglab_slice');
    hold(axS, 'on');
    for k = 1:numel(meshes)
        seg = ieeglab_mesh_slice(meshes{k}.vertices, meshes{k}.faces, ori, pos(s));
        if ~isempty(seg)
            plot(axS, seg(:, other(1)), seg(:, other(2)), 'k', 'LineWidth', 1);
        end
    end
    [P, Cc] = ieeglab_cloud_points(xyz, vals, clim, cmap, 'radius', rmax, 'ori', ori, 'slicepos', pos(s));
    scatter(axS, P(:, other(1)), P(:, other(2)), 6, Cc, '.');
    near = abs(c - pos(s)) < rad;                        % the clouds this plane cuts
    lim1 = [min(xyz(near, other(1)) - rad(near)) max(xyz(near, other(1)) + rad(near))] + [-15 15];
    lim2 = [min(xyz(near, other(2)) - rad(near)) max(xyz(near, other(2)) + rad(near))] + [-15 15];
    axis(axS, 'equal'); xlim(axS, lim1); ylim(axS, lim2);
    box(axS, 'on');
    xlabel(axS, sprintf('%s (mm)', names(other(1))));
    ylabel(axS, sprintf('%s (mm)', names(other(2))));
    title(axS, sprintf('%s = %g mm', names(ax), pos(s)), 'FontWeight', 'normal');
end
end

function [v, desc] = local_named_value(EEG, name, site, sigOnly)
C = EEG.nbchan;
v = nan(C,1);
labels = upper({EEG.chanlocs.labels});
M = [];
if isfield(EEG,'ieeglab') && isfield(EEG.ieeglab,'ccep_matrix'), M = EEG.ieeglab.ccep_matrix; end
if ~isempty(M)
    [ok, why] = ieeglab_matrix_current(EEG);
    if ~ok, error('ieeglab_topoplot:staleMatrix', 'The connectivity matrix is out of date: %s.', why); end
end
switch lower(name)
    case {'in_degree','indegree'}
        if isempty(M), error('ieeglab_topoplot:noMatrix', 'No CCEP matrix; run ieeglab_ccep_matrix first.'); end
        [tf, loc] = ismember(labels, upper(M.channels));
        v(tf) = M.in_degree(loc(tf));
        desc = 'In-degree (stimulation sites evoking a response)';
    case {'n1_amplitude','n1_latency','crp_tr','crp_explained_var','response'}
        if isempty(M), error('ieeglab_topoplot:noMatrix', 'No CCEP matrix; run ieeglab_ccep_matrix first.'); end
        if isempty(site)
            error('ieeglab_topoplot:noSite', '"%s" is per stimulation site; pass ''site'', e.g. ''%s''.', name, M.sites{1});
        end
        r = find(strcmpi(M.sites, site), 1);
        if isempty(r)
            cs = ieeglab_canonical_site({char(site)}, M.channels);
            r = find(strcmpi(M.sites, cs(1)), 1);
        end
        if isempty(r)
            error('ieeglab_topoplot:unknownSite', 'Site "%s" is not in the matrix. Sites: %s', site, strjoin(M.sites, ', '));
        end
        map = struct('n1_amplitude','amplitude_uv', 'n1_latency','latency_ms', ...
                     'crp_tr','tR_ms', 'crp_explained_var','explained_var', 'response','response');
        fld = map.(lower(name));
        if ~isfield(M, fld)
            error('ieeglab_topoplot:metricNotInMatrix', ...
                'The matrix was built from %s results and has no %s.', upper(M.source), fld);
        end
        [tf, loc] = ismember(labels, upper(M.channels));
        row = M.(fld)(r,:);
        if sigOnly && ~strcmp(fld, 'response')
            row(M.response(r,:) ~= 1) = NaN;    % tested, not significant: no N1 to show
        end
        v(tf) = row(loc(tf));
        descs = struct('amplitude_uv','N1 amplitude (\muV)', 'latency_ms','N1 latency (ms)', ...
            'tR_ms','CRP \tau_R (ms)', 'explained_var','CRP explained variance', 'response','Significant response');
        desc = descs.(fld);
        if sigOnly && ~strcmp(fld, 'response'), desc = [desc ', significant responses']; end
    otherwise
        error('ieeglab_topoplot:unknownMetric', ...
            'Unknown metric "%s". Use in_degree, n1_amplitude, n1_latency, crp_tr, crp_explained_var or response.', name);
end
end
