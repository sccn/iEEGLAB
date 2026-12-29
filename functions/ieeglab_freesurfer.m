function [out, com] = ieeglab_freesurfer(t1, outdir, varargin)
% ieeglab_freesurfer() - Build a participant's pial surfaces from the T1 MRI
%                        with FreeSurfer (recon-all).
%
% Usage:
%   ieeglab_freesurfer(t1, outdir)
%   out = ieeglab_freesurfer(t1, outdir, 'threads', 4, 'wait', true)
%
% Inputs:
%   t1      T1-weighted MRI, .nii, .nii.gz or .mgz
%   outdir  folder that receives the surfaces. With
%           <dataset>/derivatives/freesurfer/sub-<label>, iEEGLAB > Choose brain
%           surfaces finds them by itself.
%
% Options:
%   'threads'  processor cores for recon-all. Default 4
%   'fshome'   FreeSurfer folder. Default: the one on the system path, else
%              $FREESURFER_HOME, else the usual places
%   'license'  FreeSurfer license file. Default: $FS_LICENSE, else license.txt
%              in the FreeSurfer folder
%   'workdir'  where recon-all works. Default ~/ieeglab_freesurfer (on Windows,
%              inside Linux: FreeSurfer's links do not work on Windows drives)
%   'wait'     wait for the end (hours). Default false: it goes on by itself
%   'dry'      only write the script. Default false
%
% FreeSurfer runs on Linux and macOS; on Windows it runs in WSL, where it has to
% be installed. It is free, and needs a license file from
% https://surfer.nmr.mgh.harvard.edu/registration.html. One brain takes several
% hours. The MRI is neither moved nor re-centred: the surfaces are in the space
% of this T1, and only line up with electrode coordinates given in that space.
%
% Copied to outdir at the end: surf/ lh and rh .pial, .white and .sulc, mri/T1.mgz and
% aparc+aseg.mgz, and recon-all.log. A run that was stopped starts again from
% the MRI already imported; a finished one is only copied. Files already in
% outdir are never replaced, and nothing starts when it has pial surfaces, or
% while another run works on the same MRI or folder.
%
% What can be checked is checked before starting (FreeSurfer and its license
% are found): these errors come at once, those of recon-all are in the log.
%
% Output:
%   out  struct: files (the two pial surfaces to expect), log, script, command,
%        status (0 when it ended well, [] when it runs on or was not started)
%
% Cedric Cannard, iEEGLAB, 2026

p = inputParser;
p.addParameter('threads', 4, @(v) isnumeric(v) && isscalar(v) && v >= 1 && v == round(v));
p.addParameter('fshome', '');
p.addParameter('license', '');
p.addParameter('workdir', '');
p.addParameter('wait', false);
p.addParameter('dry', false);
p.parse(varargin{:});
o = p.Results;

t1 = char(t1); outdir = char(outdir);
if ~isfile(t1), error('ieeglab_freesurfer:noT1', 'MRI not found: %s', t1); end
if isempty(regexpi(t1, '\.(nii|nii\.gz|mgz)$', 'once'))
    error('ieeglab_freesurfer:format', 'The MRI must be a .nii, .nii.gz or .mgz file, not %s.', t1);
end
if isempty(strtrim(outdir)), error('ieeglab_freesurfer:outdir', 'Give the folder that receives the surfaces.'); end
if ~isfolder(outdir)
    [ok, msg] = mkdir(outdir);
    if ~ok, error('ieeglab_freesurfer:mkdir', 'Cannot create %s: %s', outdir, msg); end
end
outdir = ieeglab_abspath(outdir); t1 = ieeglab_abspath(t1);
have = [dir(fullfile(outdir, '*pial*.gii')); dir(fullfile(outdir, 'surf', '*pial*'))];
if ispc && contains(outdir, '%')
    error('ieeglab_freesurfer:path', 'Windows cannot start the script from a folder with %% in its name: %s', outdir);
end
if ~isempty(have)
    error('ieeglab_freesurfer:exists', ['%s already holds pial surfaces (%s): nothing was done. ' ...
        'Give another folder to build new ones.'], outdir, have(1).name);
end

% One work folder per MRI and participant: two datasets both have a sub-01, and a
% corrected MRI saved under the same name is another MRI
d = dir(t1);
[~, label] = fileparts(outdir);
label = [regexprep(label, '[^\w-]', '_') '_' ieeglab_hash(sprintf('%s|%d|%.0f', t1, d(1).bytes, d(1).datenum * 86400))];
ext = regexprep(lower(regexp(t1, '\.(nii|nii\.gz|mgz)$', 'match', 'once', 'ignorecase')), '^\.', '');
log = fullfile(outdir, 'ieeglab_freesurfer.log');
script = fullfile(outdir, 'ieeglab_freesurfer.sh');
work = char(o.workdir); if isempty(work), work = '$HOME/ieeglab_freesurfer'; else, work = local_quote(local_unix(work)); end
q = @(f) local_quote(local_unix(f));

lines = { ...
    '#!/bin/bash'
    '# Written by iEEGLAB (ieeglab_freesurfer): pial surfaces of one participant with FreeSurfer'
    ['T1=' q(t1)]
    ['OUT=' q(outdir)]
    ['LABEL=' local_quote(label)]
    ['WORK=' work]
    ['ASKED=' q(char(o.fshome))]
    ['LICENSE=' q(char(o.license))]
    ['THREADS=' sprintf('%d', o.threads)]
    ['EXT=' ext]
    'unset LD_LIBRARY_PATH DYLD_LIBRARY_PATH    # MATLAB''s own libraries break other programs'
    'main() {      # read whole before it runs: a new copy of this file does not disturb it'
    '# ---------- one run at a time for this MRI and for this folder ----------'
    'LOCKS=("$WORK/$LABEL.lock" "$OUT/ieeglab_freesurfer.lock")'
    'for k in "${LOCKS[@]}"; do'
    '  pid=$(cat "$k" 2>/dev/null)'
    '  case "$pid" in ""|*[!0-9]*) ;; *)'
    '    if ps -p "$pid" -o args= 2>/dev/null | grep -q ieeglab_freesurfer; then'
    '      echo "[freesurfer] FAILED: already running (process $pid) for this MRI or this folder; see its log, $OUT/ieeglab_freesurfer.log"; return 5'
    '    fi;;'
    '  esac'
    'done'
    'if [ "$1" != check ]; then'
    '  mkdir -p "$WORK"; for k in "${LOCKS[@]}"; do echo $$ > "$k"; done'
    '  trap ''rm -f "${LOCKS[@]}" "$WORK/$LABEL.$EXT"'' EXIT'
    '  exec > >(tee "$OUT/ieeglab_freesurfer.log") 2>&1'
    'fi'
    'fail() { echo "[freesurfer] FAILED: $1"; sleep 1; exit "${2:-1}"; }'
    ''
    '# ---------- FreeSurfer ----------'
    'ONPATH=$(command -v recon-all) && ONPATH=$(dirname "$(dirname "$ONPATH")")'
    'FOUND='
    'if [ -n "$ASKED" ]; then PLACES=("$ASKED"); else'
    '  PLACES=("$ONPATH" "$FREESURFER_HOME" /usr/local/freesurfer /usr/local/freesurfer/* /opt/freesurfer /opt/freesurfer/* /Applications/freesurfer /Applications/freesurfer/* "$HOME/freesurfer")'
    'fi'
    'for d in "${PLACES[@]}"; do'
    '  if [ -n "$d" ] && [ -x "$d/bin/recon-all" ] && [ -f "$d/SetUpFreeSurfer.sh" ]; then FOUND=$d; break; fi'
    'done'
    '[ -n "$FOUND" ] || fail "FreeSurfer was not found. Install it from https://surfer.nmr.mgh.harvard.edu/fswiki/rel7downloads (on Windows, inside WSL), or give its folder." 3'
    'export FREESURFER_HOME=$FOUND'
    'for f in "$LICENSE" "$FS_LICENSE" "$FOUND/license.txt" "$FOUND/.license"; do'
    '  if [ -n "$f" ] && [ -f "$f" ]; then export FS_LICENSE=$f; OK=1; break; fi'
    'done'
    '[ -n "$OK" ] || fail "FreeSurfer needs a license file (free): https://surfer.nmr.mgh.harvard.edu/registration.html, saved as $FOUND/license.txt" 4'
    'mkdir -p "$WORK" || fail "cannot create $WORK"'
    'case "$WORK" in *[[:space:]]*) fail "FreeSurfer cannot work in a folder with a space in its name: $WORK. Give another one (workdir)." 6;; esac'
    '[ "$1" = check ] && return 0'
    'export SUBJECTS_DIR=$WORK'
    '. "$FOUND/SetUpFreeSurfer.sh"'
    'export SUBJECTS_DIR=$WORK PATH="$FOUND/bin:$PATH"       # the set-up script can change them'
    ''
    '# ---------- surfaces ----------'
    'S=$WORK/$LABEL'
    'echo "[freesurfer] $(date): $FOUND, $THREADS core(s), working in $S"'
    'if [ -f "$S/scripts/recon-all.done" ] && [ -e "$S/surf/lh.pial" ] && [ -e "$S/surf/rh.pial" ]; then'
    '  echo "[freesurfer] Already built: copying."'
    'elif [ -f "$S/mri/orig/001.mgz" ]; then'
    '  echo "[freesurfer] Starting again a run that was stopped."'
    '  recon-all -s "$LABEL" -sd "$WORK" -all -no-isrunning -openmp "$THREADS" || fail "recon-all stopped with an error; see $S/scripts/recon-all.log"'
    'else'
    '  [ -e "$S" ] && fail "$S exists without an MRI in it: remove it and start again"'
    '  IN=$WORK/$LABEL.$EXT; cp "$T1" "$IN" || fail "cannot copy the MRI to $WORK"     # recon-all stops at a space in the MRI path'
    '  recon-all -i "$IN" -s "$LABEL" -sd "$WORK" -all -openmp "$THREADS" || fail "recon-all stopped with an error; see $S/scripts/recon-all.log"'
    'fi'
    ''
    '# ---------- copy: files, not links (lh.pial is a link since FreeSurfer 7); both pials last ----------'
    'mkdir -p "$OUT/surf" "$OUT/mri" || fail "cannot write in $OUT"'
    'for f in surf/lh.white surf/rh.white surf/lh.sulc surf/rh.sulc mri/T1.mgz mri/aparc+aseg.mgz scripts/recon-all.log; do'
    '  t=$f; [ "$f" = scripts/recon-all.log ] && t=recon-all.log'
    '  if [ -e "$S/$f" ] && [ ! -e "$OUT/$t" ]; then cp -L "$S/$f" "$OUT/$t" || fail "cannot copy $f"; fi'
    'done'
    'if [ -e "$OUT/surf/lh.pial" ] || [ -e "$OUT/surf/rh.pial" ]; then fail "$OUT/surf received pial surfaces meanwhile: not replaced"; fi'
    'for h in lh rh; do cp -L "$S/surf/$h.pial" "$OUT/surf/$h.tmp" || fail "no $h.pial was made"; done'
    'for h in lh rh; do mv "$OUT/surf/$h.tmp" "$OUT/surf/$h.pial" || fail "cannot write $h.pial"; done'
    'echo "[freesurfer] $(date): DONE. Pial surfaces in $OUT/surf"'
    'sleep 1'
    '}'
    'main "$@"; exit' };
fid = fopen(script, 'w', 'n', 'UTF-8');
if fid < 0, error('ieeglab_freesurfer:write', 'Cannot write in %s', outdir); end
fprintf(fid, '%s\n', lines{:});
fclose(fid);

run = ['bash ' q(script)]; first = run;
if ispc
    % cmd.exe quoting, not the shell's: the script takes no argument but its own path
    run = sprintf('wsl.exe -e bash "%s"', local_unix(script)); first = run;
    if ~o.wait, run = ['start "iEEGLAB FreeSurfer" /min ' run]; end
elseif ~o.wait
    run = ['nohup ' run ' > /dev/null 2>&1 &'];
end
out = struct('files', {{fullfile(outdir, 'surf', 'lh.pial'), fullfile(outdir, 'surf', 'rh.pial')}}, ...
    'log', log, 'script', script, 'command', run, 'status', []);
args = '';
for f = {'threads', 'fshome', 'license', 'workdir', 'wait'}
    v = o.(f{1});
    if any(strcmp(p.UsingDefaults, f{1})), continue; end
    if ischar(v) || isstring(v), s = ['''' strrep(char(v), '''', '''''') '''']; elseif islogical(v), s = mat2str(v); else, s = sprintf('%g', v); end
    args = [args sprintf(', ''%s'', %s', f{1}, s)]; %#ok<AGROW>
end
com = sprintf('ieeglab_freesurfer(''%s'', ''%s''%s);', strrep(t1, '''', ''''''), strrep(outdir, '''', ''''''), args);
if o.dry, return; end

if ispc
    [bad, ~] = system('wsl.exe -e bash -c "exit 0"');
    if bad
        error('ieeglab_freesurfer:noWSL', ['FreeSurfer runs on Linux and macOS. On Windows, install WSL first ' ...
            '(in PowerShell: wsl --install), then FreeSurfer inside it.']);
    end
end
% What would stop it at once is said here, not in a log that nobody reads
[bad, txt] = system([regexprep(first, ' $', '') ' check']);
if bad
    ids = {'notFound', 'license', 'running', 'workdir'};           % exit codes 3 to 6
    id = 'start'; if bad >= 3 && bad <= 6, id = ids{bad - 2}; end
    last = regexp(txt, '\[freesurfer\] FAILED: ([^\r\n]*)', 'tokens', 'once');
    if isempty(last), last = {strtrim(txt)}; end
    error(['ieeglab_freesurfer:' id], 'FreeSurfer was not started: %s', last{1});
end
if o.wait
    fprintf('[freesurfer] recon-all takes several hours. Log: %s\n', log);
    [out.status, txt] = system(run);
    if out.status ~= 0
        last = regexp(txt, '\[freesurfer\] FAILED: ([^\r\n]*)', 'tokens', 'once');
        if isempty(last), last = {strtrim(txt)}; end
        error('ieeglab_freesurfer:failed', 'No surfaces were built. %s\nLog: %s', last{1}, log);
    end
    fprintf('[freesurfer] Done: %s\n', strjoin(out.files, ', '));
else
    bad = system(run);
    if bad, error('ieeglab_freesurfer:start', 'FreeSurfer could not be started: %s', run); end
    fprintf(['[freesurfer] Started: several hours, in its own window or in the background; MATLAB can be closed.\n' ...
             '             Log: %s\n             When the log says DONE: iEEGLAB > Choose brain surfaces.\n'], log);
end
end

function f = local_unix(f)
% The path as bash sees it; on Windows, drives are under /mnt in WSL
f = char(f);
if ~ispc || isempty(f), return; end
if ~isempty(regexp(f, '^[/~]', 'once')) && ~startsWith(f, '//'), return; end    % a Linux path, inside WSL
if startsWith(f, {'\\', '//'})
    error('ieeglab_freesurfer:network', 'WSL does not see network folders: copy the data to a local drive (%s).', f);
end
f = strrep(f, '\', '/');
d = regexp(f, '^([A-Za-z]):(.*)$', 'tokens', 'once');
if ~isempty(d), f = ['/mnt/' lower(d{1}) d{2}]; end
end

function s = local_quote(s)
% One bash word, whatever the path holds
s = ['''' strrep(s, '''', '''\''''') ''''];
end
