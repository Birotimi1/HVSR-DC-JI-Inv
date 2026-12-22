function [exe, digest] = hbi_hvf_executable(recheck)
%HBI_HVF_EXECUTABLE Resolve and verify the real64 build used by this worker.
% exe is an absolute path. digest is the SHA-256 recorded by the builder.
% recheck=true forces verification at launch, even in a reused MATLAB session.
persistent verified
if nargin < 1, recheck = false; end
bin = getenv('HBI_HVF_BIN');
if isempty(bin)
    [rc, exe] = system('command -v HVf_real64');
    if rc ~= 0, exe = ''; end
    exe = strtrim(exe);
else
    exe = fullfile(bin, 'HVf_real64');
end
record = [exe '.sha256'];
if ~startsWith(exe, '/') || ~isfile(exe) || ~isfile(record)
    error('HBI:MissingHVfBuild', ['Build HVf_real64 with Codes/HBI/build_hvf_real64.sh ' ...
        'and set HBI_HVF_BIN to its absolute directory. Both the executable and .sha256 are required.']);
end

% Avoid a shell checksum process per MCMC proposal. Recheck changed files.
stamp = [dir(exe); dir(record)];
key = {exe, [stamp.bytes], [stamp.datenum]};
if ~recheck && ~isempty(verified) && isequal(verified.key, key)
    digest = verified.digest;
    return
end
line = strtrim(fileread(record));
digest = regexp(line, '^[a-f0-9]{64}(?=\s+HVf_real64$)', 'match', 'once');
arg = hbi_shell_quote(exe);
[rc, actual] = system(['test -x ' arg ' && (if command -v sha256sum >/dev/null 2>&1; ' ...
    'then sha256sum; else shasum -a 256; fi) < ' arg]);
if rc ~= 0 || isempty(digest) || ~strcmp(strtok(actual), digest)
    error('HBI:InvalidHVfBuild', 'Cannot verify %s. Rerun build_hvf_real64.sh.', exe);
end
if ~recheck && ~isempty(verified) && strcmp(verified.key{1}, exe) && ~strcmp(verified.digest, digest)
    error('HBI:HVfBuildChanged', 'HVf changed during this run. Restart with a fresh chain directory.');
end
verified.key = key;
verified.digest = digest;
end
