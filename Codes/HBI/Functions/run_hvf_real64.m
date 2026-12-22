function [freq, hv] = run_hvf_real64(model, nf, fmin, fmax, nmr, nml, varargin)
%RUN_HVF_REAL64 Call HV-DFA on a private logarithmic frequency grid.
% model rows are thickness (km), Vp and Vs (km/s), density (g/cm^3).
% nf samples span fmin to fmax (Hz). nmr/nml count Rayleigh/Love modes.
% Optional arguments are nks (body-wave quadrature count), then prec
% (slowness tolerance), apsv and ash (dimensionless damping factors).
% freq is in Hz. hv is dimensionless and NaN from the first invalid sample.
exe = hbi_hvf_executable();
work = tempname;
[ok, msg] = mkdir(work);
if ~ok, error('HBI:HVfScratch', '%s', msg); end
cleanup = onCleanup(@() rmdir(work, 's')); %#ok<NASGU>
write_model(fullfile(work, 'model.txt'), model);

% Run in a subshell. The MATLAB working directory and other chains' files
% never change. Keep -hv last so that stdout contains only frequency/HV pairs.
args = sprintf(' -f model.txt -nf %d -fmin %.12g -fmax %.12g -nmr %d -nml %d', ...
    nf, fmin, fmax, nmr, nml);
if ~isempty(varargin)
    args = [args sprintf(' -nks %d', varargin{1})];
end
if numel(varargin) == 4
    args = [args sprintf(' -prec %.12g -apsv %.12g -ash %.12g', varargin{2:4})];
end
cmd = ['cd ' hbi_shell_quote(work) ' && ' hbi_shell_quote(exe) args ...
    ' -logsam -rep -ph -gr -hv > HV.dat'];
[rc, diagnostic] = system(cmd);
if rc == 126 || rc == 127
    error('HBI:HVfLaunch', 'Cannot launch %s. %s', exe, diagnostic);
elseif rc ~= 0
    error('HBI:HVfFailed', 'HVf exited with status %d. %s', rc, diagnostic);
end

% Exit zero and finite amplitudes can accompany an aborted mode search.
% Even an index of zero invalidates the run. Never infer a cutoff from it.
report = fullfile(work, 'report.dat');
if ~isfile(report)
    error('HBI:HVfFailed', 'Missing HVf report.dat.');
end
problem = regexpi(fileread(report), ...
    'cancel\s+(rayleigh|love)[^\r\n]*|problems\s+with\s+dispersion\s+curves[^\r\n]*', 'match', 'once');
if ~isempty(problem)
    error('HBI:HVfFailed', 'HVf dispersion failure. %s', strtrim(problem));
end

% Accept both flat and newline-delimited pairs. Do not sort, deduplicate,
% extrapolate or bridge a hole in the native calculation.
raw = fileread(fullfile(work, 'HV.dat'));
[a, count, ~, next] = sscanf(raw, '%f');
if count ~= 2*nf || ~isempty(strtrim(raw(next:end)))
    error('HBI:HVfFailed', 'Expected exactly %d HVf frequency/amplitude pairs.', nf);
end
freq = a(1:2:end);
hv = a(2:2:end);
if any(~isfinite(freq) | freq <= 0) || any(diff(freq) <= 0)
    error('HBI:HVfFailed', 'HVf returned an invalid frequency grid.');
end
firstBad = find(~isfinite(hv) | hv <= 0, 1);
if ~isempty(firstBad)
    hv(firstBad:end) = NaN;
end
end

function write_model(file, model)
% Preserve the original conversion to SI and two-decimal file precision.
fid = fopen(file, 'w');
if fid < 0, error('HBI:HVfScratch', 'Cannot create %s.', file); end
closeFile = onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid, '%d\n', size(model,1));
fprintf(fid, '%8.2f %8.2f %8.2f %8.2f\n', (1000*model)');
if ~isempty(ferror(fid)), error('HBI:HVfScratch', 'Cannot write %s.', file); end
end
