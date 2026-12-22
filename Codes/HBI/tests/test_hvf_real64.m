function test_hvf_real64(runNative)
%TEST_HVF_REAL64 Regression checks for the MATLAB/HV-DFA boundary on Unix.
% runNative=true also tests installed HVf and CPS with a synthetic model.
% M rows are [thickness km, Vp km/s, Vs km/s, density g/cm^3].
% f is frequency (Hz), T is period (s), v is dimensionless H/V.
if nargin < 1, runNative = false; end
M = [0.3 1.8 0.7 1.8; 7 5 2.9 2.6; 0 6.2 3.5 2.8];
if runNative
    hbi_hvf_executable(true);
    [f,v] = calc_HVf_SW_BW_damp(M,10,0.16,0.5,10,10,1000,1e-4,1e-3,1e-3);
    assert(max(abs(f-logspace(log10(0.16),log10(0.5),10)')) < 1e-9);
    assert(all(isfinite(v) & v > 0) && abs(v(1)-1.52321) < 0.005);
    T = [2;3;5];
    [v,~,status] = forward_ellipticity(M,T,struct());
    assert(status == 0 && all(isfinite(v) & v > 0));
    for kind = {'C','U'}
        c = dispR_surf96(T,M,0,kind{1});
        assert(numel(c) == numel(T) && all(isfinite(c) & c > 0));
    end
end

% Simulate faults without external programs, station data or a live chain.
root = [tempname ' HBI''s checks'];
mkdir(root);
old = {pwd, path, getenv('PATH'), getenv('HBI_HVF_BIN'), getenv('HBI_TEST_CASE'), rng};
cleanup = onCleanup(@() restore(root, old)); %#ok<NASGU>
cd(root);
rng(51);
setenv('HBI_HVF_BIN',root);
put('model.txt','caller model');
put('report.dat','caller report');
put('HV.dat','caller output');
put('HVf','#!/bin/sh');
must_fail(@() hbi_hvf_executable(true), 'HBI:MissingHVfBuild');

% The real solver can return zero and plausible amplitudes after cancellation.
put('HVf_real64', strjoin({ ...
    '#!/bin/sh'
    'test -s model.txt || exit 10'
    'case " $* " in *" -rep "*) ;; *) exit 11;; esac'
    ': > report.dat'
    'case "$HBI_TEST_CASE" in'
    '  exit) exit 42;;'
    '  no_report) rm report.dat;;'
    '  rayleigh) echo "Cancel Rayleigh at 0 -th Freq. 0 , Mode 3" > report.dat;;'
    '  love) echo "Cancel Love at 4 -th Freq." > report.dat;;'
    '  dispersion) echo "Problems with dispersion curves calculations" > report.dat;;'
    '  short) echo "1 2"; exit 0;;'
    '  extra) echo "1 2 2 3 4 4 8 5 16 6 bad"; exit 0;;'
    '  grid) echo "1 2 2 3 2 4 8 5 16 6"; exit 0;;'
    '  gap) echo "1 2 2 3 4 NaN 8 5 16 6"; exit 0;;'
    '  zero) echo "1 2 2 3 4 0 8 5 16 6"; exit 0;;'
    'esac'
    'echo "1 2 2 3 4 4 8 5 16 6"'}, newline));
rc = system(['chmod +x HVf_real64 && (' ...
    'if command -v sha256sum >/dev/null 2>&1; then sha256sum HVf_real64; ' ...
    'else shasum -a 256 HVf_real64; fi) > HVf_real64.sha256']);
assert(rc == 0);
hbi_hvf_executable(true);
cfg.hvsr.nf = 5;
cfg.ellip.nf = 5;
f = [0.5;1;1.5;2;3;4;8;16;17];
setenv('HBI_TEST_CASE','valid');
[v,~,status] = forward_hvsr_dfa_damp(M,f,cfg);
assert(status == 0 && all(isnan(v([1 end]))));
assert(max(abs(v([2 4 6 7 8]) - (2:6)')) < 1e-12);
[~,v] = calc_HVf_SW_BW(M,5,1,16,1,0,100);
assert(isequal(v,(2:6)'));

for fault = {'gap','zero'}
    setenv('HBI_TEST_CASE',fault{1});
    [v,~,status] = forward_hvsr_dfa_damp(M,f,cfg);
    assert(status == 0 && all(isfinite(v(2:4))) && all(isnan(v(5:end))));
end
for fault = {'exit','no_report','rayleigh','love','dispersion','short','extra','grid'}
    setenv('HBI_TEST_CASE',fault{1});
    [v,~,status,msg] = forward_hvsr_dfa_damp(M,f,cfg);
    assert(status == 1 && all(isnan(v)) && ~isempty(msg), fault{1});
    [v,~,status] = forward_ellipticity(M,1./f,cfg);
    assert(status == 1 && all(isnan(v)), fault{1});
end
assert(strcmp(strtrim(fileread('model.txt')),'caller model'));
assert(strcmp(strtrim(fileread('report.dat')),'caller report'));
assert(strcmp(strtrim(fileread('HV.dat')),'caller output'));

% A failed SURF96 command must leave caller files alone and never read
% either a stale result or plausible output from the failed process.
put('start.mod','caller model');
put('temp.dsp','caller dispersion');
put('surf96',sprintf('#!/bin/sh\necho "SURF96 R C X   0   1.0 2.0 0.1" > temp.dsp\nexit 42'));
assert(system('chmod +x surf96') == 0);
setenv('PATH',[root pathsep old{3}]);
must_fail(@() dispR_surf96(1,M,0,'C'),'HBI:Surf96Failed');
assert(strcmp(strtrim(fileread('start.mod')),'caller model'));
assert(strcmp(strtrim(fileread('temp.dsp')),'caller dispersion'));
setenv('PATH',old{3});

% Unknown/different builds cannot resume a chain. A damaged binary must
% stop setup and direct forward calls, even if PATH has another installation.
data.hvsr = struct('f',f,'obs',ones(size(f)),'sig',0.1*ones(size(f)));
prior = c1_define_hbi_prior(data);
setenv('HBI_TEST_CASE','rayleigh');
model = c2_initialize_hbi_model(prior);
[~,parts,~,~,counts] = c3_compute_likelihood_damp(model.theta,model.sigma_e,data,prior);
assert(parts(1) == -1e10 && counts(1) == 0);
for checkpoint = {struct(),struct('hvf_sha256','other')}
    save_checkpoint(checkpoint{1});
    must_fail(@() c7_run_mcmc_cyclic_damp(data,prior),'HBI:HVfCheckpointMismatch');
end
put('HVf_real64','#!/bin/sh');
must_fail(@() forward_hvsr_dfa_damp(M,f,cfg),'HBI:InvalidHVfBuild');
fprintf('HVf regression checks passed (native smoke test = %d).\n',runNative);
end

function save_checkpoint(checkpoint)
save('checkpoint.mat','checkpoint');
end

function put(name,body)
fid = fopen(name,'w');
assert(fid >= 0);
fprintf(fid,'%s\n',body);
fclose(fid);
end

function must_fail(call, identifier)
try
    call();
catch err
    if strcmp(err.identifier,identifier), return; end
    rethrow(err);
end
error('Expected %s.',identifier);
end

function restore(root,old)
cd(old{1});
path(old{2});
setenv('PATH',old{3});
setenv('HBI_HVF_BIN',old{4});
setenv('HBI_TEST_CASE',old{5});
rng(old{6});
rmdir(root,'s');
end
