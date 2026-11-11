load('/expanse/lustre/projects/syu127/brotimi/HVSR-Joint-Inversion/DATA/sta_datapack.mat','sta');
n = length(sta);

fprintf('\n=== HVSR ===\n');
fprintf('station,lat,lon,freq_hz,hvsr_obs,sigma\n');
for is = 1:n
    if ~isstruct(sta(is).hvsr) || ~isfield(sta(is).hvsr,'f') || isempty(sta(is).hvsr.f), continue; end
    f=sta(is).hvsr.f(:); obs=sta(is).hvsr.obs(:); sig=sta(is).hvsr.sig(:);
    for ip=1:length(f)
        if isnan(f(ip))||isnan(obs(ip)), continue; end
        fprintf('%s,%.4f,%.4f,%.6f,%.6f,%.6f\n',sta(is).name,sta(is).lat,sta(is).lon,f(ip),obs(ip),sig(ip));
    end
end

fprintf('\n=== ELLIPTICITY ===\n');
fprintf('station,lat,lon,period_s,ellip_obs,sigma\n');
for is = 1:n
    if ~isstruct(sta(is).ellip) || ~isfield(sta(is).ellip,'T') || isempty(sta(is).ellip.T), continue; end
    T=sta(is).ellip.T(:); obs=sta(is).ellip.obs(:); sig=sta(is).ellip.sig(:);
    for ip=1:length(T)
        if isnan(T(ip))||isnan(obs(ip)), continue; end
        fprintf('%s,%.4f,%.4f,%.4f,%.6f,%.6f\n',sta(is).name,sta(is).lat,sta(is).lon,T(ip),obs(ip),sig(ip));
    end
end

fprintf('\n=== PHASE VELOCITY ===\n');
fprintf('station,lat,lon,period_s,phase_vel_kmps,sigma\n');
for is = 1:n
    if ~isstruct(sta(is).cph) || ~isfield(sta(is).cph,'T') || isempty(sta(is).cph.T), continue; end
    T=sta(is).cph.T(:); obs=sta(is).cph.obs(:); sig=sta(is).cph.sig(:);
    for ip=1:length(T)
        if isnan(T(ip))||isnan(obs(ip)), continue; end
        fprintf('%s,%.4f,%.4f,%.4f,%.4f,%.6f\n',sta(is).name,sta(is).lat,sta(is).lon,T(ip),obs(ip),sig(ip));
    end
end

fprintf('\n=== GROUP VELOCITY ===\n');
fprintf('station,lat,lon,period_s,group_vel_kmps,sigma\n');
for is = 1:n
    if ~isstruct(sta(is).ugr) || ~isfield(sta(is).ugr,'T') || isempty(sta(is).ugr.T), continue; end
    T=sta(is).ugr.T(:); obs=sta(is).ugr.obs(:); sig=sta(is).ugr.sig(:);
    for ip=1:length(T)
        if isnan(T(ip))||isnan(obs(ip)), continue; end
        fprintf('%s,%.4f,%.4f,%.4f,%.4f,%.6f\n',sta(is).name,sta(is).lat,sta(is).lon,T(ip),obs(ip),sig(ip));
    end
end

fprintf('\n=== SUMMARY ===\n');
for is = 1:n
    nh=0; ne=0; nc=0; nu=0;
    hs1=NaN; hs2=NaN; es1=NaN; es2=NaN; cs1=NaN; cs2=NaN; us1=NaN; us2=NaN;
    if isstruct(sta(is).hvsr)&&isfield(sta(is).hvsr,'f')&&~isempty(sta(is).hvsr.f)
        nh=sum(~isnan(sta(is).hvsr.obs)); hs1=min(sta(is).hvsr.sig); hs2=max(sta(is).hvsr.sig);
    end
    if isstruct(sta(is).ellip)&&isfield(sta(is).ellip,'T')&&~isempty(sta(is).ellip.T)
        ne=sum(~isnan(sta(is).ellip.obs)); es1=min(sta(is).ellip.sig); es2=max(sta(is).ellip.sig);
    end
    if isstruct(sta(is).cph)&&isfield(sta(is).cph,'T')&&~isempty(sta(is).cph.T)
        nc=sum(~isnan(sta(is).cph.obs)); cs1=min(sta(is).cph.sig); cs2=max(sta(is).cph.sig);
    end
    if isstruct(sta(is).ugr)&&isfield(sta(is).ugr,'T')&&~isempty(sta(is).ugr.T)
        nu=sum(~isnan(sta(is).ugr.obs)); us1=min(sta(is).ugr.sig); us2=max(sta(is).ugr.sig);
    end
    fprintf('%-12s hvsr:%3d sig=[%.6f,%.6f]  ellip:%3d sig=[%.6f,%.6f]  cph:%3d sig=[%.6f,%.6f]  ugr:%3d sig=[%.6f,%.6f]\n',...
        sta(is).name,nh,hs1,hs2,ne,es1,es2,nc,cs1,cs2,nu,us1,us2);
end
exit;
