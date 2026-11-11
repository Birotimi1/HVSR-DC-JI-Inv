load('/expanse/lustre/projects/syu127/brotimi/HVSR-Joint-Inversion/DATA/sta_datapack.mat','sta');
n = length(sta);

fprintf('\n=== PHASE VELOCITY ===\n');
fprintf('station,lat,lon,period_s,phase_vel_kmps,sigma_kmps\n');
for is = 1:n
    if ~isstruct(sta(is).cph) || ~isfield(sta(is).cph,'T') || isempty(sta(is).cph.T), continue; end
    T=sta(is).cph.T(:); obs=sta(is).cph.obs(:); sig=sta(is).cph.sig(:);
    for ip=1:length(T)
        if isnan(T(ip))||isnan(obs(ip)), continue; end
        fprintf('%s,%.4f,%.4f,%.4f,%.4f,%.6f\n',sta(is).name,sta(is).lat,sta(is).lon,T(ip),obs(ip),sig(ip));
    end
end

fprintf('\n=== GROUP VELOCITY ===\n');
fprintf('station,lat,lon,period_s,group_vel_kmps,sigma_kmps\n');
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
    nc=0; nu=0; cs1=NaN; cs2=NaN; us1=NaN; us2=NaN;
    if isstruct(sta(is).cph)&&isfield(sta(is).cph,'T')&&~isempty(sta(is).cph.T)
        nc=sum(~isnan(sta(is).cph.obs)); cs1=min(sta(is).cph.sig); cs2=max(sta(is).cph.sig);
    end
    if isstruct(sta(is).ugr)&&isfield(sta(is).ugr,'T')&&~isempty(sta(is).ugr.T)
        nu=sum(~isnan(sta(is).ugr.obs)); us1=min(sta(is).ugr.sig); us2=max(sta(is).ugr.sig);
    end
    fprintf('%-12s cph: %3d pts sig=[%.6f,%.6f]  ugr: %3d pts sig=[%.6f,%.6f]\n',sta(is).name,nc,cs1,cs2,nu,us1,us2);
end
