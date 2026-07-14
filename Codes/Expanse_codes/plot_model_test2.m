%% Plot all stations - uncorrelated results
% Blue=Mean, Red=MAP, Black solid=Median
clear; close all;

results_dir = '/Volumes/AS-Filer/EES/jbrussel/SharedData/HVSR-Joint-Inversion/Results_and_Figures/real_data_results/uncorrelated_results';
addpath('/Volumes/AS-Filer/EES/jbrussel/SharedData/HVSR-Joint-Inversion/Figure_codes/functions');

clr_mean = [0.1 0.3 0.9];
clr_map  = [0.9 0.0 0.0];
clr_med  = [0.0 0.0 0.0];

sta_dirs = dir(results_dir);
sta_dirs = sta_dirs([sta_dirs.isdir] & ~ismember({sta_dirs.name},{'.','..','Figures','Figures_LogL'}));

line_filter = 'all';
switch lower(line_filter)
    case 'w', sta_dirs = sta_dirs(cellfun(@(x) any(x(1) == 'W'), {sta_dirs.name}));
    case 'd', sta_dirs = sta_dirs(cellfun(@(x) any(x(1) == 'D'), {sta_dirs.name}));
    case 'e', sta_dirs = sta_dirs(cellfun(@(x) any(x(1) == 'E'), {sta_dirs.name}));
end

re_run = true;

for ista = 1:length(sta_dirs)
    test_name = sta_dirs(ista).name;
    savedir = fullfile(results_dir, 'Figures', test_name);

    if ~re_run && exist(savedir,'dir')
        last_fig = fullfile(savedir, sprintf('%s_brennan_deep.png', test_name));
        if exist(last_fig,'file')
            fprintf('Skipping %s: already processed\n', test_name);
            continue;
        end
    end

    %% Flexible file search: chain subdirs first, then flat
    files = [];
    for c = 1:10
        cdir = fullfile(results_dir, test_name, sprintf('chain%02d', c));
        if exist(cdir, 'dir')
            cf = dir(fullfile(cdir, 'hbi_uncorr_*.mat'));
            cf = cf(~contains({cf.name}, 'checkpoint'));
            if ~isempty(cf), files = [files; cf(1)]; end
        end
    end
    if isempty(files)
        fp = fullfile(results_dir, test_name, 'hbi_uncorr_*.mat');
        files = dir(fp);
        files = files(~contains({files.name}, 'checkpoint'));
    end
    n_files = length(files);
    if n_files == 0, fprintf('Skipping %s: no chain files\n', test_name); continue; end
    fprintf('\n=== %s (%d/%d): %d chains ===\n', test_name, ista, length(sta_dirs), n_files);

    %% Collate chains
    all_theta = []; all_sigma = []; all_logL = [];
    all_pred_hvsr = []; all_pred_ellip = []; all_pred_cph = []; all_pred_ugr = [];

    for k = 1:n_files
        tmp = load(fullfile(files(k).folder, files(k).name));
        r = tmp.results;
        th = []; sg = []; lg = [];
        if isfield(r,'samples_theta'), th = r.samples_theta;
        elseif isfield(r,'all_theta'), th = r.all_theta; end
        if isfield(r,'samples_sigma'), sg = r.samples_sigma;
        elseif isfield(r,'all_sigma'), sg = r.all_sigma; end
        if isfield(r,'samples_logL'), lg = r.samples_logL(:);
        elseif isfield(r,'all_logL'), lg = r.all_logL(:); end
        if isempty(th), continue; end
        all_theta = [all_theta; th];
        all_sigma = [all_sigma; sg];
        all_logL  = [all_logL;  lg];
        if isfield(r,'samples_pred_hvsr'),  all_pred_hvsr  = [all_pred_hvsr;  r.samples_pred_hvsr];  end
        if isfield(r,'samples_pred_ellip'), all_pred_ellip = [all_pred_ellip; r.samples_pred_ellip]; end
        if isfield(r,'samples_pred_cph'),   all_pred_cph   = [all_pred_cph;   r.samples_pred_cph];   end
        if isfield(r,'samples_pred_ugr'),   all_pred_ugr   = [all_pred_ugr;   r.samples_pred_ugr];   end
        if ~exist('prior','var')
            if isfield(r,'prior'), prior = r.prior; elseif isfield(tmp,'prior'), prior = tmp.prior; end
            if isfield(tmp,'data'), data = tmp.data; elseif isfield(r,'data'), data = r.data; end
        end
    end

    theta = all_theta; logL = all_logL;
    Nmods = size(theta, 1);
    if Nmods == 0, fprintf('Skipping %s: 0 valid samples\n', test_name); clear prior data; continue; end
    fprintf('  Total samples: %d\n', Nmods);

    has_pred_hvsr  = ~isempty(all_pred_hvsr);
    has_pred_ellip = ~isempty(all_pred_ellip);
    has_pred_cph   = ~isempty(all_pred_cph);
    has_pred_ugr   = ~isempty(all_pred_ugr);
    pred = struct();
    if has_pred_hvsr,  pred.hvsr  = all_pred_hvsr;  end
    if has_pred_ellip, pred.ellip = all_pred_ellip; end
    if has_pred_cph,   pred.cph   = all_pred_cph;   end
    if has_pred_ugr,   pred.ugr   = all_pred_ugr;   end

    %% Compute Vs profiles
    idx_h = prior.idx.h; idx_vs = prior.idx.vs;
    h = theta(:,idx_h); vs = theta(:,idx_vs);
    zmax = sum(prior.bounds.upper(idx_h));
    vsmax = max(prior.bounds.upper(idx_vs));
    zmax_actual = max(sum(h,2));
    dz = 1/1000;
    zinterp = 0:dz:zmax; nz = length(zinterp);
    L_norm = exp(logL - max(logL));
    logL_thresh = prctile(logL,25);
    [~, ibest] = max(logL);
    [~, isrt] = sort(logL);
    above = logL >= logL_thresh;

    map_ifaces  = cumsum(h(ibest,:));
    mean_ifaces = cumsum(mean(h(above,:), 1));
    med_ifaces  = cumsum(median(h(above,:), 1));

    vs_mod = nan(Nmods,nz); z_mod = nan(Nmods,nz); posterior_mod = zeros(Nmods,nz);
    for imod = 1:Nmods
        Igood = theta(imod,:) >= prior.bounds.lower' & theta(imod,:) <= prior.bounds.upper';
        Igood_vs = Igood(idx_vs); Igood_h = [Igood(idx_h), true];
        prior_mod = Igood_h(:) .* Igood_vs(:);
        hmod = [h(imod,:)'; zmax-sum(h(imod,:),2)];
        vsmod = vs(imod,:)';
        modn = [hmod, vsmod*0, vsmod, prior_mod];
        mod_int = layerizemod_interp(modn, zinterp);
        mod_int.prior = mod_int.rho;
        vs_mod(imod,:) = mod_int.vs; z_mod(imod,:) = mod_int.z;
        posterior_mod(imod,:) = L_norm(imod) .* mod_int.prior;
    end

    mean_vs = mean(vs_mod(above,:), 1, 'omitnan');
    map_vs  = vs_mod(ibest,:);

    %% Likelihood-weighted Brennan heatmap
    dvs_brennan = 0.1;
    Xvs = 0:dvs_brennan:vsmax*1.05;
    nXvs = length(Xvs);
    vs_edges_bren = [Xvs, Inf];
    hmap = zeros(nz, nXvs);
    for iz = 1:nz
        ind = discretize(vs_mod(:,iz), vs_edges_bren);
        for imod = 1:Nmods
            if ~isnan(ind(imod)) && ind(imod) <= nXvs
                hmap(iz, ind(imod)) = hmap(iz, ind(imod)) + L_norm(imod);
            end
        end
    end
    row_sums = sum(hmap, 2);
    row_sums(row_sums == 0) = 1;
    hmap = hmap ./ row_sums;
    hmap_log = log(hmap); hmap_log(isinf(hmap_log)) = -20;

    %% Marginal PDF
    dvs_pdf = 25/1000;
    vs_edges = 0:dvs_pdf:vsmax*1.05;
    vs_vec = 0.5*(vs_edges(1:end-1)+vs_edges(2:end));
    marginal_pdf = zeros(nz, length(vs_vec));
    for ilay = 1:nz
        ind_bin = discretize(vs_mod(:,ilay), vs_edges);
        marg = zeros(size(vs_vec));
        for ii = 1:Nmods
            if ~isnan(ind_bin(ii)), marg(ind_bin(ii)) = marg(ind_bin(ii)) + posterior_mod(ii,ilay); end
        end
        rs = sum(marg); if rs > 0, marginal_pdf(ilay,:) = marg/rs; end
    end

    valid_rows = sum(marginal_pdf,2) > 0;
    med_vs = nan(1,nz); l95_vs = nan(1,nz); u95_vs = nan(1,nz);
    l68_vs = nan(1,nz); u68_vs = nan(1,nz);
    if any(valid_rows)
        med_vs(valid_rows) = pdf_prctile(marginal_pdf(valid_rows,:), vs_vec, 50);
        l95_vs(valid_rows) = pdf_prctile(marginal_pdf(valid_rows,:), vs_vec, 2.5);
        u95_vs(valid_rows) = pdf_prctile(marginal_pdf(valid_rows,:), vs_vec, 97.5);
        l68_vs(valid_rows) = pdf_prctile(marginal_pdf(valid_rows,:), vs_vec, 16);
        u68_vs(valid_rows) = pdf_prctile(marginal_pdf(valid_rows,:), vs_vec, 84);
    end

    %% Data periods
    T_hvsr=[]; T_ellip=[]; T_ugr=[]; T_cph=[];
    if isfield(data,'hvsr') && isfield(data.hvsr,'f'), T_hvsr = 1./data.hvsr.f(:); end
    if isfield(data,'ellip') && isfield(data.ellip,'T'), T_ellip = data.ellip.T(:); end
    if isfield(data,'ugr') && isfield(data.ugr,'T'), T_ugr = data.ugr.T(:); end
    if isfield(data,'cph') && isfield(data.cph,'T'), T_cph = data.cph.T(:); end

    %% Colormap
    clrbase = viridis;
    cmap = [flipud([linspace(clrbase(1,1),0.8,10)',linspace(clrbase(1,2),0.8,10)',linspace(clrbase(1,3),0.8,10)']); clrbase];
    clims = [prctile(logL,25) max(logL)];
    if clims(1)>=clims(2) || any(~isfinite(clims)), clims = [max(logL)-10, max(logL)]; end
    cvals = linspace(clims(1),clims(2),size(cmap,1));

    if ~exist(savedir,'dir'), mkdir(savedir); end

    zinterp_col = zinterp(:);
    l68_col = l68_vs(:); u68_col = u68_vs(:);

    %% Interface PPD
    disc_dz = 0.05;
    disc_z_edges = 0:disc_dz:zmax;
    disc_z_vec = 0.5*(disc_z_edges(1:end-1)+disc_z_edges(2:end));
    disc_pdf = zeros(size(disc_z_vec));
    for imod = 1:Nmods
        if logL(imod) < logL_thresh, continue; end
        ifd = cumsum(h(imod,:)); vsi = vs(imod,:);
        for id = 1:length(ifd)
            dv = abs(vsi(id+1)-vsi(id));
            if dv < 0.1, continue; end
            ib = discretize(ifd(id), disc_z_edges);
            if ~isempty(ib) && ~isnan(ib)
                disc_pdf(ib) = disc_pdf(ib) + L_norm(imod)*dv;
            end
        end
    end
    ds = sum(disc_pdf); if ds>0, disc_pdf = disc_pdf/ds; end

    zoom_depths = [0.5, 1, 5]; zoom_vs_max = [3, 3.5, 4];
    zoom_titles = {'0-500m','0-1km','0-5km'};

    iv_ok = ~isnan(l68_col) & ~isnan(u68_col);
    fill_x68 = [l68_col(iv_ok); flipud(u68_col(iv_ok))];
    fill_z68 = [zinterp_col(iv_ok); flipud(zinterp_col(iv_ok))];

    %% Prediction summaries
    pred_mean = struct(); pred_map = struct(); pred_med = struct();
    if has_pred_hvsr
        pred_mean.hvsr = mean(pred.hvsr(above,:),1,'omitnan');
        pred_map.hvsr  = pred.hvsr(ibest,:);
        pred_med.hvsr  = median(pred.hvsr(above,:),1,'omitnan');
    end
    if has_pred_ellip
        pred_mean.ellip = mean(pred.ellip(above,:),1,'omitnan');
        pred_map.ellip  = pred.ellip(ibest,:);
        pred_med.ellip  = median(pred.ellip(above,:),1,'omitnan');
    end
    if has_pred_cph
        pred_mean.cph = mean(pred.cph(above,:),1,'omitnan');
        pred_map.cph  = pred.cph(ibest,:);
        pred_med.cph  = median(pred.cph(above,:),1,'omitnan');
    end
    if has_pred_ugr
        pred_mean.ugr = mean(pred.ugr(above,:),1,'omitnan');
        pred_map.ugr  = pred.ugr(ibest,:);
        pred_med.ugr  = median(pred.ugr(above,:),1,'omitnan');
    end

    n_errbar = 50;

    %% Figure 1001: Deep spaghetti (20km to bottom, Vs 3.5-6.0)
    figure(1001); clf;
    set(gcf,'Position',[47 430 900 700],'Color','w','Visible','off'); colormap(cmap);
    axV = axes('Position',[0.10 0.08 0.48 0.85]); box on; hold on;
    for imod = isrt(:)'
        if logL(imod)<logL_thresh, continue; end
        [~,ci]=min(abs(cvals-logL(imod)));
        plot(vs_mod(imod,:),z_mod(imod,:),'-','color',cmap(ci,:),'linewidth',3);
    end
    plot(mean_vs, zinterp, '-', 'Color', clr_mean, 'LineWidth', 2.5);
    plot(map_vs, zinterp, '-', 'Color', clr_map, 'LineWidth', 2);
    plot(med_vs, zinterp, '-', 'Color', clr_med, 'LineWidth', 2.5);
    set(gca,'FontSize',14,'linewidth',1.5,'ydir','reverse','Layer','top');
    pp=get(gca,'Position'); cbb=colorbar; set(gca,'Position',pp);
    ylabel(cbb,'log(Likelihood)'); set(cbb,'linewidth',1.5,'fontsize',14);
    xlim([3.5 6.0]); ylim([20 zmax_actual]); caxis(clims);
    xlabel('Vs (km/s)'); ylabel('Depth (km)');
    title(sprintf('%s: Deep (20-%dkm)',test_name,round(zmax_actual)),'FontSize',14);
    axD = axes('Position',[0.68 0.08 0.25 0.85]); box on; hold on;
    barh(disc_z_vec,disc_pdf,1.0,'FaceColor',[0.9 0 0],'EdgeColor','none');
    plot_iface_lines(mean_ifaces, zmax_actual, clr_mean, '--');
    plot_iface_lines(map_ifaces, zmax_actual, clr_map, '--');
    plot_iface_lines(med_ifaces, zmax_actual, clr_med, '-');
    set(gca,'FontSize',14,'linewidth',1.5,'ydir','reverse','Layer','top');
    ylim([20 zmax_actual]); xlabel('Interface PPD'); set(gca,'YTickLabel',[]);
    linkaxes([axV,axD],'y');

    %% Figures 1003-1005: Zoomed spaghetti
    for iz = 1:3
        figure(1002+iz); clf;
        set(gcf,'Position',[50 400 900 700],'Color','w','Visible','off'); colormap(cmap);
        axA=axes('Position',[0.10 0.08 0.48 0.85]); box on; hold on;
        for imod=isrt(:)'
            if logL(imod)<logL_thresh, continue; end
            [~,ci]=min(abs(cvals-logL(imod)));
            plot(vs_mod(imod,:),z_mod(imod,:),'-','color',cmap(ci,:),'linewidth',3);
        end
        plot(mean_vs, zinterp, '-', 'Color', clr_mean, 'LineWidth', 2.5);
        plot(map_vs, zinterp, '-', 'Color', clr_map, 'LineWidth', 2);
        plot(med_vs, zinterp, '-', 'Color', clr_med, 'LineWidth', 2.5);
        set(gca,'FontSize',14,'linewidth',1.5,'ydir','reverse','Layer','top');
        pp=get(gca,'Position'); cbb=colorbar; set(gca,'Position',pp);
        ylabel(cbb,'log(Likelihood)'); set(cbb,'linewidth',1.5,'fontsize',14);
        xlim([0 zoom_vs_max(iz)]); ylim([0 zoom_depths(iz)]); caxis(clims);
        xlabel('Vs (km/s)'); ylabel('Depth (km)');
        title(sprintf('%s (%s)',test_name,zoom_titles{iz}),'FontSize',14);
        axB=axes('Position',[0.68 0.08 0.25 0.85]); box on; hold on;
        barh(disc_z_vec,disc_pdf,1.0,'FaceColor',[0.9 0 0],'EdgeColor','none');
        plot_iface_lines(mean_ifaces, zoom_depths(iz), clr_mean, '--');
        plot_iface_lines(map_ifaces, zoom_depths(iz), clr_map, '--');
        plot_iface_lines(med_ifaces, zoom_depths(iz), clr_med, '-');
        set(gca,'FontSize',14,'linewidth',1.5,'ydir','reverse','Layer','top');
        ylim([0 zoom_depths(iz)]); xlabel('Interface PPD'); set(gca,'YTickLabel',[]);
        linkaxes([axA,axB],'y');
    end

    %% Figure 1015: Deep Brennan heatmap (likelihood-weighted)
    figure(1015); clf;
    set(gcf,'Position',[50 100 900 800],'Color','w','Visible','off');
    axV = axes('Position',[0.10 0.08 0.48 0.85],'linewidth',1.5); box on; hold on;
    contourf(axV, Xvs, zinterp, hmap_log, [-5:0.1:-0.1], 'EdgeColor','none');
    fill(axV, fill_x68, fill_z68, [0.7 0.7 0.7], 'LineWidth',1.5,'EdgeColor',[0.6 0.6 0.6],'FaceAlpha',0.4);
    plot(axV, l95_vs, zinterp, '-','Color',[0.4 0.4 0.4],'LineWidth',1);
    plot(axV, u95_vs, zinterp, '-','Color',[0.4 0.4 0.4],'LineWidth',1);
    plot(axV, mean_vs, zinterp, '-', 'Color', clr_mean, 'LineWidth', 2.5);
    plot(axV, map_vs, zinterp, '-', 'Color', clr_map, 'LineWidth', 2);
    plot(axV, med_vs, zinterp, '-', 'Color', clr_med, 'LineWidth', 2.5);
    set(axV,'ydir','reverse','FontSize',15,'linewidth',1.5,'Color','none');
    xlim(axV,[3.5 6.0]); ylim(axV,[20 zmax_actual]);
    xlabel(axV,'Vs (km/s)','FontSize',18); ylabel(axV,'Depth (km)','FontSize',18);
    caxis(axV,[-5 0]);
    hcb = colorbar(axV); set(axV,'Position',[0.10 0.08 0.48 0.85]);
    set(hcb,'Position',[0.59 0.08 0.02 0.85],'linewidth',1.5,'fontsize',14);
    hcby = ylabel(hcb,'log(Probability)','FontWeight','bold','FontSize',14);
    set(hcby,'rotation',270,'VerticalAlignment','bottom');
    title(axV, sprintf('%s: Posterior Vs (20-%dkm)',test_name,round(zmax_actual)),'FontSize',18,'FontWeight','bold');
    axD = axes('Position',[0.68 0.08 0.25 0.85],'linewidth',1.5); box on; hold on;
    barh(disc_z_vec,disc_pdf,1.0,'FaceColor',[0.9 0 0],'EdgeColor','none');
    plot_iface_lines(mean_ifaces, zmax_actual, clr_mean, '--');
    plot_iface_lines(map_ifaces, zmax_actual, clr_map, '--');
    plot_iface_lines(med_ifaces, zmax_actual, clr_med, '-');
    set(axD,'ydir','reverse','FontSize',15,'linewidth',1.5);
    ylim(axD,[20 zmax_actual]); xlabel(axD,'Interface PPD'); set(axD,'YTickLabel',[]);
    linkaxes([axV,axD],'y');

    %% Figures 1016-1018: Zoomed Brennan heatmap
    for iz = 1:3
        figure(1015+iz); clf;
        set(gcf,'Position',[50 100 900 800],'Color','w','Visible','off');
        axV = axes('Position',[0.10 0.08 0.48 0.85],'linewidth',1.5); box on; hold on;
        contourf(axV, Xvs, zinterp, hmap_log, [-5:0.1:-0.1], 'EdgeColor','none');
        fill(axV, fill_x68, fill_z68, [0.7 0.7 0.7], 'LineWidth',1.5,'EdgeColor',[0.6 0.6 0.6],'FaceAlpha',0.4);
        plot(axV, l95_vs, zinterp, '-','Color',[0.4 0.4 0.4],'LineWidth',1);
        plot(axV, u95_vs, zinterp, '-','Color',[0.4 0.4 0.4],'LineWidth',1);
        plot(axV, mean_vs, zinterp, '-', 'Color', clr_mean, 'LineWidth', 2.5);
        plot(axV, map_vs, zinterp, '-', 'Color', clr_map, 'LineWidth', 2);
        plot(axV, med_vs, zinterp, '-', 'Color', clr_med, 'LineWidth', 2.5);
        set(axV,'ydir','reverse','FontSize',15,'linewidth',1.5,'Color','none');
        xlim(axV,[0 zoom_vs_max(iz)]); ylim(axV,[0 zoom_depths(iz)]);
        xlabel(axV,'Vs (km/s)','FontSize',18); ylabel(axV,'Depth (km)','FontSize',18);
        caxis(axV,[-5 0]);
        hcb = colorbar(axV); set(axV,'Position',[0.10 0.08 0.48 0.85]);
        set(hcb,'Position',[0.59 0.08 0.02 0.85],'linewidth',1.5,'fontsize',14);
        hcby = ylabel(hcb,'log(Probability)','FontWeight','bold','FontSize',14);
        set(hcby,'rotation',270,'VerticalAlignment','bottom');
        title(axV, sprintf('%s (%s)',test_name,zoom_titles{iz}),'FontSize',18,'FontWeight','bold');
        axD = axes('Position',[0.68 0.08 0.25 0.85],'linewidth',1.5); box on; hold on;
        barh(disc_z_vec,disc_pdf,1.0,'FaceColor',[0.9 0 0],'EdgeColor','none');
        plot_iface_lines(mean_ifaces, zoom_depths(iz), clr_mean, '--');
        plot_iface_lines(map_ifaces, zoom_depths(iz), clr_map, '--');
        plot_iface_lines(med_ifaces, zoom_depths(iz), clr_med, '-');
        set(axD,'ydir','reverse','FontSize',15,'linewidth',1.5);
        ylim(axD,[0 zoom_depths(iz)]); xlabel(axD,'Interface PPD'); set(axD,'YTickLabel',[]);
        linkaxes([axV,axD],'y');
    end

    %% Figure 1010: Observed vs Predicted
    figure(1010); clf;
    set(gcf,'Position',[50 300 900 700],'Color','w','Visible','off'); colormap(cmap);
    ipanel = 0;

    % HVSR panel
    if has_pred_hvsr && ~isempty(T_hvsr)
        n_pred_h = size(pred.hvsr, 2);
        if n_pred_h == length(T_hvsr)
            ipanel=ipanel+1; subplot(2,2,ipanel); box on; hold on;
            eidx = round(linspace(1,length(T_hvsr),min(n_errbar,length(T_hvsr))));
            errorbar(T_hvsr(eidx),data.hvsr.obs(eidx),data.hvsr.sig(eidx),'.','color',[0.5 0.5 0.5],'linewidth',1,'CapSize',3);
            for imod=isrt(:)', if logL(imod)<logL_thresh, continue; end
                [~,ci]=min(abs(cvals-logL(imod)));
                plot(T_hvsr,pred.hvsr(imod,:)','-','color',[cmap(ci,:) 0.3],'linewidth',1);
            end
            plot(T_hvsr, pred_mean.hvsr, '-', 'Color', clr_mean, 'LineWidth', 2.5);
            plot(T_hvsr, pred_map.hvsr, '-', 'Color', clr_map, 'LineWidth', 2);
            plot(T_hvsr, pred_med.hvsr, '-', 'Color', clr_med, 'LineWidth', 2.5);
            xlabel('Period (s)'); ylabel('HVSR');
            set(gca,'FontSize',14,'linewidth',1.5,'Layer','top','XScale','log'); title('HVSR');
        else
            fprintf('  HVSR pred/data size mismatch: %d vs %d\n', n_pred_h, length(T_hvsr));
        end
    end

    % Ellipticity panel
    if has_pred_ellip && ~isempty(T_ellip)
        n_pred_e = size(pred.ellip, 2);
        T_plot_e = T_ellip;
        if n_pred_e ~= length(T_ellip) && isfield(data,'ellip') && isfield(data.ellip,'T_orig')
            T_plot_e = data.ellip.T_orig(:);
        end
        if n_pred_e == length(T_plot_e)
            ipanel=ipanel+1; subplot(2,2,ipanel); box on; hold on;
            eidx = round(linspace(1,length(T_ellip),min(n_errbar,length(T_ellip))));
            errorbar(T_ellip(eidx),data.ellip.obs(eidx),data.ellip.sig(eidx),'.','color',[0.5 0.5 0.5],'linewidth',1,'CapSize',3);
            for imod=isrt(:)', if logL(imod)<logL_thresh, continue; end
                [~,ci]=min(abs(cvals-logL(imod)));
                plot(T_plot_e,pred.ellip(imod,:)','-','color',[cmap(ci,:) 0.3],'linewidth',1);
            end
            plot(T_plot_e, pred_mean.ellip, '-', 'Color', clr_mean, 'LineWidth', 2.5);
            plot(T_plot_e, pred_map.ellip, '-', 'Color', clr_map, 'LineWidth', 2);
            plot(T_plot_e, pred_med.ellip, '-', 'Color', clr_med, 'LineWidth', 2.5);
            xlabel('Period (s)'); ylabel('Ellipticity');
            set(gca,'FontSize',14,'linewidth',1.5,'Layer','top'); title('Ellipticity');
        else
            fprintf('  Ellip pred/data size mismatch: %d vs %d\n', n_pred_e, length(T_plot_e));
        end
    end

    % Phase velocity panel
    if has_pred_cph && ~isempty(T_cph)
        n_pred_c = size(pred.cph, 2);
        if n_pred_c == length(T_cph)
            ipanel=ipanel+1; subplot(2,2,ipanel); box on; hold on;
            errorbar(T_cph,data.cph.obs,data.cph.sig,'.','color',[0.5 0.5 0.5],'linewidth',1,'CapSize',3);
            for imod=isrt(:)', if logL(imod)<logL_thresh, continue; end
                [~,ci]=min(abs(cvals-logL(imod)));
                plot(T_cph,pred.cph(imod,:)','-','color',[cmap(ci,:) 0.3],'linewidth',1);
            end
            plot(T_cph, pred_mean.cph, '-', 'Color', clr_mean, 'LineWidth', 2.5);
            plot(T_cph, pred_map.cph, '-', 'Color', clr_map, 'LineWidth', 2);
            plot(T_cph, pred_med.cph, '-', 'Color', clr_med, 'LineWidth', 2.5);
            xlabel('Period (s)'); ylabel('Phase Vel (km/s)');
            set(gca,'FontSize',14,'linewidth',1.5,'Layer','top'); title('Phase Velocity');
        else
            fprintf('  Cph pred/data size mismatch: %d vs %d\n', n_pred_c, length(T_cph));
        end
    end

    % Group velocity panel
    if has_pred_ugr && ~isempty(T_ugr)
        n_pred_u = size(pred.ugr, 2);
        T_plot_u = T_ugr;
        if n_pred_u ~= length(T_ugr) && isfield(data,'ugr') && isfield(data.ugr,'T_orig')
            T_plot_u = data.ugr.T_orig(:);
        end
        if n_pred_u == length(T_plot_u)
            ipanel=ipanel+1; subplot(2,2,ipanel); box on; hold on;
            eidx = round(linspace(1,length(T_ugr),min(n_errbar,length(T_ugr))));
            errorbar(T_ugr(eidx),data.ugr.obs(eidx),data.ugr.sig(eidx),'.','color',[0.5 0.5 0.5],'linewidth',1,'CapSize',3);
            for imod=isrt(:)', if logL(imod)<logL_thresh, continue; end
                [~,ci]=min(abs(cvals-logL(imod)));
                plot(T_plot_u,pred.ugr(imod,:)','-','color',[cmap(ci,:) 0.3],'linewidth',1);
            end
            plot(T_plot_u, pred_mean.ugr, '-', 'Color', clr_mean, 'LineWidth', 2.5);
            plot(T_plot_u, pred_map.ugr, '-', 'Color', clr_map, 'LineWidth', 2);
            plot(T_plot_u, pred_med.ugr, '-', 'Color', clr_med, 'LineWidth', 2.5);
            xlabel('Period (s)'); ylabel('Group Vel (km/s)');
            set(gca,'FontSize',14,'linewidth',1.5,'Layer','top'); title('Group Velocity');
        else
            fprintf('  Ugr pred/data size mismatch: %d vs %d\n', n_pred_u, length(T_plot_u));
        end
    end
    sgtitle(sprintf('%s: Obs vs Pred',test_name),'FontSize',15,'FontWeight','bold');

    %% Figure 1020: Sigma distributions
    figure(1020); clf;
    set(gcf,'Position',[50 50 1000 700],'Color','w','Visible','off');
    sigma_names = {'HVSR', 'Ellipticity', 'Phase Vel', 'Group Vel'};
    sigma_above = all_sigma(above,:);
    n_sigma = min(4, size(sigma_above, 2));
    for d = 1:n_sigma
        subplot(2,2,d); hold on; box on;
        sg = sigma_above(:,d);
        sg = sg(sg > 0 & isfinite(sg));
        if isempty(sg), title(sigma_names{d}); continue; end
        nbins = 40;
        [counts, edges] = histcounts(sg, nbins, 'Normalization', 'pdf');
        centers = 0.5*(edges(1:end-1) + edges(2:end));
        bar(centers, counts, 1.0, 'FaceColor', [0.6 0.6 0.6], 'EdgeColor', 'none', 'FaceAlpha', 0.7);
        mu_val = mean(sg); sigma_std = std(sg);
        xfit = linspace(min(sg)*0.9, max(sg)*1.1, 200);
        yfit_norm = (1/(sigma_std*sqrt(2*pi))) * exp(-0.5*((xfit-mu_val)/sigma_std).^2);
        plot(xfit, yfit_norm, '-', 'Color', clr_mean, 'LineWidth', 2);
        mu_log = mean(log(sg)); sigma_log = std(log(sg));
        yfit_logn = (1./(xfit*sigma_log*sqrt(2*pi))) .* exp(-0.5*((log(xfit)-mu_log)/sigma_log).^2);
        yfit_logn(xfit <= 0) = 0;
        plot(xfit, yfit_logn, '-', 'Color', clr_map, 'LineWidth', 2);
        xline(1.0, '--k', 'LineWidth', 1.2);
        set(gca, 'FontSize', 12, 'LineWidth', 1);
        xlabel('\gamma'); ylabel('PDF');
        title(sprintf('%s (med=%.3f)', sigma_names{d}, median(sg)), 'FontSize', 12);
        if d == 1, legend('Posterior', 'Normal', 'Lognormal', 'Location', 'best', 'FontSize', 8); end
    end
    sgtitle(sprintf('%s: Noise Multiplier Distributions', test_name), 'FontSize', 15, 'FontWeight', 'bold');

    %% Save
    fig_list = {
        1001, 'spaghetti_deep';
        1003, 'spaghetti_500m';
        1004, 'spaghetti_1km';
        1005, 'spaghetti_5km';
        1010, 'obs_vs_pred';
        1015, 'brennan_deep';
        1016, 'brennan_500m';
        1017, 'brennan_1km';
        1018, 'brennan_5km';
        1020, 'sigma_distributions';
    };
    for ii = 1:size(fig_list,1)
        fn = fig_list{ii,1}; nm = sprintf('%s_%s', test_name, fig_list{ii,2});
        f = figure(fn);
        exportgraphics(f, fullfile(savedir,[nm '.png']), 'Resolution', 200);
        exportgraphics(f, fullfile(savedir,[nm '.pdf']), 'ContentType','image','Resolution',300);
        close(f);
    end
    fprintf('Saved %d figures for %s\n', size(fig_list,1), test_name);
    clear prior data;
end

fprintf('\nDone: all stations processed\n');


function plot_iface_lines(z_ifaces, max_depth, clr, lstyle)
    for it = 1:length(z_ifaces)
        if z_ifaces(it) <= max_depth
            plot(xlim, [z_ifaces(it) z_ifaces(it)], lstyle, 'Color', clr, 'LineWidth', 1.5);
        end
    end
end