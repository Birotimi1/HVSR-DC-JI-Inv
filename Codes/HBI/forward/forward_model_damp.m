function pred = forward_model_damp(model, data, config)

    pred.hvsr.val = [];
    pred.hvsr.status = 1;
    pred.ellip.val = [];
    pred.ellip.status = 1;
    pred.cph.val = [];
    pred.cph.status = 1;
    pred.cph.T = [];
    pred.ugr.val = [];
    pred.ugr.status = 1;
    pred.ugr.T = [];
    pred.success = false;
    
    if isempty(model) || isempty(data) || isempty(config)
        return;
    end
    
    use_hvsr = true;
    use_ellip = true;
    use_cph = true;
    use_ugr = true;
    
    if isfield(config, 'use_hvsr'), use_hvsr = config.use_hvsr; end
    if isfield(config, 'use_ellip'), use_ellip = config.use_ellip; end
    if isfield(config, 'use_cph'), use_cph = config.use_cph; end
    if isfield(config, 'use_ugr'), use_ugr = config.use_ugr; end
    
    Nmode = 0;
    if isfield(config, 'disp') && isfield(config.disp, 'nmode')
        Nmode = config.disp.nmode;
    end
    
    n_requested = 0;
    n_succeeded = 0;
    
    if use_hvsr
        has_hvsr_data = isfield(data, 'hvsr') && isfield(data.hvsr, 'f') && ~isempty(data.hvsr.f);
        if has_hvsr_data
            n_requested = n_requested + 1;
            freq_obs = data.hvsr.f(:);
            n_freq = length(freq_obs);
            [hvsr_pred, ~, hvsr_status, pred.hvsr.diagnostic] = forward_hvsr_dfa_damp(model, freq_obs, config);
            if length(hvsr_pred) ~= n_freq
                hvsr_pred = nan(n_freq, 1);
                hvsr_status = 1;
            end
            pred.hvsr.val = hvsr_pred;
            pred.hvsr.status = hvsr_status;
            if hvsr_status == 0
                n_succeeded = n_succeeded + 1;
            end
        end
    end
    
    if use_ellip
        has_ellip_data = isfield(data, 'ellip') && isfield(data.ellip, 'T') && ~isempty(data.ellip.T);
        if has_ellip_data
            n_requested = n_requested + 1;
            T_obs = data.ellip.T(:);
            n_T = length(T_obs);
            [ellip_pred, ~, ellip_status, pred.ellip.diagnostic] = forward_ellipticity(model, T_obs, config);
            if length(ellip_pred) ~= n_T
                ellip_pred = nan(n_T, 1);
                ellip_status = 1;
            end
            pred.ellip.val = ellip_pred;
            pred.ellip.status = ellip_status;
            if ellip_status == 0
                n_succeeded = n_succeeded + 1;
            end
        end
    end
    
    model_ext = extend_model_for_dispersion(model);
    
    if use_cph
        has_cph_data = isfield(data, 'cph') && isfield(data.cph, 'T') && ~isempty(data.cph.T);
        if has_cph_data
            n_requested = n_requested + 1;
            T_obs = data.cph.T(:);
            n_T = numel(T_obs);
            pred.cph.val = nan(n_T, 1);
            pred.cph.T = T_obs;
            try
                c_R = dispR_surf96(T_obs(:)', model_ext, Nmode);
                c_R = c_R(:);
                n_out = numel(c_R);
                if n_out > 0
                    n_copy = min(n_out, n_T);
                    pred.cph.val(1:n_copy) = c_R(1:n_copy);
                    pred.cph.status = 0;
                    n_succeeded = n_succeeded + 1;
                else
                    pred.cph.status = 1;
                end
            catch
                pred.cph.status = 1;
            end
        end
    end
    
    if use_ugr
        has_ugr_data = isfield(data, 'ugr') && isfield(data.ugr, 'T') && ~isempty(data.ugr.T);
        if has_ugr_data
            n_requested = n_requested + 1;
            T_obs = data.ugr.T(:);
            n_T = numel(T_obs);
            pred.ugr.val = nan(n_T, 1);
            pred.ugr.T = T_obs;
            try
                grv_R = dispR_surf96(T_obs(:)', model_ext, Nmode, 'U');
                grv_R = grv_R(:);
                n_out = numel(grv_R);
                if n_out > 0
                    n_copy = min(n_out, n_T);
                    pred.ugr.val(1:n_copy) = grv_R(1:n_copy);
                    pred.ugr.status = 0;
                    n_succeeded = n_succeeded + 1;
                else
                    pred.ugr.status = 1;
                end
            catch
                pred.ugr.status = 1;
            end
        end
    end
    
    if n_requested > 0 && n_succeeded == n_requested
        pred.success = true;
    elseif n_requested == 0
        pred.success = true;
    end

end


function model_ext = extend_model_for_dispersion(model)

    n_orig = size(model, 1);
    h_orig = model(1:n_orig-1, 1);
    total_depth = sum(h_orig);
    
    dzz = 10;
    zmax = 135;
    
    if total_depth < zmax
        z_targets = (ceil(total_depth/dzz)*dzz + dzz) : dzz : zmax;
        n_add = numel(z_targets);
        
        if n_add > 0
            vs_mantle = 4.4;
            vp_mantle = vs_mantle * 1.78;
            rho_mantle = 3.0;
            
            first_dz = z_targets(1) - total_depth;
            if first_dz < 1
                first_dz = dzz;
            end
            
            model(n_orig, 1) = first_dz;
            
            ext_layers = zeros(n_add, 4);
            for i = 1:n_add
                if i < n_add
                    ext_layers(i, 1) = dzz;
                else
                    ext_layers(i, 1) = 0;
                end
                ext_layers(i, 2) = vp_mantle;
                ext_layers(i, 3) = vs_mantle;
                ext_layers(i, 4) = rho_mantle;
            end
            
            model_ext = [model; ext_layers];
        else
            model_ext = model;
        end
    else
        model_ext = model;
    end

end
