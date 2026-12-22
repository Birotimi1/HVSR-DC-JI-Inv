function [ellip_pred, T_out, status, diagnostic] = forward_ellipticity(model, T_obs, config)
%FORWARD_ELLIPTICITY Compute Rayleigh wave ellipticity (H/V ratio)
%
% Wrapper for calc_HVf_SW that computes theoretical fundamental mode
% Rayleigh wave ellipticity. Uses only fundamental mode Rayleigh wave (nmr=1, nml=0).
%
% INPUTS:
%   model  - [N x 4] matrix: [thickness(km), Vp(km/s), Vs(km/s), rho(g/cm3)]
%   T_obs  - [M x 1] observed periods (seconds)
%   config - Structure with ellipticity forward modeling parameters
%
% OUTPUTS:
%   ellip_pred - [M x 1] predicted ellipticity at observed periods
%   T_out      - [M x 1] periods (same as T_obs)
%   status     - 0 = success, 1 = failed
%   diagnostic - native solver rejection, if any

    if nargin < 3
        error('forward_ellipticity requires 3 inputs: model, T_obs, config');
    end
    
    ellip_pred = [];
    T_out = [];
    status = 1;
    diagnostic = '';
    
    if isempty(T_obs) || ~isnumeric(T_obs)
        return;
    end
    
    T_obs = T_obs(:);
    n_obs = length(T_obs);
    ellip_pred = nan(n_obs, 1);
    T_out = T_obs;
    
    if isempty(model) || ~ismatrix(model) || size(model, 2) ~= 4
        return;
    end
    
    valid_T_mask = isfinite(T_obs) & (T_obs > 0);
    if ~any(valid_T_mask)
        return;
    end
    
    thk = model(:, 1);
    vp  = model(:, 2);
    vs  = model(:, 3);
    rho = model(:, 4);
    
    if any(vs <= 0) || any(vp <= vs) || any(rho <= 0)
        return;
    end
    if size(thk, 1) > 1 && any(thk(1:end-1) < 0)
        return;
    end
    vpvs_ratio = vp ./ vs;
    if any(vpvs_ratio < 1.0) || any(vpvs_ratio > 10.0)
        return;
    end
    
    nf = 100;
    if ~isempty(config) && isstruct(config) && isfield(config, 'ellip')
        if isfield(config.ellip, 'nf') && ~isempty(config.ellip.nf)
            nf = config.ellip.nf;
        end
    end
    
    T_valid = T_obs(valid_T_mask);
    fmin = 1 / (max(T_valid) * 1.1);
    fmax = 1 / (min(T_valid) * 0.9);
    if fmin <= 0, fmin = 0.01; end
    
    nmr = 1;
    nml = 0;
    
    try
        [freq_calc, ellip_calc] = calc_HVf_SW(model, nf, fmin, fmax, nmr, nml);
    catch err
        % Model-dependent failures reject this proposal. Installation and
        % programming errors must stop the run rather than bias every step.
        if ~strcmp(err.identifier, 'HBI:HVfFailed'), rethrow(err); end
        diagnostic = err.message;
        return;
    end
    
    if isempty(freq_calc) || isempty(ellip_calc)
        return;
    end
    
    freq_calc = freq_calc(:);
    ellip_calc = ellip_calc(:);
    if length(freq_calc) ~= length(ellip_calc)
        return;
    end
    
    T_calc = 1 ./ freq_calc;
    valid_calc_mask = isfinite(T_calc) & isfinite(ellip_calc) & (T_calc > 0) & (ellip_calc > 0);
    if sum(valid_calc_mask) < 2
        return;
    end
    
    T_valid_calc = T_calc(valid_calc_mask);
    ellip_valid = ellip_calc(valid_calc_mask);
    [T_sorted, sort_idx] = sort(T_valid_calc);
    ellip_sorted = ellip_valid(sort_idx);
    [T_unique, unique_idx] = unique(T_sorted);
    ellip_unique = ellip_sorted(unique_idx);
    
    if length(T_unique) < 2
        return;
    end
    
    log_T_calc = log10(T_unique);
    log_ellip_calc = log10(ellip_unique);
    log_T_min_calc = min(log_T_calc);
    log_T_max_calc = max(log_T_calc);
    
    for i = 1:n_obs
        if ~valid_T_mask(i)
            continue;
        end
        log_T_obs_i = log10(T_obs(i));
        if log_T_obs_i < log_T_min_calc || log_T_obs_i > log_T_max_calc
            continue;
        end
        log_ellip_interp = interp1(log_T_calc, log_ellip_calc, log_T_obs_i, 'pchip');
        if isfinite(log_ellip_interp)
            ellip_pred(i) = 10^log_ellip_interp;
        end
    end
    
    if all(isnan(ellip_pred))
        return;
    end
    
    status = 0;
end
