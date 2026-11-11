function [phv_pred, T_out, status] = forward_dispersion_phv(model, T_obs, config)
%FORWARD_DISPERSION_PHV Compute Rayleigh wave phase velocity using surf96
%
% Wrapper for dispR_surf96 that computes theoretical phase velocity.
%
% INPUTS:
%   model  - [N x 4] matrix: [thickness(km), Vp(km/s), Vs(km/s), rho(g/cm3)]
%   T_obs  - [M x 1] observed periods (seconds)
%   config - Structure with dispersion forward modeling parameters
%
% OUTPUTS:
%   phv_pred - [M x 1] predicted phase velocity (km/s)
%   T_out    - [M x 1] periods (same as T_obs)
%   status   - 0 = success, 1 = failed

    if nargin < 3
        error('forward_dispersion_phv requires 3 inputs: model, T_obs, config');
    end
    
    phv_pred = [];
    T_out = [];
    status = 1;
    
    if isempty(T_obs) || ~isnumeric(T_obs)
        return;
    end
    
    T_obs = T_obs(:);
    n_obs = length(T_obs);
    phv_pred = nan(n_obs, 1);
    T_out = T_obs;
    
    if isempty(model) || ~ismatrix(model) || size(model, 2) < 4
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
    if any(vpvs_ratio < 1.0) || any(vpvs_ratio > 6.0)
        return;
    end
    
    nmode = 0;
    if ~isempty(config) && isstruct(config) && isfield(config, 'disp')
        if isfield(config.disp, 'nmode') && ~isempty(config.disp.nmode)
            nmode = config.disp.nmode;
        end
    end
    
    T_valid = T_obs(valid_T_mask);
    idx_valid = find(valid_T_mask);
    [T_sorted, sort_order] = sort(T_valid);
    
    try
        vel_calc = dispR_surf96(T_sorted, model, nmode, 'C');
    catch
        return;
    end
    
    if isempty(vel_calc)
        return;
    end
    
    vel_calc = vel_calc(:);
    n_sorted = length(T_sorted);
    n_calc = length(vel_calc);
    
    if n_calc < n_sorted
        vel_padded = nan(n_sorted, 1);
        vel_padded(1:n_calc) = vel_calc;
        vel_calc = vel_padded;
    elseif n_calc > n_sorted
        vel_calc = vel_calc(1:n_sorted);
    end
    
    vel_unsorted = nan(length(T_valid), 1);
    for i = 1:length(sort_order)
        vel_unsorted(sort_order(i)) = vel_calc(i);
    end
    
    vel_unsorted(vel_unsorted <= 0) = NaN;
    vel_unsorted(vel_unsorted < 0.1) = NaN;
    vel_unsorted(vel_unsorted > 8.0) = NaN;
    
    for i = 1:length(idx_valid)
        phv_pred(idx_valid(i)) = vel_unsorted(i);
    end
    
    if all(isnan(phv_pred))
        return;
    end
    
    status = 0;
end