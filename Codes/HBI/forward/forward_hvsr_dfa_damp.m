function [hvsr_pred, freq_out, status, diagnostic] = forward_hvsr_dfa_damp(model, freq_obs, config)
%FORWARD_HVSR_DFA Compute HVSR using Diffuse Field Assumption
%
% Wrapper for calc_HVf_SW_BW that computes theoretical HVSR for a given
% layered velocity model. Interpolates output to match observed frequencies.
%
% INPUTS:
%   model    - [N x 4] matrix: [thickness(km), Vp(km/s), Vs(km/s), rho(g/cm3)]
%   freq_obs - [M x 1] observed frequencies (Hz)
%   config   - Structure with HVSR forward modeling parameters
%
% OUTPUTS:
%   hvsr_pred - [M x 1] predicted HVSR at observed frequencies
%   freq_out  - [M x 1] frequencies (same as freq_obs)
%   status    - 0 = success, 1 = failed
%   diagnostic - native solver rejection, if any

    if nargin < 3
        error('forward_hvsr_dfa requires 3 inputs: model, freq_obs, config');
    end
    
    hvsr_pred = [];
    freq_out = [];
    status = 1;
    diagnostic = '';
    
    if isempty(freq_obs) || ~isnumeric(freq_obs)
        return;
    end
    
    freq_obs = freq_obs(:);
    n_obs = length(freq_obs);
    hvsr_pred = nan(n_obs, 1);
    freq_out = freq_obs;
    
    if isempty(model) || ~ismatrix(model) || size(model, 2) ~= 4
        return;
    end
    
    valid_freq_mask = isfinite(freq_obs) & (freq_obs > 0);
    if ~any(valid_freq_mask)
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
    
    nf = 200; fmin = 0.1; fmax = 30.0; nmr = 10; nml = 10; nks = 500; apsv = 1e-3; ash = 1e-3;
    
    if ~isempty(config) && isstruct(config) && isfield(config, 'hvsr')
        hvsr_cfg = config.hvsr;
        if isfield(hvsr_cfg, 'nf') && ~isempty(hvsr_cfg.nf), nf = hvsr_cfg.nf; end
        if isfield(hvsr_cfg, 'fmin') && ~isempty(hvsr_cfg.fmin), fmin = hvsr_cfg.fmin; end
        if isfield(hvsr_cfg, 'fmax') && ~isempty(hvsr_cfg.fmax), fmax = hvsr_cfg.fmax; end
        if isfield(hvsr_cfg, 'nmr') && ~isempty(hvsr_cfg.nmr), nmr = hvsr_cfg.nmr; end
        if isfield(hvsr_cfg, 'nml') && ~isempty(hvsr_cfg.nml), nml = hvsr_cfg.nml; end
        if isfield(hvsr_cfg, 'nks') && ~isempty(hvsr_cfg.nks), nks = hvsr_cfg.nks; end
        if isfield(hvsr_cfg, 'apsv') && ~isempty(hvsr_cfg.apsv), apsv = hvsr_cfg.apsv; end
        if isfield(hvsr_cfg, 'ash') && ~isempty(hvsr_cfg.ash), ash = hvsr_cfg.ash; end
    end
    
    freq_obs_valid = freq_obs(valid_freq_mask);
    fmin_use = min(fmin, min(freq_obs_valid) * 0.9);
    fmax_use = max(fmax, max(freq_obs_valid) * 1.1);
    if fmin_use <= 0, fmin_use = 0.01; end
    
    try
        [freq_calc, hvsr_calc] = calc_HVf_SW_BW_damp(model, nf, fmin_use, fmax_use, nmr, nml, nks, 1e-4, apsv, ash);
    catch err
        % Model-dependent failures reject this proposal. Installation and
        % programming errors must stop the run rather than bias every step.
        if ~strcmp(err.identifier, 'HBI:HVfFailed'), rethrow(err); end
        diagnostic = err.message;
        return;
    end
    
    if isempty(freq_calc) || isempty(hvsr_calc)
        return;
    end
    
    freq_calc = freq_calc(:);
    hvsr_calc = hvsr_calc(:);
    if length(freq_calc) ~= length(hvsr_calc)
        return;
    end
    
    valid_calc_mask = isfinite(freq_calc) & isfinite(hvsr_calc) & (freq_calc > 0) & (hvsr_calc > 0);
    if sum(valid_calc_mask) < 2
        return;
    end
    
    freq_valid = freq_calc(valid_calc_mask);
    hvsr_valid = hvsr_calc(valid_calc_mask);
    [freq_sorted, sort_idx] = sort(freq_valid);
    hvsr_sorted = hvsr_valid(sort_idx);
    [freq_unique, unique_idx] = unique(freq_sorted);
    hvsr_unique = hvsr_sorted(unique_idx);
    
    if length(freq_unique) < 2
        return;
    end
    
    log_freq_calc = log10(freq_unique);
    log_hvsr_calc = log10(hvsr_unique);
    log_fmin_calc = min(log_freq_calc);
    log_fmax_calc = max(log_freq_calc);
    
    for i = 1:n_obs
        if ~valid_freq_mask(i)
            continue;
        end
        log_f_obs_i = log10(freq_obs(i));
        if log_f_obs_i < log_fmin_calc || log_f_obs_i > log_fmax_calc
            continue;
        end
        log_hvsr_interp = interp1(log_freq_calc, log_hvsr_calc, log_f_obs_i, 'pchip');
        if isfinite(log_hvsr_interp)
            hvsr_pred(i) = 10^log_hvsr_interp;
        end
    end
    
    if all(isnan(hvsr_pred))
        return;
    end
    
    status = 0;
end
