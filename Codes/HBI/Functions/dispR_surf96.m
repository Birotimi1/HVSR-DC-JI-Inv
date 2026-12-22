% function of calculating rayleigh wave dispersion 
% 	model: [thickness vp vs]
% 	vec_T: period 
% 	data: [phv];
%   nmode: 0=fund. 1=1st, ... etc. (OPTIONAL, defaults to fund.)
%   disp_type: 'C'=phase veloc. 'U'=group veloc (OPTIONAL, defaults to C)
%
% jbrussell 11/20/2022: Update to allow calculation of overtone data
% 
function phv = dispR_surf96(vec_T,model,varargin)

    if nargin==2
        nmode = 0; % default, fundamental mode
        disp_type = 'C'; % default, phase velocity
        fref = 1; % default, reference frequency
    elseif nargin==3
        nmode = varargin{1};
        disp_type = 'C'; % default, phase velocity
        fref = 1; % default, reference frequency
    elseif nargin==4
        nmode = varargin{1};
        disp_type = upper(varargin{2});
        if ~(strcmp(disp_type,'C') || strcmp(disp_type,'U'))
            error('disp_type must be C or U');
        end
        fref = 1; % default, reference frequency
    elseif nargin==5
        nmode = varargin{1};
        disp_type = upper(varargin{2});
        if ~(strcmp(disp_type,'C') || strcmp(disp_type,'U'))
            error('disp_type must be C or U');
        end
        fref = varargin{3};
    end

if size(model,2)>4 % if Qp and Qs proivded, calculate the Q-corrected phase velocity

    disper = calc_amplification_ellipticity_gamma(vec_T,model,'R',nmode,fref);
    if strcmp(disp_type,'C')
        phv = disper.phv;
    elseif strcmp(disp_type,'U')
        grv = disper.grv;
    end

else % Otherwise, calculate non-Q-corrected phase velocity

    % CPS uses fixed filenames. Keep each phase or group calculation
    % separate without deleting caller files or changing MATLAB's pwd.
    work = tempname;
    [ok,msg] = mkdir(work);
    if ~ok, error('HBI:CPSScratch', '%s', msg); end
    cleanup = onCleanup(@() rmdir(work,'s')); %#ok<NASGU>
    make_par_surf96('R',nmode,fullfile(work,'sobs.d'));
    datatemp(:,1) = vec_T(:);
    datatemp(:,2) = 3;
    datatemp(:,3) = 0.1;
    writedisp_surf96(datatemp,fullfile(work,'disp_obs.dsp'),'R',disp_type,1,nmode);
    writemod_surf96(model,fullfile(work,'start.mod'));

    [rc,msg] = system(['cd ' hbi_shell_quote(work) ' && surf96 1 27 temp.dsp']);
    output = fullfile(work,'temp.dsp');
    if rc ~= 0 || ~isfile(output)
        error('HBI:Surf96Failed','SURF96 failed (status %d). %s',rc,msg);
    end
    data = readdisp_surf96(output);
    if isempty(data)
        phv = [];
    else
        phv = data(:,2);
    end
end
end
