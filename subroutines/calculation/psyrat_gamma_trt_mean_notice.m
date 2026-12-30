function note = psyrat_gamma_trt_mean_notice(rel,analysis)
%Reporting restriction for crossed Gamma test-retest designs: analysis 5, the
%per-event values of its difference score (analysis 10), and analyses 14, 25 and 27.
%All have half-t priors on the log-scale SDs, so the posterior means of variances,
%SDs and SEMs in the unit of the scores are infinite, with any number of occasions.
%Identify the fitted model from the saved result. The converted draws of analyses
%5, 10 and 25 occupy the same slots as Gaussian draws, so the numeric draw columns
%are not a family identifier. Older copies can retain the model or dispersion record
%even when the family field is missing.

note = '';
if ~isstruct(rel)
    return;
end
if isfield(rel,'analysis') && ~isempty(rel.analysis) && strlength(string(rel.analysis)) > 0
    % A saved design label takes precedence over the requested route.
    design = rel.analysis;
elseif nargin > 1
    design = analysis;
else
    return;
end
number = [5 10 14 25 27];
number = number(strcmpi(design,{'trt','trt_diff','ic_dynrel_trt', ...
    'trt_sserrvar','ic_dynrel_sserrvar_trt'}));
if isempty(number)
    return;
end

isGamma = isfield(rel,'family') && ...
    (ischar(rel.family) || (isstring(rel.family) && isscalar(rel.family))) && ...
    strcmpi(strtrim(rel.family),'gamma');
if ~isGamma && isfield(rel,'out') && isstruct(rel.out) && ...
        isfield(rel.out,'gamma_disp') && isstruct(rel.out.gamma_disp)
    isGamma = all(isfield(rel.out.gamma_disp,{'s_v','rho_pv','disp_factor'}));
end
if ~isGamma && isfield(rel,'stan_in') && ~isempty(rel.stan_in)
    chunks = rel.stan_in;
    if ~iscell(chunks) || iscellstr(chunks)
        chunks = {chunks};
    end
    for k = 1:numel(chunks)
        code = chunks{k};
        if ischar(code) || isstring(code) || iscellstr(code)
            lines = string(code);
            if any(contains(lines(:),'Intercept_nu')) && ...
                    any(contains(lines(:),'gamma_lpdf(') | contains(lines(:),'~ gamma('))
                isGamma = true;
                break;
            end
        end
    end
end
if isGamma
    note = sprintf('Withheld: these Gamma %d posterior means are infinite.',number);
end
end
