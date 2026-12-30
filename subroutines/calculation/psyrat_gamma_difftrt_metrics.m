function [g,d,draws] = psyrat_gamma_difftrt_metrics(components,reltype,ci)
%Summarize new Gamma 15/16 coefficients from stable contrast variances.
%raw/projected columns are P,O,T,PO,PT,OT,POT; the final column already
%includes independent observation variance. No covariance subtraction or
%log-SD roundtrip occurs here. Existing-design kernels are unchanged.
%
%PER-DRAW SEAM (optional third output). draws.G and draws.D each hold three
%draws-by-1 vectors in the stored draw order: coeff (the generalizability or
%dependability coefficient), icc (the single-observation ICC) and sem (the
%SEM). They are the very vectors that g and d are reduced from (mean for pt,
%quantile for ll/ul), stored after they are formed and never recomputed. They
%exist so that a convergence gate can assess the Monte Carlo precision of each
%reported number. With two or fewer outputs nothing is stored, so every
%existing call is unchanged.
raw = components.raw;
projected = components.projected;
if ~isnumeric(raw) || ~isreal(raw) || ~isnumeric(projected) || ...
        ~isreal(projected) || size(raw,2) ~= 7 || ...
        ~isequal(size(raw),size(projected)) || ...
        any(~isfinite(raw(:))) || any(~isfinite(projected(:))) || ...
        any(raw(:) < 0) || any(projected(:) < 0)
    error('dynrel:nonfinitecontrast', ...
        'Stable Gamma contrast components must be finite nonnegative draws-by-7 arrays.');
end
if ~isscalar(reltype) || ~any(reltype == [1 2 3])
    error('varargin:reltype','reltype must be 1 (CE), 2 (CS), or 3 (CES).');
end
if ~isnumeric(ci) || ~isreal(ci) || ~isscalar(ci) || ~isfinite(ci) || ci <= 0 || ci > 1
    error('varargin:ci','CI must be finite in (0,1].');
end
[universe,relative,absolute] = localAllocation(projected,reltype);
[universeRaw,relativeRaw,absoluteRaw] = localAllocation(raw,reltype);
%Finite components can still overflow when allocated or added into a
%coefficient denominator. Report the range failure instead of a false zero
%coefficient or an undefined Inf/Inf result.
aggregates = [universe relative absolute universeRaw relativeRaw absoluteRaw ...
    universe+relative universe+absolute universeRaw+relativeRaw universeRaw+absoluteRaw];
if any(~isfinite(aggregates(:)))
    error('dynrel:nonfinitecontrast', ...
        'Allocated Gamma contrast variances exceed the finite numerical range.');
end
adm = psyrat_admissibility([],'universe-score variance',universe, ...
    'psyrat_gamma_difftrt_metrics','numerator');
adm = psyrat_admissibility(adm,'relative error variance',relative, ...
    'psyrat_gamma_difftrt_metrics','denominator');
adm = psyrat_admissibility(adm,'absolute error variance',absolute, ...
    'psyrat_gamma_difftrt_metrics','denominator');
if reltype ~= 3
    adm = psyrat_admissibility(adm,'universe-score variance at a single observation (ICC)', ...
        universeRaw,'psyrat_gamma_difftrt_metrics','numerator');
end
adm = psyrat_admissibility(adm,'relative error variance at a single observation (ICC)', ...
    relativeRaw,'psyrat_gamma_difftrt_metrics','denominator');
adm = psyrat_admissibility(adm,'absolute error variance at a single observation (ICC)', ...
    absoluteRaw,'psyrat_gamma_difftrt_metrics','denominator');
psyrat_admissibility_warn(adm);
%Per-draw seam, formed only when a caller asks for the third output.
%last_draws is shared with the nested localSummary below (the standard MATLAB
%nested-function idiom): each call leaves there the vectors it just reduced.
want_draws = nargout > 2;
last_draws = [];
g = localSummary(universe,relative,universeRaw,relativeRaw,'generalizability');
if want_draws; draws.G = last_draws; end
d = localSummary(universe,absolute,universeRaw,absoluteRaw,'dependability');
if want_draws; draws.D = last_draws; end

    function out = localSummary(u,e,ui,ei,label)
        coeff = u./(u+e);
        icc = ui./(ui+ei);
        sem = sqrt(e);
        %The three vectors reduced just below, kept unchanged for the seam.
        if want_draws; last_draws = struct('coeff',coeff,'icc',icc,'sem',sem); end
        edge = (1-ci)/2;
        interval = quantile(coeff,[edge 1-edge]);
        iccInterval = quantile(icc,[edge 1-edge]);
        semInterval = quantile(sem,[edge 1-edge]);
        out = struct('est_type',label,'reltype',reltype, ...
            'pt',mean(coeff),'ll',interval(1),'ul',interval(2), ...
            'icc_pt',mean(icc),'icc_ll',iccInterval(1),'icc_ul',iccInterval(2), ...
            'sem_pt',mean(sem),'sem_ll',semInterval(1),'sem_ul',semInterval(2), ...
            'admissibility',adm);
    end
end

function [u,a,b] = localAllocation(x,reltype)
%The seventh column is the pooled residual contrast, already projected.
switch reltype
    case 1
        u = x(:,1)+x(:,4);
        a = x(:,5)+x(:,7);
        b = a+x(:,3)+x(:,6);
    case 2
        u = x(:,1)+x(:,5);
        a = x(:,4)+x(:,7);
        b = a+x(:,2)+x(:,6);
    case 3
        u = x(:,1);
        a = x(:,5)+x(:,4)+x(:,7);
        b = a+x(:,3)+x(:,2)+x(:,6);
end
end
