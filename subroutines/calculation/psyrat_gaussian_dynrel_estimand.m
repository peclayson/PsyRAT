function note = psyrat_gaussian_dynrel_estimand(summ,includes_participants,analysis)
% Label the Gaussian surface and, where reported, the subject-specific rows.
if isfield(summ,'marginal') && summ.marginal == 1
    surface = 'population average (lognormal)';
elseif nargin > 2 && any(strcmp(analysis,{'ic_diff_dynrel','ic_diff_dynrel_rescor', ...
        'ic_diff_dynrel_trt','ic_diff_dynrel_trt_rescor'}))
    %analyses 12, 17, 15 and 18 have no person-specific residual SD (NUM-209)
    surface = 'one residual SD per event for all participants, given the moderators';
else
    surface = 'typical person (delta_p = 0)';
end
if includes_participants
    %one sentence for every design with a participant table (G197); the report
    %writes it into all its files, the surface file included
    rho = '';
    if nargin > 2 && endsWith(analysis,'_rho')   %analyses 21 and 22
        rho = ' and own residual correlation between the events';
    end
    note = ['Estimand: surface = ' surface '; per-participant table = conditional on ' ...
        'each person''s own fitted log residual SD (one per event in a difference ' ...
        'score)' rho ', at their standardized moderator values and observed trial count'];
else
    note = ['Estimand: ' surface];
end
end
