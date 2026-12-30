function notes = psyrat_gaussian9_notes(rel)
%PSYRAT_GAUSSIAN9_NOTES Display and export limits of Gaussian DoD estimates.
notes = cell(0,1);
if ~psyrat_gaussian9_origin(rel)
    return
end
if strcmpi(rel.analysis,'ic_dodiff')
    notes = {
        'Gaussian DoD dependability is withheld when effective trial counts differ. Its posterior mean does not exist at those lengths.'
        'Balanced Gaussian DoD dependability underestimated reliability in recovery checks. Its interval coverage was also below nominal.'
        'Gaussian DoD residual variance means and component heatmaps are withheld because the required posterior moments do not exist. Residual variance intervals are unavailable.'};
else
    notes = {'Gaussian DoD residual SD and SEM are withheld because their posterior means do not exist.'};
    if strcmpi(rel.analysis,'ic_diff')
        notes{end+1,1} = ['Gaussian DoD pair dependability is reported only at equal effective trial counts. ' ...
            'At unequal counts its posterior mean does not exist.'];
    end
end
end
