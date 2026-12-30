function title = psyrat_admissibility_title(gaussian9)
%PSYRAT_ADMISSIBILITY_TITLE Identify the scope of a variance diagnostic.
if gaussian9
    title = 'Gaussian DoD variance diagnostics';
else
    title = 'Coefficient is not interpretable as a reliability';
end
end
