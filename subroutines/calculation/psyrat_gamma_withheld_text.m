function T = psyrat_gamma_withheld_text(rel,T)
%PSYRAT_GAMMA_WITHHELD_TEXT Write "Withheld" where an average is not reported.
%
%   T = psyrat_gamma_withheld_text(rel,T)
%
%Gamma analyses 14, 25 and 27 report no posterior mean of a variance component, SD or SEM
%in the unit of the scores (see psyrat_gamma_trt_mean_notice). For scripts, their summaries
%hold NaN in these places. The component window, the files that the viewer of 14 and 27
%saves and all report files call this function, so that a reader sees a word and not an
%empty cell. The other rows of the column stay numbers. psyrat_variancet writes the word
%itself in the group table and in the participant file of analysis 25.
%
%Inputs
% rel - fitted result (psyrat_data.rel)
% T   - table of variance components, or table with one row per participant
%
%Output
% T   - the same table; unchanged for all other analyses

if isempty(psyrat_gamma_trt_mean_notice(rel))
    return;
end
for name = {'estimate','sem_gen_pt','sem_dep_pt','sem_pt','ss_errvar'}
    if ismember(name{1},T.Properties.VariableNames)
        cells = num2cell(T.(name{1}));
        cells(isnan(T.(name{1}))) = {'Withheld'};
        T.(name{1}) = cells;
    end
end
end
