function tf = psyrat_gaussian9_equal_counts(activeCounts)
%PSYRAT_GAUSSIAN9_EQUAL_COUNTS Check the exact effective counts of active terms.
tf = ~isempty(activeCounts) && all(isfinite(activeCounts)) && ...
    all(activeCounts > 0) && all(activeCounts == activeCounts(1));
end
