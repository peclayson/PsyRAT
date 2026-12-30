function evidence = psyrat_gamma_difftrt_output_evidence(carrier)
%Output-specific release evidence for Gamma analyses 15 and 16.
%Accept a saved REL or a dynamic-reliability summary with a target stamp.
%The text describes the recovery study (documentation/gamma_dynamic_twofacet_validation.md).
%Fit qualification is reported separately for the actual result and selection.
evidence = [];
if ~isstruct(carrier) || ~isscalar(carrier)
    return
end
if isfield(carrier,'out')
    rel = carrier;
    if ~isfield(rel.out,'gamma_difftrt_target')
        return
    end
elseif isfield(carrier,'gamma_difftrt_target')
    target = carrier.gamma_difftrt_target;
    if ~isstruct(target) || ~isscalar(target) || ~isfield(target,'analysis')
        return
    end
    rel = struct('analysis',target.analysis,'family','gamma','gammascale',2, ...
        'out',struct('gamma_difftrt_target',target));
else
    return
end
try
    psyrat_gamma_difftrt_target(rel);
catch
    return
end

evidence = struct();
evidence.design = ['Recovery design: 400 simulated data sets, 40 participants, two occasions, ' ...
    '50 trials per event per occasion, one moderator, both facets random.'];
evidence.group_g = ['In simulated data, population-marginal group G averaged 0.01 to 0.03 too low. It was within ' ...
    '0.10 of truth in 71% to 84% of the data sets (score from one or both occasions; z = -1.5, 0 and +1.5).'];
if strcmp(rel.analysis,'ic_diff_dynrel_sserrvar_trt')
    evidence.participant_mean_g = ['Mean participant G was within 0.10 of truth in two earlier data sets. ' ...
        'Individual G accuracy was not scored for release.'];
end
evidence.d = ['In simulated data with two occasions, group D averaged 0.55 for a planted 0.43 and 0.61 for a planted 0.66 (score from both occasions). ' ...
    'It missed by more than 0.10 in 60% and 32% of the data sets.'];
end
