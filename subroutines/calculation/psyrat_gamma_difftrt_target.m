function [target,stamp] = psyrat_gamma_difftrt_target(REL,target_in,obs_in)
%Versioned target contract for new gamma LS dynamic difference analyses15/16.
%Kept separate from the established Q8 gamma_target migration contract.
%Precedence: explicit target, valid stored target, population-marginal default.
%Trial-count overrides are per-call, not persisted by this target marker. A
%saved summary carrier with user_override is accepted, but a new summary
%resolves counts from its current obs argument or stored per-event defaults.
if nargin < 2; target_in = []; end
if nargin < 3; obs_in = []; end
allowed = {'ic_diff_dynrel_trt','ic_diff_dynrel_sserrvar_trt'};
if ~isfield(REL,'analysis') || ~any(strcmp(REL.analysis,allowed)) || ...
        ~isfield(REL,'family') || ~strcmp(REL.family,'gamma') || ...
        ~isfield(REL,'gammascale') || ~isequal(REL.gammascale,2)
    error('dynrel:gammadifftrttarget','This target contract requires gamma location-scale analysis15 or16.');
end
subject = 'not_applicable';
if strcmp(REL.analysis,allowed{2})
    subject = 'own_observation_variance_with_population_mean_components_at_own_z';
end
stamp = struct('version',2,'analysis',REL.analysis,'parameterization','ls',...
    'surface_target','population_marginal','subject_target',subject,...
    'residual_scheme','population_highest_order_plus_selected_observation',...
    'observation_covariance','zero','mean_covariance','all_six_shared_factor_blocks',...
    'count_rule','nested_shared_trials','occasion_rule','equal_shared_occasions',...
    'surface_count_source','default_per_event_median',...
    'projection','balanced_crossed_D_study_not_exact_irregular_observed_means');
if isfield(REL,'out') && isfield(REL.out,'gamma_difftrt_target')
    saved = REL.out.gamma_difftrt_target;
    if ~isstruct(saved) || ~isscalar(saved) || ~isfield(saved,'version') || ...
            ~(isequal(saved.version,1) || isequal(saved.version,2))
        error('dynrel:gammadifftrttarget','Malformed or unsupported gamma dynamic difference target stamp.');
    end
    %Version 1 carried the analysis-wide label used at the time of the fit.
    %Validate its original contract, then return today's target without that
    %field. The stored result and its fit-time certificate are never modified.
    if isequal(saved.version,1)
        if ~isfield(saved,'maturity') || ~isequal(saved.maturity,'development_only')
            error('dynrel:gammadifftrttarget','Incoherent version-1 maturity field.');
        end
    elseif isfield(saved,'maturity')
        error('dynrel:gammadifftrttarget','Version-2 target stamps cannot carry a maturity label.');
    end
    fields = fieldnames(stamp);
    for k = 1:numel(fields)
        key = fields{k};
        if ~isfield(saved,key)
            error('dynrel:gammadifftrttarget','Incomplete gamma dynamic difference target stamp: %s.',key);
        end
        if ~any(strcmp(key,{'version','surface_target','surface_count_source'})) && ...
                ~isequal(saved.(key),stamp.(key))
            error('dynrel:gammadifftrttarget','Incoherent gamma dynamic difference target field: %s.',key);
        end
    end
    if ~any(strcmp(saved.surface_count_source,{'default_per_event_median','user_override'}))
        error('dynrel:gammadifftrttarget','Unknown stored surface count source.');
    end
    stamp.surface_target = psyrat_gamma_surface_target(saved.surface_target);
end
if ~isempty(target_in)
    stamp.surface_target = psyrat_gamma_surface_target(target_in);
end
if ~isempty(obs_in); stamp.surface_count_source = 'user_override'; end
target = stamp.surface_target;
end
