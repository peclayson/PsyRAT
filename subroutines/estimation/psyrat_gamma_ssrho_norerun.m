function [gamma_rerun, g21] = psyrat_gamma_ssrho_norerun(RELout, gamma_rerun)
%PSYRAT_GAMMA_SSRHO_NORERUN How the estimation wrapper ends a Gamma design 21 run.
%
%   [gamma_rerun, g21] = psyrat_gamma_ssrho_norerun(RELout, gamma_rerun)
%
%The estimation wrapper (psyrat_computevarcompwarp) refits a model with
%doubled iterations when the early-workflow R-hat/ESS check fails, up to four
%times in a scripted run. Gamma design 21 must not be refitted that way. Its
%estimator has three stages and one numerical retry of its own, fixed before
%the method was evaluated (psyrat_gamma_ssrho_fit), and the engine has
%already applied that rule when the wrapper sees the result. A further refit
%would be a different method from the one that was evaluated.
%
%The wrapper calls this function once per fit, for every design. For a
%result that is not a Gamma 21 result (no RELout.out.ssrho) it returns its
%second input unchanged and an empty g21 and prints nothing, so no other
%design is affected.
%
%For a Gamma 21 result it
%  - returns gamma_rerun = 0, the wrapper's "do not refit" value;
%  - returns g21, a struct the wrapper uses to decide whether there is a
%    result to keep and what to tell the user:
%      failed   true when the stages of any stratum did not complete, so
%               that no participant correlation, G or D exists
%      message  '' or the reason, taken from the stored stage record
%      advice   closing sentence of the scripted-run error
%  - prints the outcome of the stage rule and the verdict of the
%    early-workflow check, one line each.
%
%TWO CHECKS, TWO RECORDS. Whether a Gamma 21 result exists is decided by its
%own stage rule (RELout.out.ssrho{k}.status). The early-workflow check of
%psyrat_checkconv is a different rule with different thresholds, applied to
%the convergence table of the last marginal fit (the accepted one when the
%margins passed). Its verdict stays in
%RELout.out.conv.converged as psyrat_checkconv set it and is shown wherever
%it is shown for other designs. The two can disagree, and neither is
%rewritten to match the other: a complete result whose early-workflow check
%failed is kept and carries that failed verdict, and a result whose stages
%failed is not a result even when the early-workflow check passed.
%
%Inputs
% RELout      - the result of one fit, after psyrat_checkconv
% gamma_rerun - the refit decision made so far ([] when none was made)
%
%See also PSYRAT_GAMMA_SSRHO_FIT, PSYRAT_COMPUTEVARCOMPWARP, PSYRAT_CHECKCONV.

% SPDX-License-Identifier: GPL-3.0-or-later

g21 = [];
if ~(isstruct(RELout) && isscalar(RELout) && isfield(RELout, 'out') && ...
        isstruct(RELout.out) && isfield(RELout.out, 'ssrho'))
    return
end

%One stage record per stratum. A record that is missing its status counts
%as failed: a result that cannot be read is not reported as complete.
records = RELout.out.ssrho;
if ~iscell(records)
    records = {records};
end
failed = isempty(records);
reasons = cell(1, 0);
for k = 1:numel(records)
    r = records{k};
    if isstruct(r) && isscalar(r) && isfield(r, 'status') && strcmp(r.status, 'complete')
        continue
    end
    failed = true;
    if isstruct(r) && isscalar(r) && isfield(r, 'message') && ischar(r.message) && ~isempty(r.message)
        reasons{end + 1} = r.message; %#ok<AGROW>
    else
        reasons{end + 1} = 'The stored stage record could not be read.'; %#ok<AGROW>
    end
end
if failed && isempty(reasons)
    reasons = {'No stage record was stored.'};
end

gamma_rerun = 0;
message = '';
if failed
    message = ['Gamma analysis 21 produced no result. ' strjoin(unique(reasons, 'stable'), ' ')];
end
advice = ['Gamma analysis 21 stops after its single numerical retry and is never refitted ' ...
    'automatically. A new run with more warmup and saved iterations is a separate analysis; ' ...
    'its result records whether the run matched the evaluated configuration.'];
g21 = struct('failed', failed, 'message', message, 'advice', advice);

%Tell the user how the run ended. The wrapper's own lines for this design
%are the ones it prints for every design (the divergence warning, the
%trace-plot note); none of them says whether a Gamma 21 result exists.
if failed
    fprintf('\n%s\n', message);
else
    fprintf('\nGamma analysis 21: all three stages completed. This design is not refitted automatically.\n');
end
early = psyrat_diagnostic_lines(RELout);
if ~isempty(early)
    fprintf('%s (reported beside the stage rule of Gamma analysis 21, which decides whether a result exists)\n', early{1});
end
end
