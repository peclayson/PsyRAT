function msg = psyrat_engine_notice(rel)
%Human-readable notice flagging that a result was estimated with a native
%(non-CmdStan) engine, for surfacing in the results viewer.
%
%msg = psyrat_engine_notice(rel)
%
%Input:
% rel - the reliability results struct (psyrat_data.rel). rel.engine is the
%  provenance label stamped by psyrat_fit_engine: 'cmdstan' | 'hmc' | 'fitlme'.
%  Optional engine_meta bootstrap records supply per-fit counts and layout.
%
%Output:
% msg - a notice string to show the user (e.g. via warndlg or a viewer label),
%  or '' when no notice is needed: a CmdStan run, or a legacy results file with
%  no engine field (which predates the native engines and is therefore CmdStan).
%
%The CmdStan path is the default and produces no notice, so existing CmdStan
%workflows are visually unchanged. Native runs are flagged as not bit-identical
%to CmdStan (HMC) or as approximate frequentist intervals (fitlme).

% Copyright (C) 2016-2026 Peter E. Clayson
%
%     This program is free software: you can redistribute it and/or modify
%     it under the terms of the GNU General Public License as published by
%     the Free Software Foundation, either version 3 of the License, or
%     any later version.
%
%     This program is distributed in the hope that it will be useful,
%     but WITHOUT ANY WARRANTY; without even the implied warranty of
%     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
%     GNU General Public License for more details.
%
%     You should have received a copy of the GNU General Public License
%     along with this program (gpl.txt). If not, see
%     <http://www.gnu.org/licenses/>.
%

msg = '';
if ~isstruct(rel) || ~isfield(rel,'engine') || isempty(rel.engine)
    return;   % legacy file or unrecorded engine -> treat as CmdStan, no notice
end

switch lower(char(rel.engine))
    case 'cmdstan'
        msg = '';
    case 'hmc'
        msg = ['These results were estimated with the native HMC engine ' ...
            '(hmcSampler), not CmdStan. The draws are genuine Bayesian posterior ' ...
            'samples, but they are NOT bit-identical to a CmdStan run.'];
    case 'fitlme'
        msg = ['These results were estimated with the native fitlme engine ' ...
            '(REML + parametric bootstrap), not CmdStan. Its intervals are ' ...
            'APPROXIMATE (frequentist), NOT Bayesian credible intervals, and may ' ...
            'differ from a CmdStan run.' local_point_source(rel)];
    otherwise
        msg = sprintf(['These results were estimated with the native ''%s'' ' ...
            'engine, not CmdStan; treat them as approximate.'], char(rel.engine));
end

if ~isempty(msg)
    msg = [msg ' Final-inference readiness is unassessed. A CmdStan run also ' ...
        'requires diagnostic and uncertainty validation.'];
end
lines = psyrat_bootstrap_lines(rel);
if ~isempty(lines); msg = strjoin([{msg} lines],' '); end

end

function txt = local_point_source(rel)
%Where the point estimates of a fitlme result come from (G177). Only results that
%record the original REML fit as their point estimator get this text. The words for
%a failed original fit are those of the exported header (psyrat_provenance_lines).
txt = '';
if ~isfield(rel,'engine_meta') || ~isstruct(rel.engine_meta) || ...
        ~isfield(rel.engine_meta,'coefficient_point_estimator') || ...
        ~strcmp(rel.engine_meta.coefficient_point_estimator,'original_reml')
    return;
end
valid = true;
if isfield(rel.engine_meta,'fits')
    valid = arrayfun(@(f) f.original.valid,rel.engine_meta.fits);
end
if ~any(valid)
    txt = [' Point estimates: G and D are the mean of accepted bootstrap coefficients ' ...
        '(the original REML fit failed).'];
else
    txt = ' Point estimates: G, D, and ICC come from the original REML fit';
    if ~all(valid)
        txt = [txt ' (mean of accepted bootstrap coefficients where the original fit failed)'];
    end
    txt = [txt '. The SEM, the SDs, and the cut-score coefficients are means of the bootstrap values.'];
end
end
