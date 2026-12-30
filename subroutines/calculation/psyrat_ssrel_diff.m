function [idtable,adm_all] = psyrat_ssrel_diff(varargin)
%Calculate subject-level difference-score reliability summaries.
%
%idtable = psyrat_ssrel_diff('bp',id_varcov,'bt',trl_varcov,...
%  'er_var',b_sigma,'idtable',idtable,'CI',.95,'est','dep')
%
%One row of idtable is one participant. For each row the function calls
%psyrat_diffrel at that participant's own trial counts and, when the three
%subject-level inputs are given, at that participant's own residual terms.
%Inputs are name-value pairs; the names are matched without regard to case.
%
%ARGUMENT CONTRACT. The inputs sit on THREE different scales, and two names
%say "var" for a quantity that is not a variance:
%
%  (co)variances       bp, bt, wp_cov, wp_cov_ss   used as passed
%  log residual SDs    er_var, er_var_ss1, er_var_ss2   exp() and squared here
%  counts              idtable.trls, trls1, trls2
%
%Required Inputs
% bp - between-person (co)variance draws, draws-by-2-by-2 (id_varcov):
%  (:,1,1) and (:,2,2) are the variances of events 1 and 2, (:,2,1) is their
%  covariance. Variances, not SDs.
% bt - between-trial (co)variance draws, same layout (trl_varcov).
% er_var - LOG residual SD draws, draws-by-2, one column per event
%  (b_sigma). Not a variance despite the name: exponentiated and squared
%  internally, as in psyrat_diffrel.
% idtable - table with one row per participant. Must contain trls. trls1 and
%  trls2 (trials retained for events 1 and 2) are used when present and
%  otherwise both default to trls. A count below 1 is treated as 1. The
%  column id2 (the participant's column index in the subject-level inputs)
%  is needed only for the subject-level inputs below.
% CI - size of the credible interval in decimal format: .95 = 95%
%
%Optional Inputs
% wp_cov - within-person (residual) covariance between the two events, a
%  scalar or one value per draw. Pass the covariance itself, NOT twice it:
%  the factor of 2 is applied internally. Default: 0 (non-concurrent
%  events).
% er_var_ss1, er_var_ss2 - subject-level LOG residual SD draws for events 1
%  and 2, draws-by-participants. Each column is that participant's log
%  residual SD itself, not an offset from the population value (psyrat_ssrel
%  takes an offset in wp_ss; this function does not).
% wp_cov_ss - subject-level residual covariance draws,
%  draws-by-participants. A covariance; the factor of 2 is applied
%  internally.
%  The three subject-level inputs are used only when ALL three are supplied
%  and idtable has an id2 column. Otherwise every row uses er_var and
%  wp_cov. When they are in use, a row whose id2 lies outside 1..number of
%  columns of all three (a non-integer inside the range is rounded) keeps
%  er_var and wp_cov for that row, with no message.
% est - 'dep' (dependability, absolute error; default) or 'gen'
%  (generalizability, relative error). Pass it in lower case.
%
%Outputs
% idtable - the input table with these columns added, one value per row:
%  rel_ll/pt/ul - difference-score coefficient of the type named by est
%  dep_ll/pt/ul - copies of rel_ll/pt/ul, kept for the plotting and table
%   functions (they hold the generalizability coefficient when est = 'gen')
%  icc_ll/pt/ul - ICC from psyrat_diffrel
%  sem_ll/pt/ul - standard error of measurement, from the error variance of
%   the type named by est. The SEM of a draw whose error variance is
%   negative is NaN, not 0 (see the comment at the SEM computation below).
%   sem_pt is then NaN, because it is the mean over all draws; sem_ll and
%   sem_ul are quantiles over the defined draws.
%  bp_var - posterior mean of the between-person variance of the difference
%  ss_errvar - posterior mean of the RELATIVE error variance at this row's
%   trial counts, whatever est is
%  pop_errvar - posterior mean of the two events' residual variances
%   averaged (the same value on every row). When the subject-level inputs
%   are in use it is the mean over every column of er_var_ss1 and er_var_ss2.
% adm_all - optional: the records behind the warning on negative variances, one
%  per participant (psyrat_admissibility). A caller that asks for one
%  participant at a time silences the warning and reports them together.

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

if mod(length(varargin),2)
    error('varargin:incomplete','Inputs are incomplete');
end

req = {'bp','bt','er_var','idtable','CI'};
vals = struct;
for i = 1:length(req)
    ind = find(strcmpi(req{i},varargin),1);
    if isempty(ind)
        error(['varargin:' req{i}],['Missing input: ' req{i}]);
    end
    vals.(req{i}) = varargin{ind+1};
end

idtable = vals.idtable;

ind = find(strcmpi('wp_cov',varargin),1);
if isempty(ind)
    wp_cov = 0;
else
    wp_cov = varargin{ind+1};
end

ind = find(strcmpi('er_var_ss1',varargin),1);
if isempty(ind)
    er_var_ss1 = [];
else
    er_var_ss1 = varargin{ind+1};
end

ind = find(strcmpi('er_var_ss2',varargin),1);
if isempty(ind)
    er_var_ss2 = [];
else
    er_var_ss2 = varargin{ind+1};
end

ind = find(strcmpi('wp_cov_ss',varargin),1);
if isempty(ind)
    wp_cov_ss = [];
else
    wp_cov_ss = varargin{ind+1};
end

ind = find(strcmpi('est',varargin),1);
if isempty(ind)
    est = 'dep';
else
    est = varargin{ind+1};
end

if ~any(strcmp(idtable.Properties.VariableNames,'trls'))
    error('varargin:idtable','idtable must include trls');
end

if ~any(strcmp(idtable.Properties.VariableNames,'trls1'))
    idtable.trls1 = idtable.trls;
end
if ~any(strcmp(idtable.Properties.VariableNames,'trls2'))
    idtable.trls2 = idtable.trls;
end

idtable.rel_pt = zeros(height(idtable),1);
idtable.rel_ll = zeros(height(idtable),1);
idtable.rel_ul = zeros(height(idtable),1);
idtable.icc_pt = zeros(height(idtable),1);
idtable.icc_ll = zeros(height(idtable),1);
idtable.icc_ul = zeros(height(idtable),1);
idtable.sem_pt = zeros(height(idtable),1);
idtable.sem_ll = zeros(height(idtable),1);
idtable.sem_ul = zeros(height(idtable),1);
idtable.bp_var = zeros(height(idtable),1);
idtable.ss_errvar = zeros(height(idtable),1);
idtable.pop_errvar = zeros(height(idtable),1);

bp1 = vals.bp(:,1,1);
bp2 = vals.bp(:,2,2);
bp_cov = vals.bp(:,2,1);
bt1 = vals.bt(:,1,1);
bt2 = vals.bt(:,2,2);
bt_cov = vals.bt(:,2,1);
wp1 = exp(vals.er_var(:,1)).^2;
wp2 = exp(vals.er_var(:,2)).^2;
has_ss = ~isempty(er_var_ss1) && ~isempty(er_var_ss2) && ...
    ~isempty(wp_cov_ss) && any(strcmp(idtable.Properties.VariableNames,'id2'));

ciedge = (1-vals.CI)/2;
pop_wp = mean((wp1 + wp2)./2);
if has_ss
    pop_wp = mean((exp(er_var_ss1(:)).^2 + exp(er_var_ss2(:)).^2)./2);
end

%The kernel warns once per call, and this loop calls it once per participant,
%so a real table would emit one block per row. Suppress the identifier here,
%accumulate the per-row records, and report the aggregate once after the loop.
%Per-participant trial counts are essentially never equal between two
%conditions, so this path is the most exposed one in the toolbox.
adm_ws = warning('off','psyrat:negerrvar');
restoreWarning = onCleanup(@() warning(adm_ws)); %also after an error (G234)
adm_all = [];

for r = 1:height(idtable)
    obs = [max(1,idtable.trls1(r)) max(1,idtable.trls2(r))];
    er_draw = vals.er_var;
    wp_cov_draw = wp_cov;
    wp1_draw = wp1;
    wp2_draw = wp2;
    
    if has_ss
        sid = idtable.id2(r);
        if isnumeric(sid) && isfinite(sid) && sid >= 1 && ...
                sid <= size(er_var_ss1,2) && sid <= size(er_var_ss2,2) && ...
                sid <= size(wp_cov_ss,2)
            sid = round(sid);
            er_draw = [er_var_ss1(:,sid) er_var_ss2(:,sid)];
            wp_cov_draw = wp_cov_ss(:,sid);
            wp1_draw = exp(er_draw(:,1)).^2;
            wp2_draw = exp(er_draw(:,2)).^2;
        end
    else
        if isscalar(wp_cov)
            wp_cov_draw = repmat(wp_cov,size(vals.bp,1),1);
        else
            wp_cov_draw = wp_cov(:);
        end
    end
    
    diffscore = psyrat_diffrel(...
        'bp',vals.bp,...
        'bt',vals.bt,...
        'er_var',er_draw,...
        'wp_cov',wp_cov_draw,...
        'obs',obs,...
        'est',est,...
        'CI',vals.CI);

    rel_err = (wp1_draw ./ obs(1)) + (wp2_draw ./ obs(2));
    rel_err = rel_err - ((2 .* wp_cov_draw) ./ psyrat_harmmean(obs));
    abs_err = rel_err + (bt1 ./ obs(1)) + (bt2 ./ obs(2)) -...
        ((2 .* bt_cov) ./ psyrat_harmmean(obs));
    %The SEM is the square root of an error variance, so a negative variance
    %has no real root and the SEM is genuinely undefined for that draw. It is
    %reported as NaN rather than floored at zero: max(...,0) would print a
    %confident, small SEM for a quantity that is not a variance at all, and
    %would hide the very thing the user needs to see. The error variance itself
    %is recorded below and reaches the user through the difference score's
    %admissibility note.
    if strcmpi(est,'gen')
        errvar_draw = rel_err;
    else
        errvar_draw = abs_err;
    end

    sem_draw = nan(size(errvar_draw));
    sem_draw(errvar_draw >= 0) = sqrt(errvar_draw(errvar_draw >= 0));

    idtable.rel_pt(r) = diffscore.pt;
    idtable.rel_ll(r) = diffscore.ll;
    idtable.rel_ul(r) = diffscore.ul;
    idtable.icc_pt(r) = diffscore.icc_pt;
    idtable.icc_ll(r) = diffscore.icc_ll;
    idtable.icc_ul(r) = diffscore.icc_ul;
    idtable.sem_pt(r) = mean(sem_draw);
    idtable.sem_ll(r) = quantile(sem_draw,ciedge);
    idtable.sem_ul(r) = quantile(sem_draw,1-ciedge);
    idtable.bp_var(r) = mean(bp1 + bp2 - (2*bp_cov));
    idtable.ss_errvar(r) = mean(rel_err);
    idtable.pop_errvar(r) = pop_wp;

    if isfield(diffscore,'admissibility')
        adm_all = [adm_all, diffscore.admissibility]; %#ok<AGROW> one per row
    end
end

clear restoreWarning
psyrat_admissibility_warn(adm_all);

%aliases for compatibility with existing plotting/table functions
idtable.dep_pt = idtable.rel_pt;
idtable.dep_ll = idtable.rel_ll;
idtable.dep_ul = idtable.rel_ul;

end
