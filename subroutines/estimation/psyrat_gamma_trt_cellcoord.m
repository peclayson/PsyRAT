function stan_out = psyrat_gamma_trt_cellcoord(stan_in)
%Cell-coordinate form of the two-facet Gamma difference programs.
%
% stan_out = psyrat_gamma_trt_cellcoord(stan_in)
%
% Input
%   stan_in   column cell array of Stan lines: the program of a two-event,
%             test-retest Gamma difference design in which every random effect
%             is sampled as a standardized effect. Known programs (plain or
%             threaded):
%               analysis 10, unpaired, location-scale  (gammascale = 2)
%               analysis 10, unpaired, log-shape       (gammascale = 1)
%               analysis 10, paired, one dispersion per participant and event
%               analysis 10, paired, one dispersion per event
%               analysis 18, paired, one dispersion per event, moderators
%               analyses 15 and 16, unpaired, location-scale, moderators of the
%                 means and of the residual SDs, prior centers from the data
%
% Output
%   stan_out  column cell array of Stan lines for the SAME probability model:
%             same priors, same likelihood, same meaning of b, b_nu or b_sigma,
%             b_dim, b_nu_dim or b_sigma_dim, sd_*, cor_* and rho_e. What
%             changes is which coordinates the sampler moves and where a chain
%             starts.
%
% Called by psyrat_computevarcomp once per fitted data set, as the last step
% before the program is stored and compiled (for analyses 15 and 16 by
% psyrat_build_stan_diffdynrel_trt_chisq there).
%
% Why other coordinates
%   The received programs sample each random effect as a standardized effect
%   next to a free intercept ("noncentered"). With many scores per
%   participant-by-occasion cell the data fix the cell means tightly. The
%   intercept and the mean of the few occasion effects then trade off along a
%   narrow ridge, and each occasion effect trades off against the occasion SD.
%   With two to four occasions almost every fit returned divergent transitions,
%   and a smaller step size did not remove them. Here the sampler moves the
%   quantities that the data determine directly.
%
% What is sampled, in this order; every block is drawn given the earlier ones
%   w_trl, w_to    trial contrasts and the doubly centered trial-by-occasion
%                  grid
%   w_pop          population values: mean and occasion contrasts of the cells
%                  (at moderators of zero), and the slopes of the means, with
%                  the participants' cells integrated out
%   u_po1, u_po2   for every participant, the totals of the participant's
%                  occasion cells of both events around the population values,
%                  with the participant's person-by-trial effects integrated out
%   w_disp_mean,   (one dispersion per participant) the two mean log dispersions,
%   w_disp         with the slopes of the log residual SDs if there are moderators,
%                  then the participants. A log residual SD is sampled as log CV
%                  plus the participant's mean log score mean.
%   w_tid          person-by-trial effects
%   sd_*_unit      every SD is a fixed start scale times a positive unit
%   b_nu, b_nu_dim (one dispersion per event) as received
%   The population mean of the cells is the intercept plus the level means of
%   the random effects. b is drawn from its Gaussian conditional distribution
%   given that sum in generated quantities, so its draws have the same
%   posterior as before. b_dim and, with one dispersion per participant, b_nu
%   or b_sigma (and b_sigma_dim) are functions of the sampled values.
%   Analyses 15 and 16 also report the occasion effects r_occ, the person
%   effects r_id and the log likelihood of the scores (joint_log_lik, in total
%   and by event). r_occ and the first two columns of r_id are drawn in the same
%   way, given the sums that the sampled values fix (r_id also given the
%   participant's deviations of the log residual SDs); the other two columns of
%   r_id are functions of the sampled values.
%
%   The maps use a quadratic approximation of the log likelihood around
%   centers computed from the scores: a score y with center m acts like a
%   Gaussian observation y/m-1 of its log mean, limited to 5 residual SDs, with
%   precision 1/CV^2 averaged over the scores of a participant and event. Before
%   sampling, the program computes the centers and the CVs as an approximate
%   mode of all effects and of the participants' dispersions (effect_mode, ten
%   sweeps). The trial blocks w_trl and w_to use a fixed information of 11 per score
%   instead.
%   Within a pair of events the maps are upper triangular. Where the scores
%   dominate they tend to fixed values, so a change of the correlation or of an
%   SD does not turn the coordinates.
%   The approximation only chooses the maps. Their Jacobians are exact, so the
%   posterior does not depend on it. A poor approximation makes the sampler
%   slower, and it can leave a fit unconverged. No effect is divided by its SD,
%   so an SD near zero costs no precision.
%   Known limits
%   - With one dispersion per participant the last map (w_tid) uses the dispersions
%     at the start. A participant whose residual SD falls far below that value while
%     the person-by-trial SD is large can still cause divergences, mostly with few
%     scores. With three participants the upper tail of the SD of the dispersions was
%     then undersampled; with twelve it was not. A map that follows the current
%     dispersions did not make these divergences rarer in 105 simulated data sets and
%     is not used.
%   - If an SD of event 2 is zero, the scores say nothing about the correlation of
%     that effect, and the upper triangular map turns with it. This correlation
%     then mixes slowly. G and D hardly depend on it.
%
% Where a chain starts
%   The initial values lie within 0.1 of zero on the unconstrained scale (the
%   caller's sampler setting). The centers are constants computed from the
%   data. They shift sampled coordinates, enter no prior and leave the
%   posterior unchanged. Every CV behind them is pulled toward its prior value and
%   stays within a factor of exp(4) of it, and the centers of the participants'
%   dispersions add one step of at most a factor of exp(2). Tied scores therefore
%   do not move the start far.
%   In analyses 15 and 16 the SDs of participants, trials, cells, trials by occasion
%   and persons by trial start at the sizes of these effects in effect_mode, and the
%   trial and trial-by-occasion effects start near their estimates. In analyses 10 and
%   18 these SDs start at a tenth of the noise and these effects at zero. From that
%   start two things went wrong on simulated data. In analyses 10, 15, 16 and 18,
%   chains counted the person-by-trial differences of scores with little noise as
%   noise for hundreds of iterations or more. In analyses 15 and 16, a trial whose
%   scores all lay several times above the others ended far below them and stayed
%   there, because the gamma density with a constant residual SD has a second
%   maximum. All four chains could agree on that solution.
%
% What is taken from the received program
%   As text: the likelihood functions, the data block, the likelihood
%   statement, the correlation outputs, and the prior statements of all SDs,
%   correlations and rho_e and, with one dispersion per event, of the
%   dispersions and their slopes. The unpaired programs without threading
%   write the likelihood as one vector statement: scaled_chi_square_lpdf(y | mu, nu)
%   is the gamma density with shape nu/2 and rate nu/(2*mu).
%   As constants: the means and SDs of the normal priors of the intercepts, the
%   slopes of the means and the mean log dispersions (with the slopes of the log
%   residual SDs), and the prior scale of every SD, which caps its start scale. In
%   analyses 15 and 16 it caps only that of the SDs of the log dispersions; it is the
%   start scale of the occasion SDs, of the trial SD with one trial, and of the
%   trial-by-occasion SD with one trial or one occasion.
%   Supplied priors therefore carry over. Each must be stated once, with a
%   positive SD or scale. In analyses 15 and 16 the two prior means are data.
%   The rest is replaced: the parameters, the transformed parameters and the
%   predictor, pinned by a digest for each known program; the priors of the six
%   blocks of standardized effects; and that likelihood statement, for which the
%   text of scaled_chi_square_lpdf is compared. If one of them changes, the stage
%   stops the build instead of dropping the change without notice.
%
% Not written, although the received programs save them: the standardized
% effects z_* and the realized effects r_*, except r_occ and r_id in analyses 15
% and 16. No result reads the others. Written in addition: the sampled coordinates
% listed above, level_total, trial_cell1, trial_cell2, cell_total1, cell_total2,
% total_person and coordinate_log_density, and for analyses 15 and 16
% occasion_contrast, mean_slope and sd_slope. The convergence check reads the sampled
% coordinates, the correlation factors and level_total, because fresh draws of b
% cannot show that the chains mixed (psyrat_convprefix, codes 33, 39, 51, 63, 64,
% 118).
%
% Analyses 15 and 16 had coordinates of their own until this stage took them over.
% See documentation/gamma_dynamic_twofacet_derivation.md, "Coordinates of the
% sampler".
%
% How it is checked
%   TestGammaTrtCellCoordStage covers the text and needs no CmdStan. That the
%   rewritten programs describe the received model was checked on the compiled
%   programs (CmdStan 2.40.0, 2026-12-22): prior mean and covariance of the
%   predictor against a dense covariance written from the model definition, prior
%   of the hyperparameters, likelihood, gradients, and redrawn coefficients, on
%   designs down to one trial, one occasion and one participant, with seeded
%   errors that the checks had to reject. The program of analyses 15 and 16
%   passed the same checks on 2026-12-24, with its threaded form and with
%   supplied priors. The goldens pin the programs that passed; a golden that
%   changes owes this check again (see tests/fixtures/gamma_trt/README.md).
%
% Copyright (C) 2026 Peter E. Clayson
% SPDX-License-Identifier: GPL-3.0-or-later

id = 'psyrat:gammaTrtCellCoord';
if ~iscellstr(stan_in) || ~iscolumn(stan_in) %#ok<ISCLSTR>
    error(id,'The program must be a column cell array of character lines.');
end

%% 1. Blocks of the received program
heads = {'functions {','data {','parameters {','transformed parameters {', ...
    'model {','generated quantities {'};
at = zeros(1,numel(heads));
for k = 1:numel(heads)
    at(k) = local_line(stan_in,heads{k});
end
if ~issorted(at,'strictascend')
    error(id,'The blocks of the received program are out of order.');
end
fn      = stan_in(at(1):at(2)-1);
effects = stan_in(at(3):at(5)-1); %parameters and transformed parameters
model   = stan_in(at(5):at(6)-1);
%Analyses 15 and 16 come with a transformed data block that only unpacks the
%moderators. The new program does that itself, so the block is replaced, and
%pinned with the other replaced lines in step 4.
data = stan_in(at(2):at(3)-1);
unpack = find(strcmp(data,'transformed data {'));
if isempty(unpack), unpack = numel(data)+1; end
part.functions    = fn(1:end-1);
part.data         = data(1:unpack(1)-1);
part.correlations = stan_in(at(6)+1:end);
if ~strcmp(fn{end},'}')
    error(id,'The functions block of the received program does not end with its closing brace.');
end
if ~strcmp(part.correlations{end},'}') || ...
        ~all(startsWith(part.correlations(1:end-1),{'corr_matrix[','real cor_'}))
    error(id,'The generated quantities of the received program are not the known correlation outputs.');
end

%% 2. Which of the known programs is it?
%participant: one dispersion per participant and event (otherwise one per
%event). sigma: that dispersion is a log residual SD; shape: it is a log shape,
%of a participant (nu) or of an event.
%slopes: moderators of the means and dispersions, common to both events (analysis
%18). dynamic: moderators in one column per event, slopes of the log residual SDs,
%prior means from the data (analyses 15 and 16). All of it is read from the
%parameter lines, which the digest of step 4 pins.
is.paired      = any(startsWith(effects,'real<lower=-0.95, upper=0.95> rho_e;'));
is.unpaired    = ~is.paired; %the two events have separate rows
is.participant = any(startsWith(effects,'vector<lower=0>[4] sd_id;'));
is.event       = ~is.participant;
is.sigma       = any(startsWith(effects,'vector[2] b_sigma;'));
is.shape       = ~is.sigma;
is.nu          = is.participant && is.shape;
is.slopes      = any(strcmp(effects,'matrix[KDIM,2] b_dim;'));
is.dynamic     = any(startsWith(effects,'vector[KDIM] b_sigma_dim;'));
is.static      = ~is.dynamic;
is.moderated   = is.slopes || is.dynamic;
is.noslopes    = ~is.moderated;
if is.event && (is.unpaired || is.sigma) || is.participant && is.slopes || is.paired && is.sigma || ...
        is.dynamic && ~(is.unpaired && is.participant && is.sigma)
    error(id,'The received program is not one of the known two-facet Gamma difference programs.');
end

%% 3. Model block: predictor (replaced), priors (kept or used as constants), likelihood
if is.unpaired, local_check_density(part.functions); end
first = local_line(model,'// priors including all constants');
last  = local_line(model,'// likelihood including all constants');
[part.priors,slot] = local_priors(model(first+1:last-1),is);
part.likelihood = local_likelihood(model(last:end),is);
slot.person = '2'; slot.scale = 'nu'; slot.nmod = 'KDIM';
if is.participant, slot.person = '4'; end
if is.sigma, slot.scale = 'sigma'; end
if is.dynamic, slot.nmod = 'N_MOD'; end

%% 4. The replaced lines must be the ones this stage was written for
replaced = strjoin([data(unpack(1):end); effects; model(1:first)],newline);
if ~any(strcmp(psyrat_hash_struct(replaced),local_replaced_digests()))
    error(id,['The received two-facet Gamma difference program changed in its parameters, its ' ...
        'transformed parameters or its predictor, which the cell-coordinate stage replaces. ' ...
        'Review psyrat_gamma_trt_cellcoord against the new text, then update ' ...
        'local_replaced_digests.']);
end

%% 5. Assemble: rows of the text table that apply, slots filled, received parts put in place
table = local_text();
use = cellfun(@(tag) isempty(tag) || all(cellfun(@(name) is.(name),strsplit(tag))),table(:,1));
stan_out = local_assemble(table(use,2),slot,part);
end

%==========================================================================
% Reading the received program
%==========================================================================
function k = local_line(lines,text)
%Index of the one line of LINES that equals TEXT.
k = find(strcmp(lines,text));
if ~isscalar(k)
    error('psyrat:gammaTrtCellCoord', ...
        ['The received program does not contain exactly one line "%s". Review ' ...
        'psyrat_gamma_trt_cellcoord against the new text.'],text);
end
end

function [kept,slot] = local_priors(lines,is)
%Sort the prior statements. KEPT holds, as received and in order, those of the
%SDs, the correlation factors, rho_e and (with one dispersion per event) the
%dispersion coefficients. SLOT holds constants as text, without a numeric round
%trip: mean and SD of the other normal priors, which the coordinates include, and
%the scale of every SD prior, which caps the start scale of that SD. In analyses 15
%and 16 the two prior means are the names of data vectors with one entry per event,
%and every facet has a quartic tail statement next to its SD prior. A statement of
%any other kind stops the build.
id = 'psyrat:gammaTrtCellCoord';
number = '(-?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?)';
center = ['(\[' number(2:end-1) ', ' number(2:end-1) '\]''|' number(2:end-1) ')']; %one per event, or one for both
scale = 'nu';
if is.sigma, scale = 'sigma'; end
means = {center,center}; %prior means of the intercepts and of the mean log dispersions
if is.dynamic, means = {'(mu_prior_center)','(log_sigma_prior_center)'}; end
sd = {'id1','id2','id3','id4','trl','occ','tid','oid','to'};
slot = cell2struct(repmat({''},6+numel(sd),1),[{'b_mean','b_sd','disp_mean','disp_sd','slope_sd','disp_slope_sd'},sd],1);
if is.noslopes, slot.slope_sd = '1'; end %the entry is never used
if is.static, slot.disp_slope_sd = '1'; end %nor this one
if is.event, slot.id3 = '-'; slot.id4 = '-'; end %no participant dispersion
kept = cell(0,1); effects = cell(1,0); factors = cell(1,0); tails = cell(1,0);
for k = 1:numel(lines)
    line = lines{k};
    token = regexp(line,'^to_vector\(z_(id|trl|occ|tid|oid|to)\) ~ std_normal\(\);$','tokens','once');
    if ~isempty(token)
        effects(end+1) = token; %#ok<AGROW> %standardized effects: replaced by the new coordinates
        continue
    end
    token = regexp(line,['^b ~ normal\(' means{1} ', ' number '\);$'],'tokens','once');
    if ~isempty(token)
        slot = local_constants(slot,{'b_mean','b_sd'},token,line);
        continue
    end
    token = regexp(line,['^b_' scale ' ~ normal\(' means{2} ', ' number '\);$'],'tokens','once');
    if ~isempty(token)
        slot = local_constants(slot,{'disp_mean','disp_sd'},token,line);
        if is.event, kept{end+1,1} = line; end %#ok<AGROW> %stays a parameter
        continue
    end
    if is.slopes
        token = regexp(line,['^to_vector\(b_dim\) ~ normal\(0,' number '\);$'],'tokens','once');
        if ~isempty(token)
            slot = local_constants(slot,{'slope_sd'},token,line);
            continue
        end
        if ~isempty(regexp(line,['^to_vector\(b_nu_dim\) ~ normal\(0,' number '\);$'],'once'))
            kept{end+1,1} = line; %#ok<AGROW>
            continue
        end
    end
    if is.dynamic
        token = regexp(line,['^b_dim ~ normal\(0, ' number '\);$'],'tokens','once');
        if ~isempty(token)
            slot = local_constants(slot,{'slope_sd'},token,line);
            continue
        end
        token = regexp(line,['^b_sigma_dim ~ normal\(0, ' number '\);$'],'tokens','once');
        if ~isempty(token)
            slot = local_constants(slot,{'disp_slope_sd'},token,line);
            continue
        end
    end
    kept{end+1,1} = line; %#ok<AGROW>
    if is.dynamic
        token = regexp(line,['^target \+= -dot_self\(square\(sd_(id|trl|occ|tid|oid|to) / ' number ...
            '\)\); // proper quartic SD tail$'],'tokens','once');
        if ~isempty(token)
            tails(end+1) = token(1); %#ok<AGROW>
            continue
        end
    end
    token = regexp(line,['^sd_(id|id\[[1-4]\]|trl|occ|tid|oid|to) ~ ' ...
        '(?:student_t\(3, 0, |normal\(0, )' number '\);$'],'tokens','once');
    if ~isempty(token)
        name = {regexprep(token{1},'[\[\]]','')};
        if strcmp(name,'id'), name = {'id1','id2'}; end
        slot = local_constants(slot,name,repmat(token(2),1,numel(name)),line);
        continue
    end
    token = regexp(line,'^L_(id|trl|occ|tid|oid|to) ~ lkj_corr_cholesky\([^()]+\);$','tokens','once');
    if ~isempty(token)
        factors(end+1) = token; %#ok<AGROW>
    elseif ~(is.paired && ~isempty(regexp(line,['^rho_e ~ normal\(0, ' number '\);$'],'once')))
        error(id,'The prior statement "%s" is not of a kind the cell-coordinate stage knows.',line);
    end
end
missing = fieldnames(slot);
missing = missing(structfun(@isempty,slot));
facets = {'id','occ','oid','tid','to','trl'};
if ~isempty(missing) || ~isequal(sort(effects),facets) || ~isequal(sort(factors),facets) || ...
        is.dynamic && ~isequal(sort(tails),facets)
    error(id,['The received program does not state every prior that the stage needs exactly once ' ...
        '(no statement for: %s; effects: %s; correlations: %s; tails: %s).'],strjoin(missing,', '), ...
        strjoin(effects,', '),strjoin(factors,', '),strjoin(tails,', '));
end
%With one center per event the text table names the event, or the loop variable
%that runs over the events.
for name = {'b_mean','disp_mean'}
    both = slot.(name{1}); each = regexp(both,'[^\[\], '']+','match');
    slot.([name{1} '_1']) = each{1}; slot.([name{1} '_2']) = each{end};
    loop = both;
    if both(1) == '[', loop = [both(1:end-1) '[%s]']; end
    if is.dynamic %the name of a data vector with one entry per event
        slot.([name{1} '_1']) = [both '[1]']; slot.([name{1} '_2']) = [both '[2]'];
        loop = [both '[%s]'];
    end
    slot.([name{1} '_e']) = strrep(loop,'%s','e'); slot.([name{1} '_j']) = strrep(loop,'%s','j');
end
end

function slot = local_constants(slot,names,values,line)
%Store the numbers of one prior statement, as text. It must be the only statement
%for its parameter, because two statements multiply. Its last number is an SD or a
%scale and must be positive: Stan checks the statements that stay in the program,
%but not a number that has become part of a constant.
if ~all(cellfun(@(name) isempty(slot.(name)),names)) || ~(str2double(values{end}) > 0)
    error('psyrat:gammaTrtCellCoord', ...
        ['The prior statement "%s" is repeated, or its SD or scale is not positive. Check the ' ...
        'supplied priors.'],line);
end
for k = 1:numel(names), slot.(names{k}) = values{k}; end
end

function local_check_density(functions)
%The unpaired likelihood without threading is written as a gamma density
%(local_likelihood). That is right for this text of the received function only.
known = {
    '  real scaled_chi_square_lpdf(real y, real mu, real nu) {'
    '    if (y <= 0) {'
    '      return negative_infinity();'
    '    }'
    '    return log(nu) - log(mu) + chi_square_lpdf(y * nu / mu | nu);'
    '  }'};
if numel(functions) < 1+numel(known) || ~isequal(functions(2:1+numel(known)),known)
    error('psyrat:gammaTrtCellCoord', ...
        ['The received program defines scaled_chi_square_lpdf differently. Review ' ...
        'local_likelihood in psyrat_gamma_trt_cellcoord against the new text.']);
end
end

function lines = local_likelihood(received,is)
%The likelihood statement, with the mean and shape vectors it reads.
id = 'psyrat:gammaTrtCellCoord';
copula = 'biv_scaled_chisq_copula_log_density(meas1[n], meas2[n], mu1[n], mu2[n], nu1[n], nu2[n], rho_e);';
plain = {
    'for (n in 1:NOBS) {'
    ['  target += ' copula]
    '}'};
threaded = {'target += reduce_sum(partial_log_lik, seq, grainsize, meas1, meas2, mu1, mu2, nu1, nu2, rho_e);'};
if is.unpaired
    plain{2} = '  target += scaled_chi_square_lpdf(meas[n] | mu[n], nu[n]);';
    threaded = {'target += reduce_sum(partial_log_lik, seq, grainsize, meas, mu, nu);'};
end
head = {'// likelihood including all constants'};
if isequal(received,[head; plain; {'}'}])
    known = plain;
elseif isequal(received,[head; threaded; {'}'}])
    known = threaded;
else
    error(id,'The likelihood statement of the received program is not one of the known forms.');
end
if is.paired
    lines = [{
        'mu1 = exp(mu1);'
        'mu2 = exp(mu2);'
        '// likelihood including all constants (statement of the source program)'
        }; known];
    return
end
if isequal(known,threaded)
    note = {'// likelihood including all constants (statement of the source program)'};
    statement = strcat({'  '},known);
else
    note = {
        '// likelihood including all constants. scaled_chi_square_lpdf(y | mu, nu) of the source'
        '// program is the gamma density with shape nu/2 and rate nu/(2*mu), written as a vector.'};
    statement = {'  target += gamma_lpdf(meas | 0.5 * nu, (0.5 * nu) ./ mu);'};
end
if is.sigma
    shape = {
        '  vector[NOBS] sigma = exp(total_person[ID,3] .* meas1 + total_person[ID,4] .* meas2);'
        '  vector[NOBS] nu = 2 * square(mu ./ sigma);'};
else
    shape = {'  vector[NOBS] nu = exp(total_person[ID,3] .* meas1 + total_person[ID,4] .* meas2);'};
end
lines = [note; {'{'; '  vector[NOBS] mu = exp(mu1 .* meas1 + mu2 .* meas2);'}; shape; statement; {'}'}];
end

function digests = local_replaced_digests()
%SHA-256 (psyrat_hash_struct of the lines joined by newlines) of the received
%transformed data block (analyses 15 and 16 only), parameters block,
%transformed-parameters block and model block down to the line
%"// priors including all constants", one digest per known program. None
%of these lines holds a prior value, and threading does not change them. To
%recompute one after a reviewed change of the text: take those lines of the
%received program in order and hash them the same way.
digests = {
    '3851ef68aa9c2e0b3a07919e6893255c0d48532ca6c97adfc682be1c5ed662c7' %analysis 10, unpaired, log residual SD
    '341f4ccf9192642ee67d194d73d107759b075684681546c432d4908f1eb61bb6' %analysis 10, unpaired, log shape
    '0732e30cd2aaf3852f0a2932df94fc50eba32facdbc06f9e17f4d2290c4d8d57' %analysis 10, paired, dispersion per participant and event
    '0f1d52caed098bb71f80be5824a51c99f48cdad871e9c429facee40f8e572139' %analysis 10, paired, dispersion per event
    '0d78d2e4c931c8de72be2c50dfa6e47d531e2fe8281bec0bcd6a0fe11b03a37c' %analysis 18
    'e10a68805f43a965384c3579ea0264e8691eb2a3530e96286046bfc27624c5dd' %analyses 15 and 16
    };
end

%==========================================================================
% Writing the cell-coordinate program
%==========================================================================
function lines = local_assemble(lines,slot,part)
%Fill the slots {name} inside the table lines, then replace each line that
%consists of one part name by the lines taken from the received program.
names = fieldnames(slot);
for k = 1:numel(names)
    lines = strrep(lines,['{' names{k} '}'],slot.(names{k}));
end
names = fieldnames(part);
for k = 1:numel(names)
    at = local_line(lines,['{' names{k} '}']);
    lines = [lines(1:at-1); part.(names{k}); lines(at+1:end)];
end
%Analyses 15 and 16 report the log likelihood of the scores, which needs the
%predictor of the model block once more. It is copied from there, so the two cannot
%differ.
at = find(strcmp(lines,'{predictor}'));
if ~isempty(at)
    first = local_line(lines,'mu1 = to_vector(cell_total1)[PO_cell]+to_vector(trial_cell1)[OT_cell];');
    last = local_line(lines,'  mu1 += effects[TID_row,1]; mu2 += effects[TID_row,2];') + 1; %with its closing brace
    lines = [lines(1:at-1); strcat({'  '},lines(first:last)); lines(at+1:end)];
end
end

function table = local_text()
%Stan text of all known programs. Column 1 names the programs that contain a
%line (empty: all of them; two names: both must hold). Column 2 is the line;
%{name} is a slot or a part of the received program (see local_assemble).
table = {
    '' '{functions}'
    '' '  // Columns are an isometry onto the zero-sum subspace; no variance inflation.'
    '' '  matrix zero_sum(matrix H) {'
    '' '    int N = rows(H) + 1;'
    '' '    int K = cols(H);'
    '' '    matrix[N,K] out = rep_matrix(0,N,K);'
    '' '    row_vector[K] sums = rep_row_vector(0,K);'
    '' '    for (j in 1:K) sums[j] = sum(H[,j]);'
    '' '    if (N > 1) for (i in 1:(N-1)) out[i] = H[i] - sums/(N+sqrt(N));'
    '' '    out[N] = -sums/sqrt(N);'
    '' '    return out;'
    '' '  }'
    '' '  // Squared entries of the zero_sum isometry for N levels: N x (N-1).'
    '' '  matrix isometry_squared(int N) {'
    '' '    matrix[N,N-1] out;'
    '' '    real a = 1.0/(N+sqrt(N));'
    '' '    for (i in 1:(N-1)) {'
    '' '      for (r in 1:(N-1)) out[r,i] = (r==i) ? square(1-a) : square(a);'
    '' '      out[N,i] = 1.0/N;'
    '' '    }'
    '' '    return out;'
    '' '  }'
    '' '  // Doubly centered R x C grid from (R-1)*(C-1) isometric coordinates (column-major).'
    '' '  matrix centered_grid(vector h, int R, int C) {'
    '' '    matrix[R,C-1] by_row = zero_sum(to_matrix(h, R-1, C-1));'
    '' '    return zero_sum(by_row'')'';'
    '' '  }'
    '' '  // Correlation Cholesky factor of a 2 x 2 covariance (unit first diagonal).'
    '' '  matrix corr_factor(matrix S) {'
    '' '    matrix[2,2] L = rep_matrix(0,2,2);'
    '' '    real rho = S[1,2]/sqrt(S[1,1]*S[2,2]);'
    '' '    L[1,1] = 1;'
    '' '    L[2,1] = rho;'
    '' '    L[2,2] = sqrt((S[1,1]*S[2,2]-square(S[1,2]))/(S[1,1]*S[2,2]));'
    '' '    return L;'
    '' '  }'
    '' '  // Fixed shape-9 anchor: 11 times the diagonal count information in'
    '' '  // the exact zero_sum isometry. Counts of the final level enter once.'
    '' '  matrix facet_information(array[] int index, vector event1, vector event2, int N) {'
    '' '    matrix[N,2] counts = rep_matrix(0,N,2);'
    '' '    matrix[N-1,2] information = rep_matrix(0,N-1,2);'
    '' '    real a = 1.0/(N+sqrt(N));'
    '' '    for (n in 1:size(index)) {'
    '' '      counts[index[n],1] += event1[n];'
    '' '      counts[index[n],2] += event2[n];'
    '' '    }'
    '' '    if (N>1) for (e in 1:2) {'
    '' '      real first_total = sum(counts[1:(N-1),e]);'
    '' '      for (i in 1:(N-1)) {'
    '' '        information[i,e] = 11*(square(1-a)*counts[i,e]'
    '' '          + square(a)*(first_total-counts[i,e]) + counts[N,e]/N);'
    '' '        if (!(information[i,e]>=0) || is_inf(information[i,e]) || is_nan(information[i,e]))'
    '' '          reject("Facet information constants must be finite and nonnegative");'
    '' '      }'
    '' '    }'
    '' '    return information;'
    '' '  }'
    'static' '  // Symmetric partial noncentering, H=w*(Sigma^-1+C)^-1/2.'
    'dynamic' '  // Symmetric partial noncentering, H=(w+pull*R)*R with R=(Sigma^-1+C)^-1/2. pull is the information times the'
    'dynamic' '  // estimate from the scores, by coordinate and event: at w=0, H is that estimate, drawn toward zero.'
    'dynamic' '  // With a constant residual SD the gamma density has a second maximum for a trial whose scores all lie far'
    'dynamic' '  // above the others. From H=0 a chain could end there.'
    '' '  // The final column is the NORMALIZED prior on w, including the full'
    '' '  // transformation Jacobian after cancellation with the Gaussian normalizer.'
    '' '  // Direct whitening avoids subtracting correlated H values or dividing by L22.'
    'static' '  matrix facet_partial(matrix w, vector sd, matrix L, data matrix information) {'
    'dynamic' '  matrix facet_partial(matrix w, vector sd, matrix L, data matrix information, data matrix pull) {'
    '' '    int J = rows(w);'
    '' '    matrix[J,3] mapped = rep_matrix(0,J,3);'
    '' '    real scale = max(sd);'
    '' '    real u = sd[1]/scale;'
    '' '    real v = sd[2]/scale;'
    '' '    real rho = L[2,1];'
    '' '    real ell = L[2,2];'
    '' '    if (J>0) for (i in 1:J) {'
    '' '      real a1 = information[i,1]*square(sd[1]);'
    '' '      real a2 = information[i,2]*square(sd[2]);'
    '' '      real cross_scale = sqrt(information[i,1])*sqrt(information[i,2])*sd[1]*sd[2]*ell;'
    '' '      real K = 1+a1+a2+square(cross_scale);'
    '' '      real root_K = sqrt(K);'
    '' '      real denominator = sqrt(square(u)+square(v)'
    '' '        + (a1*square(v)+a2*square(u))*square(ell)+2*u*v*ell*root_K);'
    '' '      real s11 = sd[1]*(u*(1+a2*square(ell))/root_K+v*ell)/denominator;'
    '' '      real s12 = sd[1]*v*rho/(root_K*denominator);'
    '' '      real s22 = sd[2]*(v*(1+a1*square(ell))/root_K+u*ell)/denominator;'
    'static' '      real z1 = (w[i,1]*(u*(1+a2*square(ell))/root_K+v*ell)'
    'static' '        + w[i,2]*v*rho/root_K)/denominator;'
    'static' '      real z2 = (-w[i,1]*rho*(u*a2*ell/root_K+v)'
    'static' '        + w[i,2]*(v*ell*(1+a1)/root_K+u))/denominator;'
    'static' '      mapped[i,1] = w[i,1]*s11+w[i,2]*s12;'
    'static' '      mapped[i,2] = w[i,1]*s12+w[i,2]*s22;'
    'dynamic' '      real w1 = w[i,1]+s11*pull[i,1]+s12*pull[i,2];'
    'dynamic' '      real w2 = w[i,2]+s12*pull[i,1]+s22*pull[i,2];'
    'dynamic' '      real z1 = (w1*(u*(1+a2*square(ell))/root_K+v*ell)'
    'dynamic' '        + w2*v*rho/root_K)/denominator;'
    'dynamic' '      real z2 = (-w1*rho*(u*a2*ell/root_K+v)'
    'dynamic' '        + w2*(v*ell*(1+a1)/root_K+u))/denominator;'
    'dynamic' '      mapped[i,1] = w1*s11+w2*s12;'
    'dynamic' '      mapped[i,2] = w1*s12+w2*s22;'
    '' '      mapped[i,3] = -0.5*(square(z1)+square(z2)+log(K))-log(2*pi());'
    '' '    }'
    '' '    return mapped;'
    '' '  }'
    '' '  // Information constants of the doubly centered coordinates of an R x C grid.'
    '' '  // counts[r,c] = observations of cell (r,c) in one event. Entry (i,j) is 11 times the'
    '' '  // sum over cells of counts[r,c] * B_R[r,i]^2 * B_C[c,j]^2, where B_R and B_C are the'
    '' '  // zero_sum isometries of the rows and of the columns. Returned column-major.'
    '' '  vector grid_information(matrix counts) {'
    '' '    int R = rows(counts);'
    '' '    int C = cols(counts);'
    '' '    matrix[R-1,C-1] information = 11 * (isometry_squared(R)'' * counts * isometry_squared(C));'
    '' '    for (i in 1:(R-1)) for (j in 1:(C-1))'
    '' '      if (!(information[i,j]>=0) || is_inf(information[i,j]) || is_nan(information[i,j]))'
    '' '        reject("Grid information constants must be finite and nonnegative");'
    '' '    return to_vector(information);'
    '' '  }'
    '' '  // Person-by-trial levels. A level has two effects d, one per event, with prior N(0,S), S = F*F'''
    '' '  // and F = diag(sd)*L. Its scores act like Gaussian data with information matrix C; the columns'
    '' '  // of c hold C[1,1], C[1,2] and C[2,2] of every level. level_gain returns the covariance'
    '' '  // (S^-1+C)^-1 in the same layout. Neither function divides by an SD or by L[2,2].'
    '' '  matrix level_gain(matrix c, vector sd, matrix L) {'
    '' '    int J = rows(c);'
    '' '    matrix[J,3] gain;'
    '' '    real rho = L[2,1];'
    '' '    real ell2 = square(L[2,2]);'
    '' '    vector[J] a11 = c[,1]*square(sd[1]);'
    '' '    vector[J] a12 = c[,2]*(sd[1]*sd[2]);'
    '' '    vector[J] a22 = c[,3]*square(sd[2]);'
    '' '    vector[J] K = 1+a11+2*rho*a12+a22+ell2*(a11 .* a22-square(a12));'
    '' '    gain[,1] = square(sd[1])*(1+ell2*a22) ./ K;'
    '' '    gain[,2] = sd[1]*sd[2]*(rho-ell2*a12) ./ K;'
    '' '    gain[,3] = square(sd[2])*(1+ell2*a11) ./ K;'
    '' '    return gain;'
    '' '  }'
    '' '  // Effects of every level from its coordinates w, for a quadratic log likelihood with linear'
    '' '  // term v. In z = F^-1*d the prior is N(0,I) and the posterior precision is B = I+F''*C*F = T*T'','
    '' '  // so z = T''^-1*(w-T^-1*F''*v) and |dz/dw| = det(B)^-1/2. F is upper and T lower triangular, so'
    '' '  // dd/dw = F*T''^-1 is upper triangular: it tends to fixed values when the scores dominate and to F'
    '' '  // when the prior does. With a lower F it would rotate as sd and L change. Columns 1 and 2 return d.'
    '' '  // Column 3 is the log prior density of d plus log |dd/dw|, all constants included.'
    '' '  matrix level_effects(matrix w, matrix v, matrix c, vector sd, matrix L) {'
    '' '    int J = rows(w);'
    '' '    matrix[J,3] out;'
    '' '    real rho = L[2,1];'
    '' '    real ell = L[2,2];'
    '' '    vector[J] a11 = c[,1]*square(sd[1]);'
    '' '    vector[J] a12 = c[,2]*(sd[1]*sd[2]);'
    '' '    vector[J] a22 = c[,3]*square(sd[2]);'
    '' '    vector[J] K = 1+a11+2*rho*a12+a22+square(ell)*(a11 .* a22-square(a12));'
    '' '    vector[J] T11 = sqrt(1+square(ell)*a11);'
    '' '    vector[J] T21 = ell*(rho*a11+a12) ./ T11;'
    '' '    vector[J] T22 = sqrt(K) ./ T11;'
    '' '    vector[J] h1 = ell*sd[1]*v[,1] ./ T11;'
    '' '    vector[J] z2 = (w[,2]-(rho*sd[1]*v[,1]+sd[2]*v[,2]-T21 .* h1) ./ T22) ./ T22;'
    '' '    vector[J] z1 = (w[,1]-h1-T21 .* z2) ./ T11;'
    '' '    out[,1] = sd[1]*(ell*z1+rho*z2);'
    '' '    out[,2] = sd[2]*z2;'
    '' '    out[,3] = -0.5*(square(z1)+square(z2)+log(K))-log(2*pi());'
    '' '    return out;'
    '' '  }'
    '' '  // Information of the levels when the two scores of a pair have residual correlation rho.'
    '' '  matrix level_information(data matrix info, real rho) {'
    '' '    return append_col(append_col(info[,1],-rho*info[,2]),info[,3])/(1-square(rho));'
    '' '  }'
    '' '  // Vectors with K components of event 1 followed by the same K components of event 2. The'
    '' '  // components are independent a priori, the two events of component k have the upper covariance'
    '' '  // factor [a[k,1],a[k,2]; 0,a[k,3]], so F = [diag(a[,1]),diag(a[,2]); 0,diag(a[,3])] is a factor'
    '' '  // of the whole covariance. Component 1 has its own factor, all others share one. Entries after'
    '' '  // the first 2K (slopes, in units of their prior SD) have the identity as their factor.'
    '' '  // event_factor returns the three entries for SDs sd and the lower correlation factor L.'
    '' '  row_vector event_factor(vector sd, matrix L) {'
    '' '    return [sd[1]*L[2,2],sd[1]*L[2,1],sd[2]];'
    '' '  }'
    '' '  matrix pair_factor(row_vector first, row_vector other, int K) {'
    '' '    matrix[K,3] a = rep_matrix(other,K);'
    '' '    a[1] = first;'
    '' '    return a;'
    '' '  }'
    '' '  matrix factor_transpose_times(matrix a, matrix C) {'
    '' '    int K = rows(a);'
    '' '    matrix[rows(C),cols(C)] out = C;'
    '' '    out[1:K] = diag_pre_multiply(a[,1],C[1:K]);'
    '' '    out[(K+1):(2*K)] = diag_pre_multiply(a[,2],C[1:K])+diag_pre_multiply(a[,3],C[(K+1):(2*K)]);'
    '' '    return out;'
    '' '  }'
    '' '  vector factor_times(matrix a, vector z) {'
    '' '    int K = rows(a);'
    '' '    vector[rows(z)] out = z;'
    '' '    out[1:K] = a[,1] .* z[1:K]+a[,2] .* z[(K+1):(2*K)];'
    '' '    out[(K+1):(2*K)] = a[,3] .* z[(K+1):(2*K)];'
    '' '    return out;'
    '' '  }'
    '' '  // Lower factor T of I+F''*C*F, given F''*C: the posterior precision of z when F*z has prior'
    '' '  // z ~ N(0,I) and the scores act like Gaussian data with information C about F*z.'
    '' '  matrix whitening(matrix a, matrix FC) {'
    '' '    matrix[rows(FC),rows(FC)] B = factor_transpose_times(a,FC'');'
    '' '    return cholesky_decompose(add_diag(0.5*(B+B''),1));'
    '' '  }'
    '' '  // Rows that hold a score.'
    '' '  array[] int rows_with(vector seen) {'
    '' '    array[num_elements(seen)] int at;'
    '' '    int k = 0;'
    '' '    for (n in 1:num_elements(seen)) if (seen[n] == 1) { k += 1; at[k] = n; }'
    '' '    return at[1:k];'
    '' '  }'
    '' '  // Gamma shape of every score at log means u. With a constant SD the shape goes with the squared mean, and'
    '' '  // log_cv belongs to the mean of the participant''s log means; otherwise it is the log CV of all scores.'
    '' '  vector score_shape(vector u, vector log_cv, array[] int person, int constant_sd) {'
    '' '    int N = num_elements(u);'
    '' '    vector[N] x = -2*log_cv[person];'
    '' '    if (constant_sd == 1) {'
    '' '      int P = num_elements(log_cv);'
    '' '      vector[P] total = rep_vector(0,P);'
    '' '      vector[P] count = rep_vector(0,P);'
    '' '      for (n in 1:N) { total[person[n]] += u[n]; count[person[n]] += 1; }'
    '' '      for (n in 1:N) x[n] += 2*(u[n]-total[person[n]]/count[person[n]]);'
    '' '    }'
    '' '    return exp(fmin(fmax(x,-9),16));'
    '' '  }'
    '' '  // y/m-1 of every score for the log mean u, at most 5 residual SDs so that no outlier moves a center far.'
    '' '  vector score_deviation(vector y, vector u, vector shape) {'
    '' '    return fmin(y .* exp(-u)-1,5*inv_sqrt(shape));'
    '' '  }'
    '' '  // Approximate mode of the effects of one event, from its scores y. The log mean of score n is the sum of'
    '' '  // effect[place[n]]: occasion, participant, trial, cell, trial by occasion, person by trial, with the levels of the'
    '' '  // six facets stored one after another (sizes). Every sweep takes a scoring step per facet and re-estimates'
    '' '  // the facet''s precision, then takes two steps on the log CV of the participants, from the gamma score equation in'
    '' '  // which each score counts with its share of residual degrees of freedom. Returned one after another: effects,'
    '' '  // precisions of the facets, log CVs, the estimates of the log CVs from the scores alone, and their information.'
    '' '  // The result enters no density. It only places and scales the coordinates.'
    '' '  vector effect_mode(vector y, array[,] int place, array[] int sizes, row_vector origin, int constant_sd,'
    '' '                     real prior_log_cv) {'
    '' '    int N = num_elements(y);'
    '' '    int O = sizes[1];'
    '' '    int P = sizes[2];'
    '' '    int R = sizes[3];'
    '' '    int L = sizes[6];'
    '' '    int M = sum(sizes);'
    '' '    array[6] int start;'
    '' '    array[N] int person;'
    '' '    array[L] int level_person = rep_array(1,L);'
    '' '    array[L] int level_trial = rep_array(1,L);'
    '' '    vector[M] effect = rep_vector(0,M);'
    '' '    vector[P] log_cv = rep_vector(prior_log_cv,P);'
    '' '    vector[P] log_cv_score;'
    '' '    vector[P] log_cv_info;'
    '' '    vector[6] precision = [0,4,10,10,10,10]'';'
    '' '    vector[6] own = [1,1-1.0/P,1-1.0/R,(1-1.0/P)*(1-1.0/O),(1-1.0/R)*(1-1.0/O),(1-1.0/P)*(1-1.0/R)]'';'
    '' '    vector[N] share;'
    '' '    real mean_cv = prior_log_cv;'
    '' '    real precision_cv = 4;'
    '' '    start[1] = 0;'
    '' '    for (f in 2:6) start[f] = start[f-1]+sizes[f-1];'
    '' '    for (n in 1:N) {'
    '' '      person[n] = place[n,2]-start[2];'
    '' '      level_person[place[n,6]-start[6]] = person[n];'
    '' '      level_trial[place[n,6]-start[6]] = place[n,3]-start[3];'
    '' '    }'
    '' '    effect[1:O] = origin'';'
    '' '    for (sweep in 1:10) {'
    '' '      if (sweep > 1) {'
    '' '        // The means of an interaction move to the facets above it. No log mean changes.'
    '' '        matrix[P,O] cell = to_matrix(segment(effect,start[4]+1,P*O),P,O);'
    '' '        matrix[R,O] grid = to_matrix(segment(effect,start[5]+1,R*O),R,O);'
    '' '        vector[L] level = segment(effect,start[6]+1,L);'
    '' '        vector[P] by_person = cell*rep_vector(1.0/O,O);'
    '' '        vector[R] by_trial = grid*rep_vector(1.0/O,O);'
    '' '        vector[R] level_total = rep_vector(0,R);'
    '' '        vector[R] level_count = rep_vector(1e-9,R);'
    '' '        cell -= rep_matrix(by_person,O);'
    '' '        grid -= rep_matrix(by_trial,O);'
    '' '        for (l in 1:L) { level_total[level_trial[l]] += level[l]; level_count[level_trial[l]] += 1; }'
    '' '        level_total ./= level_count;'
    '' '        by_trial += level_total;'
    '' '        effect[(start[6]+1):M] = level-level_total[level_trial];'
    '' '        for (o in 1:O) {'
    '' '          effect[o] += mean(cell[,o])+mean(grid[,o]);'
    '' '          cell[,o] -= mean(cell[,o]);'
    '' '          grid[,o] -= mean(grid[,o]);'
    '' '        }'
    '' '        by_person += segment(effect,start[2]+1,P);'
    '' '        by_trial += segment(effect,start[3]+1,R);'
    '' '        effect[1:O] += mean(by_person)+mean(by_trial);'
    '' '        effect[(start[2]+1):start[4]] = append_row(by_person-mean(by_person),by_trial-mean(by_trial));'
    '' '        effect[(start[4]+1):start[6]] = append_row(to_vector(cell),to_vector(grid));'
    '' '      }'
    '' '      share = rep_vector(1,N);'
    '' '      for (f in 1:6) {'
    '' '        vector[N] u;'
    '' '        vector[N] shape;'
    '' '        vector[N] deviation;'
    '' '        vector[M] score = rep_vector(0,M);'
    '' '        vector[M] info = rep_vector(0,M);'
    '' '        real df = 2;'
    '' '        real ss = df*square(0.35);'
    '' '        for (n in 1:N) u[n] = sum(effect[place[n]]);'
    '' '        shape = score_shape(u,log_cv,person,constant_sd);'
    '' '        deviation = score_deviation(y,u,shape);'
    '' '        for (n in 1:N) {'
    '' '          score[place[n,f]] += shape[n]*deviation[n];'
    '' '          info[place[n,f]] += shape[n];'
    '' '        }'
    '' '        for (m in (start[f]+1):(start[f]+sizes[f])) if (info[m] > 0) {'
    '' '          effect[m] += fmax(-1,fmin(1,(score[m]-precision[f]*effect[m])/(info[m]+precision[f])));'
    '' '          ss += square(effect[m]);'
    '' '          df += info[m]/(info[m]+precision[f]);'
    '' '        }'
    '' '        // Degrees of freedom over sum of squares. Two pseudo levels with an SD of 0.35 keep it finite.'
    '' '        if (f > 1) precision[f] = df/ss;'
    '' '        for (n in 1:N) share[n] -= own[f]*shape[n]/(info[place[n,f]]+precision[f]);'
    '' '      }'
    '' '      share = fmax(share,0.05);'
    '' '      for (step in 1:3) {'
    '' '        vector[N] u;'
    '' '        vector[N] shape;'
    '' '        log_cv_score = rep_vector(0,P);'
    '' '        log_cv_info = rep_vector(0,P);'
    '' '        for (n in 1:N) u[n] = sum(effect[place[n]]);'
    '' '        shape = score_shape(u,log_cv,person,constant_sd);'
    '' '        for (n in 1:N) {'
    '' '          real log_r = log(y[n])-u[n];'
    '' '          log_cv_score[person[n]] += 2*shape[n]*(fmin(50,expm1(log_r)-log_r)-share[n]*(log(shape[n])-digamma(shape[n])));'
    '' '          log_cv_info[person[n]] += 4*share[n]*(square(shape[n])*trigamma(shape[n])-shape[n]);'
    '' '        }'
    '' '        if (step < 3) {'
    '' '          log_cv += fmax(-0.7,fmin(0.7,(log_cv_score-(log_cv-mean_cv)*precision_cv) ./ (log_cv_info+precision_cv)));'
    '' '          log_cv = fmax(prior_log_cv-4,fmin(prior_log_cv+4,log_cv));'
    '' '          // The spread of the participants, with two pseudo participants at an SD of 0.5.'
    '' '          mean_cv = (precision_cv*sum(log_cv)+4*prior_log_cv)/(P*precision_cv+4);'
    '' '          precision_cv = (sum(log_cv_info ./ (log_cv_info+precision_cv))+2)/(dot_self(log_cv-mean_cv)+2*square(0.5));'
    '' '        }'
    '' '      }'
    '' '    }'
    '' '    return append_row(append_row(append_row(effect,precision),log_cv),'
    '' '                      append_row(log_cv+fmax(-2,fmin(2,log_cv_score ./ fmax(log_cv_info,1e-9))),log_cv_info));'
    '' '  }'
    '' '}'
    '' '{data}'
    '' 'transformed data {'
    'unpaired' 'vector[NOBS] ev1 = meas1;  // event indicators of the long format'
    'unpaired' 'vector[NOBS] ev2 = meas2;'
    'unpaired' 'vector[NOBS] y1 = meas .* meas1;'
    'unpaired' 'vector[NOBS] y2 = meas .* meas2;'
    'paired' 'vector[NOBS] ev1 = rep_vector(1, NOBS);  // every row holds a score of both events'
    'paired' 'vector[NOBS] ev2 = rep_vector(1, NOBS);'
    'paired' 'vector[NOBS] y1 = meas1;'
    'paired' 'vector[NOBS] y2 = meas2;'
    '' '// Full-grid cell of every row (occasions are the columns) and counts by event.'
    '' 'array[NOBS] int PO_cell;'
    '' 'array[NOBS] int OT_cell;'
    '' 'matrix[NSUB,NOCC] count_po1 = rep_matrix(0,NSUB,NOCC);'
    '' 'matrix[NSUB,NOCC] count_po2 = rep_matrix(0,NSUB,NOCC);'
    '' 'matrix[NTRL,NOCC] count_ot1 = rep_matrix(0,NTRL,NOCC);'
    '' 'matrix[NTRL,NOCC] count_ot2 = rep_matrix(0,NTRL,NOCC);'
    '' 'for (n in 1:NOBS) {'
    '' '  PO_cell[n] = (OCC[n]-1)*NSUB + ID[n];'
    '' '  OT_cell[n] = (OCC[n]-1)*NTRL + TRL[n];'
    '' '  count_po1[ID[n],OCC[n]] += ev1[n];'
    '' '  count_po2[ID[n],OCC[n]] += ev2[n];'
    '' '  count_ot1[TRL[n],OCC[n]] += ev1[n];'
    '' '  count_ot2[TRL[n],OCC[n]] += ev2[n];'
    '' '}'
    '' 'int N_OT_GRID = (NTRL-1)*(NOCC-1);'
    '' '// The two occasion interactions live on full grids here. That is the same model'
    '' '// only if OID and TO number the observed cells one to one.'
    '' '{'
    '' '  array[NSUB*NOCC] int po_level = rep_array(0, NSUB*NOCC);'
    '' '  array[NTRL*NOCC] int ot_level = rep_array(0, NTRL*NOCC);'
    '' '  array[NOID] int po_home = rep_array(0, NOID);'
    '' '  array[NTO] int ot_home = rep_array(0, NTO);'
    '' '  for (n in 1:NOBS) {'
    '' '    if (po_level[PO_cell[n]] == 0) po_level[PO_cell[n]] = OID[n];'
    '' '    if (po_home[OID[n]] == 0) po_home[OID[n]] = PO_cell[n];'
    '' '    if (ot_level[OT_cell[n]] == 0) ot_level[OT_cell[n]] = TO[n];'
    '' '    if (ot_home[TO[n]] == 0) ot_home[TO[n]] = OT_cell[n];'
    '' '    if (po_level[PO_cell[n]] != OID[n] || po_home[OID[n]] != PO_cell[n]'
    '' '        || ot_level[OT_cell[n]] != TO[n] || ot_home[TO[n]] != OT_cell[n])'
    '' '      reject("OID and TO must number the observed cells one to one");'
    '' '  }'
    '' '}'
    '' '// Person-by-trial levels in order of participant: rows first_level[p] to'
    '' '// first_level[p]+n_level[p]-1 belong to participant p; TID_row is the row of every score.'
    '' 'array[NOBS] int TID_row;'
    '' 'array[NTID] int level_person;'
    '' 'array[NTID] int level_trial;'
    '' 'array[NSUB] int first_level;'
    '' 'array[NSUB] int n_level = rep_array(0, NSUB);'
    '' '{'
    '' '  array[NTID] int person = rep_array(0, NTID);'
    '' '  array[NTID] int trial = rep_array(0, NTID);'
    '' '  array[NTID] int row;'
    '' '  array[NSUB,NTRL] int home = rep_array(0, NSUB, NTRL);'
    '' '  array[NSUB] int next;'
    '' '  for (n in 1:NOBS) {'
    '' '    if (home[ID[n],TRL[n]] == 0) { home[ID[n],TRL[n]] = TID[n]; n_level[ID[n]] += 1; }'
    '' '    if (person[TID[n]] == 0) { person[TID[n]] = ID[n]; trial[TID[n]] = TRL[n]; }'
    '' '    if (home[ID[n],TRL[n]] != TID[n] || person[TID[n]] != ID[n] || trial[TID[n]] != TRL[n])'
    '' '      reject("TID must number the observed person-by-trial pairs one to one");'
    '' '  }'
    '' '  if (min(person) == 0) reject("Every person-by-trial level needs a score");'
    '' '  first_level[1] = 1;'
    '' '  for (p in 2:NSUB) first_level[p] = first_level[p-1]+n_level[p-1];'
    '' '  next = first_level;'
    '' '  for (t in 1:NTID) {'
    '' '    row[t] = next[person[t]];'
    '' '    next[person[t]] += 1;'
    '' '    level_person[row[t]] = person[t];'
    '' '    level_trial[row[t]] = trial[t];'
    '' '  }'
    '' '  for (n in 1:NOBS) TID_row[n] = row[TID[n]];'
    '' '}'
    'static' '// Fixed information constants of the trial contrasts (11 per score, as in the 15/16 program).'
    'dynamic' '// Fixed information constants of the trial contrasts (11 per score).'
    '' 'matrix[NTRL-1,2] cr_trl = facet_information(TRL,ev1,ev2,NTRL);'
    '' 'matrix[N_OT_GRID,2] cr_to = append_col(grid_information(count_ot1),grid_information(count_ot2));'
    '' '// Orthonormal basis of the occasions: the constant first, then the zero-sum contrasts. The'
    '' '// cells of a participant are drawn in this basis, where the person effects touch component 1 only.'
    '' 'matrix[NOCC,NOCC] occasion_basis = append_col(rep_vector(inv_sqrt(NOCC),NOCC),zero_sum(diag_matrix(rep_vector(1,NOCC-1))));'
    '' '// Log mean score of each occasion, by event.'
    '' 'row_vector[NOCC] origin1;'
    '' 'row_vector[NOCC] origin2;'
    '' '// An occasion without a score of an event takes the origin of the whole event.'
    '' 'for (o in 1:NOCC) {'
    '' '  real s1 = 0; real s2 = 0;'
    '' '  for (n in 1:NOBS) if (OCC[n] == o) { s1 += y1[n]; s2 += y2[n]; }'
    '' '  origin1[o] = sum(count_po1[,o]) > 0 ? log(s1 / sum(count_po1[,o])) : log(sum(y1) / sum(ev1));'
    '' '  origin2[o] = sum(count_po2[,o]) > 0 ? log(s2 / sum(count_po2[,o])) : log(sum(y2) / sum(ev2));'
    '' '}'
    'dynamic' '// Moderators, one row per participant. Xdim holds two columns per moderator, one for each event.'
    'dynamic' 'int N_MOD = KDIM/2;'
    'dynamic' 'matrix[NSUB,N_MOD] x_person;'
    'dynamic' '{'
    'dynamic' '  matrix[NOBS,KDIM] Xdim = to_matrix(Xdim_vec, NOBS, KDIM);'
    'dynamic' '  array[NSUB,2] int first_row = rep_array(0, NSUB, 2);'
    'dynamic' '  if (KDIM != 2 && KDIM != 6) reject("The person design needs one moderator, or two with their product");'
    'dynamic' '  for (n in 1:NOBS) {'
    'dynamic' '    int e = ev1[n] == 1 ? 1 : 2;'
    'dynamic' '    if (X[n,1] != ev1[n] || X[n,2] != ev2[n] || ev1[n]+ev2[n] != 1) reject("The intercept design must be one-hot by event");'
    'dynamic' '    if (first_row[ID[n],e] == 0) first_row[ID[n],e] = n;'
    'dynamic' '    if (max(abs(Xdim[n]-Xdim[first_row[ID[n],e]])) != 0) reject("The moderators must be constant within a participant");'
    'dynamic' '  }'
    'dynamic' '  for (p in 1:NSUB) {'
    'dynamic' '    if (min(first_row[p]) == 0) reject("Every participant needs scores of both events");'
    'dynamic' '    for (j in 1:N_MOD) {'
    'dynamic' '      if (Xdim[first_row[p,1],2*j] != 0 || Xdim[first_row[p,2],2*j-1] != 0'
    'dynamic' '          || Xdim[first_row[p,1],2*j-1] != Xdim[first_row[p,2],2*j])'
    'dynamic' '        reject("The moderators must be common to both events and stored event by event");'
    'dynamic' '      x_person[p,j] = Xdim[first_row[p,1],2*j-1];'
    'dynamic' '    }'
    'dynamic' '  }'
    'dynamic' '}'
    'dynamic' '// Effect of the slopes of the log mean, in units of their prior SD, on the cells of a participant.'
    'dynamic' 'array[NSUB] matrix[2*NOCC,2*N_MOD] slope_design = rep_array(rep_matrix(0,2*NOCC,2*N_MOD),NSUB);'
    'dynamic' 'for (p in 1:NSUB) {'
    'dynamic' '  slope_design[p][1,1:N_MOD] = {slope_sd}*sqrt(NOCC)*x_person[p];'
    'dynamic' '  slope_design[p][NOCC+1,(N_MOD+1):(2*N_MOD)] = {slope_sd}*sqrt(NOCC)*x_person[p];'
    'dynamic' '}'
    'dynamic' '// Design of the log residual SDs, and the prior SDs of its coefficients.'
    'dynamic' 'matrix[NSUB,N_MOD+1] disp_design = append_col(rep_vector(1,NSUB),x_person);'
    'dynamic' 'vector[N_MOD+1] disp_prior_sd = append_row({disp_sd},rep_vector({disp_slope_sd},N_MOD));'
    '' '// Constants of the coordinates, from the scores alone. effect_mode() finds approximate modes of all'
    '' '// effects and of the participants'' dispersions. Around them the log likelihood is treated as quadratic:'
    '' '// a score y with fitted mean m acts like an observation log(m)+y/m-1 of its log mean, with its gamma shape'
    '' '// as precision. The precision is averaged over the scores of a participant and event. The two scores of'
    '' '// a pair keep their residual correlation. A poor constant slows the sampler and changes no density.'
    '' 'matrix[NSUB,2] info_score;                    // precision per score, by participant and event'
    'sigma' '// Person log dispersions: estimates from the scores (log SDs, relative to the participant''s mean log score mean)'
    'nu' '// Person log dispersions: estimates from the scores (log shape parameters nu = 2/CV^2)'
    'participant' '// and their information, by participant (events 1,1; 1,2; 2,2).'
    'participant' 'matrix[NSUB,2] disp_center;'
    'participant' 'matrix[NSUB,3] disp_info = rep_matrix(0,NSUB,3);'
    '' 'array[2] matrix[NSUB,NOCC] cell_center;       // log mean score of a cell'
    '' 'array[2] matrix[NTRL,NOCC] trial_center;      // effect of trial and trial by occasion, from the scores alone'
    '' 'array[2] matrix[NTRL,NOCC] grid_info = rep_array(rep_matrix(0,NTRL,NOCC),2);     // its precision'
    '' 'matrix[NTRL,2] trial_info = rep_matrix(0,NTRL,2);  // precision of a trial, beyond its person-by-trial effects'
    '' 'array[2] vector[NTID] level_root;             // sqrt(info_score) of the participant of a level'
    'dynamic' 'matrix[5,2] facet_sd;                         // size (SD) of the effects: participant, trial, cell, trial by occasion, person by trial'
    '' 'array[2] matrix[NTID,NOCC] level_weight = rep_array(rep_matrix(0,NTID,NOCC),2);  // root * count'
    '' 'array[2] matrix[NTID,NOCC] level_score = rep_array(rep_matrix(0,NTID,NOCC),2);   // root * sum of deviations'
    '' '{'
    '' '  array[2] vector[NOBS] y = {y1, y2};'
    '' '  array[2] vector[NOBS] seen = {ev1, ev2};'
    '' '  array[2] row_vector[NOCC] origin = {origin1, origin2};'
    '' '  array[6] int sizes = {NOCC, NSUB, NTRL, NSUB*NOCC, NTRL*NOCC, NTID};'
    '' '  array[6] int start;'
    '' '  array[NOBS,6] int place;'
    '' '  int M = sum(sizes);'
    '' '  start[1] = 0;'
    '' '  for (f in 2:6) start[f] = start[f-1]+sizes[f-1];'
    '' '  for (n in 1:NOBS)'
    '' '    place[n] = {OCC[n], start[2]+ID[n], start[3]+TRL[n], start[4]+PO_cell[n], start[5]+OT_cell[n], start[6]+TID_row[n]};'
    '' '  for (e in 1:2) {'
    '' '    int N = num_elements(rows_with(seen[e]));'
    '' '    array[N] int at = rows_with(seen[e]);'
    'sigma' '    vector[M+6+3*NSUB] found = effect_mode(y[e][at],place[at],sizes,origin[e],1,{disp_mean_e} - {b_mean_e});'
    'shape' '    vector[M+6+3*NSUB] found = effect_mode(y[e][at],place[at],sizes,origin[e],0,0.5*(log(2) - {disp_mean_e}));'
    '' '    vector[M] effect = head(found,M);'
    '' '    vector[NSUB] log_cv = segment(found,M+7,NSUB);'
    '' '    real level_precision = found[M+6];'
    '' '    vector[N] u;'
    '' '    vector[N] shape;'
    '' '    vector[N] deviation;'
    '' '    vector[NSUB] count = rep_vector(0,NSUB);'
    '' '    vector[NTID] level_shape = rep_vector(0,NTID);'
    '' '    matrix[NTRL,NOCC] score = rep_matrix(0,NTRL,NOCC);'
    'sigma' '    vector[NSUB] level_part = rep_vector(0,NSUB);'
    'dynamic' '    for (f in 1:5) facet_sd[f,e] = inv_sqrt(found[M+f+1]);'
    '' '    for (k in 1:N) u[k] = sum(effect[place[at[k]]]);'
    'sigma' '    shape = score_shape(u,log_cv,ID[at],1);'
    'shape' '    shape = score_shape(u,log_cv,ID[at],0);'
    '' '    deviation = u+score_deviation(y[e][at],u,shape);'
    '' '    info_score[,e] = rep_vector(0,NSUB);'
    '' '    cell_center[e] = rep_matrix(effect[1:NOCC]'',NSUB)+rep_matrix(segment(effect,start[2]+1,NSUB),NOCC)'
    '' '      +to_matrix(segment(effect,start[4]+1,NSUB*NOCC),NSUB,NOCC);'
    '' '    trial_center[e] = rep_matrix(segment(effect,start[3]+1,NTRL),NOCC)+to_matrix(segment(effect,start[5]+1,NTRL*NOCC),NTRL,NOCC);'
    '' '    for (k in 1:N) {'
    '' '      int n = at[k];'
    '' '      deviation[k] -= cell_center[e][ID[n],OCC[n]];'
    '' '      info_score[ID[n],e] += shape[k];'
    '' '      count[ID[n]] += 1;'
    '' '      level_shape[TID_row[n]] += shape[k];'
    '' '      score[TRL[n],OCC[n]] += shape[k]*deviation[k];'
    '' '      grid_info[e][TRL[n],OCC[n]] += shape[k];'
    '' '    }'
    '' '    for (p in 1:NSUB) info_score[p,e] = count[p] > 0 ? info_score[p,e]/count[p] : exp(-2*log_cv[p]);'
    '' '    for (i in 1:NTRL) for (o in 1:NOCC) if (grid_info[e][i,o] > 0) trial_center[e][i,o] = score[i,o]/grid_info[e][i,o];'
    '' '    for (t in 1:NTID) trial_info[level_trial[t],e] += level_shape[t]/(1+level_shape[t]/level_precision);'
    '' '    level_root[e] = sqrt(info_score[level_person,e]);'
    '' '    for (k in 1:N) {'
    '' '      int n = at[k];'
    '' '      level_weight[e][TID_row[n],OCC[n]] += level_root[e][TID_row[n]];'
    '' '      level_score[e][TID_row[n],OCC[n]] += level_root[e][TID_row[n]]*(deviation[k]-trial_center[e][TRL[n],OCC[n]]);'
    '' '    }'
    'sigma' '    for (n in at) level_part[ID[n]] += effect[start[6]+TID_row[n]];'
    'sigma' '    for (p in 1:NSUB) if (count[p] > 0) level_part[p] /= count[p];'
    'sigma' '    disp_center[,e] = segment(found,M+7+NSUB,NSUB)+level_part;'
    'sigma' '    disp_info[,2*e-1] = segment(found,M+7+2*NSUB,NSUB);'
    'nu' '    disp_center[,e] = log(2)-2*segment(found,M+7+NSUB,NSUB);'
    'nu' '    disp_info[,2*e-1] = segment(found,M+7+2*NSUB,NSUB)/4;'
    '' '  }'
    '' '}'
    'dynamic' '// Linear terms of the trial contrasts and of the trial-by-occasion contrasts: information times estimate.'
    'dynamic' 'matrix[NTRL-1,2] pull_trl;'
    'dynamic' 'matrix[N_OT_GRID,2] pull_to;'
    'dynamic' '{'
    'dynamic' '  matrix[NTRL,NTRL-1] by_trial = zero_sum(diag_matrix(rep_vector(1,NTRL-1)));'
    'dynamic' '  matrix[NOCC,NOCC-1] by_occasion = zero_sum(diag_matrix(rep_vector(1,NOCC-1)));'
    'dynamic' '  for (e in 1:2) {'
    'dynamic' '    pull_trl[,e] = cr_trl[,e] .* (by_trial''*(trial_center[e]*rep_vector(1.0/NOCC,NOCC)));'
    'dynamic' '    pull_to[,e] = cr_to[,e] .* to_vector(by_trial''*trial_center[e]*by_occasion);'
    'dynamic' '  }'
    'dynamic' '}'
    '' '// Information of a level (events 1,1; 1,2 for the pairs; 2,2) and, in the occasion basis, the'
    '' '// information of the cells of a participant and the products of level_weight that make up what'
    '' '// they lose to the person-by-trial effects (column-major NOCC x NOCC matrices).'
    '' 'matrix[NTID,3] level_info;'
    '' 'array[3] matrix[NTID,NOCC*NOCC] level_pair;'
    '' 'array[3] matrix[NSUB,NOCC*NOCC] cell_info;'
    '' 'level_info[,1] = level_root[1] .* (level_weight[1]*rep_vector(1,NOCC));'
    'unpaired' 'level_info[,2] = rep_vector(0,NTID);'
    'paired' 'level_info[,2] = level_root[1] .* (level_weight[2]*rep_vector(1,NOCC));'
    '' 'level_info[,3] = level_root[2] .* (level_weight[2]*rep_vector(1,NOCC));'
    '' '{'
    '' '  array[2] matrix[NTID,NOCC] turned = {level_weight[1]*occasion_basis, level_weight[2]*occasion_basis};'
    '' '  matrix[NSUB,NOCC] info_po1 = diag_pre_multiply(info_score[,1],count_po1);'
    '' '  matrix[NSUB,NOCC] info_po2 = diag_pre_multiply(info_score[,2],count_po2);'
    'unpaired' '  matrix[NSUB,NOCC] info_po12 = rep_matrix(0,NSUB,NOCC);'
    'paired' '  matrix[NSUB,NOCC] info_po12 = diag_pre_multiply(sqrt(info_score[,1] .* info_score[,2]),count_po1);'
    '' '  for (r in 1:NOCC) for (o in 1:NOCC) {'
    '' '    int entry = (r-1)*NOCC+o;'
    '' '    vector[NOCC] both = occasion_basis[,o] .* occasion_basis[,r];'
    '' '    level_pair[1][,entry] = turned[1][,o] .* turned[1][,r];'
    '' '    level_pair[2][,entry] = turned[1][,o] .* turned[2][,r];'
    '' '    level_pair[3][,entry] = turned[2][,o] .* turned[2][,r];'
    '' '    cell_info[1][,entry] = info_po1*both;'
    '' '    cell_info[2][,entry] = info_po12*both;'
    '' '    cell_info[3][,entry] = info_po2*both;'
    '' '  }'
    '' '}'
    '' '// Cell centers minus the prior mean of the intercepts, in the occasion basis.'
    '' 'matrix[NSUB,2*NOCC] center = append_col((cell_center[1]-{b_mean_1})*occasion_basis,(cell_center[2]-{b_mean_2})*occasion_basis);'
    'slopes' '// Effect of the slopes, in units of their prior SD, on the cells of a participant.'
    'slopes' 'array[NSUB] matrix[2*NOCC,2*KDIM] slope_design = rep_array(rep_matrix(0,2*NOCC,2*KDIM),NSUB);'
    'slopes' '{'
    'slopes' '  matrix[NOBS,KDIM] Xdim = to_matrix(Xdim_vec, NOBS, KDIM);'
    'slopes' '  array[NSUB] int first_row = rep_array(0, NSUB);'
    'slopes' '  for (n in 1:NOBS) {'
    'slopes' '    if (first_row[ID[n]] == 0) {'
    'slopes' '      first_row[ID[n]] = n;'
    'slopes' '      slope_design[ID[n]][1,1:KDIM] = {slope_sd}*sqrt(NOCC)*Xdim[n];'
    'slopes' '      slope_design[ID[n]][NOCC+1,(KDIM+1):(2*KDIM)] = {slope_sd}*sqrt(NOCC)*Xdim[n];'
    'slopes' '    }'
    'slopes' '    if (max(abs(Xdim[n] - Xdim[first_row[ID[n]]])) != 0)'
    'slopes' '      reject("The moderators must be constant within a participant");'
    'slopes' '  }'
    'slopes' '}'
    'static' '// Start scales of the SDs: constants on the log scale that enter no prior.'
    'dynamic' '// Start scales of the SDs: constants on the log scale that enter no prior. Those of the participants, trials,'
    'dynamic' '// cells, trials by occasion and persons by trial are the sizes of these effects in the scores (effect_mode).'
    'dynamic' '// From SDs far below them, chains could count the person-by-trial differences of scores with little noise as'
    'dynamic' '// noise for hundreds of iterations or more.'
    '' 'vector[{person}] sd_id_scale;'
    '' 'vector[2] sd_trl_scale;'
    '' 'vector[2] sd_occ_scale = rep_vector({occ}, 2);'
    '' 'vector[2] sd_tid_scale;'
    '' 'vector[2] sd_oid_scale;'
    '' 'vector[2] sd_to_scale;'
    '' '{'
    'static' '  real cells1 = 0;'
    'static' '  real cells2 = 0;'
    'static' '  for (p in 1:NSUB) for (o in 1:NOCC) {'
    'static' '    if (count_po1[p,o] > 0) cells1 += 1;'
    'static' '    if (count_po2[p,o] > 0) cells2 += 1;'
    'static' '  }'
    'static' '  sd_id_scale[1] = fmin({id1}, 0.1*inv_sqrt(11*sum(count_po1)/NSUB));'
    'static' '  sd_id_scale[2] = fmin({id2}, 0.1*inv_sqrt(11*sum(count_po2)/NSUB));'
    'dynamic' '  sd_id_scale[1:2] = facet_sd[1]'';'
    'participant' '  sd_id_scale[3] = fmin({id3}, 0.1); sd_id_scale[4] = fmin({id4}, 0.1);'
    'static' '  sd_oid_scale = [fmin({oid}, 0.1*inv_sqrt(11*sum(count_po1)/cells1)), fmin({oid}, 0.1*inv_sqrt(11*sum(count_po2)/cells2))]'';'
    'dynamic' '  sd_oid_scale = facet_sd[3]'';'
    '' '  for (e in 1:2) {'
    '' '    // A facet with one level has no contrast coordinates; its SD starts at the prior scale.'
    'static' '    sd_trl_scale[e] = NTRL > 1 ? fmin({trl}, 0.1*inv_sqrt(mean(cr_trl[,e]))) : {trl};'
    'static' '    sd_tid_scale[e] = fmin({tid}, 0.1*inv_sqrt(mean(level_info[,2*e-1])));'
    'static' '    sd_to_scale[e] = N_OT_GRID > 0 ? fmin({to}, 0.1*inv_sqrt(mean(cr_to[,e]))) : {to};'
    'dynamic' '    sd_trl_scale[e] = NTRL > 1 ? facet_sd[2,e] : {trl};'
    'dynamic' '    sd_tid_scale[e] = facet_sd[5,e];'
    'dynamic' '    sd_to_scale[e] = N_OT_GRID > 0 ? facet_sd[4,e] : {to};'
    '' '  }'
    'paired' '}'
    'sigma' '}'
    'sigma' '// Share of every cell, and of every level and occasion, in the scores of a participant and event.'
    'sigma' 'matrix[NSUB,NOCC] share_po1 = rep_matrix(1.0/NOCC,NSUB,NOCC);'
    'sigma' 'matrix[NSUB,NOCC] share_po2 = rep_matrix(1.0/NOCC,NSUB,NOCC);'
    'sigma' 'matrix[NTID,NOCC] level_share1 = rep_matrix(0,NTID,NOCC);'
    'sigma' 'matrix[NTID,NOCC] level_share2 = rep_matrix(0,NTID,NOCC);'
    'sigma' 'for (p in 1:NSUB) {'
    'sigma' '  if (sum(count_po1[p]) > 0) share_po1[p] = count_po1[p]/sum(count_po1[p]);'
    'sigma' '  if (sum(count_po2[p]) > 0) share_po2[p] = count_po2[p]/sum(count_po2[p]);'
    'sigma' '}'
    'sigma' 'for (n in 1:NOBS) {'
    'sigma' '  if (ev1[n] == 1) level_share1[TID_row[n],OCC[n]] += 1.0/sum(count_po1[ID[n]]);'
    'sigma' '  if (ev2[n] == 1) level_share2[TID_row[n],OCC[n]] += 1.0/sum(count_po2[ID[n]]);'
    '' '}'
    'unpaired' '}'
    '' 'parameters {'
    '' '// Initial values lie within 0.1 of zero on the unconstrained scale; with the'
    '' '// multiplier 17.3 the whitened coordinates start with unit variance.'
    'noslopes' 'vector<multiplier=17.3>[2*NOCC] w_pop;  // population coordinates: cells of both events'
    'moderated' 'vector<multiplier=17.3>[2*(NOCC+{nmod})] w_pop;  // population coordinates: cells of both events, then slopes'
    '' 'matrix<multiplier=17.3>[NSUB,NOCC] u_po1;  // person-by-occasion cell coordinates, event 1'
    '' 'matrix<multiplier=17.3>[NSUB,NOCC] u_po2;  // event 2'
    'participant static' 'vector<multiplier=17.3>[2] w_disp_mean;  // coordinates of the mean log dispersions'
    'dynamic' 'matrix<multiplier=17.3>[N_MOD+1,2] w_disp_mean;  // coordinates of the intercepts and slopes of the log dispersions'
    'participant' 'matrix<multiplier=17.3>[NSUB,2] w_disp;  // person log-dispersion coordinates'
    'event' 'vector[2] b_nu;  // per-event GLOBAL log-nu intercepts'
    'slopes' 'matrix[KDIM,2] b_nu_dim;'
    '' 'vector<lower=0>[{person}] sd_id_unit;'
    '' 'cholesky_factor_corr[{person}] L_id;'
    '' 'vector<lower=0>[2] sd_trl_unit;'
    '' 'matrix<multiplier=17.3>[NTRL-1,2] w_trl;'
    '' 'cholesky_factor_corr[2] L_trl;'
    '' 'vector<lower=0>[2] sd_occ_unit;'
    '' 'cholesky_factor_corr[2] L_occ;'
    '' 'vector<lower=0>[2] sd_tid_unit;'
    '' 'matrix<multiplier=17.3>[NTID,2] w_tid;'
    '' 'cholesky_factor_corr[2] L_tid;'
    '' 'vector<lower=0>[2] sd_oid_unit;'
    '' 'cholesky_factor_corr[2] L_oid;'
    '' 'vector<lower=0>[2] sd_to_unit;'
    '' 'matrix<multiplier=17.3>[N_OT_GRID,2] w_to;'
    '' 'cholesky_factor_corr[2] L_to;'
    'paired' 'real<lower=-0.95, upper=0.95> rho_e;  // Gaussian-copula residual correlation'
    '' '}'
    '' 'transformed parameters {'
    '' 'vector<lower=0>[{person}] sd_id = sd_id_scale .* sd_id_unit;'
    '' 'vector<lower=0>[2] sd_trl = sd_trl_scale .* sd_trl_unit;'
    '' 'vector<lower=0>[2] sd_occ = sd_occ_scale .* sd_occ_unit;'
    '' 'vector<lower=0>[2] sd_tid = sd_tid_scale .* sd_tid_unit;'
    '' 'vector<lower=0>[2] sd_oid = sd_oid_scale .* sd_oid_unit;'
    '' 'vector<lower=0>[2] sd_to = sd_to_scale .* sd_to_unit;'
    '' 'matrix[NTRL,NOCC] trial_cell1;  // trial contrasts plus trial-by-occasion contrasts, event 1'
    '' 'matrix[NTRL,NOCC] trial_cell2;  // event 2'
    'noslopes' 'vector[2] level_total;          // population mean of the cells: intercept plus level means'
    'dynamic' 'vector[2] level_total;          // population mean of the cells at moderators of zero: intercept plus level means'
    'dynamic' 'matrix[NOCC-1,2] occasion_contrast;  // contrasts between the occasions of the population mean'
    'participant' 'vector[2] b_{scale};'
    'dynamic' 'matrix[N_MOD,2] mean_slope;     // slopes of the log means'
    'dynamic' 'matrix[N_MOD,2] sd_slope;       // slopes of the log residual SDs'
    'slopes' 'vector[2] level_total;          // population mean of the cells at moderators of zero: intercept plus level means'
    'slopes' 'matrix[KDIM,2] b_dim;'
    '' 'matrix[NSUB,NOCC] cell_total1;  // person-by-occasion cell totals, event 1'
    '' 'matrix[NSUB,NOCC] cell_total2;  // event 2'
    'participant' 'matrix[NSUB,{person}] total_person;  // row means of the cell totals; person log-dispersion totals'
    'event' 'matrix[NSUB,{person}] total_person;  // row means of the cell totals'
    '' 'real coordinate_log_density = 0;  // log prior of all these effects plus log |d(effects)/d(coordinates)|'
    '' '{'
    '' '  matrix[2,2] S_trl = multiply_lower_tri_self_transpose(diag_pre_multiply(sd_trl,L_trl));'
    '' '  matrix[2,2] S_occ = multiply_lower_tri_self_transpose(diag_pre_multiply(sd_occ,L_occ));'
    '' '  matrix[2,2] S_oid = multiply_lower_tri_self_transpose(diag_pre_multiply(sd_oid,L_oid));'
    '' '  matrix[2,2] S_to = multiply_lower_tri_self_transpose(diag_pre_multiply(sd_to,L_to));'
    '' '  // Trial contrasts: totals of a trial hold the row means of the trial-by-occasion grid.'
    '' '  matrix[2,2] S_T = S_trl+S_to/NOCC;'
    'static' '  matrix[NTRL-1,3] mapped_trl = facet_partial(w_trl,sqrt(diagonal(S_T)),corr_factor(S_T),cr_trl);'
    'static' '  matrix[N_OT_GRID,3] mapped_to = facet_partial(w_to,sd_to,L_to,cr_to);'
    'dynamic' '  matrix[NTRL-1,3] mapped_trl = facet_partial(w_trl,sqrt(diagonal(S_T)),corr_factor(S_T),cr_trl,pull_trl);'
    'dynamic' '  matrix[N_OT_GRID,3] mapped_to = facet_partial(w_to,sd_to,L_to,cr_to,pull_to);'
    '' '  matrix[NTRL,2] d_trl = zero_sum(mapped_trl[,1:2]);'
    '' '  // Prior of the population cells in the occasion basis: component 1 is sqrt(NOCC) times'
    '' '  // the intercept plus the level means; the contrasts hold occasion effects and the column means'
    '' '  // of the trial-by-occasion grid.'
    '' '  matrix[2,2] S_mean = add_diag(S_T/NTRL+S_occ/NOCC,square({b_sd}));'
    '' '  matrix[2,2] S_contrast = S_occ+S_to/NTRL;'
    '' '  matrix[NOCC,3] pop_factor = pair_factor(sqrt(NOCC)*event_factor(sqrt(diagonal(S_mean)),corr_factor(S_mean)),event_factor(sqrt(diagonal(S_contrast)),corr_factor(S_contrast)),NOCC);'
    '' '  // Prior of a participant around them: person effects and the row means of the'
    '' '  // person-by-occasion grid in component 1, person-by-occasion effects in all contrasts.'
    '' '  matrix[{person},{person}] S_person = multiply_lower_tri_self_transpose(diag_pre_multiply(sd_id,L_id));'
    '' '  matrix[{person},{person}] person_L;  // factor of S_person with the events in reverse order: upper within a pair'
    'participant' '  array[4] int swap = {2,1,4,3};'
    'event' '  array[2] int swap = {2,1};'
    '' '  matrix[NOCC,3] cell_factor;'
    '' '  // Person-by-trial effects, given trial contrasts and cells: their covariance (gain), the linear'
    '' '  // terms of the log likelihood by occasion (z, with the pair correlation m), and what'
    '' '  // remains of both for the cells.'
    'unpaired' '  real rho = 0;  // residual correlation of a pair (unpaired scores)'
    'paired' '  real rho = rho_e;  // residual correlation of a pair'
    '' '  real k = 1/(1-square(rho));'
    '' '  matrix[NTID,3] gain = level_gain(level_information(level_info,rho),sd_tid,L_tid);'
    '' '  vector[NTID] e11 = square(level_root[1]) .* gain[,1];'
    '' '  vector[NTID] e12 = level_root[1] .* level_root[2] .* gain[,2];'
    '' '  vector[NTID] e22 = square(level_root[2]) .* gain[,3];'
    '' '  vector[NTID] q11 = square(k)*(e11-2*rho*e12+square(rho)*e22);'
    '' '  vector[NTID] q12 = square(k)*((1+square(rho))*e12-rho*(e11+e22));'
    '' '  vector[NTID] q22 = square(k)*(e22-2*rho*e12+square(rho)*e11);'
    '' '  matrix[NTID,2*NOCC] linear;'
    '' '  int N_POP = rows(w_pop);'
    '' '  matrix[N_POP,N_POP+1] info_pop = rep_matrix(0,N_POP,N_POP+1);'
    '' '  vector[N_POP] population;'
    '' '  array[NSUB] matrix[2*NOCC,2*NOCC] T;'
    '' '  array[NSUB] matrix[2*NOCC,2*NOCC+1] G;'
    '' '  matrix[NSUB,2*NOCC] cell;'
    '' '  matrix[NSUB,2] z_mean;'
    '' '  trial_cell1 = rep_matrix(d_trl[,1],NOCC)+centered_grid(mapped_to[,1],NTRL,NOCC);'
    '' '  trial_cell2 = rep_matrix(d_trl[,2],NOCC)+centered_grid(mapped_to[,2],NTRL,NOCC);'
    '' '  coordinate_log_density += sum(mapped_trl[,3])+sum(mapped_to[,3]);'
    '' '  S_person[1:2,1:2] += S_oid/NOCC;'
    '' '  person_L = cholesky_decompose(S_person[swap,swap])[swap,swap];'
    '' '  cell_factor = pair_factor(sqrt(NOCC)*[person_L[1,1],person_L[1,2],person_L[2,2]],event_factor(sd_oid,L_oid),NOCC);'
    '' '  {'
    '' '    matrix[NTRL,NOCC] trial_dev1 = trial_cell1-trial_center[1];'
    '' '    matrix[NTRL,NOCC] trial_dev2 = trial_cell2-trial_center[2];'
    '' '    matrix[NTID,NOCC] z1 = level_weight[1] .* trial_dev1[level_trial]-level_score[1];'
    '' '    matrix[NTID,NOCC] z2 = level_weight[2] .* trial_dev2[level_trial]-level_score[2];'
    '' '    matrix[NTID,NOCC] m1 = k*(z1-rho*z2);'
    '' '    matrix[NTID,NOCC] m2 = k*(z2-rho*z1);'
    '' '    vector[NTID] v1 = level_root[1] .* (m1*rep_vector(1,NOCC));'
    '' '    vector[NTID] v2 = level_root[2] .* (m2*rep_vector(1,NOCC));'
    '' '    vector[NTID] x1 = level_root[1] .* (gain[,1] .* v1+gain[,2] .* v2);'
    '' '    vector[NTID] x2 = level_root[2] .* (gain[,2] .* v1+gain[,3] .* v2);'
    '' '    linear = append_col((level_weight[1] .* rep_matrix(k*(x1-rho*x2),NOCC)-diag_pre_multiply(level_root[1],m1))*occasion_basis,'
    '' '                        (level_weight[2] .* rep_matrix(k*(x2-rho*x1),NOCC)-diag_pre_multiply(level_root[2],m2))*occasion_basis);'
    '' '  }'
    '' '  // First pass over the participants: with C the information of the scores about the cells and F'
    '' '  // the prior factor of the cells, C-C*F*(I+F''*C*F)^-1*F''*C is what they tell about the population.'
    '' '  // The last column carries the linear terms, for deviations from the prior mean.'
    '' '  for (p in 1:NSUB) {'
    '' '    int a = first_level[p];'
    '' '    int b = a+n_level[p]-1;'
    '' '    matrix[2*NOCC,2*NOCC] C;'
    '' '    matrix[2*NOCC,2*NOCC+1] FC;'
    '' '    matrix[2*NOCC,2*NOCC+1] left;'
    '' '    matrix[NOCC,NOCC] cross = to_matrix(-rho*k*cell_info[2][p]''-level_pair[2][a:b]''*q12[a:b],NOCC,NOCC);'
    '' '    C[1:NOCC,1:NOCC] = to_matrix(k*cell_info[1][p]''-level_pair[1][a:b]''*q11[a:b],NOCC,NOCC);'
    '' '    C[1:NOCC,(NOCC+1):(2*NOCC)] = cross;'
    '' '    C[(NOCC+1):(2*NOCC),1:NOCC] = cross'';'
    '' '    C[(NOCC+1):(2*NOCC),(NOCC+1):(2*NOCC)] = to_matrix(k*cell_info[3][p]''-level_pair[3][a:b]''*q22[a:b],NOCC,NOCC);'
    '' '    left = append_col(C,linear[a:b]''*rep_vector(1,n_level[p])+C*center[p]'');'
    '' '    FC = factor_transpose_times(cell_factor,left);'
    '' '    T[p] = whitening(cell_factor,FC[,1:(2*NOCC)]);'
    '' '    G[p] = mdivide_left_tri_low(T[p],FC);'
    '' '    left -= G[p][,1:(2*NOCC)]''*G[p];'
    'noslopes' '    info_pop += left;'
    'moderated' '    {'
    'moderated' '      // The slopes act on component 1 of the cells.'
    'moderated' '      matrix[2*NOCC,2*{nmod}] by_slope = left[,1:(2*NOCC)]*slope_design[p];'
    'moderated' '      info_pop[1:(2*NOCC),1:(2*NOCC)] += left[,1:(2*NOCC)];'
    'moderated' '      info_pop[1:(2*NOCC),(2*NOCC+1):N_POP] += by_slope;'
    'moderated' '      info_pop[(2*NOCC+1):N_POP,1:(2*NOCC)] += by_slope'';'
    'moderated' '      info_pop[(2*NOCC+1):N_POP,(2*NOCC+1):N_POP] += slope_design[p]''*by_slope;'
    'moderated' '      info_pop[1:(2*NOCC),N_POP+1] += left[,2*NOCC+1];'
    'moderated' '      info_pop[(2*NOCC+1):N_POP,N_POP+1] += slope_design[p]''*left[,2*NOCC+1];'
    'moderated' '    }'
    '' '  }'
    '' '  {'
    '' '    matrix[N_POP,N_POP+1] FC = factor_transpose_times(pop_factor,info_pop);'
    '' '    matrix[N_POP,N_POP] T_pop = whitening(pop_factor,FC[,1:N_POP]);'
    '' '    vector[N_POP] z = mdivide_right_tri_low((w_pop+mdivide_left_tri_low(T_pop,FC[,N_POP+1]))'',T_pop)'';'
    '' '    population = factor_times(pop_factor,z);'
    '' '    coordinate_log_density += -0.5*dot_self(z)-sum(log(diagonal(T_pop)));'
    '' '  }'
    '' '  for (e in 1:2) level_total[e] = {b_mean_e}+population[(e-1)*NOCC+1]/sqrt(NOCC);'
    'dynamic' '  for (e in 1:2) occasion_contrast[,e] = segment(population,(e-1)*NOCC+2,NOCC-1);'
    'slopes' '  b_dim = {slope_sd}*to_matrix(population[(2*NOCC+1):N_POP],KDIM,2);'
    'dynamic' '  mean_slope = {slope_sd}*to_matrix(population[(2*NOCC+1):N_POP],N_MOD,2);'
    '' '  // Second pass: the cells of every participant around the current population values.'
    '' '  for (p in 1:NSUB) {'
    'noslopes' '    vector[2*NOCC] around = population[1:(2*NOCC)];'
    'slopes' '    vector[2*NOCC] around = population[1:(2*NOCC)]+slope_design[p]*population[(2*NOCC+1):(2*(NOCC+KDIM))];'
    'dynamic' '    vector[2*NOCC] around = population[1:(2*NOCC)]+slope_design[p]*population[(2*NOCC+1):N_POP];'
    '' '    vector[2*NOCC] z = mdivide_right_tri_low((append_col(u_po1[p],u_po2[p])''+G[p][,2*NOCC+1]-G[p][,1:(2*NOCC)]*around)'',T[p])'';'
    '' '    cell[p] = (around+factor_times(cell_factor,z))'';'
    '' '    z_mean[p] = [z[1],z[NOCC+1]];'
    '' '    coordinate_log_density += -0.5*dot_self(z)-sum(log(diagonal(T[p])));'
    '' '  }'
    '' '  cell_total1 = {b_mean_1}+cell[,1:NOCC]*occasion_basis'';'
    '' '  cell_total2 = {b_mean_2}+cell[,(NOCC+1):(2*NOCC)]*occasion_basis'';'
    '' '  total_person[,1] = cell_total1*rep_vector(1.0/NOCC,NOCC);'
    '' '  total_person[,2] = cell_total2*rep_vector(1.0/NOCC,NOCC);'
    'participant' '  {'
    'participant' '    // Person log dispersions given the cells. expected holds what the prior correlation with the'
    'participant' '    // person means predicts, estimate what the scores say beyond it.'
    'participant' '    matrix[2,2] L_rest = person_L[3:4,3:4];'
    'participant' '    vector[2] sd_rest = [sqrt(dot_self(L_rest[1])),L_rest[2,2]]'';'
    'participant' '    matrix[2,2] cor_rest = [[1,0],[L_rest[1,2]/sd_rest[1],L_rest[1,1]/sd_rest[1]]];  // lower correlation factor'
    'participant' '    matrix[NSUB,2] expected = z_mean*person_L[3:4,1:2]'';'
    'participant' '    matrix[NSUB,2] estimate = disp_center-expected;'
    'participant' '    matrix[NSUB,3] effects;'
    'sigma' '    // Mean log score mean of every participant over the scores of an event.'
    'sigma' '    vector[NTID] part1 = rows_dot_product(level_share1,trial_cell1[level_trial]);'
    'sigma' '    vector[NTID] part2 = rows_dot_product(level_share2,trial_cell2[level_trial]);'
    'sigma' '    estimate[,1] += rows_dot_product(share_po1,cell_total1);'
    'sigma' '    estimate[,2] += rows_dot_product(share_po2,cell_total2);'
    'sigma' '    for (p in 1:NSUB) {'
    'sigma' '      estimate[p,1] += sum(segment(part1,first_level[p],n_level[p]));'
    'sigma' '      estimate[p,2] += sum(segment(part2,first_level[p],n_level[p]));'
    'sigma' '    }'
    'participant' '    for (j in 1:2) {'
    'dynamic' '      // Intercept and slopes given the cells, with the participants'' deviations integrated out.'
    'participant' '      vector[NSUB] share = disp_info[,2*j-1] ./ (1+square(sd_rest[j])*disp_info[,2*j-1]);'
    'participant static' '      real total_info = inv_square({disp_sd})+sum(share);'
    'participant static' '      b_{scale}[j] = (inv_square({disp_sd})*{disp_mean_j}+dot_product(share,estimate[,j]))/total_info+inv_sqrt(total_info)*w_disp_mean[j];'
    'participant static' '      coordinate_log_density += -0.5*square((b_{scale}[j]-{disp_mean_j})/{disp_sd})-0.5*log(total_info);'
    'participant static' '      expected[,j] += b_{scale}[j];'
    'participant static' '      estimate[,j] = disp_info[,2*j-1] .* (b_{scale}[j]-estimate[,j]);'
    'dynamic' '      vector[N_MOD+1] prior_mean = append_row({disp_mean_j},rep_vector(0,N_MOD));'
    'dynamic' '      matrix[N_MOD+1,N_MOD+1] root = cholesky_decompose(add_diag(crossprod(diag_pre_multiply(sqrt(share),disp_design)),inv_square(disp_prior_sd)));'
    'dynamic' '      vector[N_MOD+1] coefficient = mdivide_right_tri_low((w_disp_mean[,j]'
    'dynamic' '        +mdivide_left_tri_low(root,inv_square(disp_prior_sd) .* prior_mean+disp_design''*(share .* estimate[,j])))'',root)'';'
    'dynamic' '      vector[NSUB] level = disp_design*coefficient;'
    'dynamic' '      b_sigma[j] = coefficient[1];'
    'dynamic' '      sd_slope[,j] = coefficient[2:(N_MOD+1)];'
    'dynamic' '      coordinate_log_density += -0.5*dot_self((coefficient-prior_mean) ./ disp_prior_sd)-sum(log(diagonal(root)));'
    'dynamic' '      expected[,j] += level;'
    'dynamic' '      estimate[,j] = disp_info[,2*j-1] .* (level-estimate[,j]);'
    'participant' '    }'
    'participant' '    effects = level_effects(w_disp,estimate,disp_info,sd_rest,cor_rest);'
    'participant' '    total_person[,3:4] = expected+effects[,1:2];'
    'participant' '    coordinate_log_density += sum(effects[,3]);'
    'participant' '  }'
    '' '}'
    '' '}'
    '' 'model {'
    '' 'vector[NOBS] mu1;'
    '' 'vector[NOBS] mu2;'
    'nu paired' 'vector[NOBS] nu1 = exp(total_person[ID,3]);'
    'nu paired' 'vector[NOBS] nu2 = exp(total_person[ID,4]);'
    'event' 'vector[NOBS] nu1 = rep_vector(b_nu[1], NOBS);'
    'event' 'vector[NOBS] nu2 = rep_vector(b_nu[2], NOBS);'
    '' 'real level_log_prior = 0;  // log prior of the person-by-trial effects, with their Jacobian'
    '' 'mu1 = to_vector(cell_total1)[PO_cell]+to_vector(trial_cell1)[OT_cell];'
    '' 'mu2 = to_vector(cell_total2)[PO_cell]+to_vector(trial_cell2)[OT_cell];'
    '' '{'
    '' '  // Person-by-trial effects given the cells and the trial contrasts.'
    'unpaired' '  real rho = 0;'
    'paired' '  real rho = rho_e;'
    '' '  real k = 1/(1-square(rho));'
    '' '  matrix[NTRL,NOCC] trial_dev1 = trial_cell1-trial_center[1];'
    '' '  matrix[NTRL,NOCC] trial_dev2 = trial_cell2-trial_center[2];'
    '' '  matrix[NSUB,NOCC] cell_dev1 = cell_total1-cell_center[1];'
    '' '  matrix[NSUB,NOCC] cell_dev2 = cell_total2-cell_center[2];'
    '' '  vector[NTID] r1 = rows_dot_product(level_weight[1],trial_dev1[level_trial]+cell_dev1[level_person])-level_score[1]*rep_vector(1,NOCC);'
    '' '  vector[NTID] r2 = rows_dot_product(level_weight[2],trial_dev2[level_trial]+cell_dev2[level_person])-level_score[2]*rep_vector(1,NOCC);'
    '' '  matrix[NTID,2] v = append_col(level_root[1] .* (k*(r1-rho*r2)),level_root[2] .* (k*(r2-rho*r1)));'
    '' '  matrix[NTID,3] effects = level_effects(w_tid,v,level_information(level_info,rho),sd_tid,L_tid);'
    '' '  level_log_prior += sum(effects[,3]);'
    '' '  mu1 += effects[TID_row,1]; mu2 += effects[TID_row,2];'
    '' '}'
    'slopes' 'for (k in 1:KDIM) {'
    'slopes' '  vector[NOBS] x = segment(Xdim_vec,(k-1)*NOBS+1,NOBS);'
    'slopes' '  nu1 += x*b_nu_dim[k,1]; nu2 += x*b_nu_dim[k,2];'
    'slopes' '}'
    'event' 'nu1 = exp(nu1);'
    'event' 'nu2 = exp(nu2);'
    '' 'target += coordinate_log_density;'
    '' 'target += level_log_prior;'
    '' '// Priors copied from the source program. Each SD is a constant times its sampled unit.'
    '' '{priors}'
    '' '{likelihood}'
    '' '}'
    '' 'generated quantities {'
    '' '// Intercepts given the population means: a prior draw of the intercepts and of the level means'
    '' '// they are confounded with, moved by the regression on what the two fail to add up to.'
    '' 'vector[2] b;'
    'dynamic' '// Two more effects are split off their sums in the same way: the occasion effects from the'
    'dynamic' '// population means of the occasions, and the person effects of the log means from the'
    'dynamic' '// participants'' means over occasions, which also hold the means of their occasion interactions.'
    'dynamic' 'matrix[NOCC,2] r_occ;  // occasion effects, level mean included'
    'dynamic' 'matrix[NSUB,4] r_id;   // person effects: log means, then log residual SDs'
    '' '{'
    '' '  matrix[2,2] F_trl = diag_pre_multiply(sd_trl,L_trl)/sqrt(NTRL);'
    '' '  matrix[2,2] F_occ = diag_pre_multiply(sd_occ,L_occ)/sqrt(NOCC);'
    '' '  matrix[2,2] F_to = diag_pre_multiply(sd_to,L_to)/sqrt(NTRL*NOCC);'
    '' '  matrix[2,2] S_level = multiply_lower_tri_self_transpose(F_trl)+multiply_lower_tri_self_transpose(F_occ)+multiply_lower_tri_self_transpose(F_to);'
    'static' '  vector[2] level = F_trl*[normal_rng(0,1),normal_rng(0,1)]''+F_occ*[normal_rng(0,1),normal_rng(0,1)]''+F_to*[normal_rng(0,1),normal_rng(0,1)]'';'
    'static' '  for (e in 1:2) b[e] = normal_rng({b_mean_e},{b_sd});'
    'static' '  b += square({b_sd})*mdivide_left_spd(add_diag(S_level,square({b_sd})),level_total-b-level);'
    'dynamic' '  vector[2] occasion_mean = F_occ*[normal_rng(0,1),normal_rng(0,1)]'';'
    'dynamic' '  vector[2] level = occasion_mean+F_trl*[normal_rng(0,1),normal_rng(0,1)]''+F_to*[normal_rng(0,1),normal_rng(0,1)]'';'
    'dynamic' '  vector[2] weight;'
    'dynamic' '  for (e in 1:2) b[e] = normal_rng({b_mean_e},{b_sd});'
    'dynamic' '  weight = mdivide_left_spd(add_diag(S_level,square({b_sd})),level_total-b-level);'
    'dynamic' '  b += square({b_sd})*weight;'
    'dynamic' '  r_occ = rep_matrix((occasion_mean+F_occ*(F_occ''*weight))'',NOCC);'
    'dynamic' '  {'
    'dynamic' '    // Contrasts between occasions. Those of the population means also hold the means of the'
    'dynamic' '    // trial-by-occasion effects over trials. total_L is a factor of the covariance of the sum.'
    'dynamic' '    matrix[2,2] effect_L = diag_pre_multiply(sd_occ,L_occ);'
    'dynamic' '    matrix[2,2] grid_L = diag_pre_multiply(sd_to,L_to)/sqrt(NTRL);'
    'dynamic' '    matrix[2,2] S_sum = multiply_lower_tri_self_transpose(effect_L)+multiply_lower_tri_self_transpose(grid_L);'
    'dynamic' '    matrix[2,2] total_L = diag_pre_multiply(sqrt(diagonal(S_sum)),corr_factor(S_sum));'
    'dynamic' '    matrix[NOCC-1,2] contrast;'
    'dynamic' '    for (i in 1:(NOCC-1)) {'
    'dynamic' '      vector[2] effect = effect_L*[normal_rng(0,1),normal_rng(0,1)]'';'
    'dynamic' '      vector[2] gap = occasion_contrast[i]''-effect-grid_L*[normal_rng(0,1),normal_rng(0,1)]'';'
    'dynamic' '      gap = mdivide_right_tri_low(mdivide_left_tri_low(total_L,gap)'',total_L)'';  // S_sum^-1 * gap'
    'dynamic' '      contrast[i] = (effect+effect_L*(effect_L''*gap))'';'
    'dynamic' '    }'
    'dynamic' '    r_occ += zero_sum(contrast);'
    'dynamic' '  }'
    'dynamic' '  {'
    'dynamic' '    // random_part is the person effect, in the log means plus the mean of the participant''s'
    'dynamic' '    // person-by-occasion effects. The events are in reverse order in the factor, as above.'
    'dynamic' '    matrix[NSUB,4] random_part = total_person-append_col(rep_matrix(level_total'',NSUB)+x_person*mean_slope,disp_design*append_row(b_sigma'',sd_slope));'
    'dynamic' '    matrix[4,4] effect_L = diag_pre_multiply(sd_id,L_id);'
    'dynamic' '    matrix[2,2] mean_L = diag_pre_multiply(sd_oid,L_oid)/sqrt(NOCC);'
    'dynamic' '    matrix[4,4] S_person = multiply_lower_tri_self_transpose(effect_L);'
    'dynamic' '    matrix[4,4] person_L;'
    'dynamic' '    array[4] int swap = {2,1,4,3};'
    'dynamic' '    S_person[1:2,1:2] += multiply_lower_tri_self_transpose(mean_L);'
    'dynamic' '    person_L = cholesky_decompose(S_person[swap,swap]);'
    'dynamic' '    for (p in 1:NSUB) {'
    'dynamic' '      vector[2] interaction = mean_L*[normal_rng(0,1),normal_rng(0,1)]'';'
    'dynamic' '      vector[4] gap = random_part[p]''-effect_L*[normal_rng(0,1),normal_rng(0,1),normal_rng(0,1),normal_rng(0,1)]'';'
    'dynamic' '      gap[1:2] -= interaction;'
    'dynamic' '      gap = mdivide_right_tri_low(mdivide_left_tri_low(person_L,gap[swap])'',person_L)'';  // S_person^-1 * gap, reversed'
    'dynamic' '      interaction += mean_L*(mean_L''*gap[swap][1:2]);'
    'dynamic' '      r_id[p] = random_part[p]-append_col(interaction'',[0,0]);'
    'dynamic' '    }'
    'dynamic' '  }'
    '' '}'
    'dynamic' 'vector[KDIM] b_dim = to_vector(mean_slope'');  // event by event within each moderator'
    'dynamic' 'vector[KDIM] b_sigma_dim = to_vector(sd_slope'');'
    'dynamic' '// Log likelihood of the scores given all effects, in total and for each event. The predictor'
    'dynamic' '// is that of the model block, line for line.'
    'dynamic' 'real joint_log_lik;'
    'dynamic' 'vector[2] joint_log_lik_event = rep_vector(0, 2);'
    'dynamic' '{'
    'dynamic' '  vector[NOBS] mu1;'
    'dynamic' '  vector[NOBS] mu2;'
    'dynamic' '  real level_log_prior = 0;  // not used here'
    'dynamic' '{predictor}'
    'dynamic' '  {'
    'dynamic' '    vector[NOBS] mu = exp(mu1 .* meas1 + mu2 .* meas2);'
    'dynamic' '    vector[NOBS] sigma = exp(total_person[ID,3] .* meas1 + total_person[ID,4] .* meas2);'
    'dynamic' '    vector[NOBS] nu = 2 * square(mu ./ sigma);'
    'dynamic' '    for (n in 1:NOBS)'
    'dynamic' '      joint_log_lik_event[meas1[n] == 1 ? 1 : 2] += gamma_lpdf(meas[n] | 0.5 * nu[n], (0.5 * nu[n]) / mu[n]);'
    'dynamic' '  }'
    'dynamic' '  joint_log_lik = sum(joint_log_lik_event);'
    'dynamic' '}'
    '' '{correlations}'
    };
end
