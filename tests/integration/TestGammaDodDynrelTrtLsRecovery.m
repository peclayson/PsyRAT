classdef TestGammaDodDynrelTrtLsRecovery < matlab.unittest.TestCase
    % Live CmdStan recovery for the TWO-FACET person-specific dynamic
    % NONCONCURRENT difference-of-differences (analysis 29, family='gamma',
    % gammascale=2): trials x occasions, four additional 4-D facet blocks.
    %
    % RUNS ONLY WHEN ASKED (PSYRAT_G29_MATCHED_RECOVERY_RUN set to 1). The owner
    % approved one run before the 0.1.2-beta release (2026-12-23). That run
    % (2026-12-23, Linux cluster, CmdStan 2.40.0) missed the rank criterion
    % and met the other: G .826 for .876, rank correlation .45. A second run,
    % a wider tolerance or another design needs a new approval.
    %
    % Prospective successor of a test on the same data and seed that scored
    % the unequal trial counts. That test passed its .06 criterion on a Mac
    % (error .0595) and missed it on a Linux cluster (.0629). Its unsupported
    % means are withheld now. The matched 13 trials x 4 visits score is a
    % distinct D-study projection on the same generator design. No fitted
    % observations are added. Neither a skip nor a pass establishes coverage
    % or resolves that miss. Keep failed convergence Incomplete. The
    % generator, sampler and diagnostic rules are unchanged.
    %
    % HOW TO READ THE RESULT. It is not independent of the two earlier ones,
    % because the data are the same. The .06 criterion allows a larger
    % relative error than before: an estimate .06 too low means 59% more error
    % per unit of person variance at these counts, and 41% at the old ones.
    % The .5 criterion is weak: the moderator alone, with its planted slopes,
    % gives a rank correlation of .56 with the planted G of the participants.
    % A pass is therefore no evidence that G is recovered for individuals.
    %
    % DRAW BUDGET: 4 chains x 1500 warmup / 1000 sampling. The first attempt
    % (2 x 750/750, 2026-08-13) hit max R-hat 1.10 - the two-level occasion
    % facet's scales mix slowly - and was correctly skipped, not passed;
    % this budget is the measured response, not a tuned-to-pass number.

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

    methods (TestClassSetup)
        function configureDependencies(testCase)
            testCase.assumeEqual(getenv('PSYRAT_G29_MATCHED_RECOVERY_RUN'),'1', ...
                ['The recovery test of gamma analysis 29 runs only when asked: set ' ...
                'PSYRAT_G29_MATCHED_RECOVERY_RUN to 1 (class header).']);
            PsyRATCmdStanDependencySetup.configure(testCase);
        end
    end

    methods (Test)

        function testDynrelDodTrtRecovery(testCase)
            T = localTruth();
            [dataTbl, truthFx] = localSimulate(T);

            % No class teardown may delete an earlier run when filtered.
            base = fullfile(localProjectRoot(),'tests','integration','cmdstan_artifacts');
            if ~isfolder(base), mkdir(base); end
            outDir = tempname(base);
            mkdir(outDir);
            fprintf('[CES prospective] fit directory %s\n',outDir);
            rel = psyrat_computevarcomp( ...
                'data', dataTbl, ...
                'family', 'gamma', ...
                'gammascale', 2, ...
                'diffest', 3, ...
                'dynrel', 2, ...
                'sserrvar', 2, ...
                'dodmap', {'E1','E2','E3','E4'}, ...
                'chains', 4, ...
                'warmup', 1500, ...
                'sampling', 1000, ...
                'seed', 12345, ...
                'verbose', 1, ...
                'showgui', 1, ...
                'cmdstanoutdir', outDir);
            % Keep the fit, so that an error in the scoring below does not
            % cost the draws. The folder is not removed.
            save(fullfile(outDir,'rel.mat'),'rel');

            testCase.verifyEqual(rel.analysis, 'ic_dodiff_dynrel_sserrvar_trt');
            testCase.verifyEqual(rel.family, 'gamma');
            testCase.verifyEqual(rel.gammascale, 2);
            testCase.verifyEqual(rel.engine, 'cmdstan');

            rel = psyrat_assume_converged(testCase, rel, 'DoD dynrel trt LS (runs only when asked)');

            % Require abstention on the original design. No ranking or
            % arithmetic averages on the unsupported target, even privately.
            visits = repmat(T.nocc,1,4);
            testCase.assertEqual(rel.out.ntrials,T.ntrl');
            testCase.assertEqual(rel.out.nocc,visits');
            [old,unequal] = gamma29Projection(rel,T.ntrl,visits);
            gamma29RequireWithheld(old,unequal,T.nsub,4*1000);
            fprintf('[CES unequal] withheld, max grid invalid fraction %.9g, actual flagged %d\n', ...
                max([old.invalid_frac unequal.invalid_frac]),unequal.dod_flags.n_invalid);
            % A distinct matched-count truth, never the unequal-count target.
            nt = 13*ones(1,4); no = 4*ones(1,4);
            truth = localMatchedTruth(T,truthFx,nt,no);
            [atZero,matched] = gamma29Projection(rel,nt,no);
            ssrel = matched.ssrel_table;
            testCase.assertEqual(ssrel.id,unequal.ssrel_table.id);
            actual = {'gen_pt','dep_pt','gen_ll','gen_ul','dep_ll','dep_ul', ...
                'gen_n_excluded','dep_n_excluded','invalid_frac','gd_mean_status'};
            testCase.assertEqual(ssrel(:,actual),unequal.ssrel_table(:,actual));
            score = gamma29RecoveryScore(atZero,ssrel,truth);
            fprintf(['[CES matched 13 x 4] true G(0) %.9g, estimated %.9g [%.9g, %.9g]' ...
                ', absolute error %.9g, Spearman %.9g\n'],truth.population,atZero.G.pt, ...
                atZero.G.ll,atZero.G.ul,score.error,score.rho);
            testCase.verifyLessThanOrEqual(score.error,0.06);
            testCase.verifyGreaterThanOrEqual(score.rho,0.5);

            % ---- DIAGNOSTIC ONLY: facet SDs (the mapping-sensitive set) ----
            for f = {'sd_trl','sd_occ','sd_tid','sd_oid','sd_to'}
                est = mean(cell2mat(rel.out.(f{1}){1}), 1);
                fprintf('[DoD dynrel trt recovery] DIAGNOSTIC %s recov = [%s]\n', ...
                    f{1}, sprintf('%.3f ', est));
            end
            fprintf('[DoD dynrel trt recovery] DIAGNOSTIC planted trl/occ/tid/oid/to (cell 1) = [%.3f %.3f %.3f %.3f %.3f]\n', ...
                T.sd_i(1), T.sd_o(1), T.sd_pi(1), T.sd_po(1), T.sd_io(1));
        end

    end
end

% ---------------------------------------------------------------------------

function root = localProjectRoot()
here = fileparts(mfilename('fullpath'));
root = fileparts(fileparts(here));
end

function T = localTruth()
%All-distinct planted truth across cells AND facets, so that a swap of two
%facets can show in the printed facet SDs (most such swaps move G by less
%than .06); within-pair asymmetry on the cells as the one-facet twin.
%testGamma29ReferenceWithCorrelatedEvents in TestProspectiveRecoveryCriteria
%repeats the means, residual SDs, facet SDs and correlations. Change both.
T = struct();
T.events = {'E1','E2','E3','E4'};
T.cvec = [1 -1 -1 1];
T.alpha = [log(5.5) log(4.0) log(5.3) log(5.1)];
T.b_dim = [0.14 -0.06 0.10 -0.03];
T.b_sig = [0.606 1.006 0.640 0.660];
T.b_sig_dim = [-0.08 0.12 -0.05 0.07];
T.sd_p = [0.40 0.38 0.42 0.39];
T.sd_s = [0.30 0.34 0.28 0.32];
%five facet blocks, all-distinct magnitudes so that a swap of tid/oid/to can show
T.sd_i  = [0.20 0.18 0.22 0.19];   %trial
T.sd_o  = [0.12 0.10 0.14 0.11];   %occasion
T.sd_pi = [0.16 0.14 0.18 0.15];   %person x trial
T.sd_po = [0.09 0.07 0.11 0.08];   %person x occasion
T.sd_io = [0.06 0.05 0.08 0.07];   %trial x occasion
Rloc = [1.0 0.7 0.4 0.4; 0.7 1.0 0.4 0.4; 0.4 0.4 1.0 0.7; 0.4 0.4 0.7 1.0];
Rscl = [1.0 0.3 0.15 0.15; 0.3 1.0 0.15 0.15; 0.15 0.15 1.0 0.3; 0.15 0.15 0.3 1.0];
T.R8 = [Rloc, 0.2*eye(4); 0.2*eye(4), Rscl];
R4 = @(r) (1-r)*eye(4) + r*ones(4);
T.R_i = R4(0.25); T.R_o = R4(0.20); T.R_pi = R4(0.15);
T.R_po = R4(0.10); T.R_io = R4(0.12);
T.nsub = 45;
T.ntrl = [12 15 10 13];   %per occasion, per cell (unequal)
T.nocc = 2;
end

function [dataTbl, fx] = localSimulate(T)
rng(20260813, 'twister');
S8 = diag([T.sd_p T.sd_s]) * T.R8 * diag([T.sd_p T.sd_s]);
u_p = randn(T.nsub, 8) * chol(S8);
maxtrl = max(T.ntrl);
mk = @(sd, R) randn(maxtrl, 4) * chol(diag(sd) * R * diag(sd));
u_i = mk(T.sd_i, T.R_i);
u_o = randn(T.nocc, 4) * chol(diag(T.sd_o) * T.R_o * diag(T.sd_o));
u_io = zeros(maxtrl, T.nocc, 4);
Sio = diag(T.sd_io) * T.R_io * diag(T.sd_io);
for o = 1:T.nocc
    u_io(:, o, :) = randn(maxtrl, 4) * chol(Sio);
end
dim1 = randn(T.nsub, 1);
dim1 = (dim1 - mean(dim1)) ./ std(dim1);

Spi = diag(T.sd_pi) * T.R_pi * diag(T.sd_pi);
Spo = diag(T.sd_po) * T.R_po * diag(T.sd_po);

ids = {}; evs = {}; tims = {}; meas = []; dimcol = [];
for s = 1:T.nsub
    u_pi = randn(maxtrl, 4) * chol(Spi);      %this person's trial interactions
    u_po = randn(T.nocc, 4) * chol(Spo);      %this person's occasion interactions
    for o = 1:T.nocc
        for q = 1:4
            sigma = exp(T.b_sig(q) + T.b_sig_dim(q)*dim1(s) + u_p(s, 4+q));
            for t = 1:T.ntrl(q)
                lmu = T.alpha(q) + T.b_dim(q)*dim1(s) + u_p(s, q) + ...
                    u_i(t, q) + u_o(o, q) + u_pi(t, q) + u_po(o, q) + ...
                    u_io(t, o, q);
                mu_t = exp(lmu);
                shape = (mu_t / sigma)^2;
                scale = sigma^2 / mu_t;
                y = localGammaRand(shape) * scale;
                ids{end+1,1} = sprintf('s%03d', s); %#ok<AGROW>
                evs{end+1,1} = T.events{q}; %#ok<AGROW>
                tims{end+1,1} = sprintf('time%d', o); %#ok<AGROW>
                meas(end+1,1) = y; %#ok<AGROW>
                dimcol(end+1,1) = dim1(s); %#ok<AGROW>
            end
        end
    end
end
dataTbl = table(ids, meas, evs, tims, dimcol, ...
    'VariableNames', {'id','meas','event','time','dim1'});
fx = struct();
fx.ids = arrayfun(@(s) sprintf('s%03d', s), (1:T.nsub)', 'UniformOutput', false);
fx.dim1 = dim1;
fx.u_p = u_p;
end

function truth = localMatchedTruth(T,fx,nt,no)
truth.ids = fx.ids;
truth.n = T.nsub;
truth.z = fx.dim1;
truth.draws = 4*1000;
truth.trials = nt;
truth.visits = no;
S = @(sd,R) diag(sd)*R*diag(sd);
C = cat(3,S(T.sd_p,T.R8(1:4,1:4)),S(T.sd_i,T.R_i),S(T.sd_o,T.R_o), ...
    S(T.sd_pi,T.R_pi),S(T.sd_po,T.R_po),S(T.sd_io,T.R_io));
g = gamma29Reference(T.alpha,T.b_sig,C,nt,no);
truth.population = g(3);
truth.people = zeros(T.nsub,1);
for j = 1:T.nsub
    z = fx.dim1(j);
    alpha = T.alpha + T.b_dim*z;
    logSigma = T.b_sig + T.b_sig_dim*z + fx.u_p(j,5:8);
    g = gamma29Reference(alpha,logSigma,C,nt,no);
    truth.people(j) = g(3);
end
end

function x = localGammaRand(shape)
%Marsaglia-Tsang (2000), base MATLAB only (the family recovery tests' idiom).
if shape < 1
    x = localGammaRand(shape + 1) * rand^(1/shape);
    return;
end
d = shape - 1/3;
c = 1 / sqrt(9*d);
while true
    v = -1;
    while v <= 0
        z = randn;
        v = (1 + c*z)^3;
    end
    u = rand;
    if log(u) < 0.5*z^2 + d - d*v + d*log(v)
        x = d * v;
        return;
    end
end
end
