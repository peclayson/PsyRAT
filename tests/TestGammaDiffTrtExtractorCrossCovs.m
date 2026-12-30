classdef TestGammaDiffTrtExtractorCrossCovs < PsyRATTestBase
    %TESTGAMMADIFFTRTEXTRACTORCROSSCOVS Which cross-cell covariances the gamma
    %analysis 10 extractors pass on (two-facet difference score, nonconcurrent).
    %
    % THE RULE (owner ruling 2026-11-09, ledger S14). For a nonconcurrent
    % difference score in a p x i x o design, the error covariance is the
    % p x i x o (residual) term, and it is 0. The person x trial covariance is
    % estimable and enters both coefficients. The trial and trial x occasion
    % covariances enter absolute error only, as estimated terms. So the
    % extractors must pass all six crossed cross-cell covariances as estimated,
    % and must not emit a residual cross-covariance. Before this ruling both
    % extractors zeroed the three trial-indexed covariances.
    %
    % HOW THE PRODUCTION CODE IS REACHED. Both extractors are LOCAL functions of
    % psyrat_computevarcomp and normally run only against a live CmdStan fit.
    % This class copies their source text, unchanged, out of
    % psyrat_computevarcomp.m at run time into a temporary harness file and
    % calls them with PsyRATFakeStanFit, which returns preset draws. What runs
    % is the production text, not a restatement of it. The expected
    % off-diagonals come from psyrat_gamma_crosscov_trt, which both extractors
    % call, evaluated on the same draws. The diagonal controls use
    % psyrat_gamma_varcomps_trt_ls; its mean-submodel fields equal the log-nu
    % converter's (TestGammaDiffTrtLsConversion).
    %
    % The hand-over that stores these arrays in REL.out is copied and run the
    % same way (testStoredResultHoldsTheExtractorsArrays).
    %
    % WHAT THIS CLASS DOES NOT COVER. The downstream summary (psyrat_relsummary,
    % psyrat_diffrel_trt), the concurrent copula extractors, and estimation.

    methods (Test)

        function testTrialIndexedCrossCovariancesArePassedAsEstimated(testCase)
            % The trial, person x trial and trial x occasion off-diagonals must
            % be the helper's estimated cross-cell covariances, draw by draw, in
            % both parameterizations. Before the 2026-11-09 ruling they were 0.
            [pars, cc] = localFixture();
            localAssertNonzero(testCase, cc);

            spec = { ...
                'trl_varcov', cc.cov_t,  'trial'; ...
                'tid_varcov', cc.cov_pt, 'person x trial'; ...
                'to_varcov',  cc.cov_ot, 'trial x occasion'};

            for variant = {'lognu', 'ls'}
                out = localRunExtractor(testCase, variant{1}, pars);
                for k = 1:size(spec, 1)
                    arr = out.(spec{k,1});
                    testCase.verifyEqual(arr(:,1,2), spec{k,2}, 'AbsTol', 0, ...
                        sprintf(['%s extractor: the %s cross-cell covariance must ' ...
                        'be the estimated value, not 0.'], variant{1}, spec{k,3}));
                    testCase.verifyEqual(arr(:,2,1), spec{k,2}, 'AbsTol', 0, ...
                        sprintf('%s extractor: the %s array must be symmetric.', ...
                        variant{1}, spec{k,3}));
                end
            end
        end

        function testPersonAndOccasionCrossCovariancesUnchanged(testCase)
            % Control. These three were always passed as estimated. If they
            % match, the harness is running the production text; if this fails
            % alongside the test above, suspect the harness, not the policy.
            [pars, cc] = localFixture();
            spec = { ...
                'id_varcov',  cc.cov_p; ...
                'occ_varcov', cc.cov_o; ...
                'oid_varcov', cc.cov_po};
            for variant = {'lognu', 'ls'}
                out = localRunExtractor(testCase, variant{1}, pars);
                for k = 1:size(spec, 1)
                    arr = out.(spec{k,1});
                    testCase.verifyEqual(arr(:,1,2), spec{k,2}, 'AbsTol', 0, ...
                        sprintf('%s extractor: %s off-diagonal.', variant{1}, spec{k,1}));
                end
            end
        end

        function testTrialIndexedDiagonalsUnchanged(testCase)
            % Control. The ruling moves only off-diagonals. The per-cell trial,
            % person x trial and trial x occasion variances are mean-submodel
            % quantities and do not depend on the scale parameterization
            % (TestGammaDiffTrtLsConversion), so one converter serves both.
            [pars, ~, vcF, vcS] = localFixture();
            spec = { ...
                'trl_varcov', 'sigma_t2'; ...
                'tid_varcov', 'sigma_pt2'; ...
                'to_varcov',  'sigma_ot2'};
            for variant = {'lognu', 'ls'}
                out = localRunExtractor(testCase, variant{1}, pars);
                for k = 1:size(spec, 1)
                    arr = out.(spec{k,1});
                    testCase.verifyEqual(arr(:,1,1), vcF.(spec{k,2}), 'RelTol', 1e-12, ...
                        sprintf('%s extractor: %s, cell 1.', variant{1}, spec{k,1}));
                    testCase.verifyEqual(arr(:,2,2), vcS.(spec{k,2}), 'RelTol', 1e-12, ...
                        sprintf('%s extractor: %s, cell 2.', variant{1}, spec{k,1}));
                end
            end
        end

        function testStoredResultHoldsTheExtractorsArrays(testCase)
            % What users get is REL.out, not the extractor's output. The block
            % that copies one into the other could swap two arrays or zero a
            % covariance again without any other unit test noticing. Every
            % stored array must be the extractor's array of the same name, the
            % residual covariance must be 0, and each parameterization must
            % store its own convergence table (33 log-nu, 51 location-scale).
            pars = localFixture();
            arrays = {'id_varcov', 'trl_varcov', 'occ_varcov', ...
                'tid_varcov', 'oid_varcov', 'to_varcov'};
            for variant = {'lognu', 'ls'}
                out = localRunExtractor(testCase, variant{1}, pars);
                rel = localRunDispatch(testCase, variant{1}, pars);
                stored = cell(1, numel(arrays));
                for k = 1:numel(arrays)
                    stored{k} = cell2mat(rel.out.(arrays{k}){1});
                    testCase.verifyEqual(stored{k}, out.(arrays{k}), 'AbsTol', 0, ...
                        sprintf('%s: REL.out.%s must be the extractor''s array.', ...
                        variant{1}, arrays{k}));
                end
                % Non-vacuity: no two of the six arrays are equal, so a swap shows.
                for j = 1:numel(arrays)
                    for k = j+1:numel(arrays)
                        testCase.assertNotEqual(stored{j}, stored{k});
                    end
                end
                err = cell2mat(rel.out.err_varcov{1});
                testCase.verifyEqual(err(:,1,2), zeros(size(err,1),1));
                testCase.verifyEqual(err(:,2,1), zeros(size(err,1),1));
                testCase.verifyEqual([err(:,1,1) err(:,2,2)], ...
                    exp(2*out.b_sigma), 'RelTol', 1e-12);
                testCase.verifyEqual(cell2mat(rel.out.rescor{1}), zeros(size(err,1),1));
                code = struct('lognu', 33, 'ls', 51);
                testCase.verifyEqual(rel.out.conv.data, {code.(variant{1})});
            end
        end

        function testNoResidualCrossCovarianceIsEmitted(testCase)
            % Control: passes before and after the fix.
            % The nonconcurrent error covariance (the p x i x o term) stays 0.
            % The extractors carry only the per-cell residual encoding; the zero
            % cross term is set downstream, so no residual cross-covariance may
            % appear here.
            pars = localFixture();
            for variant = {'lognu', 'ls'}
                out = localRunExtractor(testCase, variant{1}, pars);
                testCase.verifyFalse(isfield(out, 'err_varcov') || ...
                    isfield(out, 'rescor') || isfield(out, 'er_cov'), ...
                    sprintf(['%s extractor: a nonconcurrent extractor must not ' ...
                    'emit a residual cross-covariance.'], variant{1}));
                testCase.verifySize(out.b_sigma, [size(pars.b, 1) 2]);
            end
        end

    end
end

% -------------------------------------------------------------------------

function [pars, cc, vcF, vcS] = localFixture()
%Four posterior draws, varied per draw so a misaligned draw would be caught.
%Two deliberately asymmetric cells. Every cross-event correlation is nonzero,
%including the three trial-indexed ones the ruling concerns.
nd = 4;
j = [0; 0.02; -0.01; 0.03];
pars = struct();
pars.b       = [1.70 + j, 1.40 - j];            % per-event log-mean
pars.b_nu    = repmat(log([18 12]), nd, 1);     % log-nu extractor only
pars.b_sigma = repmat([0.61 0.75], nd, 1);      % location-scale extractor only
pars.sd_id   = repmat([0.35 0.42 0.30 0.25], nd, 1);
pars.sd_trl  = repmat([0.20 0.11], nd, 1);
pars.sd_occ  = repmat([0.18 0.15], nd, 1);
pars.sd_tid  = repmat([0.16 0.13], nd, 1);
pars.sd_oid  = repmat([0.22 0.19], nd, 1);
pars.sd_to   = repmat([0.09 0.07], nd, 1);
pars.cor_p   = 0.55 + j;
pars.cor_o   = 0.30 + j;
pars.cor_t   = [0.35; 0.30; 0.40; 0.25];
pars.cor_po  = 0.25 + j;
pars.cor_pt  = 0.30 - j;
pars.cor_ot  = 0.40 + j;
cid = repmat(reshape(eye(4), [1 4 4]), nd, 1, 1);
cid(:,1,2) = 0.55; cid(:,2,1) = 0.55;
cid(:,1,3) = 0.20; cid(:,3,1) = 0.20;
cid(:,2,4) = -0.10; cid(:,4,2) = -0.10;
pars.cor_id = cid;

a_f = pars.b(:,1); a_s = pars.b(:,2);
cc = psyrat_gamma_crosscov_trt(a_f, pars.sd_id(:,1), pars.sd_occ(:,1), ...
    pars.sd_trl(:,1), pars.sd_oid(:,1), pars.sd_tid(:,1), pars.sd_to(:,1), ...
    a_s, pars.sd_id(:,2), pars.sd_occ(:,2), pars.sd_trl(:,2), ...
    pars.sd_oid(:,2), pars.sd_tid(:,2), pars.sd_to(:,2), ...
    pars.cor_p, pars.cor_o, pars.cor_t, pars.cor_po, pars.cor_pt, pars.cor_ot);

%Mean-submodel variances only; the scale arguments do not reach them.
vcF = psyrat_gamma_varcomps_trt_ls(a_f, pars.sd_id(:,1), pars.sd_occ(:,1), ...
    pars.sd_trl(:,1), pars.sd_oid(:,1), pars.sd_tid(:,1), pars.sd_to(:,1), ...
    pars.b_sigma(:,1), pars.sd_id(:,3));
vcS = psyrat_gamma_varcomps_trt_ls(a_s, pars.sd_id(:,2), pars.sd_occ(:,2), ...
    pars.sd_trl(:,2), pars.sd_oid(:,2), pars.sd_tid(:,2), pars.sd_to(:,2), ...
    pars.b_sigma(:,2), pars.sd_id(:,4));
end

function localAssertNonzero(testCase, cc)
%Non-vacuity: if the fixture made these covariances 0, the RED assertions
%could not tell "estimated" from "zeroed".
for f = {'cov_t', 'cov_pt', 'cov_ot'}
    testCase.assertTrue(all(abs(cc.(f{1})) > 1e-3), ...
        sprintf('Fixture must make %s materially nonzero on every draw.', f{1}));
end
end

function out = localRunExtractor(testCase, variant, pars)
%Run one extractor's production text on a fake fit.
harness = [ ...
    "function out = psyrat_s14t1_extract_harness(variant, fit)"
    "%Generated by TestGammaDiffTrtExtractorCrossCovs; runs production text."
    "switch variant"
    "    case 'lognu'"
    "        out = psyrat_gamma_extract_diff_trt(fit);"
    "    case 'ls'"
    "        out = psyrat_gamma_extract_diff_trt_ls(fit);"
    "    otherwise"
    "        error('harness:variant', 'Unknown variant %s.', variant);"
    "end"
    "end"
    ""
    localExtractorText(testCase)];
localUseHarness(testCase, 'psyrat_s14t1_extract_harness', harness);
out = psyrat_s14t1_extract_harness(variant, PsyRATFakeStanFit(pars));
end

function rel = localRunDispatch(testCase, variant, pars)
%Run the production text that stores the extractor's output in REL.out. The
%block is the gamma branch of analysis 10: from the "if" above its one comment
%line about the Gaussian two-facet path to the "else" of the same indentation.
lines = localSource(testCase);
mark = find(contains(lines, "%Gaussian two-facet difference path reads, so psyrat_diffrel_trt is"));
testCase.assertNumElements(mark, 1, 'Expected exactly one gamma branch of analysis 10.');
first = find(lines(1:mark) == "            if strcmp(REL.family,'gamma')", 1, 'last');
last = mark + find(lines(mark+1:end) == "            else", 1);
testCase.assertTrue(mark - first < 10 && last - mark < 100, ...
    'The gamma branch of analysis 10 has another shape than this test expects.');
harness = [ ...
    "function REL = psyrat_s14t1_dispatch_harness(gammascale, fit)"
    "%Generated by TestGammaDiffTrtExtractorCrossCovs; runs production text."
    "REL.family = 'gamma'; diffrescor = 1; dispersion = 1; seed = 1;"
    "for f = {'b','b_sigma','rescor','err_varcov','id_varcov','trl_varcov', ..."
    "        'occ_varcov','tid_varcov','oid_varcov','to_varcov'}"
    "    REL.out.(f{1}) = {};"
    "end"
    "REL.out.conv.data = {};"
    lines(first:last-1)
    "            end"
    "end"
    ""
    "function code = psyrat_storeconv(~, code)"
    "%Stand-in: returns the number of the convergence table it is asked for."
    "end"
    ""
    localExtractorText(testCase)];
localUseHarness(testCase, 'psyrat_s14t1_dispatch_harness', harness);
scale = struct('lognu', 1, 'ls', 2);
rel = psyrat_s14t1_dispatch_harness(scale.(variant), PsyRATFakeStanFit(pars));
end

function lines = localSource(testCase)
src = which('psyrat_computevarcomp');
testCase.assertTrue(startsWith(src, [testCase.projectRoot() filesep]), ...
    'psyrat_computevarcomp must resolve inside this checkout.');
lines = splitlines(string(fileread(src)));
end

function blocks = localExtractorText(testCase)
%The two extractors and their assembly helper, copied unchanged. The copied
%text is checked to be exactly one block per function.
lines = localSource(testCase);
names = {'function out = psyrat_gamma_extract_diff_trt(fit)', ...
    'function out = psyrat_gamma_extract_diff_trt_ls(fit)', ...
    'function vc = local_gamma_diff_trt_varcov(nd, var_f, var_s, cov_fs)'};
starts = find(startsWith(lines, "function "));
blocks = strings(0, 1);
for k = 1:numel(names)
    hit = find(lines == names{k});
    testCase.assertNumElements(hit, 1, ...
        sprintf('Expected exactly one definition: %s', names{k}));
    stop = starts(find(starts > hit, 1));
    if isempty(stop)
        stop = numel(lines) + 1;
    end
    blocks = [blocks; lines(hit:stop-1)]; %#ok<AGROW>
end

end

function localUseHarness(testCase, name, harness)
%Write the harness to a temporary folder and put that folder on the path.
tmp = tempname;
mkdir(tmp);
testCase.addTeardown(@() rmdir(tmp, 's'));
writelines(harness, fullfile(tmp, [name '.m']));
addpath(tmp);
testCase.addTeardown(@() rmpath(tmp));
[~, tmpName] = fileparts(tmp);
testCase.assertTrue(contains(which(name), tmpName), ...
    'The harness must resolve to the file just written.');
end
