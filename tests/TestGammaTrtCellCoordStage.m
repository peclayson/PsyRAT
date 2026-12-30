classdef TestGammaTrtCellCoordStage < PsyRATTestBase
    % Text-level tests of psyrat_gamma_trt_cellcoord, the stage that rewrites the
    % two-facet Gamma difference programs (analyses 10, 15, 16 and 18) in cell
    % coordinates. They need no CmdStan.
    %
    % What these tests can establish: which parts of the received program the stage
    % keeps, what the rewritten program samples and saves, that supplied priors carry
    % over, and that a received program the stage was not written for stops the build.
    % What they cannot establish: that the rewritten program describes the same model.
    % That was checked on the compiled programs (CmdStan 2.40.0) against a dense
    % covariance written from the model definition, with seeded errors that the check
    % had to reject; one test here holds the digests of the programs that passed.
    %
    % Input. The builders' programs are no longer emitted, so they are kept in
    % tests/fixtures/gamma_trt. TestStanModelSnapshots ties the goldens to what
    % psyrat_computevarcomp emits; the first test here ties the fixtures to the goldens.

    % Copyright (C) 2026 Peter E. Clayson
    % SPDX-License-Identifier: GPL-3.0-or-later

    properties (TestParameter)
        Program = {'ic_gamma_ls_diff_trt','ic_gamma_diff_trt', ...
            'ic_gamma_diff_trt_copula','ic_gamma_diff_trt_copula_fixnu', ...
            'gamma18_shared_shape', ... % moderators, the same columns for both events
            'dynrel_gamma_ls_diff_trt_onefacet'}; % analyses 15 and 16: one column per event, prior means as data
        Threaded = {false,true};
    end

    methods (Test)
        function testMapsTheReceivedProgramToTheGolden(testCase, Program, Threaded)
            out = psyrat_gamma_trt_cellcoord(localReceived(testCase, Program, Threaded));
            testCase.verifyTrue(iscellstr(out) && iscolumn(out)); %#ok<ISCLSTR>
            golden = localRead(testCase, {'golden','stan'}, Program, Threaded);
            testCase.verifyEqual(out, golden);
        end

        function testTheGoldenPassedTheCheckOfTheCompiledPrograms(testCase, Program, Threaded)
            % A comparison of texts cannot show that a program describes the model. The
            % scripts in tests/fixtures/gamma_trt compare the compiled programs with the
            % model definition. These are the SHA-256 digests of the goldens that passed
            % (plain, threaded). After a golden has changed, run the scripts as the README
            % there says, and write its new digest here only if they pass.
            passed = { ...
                'ic_gamma_ls_diff_trt', 'd7694f930b0168a5cd067af5610a63aae348425b304a3022e5570d83983daa38', ...
                '5870056be7f4b79aa5dea794dab0f27134865d2116e91420319ba27e719a285b'; ...
                'ic_gamma_diff_trt', '585275a54b974feac681cbb1f3287c813f11a4fd6461abee747f03256d54ac20', ...
                'b507d1b1ee38acb046a36d9258ba879d79e7c1685cf2dcf99b824de410309a22'; ...
                'ic_gamma_diff_trt_copula', '3be2ff337c947b6662e8850cd969c7946d4d9ea53fe620d96cc784f408e77f01', ...
                'cb634fec21a7de5dc78f59f8a64347feb196016445577535b0a8738b6ccbfe81'; ...
                'ic_gamma_diff_trt_copula_fixnu', '74307369b921ed49a7745d982731112ef6895dc4a912b2c58ff91fd34dc9c72d', ...
                '1c890d1ce263f3b0fdfa1c7d95e955c1c87457c30f8b99d80b8d7f76480382f7'; ...
                'gamma18_shared_shape', '22b0a5b27493d3a23687352382691074ac9693ebadb49d0b041e0866c2212cdf', ...
                'c84e953dc43902835ee9e56e83b1b7998fbc366275ce40f2a08e6049f7efa627'; ...
                'dynrel_gamma_ls_diff_trt_onefacet', '5104164ab3343e6f683a8f996483ad708018d56f821eb5f43e7e0730e32a536d', ...
                '3a7d90cd1ad0796b209e39c08ff89010e5ec0d5bee9858991e67660c2857bf23'; ...
                };
            name = Program; if Threaded, name = [name '__threaded']; end
            digest = psyrat_hash_file(fullfile(testCase.projectRoot(),'tests','golden','stan',[name '.stan']));
            testCase.verifyEqual(digest, passed{strcmp(passed(:,1),Program),2+Threaded}, ...
                'This program has not passed the check of the compiled programs (tests/fixtures/gamma_trt/README.md).');
        end

        function testKeepsDataPriorsLikelihoodAndCorrelations(testCase, Program, Threaded)
            in = localReceived(testCase, Program, Threaded);
            out = psyrat_gamma_trt_cellcoord(in);
            [paired,perEvent,moderated,dynamic] = localKind(Program);
            % Functions: received ones first, in order. Data: line for line. The
            % transformed data of analyses 15 and 16 only unpack the moderators.
            last = 'parameters {'; if dynamic, last = 'transformed data {'; end
            fnIn = localBetween(in,'functions {','data {');
            fnOut = localBetween(out,'functions {','data {');
            testCase.verifyEqual(fnOut(1:numel(fnIn)-1), fnIn(1:end-1));
            testCase.verifyEqual(localBetween(out,'data {','transformed data {'), ...
                localBetween(in,'data {',last));
            % Priors of the SDs, the correlation factors and rho_e: as received, in
            % order. The prior of the event dispersions stays when they are sampled.
            received = localBetween(in,'// priors including all constants','// likelihood including all constants');
            received = received(2:end);
            integrated = startsWith(received,'to_vector(z_') | startsWith(received,'b ~ ') | ...
                startsWith(received,'to_vector(b_dim) ~ ') | ...
                startsWith(received,'b_dim ~ ') | startsWith(received,'b_sigma_dim ~ ') | ...
                (~perEvent & (startsWith(received,'b_nu ~ ') | startsWith(received,'b_sigma ~ ')));
            testCase.verifyEqual(nnz(integrated), 7 + ~perEvent + moderated + 2*dynamic, ...
                'Expected six effect priors, the intercept prior, and the dispersion or slope priors.');
            kept = received(~integrated);
            at = find(strcmp(out,kept{1}));
            testCase.assertNumElements(at,1);
            testCase.verifyEqual(out(at:at+numel(kept)-1), kept);
            % The likelihood statement, where the stage does not write it as a vector.
            statement = localBetween(in,'// likelihood including all constants','generated quantities {');
            statement = statement(2:end-1);
            if paired
                at = find(strcmp(out,'// likelihood including all constants (statement of the source program)'));
                testCase.assertNumElements(at,1);
                testCase.verifyEqual(out(at+1:at+numel(statement)), statement);
                testCase.verifyEqual(nnz(contains(out,'biv_scaled_chisq_copula_log_density(')), ...
                    nnz(contains(in,'biv_scaled_chisq_copula_log_density(')), 'The likelihood is added once.');
            elseif Threaded
                testCase.verifyEqual(nnz(strcmp(out,['  ' statement{1}])), 1);
            else
                testCase.verifyEqual(nnz(strcmp(out,'  target += gamma_lpdf(meas | 0.5 * nu, (0.5 * nu) ./ mu);')), 1);
            end
            % Correlation outputs, through the end of the program.
            first = find(strcmp(in,'generated quantities {')) + 1;
            testCase.verifyEqual(out(end-(numel(in)-first):end), in(first:end));
        end

        function testSamplesTheCellCoordinatesAndSavesWhatIsRead(testCase, Program)
            out = psyrat_gamma_trt_cellcoord(localReceived(testCase, Program, false));
            [paired,perEvent,moderated,dynamic] = localKind(Program);
            dispersion = 'b_nu';
            if contains(Program,'_ls_'), dispersion = 'b_sigma'; end
            sampled = localNames(localBetween(out,'parameters {','transformed parameters {'));
            coefficients = {'w_disp_mean','w_disp'};
            if perEvent, coefficients = {'b_nu'}; end
            if moderated, coefficients{end+1} = 'b_nu_dim'; end
            expected = [{'w_pop','u_po1','u_po2'}, coefficients, {'sd_id_unit','L_id', ...
                'sd_trl_unit','w_trl','L_trl','sd_occ_unit','L_occ','sd_tid_unit','w_tid','L_tid', ...
                'sd_oid_unit','L_oid','sd_to_unit','w_to','L_to'}];
            if paired, expected{end+1} = 'rho_e'; end
            testCase.verifyEqual(sampled, expected);
            % The population values are sampled, so the coefficients that the received
            % program samples are functions of them; only b is still redrawn.
            coefficients = {};
            if moderated, coefficients = {'b_dim'}; end
            if ~perEvent, coefficients = {dispersion}; end
            if dynamic, coefficients = {'occasion_contrast',dispersion,'mean_slope','sd_slope'}; end
            derived = localNames(localBetween(out,'transformed parameters {','model {'));
            testCase.verifyEqual(derived, [{'sd_id','sd_trl','sd_occ','sd_tid','sd_oid','sd_to', ...
                'trial_cell1','trial_cell2','level_total'}, coefficients, ...
                {'cell_total1','cell_total2','total_person','coordinate_log_density'}]);
            % Analyses 15 and 16 also report effects of the participants and of the
            % occasions, the slopes under their usual names, and the log likelihood.
            redrawn = {'b'};
            if dynamic, redrawn = {'b','r_occ','r_id','b_dim','b_sigma_dim','joint_log_lik','joint_log_lik_event'}; end
            generated = localNames(out(find(strcmp(out,'generated quantities {')):end));
            testCase.verifyEqual(generated, [redrawn, {'cor_id','cor_p','cor_trl','cor_t', ...
                'cor_occ','cor_o','cor_tid','cor_pt','cor_oid','cor_po','cor_to','cor_ot'}]);
            % Everything the extractors read must be saved by the program.
            saved = [sampled, derived, generated];
            read = {'b',dispersion,'sd_id','sd_trl','sd_occ','sd_tid','sd_oid','sd_to', ...
                'cor_p','cor_o','cor_t','cor_po','cor_pt','cor_ot','cor_id'};
            if paired, read{end+1} = 'rho_e'; end
            if moderated, read = [read, {'b_dim','b_nu_dim'}]; end
            if dynamic, read = [read, {'b_dim','b_sigma_dim','r_id','r_occ','joint_log_lik','joint_log_lik_event'}]; end
            testCase.verifyEmpty(setdiff(read, saved));
            testCase.verifyEqual(numel(unique(saved)), numel(saved));
            % No effect of the received program is left, except the two reported above.
            gone = '\<(z|r)_(id|trl|occ|tid|oid|to)\>';
            if dynamic, gone = '\<(z_(id|trl|occ|tid|oid|to)|r_(trl|tid|oid|to))\>'; end
            testCase.verifyFalse(any(~cellfun(@isempty, regexp(out,gone,'once'))));
        end

        function testTheReportedLogLikelihoodUsesThePredictorOfTheModel(testCase)
            % Analyses 15 and 16 save the log likelihood, so the predictor stands in the
            % program twice. The two copies must be the same lines.
            for threaded = [false true]
                out = psyrat_gamma_trt_cellcoord(localReceived(testCase, 'dynrel_gamma_ls_diff_trt_onefacet', threaded));
                first = find(strcmp(strtrim(out),'mu1 = to_vector(cell_total1)[PO_cell]+to_vector(trial_cell1)[OT_cell];'));
                last = find(strcmp(strtrim(out),'mu1 += effects[TID_row,1]; mu2 += effects[TID_row,2];'));
                testCase.assertNumElements(first, 2); testCase.assertNumElements(last, 2);
                testCase.verifyGreaterThan(last(1)-first(1), 10);
                testCase.verifyEqual(strtrim(out(first(2):last(2)+1)), strtrim(out(first(1):last(1)+1)));
            end
        end

        function testEveryPriorNumberReachesItsPlace(testCase, Program, Threaded)
            % Every prior number of the received program gets a value of its own, one with a
            % sign and one with an exponent. The lines of the rewritten program that hold one
            % of them must be exactly those of localPlaces, and every other line must be that
            % of the default program. The goldens cannot show this: some default numbers are
            % equal (the prior SDs of the intercepts and of the slopes are both .5), so a
            % number in the wrong place would still write the default program.
            in = localReceived(testCase, Program, Threaded);
            [changed,numbers] = localOwnNumbers(testCase, in, Program);
            out = psyrat_gamma_trt_cellcoord(changed);
            default = psyrat_gamma_trt_cellcoord(in);
            testCase.assertEqual(numel(out), numel(default));
            holds = ~cellfun(@isempty, regexp(out, ['(?<![\w.])(?:' ...
                strjoin(regexptranslate('escape',numbers),'|') ')(?![\w.])'], 'once'));
            testCase.verifyEqual(strtrim(out(holds)), localPlaces(Program));
            testCase.verifyEqual(out(~holds), default(~holds));
        end

        function testADataLineDoesNotChangeTheKindOfProgram(testCase, Program)
            % The data block is copied and not pinned by the digest, so nothing may be decided
            % from it: one more line there must only appear in the output.
            in = localReceived(testCase, Program, false);
            default = psyrat_gamma_trt_cellcoord(in);
            [~,~,~,dynamic] = localKind(Program);
            next = 'parameters {'; if dynamic, next = 'transformed data {'; end
            for line = {'vector[NOBS*KDIM] Xdim_vec;','real rho_e_data;'}
                if any(strcmp(in,line{1})), continue; end
                at = find(strcmp(in,next)) - 1; %closing brace of the data block
                out = psyrat_gamma_trt_cellcoord([in(1:at-1); line; in(at:end)]);
                k = find(strcmp(strtrim(out),line{1}));
                testCase.assertNumElements(k, 1);
                testCase.verifyEqual(out([1:k-1, k+1:end]), default);
            end
        end

        function testRefusesRepeatedMissingAndImproperPriors(testCase, Program)
            % Two statements for one parameter multiply, so the second must not replace the
            % first without notice. A prior SD that becomes part of a constant is no longer
            % checked by Stan, so the stage has to refuse zero and negative ones.
            in = localReceived(testCase, Program, false);
            [~,~,moderated,dynamic] = localKind(Program);
            scaled = {'b','b_nu','sd_tid'};
            if contains(Program,'_ls_'), scaled{2} = 'b_sigma'; end
            if moderated, scaled{end+1} = 'to_vector(b_dim)'; end
            if dynamic, scaled = [scaled, {'b_dim','b_sigma_dim'}]; end
            for name = [scaled, {'L_occ','to_vector(z_trl)'}]
                at = find(startsWith(in,[name{1} ' ~ ']));
                testCase.assertNumElements(at, 1, name{1});
                localRefuse(testCase, in([1:at, at:end]), ['repeated: ' name{1}]);
                localRefuse(testCase, in([1:at-1, at+1:end]), ['missing: ' name{1}]);
            end
            for name = scaled
                at = find(startsWith(in,[name{1} ' ~ ']));
                for sd = {'0','-0.5'}
                    changed = in; changed{at} = regexprep(in{at},'[\d.]+\);$',[sd{1} ');']);
                    localRefuse(testCase, changed, changed{at});
                end
            end
            % One facet stated twice and another one missing: the count alone looks right.
            localRefuse(testCase, localReplace(testCase, in, 'to_vector(z_occ) ~ std_normal();', ...
                'to_vector(z_trl) ~ std_normal();'), 'two effect priors for trials, none for occasions');
            localRefuse(testCase, localReplace(testCase, in, 'L_occ ~ lkj_corr_cholesky(1);', ...
                'L_trl ~ lkj_corr_cholesky(1);'), 'two correlation priors for trials, none for occasions');
            if dynamic
                % Analyses 15 and 16: the tail statement of every facet, and prior means that are data.
                tail = @(facet) ['target += -dot_self(square(sd_' facet ' / 1)); // proper quartic SD tail'];
                at = find(strcmp(in,tail('occ'))); testCase.assertNumElements(at, 1);
                localRefuse(testCase, in([1:at, at:end]), 'tail stated twice');
                localRefuse(testCase, in([1:at-1, at+1:end]), 'no tail for the occasions');
                localRefuse(testCase, localReplace(testCase, in, tail('occ'), tail('trl')), 'two tails for trials, none for occasions');
                for name = {'b','b_sigma'}
                    at = find(startsWith(in,[name{1} ' ~ ']));
                    changed = in; changed{at} = regexprep(in{at},'\(\w+,','(0,');
                    testCase.assertNotEqual(changed{at}, in{at});
                    localRefuse(testCase, changed, ['prior mean of ' name{1} ' as a number']);
                end
            end
        end

        function testRefusesProgramsItWasNotWrittenFor(testCase, Program)
            in = localReceived(testCase, Program, false);
            paired = localKind(Program);
            % A change in a part the stage replaces would otherwise be dropped silently.
            at = find(contains(in,'r_to[TO[n], 1]'),1);
            changed = in; changed{at} = strrep(changed{at},'r_to[TO[n], 1]','2 * r_to[TO[n], 1]');
            localRefuse(testCase, changed, 'predictor');
            localRefuse(testCase, localReplace(testCase, in, 'r_occ = (diag_pre_multiply(sd_occ, L_occ) * z_occ)'';', ...
                'r_occ = (diag_pre_multiply(sd_occ, L_occ) * z_occ)'' + 1;'), 'transformed parameters');
            % Prior statements of a kind it does not know.
            at = find(strcmp(in,'L_occ ~ lkj_corr_cholesky(1);'));
            extra = {'sd_occ[1] ~ normal(0, 1);','target += -sum(sd_occ);'};
            if ~paired, extra{end+1} = 'rho_e ~ normal(0, 0.5);'; end
            for k = 1:numel(extra)
                localRefuse(testCase, [in(1:at); extra(k); in(at+1:end)], extra{k});
            end
            localRefuse(testCase, localReplace(testCase, in, 'L_occ ~ lkj_corr_cholesky(1);', ...
                'L_occ ~ lkj_corr_cholesky(1); sd_occ ~ normal(0, 1);'), 'two statements on one line');
            if paired
                localRefuse(testCase, localReplace(testCase, in, 'rho_e ~ normal(0, 0.5);', ...
                    'rho_e ~ student_t(3, 0, 0.5);'), 'another prior of rho_e');
            else
                % The stage writes this density as a gamma density, so its text must be the known one.
                old = '    return log(nu) - log(mu) + chi_square_lpdf(y * nu / mu | nu);';
                localRefuse(testCase, localReplace(testCase, in, old, strrep(old,'+ chi','+ 2 * chi')), 'density');
                localRefuse(testCase, localReplace(testCase, in, '    if (y <= 0) {', '    if (y < 0) {'), 'density at zero');
                localRefuse(testCase, localReplace(testCase, in, '      return negative_infinity();', '      return 0;'), 'density below zero');
            end
            % Another likelihood statement, other outputs, another type.
            at = find(strcmp(in,'// likelihood including all constants'));
            changed = in; changed{at+2} = strrep(changed{at+2},'target +=','target += 0.5 *');
            localRefuse(testCase, changed, 'likelihood');
            at = find(strcmp(in,'generated quantities {')) - 1; %the closing brace of the model block
            testCase.assertEqual(in{at}, '}');
            localRefuse(testCase, [in(1:at-1); {'target += normal_lpdf(b[1] | 0, 1);'}; in(at:end)], 'statement after the likelihood');
            localRefuse(testCase, [in(1:end-1); {'real extra = 1;'}; in(end)], 'generated quantities');
            localRefuse(testCase, in', 'row cell');
            localRefuse(testCase, strjoin(in,newline), 'character vector');
            % A missing block, blocks in another order, text between two blocks.
            localRefuse(testCase, in(~strcmp(in,'transformed parameters {')), 'missing block');
            d = find(strcmp(in,'data {')); p = find(strcmp(in,'parameters {')); q = find(strcmp(in,'transformed parameters {'));
            localRefuse(testCase, in([1:d-1, p:q-1, d:p-1, q:end]), 'data block after the parameters block');
            localRefuse(testCase, in([d:end, 1:d-1]), 'functions block last');
            localRefuse(testCase, [in(1:d-1); {'// a remark'}; in(d:end)], 'text after the functions block');
            % Transformed data: none is known for analyses 10 and 18, one line for 15 and 16.
            localRefuse(testCase, [in(1:p-1); {'transformed data {'; 'real extra = 1;'; '}'}; in(p:end)], 'transformed data block');
            if any(strcmp(in,'transformed data {'))
                localRefuse(testCase, localReplace(testCase, in, 'matrix[NOBS, KDIM] Xdim = to_matrix(Xdim_vec, NOBS, KDIM);', ...
                    'matrix[NOBS, KDIM] Xdim = 2*to_matrix(Xdim_vec, NOBS, KDIM);'), 'another scale of the moderators');
            end
            % The stage's own output is not a received program.
            localRefuse(testCase, psyrat_gamma_trt_cellcoord(in), 'own output');
        end
    end
end

function [paired,perEvent,moderated,dynamic] = localKind(name)
%Paired scores, one dispersion per event, moderators common to both events (analysis
%18), moderators in one column per event (analyses 15 and 16).
moderated = strcmp(name,'gamma18_shared_shape');
paired    = moderated || contains(name,'copula');
perEvent  = moderated || endsWith(name,'fixnu');
dynamic   = startsWith(name,'dynrel_');
end

function lines = localReceived(testCase, name, threaded)
lines = localRead(testCase, {'fixtures','gamma_trt'}, name, threaded);
end

function lines = localRead(testCase, folder, name, threaded)
if threaded, name = [name '__threaded']; end
file = fullfile(testCase.projectRoot(),'tests',folder{:},[name '.stan']);
testCase.assertTrue(isfile(file), file);
lines = strsplit(fileread(file),newline,'CollapseDelimiters',false)';
if isempty(lines{end}), lines(end) = []; end
end

function part = localBetween(lines, first, last)
%Lines from FIRST through the line before LAST.
part = lines(find(strcmp(lines,first),1):find(strcmp(lines,last),1)-1);
end

function lines = localReplace(testCase, lines, old, new)
%Replace the one line that equals OLD.
at = find(strcmp(lines,old));
testCase.assertNumElements(at, 1, old);
lines{at} = new;
end

function localRefuse(testCase, changed, what)
%The stage must stop with its own error.
testCase.verifyError(@() psyrat_gamma_trt_cellcoord(changed), 'psyrat:gammaTrtCellCoord', what);
end

function [lines,numbers] = localOwnNumbers(testCase, lines, name)
%Give every prior number of a received program a value of its own. The four person
%SDs of the programs with one dispersion per event share one statement. In analyses
%15 and 16 the two prior means are data vectors, whose names count as numbers here.
own = {'b','-0.25, 1.5'; 'b_sigma','1e-05, 0.72'; 'b_nu','1e-05, 0.72'; 'to_vector(b_dim)','0,0.65'; ...
    'to_vector(b_nu_dim)','0,0.85'; 'sd_id','0.11'; 'sd_id[1]','0.11'; 'sd_id[2]','0.12'; ...
    'sd_id[3]','0.13'; 'sd_id[4]','0.14'; 'sd_trl','0.15'; 'sd_occ','0.16'; 'sd_tid','0.17'; ...
    'sd_oid','0.18'; 'sd_to','0.19'; 'rho_e','0.45'; 'L_occ','2.25'};
[~,~,~,dynamic] = localKind(name);
if dynamic
    own(strcmp(own(:,1),'b'),2) = {'mu_prior_center, 1.5'};
    own(strcmp(own(:,1),'b_sigma'),2) = {'log_sigma_prior_center, 0.72'};
    own = [own; {'b_dim','0, 0.65'; 'b_sigma_dim','0, 0.85'}];
    facets = {'id','trl','occ','tid','oid','to'};
    for k = 1:numel(facets) %the tail constants, 1.31 to 1.36
        old = ['target += -dot_self(square(sd_' facets{k} ' / 1)); // proper quartic SD tail'];
        lines = localReplace(testCase, lines, old, strrep(old,' / 1)',sprintf(' / 1.3%d)',k)));
    end
    own = [own; [repmat({'tail'},6,1), compose('1.3%d',(1:6)')]];
end
for k = 1:size(own,1)
    at = find(startsWith(lines,[own{k,1} ' ~ ']));
    if isempty(at), continue; end %not a parameter of this program
    testCase.assertNumElements(at, 1, own{k,1});
    if contains(own{k,2},',')
        lines{at} = regexprep(lines{at},'\(\S+,\s*\S+\);$',['(' own{k,2} ');']); %mean and SD
    else
        lines{at} = regexprep(lines{at},'[\d.]+\);$',[own{k,2} ');']); %the last number: scale or SD
    end
end
numbers = setdiff(unique(strtrim(split(strjoin(own(:,2)',','),','))),{'0'})';
end

function lines = localPlaces(name)
%Lines of the rewritten program NAME that hold a prior number, for the numbers of
%localOwnNumbers, in program order. The letters name the programs that contain a line:
%u unpaired with log residual SDs, n unpaired with log shapes, p paired with one
%dispersion per participant and event, f paired with one per event, m analysis 18,
%d analyses 15 and 16.
table = {
    'd' 'vector[2] mu_prior_center;  // data-derived prior center of each event log-mean intercept'
    'd' 'vector[2] log_sigma_prior_center;  // data-derived prior center of each event log residual-SD intercept'
    'd' 'slope_design[p][1,1:N_MOD] = 0.65*sqrt(NOCC)*x_person[p];'
    'd' 'slope_design[p][NOCC+1,(N_MOD+1):(2*N_MOD)] = 0.65*sqrt(NOCC)*x_person[p];'
    'd' 'vector[N_MOD+1] disp_prior_sd = append_row(0.72,rep_vector(0.85,N_MOD));'
    'd' 'vector[M+6+3*NSUB] found = effect_mode(y[e][at],place[at],sizes,origin[e],1,log_sigma_prior_center[e] - mu_prior_center[e]);'
    'd' 'matrix[NSUB,2*NOCC] center = append_col((cell_center[1]-mu_prior_center[1])*occasion_basis,(cell_center[2]-mu_prior_center[2])*occasion_basis);'
    'npfm' 'vector[M+6+3*NSUB] found = effect_mode(y[e][at],place[at],sizes,origin[e],0,0.5*(log(2) - 1e-05));'
    'u' 'vector[M+6+3*NSUB] found = effect_mode(y[e][at],place[at],sizes,origin[e],1,1e-05 - -0.25);'
    'unpfm' 'matrix[NSUB,2*NOCC] center = append_col((cell_center[1]--0.25)*occasion_basis,(cell_center[2]--0.25)*occasion_basis);'
    'm' 'slope_design[ID[n]][1,1:KDIM] = 0.65*sqrt(NOCC)*Xdim[n];'
    'm' 'slope_design[ID[n]][NOCC+1,(KDIM+1):(2*KDIM)] = 0.65*sqrt(NOCC)*Xdim[n];'
    'unpfmd' 'vector[2] sd_occ_scale = rep_vector(0.16, 2);'
    'unpfm' 'sd_id_scale[1] = fmin(0.11, 0.1*inv_sqrt(11*sum(count_po1)/NSUB));'
    'fm' 'sd_id_scale[2] = fmin(0.11, 0.1*inv_sqrt(11*sum(count_po2)/NSUB));'
    'unp' 'sd_id_scale[2] = fmin(0.12, 0.1*inv_sqrt(11*sum(count_po2)/NSUB));'
    'unpd' 'sd_id_scale[3] = fmin(0.13, 0.1); sd_id_scale[4] = fmin(0.14, 0.1);'
    'unpfm' 'sd_oid_scale = [fmin(0.18, 0.1*inv_sqrt(11*sum(count_po1)/cells1)), fmin(0.18, 0.1*inv_sqrt(11*sum(count_po2)/cells2))]'';'
    'unpfm' 'sd_trl_scale[e] = NTRL > 1 ? fmin(0.15, 0.1*inv_sqrt(mean(cr_trl[,e]))) : 0.15;'
    'd' 'sd_trl_scale[e] = NTRL > 1 ? facet_sd[2,e] : 0.15;'
    'unpfm' 'sd_tid_scale[e] = fmin(0.17, 0.1*inv_sqrt(mean(level_info[,2*e-1])));'
    'unpfm' 'sd_to_scale[e] = N_OT_GRID > 0 ? fmin(0.19, 0.1*inv_sqrt(mean(cr_to[,e]))) : 0.19;'
    'd' 'sd_to_scale[e] = N_OT_GRID > 0 ? facet_sd[4,e] : 0.19;'
    'unpfmd' 'matrix[2,2] S_mean = add_diag(S_T/NTRL+S_occ/NOCC,square(1.5));'
    'd' 'for (e in 1:2) level_total[e] = mu_prior_center[e]+population[(e-1)*NOCC+1]/sqrt(NOCC);'
    'd' 'mean_slope = 0.65*to_matrix(population[(2*NOCC+1):N_POP],N_MOD,2);'
    'd' 'cell_total1 = mu_prior_center[1]+cell[,1:NOCC]*occasion_basis'';'
    'd' 'cell_total2 = mu_prior_center[2]+cell[,(NOCC+1):(2*NOCC)]*occasion_basis'';'
    'd' 'vector[N_MOD+1] prior_mean = append_row(log_sigma_prior_center[j],rep_vector(0,N_MOD));'
    'unpfm' 'for (e in 1:2) level_total[e] = -0.25+population[(e-1)*NOCC+1]/sqrt(NOCC);'
    'm' 'b_dim = 0.65*to_matrix(population[(2*NOCC+1):N_POP],KDIM,2);'
    'unpfm' 'cell_total1 = -0.25+cell[,1:NOCC]*occasion_basis'';'
    'unpfm' 'cell_total2 = -0.25+cell[,(NOCC+1):(2*NOCC)]*occasion_basis'';'
    'm' 'to_vector(b_nu_dim) ~ normal(0,0.85);'
    'fm' 'b_nu ~ normal(1e-05, 0.72);'
    'm' 'sd_id ~ normal(0, 0.11);'
    'm' 'sd_trl ~ normal(0, 0.15);'
    'm' 'sd_occ ~ normal(0, 0.16);'
    'f' 'sd_id ~ student_t(3, 0, 0.11);'
    'unp' 'real total_info = inv_square(0.72)+sum(share);'
    'np' 'b_nu[j] = (inv_square(0.72)*1e-05+dot_product(share,estimate[,j]))/total_info+inv_sqrt(total_info)*w_disp_mean[j];'
    'np' 'coordinate_log_density += -0.5*square((b_nu[j]-1e-05)/0.72)-0.5*log(total_info);'
    'u' 'b_sigma[j] = (inv_square(0.72)*1e-05+dot_product(share,estimate[,j]))/total_info+inv_sqrt(total_info)*w_disp_mean[j];'
    'u' 'coordinate_log_density += -0.5*square((b_sigma[j]-1e-05)/0.72)-0.5*log(total_info);'
    'unpd' 'sd_id[1] ~ student_t(3, 0, 0.11);'
    'unpd' 'sd_id[2] ~ student_t(3, 0, 0.12);'
    'unpd' 'sd_id[3] ~ student_t(3, 0, 0.13);'
    'unpd' 'sd_id[4] ~ student_t(3, 0, 0.14);'
    'unpfd' 'sd_trl ~ student_t(3, 0, 0.15);'
    'd' 'sd_occ ~ normal(0, 0.16);'
    'unpf' 'sd_occ ~ student_t(3, 0, 0.16);'
    'unpfmd' 'L_occ ~ lkj_corr_cholesky(2.25);'
    'm' 'sd_tid ~ normal(0, 0.17);'
    'm' 'sd_oid ~ normal(0, 0.18);'
    'm' 'sd_to ~ normal(0, 0.19);'
    'unpfd' 'sd_tid ~ student_t(3, 0, 0.17);'
    'unpfd' 'sd_oid ~ student_t(3, 0, 0.18);'
    'unpfd' 'sd_to ~ student_t(3, 0, 0.19);'
    'd' 'target += -dot_self(square(sd_id / 1.31)); // proper quartic SD tail'
    'd' 'target += -dot_self(square(sd_trl / 1.32)); // proper quartic SD tail'
    'd' 'target += -dot_self(square(sd_occ / 1.33)); // proper quartic SD tail'
    'd' 'target += -dot_self(square(sd_tid / 1.34)); // proper quartic SD tail'
    'd' 'target += -dot_self(square(sd_oid / 1.35)); // proper quartic SD tail'
    'd' 'target += -dot_self(square(sd_to / 1.36)); // proper quartic SD tail'
    'pfm' 'rho_e ~ normal(0, 0.45);'
    'd' 'for (e in 1:2) b[e] = normal_rng(mu_prior_center[e],1.5);'
    'd' 'weight = mdivide_left_spd(add_diag(S_level,square(1.5)),level_total-b-level);'
    'd' 'b += square(1.5)*weight;'
    'unpfm' 'for (e in 1:2) b[e] = normal_rng(-0.25,1.5);'
    'unpfm' 'b += square(1.5)*mdivide_left_spd(add_diag(S_level,square(1.5)),level_total-b-level);'
    };
names = {'ic_gamma_ls_diff_trt','ic_gamma_diff_trt','ic_gamma_diff_trt_copula', ...
    'ic_gamma_diff_trt_copula_fixnu','gamma18_shared_shape','dynrel_gamma_ls_diff_trt_onefacet'};
letters = 'unpfmd';
lines = table(contains(table(:,1),letters(strcmp(names,name))),2);
end

function names = localNames(lines)
%Names declared at the top level of a block.
names = {}; depth = 0;
for k = 1:numel(lines)
    code = regexprep(lines{k},'//.*$','');
    if depth == 1
        token = regexp(code,['^\s*(?:real|vector|matrix|corr_matrix|cholesky_factor_corr)' ...
            '(?:<[^>]*>)?(?:\[[^\]]*\])?\s+(\w+)\s*[;=]'],'tokens','once');
        if ~isempty(token), names{end+1} = token{1}; end %#ok<AGROW>
    end
    depth = depth + nnz(code == '{') - nnz(code == '}');
end
end
