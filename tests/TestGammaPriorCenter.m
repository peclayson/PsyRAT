classdef TestGammaPriorCenter < PsyRATTestBase
    % The prior centers of the intercepts in the gamma designs whose programs hold
    % them as numbers (analyses 1 to 14, 17, 18, 25 to 27). By default each is the
    % log of the mean score of its own event in the fitted group, so G and D depend
    % neither on the unit of the scores nor on what else is in the file.
    % Every program is caught before it is compiled (PSYRAT_EMIT_MODEL_FILE); nothing
    % is fitted. tests/fixtures/gamma_trt/README.md names the check of the compiled
    % programs of analyses 10 and 18.

    properties (TestParameter)
        Design = struct( ...
            'analysis1',          {{}}, ...
            'analysis2',          {{'group'}}, ...
            'analysis3',          {{'event'}}, ...
            'analysis4',          {{'group','event'}}, ...
            'analysis5',          {{'time'}}, ...
            'analysis6',          {{'sserrvar',2}}, ...
            'analysis7',          {{'event','diffest',2}}, ...
            'analysis7logshape',  {{'event','diffest',2,'gammascale',1}}, ...
            'analysis7common',    {{'event','diffest',2,'diffrescor',2,'diffwpcov',2,'dispersion',2}}, ...
            'analysis7paired',    {{'event','diffest',2,'diffrescor',2,'diffwpcov',2,'dispersion',1}}, ...
            'analysis8',          {{'event','diffest',2,'sserrvar',2}}, ...
            'analysis8paired',    {{'event','diffest',2,'sserrvar',2,'diffrescor',2,'diffwpcov',2}}, ...
            'analysis9',          {{'event4','diffest',3,'dodmap',{'E1','E2','E3','E4'}}}, ...
            'analysis10',         {{'event','time','diffest',2}}, ...
            'analysis10logshape', {{'event','time','diffest',2,'gammascale',1}}, ...
            'analysis10common',   {{'event','time','diffest',2,'diffrescor',2,'diffwpcov',2,'dispersion',2}}, ...
            'analysis10paired',   {{'event','time','diffest',2,'diffrescor',2,'diffwpcov',2,'dispersion',1}}, ...
            'analysis11',         {{'dim1','dynrel',2}}, ...
            'analysis12',         {{'event','dim1','diffest',2,'dynrel',2}}, ...
            'analysis13',         {{'event','dim1','diffest',2,'dynrel',2,'sserrvar',2}}, ...
            'analysis14',         {{'time','dim1','dynrel',2}}, ...
            'analysis17',         {{'event','dim1','diffest',2,'diffrescor',2,'diffwpcov',2,'dynrel',2,'dispersion',2}}, ...
            'analysis18',         {{'event','time','dim1','diffest',2,'diffrescor',2,'diffwpcov',2,'dynrel',2,'dispersion',2}}, ...
            'analysis25',         {{'time','sserrvar',2}}, ...
            'analysis26',         {{'dim1','dynrel',2,'sserrvar',2}}, ...
            'analysis27',         {{'time','dim1','dynrel',2,'sserrvar',2}});
        % The four two-facet difference programs that sample cell totals, and the text they are made from
        Cell = struct( ...
            'separate', {{'ic_gamma_ls_diff_trt', {'event','time','diffest',2}}}, ...
            'logshape', {{'ic_gamma_diff_trt', {'event','time','diffest',2,'gammascale',1}}}, ...
            'common',   {{'ic_gamma_diff_trt_copula_fixnu', {'event','time','diffest',2,'diffrescor',2,'diffwpcov',2,'dispersion',2}}}, ...
            'paired',   {{'ic_gamma_diff_trt_copula', {'event','time','diffest',2,'diffrescor',2,'diffwpcov',2,'dispersion',1}}}, ...
            'dynamic',  {{'gamma18_shared_shape', {'event','time','dim1','diffest',2,'diffrescor',2,'diffwpcov',2,'dynrel',2,'dispersion',2}}});
        % The functions that make the variance components of events from the same trials
        Paired = struct('analysis7common','diff_copula_fixnu', 'analysis7paired','diff_copula', ...
            'analysis10common','diff_trt_copula_fixnu', 'analysis10paired','diff_trt_copula');
    end

    methods (Test)
        function testEachInterceptHasTheMeanOfItsOwnScores(testCase, Design)
            [text, T] = localEmit(testCase, Design, 1);
            [mu, sigma] = localCenters(text);
            expected = localExpected(Design, T);
            testCase.verifyEqual(mu, expected, 'AbsTol', 1e-5);
            if ~isempty(sigma), testCase.verifyEqual(sigma, expected + 0.5*log(2/18), 'AbsTol', 1e-5); end
            % Scores times ten: the same program with other centers.
            [ten, T10] = localEmit(testCase, Design, 10);
            testCase.verifyEqual(localCenters(ten), expected + log(10), 'AbsTol', 1e-5);
            testCase.verifyEqual(localExpected(Design, T10), expected + log(10), 'AbsTol', 1e-12);
            testCase.verifyEqual(localMask(ten), localMask(text));
            % A second group whose scores are twice as large has a program of its own and
            % leaves this one alone. In analyses 1 to 4 it is an intercept of this program.
            if any(~ismember(Design(cellfun(@ischar, Design)), {'group','event'}))
                testCase.verifyEqual(localEmit(testCase, [{'group'} Design], 1), text);
            end
        end

        function testAnotherEventDoesNotMatter(testCase)
            % Analysis 5 fits a program per event. The first is that of the event alone.
            text = localEmit(testCase, {'event','time'}, 1);
            testCase.verifyEqual(text, localEmit(testCase, {'time'}, 1));
            testCase.verifyEqual(localCenters(text), log(mean(localTable({'time'}).meas)), 'AbsTol', 1e-5);
        end

        function testTrialsWithoutAPartner(testCase)
            % Analysis 10 with events from the same trials is fitted to pairs. Trials of one
            % event without a partner stop the run, so they cannot move its center.
            design = {'event','time','diffest',2,'diffrescor',2,'diffwpcov',2,'dispersion',2};
            T = localTable(design);
            more = T(strcmp(T.event, 'E2'),:); more.meas = 5*more.meas;
            testCase.verifyError(@() localRun(design, [T; more]), 'diffrescor:unpaired');
            % With separate trials every score is fitted, and every score counts.
            separate = localEmit(testCase, design(1:4), 1, [T; more]);
            testCase.verifyEqual(localCenters(separate), localExpected(design, [T; more]), 'AbsTol', 1e-5);
        end

        function testCellProgramsAreMadeFromTheKnownText(testCase, Cell)
            % The program of a run is the stage applied to the received program with the
            % centers of the two events, which is what the compiled checks look at. Each
            % place names the center of its own event.
            [text, T] = localEmit(testCase, Cell{2}, 1);
            c = compose('%g', localExpected(Cell{2}, T)); s = compose('%g', localExpected(Cell{2}, T) + 0.5*log(2/18));
            source = strsplit(strtrim(fileread(fullfile(testCase.projectRoot(), 'tests', 'fixtures', 'gamma_trt', [Cell{1} '.stan']))), newline)';
            testCase.assertEqual(nnz(strcmp(source, 'b ~ normal(1.70475, 0.5);')), 1);
            source = strrep(source, 'b ~ normal(1.70475, 0.5);', sprintf('b ~ normal([%s, %s]'', 0.5);', c{:}));
            source = strrep(source, 'b_sigma ~ normal(0.606136, 0.5);', sprintf('b_sigma ~ normal([%s, %s]'', 0.5);', s{:}));
            testCase.verifyEqual(strtrim(text), strtrim(strjoin(psyrat_gamma_trt_cellcoord(source), newline)));
            for place = {['(cell_center[1]-' c{1} ')*'], ['(cell_center[2]-' c{2} ')*'], ['cell_total1 = ' c{1} '+cell['], ...
                    ['cell_total2 = ' c{2} '+cell['], sprintf('level_total[e] = [%s, %s][e]+', c{:}), sprintf('b[e] = normal_rng([%s, %s][e],0.5)', c{:})}
                testCase.verifyEqual(count(text, place{1}), 1, place{1});
            end
            if strcmp(Cell{1}, 'ic_gamma_ls_diff_trt')
                for place = {sprintf('square((b_sigma[j]-[%s, %s][j])/0.5)', s{:}), sprintf('[%s, %s][e] - [%s, %s][e]', s{:}, c{:})}
                    testCase.verifyEqual(count(text, place{1}), 1, place{1});
                end
            end
            testCase.verifyFalse(contains(text, '1.70475') || contains(text, '0.606136'));
        end

        function testTheRule(testCase)
            p = psyrat_default_priors; testCase.verifyEmpty(p.gamma.mu_center); testCase.verifyEmpty(p.gamma.sigma_center);
            REL = struct('family', 'gamma', 'priors', p);
            y = [2; 4; NaN; 60; 20]; e = {'Go';'Go';'Go';'GoLate';'GoLate'};
            [q, REL] = psyrat_gamma_prior_centers(p, REL, y, e, {'Go','GoLate'}, 'G1');
            testCase.verifyEqual(q.gamma.mu_center, str2double(compose('%g', log([3 40]))));
            testCase.verifyEqual(q.gamma.sigma_center, str2double(compose('%g', log([3 40]) + 0.5*(log(2) - p.gamma.nu_center))));
            % What was asked for stays, so that the next group and a replay take their own scores.
            testCase.verifyEqual(REL.priors, p);
            [q, REL] = psyrat_gamma_prior_centers(q, REL, 7*y, [], {}, 'G2');
            testCase.verifyEqual(q.gamma.mu_center, log(7*86/4), 'AbsTol', 1e-5);
            testCase.verifyEqual({REL.gamma_prior_centers.fit}, {'G1','G2'});
            testCase.verifyEqual(REL.gamma_prior_centers(1).names, {'Go','GoLate'});
            testCase.verifyEqual(exp(REL.gamma_prior_centers(1).mu), [3 40], 'RelTol', 1e-5);
            % An event without a score in the group: all scores of the group.
            q = psyrat_gamma_prior_centers(p, struct('family','gamma','priors',p), y, e, {'Go','c'});
            testCase.verifyEqual(q.gamma.mu_center, log([3 86/4]), 'AbsTol', 1e-5);
            % Numbers that the user set serve every event. The SD center follows the mean center.
            p.gamma.mu_center = log(9); p.gamma.nu_center = 2;
            q = psyrat_gamma_prior_centers(p, struct('family','gamma','priors',p), y, e, {'Go','GoLate'});
            testCase.verifyEqual(q.gamma.mu_center, log([9 9]), 'AbsTol', 1e-5);
            testCase.verifyEqual(q.gamma.sigma_center, log([9 9]) + 0.5*(log(2) - 2), 'AbsTol', 1e-5);
            p.gamma.mu_center = []; p.gamma.sigma_center = -1;
            q = psyrat_gamma_prior_centers(p, struct('family','gamma','priors',p), y, e, {'Go','GoLate'});
            testCase.verifyEqual(q.gamma.mu_center, log([3 40]), 'AbsTol', 1e-5);
            testCase.verifyEqual(q.gamma.sigma_center, [-1 -1]);
            % Another family is left alone.
            [q, REL] = psyrat_gamma_prior_centers(p, struct('family','gaussian','priors',p), y, e, {'Go','GoLate'});
            testCase.verifyEqual(q, p); testCase.verifyFalse(isfield(REL, 'gamma_prior_centers'));
            % One number for each event is not an option: the error names the field.
            for field = {'mu_center','sigma_center'}
                for value = {log([4 12]), NaN}
                    p = psyrat_default_priors; p.gamma.(field{1}) = value{1};
                    call = @() psyrat_gamma_prior_centers(p, struct('family','gamma','priors',p), y, e, {'Go','GoLate'});
                    testCase.verifyError(call, 'psyrat:gammaPriorCenter');
                    try, call(); catch err, testCase.verifySubstring(err.message, ['priors.gamma.' field{1}]); end
                end
            end
        end

        function testTheUnitDoesNotMatterAfterTheFit(testCase, Paired)
            % With events from the same trials the components come from simulated scores, and
            % the residual variances have a lower limit. The limit must follow the unit: a
            % score in volts squared is 1e-12 of the score in microvolts squared.
            extract = localExtractor(testCase, ['psyrat_gamma_extract_' Paired]);
            draws = localDraws(endsWith(Paired, 'fixnu')); one = extract(PsyRATFakeStanFit(draws));
            draws.b = draws.b + log(1e-12); tiny = extract(PsyRATFakeStanFit(draws));
            for f = {'id_varcov','trl_varcov','err_varcov','occ_varcov','oid_varcov'}
                if isfield(one, f{1}), testCase.verifyEqual(tiny.(f{1})*1e24, one.(f{1}), 'RelTol', 1e-9, f{1}); end
            end
            testCase.verifyEqual(tiny.rescor, one.rescor, 'AbsTol', 1e-9);
            testCase.verifyEqual(tiny.b_sigma - log(1e-12), one.b_sigma, 'AbsTol', 1e-9);
        end

        function testEveryCallReturnsTheRecord(testCase)
            % The emit hook stops a run before its result exists. That every result holds
            % the centers and the unchanged priors is therefore checked at the calls.
            source = strsplit(fileread(fullfile(testCase.projectRoot(), 'subroutines', 'estimation', 'psyrat_computevarcomp.m')), newline);
            calls = strtrim(source(contains(source, 'psyrat_gamma_prior_centers(')));
            testCase.verifyNumElements(calls, 18);
            testCase.verifyTrue(all(startsWith(calls, '[priors,REL] = psyrat_gamma_prior_centers(priors,REL,')));
            args = regexprep(calls, {'^\[priors,REL\] = psyrat_gamma_prior_centers\(priors,REL,', '\);$'}, '');
            one = 'darray.data{i}.meas,[],{},darray.names{i}'; pair = 'darray.data{i}.meas,darray.data{i}.event,REL.diff_names,darray.names{i}';
            only = '[pairdata.meas1;pairdata.meas2],repelem(REL.diff_names(:),numel(pairdata.meas1)),REL.diff_names,darray.names{i}'; %analysis 10, pairs
            testCase.verifyEqual(args, {'datatable.meas', 'datatable.meas,datatable.group,groupnames', 'datatable.meas,datatable.event,eventnames', ...
                'eventarray.data{j}.meas,eventarray.data{j}.group,groupnames,eventnames(j)', one, one, one, pair, ...
                'darray.data{i}.meas,darray.data{i}.event,eventnames,darray.names{i}', only, pair, one, pair, pair, one, pair, pair, ...
                'warray.meas,warray.event,REL.diff_names,darray.names{i}'});
        end

        function testTheDefaultSurvivesTheRunConfiguration(testCase)
            % A stored configuration holds [] for a center that was taken from the
            % scores, and is still recognized as the default when it is read back.
            stored = jsondecode(jsonencode(struct('priors', psyrat_default_priors)));
            testCase.verifyEqual(stored.priors, psyrat_default_priors);
            warp = fileread(fullfile(testCase.projectRoot(), 'subroutines', 'estimation', 'psyrat_computevarcompwarp.m'));
            testCase.verifyEqual(regexp(warp, 'proc\.priors[\w.]*\s*=[^=][^\n\r]*', 'match'), {'proc.priors = REL.priors;'});
        end

        function testNumbersSetByTheUserAreKept(testCase)
            fixed = {'priors', struct('gamma', struct('mu_center', log(5.5), 'sigma_center', log(5.5) + 0.5*log(2/18)))};
            for d = {{'event','time','diffest',2}, {'time'}, {'event'}, {'event','diffest',2}}
                text = localEmit(testCase, [d{1} fixed], 1);
                testCase.verifyEqual(unique(localCenters(text)), 1.70475);
                testCase.verifyEqual(localEmit(testCase, [d{1} fixed], 10), text);
            end
            % Another prior changed by the user leaves the centers to the scores.
            [text, T] = localEmit(testCase, {'time','priors',struct('gamma', struct('sig_trl', 0.7))}, 1);
            testCase.verifyEqual(localCenters(text), log(mean(T.meas)), 'AbsTol', 1e-5);
        end

        function testMeansOfAnalysis18AreShown(testCase)
            % The means of analysis 18 are shown for programs that the function knows.
            % It has to know them with any centers, and with nothing else changed.
            design = {'event','time','dim1','diffest',2,'diffrescor',2,'diffwpcov',2,'dynrel',2,'dispersion',2};
            known = @(text) psyrat_gamma18_mean_scope(struct('stan_in', {{text}}), 1);
            [text, T] = localEmit(testCase, design, 1); c = compose('%g', localExpected(design, T));
            testCase.verifyTrue(known(text));
            testCase.verifyTrue(known(localEmit(testCase, [design {'priors', struct('gamma', struct('mu_center', -2.5))}], 1)));
            for k = {['cell_total2 = ' c{2}], ['cell_total2 = ' c{1}]; ['cell_center[1]-' c{1}], 'cell_center[1]-1'; ...
                    ['cell_center[1]-' c{1}], 'cell_center[1]-1.70475'; ['cell_total2 = ' c{2}], 'cell_total2 = 1.70475'; ... %the reference number itself
                    sprintf('level_total[e] = [%s, %s]', c{:}), sprintf('level_total[e] = [%s, %s]', c{[2 1]}); '0.5*log(total_info)', '0.4*log(total_info)'}'
                testCase.verifyEqual(known(strrep(text, k{:})), ~contains(text, k{1}), k{2});
            end
            old = fileread(fullfile(testCase.projectRoot(), 'tests', 'fixtures', 'gamma_trt', 'gamma18_shared_shape.stan'));
            testCase.verifyTrue(known(old));
            testCase.verifyTrue(known(strrep(old, 'b ~ normal(1.70475, 0.5);', 'b ~ normal([0.3, 4.1]'', 0.5);')));
            testCase.verifyFalse(known(strrep(old, 'b ~ normal(1.70475, 0.5);', 'b ~ normal([0.3, 4.1]'', 0.6);')));
            testCase.verifyFalse(known(strrep(old, 'b ~ normal(1.70475, 0.5);', 'b ~ normal(square(10*sd_occ[1]), 0.5);')));
        end

        function testProvenanceNamesTheCenters(testCase)
            p = psyrat_default_priors;
            rel = struct('analysis', 'trt_diff', 'family', 'gamma', 'engine', 'cmdstan', 'seed', 1, 'priors', p, 'out', struct());
            row = @(fit, names, scores) struct('fit', fit, 'names', {names}, 'mu', log(scores), 'log_sigma', log(scores) - 1.1);
            lines = @(rel) strjoin(psyrat_provenance_lines(struct('rel', rel)), newline);
            rel.gamma_prior_centers = [row('G1', {'Few','Many'}, [4.7 17.3]); row('G2', {'Few','Many'}, [5.1 20])];
            testCase.verifySubstring(lines(rel), 'Priors: PsyRAT defaults');
            testCase.verifySubstring(lines(rel), ['Prior center of the mean score, taken from the scores: ' ...
                'G1 Few 4.7; G1 Many 17.3; G2 Few 5.1; G2 Many 20.']);
            rel.gamma_prior_centers = row('none', {'1'}, 53);
            testCase.verifySubstring(lines(rel), 'Prior center of the mean score, taken from the scores: 53.');
            rel.gamma_prior_centers = row('G1_;_Few', {'1'}, 53);
            testCase.verifySubstring(lines(rel), 'taken from the scores: G1 Few 53.');
            set = rel; set.priors.gamma.mu_center = log(53);
            testCase.verifySubstring(lines(set), 'Priors: custom');
            testCase.verifySubstring(lines(set), 'Prior center of the mean score, set for this run: 53.');
            % A result of an earlier version: its default was the fixed center.
            old = rmfield(rel, 'gamma_prior_centers');
            old.priors.gamma.mu_center = log(5.5); old.priors.gamma.sigma_center = log(5.5) + 0.5*log(2/18);
            testCase.verifySubstring(lines(old), ['Priors: PsyRAT defaults before version 0.1.2-beta ' ...
                '(prior center of the mean score fixed at 5.5)']);
            for name = {'ic','trt','ic_sserrvar','ic_diff','ic_diff_sserrvar','ic_dodiff','trt_diff','ic_dynrel', ...
                    'ic_diff_dynrel','ic_diff_dynrel_sserrvar','ic_dynrel_trt','trt_sserrvar', ...
                    'ic_dynrel_sserrvar','ic_dynrel_sserrvar_trt'}
                every = old; every.analysis = name{1};
                testCase.verifySubstring(lines(every), 'PsyRAT defaults before version 0.1.2-beta', name{1});
            end
            other = old; other.priors.gamma.sig_trl = 0.7;
            testCase.verifySubstring(lines(other), 'Priors: custom');
            % The same numbers were stored with models that did not read them.
            for name = {'ic_diff_dynrel_sserrvar_rescor','ic_diff_dynrel_sserrvar_trt_rho','ic_dodiff_dynrel_sserrvar_trt'}
                old.analysis = name{1};
                testCase.verifyTrue(any(strcmp(psyrat_provenance_lines(struct('rel', old)), 'Priors: PsyRAT defaults')), name{1});
            end
            old.analysis = 'trt'; old.family = 'gaussian';
            testCase.verifyTrue(any(strcmp(psyrat_provenance_lines(struct('rel', old)), 'Priors: PsyRAT defaults')));
        end

        function testNoticeForAnalyses14And25HoldsForOldResultsToo(testCase)
            % The notice is one fixed text. It also stands beside results of earlier versions,
            % whose prior center was 5.5 for scores of any size. So it either reports what was
            % seen in simulated data and calls that no bound, or it names the condition.
            R = psyrat_gamma_twofacet_restriction;
            for name = {'header','screen','figure'}
                text = R.(name{1});
                observed = contains(text, 'no bound') && contains(text, 'simulated data set') && ~contains(text, 'stay within');
                conditional = contains(text, 'near the prior center') && ...
                    ~isempty(regexp(text, 'earlier versions.*5\.5|5\.5 in earlier versions', 'once'));
                testCase.verifyTrue(observed || conditional, name{1});
            end
        end
    end
end

function handle = localExtractor(testCase, name)
% The local function NAME of the engine, with the functions it calls, as a file of its own.
file = fullfile(testCase.projectRoot(), 'subroutines', 'estimation', 'psyrat_computevarcomp.m');
lines = strsplit(fileread(file), newline)'; starts = [find(startsWith(lines, 'function ')); numel(lines)+1]; text = {};
for f = {name, 'psyrat_vc_onefacet', 'psyrat_vc_twofacet', 'psyrat_chol_lower', 'localPinComp', 'localCov2Chol', 'local_gamma_diff_trt_varcov'}
    at = find(contains(lines(starts(1:end-1)), [' ' f{1} '('])); testCase.assertNumElements(at, 1, f{1});
    text = [text; lines(starts(at):starts(at+1)-1)]; %#ok<AGROW>
end
folder = tempname; mkdir(folder); testCase.addTeardown(@() rmdir(folder, 's'));
writelines(string(text), fullfile(folder, [name '.m'])); addpath(folder); testCase.addTeardown(@() rmpath(folder));
handle = str2func(name);
end

function d = localDraws(common)
% Twenty made-up draws around ordinary values, in the shapes of the programs.
s = RandStream('twister', 'Seed', 7); n = 20; p = 4 - 2*common; near = @(v) v.*exp(.1*s.randn(n, numel(v)));
d = struct('b', log(near([4 7])), 'b_nu', log(near([10 18])), 'rho_e', .4*near(1), ...
    'sd_id', near(.3*ones(1,p)), 'sd_trl', near([.2 .15]), 'sd_occ', near([.2 .2]), 'sd_tid', near([.1 .15]), ...
    'sd_oid', near([.2 .1]), 'sd_to', near([.1 .1]), 'cor_t', .3*near(1), 'cor_o', -.2*near(1), ...
    'cor_pt', .2*near(1), 'cor_po', .4*near(1), 'cor_ot', .1*near(1));
d.cor_id = repmat(reshape(.3 + .7*eye(p), [1 p p]), n, 1); d.cor_trl = repmat(reshape(.2 + .8*eye(2), [1 2 2]), n, 1);
end

function [text, T] = localEmit(testCase, design, unit, T)
% The first program of a run, caught before it is compiled.
if nargin < 4, T = localTable(design); end
T.meas = unit*T.meas;
file = [tempname '.stan']; setenv('PSYRAT_EMIT_MODEL_FILE', file);
done = onCleanup(@() setenv('PSYRAT_EMIT_MODEL_FILE', '')); %#ok<NASGU>
testCase.verifyError(@() localRun(design, T), 'PsyRAT:emitModelOnly');
text = fileread(file); delete(file);
end

function expected = localExpected(design, T)
% The rule, from the table: one center for each event of a joint program, for each
% event or group of analyses 2 to 4, and one for the first fitted program otherwise.
has = @(n) any(cellfun(@(x) ischar(x) && strcmp(x, n), design));
by = 'none';
if has('diffest') || (has('event') && ~has('group') && ~has('time')), by = 'event'; elseif has('group') && ~has('time'), by = 'group'; end
if has('event') && strcmp(by, 'group'), T = T(strcmp(T.event, 'E1'),:); end %analysis 4 fits event by event
if has('group') && strcmp(by, 'event'), T = T(strcmp(T.group, 'G1'),:); end %a joint program per group
if strcmp(by, 'none'), expected = log(mean(T.meas)); else, expected = log(splitapply(@mean, T.meas, findgroups(T.(by))))'; end
end

function [mu, sigma] = localCenters(text)
% The centers as the program holds them, one per intercept.
number = @(t) cellfun(@(x) str2double(regexp(x{1}, '-?[\d.]+(?:e[-+]?\d+)?', 'match')), t, 'UniformOutput', false);
find = @(pattern) cell2mat(number(regexp(text, pattern, 'tokens', 'lineanchors', 'dotexceptnewline')));
mu = [find('^\s*Intercept_[EG]\d+ ~ normal\((.+), 0\.5\);$'), find('normal_lpdf\(Intercept \| (.+), 0\.5\)'), ...
    find('^\s*b ~ normal\((.+), 0\.5\);$'), find('b\[e\] = normal_rng\((.+?)(?:\[e\])?,0\.5\);$')];
sigma = [find('normal_lpdf\(Intercept_sigma \| (.+), 0\.5\)'), find('^\s*b_sigma ~ normal\((.+), 0\.5\);$'), ...
    find('b_sigma\[j\] = \(inv_square\(0\.5\)\*(.+?)(?:\[j\])?\+dot_product')];
end

function text = localMask(text)
% The program with a name in place of every center.
[mu, sigma] = localCenters(text);
for c = [mu sigma; 1:numel(mu), 10+(1:numel(sigma))], text = strrep(text, sprintf('%g', c(1)), sprintf('CENTER%d', c(2))); end
end

function localRun(design, T)
flags = design(~cellfun(@(x) ischar(x) && any(strcmp(x, {'group','event','event4','time','dim1'})), design));
psyrat_computevarcomp('data', T, 'chains', 1, 'warmup', 1, 'sampling', 1, 'seed', 12345, 'showgui', 0, 'verbose', 1, 'family', 'gamma', flags{:});
end

function T = localTable(design)
% 6 participants and 5 trials, with 2 groups, 2 or 4 events, 2 occasions and a
% moderator where the design has them. The mean scores of the events and of the
% groups differ by factors of 2 to 40.
has = @(n) any(cellfun(@(x) ischar(x) && strcmp(x, n), design));
E = 1 + has('event') + 3*has('event4'); O = 1 + has('time'); size_e = [1 3 0.2 8]; size_g = [1 2];
gr = {}; id = {}; ev = {}; tm = {}; y = []; z = [];
for g = 1:1 + has('group')
    for p = 1:6
        for e = 1:E
            for o = 1:O
                for t = 1:5
                    gr{end+1,1} = sprintf('G%d', g); id{end+1,1} = sprintf('g%ds%d', g, p); ev{end+1,1} = sprintf('E%d', e); tm{end+1,1} = sprintf('T%d', o); %#ok<AGROW>
                    y(end+1,1) = size_g(g)*size_e(e)*(3 + 0.4*p + 0.2*o + 0.13*t); z(end+1,1) = p - 3.5; %#ok<AGROW>
                end
            end
        end
    end
end
T = table(id, y, 'VariableNames', {'id','meas'});
if has('group'), T.group = gr; end
if E > 1, T.event = ev; end
if has('time'), T.time = tm; end
if has('dim1'), T.dim1 = z; end
end
