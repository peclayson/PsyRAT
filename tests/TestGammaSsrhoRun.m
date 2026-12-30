classdef TestGammaSsrhoRun < PsyRATTestBase
    % Gamma design 21 through the public entry point: psyrat_run from a
    % file, save, reopen, summarize, report. No sampling.
    %
    % WHAT IS PINNED
    %   1. A request with the public options of the design reaches Gamma
    %      analysis 21. Its result is saved, can be reopened, and is
    %      summarized and reported from the reopened file with every
    %      participant under their own label.
    %   2. A run whose stages fail raises the batch-mode error with the
    %      reason of the stage rule and saves no result file.
    %   3. Requests outside the supported scope, and an input whose two
    %      events cannot be paired, are refused through the public entry
    %      point before any fit and write no result file.
    %
    % HOW IT RUNS WITHOUT SAMPLING
    % PsyRATGammaSsrhoStanStub replaces MatlabStan's stan(). Its chain files
    % are stand-ins (data-generating values plus jitter, not a posterior
    % sample). It also replaces the CmdStan version lookup and the two checks
    % that allow only the pinned CmdStan and the bundled stan();
    % TestGammaSsrhoEngine verifies that each check refuses the stand-in.
    % Everything else is the real code path of psyrat_run: the file reader,
    % the option checks, the wrapper, the engine, the orchestrator and its
    % stages, the save. No number in these tests says anything about the
    % method.
    %
    % SPDX-License-Identifier: GPL-3.0-or-later

    methods (Test)

        function testACompleteRunIsSavedReopenedAndReported(t)
            prob = PsyRATGammaSsrhoStanStub.install(t, localProblem());
            [file, folder] = localInput(t, prob);
            name = 'g21run.psyrat';
            args = [{'file', file}, localDesign(), {'chains', 3, 'warmup', 100, 'sampling', 200, ...
                'seed', 4242, 'savepath', folder, 'savename', name}];
            [~, returned] = evalc('psyrat_run(args{:})');
            t.assertNumElements(PsyRATGammaSsrhoStanStub.calls(), 1);
            t.assertTrue(isfile(fullfile(folder, name)), 'the result file was saved');

            % Everything below is read from the reopened file.
            S = load(fullfile(folder, name), '-mat');
            t.assertTrue(isfield(S, 'psyrat_data'));
            REL = S.psyrat_data.rel;
            t.verifyEqual(REL.analysis, 'ic_diff_dynrel_sserrvar_rho');
            t.verifyEqual(REL.family, 'gamma');
            t.verifyEqual(REL.out.ssrho{1}.status, 'complete');
            t.verifyEqual(REL.out.ssrho{1}.status, returned.rel.out.ssrho{1}.status);
            t.verifyEqual(REL.out.ssinfo{1}.id, prob.labels);
            t.verifyEqual(REL.diff_names(:)', {'error', 'correct'});

            % The summary of the reopened result: one row per participant,
            % under the participant's own label and moderator value.
            summ = psyrat_dynrel_summary(REL);
            T = summ.strata.ssrel_table;
            t.verifyEqual(T.id, prob.labels);
            t.verifyTrue(all(isfinite(T.gen_pt)) && all(isfinite(T.dep_pt)));
            z = (prob.raw - mean(prob.raw)) / std(prob.raw);
            t.verifyEqual(T.z1, z, 'AbsTol', 1e-12);

            % The report of the reopened file names every participant and
            % carries the disclosure lines of the design.
            out = t.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
            evalc('psyrat_report(S.psyrat_data, ''outdir'', out, ''format'', ''csv'')');
            listing = dir(fullfile(out, '**', '*'));
            listing = listing(~[listing.isdir]);
            text = '';
            for k = 1:numel(listing)
                text = [text fileread(fullfile(listing(k).folder, listing(k).name))]; %#ok<AGROW>
            end
            for p = 1:numel(prob.labels)
                t.verifySubstring(text, prob.labels{p});
            end
            t.verifySubstring(text, 'Gamma analysis 21');
            t.verifySubstring(text, 'Not reported for this design: a reliability curve over the moderator');

            % The provenance header of the reopened file states the frozen
            % specification and that this run is outside the evaluated
            % configuration.
            lines = strjoin(psyrat_provenance_lines(S.psyrat_data)', newline);
            t.verifySubstring(lines, 'gamma21-freeze-v1');
            t.verifySubstring(lines, 'Evaluated configuration: not matched');

            % The run-configuration sidecar is written beside the result.
            t.verifyTrue(isfile(fullfile(folder, 'g21run_runconfig.json')));
            t.verifyFalse(isfolder(fullfile(folder,'.g21run_g21.lock')));
            t.verifyEmpty(dir(fullfile(folder,'psyrat_stan_*')));
        end

        function testFailedStagesRaiseTheBatchErrorAndSaveNothing(t)
            prob = PsyRATGammaSsrhoStanStub.install(t, localProblem(), ...
                {struct('divergent', true), struct('divergent', true)});
            [file, folder] = localInput(t, prob);
            args = [{'file', file}, localDesign(), {'chains', 3, 'warmup', 100, 'sampling', 200, ...
                'seed', 4242, 'savepath', folder, 'savename', 'failed.psyrat'}];
            ME = localCaught(args);
            t.assertNotEmpty(ME, 'a run without a result raises in batch mode');
            t.verifyEqual(ME.identifier, 'psyrat:modelDidNotConverge', ME.message);
            t.verifySubstring(ME.message, 'Gamma analysis 21');
            t.verifySubstring(ME.message, 'divergences');
            t.assertNumElements(PsyRATGammaSsrhoStanStub.calls(), 2, 'one fit and its single retry');
            t.verifyFalse(isfile(fullfile(folder, 'failed.psyrat')), 'nothing is saved');
            t.verifyFalse(isfolder(fullfile(folder,'.failed_g21.lock')));
            t.verifyEmpty(dir(fullfile(folder,'psyrat_stan_*')));
        end

        function testBusyStemRefusesBeforeFitAndPreservesExistingFiles(t)
            prob = PsyRATGammaSsrhoStanStub.install(t,localProblem());
            [file,folder] = localInput(t,prob);
            lock = fullfile(folder,'.shared_g21.lock');
            mkdir(lock);
            result = fullfile(folder,'shared.psyrat');
            sidecar = fullfile(folder,'shared_runconfig.json');
            writelines('older result',result);
            writelines('older sidecar',sidecar);
            resultBefore = localBytes(result);
            sidecarBefore = localBytes(sidecar);
            args = [{'file',file},localDesign(),{'chains',3,'warmup',100,'sampling',200, ...
                'seed',4242,'savepath',folder,'savename','shared.mat'}];
            t.verifyError(@() psyrat_run(args{:}),'psyrat_gamma_ssrho:outputBusy');
            t.verifyTrue(isfolder(lock));
            t.verifyEqual(localBytes(result),resultBefore);
            t.verifyEqual(localBytes(sidecar),sidecarBefore);
            t.verifyEmpty(PsyRATGammaSsrhoStanStub.calls());
            t.verifyEmpty(dir(fullfile(folder,'psyrat_stan_*')));
        end

        function testResultCannotUseSidecarNameOrAnOutputPath(t)
            prob = PsyRATGammaSsrhoStanStub.install(t,localProblem());
            [file,folder] = localInput(t,prob);
            mkdir(fullfile(folder,'.demo_g21.lock'));
            sidecar = fullfile(folder,'demo_runconfig.json');
            writelines('configuration of the first client',sidecar);
            original = localBytes(sidecar);
            args = [{'file',file},localDesign(),{'chains',3,'warmup',100,'sampling',200, ...
                'seed',4242,'savepath',folder}];
            for name = {'demo_runconfig.json','DEMO_RunConfig.JSON'}
                t.verifyError(@() psyrat_run(args{:},'savename',name{1}), ...
                    'psyrat_gamma_ssrho:sidecarName');
            end
            t.verifyError(@() psyrat_run(args{:},'savename',fullfile('..','demo.psyrat')), ...
                'psyrat_gamma_ssrho:outputName');
            t.verifyError(@() psyrat_run(args{:},'savename','.demo_g21.LOCK'), ...
                'psyrat_gamma_ssrho:reservationName');
            t.verifyError(@() psyrat_run(args{:},'savename','.unused_g21.lock'), ...
                'psyrat_gamma_ssrho:reservationName');
            t.verifyEqual(localBytes(sidecar),original);
            t.verifyNumElements(dir(fullfile(folder,'.*_g21.lock')),1);
            occupied = fullfile(folder,'.old_g21.lock');
            writelines('older user file',occupied);
            original = localBytes(occupied);
            t.verifyError(@() psyrat_run(args{:},'savename','old.psyrat'), ...
                'psyrat_gamma_ssrho:reservationOccupied');
            t.verifyEqual(localBytes(occupied),original);
            t.verifyEmpty(dir(fullfile(folder,'psyrat_stan_*')));
            t.verifyEmpty(PsyRATGammaSsrhoStanStub.calls());
        end

        function testDirectoryAliasSharesStemReservation(t)
            prob = PsyRATGammaSsrhoStanStub.install(t,localProblem());
            [file,folder] = localInput(t,prob);
            other = t.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
            alias = fullfile(other,'save_alias');
            localMakeLink(t,alias,folder,true);
            aliasFile = java.io.File(alias);
            t.addTeardown(@() aliasFile.delete());
            mkdir(fullfile(folder,'.same_g21.lock'));
            args = [{'file',file},localDesign(),{'chains',3,'warmup',100,'sampling',200, ...
                'seed',4242,'savepath',alias,'savename','same.mat'}];
            t.verifyError(@() psyrat_run(args{:}),'psyrat_gamma_ssrho:outputBusy');
            if isfolder(fullfile(folder,'.SAME_g21.lock'))
                args = localSet(args,'savename','SAME.mat');
                t.verifyError(@() psyrat_run(args{:}),'psyrat_gamma_ssrho:outputBusy');
            end
            t.verifyTrue(isfolder(fullfile(folder,'.same_g21.lock')));
            t.verifyEmpty(PsyRATGammaSsrhoStanStub.calls());
        end

        function testSidecarPublicationReplacesLinkEntries(t)
            prob = PsyRATGammaSsrhoStanStub.install(t,localProblem());
            [file,folder] = localInput(t,prob);
            sentinel = fullfile(folder,'other.psyrat');
            writelines('a different result owned by another run',sentinel);
            bytes = localBytes(sentinel);
            args = [{'file',file},localDesign(),{'chains',3,'warmup',100,'sampling',200, ...
                'seed',4242,'savepath',folder}];
            for kind = [true false]
                name = sprintf('linked%d',kind);
                sidecar = fullfile(folder,[name '_runconfig.json']);
                localMakeLink(t,sidecar,sentinel,kind);
                savename = [name '.psyrat'];
                evalc('psyrat_run(args{:},''savename'',savename);');
                t.verifyEqual(localBytes(sentinel),bytes);
                cfg = jsondecode(fileread(sidecar));
                t.verifyEqual(cfg.output.savename,savename);
                t.verifyFalse(isfolder(fullfile(folder,['.' name '_g21.lock'])));
            end
        end

        function testFailedSidecarMovePreservesDestinationAndClearsStage(t)
            folder = t.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
            stage = fullfile(folder,'.move_g21.lock');
            destination = fullfile(folder,'move_runconfig.json');
            mkdir(stage);
            mkdir(destination);
            marker = fullfile(destination,'untouched.txt');
            writelines('existing destination content',marker);
            original = localBytes(marker);
            d.proc = struct('savepath',folder,'savename','move.psyrat');
            failure = [];
            try
                psyrat_write_runconfig(d,psyrat_defaults(),stage);
            catch failure
            end
            t.assertNotEmpty(failure);
            t.verifySubstring(failure.message,'move_runconfig.json');
            t.verifyEqual(localBytes(marker),original);
            t.verifyFalse(isfile(fullfile(stage,'runconfig.json')));
        end

        function testSamplingExceptionReleasesReservationButKeepsScratch(t)
            prob = PsyRATGammaSsrhoStanStub.install(t,localProblem(), ...
                {struct('throw','PsyRATStub:cannotRun')});
            [file,folder] = localInput(t,prob);
            args = [{'file',file},localDesign(),{'chains',3,'warmup',100,'sampling',200, ...
                'seed',4242,'savepath',folder,'savename','retry.psyrat'}];
            t.verifyError(@() psyrat_run(args{:}),'PsyRATStub:cannotRun');
            t.verifyFalse(isfolder(fullfile(folder,'.retry_g21.lock')));
            t.verifyFalse(isfile(fullfile(folder,'retry.psyrat')));
            t.verifyNumElements(dir(fullfile(folder,'psyrat_stan_*', ...
                'PsyRAT_CmdStan','gamma21_a01_*')),1);
            evalc('psyrat_run(args{:});');
            t.verifyTrue(isfile(fullfile(folder,'retry.psyrat')));
            t.verifyFalse(isfolder(fullfile(folder,'.retry_g21.lock')));
            t.verifyNumElements(dir(fullfile(folder,'psyrat_stan_*')),1);
        end

        function testTheFoldersOfItsAttemptsStayAfterTheSave(t)
            % Every attempt of this design makes a folder of its own. The
            % wrapper gives the other designs one folder for each run and deletes
            % it after the save (TestRunCmdstanFolder); it must not do so here.
            prob = PsyRATGammaSsrhoStanStub.install(t,localProblem());
            homevar = 'HOME';
            if ispc
                homevar = 'USERPROFILE';
            end
            home = getenv(homevar);   % a temporary folder, set by install
            mkdir(fullfile(home,'Desktop'));
            [file,folder] = localInput(t,prob);
            args = [{'file',file},localDesign(),{'chains',3,'warmup',100,'sampling',200, ...
                'seed',4242,'savepath',folder,'savename','kept.psyrat'}];
            evalc('psyrat_run(args{:});');
            t.verifyTrue(isfile(fullfile(folder,'kept.psyrat')));
            shared = fullfile(home,'Desktop','PsyRAT_CmdStan');
            t.verifyNumElements(dir(fullfile(shared,'gamma21_a01_*')),1);
            t.verifyEmpty(dir(fullfile(shared,'psyrat_stan_*')));
        end

        function testAFolderTypedWithATildeIsFound(t)
            % Java counts '~/results' as a relative path, so the reservation of
            % the output name used to fail before the fit.
            t.assumeFalse(ispc, 'Windows has no short form for the home folder.');
            prob = PsyRATGammaSsrhoStanStub.install(t, localProblem());
            results = fullfile(getenv('HOME'), 'results');   % a temporary home, set by install
            mkdir(results);
            t.assertTrue(isfolder('~/results'));
            file = localInput(t, prob);
            args = [{'file', file}, localDesign(), {'chains', 3, 'warmup', 100, 'sampling', 200, ...
                'seed', 4242, 'savepath', '~/results', 'savename', 'home.psyrat'}];
            evalc('psyrat_run(args{:});');
            t.verifyTrue(isfile(fullfile(results, 'home.psyrat')));
            t.verifyTrue(isfile(fullfile(results, 'home_runconfig.json')));
            t.verifyFalse(isfolder(fullfile(results, '.home_g21.lock')));
        end

        function testRequestsOutsideTheScopeAreRefusedBeforeAnyFit(t)
            prob = PsyRATGammaSsrhoStanStub.install(t, localProblem());
            T = localTable(prob);
            design = localDesign();
            base = [{'data', T}, design];
            G = T;
            G.grp = repmat({'g1'}, height(G), 1);
            D2 = T;
            D2.trait2 = 2 * D2.trait + 1;
            V = localTwoVisits(T);
            U = T;
            U(find(strcmp(U.cond, 'correct'), 1, 'last'), :) = [];
            cases = {
                'group column',       [{'data', G}, design, {'groupcol', 'grp'}],     'varargin:gamma21scope'
                'gammascale 1',       localSet(base, 'gammascale', 1),                 'varargin:gammascale'
                'gammascale omitted', localDrop(base, 'gammascale'),                   'varargin:gammascale'
                'second dimension',   [{'data', D2}, design, {'dim2col', 'trait2'}],   'varargin:gamma21scope'
                'time column',        [{'data', V}, design, {'timecol', 'visit'}],     'varargin:gammascale'
                'adapt_delta',        [base, {'adapt_delta', 0.95}],                   'varargin:gamma21scope'
                'max_treedepth',      [base, {'max_treedepth', 12}],                   'varargin:gamma21scope'
                'withinchain 2',      [base, {'withinchain', 2}],                      'varargin:gamma21scope'
                'engine fitlme',      [base, {'engine', 'fitlme'}],                    'varargin:familyengine'
                'unpaired input',     [{'data', U}, design],                           'diffrescor:unpaired'};
            % A scripted run that mapped a group or a second dimension
            % column is told which psyrat_run option to pass empty: the table
            % it passed has no column named 'group' or 'dim2'.
            advice = {'group column', '''groupcol'''; 'second dimension', '''dim2col'''};
            for k = 1:size(cases, 1)
                folder = t.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
                args = [cases{k, 2}, {'chains', 3, 'warmup', 100, 'sampling', 200, 'seed', 4242, ...
                    'savepath', folder, 'savename', 'refused.psyrat'}];
                ME = localCaught(args);
                t.assertNotEmpty(ME, [cases{k, 1} ': no error was raised']);
                t.verifyEqual(ME.identifier, cases{k, 3}, [cases{k, 1} ': ' ME.message]);
                t.verifyFalse(isfile(fullfile(folder, 'refused.psyrat')), [cases{k, 1} ': no result file']);
                a = find(strcmp(advice(:, 1), cases{k, 1}));
                if ~isempty(a)
                    t.verifySubstring(ME.message, ['pass ' advice{a, 2} ','''' to psyrat_run'], cases{k, 1});
                end
            end
            t.verifyEmpty(PsyRATGammaSsrhoStanStub.calls(), 'no refused request reached the sampler');
        end

        function testTheScriptAdviceHoldsOnAConfigReplay(t)
            % psyrat_run fills every option a call leaves out from a 'config'
            % sidecar, so leaving a setting out does not clear one the sidecar
            % recorded. Each case replays a sidecar, written by the writer
            % psyrat_run reads, that recorded one setting the design refuses.
            % Left out, the setting comes back and the run is refused; passed
            % as the refusal advises, the run gets past the checks and stops
            % once its Stan program is written, before any fit. A
            % recorded occasion column routes the replay to analysis 22, and
            % the explicit empty 'timecol' of that refusal's one-occasion
            % alternative brings it back to analysis 21. The last case
            % follows the Gaussian alternative of the group and dimension
            % refusals on a replay of a Location-scale request.
            prob = PsyRATGammaSsrhoStanStub.install(t, localProblem());
            program = fullfile(t.applyFixture( ...
                matlab.unittest.fixtures.TemporaryFolderFixture).Folder, 'model.stan');
            t.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture( ...
                'PSYRAT_EMIT_MODEL_FILE', program));
            T = localTable(prob);
            T.grp = repmat({'g1'}, height(T), 1);
            T.trait2 = 2 * T.trait + 1;
            T = localTwoVisits(T);
            design = localDrop(localDrop(localDesign(), 'family'), 'gammascale');
            gamma = {'family', 'gamma', 'gammascale', 2};
            cases = {
                % recorded setting (where, field, value, family of the earlier
                % request), the call without the advised option, the advised
                % option, the refusal when it is left out
                {'proc', 'groupheader', 'grp', 'gaussian'},   gamma,                  {'groupcol', ''},      'varargin:gamma21scope'
                {'proc', 'dim2header', 'trait2', 'gaussian'}, gamma,                  {'dim2col', ''},       'varargin:gamma21scope'
                {'prefs', 'adapt_delta', 0.95, 'gaussian'},   gamma,                  {'adapt_delta', []},   'varargin:gamma21scope'
                {'prefs', 'max_treedepth', 12, 'gaussian'},   gamma,                  {'max_treedepth', []}, 'varargin:gamma21scope'
                {'prefs', 'withinchain', 2, 'gaussian'},      gamma,                  {'withinchain', 1},    'varargin:gamma21scope'
                {'proc', 'timeheader', 'visit', 'gaussian'},  gamma,                  {'timecol', ''},       'varargin:gammascale'
                {'prefs', 'gammascale', 2, 'gamma'},          {'family', 'gaussian'}, {'gammascale', []},    'varargin:gammascale'};
            for k = 1:size(cases, 1)
                folder = t.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
                sidecar = localSidecar(folder, cases{k, 1});
                label = sprintf('%s restored from the sidecar', cases{k, 1}{2});
                base = [{'config', sidecar, 'data', T}, design, cases{k, 2}, ...
                    {'chains', 3, 'warmup', 100, 'sampling', 200, 'seed', 4242, ...
                    'savepath', folder, 'savename', 'replay.psyrat'}];
                ME = localCaught(base);
                t.assertNotEmpty(ME, [label ', left out: no error was raised']);
                t.verifyEqual(ME.identifier, cases{k, 4}, [label ', left out: ' ME.message]);
                ME = localCaught([base, cases{k, 3}]);
                t.assertNotEmpty(ME, [label ', passed as advised: no error was raised']);
                t.verifyEqual(ME.identifier, 'PsyRAT:emitModelOnly', [label ', passed as advised: ' ME.message]);
                t.verifyFalse(isfile(fullfile(folder, 'replay.psyrat')), [label ': no result file']);
            end
            t.verifyEmpty(PsyRATGammaSsrhoStanStub.calls(), 'no replay reached the sampler');
        end

    end
end

%==========================================================================
function prob = localProblem()
% 12 participants with 10 trial pairs each, as simulated.
persistent cached
if isempty(cached)
    cached = PsyRATGammaSsrhoFakeFit.problem(2101, 12, 10);
end
prob = cached;
end

function design = localDesign()
% The public options of the design, with the column names of the file.
design = {'idcol', 'subject', 'meascol', 'amp', 'eventcol', 'cond', 'dim1col', 'trait', ...
    'family', 'gamma', 'gammascale', 2, 'diffest', 2, 'diffrescor', 2, 'ssubjrel', 2, 'ssrescor', 2, ...
    'verbose', 1};
end

function T = localTable(prob)
% The stand-in input table under column names that are not the defaults.
T = PsyRATGammaSsrhoStanStub.table(prob);
T.Properties.VariableNames = {'subject', 'amp', 'cond', 'trait'};
end

function T = localTwoVisits(T)
% A visit column with two levels. Within every participant and event the
% first half of the rows is visit v1 and the second half v2, so the two
% events of a trial pair share a visit and the request routes to the
% two-facet design (analysis 22).
T.visit = repmat({'v1'}, height(T), 1);
[~, ~, cellOf] = unique(strcat(T.subject, '|', T.cond));
for k = 1:max(cellOf)
    rows = find(cellOf == k);
    T.visit(rows(floor(numel(rows) / 2) + 1:end)) = {'v2'};
end
end

function [file, folder] = localInput(t, prob)
% The input as a file, in a folder of its own that also receives the result.
folder = t.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
file = fullfile(folder, 'input.csv');
writetable(localTable(prob), file);
end

function localMakeLink(t,link,target,symlink)
linkpath = java.io.File(link).toPath();
targetpath = java.io.File(target).toPath();
try
    if symlink
        java.nio.file.Files.createSymbolicLink(linkpath,targetpath, ...
            javaArray('java.nio.file.attribute.FileAttribute',0));
    else
        java.nio.file.Files.createLink(linkpath,targetpath);
    end
catch err
    t.assumeFail(['The temporary filesystem refused creation of a link. ' err.message]);
end
t.assertTrue(java.nio.file.Files.isSameFile(linkpath,targetpath));
end

function bytes = localBytes(path)
fid = fopen(path,'r');
assert(fid >= 0,'Could not read %s.',path);
close_file = onCleanup(@() fclose(fid)); %#ok<NASGU>
bytes = fread(fid,Inf,'*uint8');
end

function ME = localCaught(args)
ME = [];
try
    evalc('psyrat_run(args{:})');
catch ME
end
end

function args = localSet(args, name, value)
at = find(cellfun(@(a) ischar(a) && strcmp(a, name), args), 1);
args{at + 1} = value;
end

function args = localDrop(args, name)
at = find(cellfun(@(a) ischar(a) && strcmp(a, name), args), 1);
args([at at + 1]) = [];
end

function file = localSidecar(folder, spec)
% A run-config sidecar of an earlier request of this design, written by
% psyrat_write_runconfig, the writer psyrat_run reads. spec is {where, field,
% value, family}: where is 'proc' for a column header of the data and 'prefs'
% for a preference, and family is the family the earlier request used. The
% design settings agree with the replay's, so only the recorded setting
% differs from what the replay passes.
prefs = psyrat_defaults();
prefs.proc.family = spec{4};
prefs.proc.diffest = 2;
prefs.proc.diffrescor = 2;
prefs.proc.diffwpcov = 2;
prefs.proc.ssubjrel = 2;
prefs.proc.ssrescor = 2;
prefs.proc.dynrel = 2;
d = struct();
d.proc.savepath = folder;
d.proc.savename = 'earlier.psyrat';
d.proc.idheader = 'subject';
d.proc.measheader = 'amp';
d.proc.eventheader = 'cond';
d.proc.dim1header = 'trait';
d.rel.analysis = 'ic';
if strcmp(spec{1}, 'proc')
    d.proc.(spec{2}) = spec{3};
else
    prefs.proc.(spec{2}) = spec{3};
end
file = psyrat_write_runconfig(d, prefs);
end
