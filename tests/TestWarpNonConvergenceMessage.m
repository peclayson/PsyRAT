classdef TestWarpNonConvergenceMessage < PsyRATTestBase
    %Pins the batch-mode non-convergence error of psyrat_computevarcompwarp
    %(tracker G140, council finding UX-4).
    %
    %WHAT THE ERROR IS FOR
    %When a scripted run (psyrat_run, batch mode, not interactive) fails the
    %early-workflow R-hat/ESS check, the wrapper reruns the engine with doubled
    %iterations up to four times, removes its temporary folder, and then raises
    %'psyrat:modelDidNotConverge' BEFORE anything is saved. Because nothing is
    %saved, the error message is the only place the user can learn which
    %parameters failed the check. psyrat_checkconv has already built that list
    %(out.conv.invalid); before G140 the message dropped it and named only the
    %measurement.
    %
    %HOW THE TEST AVOIDS A REAL FIT
    %A stub psyrat_computevarcomp is written to a temporary folder placed first
    %on the path. It returns a fixed result whose convergence table the REAL
    %psyrat_checkconv judges, and it counts its own calls in the base
    %workspace. No CmdStan, no sampling, and every file written lives under
    %folders this test creates and removes.
    %
    %RED/GREEN
    %testMessageListsFailingParameterWithValues was red before G140 on its
    %message assertions only; its identifier, no-saved-file and five-call pins
    %held already and had no test. The value-free and cap tests pin how the
    %entries without numbers print and that a long list stays bounded.
    %
    %G151 (closing advice): the advice to increase iterations is kept only
    %when some failing entry in the full list has a measured R-hat or ESS.
    %The fitlme assertions and testValueFreeOnlyListDropsIterationsAdvice
    %were red before G151, which printed that advice for every list. The
    %mixed-list assertions and testMeasuredFailureBeyondDisplayCapKeepsAdvice
    %held before G151; they pin that the advice survives when only the second
    %entry, or only an entry past the display cap, is measured.

    methods (Test)

        function testMessageListsFailingParameterWithValues(testCase)
            %one fit: 'mu' passes the check, 'sig_id' fails it on both R-hat
            %(1.37 is not below 1.1) and ESS (23.5 is below 10 x 4 chains = 40)
            rel = localRel({{'name', 'n_eff', 'r_hat'; ...
                'mu', 812, 1.002; ...
                'sig_id', 23.5, 1.37}});
            [ME, saveDir, ncalls] = localRunFailing(testCase, rel);
            %show the full message in the test log, for a reader of the run
            testCase.log(1, ME.message);

            %pins that held before G140 (no earlier test covered them)
            testCase.verifyEqual(ME.identifier, 'psyrat:modelDidNotConverge', ...
                'the batch-mode non-convergence error identifier must not change');
            testCase.verifyEqual(ncalls, 5, ...
                'one initial fit plus four automatic reruns: five engine calls');
            listing = dir(saveDir);
            names = setdiff({listing.name}, {'.', '..'});
            testCase.verifyEmpty(names, ...
                ['nothing may be saved on this path: no .psyrat file, no ' ...
                'run-configuration sidecar, and no leftover temporary folder']);

            %the existing text survives
            testCase.verifyTrue(contains(ME.message, ...
                'Estimation diagnostic check failed for measurement ''meas''.'), ...
                'the measurement sentence must remain');
            testCase.verifyTrue(contains(ME.message, ...
                'increase warmup/sampling iterations'), ...
                'the advice to increase iterations must remain');

            %new (G140): the failing parameter with its R-hat and ESS
            testCase.verifyTrue(contains(ME.message, 'sig_id'), ...
                'the message must name the failing parameter');
            testCase.verifyTrue(contains(ME.message, 'R-hat = 1.37'), ...
                'the message must give the failing parameter''s R-hat');
            testCase.verifyTrue(contains(ME.message, 'ESS = 23.5'), ...
                'the message must give the failing parameter''s ESS');
            testCase.verifyTrue(contains(ME.message, 'R-hat below 1.1'), ...
                'the message must state the R-hat threshold');
            testCase.verifyTrue(contains(ME.message, 'ESS at least 40'), ...
                'the message must state the ESS threshold (10 x chains)');
            %the passing parameter is not listed
            testCase.verifyFalse(contains(ME.message, 'mu:'), ...
                'a parameter that passed the check must not be listed');
        end

        function testValueFreeEntriesPrintWithoutNumbers(testCase)
            %three fits, de-duplicated by psyrat_checkconv into one list:
            % fit 1: 'sig_id' passes here but fails in fit 2 (both shown,
            %        labeled by fit); its table expects 'sig_e', which is absent
            % fit 2: 'sig_id' fails; one row has an unreadable ESS (a string)
            % fit 3: a header-only table (no parameter rows)
            m = psyrat_diagnostic_metadata({});
            m.expected_names = {'sig_id', 'sig_e'};
            t1 = {'name', 'n_eff', 'r_hat', [], m; 'sig_id', 900, 1.001, [], []};
            t2 = {'name', 'n_eff', 'r_hat'; 'sig_id', 31, 1.25; 'sig_u', 'x', 1.0};
            t3 = {'name', 'n_eff', 'r_hat'};
            [ME, ~, ~] = localRunFailing(testCase, localRel({t1, t2, t3}));
            testCase.verifyEqual(ME.identifier, 'psyrat:modelDidNotConverge');

            msg = ME.message;
            testCase.log(1, msg);
            testCase.verifyTrue(contains(msg, ...
                'sig_id: fit 1: R-hat = 1.001, ESS = 900; fit 2: R-hat = 1.25, ESS = 31'), ...
                'a name failing in one fit shows its values from every fit, labeled');
            testCase.verifyTrue(contains(msg, ...
                'sig_e: fit 1: expected row absent'), ...
                'an expected row that is absent prints as absent, with no number');
            testCase.verifyTrue(contains(msg, 'malformed_diagnostic_row'), ...
                'the malformed-row token prints as it is');
            testCase.verifyTrue(contains(msg, 'diagnostics_unavailable'), ...
                'the unavailable-diagnostics token prints as it is');
            testCase.verifyFalse(contains(msg, 'diagnostics_unavailable: fit'), ...
                'a token is not looked up as a parameter name');
            %G151, mixed list: the measured failure ('sig_id', R-hat 1.25 and
            %ESS 31 in fit 2) is second in the list, after the absent 'sig_e'.
            %One measured entry is enough to keep the iterations advice. This
            %pins preserved behavior: it held before G151 too, and it fails
            %only an implementation that judges the list by its first entry
            %or that drops the advice whenever any entry is value-free.
            testCase.verifyTrue(contains(msg, ...
                'increase warmup/sampling iterations'), ...
                'a list with at least one measured failure keeps the iterations advice');
            testCase.verifyFalse(contains(msg, 'will not change this result'), ...
                'a list with a measured failure must not say iterations cannot help');
        end

        function testValueFreeOnlyListDropsIterationsAdvice(testCase)
            %G151: no entry in this list has a measured R-hat or ESS, so more
            %iterations cannot change it and the advice must say so.
            % fit 1: 'mu' passes; the table expects 'sig_e', which is absent
            % fit 2: one row with an unreadable ESS (text), so the row is
            %        malformed and its name is never listed
            % fit 3: a header-only table (no parameter rows)
            %psyrat_checkconv lists: sig_e, malformed_diagnostic_row,
            %diagnostics_unavailable. The passing 'mu' row is not in the list,
            %so its finite values must not count.
            m = psyrat_diagnostic_metadata({});
            m.expected_names = {'mu', 'sig_e'};
            t1 = {'name', 'n_eff', 'r_hat', [], m; 'mu', 900, 1.001, [], []};
            t2 = {'name', 'n_eff', 'r_hat'; 'sig_u', 'x', 1.0};
            t3 = {'name', 'n_eff', 'r_hat'};
            [ME, saveDir, ncalls] = localRunFailing(testCase, localRel({t1, t2, t3}));
            msg = ME.message;
            testCase.log(1, msg);
            %unchanged pins: identifier, five engine calls, nothing saved
            testCase.verifyEqual(ME.identifier, 'psyrat:modelDidNotConverge');
            testCase.verifyEqual(ncalls, 5, ...
                'the headless rerun loop is unchanged: five engine calls');
            listing = dir(saveDir);
            testCase.verifyEmpty(setdiff({listing.name}, {'.', '..'}), ...
                'nothing may be saved on this path');
            %the fixture produced the intended list
            testCase.verifyTrue(contains(msg, 'sig_e: fit 1: expected row absent'));
            testCase.verifyTrue(contains(msg, 'malformed_diagnostic_row'));
            testCase.verifyTrue(contains(msg, 'diagnostics_unavailable'));
            %RED before G151: the fixed advice printed for every list
            testCase.verifyFalse(contains(msg, ...
                'increase warmup/sampling iterations'), ...
                'a list with no measured value must not advise more iterations');
            testCase.verifyTrue(contains(msg, ...
                'more warmup/sampling iterations will not change this result'), ...
                'the advice must say that more iterations will not help');
            testCase.verifyTrue(contains(msg, ...
                'Check the data and the model specification'), ...
                'the advice must point to the data and the model specification');
        end

        function testPlaceholderRowDoesNotCountAsMeasured(testCase)
            %G151: when no diagnostic rows could be built, the table builder
            %writes one row named 'convergence_unavailable' with ESS 0 and
            %R-hat Inf (psyrat_diagnostic_table). That 0 is a marker, not a
            %measurement, so the advice must not be to raise iterations.
            %Fails on an implementation that counts any finite value.
            t1 = {'name', 'n_eff', 'r_hat'; 'convergence_unavailable', 0, Inf};
            ME = localRunFailing(testCase, localRel({t1}));
            msg = ME.message;
            testCase.log(1, msg);
            testCase.verifyTrue(contains(msg, 'convergence_unavailable'), ...
                'the fixture must list the placeholder row');
            testCase.verifyFalse(contains(msg, ...
                'increase warmup/sampling iterations'), ...
                'a placeholder row must not bring the iterations advice');
            testCase.verifyTrue(contains(msg, ...
                'more warmup/sampling iterations will not change this result'));
            %control: a parameter whose chains never moved shows the same
            %0 and Inf and must KEEP the advice, so the rule is by name
            t2 = {'name', 'n_eff', 'r_hat'; 'sig_id', 0, Inf};
            ME2 = localRunFailing(testCase, localRel({t2}));
            testCase.verifyTrue(contains(ME2.message, ...
                'increase warmup/sampling iterations'), ...
                'a frozen parameter is a sampler failure and keeps the advice');
        end

        function testMeasuredFailureBeyondDisplayCapKeepsAdvice(testCase)
            %G151: the decision covers the FULL list, not only the ten entries
            %printed. psyrat_checkconv lists a table's absent expected names
            %first (setdiff sorts them: a01 to a10) and its failing rows after
            %them, so the one measured failure, 'zz' (R-hat 2.5, ESS 5), is
            %eleventh and is counted, not printed.
            m = psyrat_diagnostic_metadata({});
            m.expected_names = [arrayfun(@(k) sprintf('a%02d', k), 1:10, ...
                'UniformOutput', false), {'zz'}];
            t = {'name', 'n_eff', 'r_hat', [], m; 'zz', 5, 2.5, [], []};
            [ME, ~, ~] = localRunFailing(testCase, localRel({t}));
            msg = ME.message;
            testCase.log(1, msg);
            testCase.verifyEqual(ME.identifier, 'psyrat:modelDidNotConverge');
            %the fixture puts the measured entry past the cap
            testCase.verifyTrue(contains(msg, 'a10: expected row absent'));
            testCase.verifyFalse(contains(msg, 'zz:'), ...
                'the measured entry must sit past the display cap');
            testCase.verifyTrue(contains(msg, ...
                '...and 1 more failing entries not listed.'));
            %pins preserved behavior (it held before G151); it fails an
            %implementation that judges only the ten printed entries
            testCase.verifyTrue(contains(msg, ...
                'increase warmup/sampling iterations'), ...
                'a measured failure past the display cap keeps the iterations advice');
        end

        function testFitlmeSentinelPrintsWithoutNumbers(testCase)
            %the native fitlme engine reports a failed REML fit as a sentinel
            %row (n_eff 0, r_hat Inf) that is not an MCMC diagnostic, so its
            %numbers must not be printed as an R-hat and an ESS
            rel = localRel({{'name', 'n_eff', 'r_hat'; 'fitlme_reml', 0, Inf}});
            rel.engine = 'fitlme';
            [ME, ~, ncalls] = localRunFailing(testCase, rel);
            testCase.log(1, ME.message);
            testCase.verifyEqual(ME.identifier, 'psyrat:modelDidNotConverge');
            testCase.verifyEqual(ncalls, 1, ...
                'a REML fit gives the same result every time, so it is not repeated (G158)');
            testCase.verifyTrue(contains(ME.message, 'fitlme_reml'), ...
                'the sentinel name is listed');
            testCase.verifyFalse(contains(ME.message, 'R-hat ='), ...
                'no R-hat value may be printed for the fitlme sentinel');
            testCase.verifyFalse(contains(ME.message, 'ESS ='), ...
                'no ESS value may be printed for the fitlme sentinel');
            testCase.verifyTrue(contains(ME.message, 'not an MCMC engine'), ...
                'the message says why no R-hat or ESS applies');
            %G151 (RED before the fix, which printed the fixed advice here):
            %warmup and sampling iterations do not apply to a REML fit, so the
            %message must not advise raising them
            testCase.verifyFalse(contains(ME.message, ...
                'increase warmup/sampling iterations'), ...
                'the fitlme sentinel must not be followed by the iterations advice');
            testCase.verifyTrue(contains(ME.message, ...
                'more warmup/sampling iterations will not change this result'), ...
                'the advice must say that more iterations will not help');
            testCase.verifyTrue(contains(ME.message, 'is not an MCMC fit'), ...
                'the advice must say that the fitlme fit is not an MCMC fit');
        end

        function testOnlyASampledFitOffersMoreIterations(testCase)
            %G158: a run in the windows asked whether to repeat a REML fit with
            %more iterations, which cannot change it. The result is saved as it
            %is, and the message no longer says that a rerun was declined.
            rel = localRel({{'name', 'n_eff', 'r_hat'; 'fitlme_reml', 0, Inf}});
            rel.engine = 'fitlme';
            window = struct('interactive', true, 'batchmode', false);
            out = localRun(testCase, rel, window);
            testCase.assertEmpty(out.ME);
            testCase.verifyEqual([out.asked out.ncalls], [0 1]);
            testCase.verifyFalse(contains(out.shown, 'declined'));
            testCase.verifyTrue(contains(out.shown, 'do not change a REML fit'));
            testCase.verifyNotEmpty(dir(fullfile(out.saveDir, 'nonconv.psyrat')));
            %control: a sampled fit still asks (the stand-in answers no)
            rel = localRel({{'name', 'n_eff', 'r_hat'; 'sig_id', 23.5, 1.37}});
            out = localRun(testCase, rel, window);
            testCase.verifyEqual([out.asked out.ncalls], [1 1]);
            testCase.verifyTrue(contains(out.shown, 'rerun was declined'));
        end

        function testAFailedCheckIsNotReportedAsPassed(testCase)
            %G234: with trace plots switched on, every dynamic design except
            %gamma 15, 16 and 21 read "check passed", also after a failed check.
            for rhat = [1.37 1.002]
                rel = localRel({{'name', 'n_eff', 'r_hat'; 'sig_id', 812, rhat}});
                rel.analysis = 'ic_dynrel';
                out = localRun(testCase, rel, struct('traceplots', 2));
                testCase.verifyEqual(contains(out.shown, 'check did not pass'), rhat > 1.1);
                testCase.verifyEqual(contains(out.shown, 'check passed'), rhat < 1.1);
            end
        end

        function testTheMessagesNameWhatWasLeftBehind(testCase)
            %G231: the message on the temporary folder gave the save folder, and
            %the one on the settings file did not say that an older file stays.
            rel = localRel({{'name', 'n_eff', 'r_hat'; 'mu', 812, 1.002}});
            out = localRun(testCase, rel, struct('broken', true));
            testCase.assertEmpty(out.ME);
            folder = regexp(out.shown, 'could not be removed\.\s*Path: (\S+)', 'tokens', 'once');
            testCase.assertNotEmpty(folder);
            [parent, name] = fileparts(folder{1});
            testCase.verifyEqual(parent, out.saveDir);
            testCase.verifyTrue(startsWith(name, 'psyrat_stan_'));
            testCase.verifyTrue(contains(out.shown, 'settings file cannot be written here'));
            testCase.verifyTrue(contains(out.shown, 'nonconv_runconfig.json'));
            testCase.verifyTrue(contains(out.shown, 'an earlier run'));
        end

        function testEmptyListAndLongListStayReadable(testCase)
            %an all-constant table fails the check with no listed parameter
            m = psyrat_diagnostic_metadata({});
            m.permitted_constants = {'cor_id[1,1]'};
            t = {'name', 'n_eff', 'r_hat', [], m; 'cor_id[1,1]', NaN, NaN, [], []};
            [ME, ~, ~] = localRunFailing(testCase, localRel({t}));
            testCase.verifyEqual(ME.identifier, 'psyrat:modelDidNotConverge');
            testCase.log(1, ME.message);
            testCase.verifyTrue(contains(ME.message, ...
                'no individual parameter was listed'), ...
                'an empty list says so instead of printing nothing');

            %twelve failing parameters: the first ten are listed, the rest counted
            rows = cell(12, 3);
            for k = 1:12
                rows(k, :) = {sprintf('p%02d', k), 5, 2.5};
            end
            [ME, ~, ~] = localRunFailing(testCase, ...
                localRel({[{'name', 'n_eff', 'r_hat'}; rows]}));
            testCase.verifyTrue(contains(ME.message, 'p10: R-hat = 2.5, ESS = 5'));
            testCase.verifyFalse(contains(ME.message, 'p11'), ...
                'entries past the cap are not printed');
            testCase.verifyTrue(contains(ME.message, ...
                '...and 2 more failing entries not listed.'), ...
                'entries past the cap are counted');
        end

        function testReportedParametersComeBeforeSamplerCoordinates(testCase)
            %Some gamma designs also check the coordinates the sampler works
            %in, in file order before the reported parameters. Ten of them
            %would fill the message and leave no reported name in it.
            coordinates = {'u_po1[1,1]', 'u_po2[1,1]', 'w_disp[1,1]', ...
                'sd_id_unit[1]', 'w_trl[1,1]', 'L_id[2,1]', 'w_disp[2,1]', ...
                'u_po1[2,1]', 'u_po2[2,1]', 'sd_trl_unit[2]', 'level_total[1]'};
            reported = {'sd_id[1]', 'cor_id[1,2]', 'wp_cov_ss[1]'};
            testCase.verifyEqual(localPrinted(testCase, 'gamma', [coordinates, reported]), ...
                [reported, coordinates(1:7)], ...
                'reported parameters first, each part in its original order');
        end

        function testGaussianDesignsKeepTheFileOrder(testCase)
            %Gaussian subject-level designs compute the reported correlations
            %from L_id. It must not move behind the many er_var_ss entries.
            names = [{'L_id[2,1]'}, arrayfun(@(k) sprintf('er_var_ss[%d,1]', k), ...
                1:13, 'UniformOutput', false)];
            testCase.verifyEqual(localPrinted(testCase, 'gaussian', names), names(1:10));
        end

    end
end

%--------------------------------------------------------------------------
function rel = localRel(convdata)
%The smallest engine result the wrapper and the real psyrat_checkconv read.
rel = struct();
rel.analysis = 'ic';
rel.nchains = 4;
rel.out = struct();
rel.out.conv = struct();
rel.out.conv.data = convdata;
end

function printed = localPrinted(testCase, family, names)
%The parameter names the message lists when all 14 given ones fail.
rows = [names(:), repmat({5, 2.5}, numel(names), 1)];
rel = localRel({[{'name', 'n_eff', 'r_hat'}; rows]});
rel.family = family;
[ME, ~, ~] = localRunFailing(testCase, rel);
testCase.log(1, ME.message);
printed = regexp(ME.message, '(?<=\n  )[^\s:]+(?=: R-hat)', 'match');
testCase.verifyTrue(contains(ME.message, '...and 4 more failing entries not listed.'));
end

function [ME, saveDir, ncalls] = localRunFailing(testCase, rel)
%Run the REAL wrapper in batch mode against the stub engine and return the
%error it raises, the save folder it was given, and the engine call count.
out = localRun(testCase, rel, struct());
testCase.assertNotEmpty(out.ME, 'the wrapper must raise on a run that fails the check');
[ME, saveDir, ncalls] = deal(out.ME, out.saveDir, out.ncalls);
end

function out = localRun(testCase, rel, options)
%As localRunFailing, for a run that may end without an error. options may hold
%interactive, batchmode and traceplots, and broken: the temporary folder is
%gone when the wrapper removes it, and the settings file cannot be written.
%out also holds the console text and how often the wrapper asked for a rerun.
defaults = struct('interactive', false, 'batchmode', true, 'traceplots', 1, 'broken', false);
for name = fieldnames(options)'
    defaults.(name{1}) = options.(name{1});
end
options = defaults;
mockDir = tempname;
mkdir(mockDir);
fid = fopen(fullfile(mockDir, 'psyrat_computevarcomp.m'), 'w');
fprintf(fid, [ ...
    'function REL = psyrat_computevarcomp(varargin)\n' ...
    'n = evalin(''base'', ''PSYRAT_TEST_WARP_CALLS'');\n' ...
    'assignin(''base'', ''PSYRAT_TEST_WARP_CALLS'', n + 1);\n' ...
    'REL = evalin(''base'', ''PSYRAT_TEST_WARP_REL'');\n' ...
    '%s\n' ...
    'end\n'], strjoin(repmat({'here = pwd; cd(''..''); rmdir(here, ''s'');'}, 1, options.broken)));
fclose(fid);
%the question whether to repeat the fit: count it and answer no
writelines({'function psyrat_reruncheck(varargin)'; ...
    'assignin(''base'', ''PSYRAT_TEST_WARP_ASKED'', evalin(''base'', ''PSYRAT_TEST_WARP_ASKED'') + 1);'; ...
    'end'}, fullfile(mockDir, 'psyrat_reruncheck.m'));
if options.broken
    writelines({'function psyrat_write_runconfig(varargin)'; ...
        'error(''test:settings'', ''settings file cannot be written here'');'; 'end'}, ...
        fullfile(mockDir, 'psyrat_write_runconfig.m'));
end
%teardowns run last-in first-out: clear the base variables, then remove the
%stub from the path, then delete the folders
testCase.addTeardown(@() localRemoveDir(mockDir));
testCase.addTeardown(@() rmpath(mockDir));
testCase.addTeardown(@() evalin('base', ...
    'clear PSYRAT_TEST_WARP_CALLS PSYRAT_TEST_WARP_REL PSYRAT_TEST_WARP_ASKED'));
addpath(mockDir, '-begin');
clear psyrat_computevarcomp;

saveDir = tempname;
mkdir(saveDir);
testCase.addTeardown(@() localRemoveDir(saveDir));

assignin('base', 'PSYRAT_TEST_WARP_CALLS', 0);
assignin('base', 'PSYRAT_TEST_WARP_ASKED', 0);
assignin('base', 'PSYRAT_TEST_WARP_REL', rel);

prefs = psyrat_defaults();
prefs.proc.nchains = 4;
prefs.proc.nwarmup = 50;
prefs.proc.nsampling = 50;
prefs.proc.niter = 100;
prefs.proc.diffest = 1;
prefs.proc.dynrel = 1;
prefs.proc.traceplots = options.traceplots;

data = struct();
data.proc = struct();
data.proc.data = localOneFacetTable();
data.proc.savepath = saveDir;
data.proc.savename = 'nonconv.psyrat';
data.proc.measheader = 'meas';
data.proc.interactive = options.interactive; %false: automatic reruns, never a dialog
data.proc.batchmode = options.batchmode;     %true: raise instead of saving

startdir = pwd;
[shown, ME] = evalc('localCaught(prefs, data)');
out = struct('ME', {ME}, 'shown', shown, 'saveDir', saveDir, ...
    'ncalls', evalin('base', 'PSYRAT_TEST_WARP_CALLS'), ...
    'asked', evalin('base', 'PSYRAT_TEST_WARP_ASKED'));
testCase.verifyEqual(pwd, startdir, 'the working directory is restored');
end

function ME = localCaught(prefs, data)
ME = [];
try
    psyrat_computevarcompwarp('psyrat_prefs', prefs, 'psyrat_data', data);
catch ME
end
end

function tbl = localOneFacetTable()
%Deterministic one-facet long table: 20 participants x 8 trials, enough for
%the shared preflight to pass.
ids = {}; meas = [];
for s = 1:20
    for t = 1:8
        ids{end+1, 1} = sprintf('s%02d', s); %#ok<AGROW>
        meas(end+1, 1) = 5 + 0.1 * t + 0.05 * s; %#ok<AGROW>
    end
end
tbl = table(ids, meas, 'VariableNames', {'id', 'meas'});
end

function localRemoveDir(d)
if exist(d, 'dir') == 7
    try, rmdir(d, 's'); catch, end
end
end
