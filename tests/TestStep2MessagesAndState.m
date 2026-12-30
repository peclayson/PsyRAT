classdef TestStep2MessagesAndState < PsyRATTestBase
    %Small faults of G4, G231, G234 and G239: files that cannot be opened, session
    %state after an error, and words that strcat glued together.

    methods (TestMethodTeardown)
        function closeWindows(~)
            close all force
        end
    end

    methods (Test)

        function testExportThatCannotBeOpenedKeepsTheFile(testCase)
            % G231: a folder of that name cannot be opened for writing, on every
            % system and for every user.
            blocked = [tempname '.csv'];
            mkdir(blocked);
            testCase.addTeardown(@() rmdir(blocked));
            testCase.verifyError(@() psyrat_open_csv(blocked), 'psyrat:openCsv');
            box = findall(groot, 'Type', 'figure', 'Name', 'File Not Saved');
            testCase.assertNumElements(box, 1);
            file = [tempname '.csv'];
            fid = psyrat_open_csv(file);
            testCase.addTeardown(@() delete(file));
            testCase.verifyGreaterThan(fid, 2);
            fclose(fid);
        end

        function testEveryExportUsesTheCheckedOpen(testCase)
            % G231: a new export that calls fopen itself brings the fault back.
            root = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'subroutines');
            files = [dir(fullfile(root, 'tables', '*.m')); dir(fullfile(root, 'guis', 'psyrat_startview_*.m'))];
            testCase.assertGreaterThan(numel(files), 20);
            for f = files(~strcmp({files.name}, 'psyrat_open_csv.m'))'
                src = regexprep(fileread(fullfile(f.folder, f.name)), '%[^\n]*', '');
                testCase.verifyFalse(contains(src, '= fopen('), f.name);
            end
        end

        function testWarningStateSurvivesAnError(testCase)
            % G234: an error between "off" and the restore left the warning off
            % for the whole session.
            old = warning('on', 'psyrat:negerrvar');
            testCase.addTeardown(@() warning(old));
            bp = repmat(reshape([1 .5; .5 1], 1, 2, 2), 10, 1);
            bad = zeros(10, 1);    % one column: the kernel stops inside the loop
            try
                psyrat_rel_diffdynrel('b_sigma', bad, 'id_varcov', bp, 'trl_varcov', bp);
            catch
            end
            testCase.verifyEqual(warning('query', 'psyrat:negerrvar').state, 'on');
            for f = {'calculation/psyrat_rel_diffdynrel.m', 'calculation/psyrat_rel_diffdynrel_gamma_ls.m', ...
                    'calculation/psyrat_report.m', 'plotting/psyrat_trt_diffvtrialsplot.m', ...
                    'calculation/psyrat_diffrel_trlcutoff.m'}
                src = fileread(fullfile(fileparts(fileparts(mfilename('fullpath'))), 'subroutines', f{1}));
                off = strfind(src, 'warning(''off'',''psyrat:negerrvar'')');
                testCase.assertNumElements(off, 1, f{1});
                testCase.verifySubstring(src(off:end), 'onCleanup(@() warning(adm_ws))', f{1});
                back = strfind(src, 'clear restoreWarning');
                warn = strfind(src, 'psyrat_admissibility_warn(adm_all');
                testCase.verifyLessThan(back(end), warn(end), f{1});
            end
        end

        function testCutoffSearchWarnsOnce(testCase)
            % G239: one warning per search, not one per trial count. The person
            % block is no covariance matrix, so the error is negative at any count.
            bp = repmat(reshape([1 .5; .5 1], 1, 2, 2), 20, 1);
            bt = repmat(reshape([.1 .9; .9 .1], 1, 2, 2), 20, 1);
            old = warning('on', 'psyrat:negerrvar');
            testCase.addTeardown(@() warning(old));
            txt = evalc(['psyrat_diffrel_trlcutoff(''bp'',bp,''bt'',bt,''er_var'',log(.1)*ones(20,2),' ...
                '''est'',''dep'',''CI'',.95,''depcutoff'',2,''meascutoff'',2,''ntrials'',6);']);
            [~, id] = lastwarn;
            testCase.verifyEqual(id, 'psyrat:negerrvar');
            testCase.verifyEqual(count(txt, 'Warning:'), 1);
        end

        function testNativeSamplersReturnTheRandomStream(testCase)
            % G4
            old = rng(77, 'twister');
            testCase.addTeardown(@() rng(old));
            before = rng;
            target = @(x) deal(-.5*sum(x.^2), -x);
            a = psyrat_hmc_sample(target, [0; 0], 1, 50, 20, 5, 1, {'x'});
            testCase.verifyEqual(rng, before);
            rng(3);     % the draws depend on the seed only
            testCase.verifyEqual(psyrat_hmc_sample(target, [0; 0], 1, 50, 20, 5, 1, {'x'}), a);
        end

        function testNoMessageGluesTwoWords(testCase)
            % G239: strcat drops the space at the end of a piece, so "should ',
            % 'be" printed "shouldbe".
            files = dir(fullfile(fileparts(fileparts(mfilename('fullpath'))), 'subroutines', '**', '*.m'));
            testCase.assertGreaterThan(numel(files), 200);
            glued = {};
            for f = files'
                src = fileread(fullfile(f.folder, f.name));
                for start = strfind(src, 'strcat(')
                    call = localCall(src(start:end));
                    % followed by the next piece, or by a name
                    if ~isempty(regexp(call, ['\S ''\s*,\s*(\.\.\.\s*\n\s*''[^ '']|' ...
                            '(\.\.\.\s*\n\s*)?(name|msg|formula_id)\>)'], 'once'))
                        glued{end+1} = f.name; %#ok<AGROW>
                    end
                end
            end
            % this file is on the list of the gamma 15/16 checks and follows later
            glued = setdiff(glued, {'psyrat_computevarcompwarp.m'});
            testCase.verifyEmpty(glued, strjoin(glued, ', '));
            try
                psyrat_rel_sing('gcoeff', 1, 'metric', 'icc', 'bp', 1, 'wp', 1, 'CI', 2);
            catch err
                testCase.verifySubstring(err.message, 'should be a value');
            end
            try
                psyrat_rel_sing('gcoeff', 1, 'metric', 'global', 'bp', [1; 2; 3], 'wp', [1; 2], 'obs', 5, 'CI', .95);
            catch err
                testCase.verifySubstring(err.message, 'align for wp.');
            end
        end

    end
end

function call = localCall(src)
%The text of a strcat call up to its closing parenthesis, outside quotes.
quoted = mod(cumsum(src == ''''), 2) == 1;
depth = cumsum((src == '(' & ~quoted) - (src == ')' & ~quoted));
stop = find(depth == 0 & src == ')' & ~quoted, 1);
if isempty(stop); stop = numel(src); end
call = src(1:stop);
end
