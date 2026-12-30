classdef TestOccasionGate < PsyRATTestBase
    %A test-retest run stops before any model is compiled or sampled when a group
    %or an event has fewer than two occasions (G212; owner ruling 2026-12-24), or
    %no participant with two of them (owner ruling 2026-12-25).
    %
    %TestPreflightDataGuards tests the rule itself. This class tests the ways in:
    %the Analyze button of the setup screen, psyrat_run, and a direct call of
    %psyrat_computevarcomp, each with CmdStan, the automatic choice, and both
    %native engines. The functions that start an engine are replaced by stand-ins
    %that write down their name and stop, so "no engine was started" is observed
    %and nothing is ever fitted. Every way in is also run with complete data, where
    %the stand-in must be reached: without that control the refusals would prove
    %nothing.
    %
    %A group with fewer occasions than the others is already refused when the data
    %are prepared (psyrat_loadfile), because its participants differ in their number
    %of occasions. The other gaps are refused by psyrat_preflight_validate.

    properties (Access = private)
        ShadowDir
        TmpDir
    end

    properties (Constant, Access = private)
        %engine code and the stand-in that a run with complete data reaches
        Engines = {0,'stan'; 1,'stan'; 2,'fitlme'; 3,'hmc'}
        Gaps = {'file','group','apart','event','selection','nobody','nobodyevent'}
        Ids = {'preflight:singleOccasionLevel','meas:mismatchedoccasions', ...
            'preflight:singleOccasionLevel','preflight:singleOccasionLevel', ...
            'preflight:singleOccasionLevel','preflight:noRepeatedParticipant', ...
            'preflight:noRepeatedParticipant'}
        Words = {'at least two occasions','Participants differ in the', ...
            'at least two occasions','at least two occasions','at least two occasions', ...
            'Nobody has two occasions','Nobody has two occasions'}
    end

    methods (TestMethodSetup)
        function setupShadows(testCase)
            testCase.TmpDir = tempname;
            testCase.ShadowDir = tempname;
            mkdir(testCase.TmpDir);
            mkdir(testCase.ShadowDir);
            testCase.assumeFalse(any(isspace(testCase.TmpDir)), 'needs a temp path without spaces');
            note = 'global PSYRAT_TEST_ENGINE; PSYRAT_TEST_ENGINE{end+1} = %s; error(''test:engineReached'',''stand-in'');';
            shadows = {
                'stan',                    'function fit = stan(varargin)', sprintf(note,'''stan''')
                'psyrat_run_native',       'function fit = psyrat_run_native(chosen,varargin)', sprintf(note,'chosen')
                'psyrat_require_min_cmdstan', 'function [ok,home] = psyrat_require_min_cmdstan(varargin)', 'ok = true; home = tempdir;'
                'psyrat_cmdstan_bundle_active', 'function [ok,detail] = psyrat_cmdstan_bundle_active(varargin)', 'ok = true; detail = '''';'
                'psyrat_estimation_engines_available', 'function a = psyrat_estimation_engines_available(varargin)', ...
                'a = struct(''cmdstan'',true,''hmc'',true,''fitlme'',true,''cmdstan_status'',''ok'',''details'',struct(''cmdstan'','''',''hmc'','''',''fitlme'',''''));'
                'uigetfile', 'function [f,p,k] = uigetfile(varargin)', 'global PSYRAT_TEST_IN; f = ''in.csv''; p = [PSYRAT_TEST_IN filesep]; k = 1;'
                'uiputfile', 'function [f,p,k] = uiputfile(varargin)', 'global PSYRAT_TEST_IN; f = ''out.psyrat''; p = [PSYRAT_TEST_IN filesep]; k = 1;'
                'uiwait',    'function uiwait(h,varargin)', 'if nargin && all(ishghandle(h)); delete(h); end'};
            for k = 1:size(shadows,1)
                fid = fopen(fullfile(testCase.ShadowDir,[shadows{k,1} '.m']),'w');
                fprintf(fid,'%s\n%% TEST SHADOW\n%s\nend\n',shadows{k,2},shadows{k,3});
                fclose(fid);
            end
            addpath(testCase.ShadowDir,'-begin');
            rehash;
            testCase.addTeardown(@() localCleanUp(testCase.ShadowDir,testCase.TmpDir));
            for k = 1:size(shadows,1)
                testCase.assertEqual(fileparts(which(shadows{k,1})),testCase.ShadowDir);
            end
        end
    end

    methods (Test)
        function testPsyratRunStopsBeforeAnyEngine(testCase)
            for k = 1:size(testCase.Engines,1)
                [engine,name] = testCase.Engines{k,:};
                [id,reached] = localRun(testCase,localTable(''),'engine',engine);
                testCase.assertEqual(reached,{name},'control: complete data reach the engine');
                testCase.assertEqual(id,'test:engineReached');
                for g = 1:numel(testCase.Gaps)
                    [tbl,extra] = localTable(testCase.Gaps{g});
                    [id,reached] = localRun(testCase,tbl,'engine',engine,extra{:});
                    label = sprintf('engine %d, gap: %s',engine,testCase.Gaps{g});
                    testCase.verifyEqual(id,testCase.Ids{g},label);
                    testCase.verifyEmpty(reached,label);
                end
            end
        end

        function testOtherTestRetestDesignsStopToo(testCase)
            %the same rule for subject-level, difference, dynamic and gamma designs
            designs = {
                {'ssubjrel',2,'engine',1},                              'stan'
                {'diffest',2,'engine',1},                               'stan'
                {'diffest',2,'engine',3},                               'hmc'
                {'diffest',2,'diffrescor',2,'engine',1},                'stan'
                {'dim1col','dim','engine',1},                           'stan'
                {'dim1col','dim','engine',3},                           'hmc'
                {'dim1col','dim','diffest',2,'engine',1},               'stan'
                {'dim1col','dim','diffest',2,'engine',3},               'hmc'
                {'dim1col','dim','diffest',2,'ssubjrel',2,'engine',1},  'stan'
                {'family','gamma','engine',1},                          'stan'
                {'family','gamma','diffest',2,'engine',1},              'stan'};
            for k = 1:size(designs,1)
                [id,reached] = localRun(testCase,localTable(''),designs{k,1}{:});
                testCase.verifyEqual(reached,designs(k,2),sprintf('control %d: %s',k,id));
                for gap = {'apart','event','nobody','nobodyevent'}
                    [id,reached] = localRun(testCase,localTable(gap{1}),designs{k,1}{:});
                    label = sprintf('design %d, gap: %s',k,gap{1});
                    testCase.verifyEqual(id,testCase.Ids{strcmp(testCase.Gaps,gap{1})},label);
                    testCase.verifyEmpty(reached,label);
                end
            end
        end

        function testSetupScreenStopsBeforeAnyEngine(testCase)
            for k = 1:size(testCase.Engines,1)
                [engine,name] = testCase.Engines{k,:};
                [~,reached] = localAnalyze(testCase,'',engine);
                testCase.assertEqual(reached,{name},'control: complete data reach the engine');
                for g = 1:numel(testCase.Gaps)
                    [report,reached] = localAnalyze(testCase,testCase.Gaps{g},engine);
                    label = sprintf('engine %d, gap: %s',engine,testCase.Gaps{g});
                    testCase.verifyEmpty(reached,label);
                    testCase.verifySubstring(report,testCase.Words{g},label);
                end
            end
        end

        function testDirectCallStopsBeforeAnyEngine(testCase)
            for k = 1:size(testCase.Engines,1)
                [engine,name] = testCase.Engines{k,:};
                [id,reached] = localDirect(testCase,localTable(''),engine);
                testCase.assertEqual(reached,{name},['control: ' id]);
                for gap = {'file','group','apart','event','nobody','nobodyevent'}
                    [id,reached] = localDirect(testCase,localTable(gap{1}),engine);
                    want = 'preflight:singleOccasionLevel';
                    if startsWith(gap{1},'nobody'); want = 'preflight:noRepeatedParticipant'; end
                    testCase.verifyEqual(id,want,gap{1});
                    testCase.verifyEmpty(reached);
                end
            end
        end
    end
end

function [tbl,extra] = localTable(gap)
%6 participants in each of 2 groups, 2 events, 2 occasions, 3 trials; GAP names
%what has only one occasion ('apart': each group has one, but not the same).
%'selection' leaves the data whole and selects one. 'nobody': half of the
%participants came to the first occasion only, the others to the second only;
%'nobodyevent': so for one event.
[r,t,e,s,g] = ndgrid(1:3,1:2,1:2,1:6,1:2);
n = numel(r);
tbl = table(compose('g%ds%d',g(:),s(:)), 2 + mod(0.37*(1:n)',5), ...
    cellstr(char('A' + g(:) - 1)), compose('e%d',e(:)), compose('t%d',t(:)), ...
    0.3*s(:) + 0.5*g(:), 'VariableNames',{'id','meas','group','event','time','dim'});
extra = {};
second = t(:) == 2;
switch gap
    case 'file';      tbl(second,:) = [];
    case 'group';     tbl(second & g(:) == 2,:) = [];
    case 'apart';     tbl(second == (g(:) == 1),:) = [];
    case 'event';     tbl(second & e(:) == 2,:) = [];
    case 'nobody';    tbl(second == (s(:) <= 3),:) = [];
    case 'nobodyevent'; tbl(second == (s(:) <= 3) & e(:) == 2,:) = [];
    case 'selection'; extra = {'whichtimes',{'t1'}};
end
end

function [id,reached] = localCall(fcn)
%Run FCN without console output; the error id and the engines that were started.
global PSYRAT_TEST_ENGINE %#ok<GVMIS>
PSYRAT_TEST_ENGINE = {};
id = '';
ws = warning('off','all');
back = onCleanup(@() warning(ws));
try
    evalc('fcn()');
catch err
    id = err.identifier;
end
reached = PSYRAT_TEST_ENGINE;
end

function [id,reached] = localRun(testCase,tbl,varargin)
[id,reached] = localCall(@() psyrat_run('data',tbl,'idcol','id','meascol','meas', ...
    'groupcol','group','eventcol','event','timecol','time', ...
    'savepath',testCase.TmpDir,'savename','out.psyrat',varargin{:}));
end

function [id,reached] = localDirect(testCase,tbl,engine)
tbl = removevars(tbl,'dim');
tbl.Properties.Description = 'direct';
[id,reached] = localCall(@() psyrat_computevarcomp('data',tbl,'chains',2,'warmup',10, ...
    'sampling',10,'engine',engine,'cmdstanoutdir',testCase.TmpDir));
end

function [report,reached] = localAnalyze(testCase,gap,engine)
%Press Analyze on the setup screen; REPORT is the text of the error report.
global PSYRAT_TEST_IN %#ok<GVMIS>
folder = tempname(testCase.TmpDir);
mkdir(folder);
PSYRAT_TEST_IN = folder;
[tbl,extra] = localTable(gap);
writetable(tbl,fullfile(folder,'in.csv'));
cols = [tbl.Properties.VariableNames {'(none)'}];
at = @(name) find(strcmp(cols,name));
prefs = psyrat_defaults;
prefs.ver = psyrat_defineversion;
prefs.guis.fsize = psyrat_guifsize;
prefs.proc.engine = engine;
prefs.proc.inp = struct('id',at('id'),'meas',at('meas'),'group',at('group'), ...
    'event',at('event'),'time',at('time'),'dim1',numel(cols),'dim2',numel(cols), ...
    'weight',numel(cols),'whichgroups','','whichgroupscol',[],'whichevents','', ...
    'whicheventscol',[],'whichtimes','','whichtimescol',[]);
if ~isempty(extra)
    prefs.proc.inp.whichtimes = extra{2};
    prefs.proc.inp.whichtimescol = at('time');
end
close all force
figure('Tag','psyrat_gui','Visible','off'); %the screen reads PREFS only with a home screen open
[~,reached] = localCall(@() localOpenAndPress(prefs));
files = dir(fullfile(folder,'*.txt'));
testCase.assertNumElements(files,1,'one error report');
report = regexprep(fileread(fullfile(folder,files.name)),'\s+',' ');
end

function localOpenAndPress(prefs)
psyrat_startproc('psyrat_prefs',prefs);
button = findall(groot,'Style','pushbutton','String','Analyze');
callback = button.Callback;
callback{1}(button,[],callback{2:end});
end

function localCleanUp(shadowdir,tmpdir)
global PSYRAT_TEST_ENGINE PSYRAT_TEST_IN %#ok<GVMIS>
PSYRAT_TEST_ENGINE = {};
PSYRAT_TEST_IN = '';
close all force
rmpath(shadowdir);
rehash;
rmdir(shadowdir,'s');
rmdir(tmpdir,'s');
end
