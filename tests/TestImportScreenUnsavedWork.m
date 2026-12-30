classdef TestImportScreenUnsavedWork < PsyRATTestBase
    % New Project, Open Project and Back to Home discarded unsaved work
    % without a question (G230). The dialogs are stand-ins that answer from
    % appdata and count their calls; the buttons run their own callbacks.

    properties (Access = private)
        Fig
        Folder
    end

    methods (TestMethodSetup)
        function openScreen(testCase)
            fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            testCase.Folder = fixture.Folder;
            tools = fullfile(testCase.Folder,'tools');
            mkdir(tools);
            localWrite(tools,'questdlg',{'function a = questdlg(varargin)', ...
                's = getappdata(0,''psyrat_test_unsaved''); s.asked = s.asked + 1;', ...
                'setappdata(0,''psyrat_test_unsaved'',s); a = s.answer;','end'});
            localWrite(tools,'inputdlg',{'function a = inputdlg(prompt,varargin)', ...
                'if numel(prompt) == 1, a = {''Study''};', ...
                'else, a = {''Spec'',''0'',''500'',''1'',''positive''}; end','end'});
            localWrite(tools,'listdlg',{'function [k,ok] = listdlg(varargin)','k = 1; ok = 1;','end'});
            localWrite(tools,'uigetfile',{'function [f,p] = uigetfile(varargin)', ...
                's = getappdata(0,''psyrat_test_unsaved''); s.opened = s.opened + 1;', ...
                'setappdata(0,''psyrat_test_unsaved'',s); f = s.file; p = 0;', ...
                'if ischar(f), p = [s.folder filesep]; end','end'});
            localWrite(tools,'uiputfile',{'function [f,p] = uiputfile(varargin)', ...
                'f = ''study.psyratproj''; s = getappdata(0,''psyrat_test_unsaved''); p = s.folder;','end'});
            localWrite(tools,'psyrat_start',{'function psyrat_start(varargin)', ...
                's = getappdata(0,''psyrat_test_unsaved''); s.home = s.home + 1;', ...
                'setappdata(0,''psyrat_test_unsaved'',s);','end'});
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(tools));
            %the current folder comes before the path; it can hold the real psyrat_start
            testCase.applyFixture(matlab.unittest.fixtures.CurrentFolderFixture(testCase.Folder));
            setappdata(0,'psyrat_test_unsaved',struct('asked',0,'opened',0,'home',0,'file',0, ...
                'answer','Cancel','folder',testCase.Folder));
            testCase.addTeardown(@() rmappdata(0,'psyrat_test_unsaved'));
            testCase.addTeardown(@() close(findall(groot,'Tag','psyrat_import_gui')));
            psyrat_startimportscore();
            testCase.Fig = findall(groot,'Type','figure','Tag','psyrat_import_gui');
            testCase.assertNumElements(testCase.Fig,1);
        end
    end

    methods (Test)
        function testUnsavedChangesAreNotDiscardedWithoutAQuestion(testCase)
            testCase.press('New Project');
            testCase.press('Add Scoring Spec');
            id = testCase.projectId();
            testCase.verifyEqual(testCase.state().asked,0);
            %Cancel keeps the project and stops the button
            testCase.press('New Project');
            testCase.press('Open Project');
            testCase.press('Back to Home');
            s = testCase.state();
            testCase.verifyEqual([s.asked s.opened s.home],[3 0 0]);
            testCase.verifyEqual(testCase.projectId(),id);
            testCase.verifyTrue(isgraphics(testCase.Fig));
            %the other answer goes on
            s.answer = 'Discard Changes';
            setappdata(0,'psyrat_test_unsaved',s);
            testCase.press('Open Project');
            testCase.verifyEqual(testCase.state().opened,1);
            testCase.press('New Project');
            testCase.verifyNotEqual(testCase.projectId(),id);
            %an empty new project holds no work
            testCase.press('Back to Home');
            s = testCase.state();
            testCase.verifyEqual([s.asked s.home],[5 1]);
        end

        function testImportIsUnsavedWorkAndAnOpenedProjectIsNot(testCase)
            EPdata = struct('Fs',1000,'timeNames',0:4,'data',ones(2,5,2),'dataType','single_trial');
            EPdata.chanNames = {'Fz';'Cz'};
            EPdata.cellNames = {'c1';'c2'};
            EPdata.subNames = {'p1'};
            save(fullfile(testCase.Folder,'source.mat'),'EPdata');
            testCase.press('New Project');
            testCase.choose('source.mat');
            testCase.press('Import Source');
            testCase.press('New Project');
            testCase.verifyEqual(testCase.state().asked,1);
            testCase.press('Save Project');
            testCase.choose('study.psyratproj');
            testCase.press('Add Scoring Spec');
            s = testCase.state();
            s.answer = 'Discard Changes';
            setappdata(0,'psyrat_test_unsaved',s);
            testCase.press('Open Project');
            testCase.press('Back to Home');
            s = testCase.state();
            testCase.verifyEqual([s.asked s.home],[2 1]);
        end

        function testSavedProjectNeedsNoQuestion(testCase)
            testCase.press('New Project');
            testCase.press('Add Scoring Spec');
            testCase.press('Save Project');
            testCase.assertTrue(isfile(fullfile(testCase.Folder,'study.psyratproj')));
            testCase.press('Back to Home');
            s = testCase.state();
            testCase.verifyEqual([s.asked s.home],[0 1]);
        end
    end

    methods (Access = private)
        function press(testCase,label)
            button = findall(testCase.Fig,'Style','pushbutton','String',label);
            testCase.assertNumElements(button,1,label);
            feval(button.Callback,button,[]);
        end

        function choose(testCase,name)
            s = testCase.state();
            s.file = name;
            setappdata(0,'psyrat_test_unsaved',s);
        end

        function id = projectId(testCase)
            st = guidata(testCase.Fig);
            id = st.project.project_id;
        end

        function s = state(~)
            s = getappdata(0,'psyrat_test_unsaved');
        end
    end
end

function localWrite(folder,name,lines)
fid = fopen(fullfile(folder,[name '.m']),'w');
fprintf(fid,'%s\n',lines{:});
fclose(fid);
end
