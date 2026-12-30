classdef TestUpdaterInstallStage < matlab.unittest.TestCase
    % The updater unpacked into the current folder and moved whatever was
    % called PsyRAT there, so an installation in that folder was mixed with the
    % new version and moved away (G192). Download, dialogs and release check
    % are stand-ins. The updater takes the folder of the old psyrat_start off
    % the path, which is the folder of the stand-ins here, so the archive
    % carries its own stand-ins for the two functions called after that.

    properties (Access = private)
        Work
        Target
    end

    methods (TestMethodSetup)
        function prepare(testCase)
            fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            root = fixture.Folder;
            testCase.Work = fullfile(root,'work'); mkdir(testCase.Work);
            testCase.Target = fullfile(root,'target'); mkdir(testCase.Target);
            source = fullfile(root,'source','PsyRAT'); mkdir(source);
            tools = fullfile(root,'tools'); mkdir(tools);
            start = {'function psyrat_start(varargin)', ...
                's = getappdata(0,''psyrat_test_updater''); s.calls{end+1} = ''start'';', ...
                'setappdata(0,''psyrat_test_updater'',s);','end'};
            keep = {'function psyrat_savepath_safe(varargin)','end'};
            for folder = {source,tools}
                localWrite(folder{1},'psyrat_start',start);
                localWrite(folder{1},'psyrat_savepath_safe',keep);
            end
            localWrite(source,'new_version',{'%new'});
            zip(fullfile(root,'asset.zip'),'PsyRAT',fullfile(root,'source'));
            localWrite(tools,'psyrat_checkgithubreleases',{'function info = psyrat_checkgithubreleases(varargin)', ...
                'info = struct(''statusCode'',0,''latestReleaseAssetURL'',''none'',''latestReleaseVersion'',''9.9.9'', ...', ...
                '''latestReleaseTag'',''v9.9.9'',''latestReleaseURL'',''none'',''message'','''');','end'});
            localWrite(tools,'uiputfile',{'function [f,p] = uiputfile(varargin)', ...
                's = getappdata(0,''psyrat_test_updater''); f = ''PsyRAT''; p = [s.target filesep];','end'});
            localWrite(tools,'websave',{'function out = websave(name,varargin)', ...
                's = getappdata(0,''psyrat_test_updater''); s.calls{end+1} = ''download'';', ...
                'setappdata(0,''psyrat_test_updater'',s); out = name;', ...
                'if isempty(fileparts(out)), out = fullfile(pwd,out); end', ...
                'copyfile(s.asset,out);','end'});
            localWrite(tools,'errordlg',{'function h = errordlg(message,varargin)', ...
                's = getappdata(0,''psyrat_test_updater''); s.calls{end+1} = ''dialog'';', ...
                's.message = strjoin(cellstr(message),'' ''); setappdata(0,''psyrat_test_updater'',s); h = [];','end'});
            %the fixture restores the path that the updater changes
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(tools));
            testCase.applyFixture(matlab.unittest.fixtures.CurrentFolderFixture(testCase.Work));
            setappdata(0,'psyrat_test_updater',struct('calls',{{}},'message','', ...
                'target',testCase.Target,'asset',fullfile(root,'asset.zip')));
            testCase.addTeardown(@() rmappdata(0,'psyrat_test_updater'));
            old = path;
            testCase.addTeardown(@() path(old));
        end
    end

    methods (Test)
        function testInstallationInTheCurrentFolderStaysAsItIs(testCase)
            old = fullfile(testCase.Work,'PsyRAT'); mkdir(old);
            localWrite(old,'old_version',{'%old'});
            psyrat_updatepsyrat;
            testCase.verifyEqual(localNames(old),{'old_version.m'});
            new = fullfile(testCase.Target,'PsyRAT_v9.9.9');
            testCase.verifyTrue(isfile(fullfile(new,'new_version.m')));
            testCase.verifyFalse(isfile(fullfile(new,'old_version.m')));
            testCase.verifyEqual(localNames(testCase.Work),{'PsyRAT'});
            testCase.verifyEqual(localNames(testCase.Target),{'PsyRAT_v9.9.9'});
            s = getappdata(0,'psyrat_test_updater');
            testCase.verifyEqual(s.calls,{'download','start'});
        end

        function testExistingDestinationIsRefused(testCase)
            new = fullfile(testCase.Target,'PsyRAT_v9.9.9'); mkdir(new);
            localWrite(new,'mine',{'%mine'});
            psyrat_updatepsyrat;
            s = getappdata(0,'psyrat_test_updater');
            testCase.verifyEqual(s.calls,{'start','dialog'});
            testCase.verifySubstring(s.message,'PsyRAT_v9.9.9');
            testCase.verifyEqual(localNames(new),{'mine.m'});
            testCase.verifyEmpty(localNames(testCase.Work));
        end
    end
end

function names = localNames(folder)
found = dir(folder);
names = {found(~startsWith({found.name},'.')).name};
end

function localWrite(folder,name,lines)
fid = fopen(fullfile(folder,[name '.m']),'w');
fprintf(fid,'%s\n',lines{:});
fclose(fid);
end
