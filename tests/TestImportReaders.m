classdef TestImportReaders < PsyRATTestBase
    % What the import readers take from a file and what they say about it
    % (G85, G189, G231, G233). EEGLAB is not installed here: a stand-in
    % pop_loadset returns the EEG structure that the test saved.

    properties (Access = private)
        Folder
    end

    methods (TestMethodSetup)
        function standIn(testCase)
            fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            testCase.Folder = fixture.Folder;
            tools = fullfile(testCase.Folder,'tools');
            mkdir(tools);
            localWrite(fullfile(tools,'pop_loadset.m'),{'function EEG = pop_loadset(file)', ...
                's = load(''-mat'',file); EEG = s.EEG;','end'});
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(tools));
        end
    end

    methods (Test)
        function testStatedAverageIsNotReadAsSingleTrials(testCase)
            % G189: averages of two cells and three participants were six trials.
            EPdata = localEP(2,3);
            EPdata.dataType = 'average';
            [project,report] = testCase.import(EPdata,'EPdata','.mat');
            testCase.verifyFalse(report.single_trial_available);
            testCase.verifyTrue(report.average_available);
            testCase.verifyNumElements(report.warnings,1);
            spec = psyrat_scoring_spec_create('name','Mean','method','time_window_mean_amplitude', ...
                'window_start_ms',0,'window_end_ms',4,'channel_selector',1);
            project = psyrat_project_add_scoring_spec('project',project,'spec',spec);
            testCase.verifyError(@() psyrat_project_score('project',project,'spec_id',spec.spec_id), ...
                'psyrat_scoring:singleTrialRequired');
        end

        function testMissingDataTypeIsGuessedWithAWarning(testCase)
            EPdata = localEP(2,3);
            [project,report] = testCase.import(EPdata,'EPdata','.mat');
            testCase.verifyEqual(height(project.canonical.trial_table),6);
            testCase.verifyNumElements(report.warnings,1);
            testCase.verifySubstring(report.warnings{1},'dataType');
            EPdata.dataType = 'single_trial';
            [~,report] = testCase.import(EPdata,'EPdata','.mat');
            testCase.verifyEmpty(report.warnings);
        end

        function testMissingEpTimesAreNamed(testCase)
            EPdata = localEP(2,1);
            EPdata.dataType = 'single_trial';
            EPdata.timeNames = [];
            [~,report] = testCase.import(EPdata,'EPdata','.mat');
            testCase.verifyNumElements(report.warnings,1);
            testCase.verifySubstring(report.warnings{1},'0 ms');
        end

        function testEventsWithoutEpochsAreNotMatchedByPosition(testCase)
            % G233: three trials with six events took the first three labels.
            EEG = localEEG(3);
            EEG.event = struct('type',{'fix','go','fix','stop','fix','go'});
            testCase.verifyError(@() testCase.import(EEG,'EEG','.set'),'psyrat_import:eeglabNoEpochEvents');
            %one event for each trial: used, with a warning
            EEG.event = struct('type',{'go','stop','go'});
            [project,report] = testCase.import(EEG,'EEG','.set');
            testCase.verifyEqual(cellstr(project.canonical.trial_table.event_id),{'go';'stop';'go'});
            testCase.verifyNumElements(report.warnings,1);
            testCase.verifySubstring(report.warnings{1},'position');
            %the events say which epoch they belong to, and one epoch has none
            EEG.event = struct('type',{'fix','go','go'},'epoch',{1,1,2});
            testCase.verifyError(@() testCase.import(EEG,'EEG','.set'),'psyrat_import:eeglabNoEpochEvents');
            %no event at all: blank labels, as before
            EEG.event = [];
            [project,report] = testCase.import(EEG,'EEG','.set');
            testCase.verifyTrue(all(strlength(string(project.canonical.trial_table.event_id))==0));
            testCase.verifyEmpty(report.warnings);
        end

        function testMarkedEpochsAreCountedAndNamed(testCase)
            % G85, ruling 14: the marked epochs are scored, and the import says so.
            EEG = localEEG(3);
            EEG.epoch = struct('eventtype',{'go','stop','go'});
            EEG.reject = struct('rejmanual',[0 1 0],'rejthresh',[0 1 1], ...
                'rejmanualcol',[1 1 .783],'rejmanualE',ones(2,3),'rejkurt',[]);
            [project,report] = testCase.import(EEG,'EEG','.set');
            testCase.verifyEqual(height(project.canonical.trial_table),3);
            testCase.verifyNumElements(report.warnings,1);
            testCase.verifySubstring(report.warnings{1},'2 of 3 epochs');
            EEG.reject.rejmanual = [0 0 0];
            EEG.reject.rejthresh = [];
            [~,report] = testCase.import(EEG,'EEG','.set');
            testCase.verifyEmpty(report.warnings);
        end

        function testErplabFileWithOneBin(testCase)
            % G233: MATLAB drops the last dimension of a file with one bin.
            ERP = struct('bindata',reshape(1:10,2,5),'times',0:10:40,'srate',100);
            [project,report] = testCase.import(ERP,'ERP','.erp');
            testCase.verifyTrue(report.average_available);
            testCase.verifyEqual(project.canonical.averaged_reference.signals,ERP.bindata);
            ERP.bindata = ones(2,5,2,2);
            testCase.verifyError(@() testCase.import(ERP,'ERP','.erp'),'psyrat_import:erplabShape');
        end

        function testInterruptedSaveKeepsTheProjectFile(testCase)
            % G231: the only project file was written over in place.
            file = fullfile(testCase.Folder,'study.psyratproj');
            project = psyrat_project_new('name','First');
            psyrat_project_save('project',project,'file',file);
            before = dir(file);
            tools = fullfile(testCase.Folder,'broken');
            mkdir(tools);
            localWrite(fullfile(tools,'save.m'),{'function save(file,varargin)', ...
                'fid = fopen(file,''w''); fprintf(fid,''half''); fclose(fid);', ...
                'error(''test:save'',''interrupted'');','end'});
            broken = testCase.applyFixture(matlab.unittest.fixtures.PathFixture(tools));
            testCase.assertTrue(startsWith(which('save'),tools));
            project.name = 'Second';
            testCase.verifyError(@() psyrat_project_save('project',project,'file',file),'test:save');
            broken.teardown();
            after = dir(file);
            testCase.verifyEqual(after.bytes,before.bytes);
            loaded = psyrat_project_load('file',file);
            testCase.verifyEqual(loaded.name,'First');
            testCase.verifyEmpty(dir(fullfile(testCase.Folder,'*.mat')));
            %and a good save replaces it and leaves nothing else behind
            files = numel(dir(testCase.Folder));
            psyrat_project_save('project',project,'file',file);
            loaded = psyrat_project_load('file',file);
            testCase.verifyEqual(loaded.name,'Second');
            testCase.verifyNumElements(dir(testCase.Folder),files);
        end

        function testInstallerNamesTheFolderLeftBehind(testCase)
            % G231: an interrupted install blocked the next one without a name.
            pin = mstan.cmdstan_release_pin();
            folder = fullfile(testCase.Folder,['cmdstan-' pin.version '.psyrat-install']);
            mkdir(folder);
            err = [];
            try
                psyrat_install_cmdstan240(testCase.Folder);
            catch err
            end
            testCase.assertNotEmpty(err);
            testCase.verifyEqual(err.identifier,'CmdStan:installBusy');
            testCase.verifySubstring(err.message,'.psyrat-install');
            testCase.verifySubstring(err.message,'delete');
            testCase.verifyTrue(isfolder(folder));
        end
    end

    methods (Access = private)
        function [project,report] = import(testCase,value,name,ext)
            file = [tempname(testCase.Folder) ext];
            data.(name) = value;
            save(file,'-struct','data','-v7');
            project = psyrat_project_new('name','Readers');
            [project,report] = psyrat_project_import_file('project',project,'file',file);
        end
    end
end

function EPdata = localEP(ncell,nsub)
%channels x samples x cells x participants
EPdata = struct('Fs',1000,'timeNames',0:4,'data',ones(2,5,ncell,nsub));
EPdata.chanNames = {'Fz';'Cz'};
EPdata.cellNames = arrayfun(@(k) sprintf('cell%d',k),(1:ncell)','UniformOutput',false);
EPdata.subNames = arrayfun(@(k) sprintf('sub%d',k),(1:nsub)','UniformOutput',false);
end

function EEG = localEEG(ntrials)
EEG = struct('data',ones(2,5,ntrials),'srate',100,'times',0:10:40,'subject','s1');
end

function localWrite(file,lines)
fid = fopen(file,'w');
fprintf(fid,'%s\n',lines{:});
fclose(fid);
end
