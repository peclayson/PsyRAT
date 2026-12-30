classdef TestV240DivergenceCounts < PsyRATTestBase
    % Record-only tests. No fit or graphical viewer.
    methods (Test)
        function validatesHeadersAndAggregateOnlyRecords(t)
            for value = {0,11,int32(11),sparse(11)}
                count = full(double(value{1}));
                checkResolution(t, localRel(localTable(value{1})), count, count, false);
                checkResolution(t, localRel([],value{1}), count, count, false);
                checkResolution(t, localRel(localTable(),value{1}), count, count, false);
            end
            for value = {-1,.5,Inf,1+2i,NaN,'11',[1 2],[],true}
                checkResolution(t, localRel(localTable(value{1})), NaN, NaN, false);
                checkResolution(t, localRel([],value{1}), NaN, NaN, false);
            end
            checkResolution(t, localRel({localTable(4),localTable(0),localTable(7)}),11,11,false);
        end

        function incompleteTotalsKeepKnownPositives(t)
            for unavailable = {localTable(),localTable(NaN),localTable(-1),[],'bad table'}
                data = {localTable(11),unavailable{1},localTable(0)};
                [known, complete] = psyrat_total_divergences(data);
                t.verifyEqual(known,11);
                t.verifyFalse(complete);
                for rel = {localRel(data),localRel(data,11),localRel(data,20)}
                    checkResolution(t,rel{1},NaN,11,false);
                    [msg,ack] = psyrat_convergence_notice(rel{1});
                    t.verifyTrue(ack);
                    t.verifySubstring(msg,'Sampling produced at least 11 divergent transition(s).');
                end
            end
            checkResolution(t,localRel({localTable(0),localTable(NaN)},0),NaN,0,false);
            checkResolution(t,localRel(localTable(NaN),0),NaN,NaN,false);
            checkResolution(t,localRel(42,0),NaN,NaN,false);
        end

        function staleConflictingAggregateIsUnassessed(t)
            checkResolution(t,localRel(localTable(11),11),11,11,false);
            checkResolution(t,localRel(localTable(11),Inf),11,11,false);
            checkResolution(t,localRel(localTable(11),0),NaN,11,true);
            checkResolution(t,localRel(localTable(0),11),NaN,0,true);
            checkResolution(t,localRel({localTable(11),localTable(NaN)},0),NaN,11,true);
            [msg,ack] = psyrat_convergence_notice(localRel(localTable(0),11));
            t.verifyTrue(ack);
            t.verifySubstring(msg,'disagrees with the per-fit counts');
            t.verifyFalse(contains(msg,'Sampling produced 11'));
        end

        function unverifiedSavedPositiveIsDisclosed(t)
            for data = {localTable(NaN), {localTable(NaN),localTable(0)}, localTable(0)}
                rel = localRel(data{1},11);
                [total,known,~,recorded] = psyrat_result_divergences(rel);
                t.verifyTrue(isnan(total));
                t.verifyTrue(isnan(known) || known == 0);
                t.verifyEqual(recorded,11);
                [msg,ack] = psyrat_convergence_notice(rel);
                t.verifyTrue(ack);
                t.verifySubstring(msg,'not assessed for the full run');
                t.verifySubstring(msg,'saved count of 11 divergent transitions could not be verified');
                t.verifyFalse(contains(msg,'Sampling produced'));
                lines = psyrat_provenance_lines(struct('rel',rel));
                t.verifyTrue(any(contains(lines,'saved count of 11 divergent transitions could not be verified')));
            end
        end

        function malformedFitGridsDoNotBecomeSingleTables(t)
            grid = {localTable(11),localTable(0); localTable(3),[]};
            checkResolution(t,localRel(grid),NaN,14,false);
            grid = [grid,grid];
            grid{1,4} = 0;
            checkResolution(t,localRel(grid),NaN,28,false);
            checkResolution(t,localRel(num2cell(zeros(2,4))),NaN,NaN,false);
        end

        function nativeResultsStayUnassessed(t)
            for engine = {'hmc','fitlme'}
                data = localTable();
                if strcmp(engine{1},'hmc')
                    data(1,4:8) = {[], 'accept_ratio', .79, .72, struct()};
                end
                rel = localRel(data,11);
                rel.engine = engine{1};
                checkResolution(t,rel,NaN,NaN,false);
                [~,ack] = psyrat_convergence_notice(rel);
                t.verifyFalse(ack);
            end
        end

        function aSumBeyondExactDoubleIntegersIsUnassessed(t)
            checkResolution(t,localRel({localTable(flintmax),localTable(1)}),NaN,flintmax,false);
            checkResolution(t,localRel(localTable(uint64(flintmax)+uint64(1))),NaN,NaN,false);
        end

        function actualMixedReportNoticeSaveAndSidecarAgree(t)
            fixture = t.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            folder = fixture.Folder;
            psyrat_data = PsyRATTestDataFactory.makeICSummaryData();
            psyrat_data.rel.family = 'gamma';
            psyrat_data.rel.engine = 'cmdstan';
            psyrat_data.rel.nchains = 4;
            psyrat_data.rel.out.conv.data = {localTable(0),localTable(11),localTable(NaN)};
            psyrat_data.rel = psyrat_checkconv(psyrat_data.rel);
            psyrat_data.rel.out.conv.ndivergent = 11; % Old partial aggregate.
            psyrat_data.proc.savepath = folder;
            psyrat_data.proc.savename = 'mixed.psyrat';
            file = fullfile(folder,psyrat_data.proc.savename);

            psyrat_save_result(file,psyrat_data);
            loaded = load(file,'-mat');
            reopened = loaded.psyrat_data;
            t.verifyTrue(isequaln(reopened,psyrat_data));
            t.verifyEqual(reopened.rel.out.conv.converged,1);
            t.verifyEqual(reopened.rel.out.conv.final_inference,'unassessed');

            fresh = psyrat_report(psyrat_data);
            report = psyrat_report(reopened,'outdir',folder,'format','csv');
            t.verifyTrue(isequaln(report.tables,fresh.tables));
            assertIncompleteHeader(t,strjoin(report.provenance,newline));
            t.assertNotEmpty(report.files);
            for k = 1:numel(report.files)
                assertIncompleteHeader(t,fileread(report.files{k}));
            end
            [msg,ack] = psyrat_convergence_notice(reopened.rel);
            t.verifyTrue(ack);
            t.verifySubstring(msg,'Sampling produced at least 11 divergent transition(s).');
            t.verifySubstring(msg,'Divergent transitions: not assessed');
            t.verifyEqual(msg,psyrat_convergence_notice(psyrat_data.rel));

            txt = fileread(psyrat_write_runconfig(reopened,psyrat_defaults()));
            t.verifyNotEmpty(regexp(txt,'"ndivergent"\s*:\s*null','once'));
            cfg = jsondecode(txt);
            t.verifyFalse(cfg.diagnostics.ndivergent_complete);
            t.verifyFalse(cfg.diagnostics.ndivergent_conflict);
            t.verifyEqual(cfg.diagnostics.ndivergent_known,11);
            t.verifyEqual(cfg.diagnostics.ndivergent_saved,11);
            t.verifyEqual(cfg.diagnostics.converged,1);
            t.verifyEqual(cfg.diagnostics.final_inference,'unassessed');
        end
    end
end

function table = localTable(varargin)
table = {'name','n_eff','r_hat'; 'mu',120,1.00};
if nargin > 0
    table{1,4} = varargin{1};
end
end

function rel = localRel(data,varargin)
rel = struct('engine','cmdstan');
rel.out.conv = struct('converged',1);
if ~isequal(data,[])
    rel.out.conv.data = data;
end
if nargin > 1
    rel.out.conv.ndivergent = varargin{1};
end
end

function checkResolution(t,rel,total,known,conflict)
[actual,lower,disagreement] = psyrat_result_divergences(rel);
t.verifyTrue(isequaln(actual,total));
t.verifyTrue(isequaln(lower,known));
t.verifyEqual(disagreement,conflict);
lines = psyrat_provenance_lines(struct('rel',rel));
header = lines(startsWith(lines,'Divergent transitions:'));
t.assertNumElements(header,1);
if isnan(total)
    t.verifySubstring(header{1},'Divergent transitions: not assessed');
    if known > 0
        t.verifySubstring(header{1},sprintf('at least %.0f recorded',known));
    end
else
    t.verifyEqual(header{1},sprintf('Divergent transitions: %.0f',total));
end
t.verifyEqual(any(contains(lines,'disagrees with the per-fit counts')),conflict);
end

function assertIncompleteHeader(t,text)
t.verifySubstring(text,'Divergent transitions: not assessed (at least 11 recorded)');
t.verifyFalse(contains(text,'Divergent transitions: 11'));
end
