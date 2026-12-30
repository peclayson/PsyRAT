classdef TestDefaultPriorsForMeans < PsyRATTestBase
    %Default priors for means, changed in 0.1.2-beta (owner ruling, 2026-12-23).
    %
    %Gaussian difference scores: the mean of each event is normal around zero. Its
    %SD was 5 (10 in analysis 9), which event means of scalp ERPs can exceed several
    %times over; it is now 100, as in analyses 1 to 4 and 23.
    %Analyses 5 and 24: the mean had a flat prior; it is now normal around the mean
    %of the scores, with SD 100 (priors.trt.mu).
    %
    %The Stan programs at the defaults are pinned by the golden files
    %(TestStanModelSnapshots). This class pins what those cannot show: that the
    %native engine holds the same defaults, that its test-retest model has the new
    %prior, that a value of the user's own reaches analyses 5 and 24, and that a
    %result fitted before the change is not exported as one with custom priors.

    methods (Test)

        function testEveryPriorForAMeanHasAnSdOf100(testCase)
            p = psyrat_default_priors();
            testCase.verifyEqual(p.single.mu, 100);     %analyses 1 to 4 and 23
            testCase.verifyEqual(p.trt.mu, 100);        %analyses 5 and 24
            testCase.verifyEqual(p.diff.b, 100);        %difference scores, one occasion
            testCase.verifyEqual(p.diff_trt.b, 100);    %difference scores over occasions
            testCase.verifyEqual(p.dod.b_cell, 100);    %analysis 9
        end

        function testAnalyses5And24PlaceTheMeanAroundTheScores(testCase)
            %Both programs take the prior from priors.trt.mu, at the default and
            %with a value of the user's own.
            for splits = [1 3]
                stan = localEmittedProgram(testCase, splits, struct());
                testCase.verifyEqual(count(stan, 'pop_int ~ normal(mean(meas),100);'), 1, ...
                    sprintf('splits = %d, default', splits));
                stan = localEmittedProgram(testCase, splits, struct('trt', struct('mu', 33)));
                testCase.verifyEqual(count(stan, 'pop_int ~ normal(mean(meas),33);'), 1, ...
                    sprintf('splits = %d, own value', splits));
            end
        end

        function testNativeEngineHoldsTheSameDefaults(testCase)
            %psyrat_native_hmc repeats the defaults, for callers that pass no
            %priors. Read every copy from its source and compare it with
            %psyrat_default_priors, so that a changed default cannot leave a copy
            %behind.
            d = psyrat_default_priors();
            src = fileread(which('psyrat_native_hmc'));
            src = regexprep(src, '\.\.\.[^\n]*\n\s*', ' ');   %join continued lines

            copies = regexp(src, 'P = (struct\(''b'',\d+,''b_sigma'',\d+,''sd_id''.*?\));', 'tokens');
            testCase.verifyNumElements(copies, 8);
            for i = 1:numel(copies)
                p = eval(copies{i}{1});
                for f = fieldnames(p)'
                    testCase.verifyEqual(p.(f{1}), d.diff.(f{1}), ...
                        sprintf('copy %d, priors.diff.%s', i, f{1}));
                end
            end

            copies = regexp(src, 'Pb = (\d+); Pbs = (\d+);', 'tokens');
            testCase.verifyNumElements(copies, 5);
            for i = 1:numel(copies)
                testCase.verifyEqual(str2double(copies{i}), ...
                    [d.diff_trt.b, d.diff_trt.b_sigma], sprintf('priors.diff_trt, copy %d', i));
            end

            copies = regexp(src, 'P = (struct\(''b_cell''.*?\));', 'tokens');
            testCase.verifyNumElements(copies, 1);
            testCase.verifyEqual(eval(copies{1}{1}), d.dod);

            copies = regexp(src, 'm\.mu_scale = (\d+);', 'tokens');
            testCase.verifyNumElements(copies, 1);
            testCase.verifyEqual(str2double(copies{1}), d.trt.mu);
        end

        function testNativeTestRetestMeanHasThePrior(testCase)
            %The log posterior of the native test-retest model contains a normal
            %prior for the mean, placed at the mean of all scores. Two models that
            %differ only in its SD must therefore differ by exactly that term; with
            %a flat prior they would be equal. The data are unbalanced, so that the
            %mean of all scores is not the average of the participants' means.
            data = localUnbalancedRetestData();
            [narrow, start] = localNativeLogPosterior(testCase, data, struct('mu', 2));
            wide = localNativeLogPosterior(testCase, data, struct('mu', 100));
            default = localNativeLogPosterior(testCase, data, struct());
            for away = [0 3]
                theta = start;
                theta(1) = mean(data.meas) + away;   %the first parameter is the mean
                testCase.verifyEqual(narrow(theta) - wide(theta), ...
                    -0.5*away^2*(1/2^2 - 1/100^2), 'AbsTol', 1e-8);
                testCase.verifyEqual(default(theta), wide(theta), ...
                    'without a value the engine must use the default');
            end
        end

        function testExportHeaderNamesTheEarlierDefault(testCase)
            %A result saved before the change stores the earlier values and no
            %trt.mu. Its header names the earlier prior where the analysis reads it
            %and is unchanged elsewhere.
            before = localPriorsOfVersion011();
            earlier = 'Priors: PsyRAT defaults before version 0.1.2-beta (%s)';
            sd = [sprintf(earlier, 'mean of each event: normal with mean 0 and SD %d')];
            flat = sprintf(earlier, 'mean of the scores: flat');
            same = 'Priors: PsyRAT defaults';
            cases = { ...
                'ic', same; 'ic_sserrvar', same; 'ic_splits', same; ...
                'ic_dynrel', same; 'ic_dynrel_trt', same; 'trt_sserrvar', same; ...
                'trt', flat; 'trt_splits', flat; ...
                'ic_diff', sprintf(sd, 5); 'ic_diff_sserrvar', sprintf(sd, 5); ...
                'trt_diff', sprintf(sd, 5); 'ic_dodiff', sprintf(sd, 10); ...
                'ic_diff_dynrel', sprintf(sd, 5); 'ic_diff_dynrel_sserrvar_trt', sprintf(sd, 5); ...
                'ic_dodiff_dynrel_sserrvar', sprintf(sd, 5); ...
                'ic_dodiff_dynrel_sserrvar_trt', sprintf(sd, 5)};
            for i = 1:size(cases, 1)
                rel = struct('analysis', cases{i, 1}, 'engine', 'cmdstan', 'priors', before);
                testCase.verifyEqual(localPriorsLine(rel), cases{i, 2}, cases{i, 1});
                rel.priors = psyrat_default_priors();
                testCase.verifyEqual(localPriorsLine(rel), same, cases{i, 1});
                rel.priors = before;
                rel.priors.single.sig_u = 41;
                testCase.verifyTrue(startsWith(localPriorsLine(rel), 'Priors: custom'), cases{i, 1});
            end

            %Only the value that the analysis reads counts: analysis 7 reads diff.b,
            %analysis 10 reads diff_trt.b.
            for own = {{'ic_diff', 'diff'}, {'trt_diff', 'diff_trt'}}
                rel = struct('analysis', own{1}{1}, 'engine', 'cmdstan', 'priors', before);
                rel.priors.(own{1}{2}).b = 100;
                testCase.verifyEqual(localPriorsLine(rel), same, own{1}{1});
            end

            %A gamma result reads none of these priors. Its earlier default is the
            %fixed center of the mean score (TestGammaPriorCenter), and the header
            %names that alone; under today's defaults it names nothing.
            for name = {'trt', 'ic_diff', 'trt_diff', 'ic_dodiff'}
                rel = struct('analysis', name{1}, 'engine', 'cmdstan', ...
                    'family', 'gamma', 'priors', before);
                testCase.verifyEqual(localPriorsLine(rel), ...
                    sprintf(earlier, 'prior center of the mean score fixed at 5.5'), name{1});
                rel.priors = psyrat_default_priors();
                testCase.verifyEqual(localPriorsLine(rel), same, name{1});
            end

            %One event or one pair shown from analysis 9 was fitted by analysis 9.
            %Results saved before priors.dod existed were fitted with the same SD of 10.
            for shown = {'ic', 'ic_diff'}
                rel = struct('analysis', shown{1}, 'dod_virtual_source', 'ic_dodiff', ...
                    'engine', 'cmdstan', 'priors', before);
                testCase.verifyEqual(localPriorsLine(rel), sprintf(sd, 10), shown{1});
                rel.priors = rmfield(before, 'dod');
                testCase.verifyEqual(localPriorsLine(rel), sprintf(sd, 10), shown{1});
            end

            %A result that does not name its analysis is still compared.
            for stored = {before, psyrat_default_priors()}
                testCase.verifyEqual(localPriorsLine( ...
                    struct('engine', 'cmdstan', 'priors', stored{1})), same);
            end

            %A value that was never a default is custom, in the analysis that reads
            %it and in one that does not.
            for own = {{'trt', 'mu', 50, 'trt'}, {'diff', 'b', 7, 'ic_diff'}, ...
                    {'diff_trt', 'b', 7, 'trt_diff'}, {'dod', 'b_cell', 5, 'ic_dodiff'}}
                for name = {own{1}{4}, 'ic'}
                    rel = struct('analysis', name{1}, 'engine', 'cmdstan', 'priors', before);
                    rel.priors.(own{1}{1}).(own{1}{2}) = own{1}{3};
                    testCase.verifyTrue(startsWith(localPriorsLine(rel), 'Priors: custom'), ...
                        [own{1}{1} ' in ' name{1}]);
                end
            end
        end

    end
end

function p = localPriorsOfVersion011()
%The default priors that 0.1.0-beta and 0.1.1-beta stored with every result.
p = psyrat_default_priors();
p.trt = rmfield(p.trt, 'mu');
p.diff.b = 5;
p.diff_trt.b = 5;
p.dod.b_cell = 10;
p.gamma = rmfield(p.gamma, {'dynamic_trt_tail_scale', ...
    'dynamic_trt_occ_sd_family', 'dynamic_trt_occ_sd_scale'});
p.gamma.mu_center = log(5.5);
p.gamma.sigma_center = log(5.5) + 0.5*log(2/18);
end

function line = localPriorsLine(rel)
%The one line of the export header that describes the priors.
lines = psyrat_provenance_lines(struct('rel', rel));
line = lines{startsWith(lines, 'Priors: ')};
end

function stan = localEmittedProgram(testCase, splits, priors)
%The Stan program of analysis 5 (splits = 1) or 24 (splits = 3). The emit hook
%stops the run before CmdStan is called.
file = [tempname '.stan'];
setenv('PSYRAT_EMIT_MODEL_FILE', file);
restore = onCleanup(@() setenv('PSYRAT_EMIT_MODEL_FILE', '')); %#ok<NASGU>
outdir = tempname;
mkdir(outdir);
testCase.addTeardown(@() rmdir(outdir, 's'));
[row, occ, id] = ndgrid(1:4, 1:2, 1:6);      %6 participants, 2 occasions, 4 rows
tbl = table(compose('s%d', id(:)), 0.1*row(:) + 0.3*occ(:) + 0.5*id(:), ...
    compose('t%d', occ(:)), 'VariableNames', {'id', 'meas', 'time'});
if splits == 3
    tbl.weight = 8 + 4*mod((0:height(tbl)-1)', 7);   %trials per split
end
args = {'data', tbl, 'chains', 1, 'warmup', 1, 'sampling', 1, 'seed', 12345, ...
    'showgui', 0, 'verbose', 1, 'cmdstanoutdir', outdir, 'sserrvar', 1, ...
    'diffest', 1, 'diffwpcov', 1, 'diffrescor', 1, 'splits', splits, 'priors', priors};
testCase.assertError(@() psyrat_computevarcomp(args{:}), 'PsyRAT:emitModelOnly');
stan = fileread(file);
delete(file);
end

function data = localUnbalancedRetestData()
%Two occasions. Participant 1 has 8 trials per occasion and scores near 20, the
%other four have 2 trials and scores near 0.
rows = zeros(0, 3);
for id = 1:5
    for occ = 1:2
        for trl = 1:(2 + 6*(id == 1))
            rows(end+1, :) = [id occ trl]; %#ok<AGROW>
        end
    end
end
data = struct('NOBS', size(rows, 1), 'NSUB', 5, 'NOCC', 2, 'NTRL', 8);
data.id = rows(:, 1);
data.occ = rows(:, 2);
data.trl = rows(:, 3);
[~, ~, data.trlxid] = unique(rows(:, [3 1]), 'rows');
[~, ~, data.occxid] = unique(rows(:, [2 1]), 'rows');
[~, ~, data.trlxocc] = unique(rows(:, [3 2]), 'rows');
data.NTID = max(data.trlxid);
data.NOID = max(data.occxid);
data.NTO = max(data.trlxocc);
data.meas = 20*(data.id == 1) + sin(1.7*(1:data.NOBS)');
end

function [logp, start] = localNativeLogPosterior(testCase, data, trt)
%The log posterior that psyrat_native_hmc hands to its sampler, and the starting
%point. A stand-in for the sampler stores both and stops the run.
folder = tempname;
mkdir(folder);
fid = fopen(fullfile(folder, 'psyrat_hmc_sample.m'), 'w');
fprintf(fid, '%s\n', 'function [draws, conv] = psyrat_hmc_sample(logp, start, varargin)', ...
    'setappdata(0, ''TestDefaultPriorsForMeans'', {logp, start});', ...
    'error(''TestDefaultPriorsForMeans:stop'', ''stored'');', 'end');
fclose(fid);
addpath(folder, '-begin');
remove = onCleanup(@() localRemove(folder)); %#ok<NASGU>
testCase.assertError(@() psyrat_native_hmc( ...
    struct('key', 'trt', 'priors', struct('trt', trt)), data, 12345, 1, 50, 50, ...
    struct('hmc_gradient', 'numer')), 'TestDefaultPriorsForMeans:stop');
stored = getappdata(0, 'TestDefaultPriorsForMeans');
rmappdata(0, 'TestDefaultPriorsForMeans');
[logp, start] = stored{:};
end

function localRemove(folder)
rmpath(folder);
rmdir(folder, 's');
end
