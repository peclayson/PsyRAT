classdef TestDOccasionNotice < PsyRATTestBase
    methods (Test)
        function testFittedCountsAndCoefficientKinds(t)
            rel = struct('analysis','ic_diff_dynrel_trt','engine','cmdstan', ...
                'out',struct('labels',{{'B','A'}},'nocc',[4 2]));
            t.verifyEmpty(psyrat_d_occasion_notice(rel,1));
            t.verifyEmpty(psyrat_d_occasion_notice(rel,3,1));
            for kind = [2 3]
                t.verifySubstring(psyrat_d_occasion_notice(rel,kind,2),'Only two occasions');
            end
            all = psyrat_d_occasion_notice(rel,'all');
            t.verifySubstring(all,'(CS)');
            t.verifySubstring(all,'(CES)');
            t.verifyEqual(count(all,'Report the interval and check plausible priors'),1);
            t.verifySubstring(all,'in stratum A');
            t.verifyFalse(contains(all,'in stratum B'));
        end
        function testEngineDesignAndLegacyRouting(t)
            rel = struct('analysis','ic_dynrel_trt','out',struct('nocc',2));
            t.verifyNotEmpty(psyrat_d_occasion_notice(rel,3)); % pre-engine CmdStan
            for engine = {'cmdstan','hmc'}
                rel.engine = engine{1};
                for design = {'ic_dynrel_trt','ic_dynrel_sserrvar_trt','ic_diff_dynrel_trt', ...
                        'ic_diff_dynrel_sserrvar_trt','ic_diff_dynrel_trt_rescor', ...
                        'ic_diff_dynrel_sserrvar_trt_rescor','ic_diff_dynrel_sserrvar_trt_rho'}
                    rel.analysis = design{1};
                    t.verifySubstring(psyrat_d_occasion_notice(rel,2),'Only two occasions');
                end
            end
            for declined = {'fitlme','unrecognized'}
                rel.engine = declined{1};
                t.verifyEmpty(psyrat_d_occasion_notice(rel,2));
            end
            rel.engine = 'cmdstan';
            for one = {'ic','ic_splits','ic_diff_dynrel','ic_dodiff_dynrel_sserrvar'}
                rel.analysis = one{1};
                t.verifyEmpty(psyrat_d_occasion_notice(rel,3));
            end
        end
        function testGroupEventIntersectionAndObservedSplits(t)
            % A group called 'none' is a real facet when wrapped in a cell.
            data = table(["none";"none";"none";"other";"other";"other"], ...
                ["L";"L";"R";"L";"L";"L"],[1;2;3;1;2;3], ...
                'VariableNames',{'group','event','time'});
            rel = struct('groups',{{'none','other'}},'events',{{'L','R'}}, ...
                'data',data,'out',struct('labels',{{'other_;_L','none_;_L'}}));
            for name = {'trt','trt_sserrvar','trt_splits'}
                rel.analysis = name{1};
                t.verifyEmpty(psyrat_d_occasion_notice(rel,3,1));
                t.verifySubstring(psyrat_d_occasion_notice(rel,3,2),'in stratum none_;_L');
            end
        end
        function testConcurrentPairsAndJointFourEventFit(t)
            data = table([1;1;1;1;1;2], [1;1;2;2;3;3], ["A";"B";"A";"B";"A";"B"], ...
                'VariableNames',{'id','time','event'});
            rel = struct('analysis','trt_diff','groups','none','data',data, ...
                'diffrescor',2,'out',struct('glabels',{{'none'}}));
            t.verifySubstring(psyrat_d_occasion_notice(rel,3),'Only two occasions');
            rel.diffrescor=1;
            t.verifyEmpty(psyrat_d_occasion_notice(rel,3));
            rel.analysis='ic_dodiff_dynrel_sserrvar_trt';
            rel.out.nocc=[2;2;2;2]; % per-cell medians, not the fitted union
            t.verifyEmpty(psyrat_d_occasion_notice(rel,3));
            rel.data=data(data.time<=2,:);
            t.verifySubstring(psyrat_d_occasion_notice(rel,3),'Only two occasions');
            rel=rmfield(rel,'data');
            t.verifySubstring(psyrat_d_occasion_notice(rel,3),'unavailable');
        end
        function testGammaAnalyses10And18NameThreeAndFourOccasions(t)
            % Recovery study, manual Section 15.4: with two to four occasions D
            % across occasions was not recovered in these two analyses.
            rows = @(n) table(repmat((1:3)',n,1),repelem((1:n)',3),'VariableNames',{'id','time'});
            words = {'two','three','four'};
            for n = 2:5
                ten = struct('analysis','trt_diff','engine','cmdstan','family','gamma','diffrescor',1, ...
                    'groups','none','data',rows(n),'out',struct('glabels',{{'none'}}));
                eighteen = struct('analysis','ic_diff_dynrel_trt_rescor','engine','cmdstan','family','gamma', ...
                    'out',struct('nocc',n));
                for one = {ten, eighteen}
                    rel = one{1};
                    if n < 5
                        t.verifyEqual(psyrat_d_occasion_notice(rel,3), sprintf(['Only %s occasions were fitted. ' ...
                            'D can be sensitive to the prior for between-occasion variance. ' ...
                            'Report the interval and check plausible priors where possible.'],words{n-1}));
                    else
                        t.verifyEmpty(psyrat_d_occasion_notice(rel,3));
                    end
                    t.verifyEmpty(psyrat_d_occasion_notice(rel,1));  % D within one occasion: no caution
                    rel.family = 'gaussian';                        % unchanged: exactly two
                    t.verifyEqual(isempty(psyrat_d_occasion_notice(rel,3)), n ~= 2);
                end
            end
            % several strata: each count is named with its strata, the advice comes once
            rel = struct('analysis','ic_diff_dynrel_trt_rescor','engine','cmdstan','family','gamma', ...
                'out',struct('labels',{{'A','B','C'}},'nocc',[4 2 6]));
            text = psyrat_d_occasion_notice(rel,3);
            t.verifySubstring(text,'Only two occasions were fitted in stratum B. Only four occasions were fitted in stratum A. D can be');
            t.verifyFalse(contains(text,'stratum C'));
            t.verifyEqual(count(text,'Report the interval'),1);
            % an unreadable count: the condition names the limit of these analyses
            rel.out.nocc = [NaN 6 6];
            t.verifySubstring(psyrat_d_occasion_notice(rel,3),'With fewer than five fitted occasions, D can be');
        end
        function testLegacySingleStratumRows(t)
            rel = struct('analysis','trt_diff','diffrescor',1,'groups','none', ...
                'data',table([1;2],'VariableNames',{'time'}));
            rel.out.glabels = {{'none'}};
            t.verifySubstring(psyrat_d_occasion_notice(rel,3),'Only two occasions');
            rel.out = struct();
            t.verifySubstring(psyrat_d_occasion_notice(rel,3),'Only two occasions');
            rel.out.glabels = {'first','second'};
            t.verifySubstring(psyrat_d_occasion_notice(rel,3),'unavailable');
            rel.out = struct();
            rel.groups = {'A','B'};
            rel.data.group = ["A";"B"];
            t.verifySubstring(psyrat_d_occasion_notice(rel,3),'unavailable');
        end
        function testUnavailableCountsRemainConditional(t)
            rel=struct('analysis','ic_dynrel_sserrvar_trt', ...
                'out',struct('labels',{{'one','two'}},'nocc',[2 NaN]));
            mixed=psyrat_d_occasion_notice(rel,'all');
            t.verifySubstring(mixed,'Only two occasions were fitted in stratum one');
            t.verifySubstring(mixed,'unavailable in stratum two');
            rel.out.nocc = 2;
            t.verifySubstring(psyrat_d_occasion_notice(rel,3),'unavailable');
            t.verifyFalse(contains(psyrat_d_occasion_notice(rel,3),'Only two occasions were fitted'));
        end
    end
end
