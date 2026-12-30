classdef TestGammaDifftrtSensitivityDisplay < PsyRATTestBase
    %TESTGAMMADIFFTRTSENSITIVITYDISPLAY The prior-sensitivity table and the
    %fit qualification of the Gamma analyses 15/16 on screen, in the viewer's
    %exports and in psyrat_report (unit 10b; requirements R1 to R6 of the
    %coordinator's brief).
    %
    %WHAT IS UNDER TEST
    %  subroutines/tables/psyrat_gamma_difftrt_sensitivity_rows.m   T -> words
    %  subroutines/tables/psyrat_gamma_difftrt_gate_lines.m         records -> words
    %  the "Prior sensitivity" and "Qualification details" buttons, the
    %  qualification line and the sensitivity export of
    %  psyrat_startview_dynrel, and the <base>_sensitivity file of psyrat_report.
    %
    %HOW THE EXPECTATIONS ARE MADE. Every expected line is derived in this
    %file from the table struct T (its rows, cells, printed numbers and
    %reasons) or from the stored records, never from the formatter under test.
    %The words for the statuses ("not estimable by reweighting", "not shown
    %(record missing)", ...) are written out here as the specification of the
    %display.
    %
    %HOW THE VIEWER AND THE REPORT ARE DRIVEN. The buttons are fired through
    %their own Callback (G110WorkbookHarness.pressButton / fireSave, with the
    %save-dialog double). PsyRATSensitivityDisplayFixture.install puts counting
    %doubles first on the path; in 'script' mode the table function returns a
    %planted table, so a viewer or report test of a given status is fast and
    %exact, and in 'forward' mode the real function runs and its output is
    %logged. The doubles also count record computations, gate evaluations and
    %the calls of the two new functions.
    %
    %THE 'completed' WORDING. A table computed through the policy test seam
    %has status 'test_override'. The 'completed' wording is tested twice:
    %with a hand-built table of status 'completed' (no fit), and end to end
    %with a real record of the gate fixture made under the INSTALLED policy,
    %which holds the sensitivity numbers, so no seam is used and the real
    %table's status is 'completed' (testRealRecordEndToEnd, the one slow test;
    %if the installed policy ever lacks the numbers it expects
    %'test_override' and says so).
    %
    %ROUND 2 (the code-path review of round 1). Added: the run verdict comes
    %before a stratum whose gate passed in a run that is not qualified (M1,
    %four reasons); a stored record that does not belong to these draws or
    %this summary code is never shown as a verdict (M2; this needs the
    %'stored_record_check' service of psyrat_gamma_difftrt_qualification,
    %unit9_request.diff of round 2); the early-check failure with no sampler
    %failure (m1); the fitted row's diagnostic reasons (m2); the stored
    %typical-person target (m3); a malformed table padded to seven rows (m4);
    %a quantity with no draws counted once (m5); the by-prior layout; and the
    %existing report files compared with the files written when both new
    %functions throw.
    %
    %ROUND 3 (the coordinator's rulings on the second review). Added: three
    %cases of the stored record (belongs; only the summary code differs, in
    %which the stored verdict, criteria, failed quantities and refit history
    %stay visible and "passed" never stands alone; cannot be attributed);
    %the stored record's own selection must be the default (unit 9's
    %stored-record check, unit9_request_r3.diff); the qualification line
    %reads unavailable with the error identifier when its refresh or its
    %first build throws, and every catch prints one console line; the report
    %test varies the sensitivity table again besides the throwing doubles;
    %and one test runs the REAL finalize route, saves and loads the result,
    %and requires the stored-record check to accept it.
    %
    %WHAT THIS DOES NOT SHOW. How the windows look (wrap, clipping, column
    %widths) needs a click-through. Byte identity of the non-15/16 outputs
    %with the code before this unit cannot be compared inside one run; it is
    %shown indirectly: the new functions are never called for such a result,
    %and the existing 15/16 report files are byte-identical whatever the
    %sensitivity table holds.

    methods (Test)

        % ================================================ the formatter

        function testCompletedTableShowsEveryCellWithItsNumbers(t)
            T = PsyRATSensitivityDisplayFixture.sensitivityTable('completed');
            rel = localRel(false,'n2');
            D = psyrat_gamma_difftrt_sensitivity_rows(T,rel,1);
            t.verifyEqual(D.status,'completed');
            t.verifyEqual(D.columns,PsyRATSensitivityDisplayFixture.Columns);
            localVerifyLines(t,D.data,T,'none','data','exact');
            localVerifyLines(t,D.screen,T,'none','screen','screen');
            t.verifyEqual(nnz(strcmp(D.head,'Stratum none. Status: completed.')),1);
            t.verifyFalse(any(contains(D.head,'TEST OVERRIDE')));
            %the fitted row is marked, the alternatives are not
            t.verifyEqual(D.data{1,3},'half-normal(0, 0.15) (fitted)');
            t.verifyEqual(D.data{16,3},'half-Student-t(3, 0, 0.5)');
            t.verifyEqual(D.data{1,9},'shown (fitted prior)');
            t.verifyEqual(D.data{16,9},'shown');
            %the table stacks: PriorRow numeric, everything else cell columns
            t.verifyEqual(height(D.table),105);
            t.verifyTrue(isnumeric(D.table.PriorRow));
            t.verifyTrue(iscell(D.table.Mean));
        end

        function testUnavailableRowKeepsItsFifteenLinesInWords(t)
            %Failure mode: a dropped row. Row 3 is unavailable (kish_low) and
            %row 7 for two reasons: each still has fifteen lines, every value
            %in words, the reasons visible, the weight diagnostics kept.
            T = PsyRATSensitivityDisplayFixture.sensitivityTable('mixed');
            D = psyrat_gamma_difftrt_sensitivity_rows(T,localRel(false,'n2'),1);
            localVerifyLines(t,D.data,T,'none','mixed','exact');
            for j = [3 7]
                lines = D.data(cell2mat(D.data(:,2)) == j,:);
                t.verifyEqual(size(lines,1),15,sprintf('row %d',j));
                t.verifyTrue(all(strcmp(lines(:,6),'not estimable by reweighting')));
                t.verifyTrue(all(strcmp(lines(:,9),'row not estimable by reweighting')));
                t.verifyTrue(all(startsWith(lines(:,10),'row: ')));
                t.verifyEqual(lines{1,11},T.rows(j).kish_fraction);
            end
            t.verifyTrue(contains(D.data{(7-1)*15+1,10},'kish_low'));
            t.verifyTrue(contains(D.data{(7-1)*15+1,10},'weight_khat_high'));
            t.verifyEqual(D.data{(7-1)*15+1,12},0.83);
            %the reasons are explained in the header, with the policy's number
            P = psyrat_gamma_difftrt_policy();
            want = sprintf('Stratum none. Reason kish_low: the Kish effective sample size of the importance weights is below %g of the draws.', ...
                P.sensitivity.kish_fraction_min);
            t.verifyEqual(nnz(strcmp(D.head,want)),1,strjoin(D.head,newline));
        end

        function testUnavailableCellSitsBesideAvailableCells(t)
            %Failure mode: a number shown for an unavailable cell. Row 2 cell
            %4 is unavailable; cells 1-3 and 5-15 of row 2 keep their numbers
            %and say only "shown", nothing about qualification.
            T = PsyRATSensitivityDisplayFixture.sensitivityTable('mixed');
            D = psyrat_gamma_difftrt_sensitivity_rows(T,localRel(false,'n2'),1);
            k4 = 15 + 4;
            t.verifyEqual(D.data(k4,6:8),repmat({'not estimable by reweighting'},1,3));
            t.verifyEqual(D.data{k4,9},'cell not estimable by reweighting');
            t.verifyEqual(D.data{k4,10},'ess_endpoint_low; influence_khat_high');
            %its diagnostics are retained (the evidence for the reason)
            t.verifyEqual(D.data{k4,14},812.25);
            t.verifyEqual(D.data{k4,16},0.61);
            others = 15 + setdiff(1:15,4);
            for k = others
                t.verifyTrue(isnumeric(D.data{k,6}) && isnumeric(D.data{k,7}) && isnumeric(D.data{k,8}));
                t.verifyEqual(D.data{k,9},'shown');
                t.verifyEqual(D.data{k,10},'');
            end
            t.verifyFalse(any(contains(D.data(:,9),'qualif')),'a cell status implies qualification');
            t.verifyTrue(any(contains(D.head,'that is not a qualification of the fit')));
        end

        function testTablesThatWereNotComputedShowNoNumber(t)
            %record_missing (a legacy result), record_stale, not_applicable,
            %unavailable: 105 lines, the status in words, no number. The
            %defective 'stale_with_numbers' table holds numbers in its rows;
            %they must not appear (failure mode: a stale record presented as
            %current).
            cases = {'record_missing','not shown (record missing)','Status: record missing.'; ...
                'record_stale','not shown (record stale)','Status: record stale (record_stale:seed).'; ...
                'stale_with_numbers','not shown (record stale)','Status: record stale (record_stale:seed).'; ...
                'not_applicable','not shown (not applicable)','Status: not applicable (fitted_occasion_levels:3).'; ...
                'unavailable','not shown (unavailable)','Status: unavailable (seam_not_ok:summary).'};
            for k = 1:size(cases,1)
                T = PsyRATSensitivityDisplayFixture.sensitivityTable(cases{k,1});
                D = psyrat_gamma_difftrt_sensitivity_rows(T,localRel(false,'n2'),1);
                what = cases{k,1};
                t.verifyEqual(size(D.data,1),105,what);
                t.verifyEqual(numel(unique(cell2mat(D.data(:,2)))),7,what);
                for col = [6 7 8 11 12 13 14 15 16]
                    t.verifyFalse(any(cellfun(@isnumeric,D.data(:,col))), ...
                        sprintf('%s: a number in column %d',what,col));
                end
                t.verifyTrue(all(strcmp(D.data(:,6),cases{k,2})),what);
                t.verifyTrue(any(startsWith(D.head,['Stratum none. ' cases{k,3}])),what);
                t.verifyTrue(any(contains(D.head,'Selection: not resolved')),what);
            end
        end

        function testRealCheapStatusesComeThroughTheTableFunction(t)
            %The same statuses produced by the real table function on inputs
            %that make it return early (no seam call): a result without a
            %record (legacy), a record of the wrong schema (stale), and a
            %result that is not Gamma 15/16 (not applicable).
            rel = localRel(false,'n2');
            T = psyrat_gamma_difftrt_sensitivity_table(rel,1,[]);
            t.assertEqual(T.status,'record_missing');
            D = psyrat_gamma_difftrt_sensitivity_rows(T,rel,1);
            t.verifyEqual(size(D.data,1),105);
            t.verifyTrue(all(strcmp(D.data(:,6),'not shown (record missing)')));
            relS = rel;
            relS.out.gamma_difftrt_sensitivity = {struct('status','computed')};
            T = psyrat_gamma_difftrt_sensitivity_table(relS,1,[]);
            t.assertEqual(T.status,'record_stale');
            D = psyrat_gamma_difftrt_sensitivity_rows(T,relS,1);
            t.verifyTrue(all(strcmp(D.data(:,6),'not shown (record stale)')));
            relN = rel;
            relN.family = 'gaussian';
            T = psyrat_gamma_difftrt_sensitivity_table(relN,1,[]);
            t.assertEqual(T.status,'not_applicable');
            D = psyrat_gamma_difftrt_sensitivity_rows(T,relN,1);
            t.verifyEqual(size(D.data,1),105);
            t.verifyTrue(all(strcmp(D.data(:,6),'not shown (not applicable)')));
        end

        function testTestOverrideIsMarkedOnEveryLine(t)
            T = PsyRATSensitivityDisplayFixture.sensitivityTable('test_override');
            D = psyrat_gamma_difftrt_sensitivity_rows(T,localRel(false,'n2'),1);
            t.verifyTrue(all(startsWith(D.data(:,9),'TEST OVERRIDE: ')));
            t.verifyTrue(any(startsWith(D.head,'Stratum none. Status: TEST OVERRIDE')));
            t.verifyFalse(any(contains(D.head,'Status: completed')));
            localVerifyLines(t,D.data,T,'none','override','exact');
        end

        function testFittedAndProjectedOccasionCountsAreToldApart(t)
            %Failure mode: the D-study occasion count confused with the
            %fitted one. Fitted 2, projected 6.
            T = PsyRATSensitivityDisplayFixture.sensitivityTable('completed');
            T.selection.nocc = 6;
            D = psyrat_gamma_difftrt_sensitivity_rows(T,localRel(false,'n2'),1);
            sel = D.head(startsWith(D.head,'Stratum none. Selection:'));
            fit = D.head(startsWith(D.head,'Stratum none. Fitted occasion levels:'));
            t.assertNumElements(sel,1);
            t.assertNumElements(fit,1);
            t.verifySubstring(sel{1},'n'' (occasions) = 6');
            t.verifySubstring(sel{1},'n'' (trials) event 1 = 3, event 2 = 7');
            %the only occasion count on the projection line is the projection
            tok = regexp(sel{1},'occasions\) = (\d+)','tokens');
            t.verifyEqual(tok,{{'6'}},'the projection line states another occasion count');
            t.verifyFalse(contains(sel{1},'Fitted'),'the projection line states the fitted count');
            t.verifySubstring(fit{1},'Fitted occasion levels: 2 (');
            t.verifyFalse(contains(fit{1},'occasions)'),'the fitted-count line states the projection');
            t.verifyFalse(contains(fit{1},'6'),'the fitted-count line states the projection');
            %nothing here may imitate the few-occasion notice or its count
            t.verifyFalse(any(contains(D.head,'occasion level(s)')));
            t.verifyFalse(any(contains(D.head,'Few occasions')));
            t.verifyFalse(any(contains(D.head,'occasion n''=')));
        end

        function testMalformedInputNeverDropsARow(t)
            rel = localRel(false,'n2');
            %no rows at all: seven rows from the policy's list
            D = psyrat_gamma_difftrt_sensitivity_rows(struct('status','unavailable', ...
                'reasons',{{'x'}},'rows',[]),rel,1);
            t.verifyEqual(size(D.data,1),105);
            t.verifyEqual(numel(unique(cell2mat(D.data(:,2)))),7);
            %not a struct
            D = psyrat_gamma_difftrt_sensitivity_rows(42,rel,1);
            t.verifyEqual(size(D.data,1),105);
            t.verifyFalse(any(cellfun(@isnumeric,D.data(:,6))));
            %an available row whose cells went missing
            T = PsyRATSensitivityDisplayFixture.sensitivityTable('completed');
            T.rows(4).cells = T.rows(4).cells(1:10);
            D = psyrat_gamma_difftrt_sensitivity_rows(T,rel,1);
            lines = D.data(cell2mat(D.data(:,2)) == 4,:);
            t.verifyEqual(size(lines,1),15);
            t.verifyTrue(all(strcmp(lines(:,6),'not estimable by reweighting')));
            t.verifyTrue(all(contains(lines(:,10),'cells_missing')));
        end

        % ================================================ the qualification

        function testQualificationOfAPassingGate(t)
            rel = PsyRATSensitivityDisplayFixture.withQualification(localRel(false,'n2'),'pass');
            Q = psyrat_gamma_difftrt_gate_lines(rel);
            t.verifyEqual(Q.status,'passed');
            t.verifyEqual(Q.viewer,['Fit qualification: the sampler and precision gate passed ' ...
                'at fit time (default selection); 1 fit, not refitted; accepted (the gate passed).']);
            t.verifyTrue(any(contains(Q.lines,'The displayed selection is the default selection.')));
            t.verifyEmpty(Q.failed);
            t.verifyTrue(contains(Q.strata(1).line,'the analysis-15 gate of this stratum passed at fit time.'));
            t.verifyEqual(Q.run_line,Q.viewer);
            t.verifyTrue(isstruct(Q.record_check) && Q.record_check.belongs, ...
                'the stored-record check of unit 9 (unit9_request.diff) is not installed or refused the record');
            t.verifyTrue(contains(Q.strata(1).line,'Quantities: 10 gated, 0 failed'));
        end

        function testQualificationOfAFailingGateWithTwoCriteria(t)
            %R-hat failed for three quantities and tail ESS for one; the
            %not-gated and the excluded rows also fail R-hat and must not be
            %counted.
            for subject = [false true]
                rel = PsyRATSensitivityDisplayFixture.withQualification(localRel(subject,'n2'),'fail2');
                Q = psyrat_gamma_difftrt_gate_lines(rel);
                what = rel.analysis;
                t.verifyEqual(Q.status,'failed',what);
                t.verifySubstring(Q.viewer,['Fit qualification: failed at fit time (default selection): ' ...
                    '4 quantities failed (R-hat: 3; tail ESS: 1)'],what);
                t.verifyFalse(contains(Q.viewer,'passed'),what);
                t.verifyEqual(size(Q.failed,1),4,what);
                t.verifyEqual(Q.failed(:,2)',{'varcomp.q1','varcomp.q2','varcomp.q3','varcomp.q4'},what);
                t.verifyEqual(Q.failed(:,4)',{'rhat_high','rhat_high','rhat_high','ess_tail_low'},what);
                t.verifyTrue(any(contains(Q.lines,['Reasons of the run: an R-hat above its ' ...
                    'maximum, a tail ESS below its minimum.'])),what);
                t.verifySubstring(Q.strata(1).line,'Quantities: 10 gated, 4 quantities failed (R-hat: 3; tail ESS: 1)',what);
                t.verifySubstring(Q.strata(1).line,'gate of this stratum failed at fit time',what);
                %the criterion table: two rows, with the counts
                t.verifyEqual(Q.criteria(:,2)',{'R-hat','tail ESS'},what);
                t.verifyEqual(cell2mat(Q.criteria(:,3))',[3 1],what);
            end
        end

        function testQualificationShowsTheRefitHistory(t)
            rel = PsyRATSensitivityDisplayFixture.withQualification(localRel(false,'n2'),'refit');
            Q = psyrat_gamma_difftrt_gate_lines(rel);
            t.verifySubstring(Q.viewer,'3 fits (2 refits); stopped: the refit limit was reached');
            t.verifyEqual(Q.history,{ ...
                'Refit history: 3 fit(s) were run.'; ...
                'Fit 1: 1000 warmup + 2000 sampling iterations; gate failed (a refit may help); decision refit (refit for reasons the policy allows).'; ...
                'Fit 2: 2000 warmup + 4000 sampling iterations; gate failed (a refit may help); decision refit (refit for reasons the policy allows).'; ...
                'Fit 3: 4000 warmup + 8000 sampling iterations; gate failed (a refit may help); decision stop (the refit limit was reached).'; ...
                'The run stopped after its last fit: stop (the refit limit was reached).'});
            t.verifyEqual(Q.lines(end-4:end),Q.history);
        end

        function testLegacyResultNeverShowsPassed(t)
            %Failure mode: "passed" for a result with no gate record. The
            %legacy fixture has a converged early check, which must not be
            %read as the gate.
            for subject = [false true]
                rel = PsyRATSensitivityDisplayFixture.withQualification(localRel(subject,'n2'),'legacy');
                Q = psyrat_gamma_difftrt_gate_lines(rel);
                t.verifyEqual(Q.status,'unavailable');
                t.verifySubstring(Q.viewer,'assessment unavailable');
                t.verifyFalse(any(contains([{Q.viewer}; Q.lines; {Q.strata.line}'],'passed')));
                %and with no conv at all
                rel.out = rmfield(rel.out,'conv');
                Q = psyrat_gamma_difftrt_gate_lines(rel);
                t.verifyEqual(Q.status,'unavailable');
                t.verifyFalse(any(contains([{Q.viewer}; Q.lines],'passed')));
                %damaged records are unavailable too, never passed
                rel.out.conv = struct('gamma_difftrt_qualification',42);
                Q = psyrat_gamma_difftrt_gate_lines(rel);
                t.verifyEqual(Q.status,'unavailable');
            end
            %a non-15/16 result has no words at all
            Q = psyrat_gamma_difftrt_gate_lines(struct('analysis','ic_dynrel','family','gaussian'));
            t.verifyEqual(Q.status,'not_applicable');
            t.verifyEmpty(Q.viewer);
            t.verifyEmpty(Q.lines);
        end

        function testQualificationSaysWhenTheSelectionIsNotTheDefault(t)
            rel = PsyRATSensitivityDisplayFixture.withQualification(localRel(false,'n2'),'pass');
            sel = struct('CI',0.9,'obs',[],'nocc',[],'surface_target','','reltype',3);
            Q = psyrat_gamma_difftrt_gate_lines(rel,sel);
            t.verifySubstring(Q.viewer,'Not evaluated at the displayed selection (interval width 0.9).');
            t.verifyTrue(any(startsWith(Q.lines,'The displayed selection differs from the default (interval width 0.9)')));
            sel.CI = 0.95; sel.nocc = 'observed';
            Q = psyrat_gamma_difftrt_gate_lines(rel,sel);
            t.verifySubstring(Q.viewer,'(occasions n'' observed)');
            sel.nocc = 1;
            Q = psyrat_gamma_difftrt_gate_lines(rel,sel);
            t.verifyFalse(contains(Q.viewer,'Not evaluated'),'one occasion is the default projection');
        end

        % ================================================ round 2

        function testRunVerdictComesBeforeAPassingStratum(t)
            %M1. Four ways a run is not qualified while every stratum's gate
            %passed. The words of the run come first, say "failed", and the
            %stratum line says the run is not qualified; the sensitivity
            %header (screen, export, report) carries both in that order.
            cases = {false,'early_failed','the early convergence check failed'; ...
                false,'final_category','the final fit was not categorized as passed'; ...
                true,'a15_not_passed','the analysis-15 gate was not met'; ...
                false,'finalize_error','an error while the qualification was stored'};
            T = PsyRATSensitivityDisplayFixture.sensitivityTable('completed');
            for k = 1:size(cases,1)
                rel = PsyRATSensitivityDisplayFixture.withQualification( ...
                    localRel(cases{k,1},'n2'),cases{k,2});
                what = cases{k,2};
                Q = psyrat_gamma_difftrt_gate_lines(rel);
                t.verifyEqual(Q.status,'failed',what);
                t.verifySubstring(Q.run_line,'Fit qualification: failed at fit time',what);
                t.verifySubstring(Q.strata(1).line,['passed at fit time, but the run is not ' ...
                    'qualified (' cases{k,3}],what);
                D = psyrat_gamma_difftrt_sensitivity_rows(T,rel,1);
                a = find(strcmp(D.head,Q.run_line));
                b = find(startsWith(D.head,'Fit qualification, stratum none:'));
                t.assertNumElements(a,1,[what ': the run verdict in the header']);
                t.assertNumElements(b,1,[what ': the stratum line in the header']);
                t.verifyLessThan(a,b,[what ': the run verdict comes first']);
                %no fit-qualification line says passed without saying the
                %run failed or is not qualified
                hits = D.head(startsWith(D.head,'Fit qualification') & contains(D.head,'passed'));
                t.verifyTrue(all(contains(hits,'not qualified') | contains(hits,'failed')), ...
                    [what ': ' strjoin(hits,' | ')]);
            end
        end

        function testEarlyCheckFailureWithoutSamplerFailure(t)
            %m1: the early check failed and no sampler criterion did (the
            %empty sampler list must not break the sentence).
            for subject = [false true]
                rel = PsyRATSensitivityDisplayFixture.withQualification( ...
                    localRel(subject,'n2'),'early_failed');
                Q = psyrat_gamma_difftrt_gate_lines(rel);
                t.verifyEqual(Q.status,'failed');
                t.verifyEqual(Q.run_line,['Fit qualification: failed at fit time (default ' ...
                    'selection): early convergence check not met; 1 fit, not refitted; ' ...
                    'stopped: the early convergence check failed.']);
            end
        end

        function testQuantityWithNoDrawsIsCountedOnce(t)
            %m5: five quantities failed; one has no draws (all nine
            %criterion columns 'unavailable', reason draws_unavailable). It
            %is counted once, under its own reason, under no criterion.
            rel = PsyRATSensitivityDisplayFixture.withQualification(localRel(false,'n2'),'fail_nodraws');
            Q = psyrat_gamma_difftrt_gate_lines(rel);
            t.verifySubstring(Q.viewer,'5 quantities failed (R-hat: 3; tail ESS: 1; no draws: 1)');
            t.verifyEqual(Q.criteria(:,2)',{'R-hat','tail ESS'});
            t.verifyEqual(cell2mat(Q.criteria(:,4))',[0 0]);
            t.verifySubstring(Q.strata(1).line,'Quantities: 10 gated, 5 quantities failed');
            t.verifyFalse(contains(Q.viewer,'unavailable)'));
        end

        function testStaleRecordIsNeverShownAsAVerdict(t)
            %M2: a stored record that does not belong to these draws or this
            %summary code (unit 9's stored-record check) gives "assessment
            %unavailable", for a stored pass and a stored fail alike.
            %(Round 3: a record that differs ONLY in the summary code is the
            %separate case of testSummaryCodeChangedShowsTheStoredVerdict.)
            hows = {'draws','fit_certificate_not_bound_to_these_draws','does not belong'; ...
                'inputs','stored_verdict_gate_inputs_changed','does not belong'; ...
                'no_certificate','fit_certificate_missing','cannot be shown to belong'; ...
                'selection','stored_verdict_not_default_selection','cannot be shown to belong'; ...
                'summary+draws','fit_certificate_not_bound_to_these_draws','does not belong'};
            for kind = {'pass','fail2'}
                rel0 = PsyRATSensitivityDisplayFixture.withQualification(localRel(false,'n2'),kind{1});
                Q = psyrat_gamma_difftrt_gate_lines(rel0);
                t.assertNotEqual(Q.status,'unavailable',['premise: the fresh record belongs (' kind{1} ')']);
                for h = 1:size(hows,1)
                    rel = rel0;
                    for how = strsplit(hows{h,1},'+')
                        rel = PsyRATSensitivityDisplayFixture.staleRecord(rel,how{1});
                    end
                    what = [kind{1} ', ' hows{h,1}];
                    Q = psyrat_gamma_difftrt_gate_lines(rel);
                    t.verifyEqual(Q.status,'unavailable',what);
                    t.verifySubstring(Q.viewer,'assessment unavailable',what);
                    t.verifySubstring(Q.viewer,[hows{h,3} ' to these draws'],what);
                    t.verifySubstring(Q.viewer,hows{h,2},what);
                    t.verifyFalse(contains(Q.viewer,'passed'),what);
                    t.verifyFalse(contains(Q.viewer,'failed at fit time'),what);
                    t.verifyFalse(any(contains(Q.lines,'passed')),[what ': the history says passed']);
                    t.verifyEmpty(Q.failed,what);
                    D = psyrat_gamma_difftrt_sensitivity_rows( ...
                        PsyRATSensitivityDisplayFixture.sensitivityTable('completed'),rel,1);
                    t.verifyFalse(any(contains(D.head,'gate of this stratum passed')),what);
                end
            end
        end

        function testSummaryCodeChangedShowsTheStoredVerdictNotReestablished(t)
            %Round 3, ruling 1, the middle case: only the summary code differs
            %from the code at fit time. The stored verdict, the criteria, the
            %failed-quantity list and the refit history are shown under a
            %first sentence that says the verdict was not re-established for
            %the installed code; "passed" appears nowhere, in the viewer, the
            %details, the export header and the report file.
            first = ['Fit qualification: recorded at fit time under the summary code ' ...
                'installed then; the installed summary code differs, and the verdict has not ' ...
                'been re-established for it.'];
            for kind = {'pass','fail2'}
                rel = PsyRATSensitivityDisplayFixture.staleRecord( ...
                    PsyRATSensitivityDisplayFixture.withQualification(localRel(false,'n2'),kind{1}),'summary');
                what = kind{1};
                Q = psyrat_gamma_difftrt_gate_lines(rel);
                t.verifyEqual(Q.record_check.reasons,{'summary_changed_since_fit'},what);
                t.verifyEqual(Q.status,'not_reestablished',what);
                t.verifyTrue(startsWith(Q.viewer,first),what);
                t.verifyTrue(startsWith(Q.run_line,first),what);
                texts = [{Q.viewer; Q.run_line}; Q.lines; {Q.strata.line}'];
                t.verifyFalse(any(contains(texts,'passed')),[what ': ' strjoin(texts(contains(texts,'passed')),' | ')]);
                t.verifySubstring(Q.strata(1).line,'Sampler: no divergent transitions: met',what);
                t.verifyTrue(any(startsWith(Q.lines,'Fit 1: 1000 warmup + 2000 sampling iterations')),what);
                if strcmp(kind{1},'pass')
                    t.verifyEqual(Q.stored_verdict,'passed');
                    t.verifySubstring(Q.run_line,'Stored verdict: met at fit time under earlier summary code; not re-established');
                    t.verifySubstring(Q.strata(1).line,'was met at fit time under earlier summary code; not re-established');
                    t.verifyEmpty(Q.failed);
                else
                    t.verifyEqual(Q.stored_verdict,'failed');
                    t.verifySubstring(Q.run_line,['Stored verdict: failed at fit time under earlier ' ...
                        'summary code (default selection): 4 quantities failed (R-hat: 3; tail ESS: 1)']);
                    %the stored failure's list is visible
                    t.verifyEqual(Q.failed(:,2)',{'varcomp.q1','varcomp.q2','varcomp.q3','varcomp.q4'});
                    t.verifyEqual(Q.criteria(:,2)',{'R-hat','tail ESS'});
                    t.verifySubstring(Q.strata(1).line,'Quantities: 10 gated, 4 quantities failed');
                end
                %the export header: the same first sentence before the stratum line
                D = psyrat_gamma_difftrt_sensitivity_rows( ...
                    PsyRATSensitivityDisplayFixture.sensitivityTable('completed'),rel,1);
                a = find(startsWith(D.head,first));
                b = find(startsWith(D.head,'Fit qualification, stratum none:'));
                t.assertNumElements(a,1,what);
                t.assertNumElements(b,1,what);
                t.verifyLessThan(a,b,what);
                q = D.head(startsWith(D.head,'Fit qualification'));
                t.verifyFalse(any(contains(q,'passed')),what);
                %the report file
                pd = struct('rel',rel,'ver','test','proc',struct('savename','earlier.psyrat'));
                report = psyrat_report(pd,'ngrid',3,'outdir',localFolder(t),'format','.csv');
                f = report.files{endsWith(report.files,'_sensitivity.csv')};
                head = PsyRATSensitivityDisplayFixture.readBack(f);
                t.verifyEqual(nnz(startsWith(head,first)),1,[what ': report file']);
                q = head(startsWith(head,'Fit qualification'));
                t.verifyFalse(any(contains(q,'passed')),[what ': report file']);
            end
        end

        function testRealFinalizedRecordBelongsAfterSaveAndLoad(t)
            %Round 3, ruling 5. The only evidence that a REAL stored record
            %passes the stored-record check: the gate fixture through the
            %real gate and the real psyrat_gamma_difftrt_finalize (the route
            %of unit 9's testFinalizeStoresTheCertificateAndTheSensitivityRecords),
            %saved with save and loaded again. The check must accept it, and
            %the display must show the stored verdict. Slow: one gate
            %evaluation and one finalize (not timed).
            bd = fullfile(t.projectRoot(),'bundled_dependents');
            addpath(fullfile(bd,'MatlabStan-2.15.1.0'),fullfile(bd,'MatlabProcessManager-0.5.1'));
            name = 'PSYRAT_GAMMA_DIFFTRT_RECORD_DIR';
            old = getenv(name);
            t.addTeardown(@() setenv(name,old));
            setenv(name,'');
            rel = PsyRATSensitivityDisplayFixture.finalizedResult(t.projectRoot(),false); %#ok<NASGU>
            file = fullfile(localFolder(t),'finalized.mat');
            save(file,'rel');
            S = load(file);
            rel = S.rel;
            C = psyrat_gamma_difftrt_qualification('stored_record_check',rel);
            word = @(v) local_tf(v);
            why = sprintf(['stored_record_check refused the real record. record present: %s; ' ...
                'draws bound: %s; summary code same as at fit: %s; gate inputs same: %s; stored ' ...
                'selection the default: %s; reasons: %s'],word(C.record_present), ...
                word(C.draws_bound),word(C.summary_same_as_fit),word(C.gate_inputs_same), ...
                word(local_field(C,'stored_selection_default')),strjoin(C.reasons,', '));
            t.verifyTrue(isequal(C.belongs,true),why);
            q = rel.out.conv.gamma_difftrt_qualification;
            if isequal(q.qualified,true)
                want = 'passed';
            else
                want = 'failed';
            end
            Q = psyrat_gamma_difftrt_gate_lines(rel);
            t.verifyEqual(Q.status,want,why);
            t.verifyEqual(Q.stored_verdict,want);
            t.verifyFalse(contains(Q.viewer,'assessment unavailable'),Q.viewer);
            t.verifyFalse(contains(Q.viewer,'not been re-established'),Q.viewer);
        end

        function testStringSurfaceTargetIsARequest(t)
            %External review, finding 2: a string scalar surface target is a
            %request like a character vector; it is not discarded in favor
            %of the stored (population-marginal) target. Through the
            %formatter and through psyrat_report.
            rel = PsyRATSensitivityDisplayFixture.withQualification(localRel(false,'n2'),'pass');
            want = 'Not evaluated at the displayed selection (surface target typical_person).';
            Q = psyrat_gamma_difftrt_gate_lines(rel,struct('surface_target',"typical_person"));
            t.verifySubstring(Q.viewer,want);
            Q = psyrat_gamma_difftrt_gate_lines(rel,struct('surface_target','typical_person'));
            t.verifySubstring(Q.viewer,want);
            Q = psyrat_gamma_difftrt_gate_lines(rel,struct('surface_target',"population_marginal"));
            t.verifyFalse(contains(Q.viewer,'Not evaluated'));
            pd = struct('rel',rel,'ver','test','proc',struct('savename','string_target.psyrat'));
            report = psyrat_report(pd,'ngrid',3,'outdir',localFolder(t),'format','.csv', ...
                'surface_target',"typical_person");
            f = report.files{endsWith(report.files,'_sensitivity.csv')};
            head = PsyRATSensitivityDisplayFixture.readBack(f);
            t.verifyEqual(nnz(startsWith(head,['Stratum none. The displayed selection differs ' ...
                'from the default (surface target typical_person)'])),1,strjoin(head,newline));
            t.verifyFalse(any(strcmp(head,'Stratum none. The displayed selection is the default selection.')));
        end

        function testStoredSelectionIsCheckedForTheDrivingAnalysis(t)
            %External review, finding 3 (needs r4/unit9_request_r4.diff): a
            %stored analysis-16 verdict for one participant kind is not the
            %default selection of analysis 16 and is not shown as a verdict;
            %for an analysis-15 result the participant kinds play no part;
            %a malformed stored field is not the default either.
            rel16 = PsyRATSensitivityDisplayFixture.staleRecord( ...
                PsyRATSensitivityDisplayFixture.withQualification(localRel(true,'n2'),'pass'),'one_kind');
            C = psyrat_gamma_difftrt_qualification('stored_record_check',rel16);
            t.verifyFalse(C.belongs);
            t.verifyEqual(C.reasons,{'stored_verdict_not_default_selection'});
            Q = psyrat_gamma_difftrt_gate_lines(rel16);
            t.verifyEqual(Q.status,'unavailable');
            t.verifyFalse(contains(Q.viewer,'passed'));
            rel15 = PsyRATSensitivityDisplayFixture.staleRecord( ...
                PsyRATSensitivityDisplayFixture.withQualification(localRel(false,'n2'),'pass'),'one_kind');
            C = psyrat_gamma_difftrt_qualification('stored_record_check',rel15);
            t.verifyTrue(C.belongs,strjoin(C.reasons,', '));
            t.verifyEqual(psyrat_gamma_difftrt_gate_lines(rel15).status,'passed');
            for subject = [false true]
                rel = PsyRATSensitivityDisplayFixture.staleRecord( ...
                    PsyRATSensitivityDisplayFixture.withQualification(localRel(subject,'n2'),'pass'), ...
                    'malformed_selection');
                C = psyrat_gamma_difftrt_qualification('stored_record_check',rel);
                t.verifyFalse(C.belongs);
                t.verifyEqual(C.reasons,{'stored_verdict_selection_malformed'});
                t.verifyEqual(psyrat_gamma_difftrt_gate_lines(rel).status,'unavailable');
            end
            %unit 10c, second review: a repeated coefficient kind is malformed
            %(needs u10c/unit9_request_u10c.diff)
            rel = PsyRATSensitivityDisplayFixture.staleRecord( ...
                PsyRATSensitivityDisplayFixture.withQualification(localRel(true,'n2'),'pass'), ...
                'repeated_kinds');
            C = psyrat_gamma_difftrt_qualification('stored_record_check',rel);
            t.verifyFalse(C.belongs);
            t.verifyEqual(C.reasons,{'stored_verdict_selection_malformed'});
        end

        function testAnalysis15GateLineReportsTheGate(t)
            %External review, finding 5: an analysis-16 fit whose
            %analysis-15 gate passed but whose early check failed. The
            %analysis-15 line reports the GATE (gate_passed), and the early
            %check keeps its own line.
            rel = PsyRATSensitivityDisplayFixture.withQualification(localRel(true,'n2'),'early_failed');
            q = rel.out.conv.gamma_difftrt_qualification;
            t.assertTrue(q.analysis15.gate_passed && ~q.analysis15.qualified,'premise of the record');
            Q = psyrat_gamma_difftrt_gate_lines(rel);
            line = Q.lines(startsWith(Q.lines,'Analysis-15 gate of this result'));
            t.assertNumElements(line,1);
            t.verifyTrue(endsWith(line{1},': passed.'),line{1});
            t.verifyEqual(nnz(strcmp(Q.lines, ...
                'Early convergence check of the final fit (R-hat and ESS, psyrat_checkconv): not met.')),1);
            t.verifyEqual(Q.status,'failed');
        end

        function testStoredTypicalPersonTargetIsNotTheDefault(t)
            %m3: the gate's default selection is population-marginal (the
            %resolver's local_is_default). A result stamped typical-person,
            %opened at its own stamp, is not at the default.
            pd = PsyRATGammaDifftrtFewOccFixture.withCase(false,'n2');
            pd.rel.out.gamma_difftrt_target.surface_target = 'typical_person';
            rel = PsyRATSensitivityDisplayFixture.withQualification(pd.rel,'pass');
            Q = psyrat_gamma_difftrt_gate_lines(rel);
            t.verifySubstring(Q.viewer,'Not evaluated at the displayed selection (surface target typical_person).');
            Q = psyrat_gamma_difftrt_gate_lines(rel,struct('surface_target','population_marginal'));
            t.verifyFalse(contains(Q.viewer,'Not evaluated'));
        end

        function testFittedRowDiagnosticReasonsAreExported(t)
            %m2: the fitted row is shown whatever its diagnostics say, and
            %its cell and row reasons are exported as "diagnostics only".
            T = PsyRATSensitivityDisplayFixture.sensitivityTable('completed');
            T.rows(1).cells(2).reasons = {'ess_endpoint_low'};
            T.rows(1).reasons = {'chain_order_unavailable:x'};
            D = psyrat_gamma_difftrt_sensitivity_rows(T,localRel(false,'n2'),1);
            t.verifyEqual(D.data{2,10},'diagnostics only: chain_order_unavailable:x; ess_endpoint_low');
            t.verifyTrue(isnumeric(D.data{2,6}));
            t.verifyEqual(D.data{2,9},'shown (fitted prior)');
            localVerifyLines(t,D.data,T,'none','fitted reasons','exact');
            t.verifyTrue(any(startsWith(D.head,'Stratum none. Reason ess_endpoint_low:')));
        end

        function testMalformedComputedTableIsPaddedToSevenRows(t)
            %m4: a completed table with five rows: seven are listed, the two
            %missing ones say so, and the status line says malformed.
            T = PsyRATSensitivityDisplayFixture.sensitivityTable('completed');
            T.rows = T.rows(1:5);
            D = psyrat_gamma_difftrt_sensitivity_rows(T,localRel(false,'n2'),1);
            t.verifyEqual(size(D.data,1),105);
            t.verifyEqual(D.nmissing,2);
            lines = D.data(cell2mat(D.data(:,2)) >= 6,:);
            t.verifyEqual(size(lines,1),30);
            t.verifyTrue(all(strcmp(lines(:,6),'not shown (row missing from the table)')));
            t.verifyTrue(all(strcmp(lines(:,10),'row_missing_from_table')));
            t.verifyEqual(size(D.wide,1),7);
            t.verifyEqual(D.wide{7,end-2},'row missing from the table');
            st = D.head(startsWith(D.head,'Stratum none. Status:'));
            t.assertNumElements(st,1);
            t.verifySubstring(st{1},'The table is malformed: it holds 5 of the 7 prior rows');
        end

        function testByPriorLayoutHasSevenRowsOfFifteenCells(t)
            %The by-prior layout from the same formatter, for every status.
            rel = localRel(false,'n2');
            for kind = {'completed','mixed','test_override','record_missing','record_stale', ...
                    'not_applicable','unavailable','stale_with_numbers'}
                T = PsyRATSensitivityDisplayFixture.sensitivityTable(kind{1});
                D = psyrat_gamma_difftrt_sensitivity_rows(T,rel,1);
                localVerifyWide(t,D.wide,T,kind{1});
                t.verifyEqual(D.wide_headers,[{'Row','Prior'} {T.quantities.name} ...
                    {'Row status','Kish fraction','Weight k'}],kind{1});
            end
        end

        % ================================================ unit 10c: gate record schema 2

        function testSchema2PassWithMarkedMeansReadsMetWithTheCount(t)
            %Owner ruling 1 of 2026-11-20. A passing gate with two marked
            %quantities (one estimated crossing, one k not estimable) reads
            %"met; 2 reported quantities at this selection have their mean
            %marked not certified (tail k): 2 variance components": never a
            %plain pass, never a failure. The marked quantities are listed with
            %their k, apart from the failed ones; the tail-k column is not
            %counted as a failed criterion; the frozen-chain criterion is shown
            %with the runs and the cutoff read from the record. In an
            %analysis-16 result the analysis-15 line names its marked rows.
            P = psyrat_gamma_difftrt_policy();
            kmax = sprintf('%g',P.gate.positive.khat_max);
            for subject = [false true]
                rel = PsyRATSensitivityDisplayFixture.withQualification(localRel(subject,'n2'),'pass_marked');
                what = rel.analysis;
                Q = psyrat_gamma_difftrt_gate_lines(rel);
                t.verifyEqual(Q.status,'passed',[what ' | ' localCertDiagnostic()]);
                t.verifyEqual(Q.schema,2,what);
                marks = ['2 reported quantities at this selection have their mean marked not ' ...
                    'certified (tail k): 2 variance components'];
                t.verifySubstring(Q.viewer,['Fit qualification: the sampler and precision gate was met ' ...
                    'at fit time (default selection); ' marks '; 1 fit, not refitted; accepted (the ' ...
                    'gate was met).'],what);
                t.verifyFalse(contains(Q.viewer,'passed'),[what ': a plain pass']);
                t.verifyFalse(contains(Q.viewer,'failed'),[what ': read as a failure']);
                t.verifyFalse(contains(Q.lines{1},': passed.'),[what ': details read as a plain pass']);
                t.verifyEmpty(Q.failed,what);
                t.verifyEqual(Q.marked,{'none','variance component q5',['k at or above ' kmax],'k = 0.73'; ...
                    'none','variance component q6','k not estimable','k not estimable'},what);
                t.verifyFalse(any(strcmp(Q.criteria(:,2),'tail k')),[what ': tail k counted as a failure']);
                t.verifySubstring(Q.strata(1).line,['gate of this stratum was met at fit time; ' marks],what);
                t.verifySubstring(Q.strata(1).line,sprintf(['Mean not certified at this selection: ' ...
                    '2 variance components (tail k at or above %s: 1; k not estimable: 1).'],kmax),what);
                t.verifySubstring(Q.strata(1).line,['no run of 10 or more identical log-density ' ...
                    'values in any chain: met (longest run per chain: 3, 2, 4, 2)'],what);
                t.verifyTrue(any(startsWith(Q.lines,'Quantities with mean not certified (2 over every coefficient kind;')),what);
                t.verifyTrue(any(strcmp(Q.lines,'  stratum none: variance component q5 (k = 0.73)')),what);
                t.verifyTrue(any(strcmp(Q.lines,'  stratum none: variance component q6 (k not estimable)')),what);
                if subject
                    a15 = Q.lines(startsWith(Q.lines,'Analysis-15 gate of this result'));
                    t.verifyNumElements(a15,1);
                    t.verifySubstring(a15{1},['met; ' marks '.']);
                end
                t.verifyTrue(Q.mean_not_certified.known,what);
                t.verifyEqual(size(Q.mean_not_certified.entries,1),2,what);
                %the sensitivity header carries the same words (item 3)
                D = psyrat_gamma_difftrt_sensitivity_rows( ...
                    PsyRATSensitivityDisplayFixture.sensitivityTable('completed'),rel,1);
                t.verifyEqual(nnz(strcmp(D.head,Q.run_line)),1,what);
                t.verifyTrue(any(contains(D.head,'Mean not certified at this selection: 2 variance components')),what);
            end
        end

        function testSchema2FrozenChainFailureWithRefitHistory(t)
            %Owner ruling 2: a run of 10 or more identical log-density values
            %(the cutoff read from the record) fails the sampler part; the
            %criterion reads unambiguously as failed; the history ends with
            %the decision reason frozen_chain, in words; no raw code shows.
            rel = PsyRATSensitivityDisplayFixture.withQualification(localRel(false,'n2'),'frozen');
            Q = psyrat_gamma_difftrt_gate_lines(rel);
            crit = 'no run of 10 or more identical log-density values in any chain';
            why = 'a chain held a run of 10 or more identical log-density values; never refitted';
            t.verifyEqual(Q.status,'failed');
            t.verifyEqual(Q.run_line,['Fit qualification: failed at fit time (default selection): ' ...
                'sampler criterion failed: ' crit ' (failed); 2 fits (1 refits); stopped: ' why '.']);
            t.verifyEqual(Q.criteria(1,:),{'none',[crit ' (failed)'],NaN,NaN});
            t.verifySubstring(Q.strata(1).line,[crit ': failed (longest run per chain: 3, 12, 2, 4)']);
            t.verifyTrue(any(strcmp(Q.history,['Fit 2: 2000 warmup + 4000 sampling iterations; gate ' ...
                'failed (a frozen chain); decision stop (' why ').'])));
            t.verifyEqual(Q.history{end},['The run stopped after its last fit: stop (' why ').']);
            localVerifyNoRawCodes(t,Q,'frozen');
            %the cutoff is the record's: another cutoff, other words
            rel.out.conv.gamma_difftrt_refit.attempts(end).gate.strata(1).sampler.lp_frozen_run_min = 12;
            rel = PsyRATSensitivityDisplayFixture.withCertificate(rel);
            Q = psyrat_gamma_difftrt_gate_lines(rel);
            t.verifySubstring(Q.strata(1).line,'no run of 12 or more identical log-density values in any chain: failed');
        end

        function testSchema1RecordIsReadAsBefore(t)
            %A record fitted before the rulings (schema 1: no not_certified
            %column, no c_frozen): a tail-k crossing there IS a failure and
            %is counted under its criterion; nothing is marked; no frozen
            %criterion is shown. The same table read as schema 2 counts the
            %crossing as a mark instead.
            rel = PsyRATSensitivityDisplayFixture.withQualification(localRel(false,'n2'),'fail2');
            G = rel.out.conv.gamma_difftrt_refit.attempts(end).gate;
            qt = G.strata(1).quantities;
            qt.c_khat{7} = 'failed';
            qt.outcome{7} = 'failed';
            qt.reason{7} = 'khat_high';
            rel.out.conv.gamma_difftrt_refit.attempts(end).gate.strata(1).quantities = qt;
            rel = PsyRATSensitivityDisplayFixture.withCertificate(rel);
            Q = psyrat_gamma_difftrt_gate_lines(rel);
            t.verifyEqual(Q.schema,1);
            t.verifySubstring(Q.viewer,'5 quantities failed (R-hat: 3; tail ESS: 1; tail k: 1)');
            t.verifyEmpty(Q.marked);
            t.verifyFalse(contains(Q.strata(1).line,'frozen'));
            t.verifyFalse(contains(Q.strata(1).line,'Mean not certified'));
            t.verifyTrue(Q.mean_not_certified.known);
            t.verifyEmpty(Q.mean_not_certified.entries);
            %schema 2: the same crossing on a passing row is a mark, not a criterion
            rel2 = PsyRATSensitivityDisplayFixture.withQualification(localRel(false,'n2'),'pass_marked');
            Q2 = psyrat_gamma_difftrt_gate_lines(rel2);
            t.verifyFalse(any(strcmp(Q2.criteria(:,2),'tail k')));
            %Round 2, minor: schema 2 is G.schema == 2 only. The same record
            %with the column not_certified but schema 1 is read as schema 1:
            %the crossings are counted under tail k and nothing is marked.
            rel2.out.conv.gamma_difftrt_refit.attempts(end).gate.schema = 1;
            rel2 = PsyRATSensitivityDisplayFixture.withCertificate(rel2);
            Q3 = psyrat_gamma_difftrt_gate_lines(rel2);
            t.verifyEqual(Q3.schema,1);
            t.verifyEmpty(Q3.marked);
            t.verifyTrue(any(strcmp(Q3.criteria(:,2),'tail k')));
        end

        function testNewDecisionReasonsAreWorded(t)
            %Round 2: records postfit can produce. early_check_unavailable
            %always stops (postfit's table: a fit that may be refitted, with
            %the early check unavailable, stops); stopped_as_recorded ends a
            %replayed run.
            rel = PsyRATSensitivityDisplayFixture.withQualification(localRel(false,'n2'),'fail2');
            rel.out.conv.gamma_difftrt_refit.attempts(1).decision_reason = 'early_check_unavailable';
            rel.out.conv.gamma_difftrt_refit.final_decision_reason = 'early_check_unavailable';
            rel.out.conv.gamma_difftrt_qualification.final_decision_reason = 'early_check_unavailable';
            rel.out.conv.gamma_difftrt_qualification.early_check_passed = false;
            Q = psyrat_gamma_difftrt_gate_lines(rel);
            t.verifyTrue(any(contains(Q.history, ...
                'decision stop (the early convergence check could not be assessed; never refitted)')));
            t.verifySubstring(Q.viewer,'stopped: the early convergence check could not be assessed; never refitted');
            rel = PsyRATSensitivityDisplayFixture.withQualification(localRel(false,'n2'),'refit');
            rel.out.conv.gamma_difftrt_refit.attempts(3).decision_reason = 'stopped_as_recorded';
            rel.out.conv.gamma_difftrt_refit.final_decision_reason = 'stopped_as_recorded';
            rel.out.conv.gamma_difftrt_qualification.final_decision_reason = 'stopped_as_recorded';
            Q = psyrat_gamma_difftrt_gate_lines(rel);
            t.verifyTrue(any(contains(Q.history, ...
                'decision stop (stopped where the run it replays was stopped)')));
            t.verifySubstring(Q.viewer,'stopped: stopped where the run it replays was stopped');
        end

        function testFreshGateRecordIsWordedAsEvaluatedNow(t)
            %The entry for a gate evaluated at view or report time for a
            %selection (not stored with the result).
            rel = PsyRATSensitivityDisplayFixture.withQualification(localRel(false,'n2'),'pass_marked');
            G = rel.out.conv.gamma_difftrt_refit.attempts(end).gate;
            sel = struct('CI',0.9);
            Q = psyrat_gamma_difftrt_gate_lines('fresh',rel,G,sel,'view');
            t.verifyEqual(Q.status,'passed');
            t.verifyEqual(Q.viewer,['Fit qualification at this selection: the sampler and precision ' ...
                'gate was evaluated at view time for this selection and was met; 2 reported ' ...
                'quantities at this selection have their mean marked not certified (tail k): 2 ' ...
                'variance components; this verdict is not stored with the result.']);
            t.verifyTrue(Q.mean_not_certified.known);
            t.verifyTrue(Q.mean_not_certified.passed);
            t.verifyEqual(Q.mean_not_certified.source,'evaluated at view time for this selection');
            t.verifyEqual(size(Q.marked,1),2);
            Q = psyrat_gamma_difftrt_gate_lines('fresh',rel,G,sel,'report');
            t.verifySubstring(Q.viewer,'evaluated at report time for this selection');
            relf = PsyRATSensitivityDisplayFixture.withQualification(localRel(false,'n2'),'frozen');
            Gf = relf.out.conv.gamma_difftrt_refit.attempts(end).gate;
            Q = psyrat_gamma_difftrt_gate_lines('fresh',relf,Gf,sel,'view');
            t.verifyEqual(Q.status,'failed');
            t.verifySubstring(Q.viewer,['and was not met (sampler criterion failed: no run of 10 or ' ...
                'more identical log-density values in any chain (failed))']);
            t.verifyFalse(contains(Q.viewer,'passed'));
            Q = psyrat_gamma_difftrt_gate_lines('fresh',relf,struct('analysis15',1),sel,'view');
            t.verifyNotEqual(Q.status,'passed');
        end

        function testMarkedMeansInTheViewerVarianceTableAndItsExport(t)
            %Item 2: the two marked quantities are rows of the displayed
            %variance table. On screen they get the note column and the note
            %under the table; in the export a mean_note column and one header
            %line. The Estimate and interval columns are unchanged. Without a
            %mark the export has neither.
            env = localInstallDialogsOnly(t);
            pd = PsyRATGammaDifftrtFewOccFixture.withCase(false,'n2');
            T0 = psyrat_dynrel_varcomp_concat(psyrat_dynrel_summary(pd.rel,'ngrid',3));
            sym = cellstr(string(T0.symbol));
            pick = find(startsWith(sym,'sigma^2'),2);
            t.assertNumElements(pick,2,'premise: two variance rows to mark');
            names = strcat('varcomp.',sym(pick))';
            pd.rel = PsyRATSensitivityDisplayFixture.withQualification(pd.rel,'pass_marked',names);
            fig = localOpenViewer(t,pd);
            note0 = findall(fig,'Tag','psyrat_dynrel_qualification_note');
            t.assertFalse(contains(char(note0.String),'assessment unavailable'), ...
                ['premise: a record that belongs: ' char(note0.String) ' | ' localCertDiagnostic()]);
            vf = localPress(t,fig,'Show variance components','Dynamic reliability: variance components');
            tab = findall(vf,'Type','uitable','Tag','psyrat_dynrel_varcomp_table');
            t.assertNumElements(tab,1);
            t.verifyEqual(tab.ColumnName{7},'Estimate (mean) note');
            notes = tab.Data(:,7);
            t.verifyEqual(notes(pick)',{'mean not certified (k = 0.73)','mean not certified (k not estimable)'});
            t.verifyTrue(all(cellfun(@isempty,notes(setdiff(1:numel(notes),pick)))));
            t.verifyEqual(cell2mat(tab.Data(:,4)),round(T0.estimate,4),'the Estimate column changed');
            t.verifyEqual(cell2mat(tab.Data(:,5)),round(T0.ci_lower,4),'an interval was marked');
            note = findall(vf,'Tag','psyrat_dynrel_varcomp_note');
            t.assertNumElements(note,1);
            t.verifySubstring(char(note.String),'Mean not certified (sampler and precision gate, tail k');
            file = fullfile(env.g110.root,'marked.csv');
            res = G110WorkbookHarness.fireSave(fig,'Save variance table',file);
            t.assertEmpty(res.err,res.errText);
            text = fileread(file);
            t.verifyEqual(numel(strfind(text,'Mean not certified (sampler and precision gate')),1);
            t.verifyEqual(numel(strfind(text,'mean_note')),1);
            t.verifyEqual(numel(strfind(text,'mean not certified (k = 0.73)')),1);
            %control: no mark, no column, no line
            close(fig,'force');
            pd.rel = PsyRATSensitivityDisplayFixture.withQualification( ...
                PsyRATGammaDifftrtFewOccFixture.withCase(false,'n2').rel,'pass');
            fig = localOpenViewer(t,pd);
            file2 = fullfile(env.g110.root,'unmarked.csv');
            res = G110WorkbookHarness.fireSave(fig,'Save variance table',file2);
            t.assertEmpty(res.err,res.errText);
            text2 = fileread(file2);
            t.verifyFalse(contains(text2,'mean_note'));
            t.verifyFalse(contains(text2,'Mean not certified'));
        end

        function testMarkedParticipantSemInTheReport(t)
            %Item 2 in psyrat_report: an analysis-16 participant SEM marked
            %(participant.CES.<id>.SEMg); the participant file gains
            %sem_gen_pt_note and one header line; the variance file is
            %unchanged (nothing of it is marked).
            pd = PsyRATGammaDifftrtFewOccFixture.withCase(true,'n2');
            plain = psyrat_report(pd,'ngrid',3,'outdir',localFolder(t),'format','.csv');
            id = char(string(pd.rel.out.ssinfo{1}.id(1)));
            names = {['participant.CES.' id '.SEMg'],'varcomp.q6'};
            pd.rel = PsyRATSensitivityDisplayFixture.withQualification(pd.rel,'pass_marked',names);
            report = psyrat_report(pd,'ngrid',3,'outdir',localFolder(t),'format','.csv');
            t.verifyTrue(ismember('sem_gen_pt_note',report.tables.ssrel.Properties.VariableNames));
            t.verifyEqual(report.tables.ssrel.sem_gen_pt_note{1},'mean not certified (k = 0.73)');
            t.verifyTrue(all(cellfun(@isempty,report.tables.ssrel.sem_gen_pt_note(2:end))));
            f = report.files{endsWith(report.files,'_ssrel.csv')};
            t.verifyEqual(numel(strfind(fileread(f),['participant ' id ', relative-error SEM (k = 0.73)'])),1);
            t.verifyFalse(contains(fileread(f),'SEMg'),'a raw quantity code in the file');
            %the variance file: no row of it is marked (varcomp.q6 is no row)
            fv = report.files{endsWith(report.files,'_varcomp.csv')};
            fp = plain.files{endsWith(plain.files,'_varcomp.csv')};
            t.verifyFalse(contains(fileread(fv),'Mean not certified'));
            t.verifyFalse(ismember('mean_note',report.tables.varcomp.Properties.VariableNames));
            t.verifyEqual(height(report.tables.varcomp),height(plain.tables.varcomp));
            t.verifyNotEmpty(fp);
            %a selection other than the default: the stored marks do not apply
            other = psyrat_report(pd,'ngrid',3,'CI',0.9,'outdir',localFolder(t),'format','.csv');
            t.verifyFalse(ismember('sem_gen_pt_note',other.tables.ssrel.Properties.VariableNames));
        end

        function testMarkTableLeavesAnUnmarkedTableAsItIs(t)
            pd = PsyRATGammaDifftrtFewOccFixture.withCase(false,'n2');
            T = psyrat_dynrel_varcomp_concat(psyrat_dynrel_summary(pd.rel,'ngrid',3));
            M = struct('known',true,'count',1,'source','x', ...
                'entries',{{1,'none','varcomp.not_a_row','khat_high',0.8}});
            [T2,lines] = psyrat_gamma_difftrt_mark_table(T,M,'varcomp');
            t.verifyTrue(isequal(T2,T));
            t.verifyEmpty(lines);
            M.known = false;
            M.entries{1,3} = ['varcomp.' char(string(T.symbol(1)))];
            [T3,lines] = psyrat_gamma_difftrt_mark_table(T,M,'varcomp');
            t.verifyTrue(isequal(T3,T),'marks applied although not known for this selection');
            t.verifyEmpty(lines);
        end

        function testLabelCarriesTheMarkedMeansSentence(t)
            %Round 2, ruling 2, with synthetic labels. The GENERAL CLAUSE
            %follows every validated label, count or none, on every carrier;
            %the SPECIFIC SENTENCE (with the count) only where asked (a table
            %carrier) and only when the count is known and above zero; no
            %hedge when it is not known; the Development-only label adds
            %neither.
            pd = PsyRATGammaDifftrtFewOccFixture.withCase(false,'n2');
            A = struct('applicable',true,'table_label','supported','label','supported', ...
                'status','validated_label','text','TEST LINE analysis15','reasons',{{}}, ...
                'region_unchecked',false,'outside_region',false, ...
                'qualification_source','gate_evaluated');
            L = struct('analysis15',A,'analysis16',struct('applicable',false,'status', ...
                'not_applicable','label','','table_label',''), ...
                'gate_record',struct('analysis15',struct('mean_not_certified',struct('count',2))));
            summ = struct('gamma_difftrt_target',pd.rel.out.gamma_difftrt_target, ...
                'gamma_difftrt_label',L);
            clause = psyrat_gamma_difftrt_lines('general_clause');
            t.verifyEqual(clause,['A result can carry this label while one or more of its ' ...
                'reported quantities have a mean marked not certified (tail k).']);
            specific = ['At this selection, 2 reported quantities have their mean marked not ' ...
                'certified (tail k): 2 variance components.'];
            lines = psyrat_gamma_difftrt_lines(summ);           %a summary: no count
            t.verifyEqual(lines{1},['Supported Gamma dynamic two-facet difference: TEST LINE ' ...
                'analysis15 ' clause]);
            t.verifyFalse(any(contains(lines,'At this selection')));
            lines = psyrat_gamma_difftrt_lines(summ,false,true); %a table carrier
            t.verifyEqual(nnz(strcmp(lines,specific)),1);
            summ.gamma_difftrt_label.gate_record.analysis15.mean_not_certified.count = 0;
            lines = psyrat_gamma_difftrt_lines(summ,false,true);
            t.verifyTrue(endsWith(lines{1},clause),'the clause is unconditional');
            t.verifyFalse(any(contains(lines,'At this selection')));
            summ.gamma_difftrt_label.gate_record = [];
            summ.gamma_difftrt_label.analysis15.qualification_source = 'stored_fit_verdict';
            lines = psyrat_gamma_difftrt_lines(summ,false,true); %count not known here
            t.verifyTrue(endsWith(lines{1},clause));
            t.verifyFalse(any(contains(lines,'At this selection')));
            t.verifyFalse(any(contains(lines,'not recorded')),'a hedge sentence');
            t.verifyEqual(nnz(contains(lines,'not certified')),1,'one statement only');
            %the label's own copy is read first (round 2, ruling 2)
            summ.gamma_difftrt_label.analysis15.mean_not_certified = struct('count',2, ...
                'count_at_kind',[2 2 2],'n_participant_rows',0);
            lines = psyrat_gamma_difftrt_lines(summ,false,true);
            t.verifyEqual(nnz(strcmp(lines,specific)),1);
            dev = summ;
            dev.gamma_difftrt_label.analysis15.status = 'development_only';
            dev.gamma_difftrt_label.analysis15.label = 'development_only';
            t.verifyFalse(any(contains(psyrat_gamma_difftrt_lines(dev,false,true),'not certified')));
        end

        function testSecondaryAnalysis15LabelCarriesTheClause(t)
            %Second review of 999267d, finding 11. On an analysis-16 result
            %whose own label differs from the analysis-15 label, the carrier
            %adds a line with the analysis-15 label. When that label is
            %validated it is a label line of its own, so it carries the
            %general clause (ruling 2a), also when it is the only validated
            %label shown (analysis 16 Development-only, the review's case),
            %and when both are validated but differ. A Development-only
            %secondary label adds no clause. Every carrier that prints the
            %line (the export header, the participant-table note, the
            %provenance lines and the report's estimand note) takes it from
            %psyrat_gamma_difftrt_lines, which is tested here. Synthetic
            %labels, as in testLabelCarriesTheMarkedMeansSentence.
            %FAILS WITHOUT THE FIX: the line ends at "Supported." with no
            %clause.
            pd = PsyRATGammaDifftrtFewOccFixture.withCase(true,'n2');
            t.assertEqual(pd.rel.analysis,'ic_diff_dynrel_sserrvar_trt','premise: an analysis-16 result');
            clause = psyrat_gamma_difftrt_lines('general_clause');
            A = struct('applicable',true,'table_label','supported','label','supported', ...
                'status','validated_label','text','TEST LINE analysis15','reasons',{{}}, ...
                'region_unchecked',false,'outside_region',false, ...
                'qualification_source','gate_evaluated');
            D = struct('applicable',true,'table_label','development_only','label','development_only', ...
                'status','development_only','text','','reasons',{{'label_table:development_only'}}, ...
                'region_unchecked',false,'outside_region',false, ...
                'qualification_source','not_evaluated');
            L = struct('analysis15',A,'analysis16',D,'gate_record',[]);
            summ = struct('gamma_difftrt_target',pd.rel.out.gamma_difftrt_target, ...
                'gamma_difftrt_label',L);
            %pre-freeze review, C3: the secondary label carries its own text
            %line, as the primary label line does
            want = ['Analysis-15 quantities of this result (group surface and variance ' ...
                'components): Supported. TEST LINE analysis15 ' clause];
            for specific = {false,true}
                lines = psyrat_gamma_difftrt_lines(summ,true,specific{1});
                t.verifyTrue(startsWith(lines{1},'Gamma dynamic two-facet'), ...
                    'premise: the own analysis-16 label is Development-only');
                t.verifyEqual(lines{end},want);
                t.verifyEqual(nnz(contains(lines,clause)),1,'one clause, on the validated line');
            end
            %both validated, different labels: each label line has its clause
            E = A;
            E.label = 'experimental';
            E.table_label = 'experimental';
            E.text = 'TEST LINE analysis16';
            summ.gamma_difftrt_label.analysis16 = E;
            lines = psyrat_gamma_difftrt_lines(summ,true);
            t.verifyTrue(endsWith(lines{1},clause));
            t.verifyEqual(lines{end},want);
            %a Development-only secondary label carries no clause
            summ.gamma_difftrt_label.analysis15 = D;
            lines = psyrat_gamma_difftrt_lines(summ,true);
            t.verifyEqual(lines{end},['Analysis-15 quantities of this result (group surface ' ...
                'and variance components): no maturity label assigned.']);
            t.verifyEqual(nnz(contains(lines,clause)),1,'the own label''s clause only');
        end

        function testRealLabelTableRouteCarriesTheSentence(t)
            %Item 4 through the real resolver with the TEST label table that
            %the certificate tests use (validated digests = this result's):
            %the stored verdict is reused, and the provenance lines (whose
            %carrier holds the stored qualification) add the sentence when
            %the stored count is above zero. Slow: one gate, one finalize.
            bd = fullfile(t.projectRoot(),'bundled_dependents');
            addpath(fullfile(bd,'MatlabStan-2.15.1.0'),fullfile(bd,'MatlabProcessManager-0.5.1'));
            name = 'PSYRAT_GAMMA_DIFFTRT_RECORD_DIR';
            old = getenv(name);
            t.addTeardown(@() setenv(name,old));
            setenv(name,'');
            rel = PsyRATSensitivityDisplayFixture.finalizedResult(t.projectRoot(),false);
            rel.out.conv.gamma_difftrt_qualification.analysis15.mean_not_certified = ...
                struct('count',2,'count_at_kind',[2 2 2], ...
                'quantities',{{'stratum G1: varcomp.a','stratum G1: varcomp.b'}});
            T = psyrat_gamma_difftrt_label_table();
            C = rel.out.gamma_difftrt_certificate;
            %pre-freeze review, C2: a complete entry (record and region)
            T.record = 'TEST RECORD (TestGammaDifftrtSensitivityDisplay)';
            for an = {'analysis15','analysis16'}
                T.(an{1}).label = 'supported';
                T.(an{1}).text = ['TEST LINE ' an{1}];
                T.(an{1}).region = PsyRATSensitivityDisplayFixture.wideRegion();
                T.(an{1}).validated_fit_digest = C.fit.digest;
                T.(an{1}).validated_summary_digest = C.summary_at_fit.digest;
            end
            L = psyrat_gamma_difftrt_qualification(rel,[],struct('label_table',T));
            t.assertEqual(L.analysis15.status,'validated_label', ...
                ['the resolver gave no validated label with the test table: ' ...
                strjoin(L.analysis15.reasons,', ')]);
            pd = struct('rel',rel,'ver','test','gamma_difftrt_label',L);
            lines = psyrat_provenance_lines(pd);
            t.verifyEqual(nnz(strcmp(lines,['At this selection, 2 reported quantities have their ' ...
                'mean marked not certified (tail k): 2 variance components.'])),1, ...
                strjoin(lines,newline));
        end

        function testStaleSentenceFollowsTheReason(t)
            %Addendum item 4: the sentence of a stale record follows its
            %reason (record_stale:content among them); an unknown reason gets
            %the general sentence.
            rel = localRel(false,'n2');
            cases = {'record_stale:content','no longer matches the content check'; ...
                'record_stale:seed','made from another seed'; ...
                'record_stale:summary_closure','other summary code'; ...
                'record_stale:stored_b','not the draws the record was made from'; ...
                'record_stale:something_new','does not belong to this result as it is now'};
            for k = 1:size(cases,1)
                T = PsyRATSensitivityDisplayFixture.sensitivityTable('record_stale');
                T.reasons = cases(k,1);
                D = psyrat_gamma_difftrt_sensitivity_rows(T,rel,1);
                st = D.head(startsWith(D.head,'Stratum none. Status: record stale'));
                t.assertNumElements(st,1,cases{k,1});
                t.verifySubstring(st{1},cases{k,2},cases{k,1});
                t.verifyFalse(contains(st{1},'reopen'),cases{k,1});
            end
        end

        function testIntervalWidthIsComparedExactlyAndPrintedInFull(t)
            %Second review, item 2: the resolver's exact comparison, and
            %enough digits to tell the width from the default.
            rel = PsyRATSensitivityDisplayFixture.withQualification(localRel(false,'n2'),'pass');
            Q = psyrat_gamma_difftrt_gate_lines(rel,struct('CI',0.9500004));
            t.verifySubstring(Q.viewer,'(interval width 0.9500004)');
            Q = psyrat_gamma_difftrt_gate_lines(rel,struct('CI',0.95 + 1e-13));
            t.verifySubstring(Q.viewer,'Not evaluated at the displayed selection (interval width 0.9500000000001');
            Q = psyrat_gamma_difftrt_gate_lines(rel,struct('CI',0.95));
            t.verifyFalse(contains(Q.viewer,'Not evaluated'));
        end

        % ================================================ unit 10c round 2

        function testFailedRunKeepsTheMarksAndCertifiesNothing(t)
            %Ruling 1: a schema-2 run that FAILED the gate, with one marked
            %quantity. The mark is kept, worded "in addition ... crossed the
            %tail-k rule"; no sentence calls anything certified, in the
            %stored, the fresh and the evaluated entries and in the table.
            rel = PsyRATSensitivityDisplayFixture.withQualification(localRel(false,'n2'),'fail_marked');
            G = rel.out.conv.gamma_difftrt_refit.attempts(end).gate;
            sel = struct('CI',0.9);
            L = PsyRATSensitivityDisplayFixture.evaluatedLabel(rel,'unqualified',G,sel);
            Qs = {psyrat_gamma_difftrt_gate_lines(rel), ...
                psyrat_gamma_difftrt_gate_lines('fresh',rel,G,sel,'view'), ...
                psyrat_gamma_difftrt_gate_lines('evaluated',rel,L,sel,'report')};
            whats = {'stored','fresh','evaluated'};
            for k = 1:3
                Q = Qs{k};
                what = whats{k};
                t.verifyEqual(Q.status,'failed',what);
                t.verifySubstring(Q.viewer,['in addition, the means of 1 reported quantity at ' ...
                    'this selection crossed the tail-k rule: 1 variance component'],what);
                texts = [{Q.viewer; Q.run_line}; Q.lines; {Q.strata.line}'];
                t.verifyFalse(any(contains(texts,'certified by its own rule')),what);
                t.verifyFalse(any(contains(texts,'Mean not certified')),what);
                t.verifyFalse(any(contains(texts,'have their mean marked')),what);
                t.verifyFalse(any(contains(texts,'has its mean marked')),what);
                t.verifyTrue(any(startsWith(Q.lines,['Quantities whose means crossed the tail-k ' ...
                    'rule (1 over every coefficient kind; the fit did not meet the gate'])),what);
                t.verifySubstring(Q.strata(1).line,['In addition, the means of these reported ' ...
                    'quantities at this selection crossed the tail-k rule: 1 variance component'],what);
                M = Q.mean_not_certified;
                t.verifyTrue(M.known,what);
                t.verifyFalse(M.passed,what);
                T = table({'none';'none'},{'q5';'q4'},[1;2],'VariableNames',{'stratum','symbol','estimate'});
                [T2,mlines] = psyrat_gamma_difftrt_mark_table(T,M,'varcomp');
                t.verifyEqual(T2.mean_note,{'mean crossed the tail-k rule (k = 0.73)';''},what);
                t.assertNumElements(mlines,1,what);
                t.verifyTrue(startsWith(mlines{1},['The fit did not meet the sampler and precision ' ...
                    'gate; in addition, the means of these quantities crossed the tail-k rule']),what);
                t.verifyFalse(contains(mlines{1},'certified by its own rule'),what);
                localVerifyNoRawCodes(t,Q,what);
            end
            %Round 4, Major 2: the gate MET in a run that is NOT qualified
            %(the early check failed), at the default selection. Never "the
            %gate was not met"; "the fit is not qualified (reason)".
            relu = PsyRATSensitivityDisplayFixture.withQualification(localRel(false,'n2'),'unqualified_marked');
            Gu = relu.out.conv.gamma_difftrt_refit.attempts(end).gate;
            Lu = PsyRATSensitivityDisplayFixture.evaluatedLabel(relu,'unqualified',Gu,sel);
            Lu.analysis15.reasons = {'gate_not_passed_for_selection','early_check_failed'};
            Qu = {psyrat_gamma_difftrt_gate_lines(relu), ...
                psyrat_gamma_difftrt_gate_lines('evaluated',relu,Lu,sel,'view')};
            why = 'the early convergence check failed';
            for k = 1:2
                Q = Qu{k};
                what = sprintf('unqualified %d',k);
                t.verifyEqual(Q.status,'failed',[what ' | ' localCertDiagnostic()]);
                M = Q.mean_not_certified;
                t.verifyEqual(M.state,'unqualified',what);
                t.verifyFalse(M.passed,what);
                texts = [{Q.viewer; Q.run_line}; Q.lines; {Q.strata.line}'];
                t.verifyFalse(any(contains(texts,'did not meet')),[what ': ' strjoin(texts,' | ')]);
                t.verifyFalse(any(contains(texts,'certified by its own rule')),what);
                t.verifyTrue(any(startsWith(Q.lines,['Quantities whose means crossed the tail-k ' ...
                    'rule (1 over every coefficient kind; the gate was met, but the fit is not ' ...
                    'qualified (' why ')'])),what);
                [T3,mlines] = psyrat_gamma_difftrt_mark_table(T,M,'varcomp');
                t.verifyEqual(T3.mean_note,{'mean crossed the tail-k rule (k = 0.73)';''},what);
                t.verifyTrue(startsWith(mlines{1},['The sampler and precision gate was met, but ' ...
                    'the fit is not qualified (' why '); the means of these quantities crossed ' ...
                    'the tail-k rule']),what);
                localVerifyNoRawCodes(t,Q,what);
            end
            t.verifySubstring(Qu{1}.strata(1).line,['gate of this stratum was met at fit time, ' ...
                'but the run is not qualified (' why ')']);
            t.verifySubstring(Qu{2}.viewer,['and was met, but the fit is not qualified (' why ...
                '); in addition, the means of 1 reported quantity at this selection crossed the ' ...
                'tail-k rule: 1 variance component; this verdict is not stored']);
            %control: the same mark in a passing run is worded as certified
            relp = PsyRATSensitivityDisplayFixture.withQualification(localRel(false,'n2'), ...
                'pass_marked',struct('name','varcomp.q5','kind','khat_high','khat',0.73,'stratum',1));
            [~,mlines] = psyrat_gamma_difftrt_mark_table(T, ...
                psyrat_gamma_difftrt_gate_lines(relp).mean_not_certified,'varcomp');
            t.verifySubstring(mlines{1},'its interval is certified by its own rule');
        end

        function testOneKindEvaluationThroughTheRealResolver(t)
            %Review pass 2, Major 1: an analysis-16 gate evaluated at ONE
            %coefficient kind gives count_at_kind [NaN NaN n]. Through the
            %real resolver (its copy of the marks into the label) and a real
            %gate record, the label's count, the qualification line's and the
            %tables' must be one number, and a validated label then carries
            %the specific sentence. The policy seam (tail-k maximum -Inf, as
            %TestGammaDifftrtGate uses it) makes every positive quantity a
            %mark, so the count is not zero; a call through the seam cannot
            %pass, so the validated label is set on a copy for the sentence.
            %Slow: the real finalized analysis-16 result (cached), one gate.
            rel = localRealResult(t,true);
            Tl = psyrat_gamma_difftrt_label_table();
            C = rel.out.gamma_difftrt_certificate;
            %pre-freeze review, C2: a complete entry (record and region)
            Tl.record = 'TEST RECORD (TestGammaDifftrtSensitivityDisplay)';
            for an = {'analysis15','analysis16'}
                Tl.(an{1}).label = 'supported';
                Tl.(an{1}).text = ['TEST LINE ' an{1}];
                Tl.(an{1}).region = PsyRATSensitivityDisplayFixture.wideRegion();
                Tl.(an{1}).validated_fit_digest = C.fit.digest;
                Tl.(an{1}).validated_summary_digest = C.summary_at_fit.digest;
            end
            P = psyrat_gamma_difftrt_policy();
            P.gate.positive.khat_max = -Inf;
            gatefn = @(R,s) psyrat_gamma_difftrt_gate(R,s,P);
            %integ-det-c: at the default width a one-kind selection is a
            %SUBSET of the default kinds, and the resolver reuses a stored
            %analysis-16 PASS there without evaluating the gate
            %(psyrat_gamma_difftrt_qualification, local_reuse: "elseif
            %all(ismember(S.reltype,stored.reltype)) reuse = true; pass_only
            %= true"). Another interval width is not a default selection,
            %so the gate is evaluated, at the one kind: the viewer's route at
            %width 0.9 with one coefficient kind on screen.
            sel = struct('CI',0.9,'reltype',3);
            L = psyrat_gamma_difftrt_qualification(rel,sel,struct('label_table',Tl,'gate_fn',gatefn));
            A16 = L.analysis16;
            t.assertEqual(L.gate_calls,1,sprintf(['premise: the gate was evaluated | status %s, ' ...
                'label %s, qualification_source %s, reasons {%s}, resolver reasons {%s}, ' ...
                'errors {%s}'],A16.status,A16.label,local_field(A16,'qualification_source'), ...
                strjoin(A16.reasons,', '),strjoin(L.reasons,', '),strjoin(L.errors,', ')));
            g = L.gate_record.analysis16.mean_not_certified;
            t.assertTrue(isnan(g.count_at_kind(1)) && isnan(g.count_at_kind(2)) && ...
                isfinite(g.count_at_kind(3)) && g.count_at_kind(3) > 0, ...
                ['premise: a one-kind record with marks: ' mat2str(g.count_at_kind)]);
            n = g.count_at_kind(3);
            nl = psyrat_gamma_difftrt_lines('marked_count',struct('gamma_difftrt_label',L),'analysis16');
            Q = psyrat_gamma_difftrt_gate_lines('evaluated',rel,L,sel,'view');
            t.verifyEqual([nl Q.mean_not_certified.count],[n n], ...
                'the label and the qualification line give different counts');
            L2 = L;
            L2.analysis16.status = 'validated_label';
            L2.analysis16.label = 'supported';
            L2.analysis16.text = 'TEST LINE analysis16';
            lines = psyrat_gamma_difftrt_lines(struct('gamma_difftrt_target', ...
                rel.out.gamma_difftrt_target,'gamma_difftrt_label',L2),true,true);
            t.verifyEqual(nnz(startsWith(lines,sprintf(['At this selection, %d reported ' ...
                'quantities have their mean marked not certified (tail k): '],n))),1, ...
                strjoin(lines,' | '));
        end

        function testEvaluatedMetGateInAnUnqualifiedFitReadsAlikeEverywhere(t)
            %Final review, Major 2: after an evaluation on request, the
            %table marks took their state from the gate record alone and
            %read a met gate as qualified ("its interval is certified by its
            %own rule") while the qualification line read "was met, but the
            %fit is not qualified". Real path: a finalized analysis-15 result
            %with one planted tail-k crossing, its stored early check made a
            %failure (the run stopped for it), the TEST label table, width
            %0.9, the gate evaluated on request; then the report's variance
            %file, and the viewer's line, variance window and export. Slow:
            %one finalize (cached), one gate evaluation in each route.
            rel = localRealResult(t,false,'crossing');
            q = rel.out.conv.gamma_difftrt_qualification;
            q.early_check_passed = false;
            q.qualified = false;
            q.analysis15.qualified = false;
            q.analysis15.codes = {'early_check_failed'};
            q.analysis15.reasons = {'early_check_failed'};
            q.final_decision = 'stop';
            q.final_decision_reason = 'early_check_failed';
            rel.out.conv.gamma_difftrt_qualification = q;
            d = PsyRATSensitivityDisplayFixture.installLabelTable(rel,'supported');
            t.addTeardown(@() PsyRATSensitivityDisplayFixture.uninstallFolder(d, ...
                {'psyrat_gamma_difftrt_label_table'}));
            middle = ['The sampler and precision gate was met, but the fit is not qualified ' ...
                '(the early convergence check failed); the means of these quantities crossed ' ...
                'the tail-k rule'];
            %the report
            pd = struct('rel',rel,'ver','test','proc',struct('savename','unqualified_eval.psyrat'));
            report = psyrat_report(pd,'ngrid',3,'CI',0.9,'evaluate_gate',true, ...
                'outdir',localFolder(t),'format','.csv');
            line = report.provenance(startsWith(report.provenance, ...
                'Fit qualification at this selection:'));
            t.assertNumElements(line,1,[strjoin(report.provenance,' | ') ' | ' localCertDiagnostic()]);
            t.assertSubstring(line{1},['was met, but the fit is not qualified (the early ' ...
                'convergence check failed); in addition, the means of 1 reported quantity'], ...
                'premise: the gate met at 0.9 with one marked mean, the fit not qualified');
            fv = report.files{endsWith(report.files,'_varcomp.csv')};
            text = fileread(fv);
            t.verifyEqual(numel(strfind(text,middle)),1,fv);
            t.verifyFalse(contains(text,'certified by its own rule'),fv);
            t.verifyEqual(nnz(strcmp(report.tables.varcomp.mean_note, ...
                'mean crossed the tail-k rule (k = 0.964)')),1);
            %the viewer: evaluate on request, then the variance window and its export
            env = localInstallDialogsOnly(t);
            qd = PsyRATSensitivityDisplayFixture.installQuestdlg('Evaluate');
            t.addTeardown(@() PsyRATSensitivityDisplayFixture.uninstallFolder(qd,{'questdlg'}));
            pdv = struct('rel',rel,'ver','test','proc',struct('savename','unqualified_view.psyrat'));
            fig = localOpenViewer(t,pdv);
            localSetEdit(fig,'0.95','0.9');
            localPress(t,fig,'Show variance components','Dynamic reliability: variance components');
            localPress(t,fig,'Qualification details','Dynamic reliability: fit qualification');
            qn = findall(fig,'Tag','psyrat_dynrel_qualification_note');
            t.assertSubstring(char(qn.String),'was met, but the fit is not qualified', ...
                'premise: the viewer evaluated the gate at 0.9');
            vf = localPress(t,fig,'Show variance components','Dynamic reliability: variance components');
            vnote = findall(vf,'Tag','psyrat_dynrel_varcomp_note');
            t.assertNumElements(vnote,1);
            t.verifySubstring(char(vnote.String),middle);
            t.verifyFalse(contains(char(vnote.String),'certified by its own rule'));
            tab = findall(vf,'Type','uitable','Tag','psyrat_dynrel_varcomp_table');
            k = find(strcmp(tab.ColumnName,'Estimate (mean) note'),1);
            t.assertNotEmpty(k,'no mark column after the evaluation');
            t.verifyEqual(nnz(strcmp(tab.Data(:,k),'mean crossed the tail-k rule (k = 0.964)')),1);
            file = fullfile(env.g110.root,'unqualified.csv');
            res = G110WorkbookHarness.fireSave(fig,'Save variance table',file);
            t.assertEmpty(res.err,res.errText);
            text = fileread(file);
            t.verifyEqual(numel(strfind(text,middle)),1);
            t.verifyFalse(contains(text,'certified by its own rule'));
        end

        function testNoProductCallerUsesTheFreshEntry(t)
            %Final review, Major 2: the 'fresh' entry cannot know whether the
            %selection is qualified, so no file of the toolbox may call it;
            %the product callers use 'evaluated' with the resolver's output.
            root = t.projectRoot();
            files = [dir(fullfile(root,'subroutines','**','*.m')); dir(fullfile(root,'*.m'))];
            hits = {};
            for k = 1:numel(files)
                f = fullfile(files(k).folder,files(k).name);
                if strcmp(files(k).name,'psyrat_gamma_difftrt_gate_lines.m')
                    continue
                end
                code = regexprep(fileread(f),'%[^\n]*','');   %comments do not count
                if ~isempty(regexp(code,'gamma_difftrt_gate_lines\s*\(\s*''fresh''','once'))
                    hits{end+1} = f; %#ok<AGROW>
                end
            end
            t.verifyEmpty(hits,strjoin(hits,newline));
        end

        function testEveryPolicyReasonCodeHasWords(t)
            %Review pass 2, minor: no reason code prints raw. Every code of
            %the policy's three lists has its own words; an unknown code
            %prints a general phrase with the code in parentheses; a
            %stratum-level 'code:detail' reason is worded with its detail.
            P = psyrat_gamma_difftrt_policy();
            codes = [reshape(P.refit.allowed_reasons,1,[]) reshape(P.refit.never_retried_reasons,1,[]) ...
                reshape(P.gate.mean_not_certified_reasons,1,[]) ...
                {'early_check_failed','final_fit_category_not_passed','analysis15_gate_not_passed', ...
                'finalize_error','gate_not_evaluable','gate_record_missing', ...
                'label_binding_unavailable'}];   %(code review of the solfix2 diff, round 2)
            general = 'a reason without a description here';
            for k = 1:numel(codes)
                w = psyrat_gamma_difftrt_gate_lines('code_words',codes{k});
                t.verifyFalse(startsWith(w,general),['no words for ' codes{k}]);
                t.verifyFalse(contains(w,'_'),['a raw code in the words for ' codes{k} ': ' w]);
            end
            t.verifyEqual(psyrat_gamma_difftrt_gate_lines('code_words','x_new_code'), ...
                [general ' (x_new_code)']);
            rel = PsyRATSensitivityDisplayFixture.withQualification(localRel(false,'n2'),'fail2');
            rel.out.conv.gamma_difftrt_refit.attempts(end).gate.strata(1).reasons = ...
                {'sampler_diag_unavailable:lp_unusable'};
            rel = PsyRATSensitivityDisplayFixture.withCertificate(rel);
            Q = psyrat_gamma_difftrt_gate_lines(rel);
            t.verifySubstring(Q.strata(1).line, ...
                'Stratum-level reasons: sampler diagnostics unavailable (lp_unusable).', ...
                localCertDiagnostic());
            t.verifyFalse(contains(Q.viewer,'sampler_diag_unavailable'),Q.viewer);
        end

        function testCountIsAtTheDisplayedCoefficientKind(t)
            %Ruling 3: the count shown is the rows of the DISPLAYED kind,
            %never the sum over the three; stored, fresh, the stored
            %qualification and the label give the same number for the same
            %selection; the details give the count by kind. A participant
            %marked at CE only is not counted at CES.
            rel = localRel(true,'n2');
            marks = struct('name',{'participant.CE.4.SEMd','participant.CES.5.SEMg','varcomp.q7'}, ...
                'kind',{'khat_high','khat_unavailable','khat_high'},'khat',{0.73,NaN,0.8}, ...
                'stratum',{1,1,1});
            rel = PsyRATSensitivityDisplayFixture.withQualification(rel,'pass_marked',marks);
            G = rel.out.conv.gamma_difftrt_refit.attempts(end).gate;
            %the stored qualification only (the gate record made unreadable)
            relq = rel;
            relq.out.conv.gamma_difftrt_refit.attempts(end).gate.strata = [];
            relq = PsyRATSensitivityDisplayFixture.withCertificate(relq);
            want = [2 1 2];             %CE: q7 + CE row; CS: q7; CES: q7 + CES row
            for kind = 1:3
                sel = struct('reltype',kind);
                what = sprintf('kind %d',kind);
                Qs = psyrat_gamma_difftrt_gate_lines(rel,sel);
                Qf = psyrat_gamma_difftrt_gate_lines('fresh',rel,G,sel,'view');
                Qq = psyrat_gamma_difftrt_gate_lines(relq,sel);
                %a gate evaluated at this kind alone leaves the other two
                %entries NaN (psyrat_gamma_difftrt_gate, count_at_kind); the
                %label is made from that record in the resolver's form
                %(round 4; the real route: testOneKindEvaluationThroughTheRealResolver)
                Gk = G;
                Gk.analysis16.mean_not_certified.count_at_kind(setdiff(1:3,kind)) = NaN;
                L = PsyRATSensitivityDisplayFixture.evaluatedLabel(rel,'validated_label',Gk,sel);
                nl = psyrat_gamma_difftrt_lines('marked_count',struct('gamma_difftrt_label',L), ...
                    'analysis16');
                t.verifyEqual([Qs.mean_not_certified.count Qf.mean_not_certified.count ...
                    Qq.mean_not_certified.count nl],repmat(want(kind),1,4),what);
            end
            Q = psyrat_gamma_difftrt_gate_lines(rel,struct('reltype',2));
            t.verifySubstring(Q.viewer,['1 reported quantity at this selection has its mean ' ...
                'marked not certified (tail k): 1 variance component;'],'kind 2');
            Q = psyrat_gamma_difftrt_gate_lines(rel);   %the viewer opens at kind 3
            t.verifySubstring(Q.viewer,['2 reported quantities at this selection have their ' ...
                'mean marked not certified (tail k): 1 variance component, 1 participant SEM ' ...
                '(exported participant table);']);
            t.verifyEqual(nnz(strcmp(Q.lines,['By coefficient kind: 1 variance component ' ...
                '(every kind); participant SEMs at equivalence: 1, at stability: 0, at ' ...
                'equivalence and stability: 1. The count shown with a table is that of its ' ...
                'coefficient kind.'])),1);
            %the participant table of each kind marks only its own row
            T = table({'none';'none'},[4;5],[1;1],[1;1],'VariableNames', ...
                {'stratum','id','sem_gen_pt','sem_dep_pt'});
            [T3,~] = psyrat_gamma_difftrt_mark_table(T,Q.mean_not_certified,'ssrel',3);
            t.verifyEqual(T3.sem_gen_pt_note,{'';'mean not certified (k not estimable)'});
            t.verifyFalse(ismember('sem_dep_pt_note',T3.Properties.VariableNames));
            [T1,~] = psyrat_gamma_difftrt_mark_table(T,Q.mean_not_certified,'ssrel',1);
            t.verifyEqual(T1.sem_dep_pt_note,{'mean not certified (k = 0.73)';''});
            [T2,~] = psyrat_gamma_difftrt_mark_table(T,Q.mean_not_certified,'ssrel',2);
            t.verifyTrue(isequal(T2,T),'kind 2 has no marked participant row');
        end

        function testNumericAndDottedIdsAreMatched(t)
            %The seam's id text (char(string(id))): a numeric id, and an id
            %holding dots (the quantity follows the last dot).
            rel = localRel(true,'n2');
            marks = struct('name',{'participant.CES.7.SEMg','participant.CES.a.b.SEMd'}, ...
                'kind',{'khat_high','khat_high'},'khat',{0.73,0.81},'stratum',{1,1});
            rel = PsyRATSensitivityDisplayFixture.withQualification(rel,'pass_marked',marks);
            Q = psyrat_gamma_difftrt_gate_lines(rel);
            t.verifyEqual(Q.marked(:,2),{'participant 7, relative-error SEM (equivalence and stability)'; ...
                'participant a.b, absolute-error SEM (equivalence and stability)'});
            Tn = table({'none';'none'},[7;8],[1;1],'VariableNames',{'stratum','id','sem_gen_pt'});
            [Tn2,lines] = psyrat_gamma_difftrt_mark_table(Tn,Q.mean_not_certified,'ssrel',3);
            t.verifyEqual(Tn2.sem_gen_pt_note,{'mean not certified (k = 0.73)';''});
            t.verifySubstring(lines{1},'participant 7, relative-error SEM (k = 0.73)');
            Tc = table({'none';'none'},{'a.b';'a'},[1;1],'VariableNames',{'stratum','id','sem_dep_pt'});
            [Tc2,lines] = psyrat_gamma_difftrt_mark_table(Tc,Q.mean_not_certified,'ssrel',3);
            t.verifyEqual(Tc2.sem_dep_pt_note,{'mean not certified (k = 0.81)';''});
            t.verifySubstring(lines{1},'participant a.b, absolute-error SEM (k = 0.81)');
            localVerifyNoRawCodes(t,Q,'ids');
        end

        function testMarksInSeveralStrata(t)
            %Marks in two strata: each stratum line counts its own, the run
            %line counts all of them at the displayed kind, and a table row
            %is matched by its stratum as well as its name.
            rel = localRel(true,'two');
            marks = struct('name',{'varcomp.q5','participant.CES.3.SEMg','participant.CS.3.SEMd'}, ...
                'kind',{'khat_high','khat_unavailable','khat_high'},'khat',{0.73,NaN,0.9}, ...
                'stratum',{1,2,2});
            rel = PsyRATSensitivityDisplayFixture.withQualification(rel,'pass_marked',marks);
            Q = psyrat_gamma_difftrt_gate_lines(rel);
            t.assertNumElements(Q.strata,2);
            t.verifySubstring(Q.viewer,['2 reported quantities at this selection have their ' ...
                'mean marked not certified (tail k): 1 variance component, 1 participant SEM']);
            t.verifySubstring(Q.strata(1).line,'Mean not certified at this selection: 1 variance component (');
            t.verifySubstring(Q.strata(2).line,['Mean not certified at this selection: 1 participant ' ...
                'SEM (exported participant table) (']);
            t.verifyEqual(Q.marked(:,1),{'G1';'G2';'G2'});
            T = table({'G1';'G2'},[3;3],[1;1],'VariableNames',{'stratum','id','sem_gen_pt'});
            [T2,~] = psyrat_gamma_difftrt_mark_table(T,Q.mean_not_certified,'ssrel',3);
            t.verifyEqual(T2.sem_gen_pt_note,{'';'mean not certified (k not estimable)'});
            V = table({'G1';'G2'},{'q5';'q5'},[1;1],'VariableNames',{'stratum','symbol','estimate'});
            [V2,~] = psyrat_gamma_difftrt_mark_table(V,Q.mean_not_certified,'varcomp');
            t.verifyEqual(V2.mean_note,{'mean not certified (k = 0.73)';''});
        end

        function testEarlierSummaryCodeDoesNotApplyTheMarks(t)
            %Ruling 4 (a READING): under earlier summary code the stored marks
            %are NOT applied to the tables; each table carries one note that
            %says so, in words true on every carrier. Review pass 2, Blocker:
            %the variance window, opened through its button, must show its
            %table (it read a note line as a mark column and failed).
            env = localInstallDialogsOnly(t);
            pd = PsyRATGammaDifftrtFewOccFixture.withCase(false,'n2');
            T0 = psyrat_dynrel_varcomp_concat(psyrat_dynrel_summary(pd.rel,'ngrid',3));
            sym = cellstr(string(T0.symbol));
            pick = find(startsWith(sym,'sigma^2'),2);
            t.assertNumElements(pick,2,'premise: two variance rows to mark');
            pd.rel = PsyRATSensitivityDisplayFixture.staleRecord( ...
                PsyRATSensitivityDisplayFixture.withQualification(pd.rel,'pass_marked', ...
                strcat('varcomp.',sym(pick))'),'summary');
            note = ['The stored gate record, made under earlier summary code, marked the mean of ' ...
                '2 reported quantities (over every coefficient kind) not certified; the marks are ' ...
                'not applied to this table, because the installed summary code differs from the ' ...
                'code at fit time.'];
            Q = psyrat_gamma_difftrt_gate_lines(pd.rel);
            t.assertEqual(Q.status,'not_reestablished',localCertDiagnostic());
            t.verifyFalse(Q.mean_not_certified.known);
            t.verifyEqual(Q.mean_not_certified.note,note);
            texts = [{Q.viewer; Q.run_line}; Q.lines; {Q.strata.line}'];
            t.verifyFalse(any(contains(texts,'certified by its own rule')));
            %the viewer: the window opens with its table, unmarked, and the note
            fig = localOpenViewer(t,pd);
            vf = localPress(t,fig,'Show variance components','Dynamic reliability: variance components');
            tab = findall(vf,'Type','uitable','Tag','psyrat_dynrel_varcomp_table');
            t.assertNumElements(tab,1,'the variance window has no table');
            t.verifyFalse(any(strcmp(tab.ColumnName,'Estimate (mean) note')));
            t.verifyEqual(size(tab.Data,1),height(T0));
            vnote = findall(vf,'Tag','psyrat_dynrel_varcomp_note');
            t.assertNumElements(vnote,1);
            t.verifySubstring(char(vnote.String),note);
            %its export: the note once, no column
            file = fullfile(env.g110.root,'earlier.csv');
            res = G110WorkbookHarness.fireSave(fig,'Save variance table',file);
            t.assertEmpty(res.err,res.errText);
            text = fileread(file);
            t.verifyEqual(numel(strfind(text,note)),1);
            t.verifyFalse(contains(text,'mean_note'));
            %psyrat_report: the same in its file
            report = psyrat_report(pd,'ngrid',3,'outdir',localFolder(t),'format','.csv');
            t.verifyFalse(ismember('mean_note',report.tables.varcomp.Properties.VariableNames));
            fv = report.files{endsWith(report.files,'_varcomp.csv')};
            t.verifyEqual(numel(strfind(fileread(fv),note)),1);
        end

        function testViewerMarksFollowTheSelection(t)
            %The viewer's variance table after a selection change: marked at
            %the default interval width, not marked at another (the stored
            %marks do not apply there), marked again back at the default.
            localInstallDialogsOnly(t);
            pd = PsyRATGammaDifftrtFewOccFixture.withCase(false,'n2');
            T0 = psyrat_dynrel_varcomp_concat(psyrat_dynrel_summary(pd.rel,'ngrid',3));
            sym = cellstr(string(T0.symbol));
            pick = find(startsWith(sym,'sigma^2'),2);
            t.assertNumElements(pick,2,'premise: two variance rows to mark');
            pd.rel = PsyRATSensitivityDisplayFixture.withQualification(pd.rel,'pass_marked', ...
                strcat('varcomp.',sym(pick))');
            fig = localOpenViewer(t,pd);
            note0 = findall(fig,'Tag','psyrat_dynrel_qualification_note');
            t.assertFalse(contains(char(note0.String),'assessment unavailable'), ...
                ['premise: a record that belongs: ' char(note0.String) ' | ' localCertDiagnostic()]);
            steps = {'0.95',true; '0.9',false; '0.95',true};
            current = '0.95';
            for k = 1:size(steps,1)
                if ~strcmp(steps{k,1},current)
                    localSetEdit(fig,current,steps{k,1});
                    current = steps{k,1};
                end
                vf = localPress(t,fig,'Show variance components','Dynamic reliability: variance components');
                tab = findall(vf,'Type','uitable','Tag','psyrat_dynrel_varcomp_table');
                t.assertNumElements(tab,1);
                marked = any(strcmp(tab.ColumnName,'Estimate (mean) note'));
                t.verifyEqual(marked,steps{k,2},sprintf('step %d (width %s)',k,current));
                note = findall(vf,'Tag','psyrat_dynrel_varcomp_note');
                hasline = ~isempty(note) && contains(char(note.String),'Mean not certified');
                t.verifyEqual(hasline,steps{k,2},sprintf('step %d note',k));
                close(vf,'force');
            end
        end

        function testEstimandNoteAndProvenanceGiveOneStatement(t)
            %Ruling 2: one result, one header, one statement. The report's
            %files carry the specific sentence once (in the provenance), the
            %estimand note carries the general clause and no count, and the
            %count read from the summary's label equals the provenance
            %carrier's (the label is read first). Slow: the real finalized
            %result (cached), one report.
            rel = localRealResult(t);
            rel.out.conv.gamma_difftrt_qualification.analysis15.mean_not_certified = ...
                struct('count',2,'count_at_kind',[2 2 2], ...
                'quantities',{{'stratum G1: varcomp.a','stratum G1: varcomp.b'}});
            d = PsyRATSensitivityDisplayFixture.installLabelTable(rel,'supported');
            t.addTeardown(@() PsyRATSensitivityDisplayFixture.uninstallFolder(d, ...
                {'psyrat_gamma_difftrt_label_table'}));
            specific = ['At this selection, 2 reported quantities have their mean marked not ' ...
                'certified (tail k): 2 variance components.'];
            clause = psyrat_gamma_difftrt_lines('general_clause');
            pd = struct('rel',rel,'ver','test','proc',struct('savename','one_statement.psyrat'));
            report = psyrat_report(pd,'ngrid',3,'outdir',localFolder(t),'format','.csv');
            t.assertTrue(any(startsWith(report.provenance,'Supported Gamma')), ...
                ['premise: a validated label | ' strjoin(report.provenance,' | ')]);
            t.verifyEqual(nnz(strcmp(report.provenance,specific)),1);
            t.verifySubstring(report.estimand_note,clause);
            t.verifyFalse(contains(report.estimand_note,'At this selection'));
            fv = report.files{endsWith(report.files,'_varcomp.csv')};
            t.verifyEqual(numel(strfind(fileread(fv),specific)),1,fv);
            %the two carriers of one label give one count
            summ = psyrat_dynrel_summary(rel,'ngrid',3);
            carrier = rel.out;
            carrier.gamma_difftrt_label = summ.gamma_difftrt_label;
            n1 = psyrat_gamma_difftrt_lines('marked_count',summ,'analysis15');
            n2 = psyrat_gamma_difftrt_lines('marked_count',carrier,'analysis15');
            t.verifyEqual([n1 n2],[2 2]);
        end

        function testFigureAtTheStoredDefaultCarriesTheClauseOnly(t)
            %Ruling 2: the figure shows no table, so a validated label from
            %the stored verdict brings the general clause and no count (not
            %even when the count is known), and no hedge.
            pd = PsyRATGammaDifftrtFewOccFixture.withCase(false,'n2');
            rel = PsyRATSensitivityDisplayFixture.withQualification(pd.rel,'pass_marked');
            summ = psyrat_dynrel_summary(rel,'ngrid',3);
            L = PsyRATSensitivityDisplayFixture.evaluatedLabel(rel,'validated_label',[],struct());
            L.gate_record = [];
            L.gate_calls = 0;
            L.analysis15.qualification_source = 'stored_fit_verdict';
            clause = psyrat_gamma_difftrt_lines('general_clause');
            %second review of 0ca2128, finding 2: a validated caption needs
            %the result and a true 'label_current'; the hand-built label gets
            %its true answer from this test's double of the service
            localInstallLabelCurrent(t,true);
            for n = [2 0]
                L.analysis15.mean_not_certified = struct('count',n,'count_at_kind',[n n n], ...
                    'n_participant_rows',0);
                summ.gamma_difftrt_label = L;
                f = psyrat_dynrelplot(summ,'gcoeff',2,'rel',rel);
                cap = findall(f,'Tag','psyrat_gamma_difftrt_caption');
                t.assertNumElements(cap,1);
                captext = strjoin(cellstr(string(cap.String)),' ');
                close(f,'force');
                t.verifyEqual(numel(strfind(captext,clause)),1,sprintf('count %d',n));
                t.verifyFalse(contains(captext,'At this selection'),sprintf('count %d',n));
                t.verifyFalse(contains(captext,'may be marked'),sprintf('count %d',n));
            end
        end

        % ================================================ unit 10c: evaluation on request

        function testEvaluatedPassWithMarkedQuantities(t)
            %An evaluation on request that returns a pass with two marked
            %quantities: the line and the details say "evaluated at view time
            %for this selection" and "met; 2 quantities with mean not
            %certified"; the variance table marks the two rows; the label
            %carrier adds the sentence; the figure caption its short form.
            %(The resolver's output L is built in its documented layout
            %around the fixture's gate record; the real evaluation is
            %exercised by testViewerEvaluatesTheGateOnRequest.)
            pd = PsyRATGammaDifftrtFewOccFixture.withCase(false,'n2');
            sel = struct('CI',0.9);
            summ = psyrat_dynrel_summary(pd.rel,'ngrid',3,'CI',0.9);
            T0 = psyrat_dynrel_varcomp_concat(summ);
            sym = cellstr(string(T0.symbol));
            pick = find(startsWith(sym,'sigma^2'),2);
            t.assertNumElements(pick,2);
            rel = PsyRATSensitivityDisplayFixture.withQualification(pd.rel,'pass_marked', ...
                strcat('varcomp.',sym(pick))');
            G = rel.out.conv.gamma_difftrt_refit.attempts(end).gate;
            L = PsyRATSensitivityDisplayFixture.evaluatedLabel(rel,'validated_label',G,sel);
            Q = psyrat_gamma_difftrt_gate_lines('evaluated',rel,L,sel,'view');
            t.verifyEqual(Q.viewer,['Fit qualification at this selection: the sampler and precision ' ...
                'gate was evaluated at view time for this selection and was met; 2 reported ' ...
                'quantities at this selection have their mean marked not certified (tail k): 2 ' ...
                'variance components; this verdict is not stored with the result.']);
            %pre-freeze review, C8: the label's text line rides on this line too
            t.verifyEqual(Q.lines{end},['Label for this selection: Supported (validated for this ' ...
                'selection). TEST LINE ' psyrat_gamma_difftrt_lines('general_clause')]);
            t.verifyTrue(any(startsWith(Q.lines,'Quantities with mean not certified (2 over every coefficient kind;')));
            localVerifyNoRawCodes(t,Q,'evaluated pass');
            [Tm,mlines] = psyrat_gamma_difftrt_mark_table(T0,Q.mean_not_certified,'varcomp');
            t.verifyEqual(Tm.mean_note(pick)',{'mean not certified (k = 0.73)', ...
                'mean not certified (k not estimable)'});
            t.verifySubstring(mlines{1},'evaluated at view time for this selection');
            summ.gamma_difftrt_label = L;
            clause = psyrat_gamma_difftrt_lines('general_clause');
            lines = psyrat_gamma_difftrt_lines(summ,false,true);
            t.verifyEqual(nnz(strcmp(lines,['At this selection, 2 reported quantities have their ' ...
                'mean marked not certified (tail k): 2 variance components.'])),1);
            t.verifyTrue(endsWith(lines{1},clause));
            %(second review of 0ca2128, finding 2) the result and a true
            %'label_current' answer, from this test's double of the service
            localInstallLabelCurrent(t,true);
            f = psyrat_dynrelplot(summ,'gcoeff',2,'rel',rel);
            t.addTeardown(@() close(f,'force'));
            cap = findall(f,'Tag','psyrat_gamma_difftrt_caption');
            t.assertNumElements(cap,1);
            captext = strjoin(cellstr(string(cap.String)),' ');
            t.verifySubstring(captext,clause);
            t.verifyFalse(contains(captext,'At this selection'),'a count on the figure');
        end

        function testFigureCaptionNeedsTheResultAndRecheckOnExport(t)
            %Second review of 0ca2128, finding 2. A validated caption needs
            %the result (rel) and a true answer of the resolver's
            %'label_current' service. Without rel the caption is the
            %Development-only one. A figure drawn while the answer was true
            %asks again when its Save figure (PNG/PDF) button exports, and
            %redraws the caption when the answer is now false, so a withdrawn
            %label is not published. The answers come from this test's double
            %of the service, installed after every label was built.
            %FAILS WITHOUT THE FIX: without rel the caption printed
            %"Supported"; the export kept the validated caption.
            pd = PsyRATGammaDifftrtFewOccFixture.withCase(false,'n2');
            rel = PsyRATSensitivityDisplayFixture.withQualification(pd.rel,'pass_marked');
            summ = psyrat_dynrel_summary(rel,'ngrid',3);
            L = PsyRATSensitivityDisplayFixture.evaluatedLabel(rel,'validated_label',[],struct());
            summ.gamma_difftrt_label = L;
            env = localInstallDialogsOnly(t);
            key = localInstallLabelCurrent(t,true);
            %Without the result the caption describes the estimand and asks for no label.
            f = psyrat_dynrelplot(summ,'gcoeff',2);
            cap = findall(f,'Tag','psyrat_gamma_difftrt_caption');
            t.assertNumElements(cap,1);
            t.verifyTrue(startsWith(char(string(cap.String(1))),'Surface: population mean components plus '), ...
                'a validated caption without the result');
            t.verifyEmpty(getappdata(0,key),'the service was asked without the result');
            close(f,'force');
            %with the result and a true answer: the validated caption
            f = psyrat_dynrelplot(summ,'gcoeff',2,'rel',rel);
            t.addTeardown(@() close(f,'force'));
            cap = findall(f,'Tag','psyrat_gamma_difftrt_caption');
            t.assertTrue(startsWith(char(string(cap.String(1))),'Supported:'), ...
                'premise: the validated caption is drawn');
            %the answer changes; the export asks again and redraws
            localInstallLabelCurrent(t,false);
            file = fullfile(env.g110.root,'figure.png');
            res = G110WorkbookHarness.fireSave(f,'Save figure',file);
            t.assertEmpty(res.err,res.errText);
            t.verifyTrue(isfile(file),'the figure was not exported');
            cap = findall(f,'Tag','psyrat_gamma_difftrt_caption');
            t.verifyTrue(startsWith(char(string(cap.String(1))),'Surface: population mean components plus '), ...
                'the export kept a withdrawn label');
            t.verifyFalse(any(contains(cellstr(string(cap.String)),'TEST LINE')), ...
                'the validated text line stayed on the exported figure');
            %(review of f807153, minor 1) a check that cannot be made fails
            %closed: a figure whose stored summary is gone is not exported,
            %one console line says why, and its caption turns
            %back to its estimand description. Before the fix the validated caption
            %was exported as it was.
            localInstallLabelCurrent(t,true);
            f2 = psyrat_dynrelplot(summ,'gcoeff',2,'rel',rel);
            t.addTeardown(@() close(f2,'force'));
            cap2 = findall(f2,'Tag','psyrat_gamma_difftrt_caption');
            t.assertTrue(startsWith(char(string(cap2.String(1))),'Supported:'), ...
                'premise: the validated caption is drawn');
            f2.UserData = rmfield(f2.UserData,'summary');
            file2 = fullfile(env.g110.root,'figure2.png');
            res = G110WorkbookHarness.fireSave(f2,'Save figure',file2);
            t.assertEmpty(res.err,res.errText);
            t.verifyFalse(isfile(file2),'a figure whose caption could not be checked was exported');
            t.verifySubstring(res.out,'Saved no figure');
            t.verifyTrue(startsWith(char(string(cap2.String(1))),'Surface: population mean components plus '), ...
                'the unchecked caption kept its validated label');
        end

        function testEvaluatedFrozenChainFailure(t)
            %An evaluation on request that fails on a frozen chain.
            rel = PsyRATSensitivityDisplayFixture.withQualification(localRel(false,'n2'),'frozen');
            G = rel.out.conv.gamma_difftrt_refit.attempts(end).gate;
            sel = struct('CI',0.9);
            L = PsyRATSensitivityDisplayFixture.evaluatedLabel(rel,'unqualified',G,sel);
            Q = psyrat_gamma_difftrt_gate_lines('evaluated',rel,L,sel,'report');
            t.verifyEqual(Q.status,'failed');
            t.verifyEqual(Q.run_line,['Fit qualification at this selection: the sampler and ' ...
                'precision gate was evaluated at report time for this selection and was not met ' ...
                '(sampler criterion failed: no run of 10 or more identical log-density values in ' ...
                'any chain (failed)); this verdict is not stored with the result.']);
            t.verifyTrue(any(contains(Q.lines,['no run of 10 or more identical log-density values ' ...
                'in any chain: failed (longest run per chain: 3, 12, 2, 4)'])));
            t.verifyFalse(any(contains(Q.lines,'Label for this selection:')));
            localVerifyNoRawCodes(t,Q,'evaluated frozen');
            t.verifyFalse(any(contains(Q.lines,'passed')));
            %no gate record: said, and unavailable
            L.gate_record = [];
            Q = psyrat_gamma_difftrt_gate_lines('evaluated',rel,L,sel,'report');
            t.verifyEqual(Q.status,'unavailable');
            t.verifySubstring(Q.viewer,'could not be evaluated at report time for this selection');
        end

        function testEvaluatedUnknownQualificationCertifiesNothing(t)
            %Second review of 999267d, finding 8. The resolver leaves the
            %driving analysis's numerically_qualified empty when it did not
            %decide that analysis at this selection (its label table entry
            %says Development-only, or its provenance failed) while the other
            %analysis of the result had the gate evaluated, so L.gate_record
            %is set. The 'evaluated' entry read only an explicit false as
            %"not qualified", so a met gate read as qualified and its marked
            %means' intervals as certified. Now only an explicit true allows
            %those words; [] and a missing field are the 'unknown' state,
            %whose words claim nothing about the intervals, in the line, the
            %details, the stratum lines and the table marks alike.
            %Built at the formatter: no product caller reaches this today
            %(the viewer and the report offer the evaluation only when the
            %own analysis's first reason is gate_not_evaluated_for_selection).
            %FAILS WITHOUT THE FIX: the state is 'qualified', Q.status
            %'passed', and the line says "was met; 2 reported quantities ...
            %have their mean marked not certified", the mark-table line
            %"... its interval is certified by its own rule".
            rel = PsyRATSensitivityDisplayFixture.withQualification(localRel(true,'n2'),'pass_marked');
            G = rel.out.conv.gamma_difftrt_refit.attempts(end).gate;
            t.assertTrue(isequal(G.analysis16.passed,true) && isequal(G.analysis16.evaluable,true), ...
                'premise: the analysis-16 gate of the record was met');
            sel = struct('CI',0.9);
            L = PsyRATSensitivityDisplayFixture.evaluatedLabel(rel,'validated_label',G,sel);
            L.analysis16.status = 'development_only';
            L.analysis16.label = 'development_only';
            L.analysis16.text = '';
            L.analysis16.reasons = {'label_table:development_only'};
            unknown = ['was met, but whether the fit is qualified at this selection was not ' ...
                'established'];
            middle = ['The sampler and precision gate was met, but whether the fit is qualified ' ...
                'at this selection was not established; the means of these quantities crossed ' ...
                'the tail-k rule'];
            lab = char(string(rel.out.labels{1}));
            T = table({lab;lab},{'q5';'q4'},[1;2],'VariableNames',{'stratum','symbol','estimate'});
            cases = {'empty','missing'};
            for k = 1:numel(cases)
                Lk = L;
                if strcmp(cases{k},'empty')
                    Lk.analysis16.numerically_qualified = [];
                else
                    Lk.analysis16 = rmfield(Lk.analysis16,'numerically_qualified');
                end
                what = cases{k};
                Q = psyrat_gamma_difftrt_gate_lines('evaluated',rel,Lk,sel,'view');
                M = Q.mean_not_certified;
                t.verifyEqual(M.state,'unknown',what);
                t.verifyFalse(M.passed,what);
                t.verifyEqual(Q.status,'not_established',what);
                t.verifyEqual(Q.viewer,['Fit qualification at this selection: the sampler and ' ...
                    'precision gate was evaluated at view time for this selection and ' unknown ...
                    '; in addition, the means of 2 reported quantities at this selection crossed ' ...
                    'the tail-k rule: 2 variance components; this verdict is not stored with the ' ...
                    'result.'],what);
                t.verifyTrue(any(startsWith(Q.lines,['Quantities whose means crossed the tail-k ' ...
                    'rule (2 over every coefficient kind; the gate was met, but whether the fit is ' ...
                    'qualified at this selection was not established):'])),what);
                t.verifySubstring(Q.strata(1).line,['was met at this selection, but whether the ' ...
                    'fit is qualified at this selection was not established'],what);
                texts = [{Q.viewer; Q.run_line}; Q.lines; {Q.strata.line}'];
                t.verifyFalse(any(contains(texts,'certified by its own rule')),what);
                t.verifyFalse(any(contains(texts,'mean marked not certified')),what);
                t.verifyFalse(any(contains(texts,'not qualified')),[what ': not known, not "not qualified"']);
                t.verifyFalse(any(contains(texts,'for this selection and passed')),what);
                [T2,mlines] = psyrat_gamma_difftrt_mark_table(T,M,'varcomp');
                t.verifyEqual(T2.mean_note,{'mean crossed the tail-k rule (k = 0.73)';''},what);
                t.assertNumElements(mlines,1,what);
                t.verifyTrue(startsWith(mlines{1},middle),[what ': ' mlines{1}]);
                t.verifyFalse(contains(mlines{1},'certified by its own rule'),what);
                localVerifyNoRawCodes(t,Q,what);
            end
            %control: an explicit true keeps the qualified words
            Q = psyrat_gamma_difftrt_gate_lines('evaluated',rel, ...
                PsyRATSensitivityDisplayFixture.evaluatedLabel(rel,'validated_label',G,sel),sel,'view');
            t.verifyEqual(Q.mean_not_certified.state,'qualified');
            t.verifyEqual(Q.status,'passed');
        end

        function testReportEvaluatesTheGateOnlyWhenAsked(t)
            %psyrat_report at a non-default interval width, with the TEST
            %label table (a path double of the label table, outside both
            %certificates), on a real finalized result. Without
            %'evaluate_gate' nothing is evaluated and no line says so; with
            %it, the provenance carries the fresh record's words. Slow: one
            %gate evaluation at fit time (cached per session), one at report
            %time.
            rel = localRealResult(t);
            d = PsyRATSensitivityDisplayFixture.installLabelTable(rel,'supported');
            t.addTeardown(@() PsyRATSensitivityDisplayFixture.uninstallFolder(d, ...
                {'psyrat_gamma_difftrt_label_table'}));
            pd = struct('rel',rel,'ver','test','proc',struct('savename','evaluate_gate.psyrat'));
            plain = psyrat_report(pd,'ngrid',3,'CI',0.9);
            t.verifyFalse(any(contains(plain.provenance,'evaluated at report time')), ...
                'the gate was evaluated without the request');
            asked = psyrat_report(pd,'ngrid',3,'CI',0.9,'evaluate_gate',true);
            hit = asked.provenance(startsWith(asked.provenance, ...
                'Fit qualification at this selection: the sampler and precision gate was evaluated at report time for this selection and'));
            t.verifyNumElements(hit,1,strjoin(asked.provenance,newline));
            if isscalar(hit)
                t.verifySubstring(hit{1},'this verdict is not stored with the result');
            end
        end

        function testViewerEvaluatesTheGateOnRequest(t)
            %The viewer route: a non-default width, the summary, then the
            %qualification details; the question dialog answers Evaluate (a
            %path double) and the line and the details carry the fresh
            %record's words. Slow: one real gate evaluation.
            rel = localRealResult(t);
            localInstallDialogsOnly(t);
            d = PsyRATSensitivityDisplayFixture.installLabelTable(rel,'supported');
            t.addTeardown(@() PsyRATSensitivityDisplayFixture.uninstallFolder(d, ...
                {'psyrat_gamma_difftrt_label_table'}));
            q = PsyRATSensitivityDisplayFixture.installQuestdlg('Evaluate');
            t.addTeardown(@() PsyRATSensitivityDisplayFixture.uninstallFolder(q,{'questdlg'}));
            pd = struct('rel',rel,'ver','test','proc',struct('savename','viewer_eval.psyrat'));
            fig = localOpenViewer(t,pd);
            localSetEdit(fig,'0.95','0.9');
            localPress(t,fig,'Show variance components','Dynamic reliability: variance components');
            df = localPress(t,fig,'Qualification details','Dynamic reliability: fit qualification');
            note = findall(fig,'Tag','psyrat_dynrel_qualification_note');
            want = ['Fit qualification at this selection: the sampler and precision gate was ' ...
                'evaluated at view time for this selection and'];
            t.verifyTrue(startsWith(char(note.String),want),char(note.String));
            box = findall(df,'Tag','psyrat_dynrel_qualification_details');
            t.verifyTrue(startsWith(box.String{1},want),box.String{1});
            t.verifyTrue(any(startsWith(box.String,'Label for this selection:')));
        end

        function testViewerNotNowEvaluatesNothing(t)
            %Second review of 999267d, finding 13. The zero-call check of the
            %"Not now" route must be able to fail, so the evaluation path is
            %made ELIGIBLE: the real finalized result, the TEST label table
            %(a path double outside both certificates), and a width other
            %than the default, where the resolver's first reason is
            %gate_not_evaluated_for_selection and the viewer asks. No double
            %of a summary-closure file is installed (the counting doubles of
            %install() shadow three, which makes the summary certificate
            %unavailable and the path ineligible). What is counted: the
            %questdlg double's calls (the question was asked: the PREMISE,
            %an assertion, so a path that stopped asking fails here instead
            %of passing vacuously) and the label-table double's calls. Only
            %the resolver reads the label table, and the resolver is the
            %only route by which the viewer reaches the gate (the viewer
            %never calls psyrat_gamma_difftrt_gate), so a label resolution
            %during the press means the gate path was entered.
            %FAILS WHEN: the viewer evaluates (resolves) before or without
            %asking, or "Not now" keeps or applies anything (the count, the
            %line or the details change). The old pass 2 of
            %testViewerQualificationLineAndDetails could not fail: no label
            %table double, and the counting doubles shadow closure files.
            %Slow: the cached real result; no gate is evaluated.
            rel = localRealResult(t);
            localInstallDialogsOnly(t);
            d = PsyRATSensitivityDisplayFixture.installLabelTable(rel,'supported');
            t.addTeardown(@() PsyRATSensitivityDisplayFixture.uninstallFolder(d, ...
                {'psyrat_gamma_difftrt_label_table'}));
            q = PsyRATSensitivityDisplayFixture.installQuestdlg('Not now');
            t.addTeardown(@() PsyRATSensitivityDisplayFixture.uninstallFolder(q,{'questdlg'}));
            t.addTeardown(@() PsyRATSensitivityDisplayFixture.resetCalls());
            pd = struct('rel',rel,'ver','test','proc',struct('savename','viewer_not_now.psyrat'));
            fig = localOpenViewer(t,pd);
            localSetEdit(fig,'0.95','0.9');
            localPress(t,fig,'Show variance components','Dynamic reliability: variance components');
            note = findall(fig,'Tag','psyrat_dynrel_qualification_note');
            before = char(note.String);
            PsyRATSensitivityDisplayFixture.resetCalls();
            df = localPress(t,fig,'Qualification details','Dynamic reliability: fit qualification');
            C = PsyRATSensitivityDisplayFixture.calls();
            t.assertEqual(C.questdlg,1,['premise: the eligible path asked the question | ' ...
                localCertDiagnostic()]);
            t.verifyEqual(C.label_table,0,'a label resolution (the only route to the gate) ran');
            t.verifyEqual(char(note.String),before,'"Not now" changed the qualification line');
            box = findall(df,'Tag','psyrat_dynrel_qualification_details');
            t.verifyFalse(any(contains(box.String,'evaluated at view time')));
            %"Not now" keeps nothing: the question is asked again
            localPress(t,fig,'Qualification details','Dynamic reliability: fit qualification');
            C = PsyRATSensitivityDisplayFixture.calls();
            t.verifyEqual([C.questdlg C.label_table],[2 0],'"Not now" kept something, or evaluated');
        end

        function testViewerDiscardsAnEvaluationWhenTheSelectionChanged(t)
            %Second review of 999267d, finding 5. The details window captures
            %the selection and its key together; the evaluation runs for that
            %pair; the verdict is applied only while the displayed summary
            %still has that key, and is otherwise discarded with one console
            %line. The interruption is made deterministic: the label-table
            %double runs an action when the evaluation's resolver first reads
            %the table (a stand-in for a Plot or Show press that MATLAB runs
            %at the drawnow just before the evaluation; code review of the
            %solfix2 diff, note (a): a press during the question itself is
            %caught earlier, testViewerDoesNotStartAnEvaluationWhenTheSelectionChanged),
            %which changes the width from 0.9 to 0.8 and presses Show
            %variance components. The 0.9 verdict must then not appear on the
            %0.8 display, nor later on the 0.9 display (it was discarded, not
            %kept).
            %FAILS WITHOUT THE FIX: the verdict was stored under the LIVE key
            %(0.8) and applied to the 0.8 summary, so its line read
            %"evaluated at view time" with 0.8 displayed, and no console line
            %was printed.
            %What a unit test cannot show: that MATLAB's own callback queue
            %runs such a press at figure(), questdlg's uiwait or drawnow (the
            %GUI click-through checks that). Slow: one real gate evaluation.
            rel = localRealResult(t);
            localInstallDialogsOnly(t);
            d = PsyRATSensitivityDisplayFixture.installLabelTable(rel,'supported');
            t.addTeardown(@() PsyRATSensitivityDisplayFixture.uninstallFolder(d, ...
                {'psyrat_gamma_difftrt_label_table'}));
            q = PsyRATSensitivityDisplayFixture.installQuestdlg('Evaluate');
            t.addTeardown(@() PsyRATSensitivityDisplayFixture.uninstallFolder(q,{'questdlg'}));
            t.addTeardown(@() PsyRATSensitivityDisplayFixture.resetCalls());
            pd = struct('rel',rel,'ver','test','proc',struct('savename','viewer_switch.psyrat'));
            fig = localOpenViewer(t,pd);
            localSetEdit(fig,'0.95','0.9');
            localPress(t,fig,'Show variance components','Dynamic reliability: variance components');
            note = findall(fig,'Tag','psyrat_dynrel_qualification_note');
            PsyRATSensitivityDisplayFixture.resetCalls();
            PsyRATSensitivityDisplayFixture.setLabelTableAction(@() localSwitchSelection(fig,'0.9','0.8'));
            name = 'Dynamic reliability: fit qualification';
            before = findall(groot,'Type','figure','Name',name);
            out = evalc('G110WorkbookHarness.pressButton(fig,''Qualification details'');');
            PsyRATSensitivityDisplayFixture.setLabelTableAction([]);
            df = setdiff(findall(groot,'Type','figure','Name',name),before);
            t.assertNumElements(df,1,'the details window did not open');
            C = PsyRATSensitivityDisplayFixture.calls();
            t.assertEqual(C.questdlg,1,['premise: the eligible path asked the question | ' ...
                localCertDiagnostic()]);
            t.assertNotEmpty(findall(fig,'Style','edit','String','0.8'), ...
                'premise: the action set the width to 0.8 during the evaluation');
            t.verifyFalse(contains(out,'was not started'), ...
                'premise: the evaluation started (the selection changed after the question)');
            msg = 'the gate evaluated on request was not applied';
            t.verifyEqual(numel(strfind(out,msg)),1,out);
            t.verifySubstring(char(note.String),'interval width 0.8', ...
                'the line does not describe the displayed 0.8 selection');
            t.verifyFalse(contains(char(note.String),'evaluated at view time'), ...
                ['the 0.9 verdict was applied to the 0.8 display: ' char(note.String)]);
            box = findall(df,'Tag','psyrat_dynrel_qualification_details');
            t.verifyFalse(any(contains(box.String,'evaluated at view time')), ...
                'the discarded verdict reached the details window');
            %back at 0.9: the verdict was discarded, not kept for later
            localSetEdit(fig,'0.8','0.9');
            localPress(t,fig,'Show variance components','Dynamic reliability: variance components');
            t.verifySubstring(char(note.String),'interval width 0.9');
            t.verifyFalse(contains(char(note.String),'evaluated at view time'), ...
                ['a discarded verdict was applied later: ' char(note.String)]);
        end

        function testViewerDoesNotStartAnEvaluationWhenTheSelectionChanged(t)
            %Code review of the solfix2 diff, note (a). A press run while the
            %question dialog is open (the questdlg double's action: width 0.9
            %to 0.8, Show variance components) must discard the request
            %BEFORE the one to two minutes of evaluation, with one console
            %line, and evaluate nothing. Whether the evaluation started is
            %observed through the label-table double: the questdlg action,
            %after its own Show press (which reads the table for the 0.8
            %summary), arms a one-shot action that records the next table
            %read, which is the evaluation's resolver reading it.
            %FAILS WITHOUT THE FIX: the evaluation ran (the record is set),
            %and the console said "was not applied" after it instead of "was
            %not started" before it.
            %Slow: the cached real result; no gate is evaluated after the fix.
            rel = localRealResult(t);
            localInstallDialogsOnly(t);
            d = PsyRATSensitivityDisplayFixture.installLabelTable(rel,'supported');
            t.addTeardown(@() PsyRATSensitivityDisplayFixture.uninstallFolder(d, ...
                {'psyrat_gamma_difftrt_label_table'}));
            q = PsyRATSensitivityDisplayFixture.installQuestdlg('Evaluate');
            t.addTeardown(@() PsyRATSensitivityDisplayFixture.uninstallFolder(q,{'questdlg'}));
            t.addTeardown(@() PsyRATSensitivityDisplayFixture.resetCalls());
            flag = 'PsyRATTestEvaluationStarted';
            t.addTeardown(@() localRemoveAppdata(flag));
            pd = struct('rel',rel,'ver','test','proc',struct('savename','viewer_nostart.psyrat'));
            fig = localOpenViewer(t,pd);
            localSetEdit(fig,'0.95','0.9');
            localPress(t,fig,'Show variance components','Dynamic reliability: variance components');
            note = findall(fig,'Tag','psyrat_dynrel_qualification_note');
            PsyRATSensitivityDisplayFixture.resetCalls();
            localRemoveAppdata(flag);
            PsyRATSensitivityDisplayFixture.setQuestdlgAction(@() localSwitchAndWatch(fig,flag));
            out = evalc('G110WorkbookHarness.pressButton(fig,''Qualification details'');');
            PsyRATSensitivityDisplayFixture.setQuestdlgAction([]);
            PsyRATSensitivityDisplayFixture.setLabelTableAction([]);
            C = PsyRATSensitivityDisplayFixture.calls();
            t.assertEqual(C.questdlg,1,['premise: the eligible path asked the question | ' ...
                localCertDiagnostic()]);
            t.assertNotEmpty(findall(fig,'Style','edit','String','0.8'), ...
                'premise: the action set the width to 0.8 during the question');
            t.verifyFalse(isappdata(0,flag),'the evaluation started although the selection changed');
            t.verifyEqual(numel(strfind(out,'the gate evaluation on request was not started')),1,out);
            t.verifyFalse(contains(out,'was not applied'),out);
            t.verifySubstring(char(note.String),'interval width 0.8');
            t.verifyFalse(contains(char(note.String),'evaluated at view time'),char(note.String));
        end

        function testExportOfAWithdrawnLabelHoldsNoValidatedLine(t)
            %Code review of the solfix2 diff, M1 (its Scenario A). The prior-
            %sensitivity window keeps the summary captured when it opened. If
            %the label it carries may no longer be printed (other installed
            %code, other gate inputs), its export must hold no validated line
            %anywhere: not in the estimand lines, not in the provenance lines.
            %The resolver's answer is planted AFTER every label was resolved
            %and the window opened: a double of
            %psyrat_gamma_difftrt_qualification in this test's own folder
            %answers false to 'label_current' (and counts the questions) and
            %forwards every other call. It is a double of the service itself;
            %while it is on the path the summary certificate is unavailable,
            %which can only withdraw labels, so it cannot make this test pass
            %wrongly: the estimand lines read the captured summary directly.
            %FAILS WITHOUT THE FIX: the estimand lines of the export printed
            %"Supported Gamma dynamic two-facet difference" from the
            %captured summary. Also checked: ONE question for the export.
            %Slow: the cached real result.
            rel = localRealResult(t);
            env = localInstallDialogsOnly(t);
            d = PsyRATSensitivityDisplayFixture.installLabelTable(rel,'supported');
            t.addTeardown(@() PsyRATSensitivityDisplayFixture.uninstallFolder(d, ...
                {'psyrat_gamma_difftrt_label_table'}));
            pd = struct('rel',rel,'ver','test','proc',struct('savename','withdrawn.psyrat'));
            fig = localOpenViewer(t,pd);
            sf = localPress(t,fig,'Prior sensitivity','Dynamic reliability: prior sensitivity');
            U = get(sf,'UserData');
            t.assertEqual(U.summ.gamma_difftrt_label.analysis15.status,'validated_label', ...
                ['premise: the captured summary carries a validated label | ' localCertDiagnostic()]);
            s = localInstallLabelCurrent(t,false);
            file = fullfile(env.g110.root,'withdrawn.csv');
            res = G110WorkbookHarness.fireSave(sf,'Save prior sensitivity table',file);
            t.assertEmpty(res.err,res.errText);
            text = fileread(file);
            t.verifyFalse(contains(text,'Supported'),'a validated line in the export');
            t.verifyEqual(numel(strfind(text,'Gamma dynamic two-facet difference: component recovery')),2, ...
                'the estimand lines and the provenance lines must both say Development-only');
            t.verifyEqual(getappdata(0,s),1,'one question to the resolver for one export');
        end

        function testExportOfACurrentLabelAgreesInBothLineSets(t)
            %Code review of the solfix2 diff, M1. When the resolver says the
            %label may still be printed, the export's estimand lines and its
            %provenance lines print the SAME validated label line, and no
            %Development-only label line. Through the real service (no
            %double): IN THIS WORKTREE IT FAILS until the resolver service
            %psyrat_gamma_difftrt_qualification('label_current',L,REL) is
            %merged (the viewer then reads an unknown answer as "may not be
            %printed").
            %FAILS WITHOUT THE FIX (after the merge): the provenance lines
            %were checked and the estimand lines were not, so they can
            %disagree; here it guards that the check withdraws nothing that
            %may be printed. Slow: the cached real result.
            rel = localRealResult(t);
            env = localInstallDialogsOnly(t);
            d = PsyRATSensitivityDisplayFixture.installLabelTable(rel,'supported');
            t.addTeardown(@() PsyRATSensitivityDisplayFixture.uninstallFolder(d, ...
                {'psyrat_gamma_difftrt_label_table'}));
            pd = struct('rel',rel,'ver','test','proc',struct('savename','current.psyrat'));
            fig = localOpenViewer(t,pd);
            file = fullfile(env.g110.root,'current.csv');
            res = G110WorkbookHarness.fireSave(fig,'Save variance table',file);
            t.assertEmpty(res.err,res.errText);
            text = fileread(file);
            first = ['Supported Gamma dynamic two-facet difference: TEST LINE analysis15 ' ...
                psyrat_gamma_difftrt_lines('general_clause')];
            t.verifyEqual(numel(strfind(text,first)),2, ...
                'the estimand lines and the provenance lines must print the same label line');
            t.verifyFalse(contains(text,'Gamma dynamic two-facet difference: component recovery'), ...
                'a Development-only label line beside the validated one');
        end

        function testProvenanceTakesTheCallersLabelDecision(t)
            %Second review of 0ca2128, finding 5. A caller that has already
            %asked 'label_current' in this export passes its decision to
            %psyrat_provenance_lines ('label_current',tf), which then follows
            %it and does not ask again; without the option it asks itself,
            %as before. The answers and the questions are counted through
            %this test's double of the service (localInstallLabelCurrent),
            %installed after the label was resolved.
            %FAILS WITHOUT THE FIX: the option is refused (too many input
            %arguments).
            %Slow: the cached real result.
            rel = localRealResult(t);
            T = psyrat_gamma_difftrt_label_table();
            C = rel.out.gamma_difftrt_certificate;
            %pre-freeze review, C2: a complete entry (record and region)
            T.record = 'TEST RECORD (TestGammaDifftrtSensitivityDisplay)';
            for an = {'analysis15','analysis16'}
                T.(an{1}).label = 'supported';
                T.(an{1}).text = ['TEST LINE ' an{1}];
                T.(an{1}).region = PsyRATSensitivityDisplayFixture.wideRegion();
                T.(an{1}).validated_fit_digest = C.fit.digest;
                T.(an{1}).validated_summary_digest = C.summary_at_fit.digest;
            end
            L = psyrat_gamma_difftrt_qualification(rel,[],struct('label_table',T));
            t.assertEqual(L.analysis15.status,'validated_label', ...
                ['premise: a validated label: ' strjoin(L.analysis15.reasons,', ')]);
            pd = struct('rel',rel,'ver','test','gamma_difftrt_label',L);
            first = 'Supported Gamma dynamic two-facet difference';
            %the service answers true
            key = localInstallLabelCurrent(t,true);
            lines = psyrat_provenance_lines(pd);
            t.verifyTrue(any(startsWith(lines,first)),'without the option: the label (asked)');
            t.verifyEqual(getappdata(0,key),1,'without the option: one question');
            localRemoveAppdata(key);
            lines = psyrat_provenance_lines(pd,'label_current',false);
            t.verifyFalse(any(startsWith(lines,first)),'a false decision must withhold the label');
            t.verifyEmpty(getappdata(0,key),'a decision passed in, yet the service was asked');
            %the service answers false
            key = localInstallLabelCurrent(t,false);
            lines = psyrat_provenance_lines(pd,'label_current',true);
            t.verifyTrue(any(startsWith(lines,first)),'a true decision must print the label');
            t.verifyEmpty(getappdata(0,key),'a decision passed in, yet the service was asked (a second hash)');
            lines = psyrat_provenance_lines(pd);
            t.verifyFalse(any(startsWith(lines,first)),'without the option: withheld (asked)');
            t.verifyEqual(getappdata(0,key),1,'without the option: one question');
            %(review of f807153, test gap) a true decision does not lift the
            %result-key check: a label resolved for another result is
            %withheld. A guard: it passes before and after the fix.
            pdx = pd;
            pdx.gamma_difftrt_label.result_key = repmat('0',1,64);
            lines = psyrat_provenance_lines(pdx,'label_current',true);
            t.verifyFalse(any(startsWith(lines,first)), ...
                'a label of another result printed on a true decision');
        end

        function testReportSensitivityHeaderFollowsTheEvaluatedVerdict(t)
            %Review of f807153, Major (finding 4 on the report path).
            %psyrat_report(...,'evaluate_gate',true) at width 0.9 marks the
            %fitted cells of the sensitivity table from the gate evaluated at
            %report time, so that file's header must speak from the same
            %verdict: its fit-qualification line is the evaluated one, not
            %the stored record's "not evaluated" line.
            %FAILS WITHOUT THE FIX: report.sensitivity_note held the stored
            %record's lines while the cells carried evaluated marks.
            %Slow: the cached real result, one gate evaluation.
            rel = localRealResult(t);
            d = PsyRATSensitivityDisplayFixture.installLabelTable(rel,'supported');
            t.addTeardown(@() PsyRATSensitivityDisplayFixture.uninstallFolder(d, ...
                {'psyrat_gamma_difftrt_label_table'}));
            pd = struct('rel',rel,'ver','test','proc',struct('savename','eval_sens.psyrat'));
            report = psyrat_report(pd,'ngrid',3,'CI',0.9,'evaluate_gate',true, ...
                'outdir',localFolder(t),'format','.csv');
            t.assertTrue(any(contains(report.provenance,'evaluated at report time for this selection')), ...
                ['premise: the gate was evaluated at report time | ' strjoin(report.provenance,' | ')]);
            t.assertTrue(any(startsWith(report.provenance,'Supported Gamma')), ...
                ['premise: the evaluated label is printed | ' localCertDiagnostic()]);
            note = report.sensitivity_note;
            t.verifyTrue(any(contains(note,'evaluated at report time for this selection')), ...
                ['the sensitivity header does not speak from the evaluated verdict: ' ...
                strjoin(note,' | ')]);
            t.verifyFalse(any(contains(note,'Not evaluated at the displayed selection')), ...
                'the sensitivity header kept the stored record''s line');
        end

        function testViewerChecksANewEvaluationBeforePublishingIt(t)
            %Third review of a4cf4c9, finding 1. A new evaluation is checked
            %as a reused one is before it reaches the main window or the
            %details: the installed summary code must still be the one it was
            %made under. Here the code "changes" during the evaluation: the
            %label-table double's one-shot action, run when the evaluation's
            %resolver reads the table, installs this test's double of the
            %resolver (a closure file), so the installed summary certificate
            %is unavailable from then on and its digest differs. The
            %evaluation must not be published: no "at view time" line in the
            %main window or the details.
            %FAILS WITHOUT THE FIX: the new evaluation's lines were published
            %unchecked. Fast: provenance fails, so no gate runs.
            rel = localRealResult(t);
            localInstallDialogsOnly(t);
            d = PsyRATSensitivityDisplayFixture.installLabelTable(rel,'supported');
            t.addTeardown(@() PsyRATSensitivityDisplayFixture.uninstallFolder(d, ...
                {'psyrat_gamma_difftrt_label_table'}));
            q = PsyRATSensitivityDisplayFixture.installQuestdlg('Evaluate');
            t.addTeardown(@() PsyRATSensitivityDisplayFixture.uninstallFolder(q,{'questdlg'}));
            t.addTeardown(@() PsyRATSensitivityDisplayFixture.resetCalls());
            pd = struct('rel',rel,'ver','test','proc',struct('savename','new_eval.psyrat'));
            fig = localOpenViewer(t,pd);
            localSetEdit(fig,'0.95','0.9');
            localPress(t,fig,'Show variance components','Dynamic reliability: variance components');
            PsyRATSensitivityDisplayFixture.resetCalls();
            PsyRATSensitivityDisplayFixture.setLabelTableAction(@() localInstallLabelCurrent(t,false));
            df = localPress(t,fig,'Qualification details','Dynamic reliability: fit qualification');
            fired = ~isappdata(0,'PsyRATU10cLabelTableAction');   %one-shot: removed when run
            PsyRATSensitivityDisplayFixture.setLabelTableAction([]);
            C = PsyRATSensitivityDisplayFixture.calls();
            t.assertEqual(C.questdlg,1,'premise: the evaluation was asked for');
            t.assertTrue(fired,'premise: the evaluation read the label table (the action ran)');
            qn = findall(fig,'Tag','psyrat_dynrel_qualification_note');
            t.verifyFalse(contains(char(qn.String),'at view time'), ...
                ['an unchecked evaluation reached the main window: ' char(qn.String)]);
            box = findall(df,'Tag','psyrat_dynrel_qualification_details');
            t.verifyFalse(any(contains(box.String,'at view time')), ...
                'an unchecked evaluation reached the details');
        end

        function testSensitivityExportDecidesAfterTheFileDialog(t)
            %Third review of a4cf4c9, finding 2. The sensitivity export takes
            %its label decision and builds its rows and header only after the
            %file dialog returns. A uiputfile double in this test's folder
            %runs an action while "open": it installs this test's double of
            %'label_current' answering false (which also makes the installed
            %summary code differ from the evaluation's). The file must then
            %hold no validated line and no evaluated qualification line.
            %FAILS WITHOUT THE FIX: the decision (true) and the rows were
            %taken before the dialog, so the file printed Supported and the
            %evaluated verdict. Slow: one real gate evaluation.
            rel = localRealResult(t);
            env = localInstallDialogsOnly(t);
            d = PsyRATSensitivityDisplayFixture.installLabelTable(rel,'supported');
            t.addTeardown(@() PsyRATSensitivityDisplayFixture.uninstallFolder(d, ...
                {'psyrat_gamma_difftrt_label_table'}));
            q = PsyRATSensitivityDisplayFixture.installQuestdlg('Evaluate');
            t.addTeardown(@() PsyRATSensitivityDisplayFixture.uninstallFolder(q,{'questdlg'}));
            t.addTeardown(@() PsyRATSensitivityDisplayFixture.resetCalls());
            pd = struct('rel',rel,'ver','test','proc',struct('savename','late_decision.psyrat'));
            fig = localOpenViewer(t,pd);
            localSetEdit(fig,'0.95','0.9');
            localPress(t,fig,'Show variance components','Dynamic reliability: variance components');
            sf = localPress(t,fig,'Prior sensitivity','Dynamic reliability: prior sensitivity');
            localPress(t,fig,'Qualification details','Dynamic reliability: fit qualification');
            rn = findall(fig,'Tag','psyrat_dynrel_restriction_note');
            t.assertTrue(startsWith(char(rn.String),'Supported'), ...
                ['premise: the evaluation gave a validated label | ' localCertDiagnostic()]);
            file = fullfile(env.g110.root,'late_decision.csv');
            localInstallUiputfile(t,file,@() localInstallLabelCurrent(t,false));
            G110WorkbookHarness.pressButton(sf,'Save prior sensitivity table');
            t.assertTrue(isfile(file),'the export was not written');
            text = fileread(file);
            t.verifyFalse(contains(text,'Supported Gamma dynamic two-facet difference'), ...
                'a decision taken before the dialog was written');
            t.verifyFalse(contains(text,'evaluated at view time'), ...
                'the rows and header of a withdrawn evaluation were written');
        end

        function testSummaryRebuildRefreshesTheSensitivityWindow(t)
            %Third review of a4cf4c9, finding 4. When buildSummary discards an
            %evaluation (here the label table changes, so the freshness check
            %fails), the open sensitivity windows of that selection rebuild
            %their rows and header from the new state.
            %FAILS WITHOUT THE FIX: the window kept the evaluated
            %qualification line. Slow: one real gate evaluation.
            rel = localRealResult(t);
            localInstallDialogsOnly(t);
            d = PsyRATSensitivityDisplayFixture.installLabelTable(rel,'supported');
            t.addTeardown(@() PsyRATSensitivityDisplayFixture.uninstallFolder(d, ...
                {'psyrat_gamma_difftrt_label_table'}));
            q = PsyRATSensitivityDisplayFixture.installQuestdlg('Evaluate');
            t.addTeardown(@() PsyRATSensitivityDisplayFixture.uninstallFolder(q,{'questdlg'}));
            t.addTeardown(@() PsyRATSensitivityDisplayFixture.resetCalls());
            pd = struct('rel',rel,'ver','test','proc',struct('savename','rebuild.psyrat'));
            fig = localOpenViewer(t,pd);
            localSetEdit(fig,'0.95','0.9');
            localPress(t,fig,'Show variance components','Dynamic reliability: variance components');
            sf = localPress(t,fig,'Prior sensitivity','Dynamic reliability: prior sensitivity');
            localPress(t,fig,'Qualification details','Dynamic reliability: fit qualification');
            note = findall(sf,'Tag','psyrat_dynrel_sensitivity_note');
            t.assertTrue(any(contains(note.String,'evaluated at view time')), ...
                ['premise: the window shows the evaluated verdict | ' localCertDiagnostic()]);
            d2 = PsyRATSensitivityDisplayFixture.installLabelTable(rel,'experimental');
            t.addTeardown(@() PsyRATSensitivityDisplayFixture.uninstallFolder(d2, ...
                {'psyrat_gamma_difftrt_label_table'}));
            clear('psyrat_gamma_difftrt_label_table');
            localPress(t,fig,'Show variance components','Dynamic reliability: variance components');
            t.verifyFalse(any(contains(note.String,'evaluated at view time')), ...
                'the window kept the verdict of a discarded evaluation');
        end

        function testEvaluatedVerdictReachesTheSensitivityExportAndIsRechecked(t)
            %Second review of 0ca2128, findings 4 and 3, on one evaluation.
            %(4) A sensitivity window opened at width 0.9 BEFORE the gate is
            %evaluated there keeps the summary of that moment (Development-
            %only, "gate not evaluated for this selection"). Saved after the
            %evaluation, its export must take rows, qualification words and
            %label from the verdict now in force: the validated label in both
            %line sets, the evaluated qualification line, no "not evaluated"
            %reason. FAILS WITHOUT THE FIX: the rows carried the evaluated
            %marks while the label lines said Development-only with the
            %reason gate_not_evaluated_for_selection.
            %(3) When the label of that evaluation may no longer be printed
            %(this test's double of 'label_current' answers false, installed
            %after every label was resolved), Qualification details must not
            %reuse the evaluation's formatted lines: the details and the main
            %window use the Development-only wording, the evaluation is
            %cleared (the question is asked again). FAILS WITHOUT THE FIX:
            %the details showed the cached "evaluated at view time" lines
            %and the validated label.
            %Slow: one real gate evaluation.
            rel = localRealResult(t);
            env = localInstallDialogsOnly(t);
            d = PsyRATSensitivityDisplayFixture.installLabelTable(rel,'supported');
            t.addTeardown(@() PsyRATSensitivityDisplayFixture.uninstallFolder(d, ...
                {'psyrat_gamma_difftrt_label_table'}));
            q = PsyRATSensitivityDisplayFixture.installQuestdlg('Evaluate');
            t.addTeardown(@() PsyRATSensitivityDisplayFixture.uninstallFolder(q,{'questdlg'}));
            t.addTeardown(@() PsyRATSensitivityDisplayFixture.resetCalls());
            pd = struct('rel',rel,'ver','test','proc',struct('savename','eval_export.psyrat'));
            fig = localOpenViewer(t,pd);
            localSetEdit(fig,'0.95','0.9');
            localPress(t,fig,'Show variance components','Dynamic reliability: variance components');
            sf = localPress(t,fig,'Prior sensitivity','Dynamic reliability: prior sensitivity');
            localPress(t,fig,'Qualification details','Dynamic reliability: fit qualification');
            rn = findall(fig,'Tag','psyrat_dynrel_restriction_note');
            t.assertTrue(startsWith(char(rn.String),'Supported'), ...
                ['premise: the evaluation gave a validated label: ' char(rn.String) ' | ' ...
                localCertDiagnostic()]);
            %(4) the sensitivity export after the evaluation
            file = fullfile(env.g110.root,'eval_sensitivity.csv');
            res = G110WorkbookHarness.fireSave(sf,'Save prior sensitivity table',file);
            t.assertEmpty(res.err,res.errText);
            text = fileread(file);
            t.verifyEqual(numel(strfind(text,'Supported Gamma dynamic two-facet difference')),2, ...
                'the estimand and provenance lines must both carry the evaluated label');
            t.verifyFalse(contains(text,'gate_not_evaluated_for_selection'), ...
                'the export still says the gate was not evaluated');
            t.verifySubstring(text,'evaluated at view time for this selection');
            %(3) the label may no longer be printed: details are not reused
            localInstallLabelCurrent(t,false);
            q2 = PsyRATSensitivityDisplayFixture.installQuestdlg('Not now');
            t.addTeardown(@() PsyRATSensitivityDisplayFixture.uninstallFolder(q2,{'questdlg'}));
            clear('questdlg');
            PsyRATSensitivityDisplayFixture.resetCalls();
            df = localPress(t,fig,'Qualification details','Dynamic reliability: fit qualification');
            box = findall(df,'Tag','psyrat_dynrel_qualification_details');
            t.verifyFalse(any(contains(box.String,'evaluated at view time')), ...
                'the details reused the lines of a label that may not be printed');
            t.verifyFalse(any(contains(box.String,'Label for this selection: Supported')));
            t.verifyFalse(startsWith(char(rn.String),'Supported'),char(rn.String));
            qn = findall(fig,'Tag','psyrat_dynrel_qualification_note');
            t.verifyFalse(contains(char(qn.String),'evaluated at view time'),char(qn.String));
            C = PsyRATSensitivityDisplayFixture.calls();
            t.verifyEqual(C.questdlg,1,'the evaluation was not cleared (no question asked again)');
        end

        % ================================================ the viewer

        function testViewerShowsTheTableForTheCurrentSelection(t)
            %R1, R2: the button opens one window with the 105 lines of the
            %current selection; the table function is asked for stratum 1 at
            %the viewer's interval width; no record is computed and no gate
            %is evaluated by the press.
            localInstall(t);
            T = PsyRATSensitivityDisplayFixture.sensitivityTable('mixed');
            PsyRATSensitivityDisplayFixture.resetLog('script',{T});
            pd = PsyRATGammaDifftrtFewOccFixture.withCase(false,'n2');
            fig = localOpenViewer(t,pd);
            localSetEdit(fig,'0.95','0.9');
            sf = localPress(t,fig,'Prior sensitivity','Dynamic reliability: prior sensitivity');
            L = PsyRATSensitivityDisplayFixture.log();
            t.verifyEqual(size(L.table_calls,1),1);
            t.verifyEqual(L.table_calls{1,2},1);
            sel = L.table_calls{1,3};
            t.verifyEqual(sel.CI,0.9);
            t.verifyFalse(isfield(sel,'obs') || isfield(sel,'nocc') || isfield(sel,'reltype'));
            t.verifyEqual(L.record_calls,0,'the press computed a sensitivity record');
            t.verifyEqual(L.gate_calls,0,'the press evaluated the gate');
            tab = findall(sf,'Type','uitable','Tag','psyrat_dynrel_sensitivity_table');
            t.assertNumElements(tab,1);
            %the default layout is by prior: seven rows of fifteen cells
            localVerifyWide(t,tab.Data,T,'screen, by prior');
            t.verifyEqual(reshape(tab.ColumnName(3:17),1,[]),{T.quantities.name});
            %the second layout, by cell
            localSetLayout(t,sf,2);
            localVerifyLines(t,tab.Data,T,'none','screen','screen');
            localSetLayout(t,sf,1);
            localVerifyWide(t,tab.Data,T,'screen, by prior again');
            note = findall(sf,'Tag','psyrat_dynrel_sensitivity_note');
            t.assertNumElements(note,1);
            t.verifyTrue(any(strcmp(note.String,'Stratum none. Status: completed.')));
            t.verifyEmpty(findall(sf,'Tag','psyrat_dynrel_sensitivity_stratum'), ...
                'a one-stratum result has no stratum selector');
            %a second press reads the cache, not the record again
            close(sf,'force');
            localPress(t,fig,'Prior sensitivity','Dynamic reliability: prior sensitivity');
            L = PsyRATSensitivityDisplayFixture.log();
            t.verifyEqual(size(L.table_calls,1),1);
        end

        function testSensitivityCacheKeepsCloseIntervalWidthsApart(t)
            %External review, finding 4: 0.95 and 0.9500004 are two
            %selections. The cache key is local to the viewer (a nested
            %function), so it is tested through the button: the second
            %width must reach the table function, not the first width's
            %cache entry.
            localInstall(t);
            T = PsyRATSensitivityDisplayFixture.sensitivityTable('mixed');
            PsyRATSensitivityDisplayFixture.resetLog('script',{T});
            pd = PsyRATGammaDifftrtFewOccFixture.withCase(false,'n2');
            fig = localOpenViewer(t,pd);
            sf = localPress(t,fig,'Prior sensitivity','Dynamic reliability: prior sensitivity');
            close(sf,'force');
            localSetEdit(fig,'0.95','0.9500004');
            localPress(t,fig,'Prior sensitivity','Dynamic reliability: prior sensitivity');
            L = PsyRATSensitivityDisplayFixture.log();
            t.assertEqual(size(L.table_calls,1),2,'the second width reused the first width''s rows');
            t.verifyEqual(L.table_calls{1,3}.CI,0.95);
            t.verifyEqual(L.table_calls{2,3}.CI,0.9500004);
        end

        function testViewerExportsReadBackCellByCell(t)
            %R3: XLSX through psyrat_replace_workbook and CSV through the
            %viewer's CSV branch; every line read back against T; the header
            %carries the provenance block (with the few-occasion notice and
            %the development-only caption) and the sensitivity lines.
            %Failure mode: a reason lost in CSV export.
            env = localInstall(t);
            T = PsyRATSensitivityDisplayFixture.sensitivityTable('mixed');
            PsyRATSensitivityDisplayFixture.resetLog('script',{T});
            pd = PsyRATGammaDifftrtFewOccFixture.withCase(false,'n2');
            fig = localOpenViewer(t,pd);
            sf = localPress(t,fig,'Prior sensitivity','Dynamic reliability: prior sensitivity');
            for ext = {'.xlsx','.csv'}
                file = fullfile(env.g110.root,['sensitivity' ext{1}]);
                res = G110WorkbookHarness.fireSave(sf,'Save prior sensitivity table',file);
                t.assertEmpty(res.err,res.errText);
                t.assertTrue(isfile(file),file);
                [head,recs] = PsyRATSensitivityDisplayFixture.readBack(file);
                localVerifyLines(t,localRecords(recs),T,'none',file,local_mode(ext{1}));
                localVerifyHeader(t,head,file);
                t.verifyTrue(any(startsWith(head,'PsyRAT dynamic reliability: prior sensitivity')),file);
            end
        end

        function testViewerTwoStrataShowsAndExportsTheStratumOnScreen(t)
            %R5: stratum G1 completed, G2 not applicable. The selector
            %switches the window; the export holds the stratum on screen.
            env = localInstall(t);
            T1 = PsyRATSensitivityDisplayFixture.sensitivityTable('mixed');
            T2 = PsyRATSensitivityDisplayFixture.sensitivityTable('not_applicable');
            PsyRATSensitivityDisplayFixture.resetLog('script',{T1,T2});
            pd = PsyRATGammaDifftrtFewOccFixture.withCase(false,'two');
            fig = localOpenViewer(t,pd);
            sf = localPress(t,fig,'Prior sensitivity','Dynamic reliability: prior sensitivity');
            pop = findall(sf,'Tag','psyrat_dynrel_sensitivity_stratum');
            t.assertNumElements(pop,1);
            t.verifyEqual(cellstr(pop.String)',{'G1','G2'});
            tab = findall(sf,'Type','uitable','Tag','psyrat_dynrel_sensitivity_table');
            localVerifyWide(t,tab.Data,T1,'G1 on screen');
            localSetLayout(t,sf,2);
            localVerifyLines(t,tab.Data,T1,'G1','G1 on screen','screen');
            pop.Value = 2;
            cb = pop.Callback; cb(pop,[]);
            localVerifyLines(t,tab.Data,T2,'G2','G2 on screen','screen');
            localSetLayout(t,sf,1);
            localVerifyWide(t,tab.Data,T2,'G2 on screen');
            note = findall(sf,'Tag','psyrat_dynrel_sensitivity_note');
            t.verifyTrue(any(startsWith(note.String,'Stratum G2. Status: not applicable')));
            file = fullfile(env.g110.root,'two.csv');
            res = G110WorkbookHarness.fireSave(sf,'Save prior sensitivity table',file);
            t.assertEmpty(res.err,res.errText);
            [head,recs] = PsyRATSensitivityDisplayFixture.readBack(file);
            localVerifyLines(t,localRecords(recs),T2,'G2',file,'csv');
            t.verifyTrue(any(startsWith(head,'Stratum G2. Status: not applicable')));
            t.verifyFalse(any(startsWith(head,'Stratum G1.')));
            L = PsyRATSensitivityDisplayFixture.log();
            t.verifyEqual(cell2mat(L.table_calls(:,2))',[1 2]);
        end

        function testViewerPressComputesNoRecord(t)
            %The real table function (forward mode) on a result without a
            %record: the window says "record missing" on every line, and
            %nothing computed a record or evaluated the gate.
            localInstall(t);
            PsyRATSensitivityDisplayFixture.resetLog('forward',{});
            pd = PsyRATGammaDifftrtFewOccFixture.withCase(true,'n2');
            fig = localOpenViewer(t,pd);
            sf = localPress(t,fig,'Prior sensitivity','Dynamic reliability: prior sensitivity');
            L = PsyRATSensitivityDisplayFixture.log();
            t.verifyEqual(L.record_calls,0);
            t.verifyEqual(L.gate_calls,0);
            t.assertNumElements(L.tables,1);
            t.verifyEqual(L.tables{1}.status,'record_missing');
            tab = findall(sf,'Type','uitable','Tag','psyrat_dynrel_sensitivity_table');
            localVerifyWide(t,tab.Data,L.tables{1},'record missing, by prior');
            localSetLayout(t,sf,2);
            t.verifyEqual(size(tab.Data,1),105);
            t.verifyTrue(all(strcmp(tab.Data(:,6),'not shown (record missing)')));
            t.verifyFalse(isfield(pd.rel.out,'gamma_difftrt_sensitivity'),'premise');
        end

        function testViewerQualificationLineAndDetails(t)
            %R4: the line on the main window, refreshed for the selection of
            %a displayed summary; the details window with the per-criterion
            %counts and the failed quantities; geometry inside the window.
            %TWO PASSES (run integ-det-a). Three counting doubles shadow files
            %of the summary closure (psyrat_gamma_difftrt_sensitivity_table,
            %psyrat_gamma_difftrt_sensitivity, psyrat_gamma_difftrt_gate);
            %while they are on the path the certificate's shadow check makes
            %the installed summary certificate unavailable ('shadowed:<path>'),
            %and the stored-record check reads summary_certificate_unavailable.
            %The viewer asks that check again on EVERY display (unit 9b,
            %finding 8: psyrat_startview_dynrel, buildSummary,
            %local_gamma_difftrt_fresh), so a double installed after the
            %viewer opened still reaches the line at the next summary. The
            %words are therefore checked with no double on the path (pass 1),
            %and the gate calls are counted with the doubles (pass 2), where
            %the line is not read.
            %WHAT PASS 2 CANNOT SHOW (second review of 999267d, finding 13):
            %the on-request evaluation route. It is ineligible here for two
            %independent reasons (no label table double, so the shipped table
            %gives label_table:development_only; and the counting doubles
            %make the summary certificate unavailable), so the question is
            %never asked and a zero count there cannot fail. That route is
            %tested by testViewerNotNowEvaluatesNothing; pass 2 checks only
            %that the presses themselves call no gate.
            localInstallDialogsOnly(t);
            pd = PsyRATGammaDifftrtFewOccFixture.withCase(false,'n2');
            pd.rel = PsyRATSensitivityDisplayFixture.withQualification(pd.rel,'fail2');
            %pass 1: the words
            fig = localOpenViewer(t,pd);
            note = findall(fig,'Tag','psyrat_dynrel_qualification_note');
            t.assertNumElements(note,1);
            t.assertFalse(contains(note.String,'assessment unavailable'), ...
                ['premise: a record that belongs: ' char(note.String) ' | ' localCertDiagnostic()]);
            t.verifySubstring(note.String,'failed at fit time');
            t.verifySubstring(note.String,'4 quantities failed (R-hat: 3; tail ESS: 1)');
            t.verifyEqual(note.Tooltip,note.String);
            localVerifyLayout(t,fig,note);
            df = localPress(t,fig,'Qualification details','Dynamic reliability: fit qualification');
            box = findall(df,'Tag','psyrat_dynrel_qualification_details');
            t.verifyTrue(any(contains(box.String,'Quantities: 10 gated, 4 quantities failed')));
            tab = findall(df,'Type','uitable','Tag','psyrat_dynrel_qualification_failed');
            t.verifyEqual(size(tab.Data,1),4);
            %another interval width, then a summary: the line says that the
            %stored verdict was not evaluated there
            localSetEdit(fig,'0.95','0.9');
            localPress(t,fig,'Show variance components','Dynamic reliability: variance components');
            t.verifySubstring(note.String,'Not evaluated at the displayed selection (interval width 0.9).', ...
                localCertDiagnostic());
            %pass 2: the same presses with the counting doubles on the path
            close(fig,'force');
            fig = localOpenViewer(t,pd);
            env = PsyRATSensitivityDisplayFixture.install();
            t.addTeardown(@() PsyRATSensitivityDisplayFixture.uninstall(env));
            localPress(t,fig,'Qualification details','Dynamic reliability: fit qualification');
            localSetEdit(fig,'0.95','0.9');
            localPress(t,fig,'Show variance components','Dynamic reliability: variance components');
            L = PsyRATSensitivityDisplayFixture.log();
            t.verifyEqual(L.gate_calls,0,'the display evaluated the gate');
            %a legacy result
            close(fig,'force');
            pd.rel = PsyRATSensitivityDisplayFixture.withQualification(pd.rel,'legacy');
            fig = localOpenViewer(t,pd);
            note = findall(fig,'Tag','psyrat_dynrel_qualification_note');
            t.verifySubstring(note.String,'assessment unavailable');
            t.verifyFalse(contains(note.String,'passed'));
        end

        function testQualificationLineSaysWhenItsDisplayFails(t)
            %Round 3, ruling 3: no silent catch. When the qualification
            %display throws (a path double), the line does not keep its
            %previous text: it says the display failed, with the error
            %identifier, reads as unavailable, and one console line names the
            %identifier. First the refresh (a summary built after the double
            %is installed), then the build when the viewer opens.
            %No counting doubles here: they shadow summary-closure files and
            %would make the stored record unattributable (see
            %testViewerQualificationLineAndDetails). The premise is an
            %ASSERTION, so a broken premise fails the test instead of
            %filtering it.
            localInstallDialogsOnly(t);
            pd = PsyRATGammaDifftrtFewOccFixture.withCase(false,'n2');
            pd.rel = PsyRATSensitivityDisplayFixture.withQualification(pd.rel,'pass');
            fig = localOpenViewer(t,pd);
            note = findall(fig,'Tag','psyrat_dynrel_qualification_note');
            t.assertNumElements(note,1);
            before = char(note.String);
            t.assertSubstring(before,'passed at fit time','premise: a passing line before the failure');
            d = PsyRATSensitivityDisplayFixture.installThrowing();
            t.addTeardown(@() PsyRATSensitivityDisplayFixture.uninstallThrowing(d));
            localSetEdit(fig,'0.95','0.9');
            out = evalc('G110WorkbookHarness.pressButton(fig,''Show variance components'');');
            after = char(note.String);
            t.verifyNotEqual(after,before,'the line kept its previous text');
            t.verifySubstring(after,'assessment unavailable');
            t.verifySubstring(after,'qualification display failed (PsyRATU10b:thrown)');
            %one failure, one line (integ-det-a, item 5): the variance table
            %built by the same press calls the same throwing function for its
            %marks; the qualification line and its console line say that the
            %marks are not shown, and no second console line is printed
            t.verifySubstring(after,'The marks of uncertified means are not shown either.');
            t.verifyFalse(contains(after,'passed'));
            t.verifyEqual(note.Tooltip,note.String);
            t.verifyEqual(numel(strfind(out,'PsyRATU10b:thrown')),1,out);
            t.verifyFalse(contains(out,'could not be read'),out);
            %the build when the viewer opens
            close(fig,'force');
            out = evalc('fig = localOpenViewer(t,pd);');
            note = findall(fig,'Tag','psyrat_dynrel_qualification_note');
            t.verifySubstring(char(note.String),'qualification display failed (PsyRATU10b:thrown)');
            t.verifyEqual(numel(strfind(out,'PsyRATU10b:thrown')),1,out);
        end

        function testNonGammaViewerIsUntouched(t)
            %R6: no button, no line, and none of the new functions is called
            %while the viewer opens and exports its variance table.
            env = localInstall(t);
            pd = PsyRATTestDataFactory.makeDynrelTrtSummaryData();
            pd.rel.out.nocc = 2;
            fig = localOpenViewer(t,pd);
            labels = localButtonLabels(fig);
            t.verifyFalse(any(contains(labels,'Prior sensitivity')));
            t.verifyFalse(any(contains(labels,'Qualification details')));
            t.verifyEmpty(findall(fig,'Tag','psyrat_dynrel_qualification_note'));
            file = fullfile(env.g110.root,'gauss.csv');
            res = G110WorkbookHarness.fireSave(fig,'Save variance table',file);
            t.assertEmpty(res.err,res.errText);
            text = fileread(file);
            t.verifyFalse(contains(text,'Prior sensitivity'));
            t.verifyFalse(contains(text,'Fit qualification'));
            L = PsyRATSensitivityDisplayFixture.log();
            t.verifyEqual([size(L.table_calls,1) L.rows_calls L.gate_lines_calls L.record_calls],[0 0 0 0]);
        end

        % ================================================ the report

        function testReportWritesTheSensitivityFileCellByCell(t)
            %R3: <base>_sensitivity next to the other files, XLSX and CSV,
            %read back against T, with the shared header block.
            localInstall(t);
            T = PsyRATSensitivityDisplayFixture.sensitivityTable('mixed');
            for subject = [false true]
                for ext = {'.xlsx','.csv'}
                    PsyRATSensitivityDisplayFixture.resetLog('script',{T});
                    pd = PsyRATGammaDifftrtFewOccFixture.withCase(subject,'n2');
                    folder = localFolder(t);
                    report = psyrat_report(pd,'ngrid',3,'outdir',folder,'format',ext{1});
                    file = report.files(endsWith(report.files,['_sensitivity' ext{1}]));
                    t.assertNumElements(file,1);
                    [head,recs] = PsyRATSensitivityDisplayFixture.readBack(file{1});
                    localVerifyLines(t,localRecords(recs),T,'none',file{1},local_mode(ext{1}));
                    localVerifyHeader(t,head,file{1});
                    t.verifyTrue(any(strcmp(head,'Table: sensitivity')),file{1});
                    L = PsyRATSensitivityDisplayFixture.log();
                    t.verifyEqual(size(L.table_calls,1),1);
                    t.verifyEqual(L.table_calls{1,3}.CI,0.95);
                    t.verifyEqual(L.record_calls,0);
                    t.verifyEqual(L.gate_calls,0);
                end
            end
        end

        function testFittedSensitivityCellCarriesTheGateMark(t)
            %Second review of 999267d, finding 9, at the formatter. The
            %fitted-prior cell occasion.event1 shows the posterior mean of the
            %variance component sigma^2_o,1(0) (the policy's gated_name);
            %when the gate marked that mean, the cell carries the variance
            %table's note in its Status and its by-prior text, one stratum
            %header line names it, and nothing else changes: not its numbers
            %(the interval endpoints are not marked), not another cell, not
            %a reweighted row; an alternative row equal to the fitted prior
            %(the same posterior) is marked too. Marks that are absent, not known for the
            %selection, of another stratum, under earlier summary code, or
            %of a quantity that is no twin leave the output exactly as it was
            %(the byte identity of an unmarked export).
            %FAILS WITHOUT THE FIX: the formatter takes no sixth argument.
            T = PsyRATSensitivityDisplayFixture.sensitivityTable('completed');
            rel = localRel(false,'n2');
            lab = char(string(rel.out.labels{1}));
            P = psyrat_gamma_difftrt_policy();
            q = find(strcmp({P.sensitivity.quantities.name},'occasion.event1'));
            t.assertNumElements(q,1);
            t.assertEqual(P.sensitivity.quantities(q).gated_name,'varcomp.sigma^2_o,1(0)', ...
                'premise: the policy''s gated twin of occasion.event1');
            D0 = psyrat_gamma_difftrt_sensitivity_rows(T,rel,1,[],[]);
            M = struct('known',true,'count',1,'source','stored record', ...
                'entries',{{1,lab,'varcomp.sigma^2_o,1(0)','khat_high',0.73}}, ...
                'passed',true,'kind',0,'note','','state','qualified','why','');
            D = psyrat_gamma_difftrt_sensitivity_rows(T,rel,1,[],[],M);
            i = find(cell2mat(D.data(:,2)) == 1 & strcmp(D.data(:,4),'occasion.event1'));
            t.assertNumElements(i,1);
            t.verifyEqual(D.data{i,9},'shown (fitted prior); mean not certified (k = 0.73)');
            t.verifyEqual(D.table.Status{i},D.data{i,9});
            t.verifyEqual(D.data(i,6:8),D0.data(i,6:8),'the numbers of the marked cell changed');
            rest = D.data;
            rest{i,9} = D0.data{i,9};
            t.verifyEqual(rest,D0.data,'another cell changed');
            c = 2 + q;                       %the by-prior column of the quantity
            t.verifyEqual(D.wide{1,c},[D0.wide{1,c} '; mean not certified (k = 0.73)']);
            w = D.wide;
            w{1,c} = D0.wide{1,c};
            t.verifyEqual(w,D0.wide,'another by-prior cell changed');
            n0 = numel(D0.head_stratum);
            t.assertNumElements(D.head_stratum,n0 + 1);
            t.verifyEqual(D.head_stratum(1:n0),D0.head_stratum);
            t.verifyEqual(D.head_stratum{end},sprintf(['Stratum %s. Fitted-prior cells ' ...
                'occasion.event1 show the posterior means of the variance components ' ...
                'sigma^2_o,1(0). Mean not certified (sampler and precision gate, tail k, stored ' ...
                'record): stratum %s: sigma^2_o,1(0) (k = 0.73). Only the posterior mean of each ' ...
                'is marked; its interval is certified by its own rule.'],lab,lab));
            t.verifyEqual(D.head_common,D0.head_common);
            %(coordinator's decision on finding 9) an alternative row EQUAL to
            %the fitted prior shows the same posterior mean (unit weights,
            %the stored draws: row 1's numbers), so it carries the same mark;
            %every reweighted row stays unmarked. FAILS when the
            %same-as-fitted row shows the marked mean without the mark, or
            %when a reweighted cell is marked.
            Ts = T;
            Ts.rows(4).identical_to_fitted = true;
            Ts.rows(4).cells = T.rows(1).cells;
            Ds0 = psyrat_gamma_difftrt_sensitivity_rows(Ts,rel,1,[],[]);
            Ds = psyrat_gamma_difftrt_sensitivity_rows(Ts,rel,1,[],[],M);
            j = find(cell2mat(Ds.data(:,2)) == 4 & strcmp(Ds.data(:,4),'occasion.event1'));
            t.assertNumElements(j,1);
            t.assertTrue(endsWith(Ds.data{j,3},'(same as the fitted prior)'), ...
                'premise: row 4 is labelled as the fitted prior');
            t.assertEqual(Ds.data(j,6:8),Ds.data(i,6:8),'premise: the same posterior mean');
            t.verifyEqual(Ds.data{j,9},'shown; mean not certified (k = 0.73)', ...
                'the same-as-fitted row shows the marked mean without the mark');
            t.verifyEqual(Ds.wide{4,c},[Ds0.wide{4,c} '; mean not certified (k = 0.73)']);
            t.verifyEqual(Ds.data{i,9},'shown (fitted prior); mean not certified (k = 0.73)');
            rest = Ds.data;
            rest{i,9} = Ds0.data{i,9};
            rest{j,9} = Ds0.data{j,9};
            t.verifyEqual(rest,Ds0.data,'a reweighted cell was marked');
            w = Ds.wide;
            w{1,c} = Ds0.wide{1,c};
            w{4,c} = Ds0.wide{4,c};
            t.verifyEqual(w,Ds0.wide,'a reweighted by-prior cell was marked');
            t.verifyEqual(numel(Ds.head_stratum),numel(Ds0.head_stratum) + 1, ...
                'one header line, as for the fitted row alone');
            t.verifyEqual(Ds.head_stratum{end},D.head_stratum{end});
            t.verifyTrue(isequal(psyrat_gamma_difftrt_sensitivity_rows(Ts,rel,1,[],[],[]),Ds0), ...
                'unmarked output changed');
            %a run that is not qualified: nothing is called certified
            for st = {'gate_not_met','unqualified','unknown'}
                Mx = M;
                Mx.passed = false;
                Mx.state = st{1};
                Dx = psyrat_gamma_difftrt_sensitivity_rows(T,rel,1,[],[],Mx);
                t.verifyEqual(Dx.data{i,9},'shown (fitted prior); mean crossed the tail-k rule (k = 0.73)', ...
                    st{1});
                t.verifyFalse(any(contains(Dx.head,'certified by its own rule')),st{1});
            end
            %nothing to mark: the output is exactly as without marks
            none = {[], setfield(M,'known',false), ...
                setfield(M,'entries',{1,lab,'varcomp.q5','khat_high',0.73}), ...
                setfield(M,'entries',{1,'another stratum','varcomp.sigma^2_o,1(0)','khat_high',0.73}), ...
                setfield(M,'note','marked under earlier summary code')}; %#ok<SFLD>
            for k = 1:numel(none)
                t.verifyTrue(isequal(psyrat_gamma_difftrt_sensitivity_rows(T,rel,1,[],[],none{k}),D0), ...
                    sprintf('case %d marked something',k));
            end
        end

        function testFittedSensitivityMarkReachesTheReportAndTheViewer(t)
            %Second review of 999267d, finding 9, through the carriers. A real
            %sensitivity record of the gate fixture (as testRealRecordEndToEnd
            %makes it), then a stored qualification whose gate passed with
            %the mean of sigma^2_o,1(0) marked (k = 0.73; withQualification,
            %applied LAST so that it belongs). psyrat_report marks that row
            %of the variance table; the sensitivity file and table must mark
            %the fitted-prior cell occasion.event1, which shows the same
            %mean, with its numbers unchanged against a run without the
            %mark. The viewer's sensitivity window (both layouts) and its
            %export must do the same. No path double is installed: a double
            %of a summary-closure file would make the stored record
            %unattributable and the marks unknown.
            %FAILS WITHOUT THE FIX: neither the report nor the viewer passed
            %the marks to the formatter, so the cell read "shown (fitted
            %prior)". Slow: one sensitivity record, two reports, a viewer.
            addpath(genpath(fullfile(t.projectRoot(),'bundled_dependents','MatlabStan-2.15.1.0')));
            name = 'PSYRAT_GAMMA_DIFFTRT_RECORD_DIR';
            old = getenv(name);
            t.addTeardown(@() setenv(name,old));
            setenv(name,'');
            rel = PsyRATGammaGateFixture.build();
            rel.out.nocc(1) = 2;
            rel.seed = 12345;
            rel.priors = psyrat_default_priors();
            rel.filename = 'gate_fixture.psyrat';
            [~,rel.out.gamma_difftrt_target] = psyrat_gamma_difftrt_target(rel);
            rec = psyrat_gamma_difftrt_sensitivity(rel,1);
            t.assertEqual(rec.status,'computed',strjoin(rec.reasons,'; '));
            rel.out.gamma_difftrt_sensitivity = {rec};
            lab = char(string(rel.out.labels{1}));
            mark = struct('name','varcomp.sigma^2_o,1(0)','kind','khat_high','khat',0.73,'stratum',1);
            relm = PsyRATSensitivityDisplayFixture.withQualification(rel,'pass_marked',mark);
            relp = PsyRATSensitivityDisplayFixture.withQualification(rel,'pass');
            want = 'shown (fitted prior); mean not certified (k = 0.73)';
            head = sprintf('Stratum %s. Fitted-prior cells occasion.event1 show',lab);
            %the report
            pd = struct('rel',relm,'ver','test','proc',struct('savename','marked_sens.psyrat'));
            report = psyrat_report(pd,'ngrid',3,'outdir',localFolder(t),'format','.csv');
            pdp = struct('rel',relp,'ver','test','proc',struct('savename','plain_sens.psyrat'));
            plain = psyrat_report(pdp,'ngrid',3,'outdir',localFolder(t),'format','.csv');
            V = report.tables.varcomp;
            t.assertTrue(ismember('mean_note',V.Properties.VariableNames), ...
                ['premise: the variance table is marked | ' localCertDiagnostic()]);
            t.verifyEqual(cellstr(string(V.symbol(~cellfun(@isempty,V.mean_note))))', ...
                {'sigma^2_o,1(0)'},'the variance table marks another row');
            S = report.tables.sensitivity;
            S0 = plain.tables.sensitivity;
            i = find(S.PriorRow == 1 & strcmp(S.Quantity,'occasion.event1'));
            t.assertNumElements(i,1,'premise: a sensitivity table with the fitted row');
            t.assertTrue(startsWith(S0.Status{i},'shown') || contains(S0.Status{i},': shown'), ...
                ['premise: the fitted cell is shown: ' S0.Status{i}]);
            t.verifyTrue(endsWith(S.Status{i},want),S.Status{i});
            t.verifyEqual(S(:,{'Mean','CILower','CIUpper'}),S0(:,{'Mean','CILower','CIUpper'}), ...
                'a number of the sensitivity table changed');
            other = true(height(S),1);
            other(i) = false;
            t.verifyEqual(S.Status(other),S0.Status(other),'another cell was marked');
            f = report.files{endsWith(report.files,'_sensitivity.csv')};
            text = fileread(f);
            t.verifyEqual(numel(strfind(text,want)),1,f);
            t.verifyEqual(numel(strfind(text,head)),1,f);
            fp = plain.files{endsWith(plain.files,'_sensitivity.csv')};
            t.verifyFalse(contains(fileread(fp),'mean not certified'),fp);
            %the viewer: the window, both layouts, and its export
            env = localInstallDialogsOnly(t);
            fig = localOpenViewer(t,pd);
            sf = localPress(t,fig,'Prior sensitivity','Dynamic reliability: prior sensitivity');
            tab = findall(sf,'Type','uitable','Tag','psyrat_dynrel_sensitivity_table');
            t.assertNumElements(tab,1);
            P = psyrat_gamma_difftrt_policy();
            q = find(strcmp({P.sensitivity.quantities.name},'occasion.event1'));
            t.verifyTrue(endsWith(tab.Data{1,2 + q},'; mean not certified (k = 0.73)'),tab.Data{1,2 + q});
            localSetLayout(t,sf,2);
            k = find(cell2mat(tab.Data(:,2)) == 1 & strcmp(tab.Data(:,4),'occasion.event1'));
            t.assertNumElements(k,1);
            t.verifyTrue(endsWith(tab.Data{k,9},want),tab.Data{k,9});
            note = findall(sf,'Tag','psyrat_dynrel_sensitivity_note');
            t.verifyEqual(nnz(startsWith(note.String,head)),1);
            file = fullfile(env.g110.root,'marked_sensitivity.csv');
            res = G110WorkbookHarness.fireSave(sf,'Save prior sensitivity table',file);
            t.assertEmpty(res.err,res.errText);
            t.verifyEqual(numel(strfind(fileread(file),want)),1,file);
        end

        function testReportStacksTwoStrata(t)
            localInstall(t);
            T1 = PsyRATSensitivityDisplayFixture.sensitivityTable('mixed');
            T2 = PsyRATSensitivityDisplayFixture.sensitivityTable('not_applicable');
            PsyRATSensitivityDisplayFixture.resetLog('script',{T1,T2});
            pd = PsyRATGammaDifftrtFewOccFixture.withCase(false,'two');
            report = psyrat_report(pd,'ngrid',3,'outdir',localFolder(t),'format','.csv');
            file = report.files(endsWith(report.files,'_sensitivity.csv'));
            t.assertNumElements(file,1);
            [head,recs] = PsyRATSensitivityDisplayFixture.readBack(file{1});
            recs = localRecords(recs);
            t.assertEqual(size(recs,1),210);
            localVerifyLines(t,recs(1:105,:),T1,'G1','G1','csv');
            localVerifyLines(t,recs(106:210,:),T2,'G2','G2','csv');
            t.verifyEqual(nnz(startsWith(head,'Stratum G1. Status: completed.')),1);
            t.verifyEqual(nnz(startsWith(head,'Stratum G2. Status: not applicable')),1);
            %the stratum-independent lines are written once
            t.verifyEqual(nnz(startsWith(head,'Prior sensitivity (Gamma analyses 15/16)')),1);
            t.verifyEqual(height(report.tables.sensitivity),210);
        end

        function testReportExistingFilesDoNotDependOnTheNewFunctions(t)
            %R6 for 15/16. The files the report wrote before this unit
            %(surface, varcomp and, for 16, ssrel) are written once with the
            %real functions and once with both new display functions
            %replaced by doubles that THROW. They must be byte-identical (the
            %generation time masked), the file names the same plus one, and
            %the report must complete although the display throws: a
            %display defect cannot fail psyrat_report or change its other
            %files.
            %Round 3: besides the throwing doubles, the sensitivity table's
            %CONTENTS vary (round 1's comparison): the same files must come
            %out when the table holds the 'mixed' rows and when it is a
            %record-missing table, through the counting doubles.
            for subject = [false true]
                pd = PsyRATGammaDifftrtFewOccFixture.withCase(subject,'n2');
                expected = {'surface','varcomp'};
                if subject
                    expected{end+1} = 'ssrel'; %#ok<AGROW>
                end
                real = psyrat_report(pd,'ngrid',3,'outdir',localFolder(t),'format','.csv');
                t.verifyEqual(fieldnames(real.tables)',[expected {'sensitivity'}]);
                varied = cell(1,2);
                kinds = {'mixed','record_missing'};
                env = PsyRATSensitivityDisplayFixture.install();
                for k = 1:2
                    PsyRATSensitivityDisplayFixture.resetLog('script', ...
                        {PsyRATSensitivityDisplayFixture.sensitivityTable(kinds{k})});
                    varied{k} = psyrat_report(pd,'ngrid',3,'outdir',localFolder(t),'format','.csv');
                end
                PsyRATSensitivityDisplayFixture.uninstall(env);
                d = PsyRATSensitivityDisplayFixture.installThrowing();
                cleaner = onCleanup(@() PsyRATSensitivityDisplayFixture.uninstallThrowing(d));
                folder = localFolder(t);
                try
                    out = evalc(['thrown = psyrat_report(pd,''ngrid'',3,''outdir'',folder,' ...
                        '''format'',''.csv'');']);
                catch err
                    clear cleaner
                    t.assertFail(['psyrat_report failed when the display throws: ' err.message]);
                end
                clear cleaner
                %the report's catches are not silent: one console line each,
                %with the identifier (unit 10c: the marks of uncertified means,
                %then the sensitivity table)
                t.verifyEqual(numel(strfind(out,'PsyRATU10b:thrown')),2,out);
                t.verifyEqual(fieldnames(thrown.tables)',[expected {'sensitivity'}]);
                for k = 1:numel(expected)
                    f1 = real.files{endsWith(real.files,['_' expected{k} '.csv'])};
                    for v = 1:2
                        fv = varied{v}.files{endsWith(varied{v}.files,['_' expected{k} '.csv'])};
                        t.verifyEqual(G110WorkbookHarness.csvText(f1),G110WorkbookHarness.csvText(fv), ...
                            sprintf('%s: %s depends on the sensitivity table (%s)',pd.rel.analysis, ...
                            expected{k},kinds{v}));
                    end
                end
                [~,names1] = cellfun(@fileparts,real.files,'UniformOutput',false);
                [~,names2] = cellfun(@fileparts,thrown.files,'UniformOutput',false);
                t.verifyEqual(names1,names2);
                for k = 1:numel(expected)
                    f1 = real.files{endsWith(real.files,['_' expected{k} '.csv'])};
                    f2 = thrown.files{endsWith(thrown.files,['_' expected{k} '.csv'])};
                    %apart from the line on the fit's check (G184), which is
                    %there once in both files and names the failure in the second
                    [a,na] = localWithoutQualification(G110WorkbookHarness.csvText(f1));
                    [b,nb] = localWithoutQualification(G110WorkbookHarness.csvText(f2));
                    t.verifyEqual([na nb],[1 1],expected{k});
                    t.verifyEqual(a,b, ...
                        sprintf('%s: %s depends on the new display functions',pd.rel.analysis,expected{k}));
                    t.verifyFalse(contains(fileread(f1),'Prior sensitivity'),f1);
                    t.verifySubstring(fileread(f2),'Fit qualification: assessment unavailable.');
                end
                %the sensitivity file of the throwing run says what happened
                f = thrown.files{endsWith(thrown.files,'_sensitivity.csv')};
                t.verifySubstring(fileread(f),'could not be formatted');
            end
        end

        function testEveryFileSaysThatTheFitFailedItsCheck(t)
            %G184: the surface, variance and participant files of the report and
            %the two files of the viewer. Before, only the sensitivity file did.
            localInstallDialogsOnly(t);
            for subject = [false true]
                pd = PsyRATGammaDifftrtFewOccFixture.withCase(subject,'n2');
                pd.rel = PsyRATSensitivityDisplayFixture.withQualification(pd.rel,'fail2');
                report = psyrat_report(pd,'ngrid',3,'outdir',localFolder(t),'format','.csv');
                parts = {'surface','varcomp','ssrel'};
                for part = parts(1:2+subject)
                    f = report.files{endsWith(report.files,['_' part{1} '.csv'])};
                    t.verifyEqual(count(fileread(f),'Fit qualification: failed at fit time'),1,f);
                end
                fig = localOpenViewer(t,pd);
                buttons = {'Save variance table','Save per-participant table'};
                for b = buttons(1:1+subject)
                    f = fullfile(localFolder(t),'viewer.csv');
                    res = G110WorkbookHarness.fireSave(fig,b{1},f);
                    t.assertEmpty(res.errText);
                    t.verifyEqual(count(fileread(f),'Fit qualification: failed at fit time'),1,b{1});
                end
                close(fig,'force');
            end
        end

        function testReportOfANonGammaResultIsUntouched(t)
            localInstall(t);
            pd = PsyRATTestDataFactory.makeDynrelTrtSummaryData();
            report = psyrat_report(pd,'ngrid',3,'outdir',localFolder(t),'format','.csv');
            t.verifyFalse(isfield(report.tables,'sensitivity'));
            t.verifyFalse(isfield(report,'sensitivity_note'));
            t.verifyFalse(isfield(report,'mean_not_certified_note'));
            t.verifyFalse(any(endsWith(report.files,'_sensitivity.csv')));
            L = PsyRATSensitivityDisplayFixture.log();
            t.verifyEqual([size(L.table_calls,1) L.rows_calls L.gate_lines_calls],[0 0 0]);
        end

        % ================================================ end to end (slow)

        function testRealRecordEndToEnd(t)
            %A real record of the gate fixture (4,000 draws), made under the
            %installed policy, through the real table function, on screen and
            %in a CSV export. No seam: the status is 'completed' when the
            %installed policy holds the sensitivity numbers. Expect a minute
            %or more (one record, one table of seven rows, two summaries).
            addpath(genpath(fullfile(t.projectRoot(),'bundled_dependents','MatlabStan-2.15.1.0')));
            name = 'PSYRAT_GAMMA_DIFFTRT_RECORD_DIR';
            old = getenv(name);
            t.addTeardown(@() setenv(name,old));
            setenv(name,'');
            rel = PsyRATGammaGateFixture.build();
            rel.out.nocc(1) = 2;
            rel.seed = 12345;
            rel.priors = psyrat_default_priors();
            rel.filename = 'gate_fixture.psyrat';
            [~,rel.out.gamma_difftrt_target] = psyrat_gamma_difftrt_target(rel);
            rec = psyrat_gamma_difftrt_sensitivity(rel,1);
            t.assertEqual(rec.status,'computed',strjoin(rec.reasons,'; '));
            rel.out.gamma_difftrt_sensitivity = {rec};
            env = localInstall(t);
            PsyRATSensitivityDisplayFixture.resetLog('forward',{});
            pd = struct('rel',rel,'ver','test','proc',struct('savename',rel.filename));
            fig = localOpenViewer(t,pd);
            sf = localPress(t,fig,'Prior sensitivity','Dynamic reliability: prior sensitivity');
            L = PsyRATSensitivityDisplayFixture.log();
            t.verifyEqual(L.record_calls,0,'the press computed a record');
            t.verifyEqual(L.gate_calls,0,'the press evaluated the gate');
            t.assertNumElements(L.tables,1);
            T = L.tables{1};
            [~,missing] = psyrat_gamma_difftrt_sensitivity('policy_numbers',psyrat_gamma_difftrt_policy());
            if isempty(missing)
                t.verifyEqual(T.status,'completed',strjoin(T.reasons,'; '));
                want = 'Stratum G1. Status: completed.';
            else
                t.verifyEqual(T.status,'test_override');
                want = 'Stratum G1. Status: TEST OVERRIDE';
            end
            t.verifyEqual(numel(T.rows),7);
            tab = findall(sf,'Type','uitable','Tag','psyrat_dynrel_sensitivity_table');
            localVerifyWide(t,tab.Data,T,'real, by prior');
            localSetLayout(t,sf,2);
            localVerifyLines(t,tab.Data,T,'G1','real, screen','screen');
            note = findall(sf,'Tag','psyrat_dynrel_sensitivity_note');
            t.verifyTrue(any(startsWith(note.String,want)));
            file = fullfile(env.g110.root,'real.csv');
            res = G110WorkbookHarness.fireSave(sf,'Save prior sensitivity table',file);
            t.assertEmpty(res.err,res.errText);
            [~,recs] = PsyRATSensitivityDisplayFixture.readBack(file);
            localVerifyLines(t,localRecords(recs),T,'G1','real, csv','csv');
        end
    end
end

% ===========================================================================
% Local helpers
% ===========================================================================

function env = localInstall(t)
%The G110 dialog doubles and the counting doubles, both removed at teardown.
%WHILE THE COUNTING DOUBLES ARE INSTALLED the installed summary certificate
%is unavailable (they shadow summary-closure files), so a stored
%qualification record reads as unattributable: do not use this before a
%display of a stored qualification is built.
env.g110 = G110WorkbookHarness.install();
t.addTeardown(@() G110WorkbookHarness.uninstall(env.g110));
t.addTeardown(@() close(findall(groot,'Type','figure'),'force'));
env.counting = PsyRATSensitivityDisplayFixture.install();
t.addTeardown(@() PsyRATSensitivityDisplayFixture.uninstall(env.counting));
end

function txt = localCertDiagnostic()
%integ-det-a, item 4: for a test that expects a record that belongs, the
%installed summary certificate's status and reasons (a 'shadowed:<path>'
%reason names the file a path double shadows) and where that file resolves
%now. Never throws.
try
    C = psyrat_gamma_difftrt_certificate('summary');
    why = reshape(cellstr(C.reasons),1,[]);
    txt = sprintf('summary certificate: %s (%s)',C.status,strjoin(why,', '));
    for k = 1:numel(why)
        if startsWith(why{k},'shadowed:')
            [~,name] = fileparts(why{k}(numel('shadowed:') + 1:end));
            txt = sprintf('%s; %s resolves to %s',txt,name,which(name));
        end
    end
catch err
    txt = ['summary certificate: could not be read (' err.identifier ')'];
end
end

function localVerifyNoRawCodes(t,Q,what)
%Round 2, minor: no raw code of the record reaches the user.
texts = [{Q.viewer; Q.run_line}; Q.lines; {Q.strata.line}'; Q.history];
if ~isempty(Q.marked)
    texts = [texts; Q.marked(:,2)];
end
codes = {'failed_frozen','frozen_chain','validated_label','development_only','unqualified', ...
    'SEMg','SEMd','khat_high','khat_unavailable','mean_not_certified','whatif','lp_frozen_run_min'};
for k = 1:numel(codes)
    hit = texts(contains(texts,codes{k}));
    t.verifyEmpty(hit,sprintf('%s: raw code %s in: %s',what,codes{k},strjoin(hit,' | ')));
end
end

function rel = localRealResult(t,subject,variant)
%The real finalized gate fixture (analysis 15, or 16 with SUBJECT true;
%VARIANT as PsyRATSensitivityDisplayFixture.finalizedResult), with the
%bundled dependencies on the path and no record folder (as the certificate
%tests set them).
if nargin < 2
    subject = false;
end
if nargin < 3
    variant = '';
end
bd = fullfile(t.projectRoot(),'bundled_dependents');
addpath(fullfile(bd,'MatlabStan-2.15.1.0'),fullfile(bd,'MatlabProcessManager-0.5.1'));
name = 'PSYRAT_GAMMA_DIFFTRT_RECORD_DIR';
old = getenv(name);
t.addTeardown(@() setenv(name,old));
setenv(name,'');
rel = PsyRATSensitivityDisplayFixture.finalizedResult(t.projectRoot(),subject,variant);
end

function env = localInstallDialogsOnly(t)
%The G110 dialog doubles only (no counting doubles, which shadow files of
%the summary closure; see testViewerQualificationLineAndDetails).
env.g110 = G110WorkbookHarness.install();
t.addTeardown(@() G110WorkbookHarness.uninstall(env.g110));
t.addTeardown(@() close(findall(groot,'Type','figure'),'force'));
end

function folder = localFolder(t)
folder = tempname;
mkdir(folder);
t.addTeardown(@() rmdir(folder,'s'));
end

function rel = localRel(subject,name)
pd = PsyRATGammaDifftrtFewOccFixture.withCase(subject,name);
rel = pd.rel;
end

function fig = localOpenViewer(t,pd)
name = 'Dynamic Reliability: View Results';
close(findall(groot,'Type','figure','Name',name),'force');
psyrat_startview_dynrel('psyrat_prefs',psyrat_defaults(),'psyrat_data',pd);
fig = findall(groot,'Type','figure','Name',name);
t.assertNumElements(fig,1,'the viewer did not open');
end

function out = localPress(t,fig,label,name)
%Press a button of FIG and return the one window named NAME it opened.
before = findall(groot,'Type','figure','Name',name);
G110WorkbookHarness.pressButton(fig,label);
after = findall(groot,'Type','figure','Name',name);
out = setdiff(after,before);
t.assertNumElements(out,1,sprintf('"%s" opened no single "%s" window',label,name));
end

function localSetEdit(fig,from,to)
%Set the edit field whose text is FROM (the interval-width field opens at
%0.95) to TO.
h = findall(fig,'Style','edit');
for k = 1:numel(h)
    if strcmp(get(h(k),'String'),from)
        set(h(k),'String',to);
        return
    end
end
error('TestGammaDifftrtSensitivityDisplay:edit','No edit field reads %s.',from);
end

function localSwitchAndWatch(fig,flag)
%(code review of the solfix2 diff, note (a)) the questdlg action: the press
%that changes the selection, then a one-shot label-table action that records
%the next table read (the start of an evaluation) in root appdata FLAG.
localSwitchSelection(fig,'0.9','0.8');
PsyRATSensitivityDisplayFixture.setLabelTableAction(@() setappdata(0,flag,true));
end

function localRemoveAppdata(name)
if isappdata(0,name)
    rmappdata(0,name);
end
end

function key = localInstallLabelCurrent(t,answer)
%(code review of the solfix2 diff, M1) A double of
%psyrat_gamma_difftrt_qualification, in this test's own folder, first on the
%path, removed at teardown: 'label_current' answers ANSWER and counts the
%questions in root appdata KEY (returned); every other call is forwarded to
%the installed function. Install it only after the labels the test needs
%were resolved (it shadows a summary-closure file while installed).
key = 'PsyRATTestLabelCurrentCalls';
localRemoveAppdata(key);
d = localFolder(t);
fid = fopen(fullfile(d,'psyrat_gamma_difftrt_qualification.m'),'w');
fprintf(fid,'function varargout = psyrat_gamma_difftrt_qualification(varargin)\n');
fprintf(fid,'%%TEST DOUBLE (code review of the solfix2 diff, M1).\n');
fprintf(fid,'if nargin >= 1 && ischar(varargin{1}) && strcmp(varargin{1},''label_current'')\n');
fprintf(fid,'    n = getappdata(0,''%s''); if isempty(n), n = 0; end\n',key);
fprintf(fid,'    setappdata(0,''%s'',n + 1);\n',key);
fprintf(fid,'    varargout{1} = %s;\n',mat2str(logical(answer)));
fprintf(fid,'    return\n');
fprintf(fid,'end\n');
fprintf(fid,'f = fileparts(mfilename(''fullpath''));\n');
fprintf(fid,'rmpath(f);\n');
fprintf(fid,'back = onCleanup(@() addpath(f,''-begin'')); %%#ok<NASGU>\n');
fprintf(fid,'[varargout{1:nargout}] = psyrat_gamma_difftrt_qualification(varargin{:});\n');
fprintf(fid,'end\n');
fclose(fid);
addpath(d,'-begin');
%a second install (another answer) must replace the first one in memory too
clear('psyrat_gamma_difftrt_qualification');
rehash;
t.addTeardown(@() localRemoveDouble(d,key));
end

function localRemoveDouble(d,key)
if contains([pathsep path pathsep],[pathsep d pathsep])
    rmpath(d);
end
clear('psyrat_gamma_difftrt_qualification');
rehash;
localRemoveAppdata(key);
end

function localInstallUiputfile(t,answer,action)
%(third review of a4cf4c9, finding 2) A uiputfile double in this test's own
%folder, first on the path, removed at teardown: it runs ACTION (a change
%while the dialog is open) and then answers the full path ANSWER.
d = localFolder(t);
setappdata(0,'PsyRATTestUiputfileAction',action);
setappdata(0,'PsyRATTestUiputfileAnswer',answer);
fid = fopen(fullfile(d,'uiputfile.m'),'w');
fprintf(fid,'function [fn,pth,idx] = uiputfile(varargin)\n');
fprintf(fid,'%%TEST DOUBLE (third review of a4cf4c9, finding 2).\n');
fprintf(fid,'act = getappdata(0,''PsyRATTestUiputfileAction'');\n');
fprintf(fid,'if ~isempty(act), rmappdata(0,''PsyRATTestUiputfileAction''); act(); end\n');
fprintf(fid,'[p,n,e] = fileparts(getappdata(0,''PsyRATTestUiputfileAnswer''));\n');
fprintf(fid,'fn = [n e]; pth = [p filesep]; idx = 1;\n');
fprintf(fid,'end\n');
fclose(fid);
addpath(d,'-begin');
clear('uiputfile');
rehash;
t.addTeardown(@() localRemoveUiputfile(d));
end

function localRemoveUiputfile(d)
if contains([pathsep path pathsep],[pathsep d pathsep])
    rmpath(d);
end
clear('uiputfile');
localRemoveAppdata('PsyRATTestUiputfileAction');
localRemoveAppdata('PsyRATTestUiputfileAnswer');
end

function localSwitchSelection(fig,from,to)
%(second review of 999267d, finding 5) What a queued press does while the
%question dialog waits: another interval width, then Show variance
%components, which rebuilds the summary and changes the displayed
%selection. Run by the questdlg double (setQuestdlgAction).
localSetEdit(fig,from,to);
G110WorkbookHarness.pressButton(fig,'Show variance components');
end

function w = local_tf(v)
%true / false / not checked, for a failure message
if isequal(v,true)
    w = 'true';
elseif isequal(v,false)
    w = 'false';
else
    w = 'not checked';
end
end

function v = local_field(s,name)
v = [];
if isstruct(s) && isfield(s,name)
    v = s.(name);
end
end

function localSetLayout(t,sf,value)
%Choose the layout of the sensitivity window (1 by prior, 2 by cell) and
%fire the popup's own Callback.
pop = findall(sf,'Tag','psyrat_dynrel_sensitivity_layout');
t.assertNumElements(pop,1,'the layout popup');
t.verifyEqual(cellstr(pop.String)',{'by prior','by cell'});
pop.Value = value;
cb = pop.Callback;
cb(pop,[]);
end

function labels = localButtonLabels(fig)
b = findall(fig,'Style','pushbutton');
labels = cell(1,numel(b));
for k = 1:numel(b)
    s = get(b(k),'String');
    if iscell(s); s = strjoin(s,' '); end
    labels{k} = char(s);
end
end

function m = local_mode(ext)
if strcmpi(ext,'.csv')
    m = 'csv';
else
    m = 'xlsx';
end
end

function C = localRecords(recs)
%Data records as an N-by-16 cell (padded with '' when a reader dropped
%trailing empty fields).
C = cell(numel(recs),16);
C(:) = {''};
for r = 1:numel(recs)
    f = recs{r};
    n = min(numel(f),16);
    C(r,1:n) = f(1:n);
end
end

function localVerifyLines(t,data,T,slabel,what,mode)
%Every line of one stratum against T (see the class help, HOW THE
%EXPECTATIONS ARE MADE). MODE: 'exact' (the formatter's cells), 'screen'
%(rounded to four decimals), 'xlsx' (doubles read back) or 'csv' (text).
words = struct('record_missing','not shown (record missing)', ...
    'record_stale','not shown (record stale)','not_applicable','not shown (not applicable)', ...
    'unavailable','not shown (unavailable)');
nq = numel(T.quantities);
t.assertEqual(size(data,1),7*nq,sprintf('%s: every prior row has its %d lines',what,nq));
computed = any(strcmp(T.status,{'completed','test_override'}));
for j = 1:7
    r = T.rows(j);
    for c = 1:nq
        i = (j - 1)*nq + c;
        where = sprintf('%s, row %d, cell %d',what,j,c);
        t.verifyEqual(localText(data{i,1}),slabel,where);
        t.verifyEqual(localNumber(data{i,2}),j,where);
        t.verifyEqual(localText(data{i,4}),T.quantities(c).name,where);
        reason = localText(data{i,10});
        if ~computed
            t.verifyEqual(localText(data(i,6:8)),repmat({words.(T.status)},1,3),where);
            for k = 1:numel(T.reasons)
                t.verifySubstring(reason,T.reasons{k},where);
            end
        elseif ~r.available
            if j == 1
                want = 'not available';
            else
                want = 'not estimable by reweighting';
            end
            t.verifyEqual(localText(data(i,6:8)),repmat({want},1,3),where);
            t.verifyTrue(startsWith(reason,'row: '),where);
            for k = 1:numel(r.reasons)
                t.verifySubstring(reason,r.reasons{k},where);
            end
        elseif ~r.cells(c).available
            if j == 1
                want = 'not available';
            else
                want = 'not estimable by reweighting';
            end
            t.verifyEqual(localText(data(i,6:8)),repmat({want},1,3),where);
            for k = 1:numel(r.cells(c).reasons)
                t.verifySubstring(reason,r.cells(c).reasons{k},where);
            end
        else
            v = r.cells(c).printed;
            got = [localNumber(data{i,6}) localNumber(data{i,7}) localNumber(data{i,8})];
            switch mode
                case 'screen'
                    t.verifyEqual(got,round(v,4),'AbsTol',1e-12,where);
                case 'csv'
                    t.verifyEqual(got,v,'RelTol',1e-10,where);
                otherwise
                    t.verifyEqual(got,v,'RelTol',1e-14,where);
            end
            %m2: the fitted row's own reasons are exported, marked as
            %diagnostics only; an alternative's shown cell has none
            dr = [reshape(r.reasons,1,[]) reshape(r.cells(c).reasons,1,[])];
            if j == 1 && ~isempty(dr)
                t.verifyTrue(startsWith(reason,'diagnostics only: '),where);
                for k = 1:numel(dr)
                    t.verifySubstring(reason,dr{k},where);
                end
            else
                t.verifyEqual(reason,'',where);
            end
        end
    end
end
end

function localVerifyWide(t,W,T,what)
%The by-prior layout against T: seven rows, then per quantity the text
%"mean [lower, upper]" at four decimals for a shown cell (made here with
%sprintf from T's printed numbers) or the words of an unavailable one.
words = struct('record_missing','not shown (record missing)', ...
    'record_stale','not shown (record stale)','not_applicable','not shown (not applicable)', ...
    'unavailable','not shown (unavailable)');
nq = numel(T.quantities);
t.assertEqual(size(W),[7 2+nq+3],[what ': seven rows, one column per cell']);
computed = any(strcmp(T.status,{'completed','test_override'}));
for j = 1:7
    r = T.rows(j);
    t.verifyEqual(localNumber(W{j,1}),j,what);
    for c = 1:nq
        x = localText(W{j,2+c});
        where = sprintf('%s, row %d, cell %d',what,j,c);
        if ~computed
            t.verifyEqual(x,words.(T.status),where);
        elseif ~r.available
            t.verifyEqual(x,'not estimable by reweighting',where);
        elseif ~r.cells(c).available
            t.verifyTrue(startsWith(x,'not estimable by reweighting ('),where);
            for k = 1:numel(r.cells(c).reasons)
                t.verifySubstring(x,r.cells(c).reasons{k},where);
            end
        else
            v = r.cells(c).printed;
            t.verifyEqual(x,sprintf('%.4f [%.4f, %.4f]',v(1),v(2),v(3)),where);
        end
    end
    status = localText(W{j,3+nq});
    if strcmp(T.status,'test_override')
        t.verifyTrue(startsWith(status,'TEST OVERRIDE: '),what);
    end
    if computed && ~r.available
        for k = 1:numel(r.reasons)
            t.verifySubstring(status,r.reasons{k},sprintf('%s, row %d status',what,j));
        end
    end
end
end

function x = localNumber(v)
%A number as a double: itself, or parsed from text (CSV). NaN for words.
if isnumeric(v) && isscalar(v)
    x = double(v);
elseif ischar(v) || isstring(v)
    x = str2double(v);
else
    x = NaN;
end
end

function s = localText(v)
%Text of a cell or of each cell of a cell array; numbers as '%.15g'.
if iscell(v)
    s = cellfun(@localText,v,'UniformOutput',false);
elseif ischar(v)
    s = v;
elseif isstring(v)
    s = char(v);
elseif isnumeric(v) && isscalar(v)
    s = sprintf('%.15g',v);
else
    s = '';
end
end

function localVerifyHeader(t,head,what)
%The shared header of a 15/16 export: the few-occasion notice exactly once
%(the fixture has two fitted levels), the 15/16 provenance block, the
%development-only caption, and the sensitivity lines.
notice = PsyRATGammaDifftrtFewOccFixture.notice('2 occasion level(s)');
t.verifyEqual(nnz(strcmp(head,notice)),1,[what ': the few-occasion notice']);
t.verifyEqual(nnz(startsWith(head,'Occasion SD prior (both events):')),1,[what ': the 15/16 provenance block']);
t.verifyTrue(any(contains(head,'Gamma dynamic two-facet difference: component recovery')),[what ': the target caption']);
t.verifyEqual(nnz(startsWith(head,'Prior sensitivity (Gamma analyses 15/16)')),1,what);
t.verifyEqual(nnz(strcmp(head,'Stratum none. Status: completed.')),1,what);
t.verifyTrue(any(startsWith(head,'Stratum none. Reason kish_low:')),what);
t.verifyTrue(any(startsWith(head,'Stratum none. Reason ess_endpoint_low:')),what);
t.verifyTrue(any(startsWith(head,'Fit qualification, stratum none: assessment unavailable')),what);
t.verifyTrue(any(startsWith(head,'Stratum none. Fitted occasion levels: 2 (')),what);
end

function localVerifyLayout(t,fig,note)
%The qualification box lies inside the window, under the few-occasion line,
%and overlaps no other control; the window fits a 1728x1117 display (the
%invariant TestGammaDynamicTwoFacetPresentation pins).
p = note.Position;
f = fig.Position;
t.verifyGreaterThanOrEqual(p(1),0);
t.verifyGreaterThanOrEqual(p(2),0);
t.verifyLessThanOrEqual(p(1)+p(3),f(3));
t.verifyLessThanOrEqual(p(2)+p(4),f(4));
t.verifyGreaterThanOrEqual(f(2),0,'window bottom');
t.verifyLessThanOrEqual(f(2)+f(4),1117,'window top');
others = findall(fig,'Type','uicontrol');
others = others(others ~= note);
for h = others(:)'
    q = h.Position;
    ow = min(p(1)+p(3),q(1)+q(3)) - max(p(1),q(1));
    oh = min(p(2)+p(4),q(2)+q(4)) - max(p(2),q(2));
    s = h.String;
    if iscell(s); s = strjoin(s,' '); end
    t.verifyFalse(ow > 0 && oh > 0,sprintf('the qualification box overlaps %s "%s"',h.Style,char(s)));
end
end

function [txt,n] = localWithoutQualification(txt)
%The text without its header line on the fit's check, and how many there were.
lines = strsplit(txt,newline);
hit = startsWith(strip(lines,'left','"'),'Fit qualification');
n = nnz(hit);
txt = strjoin(lines(~hit),newline);
end
