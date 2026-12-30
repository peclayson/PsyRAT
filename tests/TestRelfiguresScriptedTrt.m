classdef TestRelfiguresScriptedTrt < PsyRATTestBase
    % G133. psyrat_relfigures takes its settings either as one psyrat_prefs
    % structure or as individual name-value options. On the test-retest
    % routes ('trt' and 'trt_diff') the occasion settings noccmode and nocc
    % were assigned only inside the psyrat_prefs branch but read on every
    % path, so a scripted call made with individual options stopped with
    % "Unrecognized function or variable 'noccmode'". The same ticket adds
    % 'relcutoff' (the name psyrat_relsummary uses) as an alias of the
    % test-retest threshold 'relvalue', which a caller could previously pass
    % and silently get the .8 default.
    %
    % Every call here is made WITHOUT psyrat_prefs, which is the path the
    % defect lived on. The existing psyrat_relfigures tests all pass
    % psyrat_prefs and so never reached it.
    %
    % Limits. This is a headless structural test, not a visual check.
    % psyrat_relfigures returns nothing and keeps the summary it computes
    % private, so the only observables are the windows it opens:
    %   - the window names, which carry the occasion estimand through
    %     psyrat_trt_occlabel, a label built from the relsummary output that
    %     psyrat_relfigures computed. That label is the evidence that noccmode
    %     and nocc reached psyrat_relsummary.
    %   - the plotted curve (YData), read back from the trials figure.
    %   - the dotted cutoff reference line (YData), which psyrat_relfigures
    %     draws from the same parsed threshold it passes to
    %     psyrat_relsummary. The threshold relsummary itself received is not
    %     observable here; the line pins the parsed value only.
    % Nothing here inspects rendering, layout, colors, or text placement.
    % Figures stay invisible (PsyRATTestBase) and are closed in teardown.
    % No CmdStan: the stored fits are synthetic.

    properties (Constant)
        % Largest trial count on the trials figure; the curve is identified
        % by this length because the figure also holds a two-point cutoff
        % line.
        NTrials = 20
    end

    methods (Test)

        function testTwoFittedOccasionNoteFollowsThePlottedEstimand(testCase)
            pd = localTrtRel();
            pd.rel.time = pd.rel.time(1:2);
            pd.rel.data = pd.rel.data(ismember(pd.rel.data.time,pd.rel.time),:);
            tag = 'psyrat_d_occasion_disclosure';

            testCase.runTrt(pd, {'reltype',3,'gcoeff',1,'relvalue',0.5});
            note = findall(groot,'Tag',tag);
            testCase.assertNumElements(note,1);
            testCase.verifySubstring(strjoin(string(note.String),' '), ...
                'Only two occasions were fitted');

            close all force;
            testCase.runTrt(pd, {'reltype',3,'gcoeff',2,'relvalue',0.5});
            testCase.verifyEmpty(findall(groot,'Tag',tag));
            close all force;
            testCase.runTrt(pd, {'reltype',1,'gcoeff',1,'relvalue',0.5});
            testCase.verifyEmpty(findall(groot,'Tag',tag));
        end

        function testSummaryNoticeUsesLegacyCoefficientNames(testCase)
            pd = localTrtRel();
            pd.rel.time = pd.rel.time(1:2);
            pd.rel.data = pd.rel.data(ismember(pd.rel.data.time,pd.rel.time),:);
            pd.relsummary = struct('reltype',2,'gcoeff_name','gen');
            testCase.verifyEmpty(psyrat_d_summary_notice(pd,'gcoeff'));
            testCase.verifyNotEmpty(psyrat_d_summary_notice(pd,'diffgcoeff'));
            testCase.verifyNotEmpty(psyrat_d_summary_notice(pd,{'gcoeff','diffgcoeff'}));
            pd.relsummary.diffgcoeff_name = 'gen';
            testCase.verifyEmpty(psyrat_d_summary_notice(pd,{'gcoeff','diffgcoeff'}));
        end

        function testTrtWithoutPrefsDrawsTheTrialsFigure(testCase)
            close('all','force'); % no window from before this test can match
            % The defect as a scripted user met it. Before G133 this call
            % stopped with an undefined-variable error before any window
            % opened, so the assertNotEmpty below fails on the old code.
            pd = localTrtRel();

            testCase.runTrt(pd, {});

            names = localFigureNames();
            trials = names(contains(names,'v Number of Trials'));
            testCase.assertNotEmpty(trials, ...
                'A no-prefs trt call did not draw the reliability v trials figure.');
            % default occasion estimand, matching the psyrat_prefs branch
            testCase.verifySubstring(trials{1}, ...
                'Single-occasion TRT reliability, n''_o = 1');
        end

        function testTrtDiffWithoutPrefsDrawsBothCurves(testCase)
            close('all','force'); % no window from before this test can match
            % Same defect on the two-facet difference route, which read
            % noccmode at its own call site. The threshold is passed as .5
            % because that is the setting the existing prefs-based trt_diff
            % figure tests use on this fixture.
            pd = localTrtDiffRel(testCase);

            testCase.runTrtDiff(pd, {});

            names = localFigureNames();
            diffnames = names(contains(names,'Difference Score'));
            condnames = names(~contains(names,'Difference Score') & ...
                contains(names,'v Number of Trials'));
            testCase.assertNotEmpty(diffnames, ...
                'A no-prefs trt_diff call did not draw the difference-score curve.');
            testCase.assertNotEmpty(condnames, ...
                'A no-prefs trt_diff call did not draw the per-condition curve.');
            testCase.verifySubstring(diffnames{1}, ...
                'Single-occasion TRT reliability, n''_o = 1');
        end

        function testNoccOptionsReachRelsummaryOnTrt(testCase)
            % 'noccmode',2,'nocc',2 must be forwarded. The window name is built
            % from the relsummary output, so the label changes only if
            % psyrat_relsummary actually received the two options. k = 2 is
            % deliberately different from the 4 observed occasions, so the
            % label cannot pass by the omitted-k default.
            pd = localTrtRel();

            testCase.runTrt(pd, {'noccmode', 2, 'nocc', 2});
            names = localFigureNames();
            trials = names(contains(names,'v Number of Trials'));
            testCase.assertNotEmpty(trials);
            testCase.verifySubstring(trials{1}, ...
                'Multi-occasion composite TRT reliability, n''_o = 2');
            yk2 = localCurveY(testCase.NTrials);

            % noccmode 2 without nocc: k defaults to the observed occasions
            close('all','force');
            testCase.runTrt(pd, {'noccmode', 2});
            names = localFigureNames();
            trials = names(contains(names,'v Number of Trials'));
            testCase.assertNotEmpty(trials);
            testCase.verifySubstring(trials{1}, ...
                'Multi-occasion composite TRT reliability, n''_o = 4');

            % non-vacuity: the composite estimand must move the plotted curve
            % off the single-occasion default, or the label is the only thing
            % that changed
            close('all','force');
            testCase.runTrt(pd, {});
            y1 = localCurveY(testCase.NTrials);
            testCase.verifyGreaterThan(max(abs(yk2 - y1)), 1e-3, ...
                'n''_o = 2 did not change the plotted curve.');
        end

        function testNoccOptionsReachRelsummaryOnTrtDiff(testCase)
            close('all','force'); % no window from before this test can match
            % The trt_diff call site builds its own occasion arguments, so it
            % is checked separately. Its difference-score window carries the
            % same occasion label.
            pd = localTrtDiffRel(testCase);

            testCase.runTrtDiff(pd, {'noccmode', 2, 'nocc', 2});

            names = localFigureNames();
            diffnames = names(contains(names,'Difference Score'));
            testCase.assertNotEmpty(diffnames);
            testCase.verifySubstring(diffnames{1}, ...
                'Multi-occasion composite TRT reliability, n''_o = 2');
        end

        function testRelcutoffIsAnAliasOfRelvalue(testCase)
            % 'relcutoff',.7 must give the same threshold as 'relvalue',.7, and
            % both must differ from the .8 default. Observed through the
            % dotted cutoff line on the trials figure (see the class header
            % for what this does and does not show).
            pd = localTrtRel();

            testCase.runTrt(pd, {});
            cdefault = localCutoffLineY();

            close('all','force');
            testCase.runTrt(pd, {'relvalue', .7});
            crelvalue = localCutoffLineY();

            close('all','force');
            testCase.runTrt(pd, {'relcutoff', .7});
            crelcutoff = localCutoffLineY();

            % both names given with the same value is accepted
            close('all','force');
            testCase.runTrt(pd, {'relvalue', .7, 'relcutoff', .7});
            cboth = localCutoffLineY();

            testCase.verifyEqual(cdefault, .8, 'AbsTol', 1e-12, ...
                'The default test-retest threshold should be .8.');
            testCase.verifyEqual(crelvalue, .7, 'AbsTol', 1e-12);
            testCase.verifyEqual(crelcutoff, crelvalue, 'AbsTol', 1e-12, ...
                '''relcutoff'' was not honored as an alias of ''relvalue''.');
            testCase.verifyEqual(cboth, .7, 'AbsTol', 1e-12);
        end

        function testConflictingThresholdsRaiseAnError(testCase)
            % Two different thresholds in one call cannot both be honored. On
            % the old code this call failed with an undefined-variable error,
            % not this identifier, so the check fails there.
            pd = localTrtRel();
            testCase.verifyError(@() testCase.runTrt(pd, ...
                {'relvalue', .7, 'relcutoff', .6}), ...
                'varargin:relcutoffconflict');
        end

        function testNoccmodeOutsideOneOrTwoIsRefused(testCase)
            % noccmode is compared with == and && inside psyrat_relfigures
            % before psyrat_relsummary validates anything, so a vector or an
            % out-of-range value must stop with a named error and not with
            % MATLAB's non-scalar && error. Only the [1 2] case reaches the
            % new check alone; 3 would also be refused by psyrat_relsummary
            % under the same identifier.
            pd = localTrtRel();
            testCase.verifyError(@() testCase.runTrt(pd, {'noccmode', [1 2]}), ...
                'varargin:noccmode');
            testCase.verifyError(@() testCase.runTrt(pd, {'noccmode', 3}), ...
                'varargin:noccmode');
        end

    end

    methods (Access = private)

        function runTrt(testCase, pd, extra)
            %Scripted 'trt' call with individual options and no psyrat_prefs.
            %Every output but the reliability v trials figure is switched off,
            %so the figure list holds only the windows these tests inspect.
            args = {'psyrat_data', pd, 'analysis', 'trt', ...
                'plotntrials', testCase.NTrials, ...
                'ploticc', 0, 'plotbetstddev', 0, ...
                'showinct', 0, 'showoverallt', 0, 'showstddevt', 0};
            psyrat_relfigures(args{:}, extra{:});
        end

        function runTrtDiff(testCase, pd, extra)
            %Scripted 'trt_diff' call with individual options and no
            %psyrat_prefs, at the settings the prefs-based trt_diff figure
            %tests use on this fixture (threshold .5, reltype 3).
            args = {'psyrat_data', pd, 'analysis', 'trt_diff', ...
                'relvalue', .5, 'reltype', 3, ...
                'plotntrials', testCase.NTrials, ...
                'ploticc', 0, 'plotbetstddev', 0, ...
                'showinct', 0, 'showoverallt', 0, 'showstddevt', 0};
            psyrat_relfigures(args{:}, extra{:});
        end

    end
end

% -------------------------------------------------------------------------
% Local helpers
% -------------------------------------------------------------------------

function names = localFigureNames()
%Names of every open figure as a cellstr (get returns a bare char when exactly
%one figure is open, which breaks contains(...) over a cell).
names = get(findall(groot,'Type','figure'), 'Name');
if ~iscell(names)
    names = {names};
end
names = cellfun(@char, names, 'UniformOutput', false);
end

function f = localTrialsFigure()
%The one open reliability v trials figure.
figs = findall(groot,'Type','figure');
f = figs(contains(get(figs,'Name'),'v Number of Trials'));
assert(isscalar(f), 'Expected exactly one trials figure, found %d.', numel(f));
end

function y = localCurveY(ntrials)
%Plotted curve on the trials figure, identified by its length.
lines = findall(localTrialsFigure(), 'Type', 'line');
y = [];
for k = 1:numel(lines)
    yy = get(lines(k), 'YData');
    if numel(yy) == ntrials
        y = yy(:);
    end
end
assert(~isempty(y), 'Could not find the plotted reliability curve.');
end

function c = localCutoffLineY()
%Height of the dotted cutoff reference line (psyrat_addhline draws a two-point
%line at [y y]), identified by its dotted style and two points.
lines = findall(localTrialsFigure(), 'Type', 'line', 'LineStyle', ':');
c = [];
for k = 1:numel(lines)
    yy = get(lines(k), 'YData');
    if numel(yy) == 2 && yy(1) == yy(2)
        c(end+1) = yy(1); %#ok<AGROW>
    end
end
assert(isscalar(c), 'Expected one cutoff line, found %d.', numel(c));
end

function psyrat_data = localTrtRel()
%Minimal PRE-relsummary test-retest result (rel.out draws plus a rel.data
%trial table), the input psyrat_relfigures hands to psyrat_relsummary. Built
%like the fixture in TestTrtMultiOccasion, with a smaller residual so that the
%.8 default and the .7 threshold are both reached within the observed 10
%trials per occasion (for the default dependability equivalence coefficient,
%about 4 and 3 trials), which keeps the cutoff-failure and extrapolation
%dialogs out of these runs.
occ = {'t1','t2','t3','t4'};
ntrl = 10;
subs = {'s1','s2','s3'};
ids = {}; times = {}; meas = [];
for s = 1:numel(subs)
    for o = 1:numel(occ)
        for t = 1:ntrl
            ids{end+1,1} = subs{s}; %#ok<AGROW>
            times{end+1,1} = occ{o}; %#ok<AGROW>
            meas(end+1,1) = numel(meas) + 1; %#ok<AGROW>
        end
    end
end

rel = struct();
rel.analysis = 'trt';
rel.groups = 'none';
rel.events = 'none';
rel.filename = 'relfigures_scripted_trt_fixture.psyrat';
rel.nchains = 2;
rel.niter = 100;
rel.time = occ(:);
rel.data = table(ids, meas, times, 'VariableNames', {'id','meas','time'});

%posterior draws in standard-deviation units
rel.out = struct();
rel.out.labels = {'measure'};
rel.out.mu = [0.10; 0.12; 0.11; 0.09; 0.10];
rel.out.sig_id = [2.00; 2.10; 1.90; 2.05; 1.95];
rel.out.sig_occ = [0.30; 0.35; 0.28; 0.32; 0.31];
rel.out.sig_trl = [0.20; 0.25; 0.23; 0.21; 0.22];
rel.out.sig_trlxid = [0.20; 0.22; 0.18; 0.21; 0.19];
rel.out.sig_occxid = [0.40; 0.42; 0.38; 0.41; 0.39];
rel.out.sig_trlxocc = [0.09; 0.10; 0.11; 0.09; 0.10];
rel.out.sig_err = [2.00; 2.05; 1.95; 2.10; 1.90];

psyrat_data = struct('rel', rel);
end

function pd = localTrtDiffRel(testCase)
%Synthetic PRE-relsummary 'trt_diff' result with constant-across-draws
%components. Copied from the builder in TestTrtDiffCurveWiring (non-concurrent
%residuals, 4 occasions, 8 trials) rather than shared, so this file does not
%couple to that one.
ndraw = 200;
nSub = 20;
nOcc = 4;
nTrl = 8;

cov2 = @(s1,s2,r) [s1^2, r*s1*s2; r*s1*s2, s2^2];
Sp  = cov2(3.0, 3.0, 0.6);
Spt = cov2(2.0, 2.0, 0.4);
Spo = cov2(1.2, 1.2, 0.3);
St  = cov2(0.6, 0.6, 0.3);
So  = cov2(0.6, 0.6, 0.3);
Sto = cov2(0.4, 0.4, 0.2);
sigma = [2.0 2.0];
rho = 0;

REL = struct();
REL.groups = 'none';
REL.events = {'A','B'};
REL.time = arrayfun(@(o) sprintf('o%d',o), 1:nOcc, 'UniformOutput', false);
REL.analysis = 'trt_diff';
REL.diffrescor = 1;   % non-concurrent residuals
REL.nchains = 2; REL.niter = 1; REL.filename = 'synthetic';

ids = {}; meas = []; event = {}; time = {};
for s = 1:nSub
    for o = 1:nOcc
        for e = 1:2
            for t = 1:nTrl %#ok<*AGROW>
                ids{end+1,1} = sprintf('s%02d', s);
                event{end+1,1} = REL.events{e};
                time{end+1,1} = REL.time{o};
                meas(end+1,1) = 0;
            end
        end
    end
end
REL.data = table(ids, meas, event, time, ...
    'VariableNames', {'id','meas','event','time'});

REL.out = struct();
REL.out.id_varcov  = {localConstCov(Sp,  ndraw)};
REL.out.tid_varcov = {localConstCov(Spt, ndraw)};
REL.out.oid_varcov = {localConstCov(Spo, ndraw)};
REL.out.trl_varcov = {localConstCov(St,  ndraw)};
REL.out.occ_varcov = {localConstCov(So,  ndraw)};
REL.out.to_varcov  = {localConstCov(Sto, ndraw)};
REL.out.b_sigma    = {num2cell(repmat(log(sigma), ndraw, 1))};
REL.out.err_varcov = {localConstCov(cov2(sigma(1), sigma(2), rho), ndraw)};
REL.out.rescor     = {num2cell(repmat(rho, ndraw, 1))};
REL.out.elabels = {REL.events(:)};
REL.out.glabels = {{'none'}};

pd = struct();
pd.rel = REL;
pd.ver = '0-test';
testCase.assertEqual(REL.diffrescor, 1);
end

function c = localConstCov(S, ndraw)
A = repmat(reshape(S, [1 2 2]), [ndraw 1 1]);
c = num2cell(A);
end
