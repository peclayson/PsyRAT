classdef TestG125RestrictedLaterResize < PsyRATTestBase
    %The Restricted design-maturity note must keep its place, and the panels
    %theirs, through a window size event that arrives after the figure is built.
    %psyrat_restricted_figure_note pins each axes at its drawn box so that a later
    %size event cannot re-fit subplot panels over the band that holds the note.
    %
    %One later size event is delivered: +1 px height, then the original size. The
    %window's size is applied asynchronously, so each step waits (reads only, no
    %repeated request) for the requested size to arrive and hold before anything
    %is measured; a size that does not arrive is a HARNESS failure, not a layout
    %verdict. Display geometry only (stored draws, no fit); text, record and
    %plotted values are checked unchanged. Tolerance 0.5 px; note clearance
    %LS27FigureFixture.CLEAR_PX. This is a necessary headless check, not native
    %acceptance.

    properties (Constant)
        Tol = 0.5;
        AwaitPoll = 0.05;      % s between passive reads
        AwaitDeadline = 3.0;   % s allowed for a requested size to arrive and hold
        AwaitHold = 1.0;       % s the size must stay unchanged
    end

    methods (TestMethodSetup)
        function installEngineTripwire(testCase)
            d = tempname;
            mkdir(d);
            fid = fopen(fullfile(d, 'psyrat_computevarcomp.m'), 'w');
            fprintf(fid, '%s\n', ...
                'function varargout = psyrat_computevarcomp(varargin) %#ok<STOUT>', ...
                '% TEST TRIPWIRE (TestG125RestrictedLaterResize): no estimation here.', ...
                'assignin(''base'', ''PSYRAT_G125R_ENGINE_REACHED'', true);', ...
                'error(''TestG125RestrictedLaterResize:engineReached'', ''Reached psyrat_computevarcomp.'');', ...
                'end');
            fclose(fid);
            evalin('base', 'clear PSYRAT_G125R_ENGINE_REACHED');
            addpath(d, '-begin');
            rehash;
            clear psyrat_computevarcomp
            testCase.assertTrue(startsWith(which('psyrat_computevarcomp'), d), ...
                'harness: the engine tripwire must be the resolved psyrat_computevarcomp');
            testCase.addTeardown(@() localRemoveDir(d));
            testCase.addTeardown(@() testCase.verifyFalse( ...
                evalin('base', 'exist(''PSYRAT_G125R_ENGINE_REACHED'', ''var'') == 1'), ...
                'a layout route reached the estimation engine'));
        end
    end

    methods (Test)

        function testRestrictedTwoGroupKeepsLayoutThroughLaterResize(testCase)
            %Analysis 25, two groups (2x1), dep and ICC.
            s = localTrt25Summary(PsyRATTestDataFactory.makeTRTSSErrRelDataMultiGroup());
            for st = {'dep', 'icc'}
                localVerifyRestricted(testCase, s, st{1}, sprintf('Restricted 25 two-group %s', st{1}));
            end
        end

        function testRestrictedOneGroupKeepsLayoutThroughLaterResize(testCase)
            %Analysis 25, one group (1x1), dep.
            s = localTrt25Summary(LS27FigureFixture.trt25('ls'));
            localVerifyRestricted(testCase, s, 'dep', 'Restricted 25 one-group dep');
        end

        function testControlsKeepLayoutThroughLaterResize(testCase)
            %Controls with explicitly positioned axes: the G108 two-group caption
            %route and a Restricted 1-D dynamic surface.
            [pd, ~] = G108DiffFixture.build({G108DiffFixture.groupA('GA'), G108DiffFixture.groupB('GB')});
            out = psyrat_relsummary('psyrat_data', pd, 'analysis', 'sing_diff_sserr', ...
                'depcutoff', 0.50, 'meascutoff', 2, 'depcentmeas', 1, 'diffgcoeff', 1, ...
                'CI', 0.95, 'interactive', false);
            before = findall(groot, 'Type', 'figure');
            psyrat_ssrelplot('psyrat_data', out, 'stat', 'dep');
            fig = setdiff(findall(groot, 'Type', 'figure'), before);
            testCase.assertNumElements(fig, 1, 'G108 control: expected one figure');
            localVerifyThroughEvent(testCase, fig, 'control G108 two-group caption dep');
            close(fig);
            fig = psyrat_dynrelplot(LS27FigureFixture.dynrelSummary('g27ls'), 'gcoeff', 2);
            testCase.assertNumElements(fig, 1, 'dynamic control: expected one figure');
            testCase.assertNumElements(LS27FigureFixture.disclosure(fig), 1, ...
                'dynamic control: the g27ls surface carries the Restricted note');
            localVerifyThroughEvent(testCase, fig, 'control g27ls 1-D surface');
            close(fig);
        end

    end
end


% ===========================================================================

function s = localTrt25Summary(pd)
pd.rel.family = 'gamma';
pd.rel.gammascale = 2;
pd.proc = struct('interactive', false);
[s, ~] = psyrat_relsummary('psyrat_data', pd, 'analysis', 'trt_sserr', ...
    'gcoeff', 1, 'reltype', 3, 'depcutoff', 0.7, 'meascutoff', 2, ...
    'depcentmeas', 1, 'noccmode', 1);
end

function localVerifyRestricted(testCase, s, stat, what)
%Real route; preservation against a gaussian-labelled twin (no note); then the event.
figR = LS27FigureFixture.subjectPlot(s, stat);
testCase.assertNumElements(figR, 1, sprintf('%s: expected one figure', what));
n = s; n.rel.family = 'gaussian';
figT = LS27FigureFixture.subjectPlot(n, stat);
testCase.assertNumElements(figT, 1, sprintf('%s: expected one twin', what));
drawnow;
Rt = psyrat_gamma_twofacet_restriction();
note = LS27FigureFixture.disclosure(figR);
testCase.assertNumElements(note, 1, sprintf('%s: the disclosure is missing', what));
testCase.assertEmpty(LS27FigureFixture.disclosure(figT), sprintf('%s: the twin must carry no note', what));
testCase.verifyEqual(LS27FigureFixture.textOf(note), LS27FigureFixture.expectedText(), ...
    sprintf('%s: disclosure text unchanged', what));
testCase.verifyEqual(figR.UserData.design_maturity, struct('label', Rt.label, ...
    'analysis', s.rel.analysis, 'family', 'gamma', 'text', Rt.figure, ...
    'source', 'psyrat_gamma_twofacet_restriction'), sprintf('%s: UserData record unchanged', what));
testCase.verifyTrue(isequaln(LS27FigureFixture.signature(figR), LS27FigureFixture.signature(figT)), ...
    sprintf('%s: plotted content (data, titles, labels, limits) unchanged', what));
close(figT);
localVerifyThroughEvent(testCase, figR, what);
close(figR);
end

function localVerifyThroughEvent(testCase, fig, what)
%Settled snapshot; one +1 px request and one restore request, each awaited
%(arrive and hold) before the next step; second snapshot; compare.
tol = TestG125RestrictedLaterResize.Tol;
drawnow;
set(fig, 'Units', 'pixels');
fp = localAwait(testCase, fig, [], what, 'built size');
G0 = localSnapshot(fig);
set(fig, 'Position', fp + [0 0 0 1]);
localAwait(testCase, fig, fp + [0 0 0 1], what, '+1 px');
set(fig, 'Position', fp);
localAwait(testCase, fig, fp, what, 'restore');
G1 = localSnapshot(fig);
testCase.verifyEqual(G1.fig, G0.fig, 'AbsTol', tol, sprintf('%s: window size restored', what));
testCase.verifyEqual(size(G1.axes), size(G0.axes), sprintf('%s: axes count unchanged', what));
if isequal(size(G1.axes), size(G0.axes))
    testCase.verifyEqual(G1.axes, G0.axes, 'AbsTol', tol, sprintf( ...
        '%s: axes boxes must survive a later size event (before %s, after %s)', ...
        what, mat2str(G0.axes, 6), mat2str(G1.axes, 6)));
    testCase.verifyEqual(G1.titleTop, G0.titleTop, 'AbsTol', tol, ...
        sprintf('%s: title boxes must survive a later size event', what));
end
if ~isnan(G0.noteBottom)
    for G = {G0, G1}
        g = G{1};
        testCase.verifyGreaterThanOrEqual(g.noteBottom - max([g.titleTop; g.xlabelTop]), ...
            LS27FigureFixture.CLEAR_PX, sprintf('%s: note clearance %.3f px', what, ...
            g.noteBottom - max([g.titleTop; g.xlabelTop])));
    end
end
end

function p = localAwait(testCase, fig, target, what, step)
%Read only (drawnow, pause, read) until Position equals TARGET and stays so for
%AwaitHold s, within AwaitDeadline s. An empty TARGET waits for the current size
%to stop changing. Never re-requests a size. Returns the last read.
poll = TestG125RestrictedLaterResize.AwaitPoll;
deadline = TestG125RestrictedLaterResize.AwaitDeadline;
holdS = TestG125RestrictedLaterResize.AwaitHold;
tol = TestG125RestrictedLaterResize.Tol;
t0 = tic; drawnow;
p = get(fig, 'Position'); tEq = 0;
if ~isempty(target) && any(abs(p - target) > tol); tEq = NaN; end
while toc(t0) < deadline
    pause(poll); drawnow;
    q = get(fig, 'Position');
    if isempty(target)
        if any(abs(q - p) > 1e-9); tEq = toc(t0); end
    elseif all(abs(q - target) <= tol)
        if isnan(tEq); tEq = toc(t0); end
    else
        tEq = NaN;
    end
    p = q;
    if ~isnan(tEq) && toc(t0) - tEq >= holdS; return; end
end
testCase.assertFail(sprintf(['%s: HARNESS: the %s did not arrive and hold within %g s ' ...
    '(last %s, target %s)'], what, step, deadline, mat2str(p), mat2str(target)));
end

function G = localSnapshot(fig)
axs = findobj(fig, 'Type', 'axes');
P = cell2mat(arrayfun(@(a) getpixelposition(a), axs, 'UniformOutput', false));
[~, o] = sortrows([-round(P(:, 2)), round(P(:, 1))]);
axs = axs(o);
G.axes = P(o, :);
G.titleTop = arrayfun(@(a) localTop(a, a.Title), axs);
G.xlabelTop = arrayfun(@(a) localTop(a, a.XLabel), axs);
fp = getpixelposition(fig);
G.fig = fp(3:4);
G.noteBottom = NaN;
note = LS27FigureFixture.disclosure(fig);
if numel(note) == 1
    u = get(note, 'Units'); set(note, 'Units', 'pixels');
    np = get(note, 'Position'); set(note, 'Units', u);
    G.noteBottom = np(2);
end
end

function y = localTop(ax, h)
%An axes text object's box top in figure pixels (Extent measured from the axes'
%lower-left corner, the TestDodHeatmapMask rule).
au = ax.Units; ax.Units = 'pixels';
hu = h.Units; h.Units = 'pixels';
e = h.Extent; p = ax.Position;
h.Units = hu; ax.Units = au;
y = p(2) + e(2) + e(4);
end

function localRemoveDir(d)
if any(strcmp(strsplit(path, pathsep), d)); rmpath(d); end
if isfolder(d); rmdir(d, 's'); end
end
