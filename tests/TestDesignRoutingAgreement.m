classdef TestDesignRoutingAgreement < PsyRATTestBase
    % The rule that turns a user's settings into an analysis number is written
    % down in five places: the selector in psyrat_computevarcomp, the preflight
    % check, two conditions of the wrapper psyrat_computevarcompwarp, the early
    % gates of the setup screen psyrat_startproc, and the helper
    % psyrat_gamma_difftrt_selected. Two earlier defects (RC-24, G34) came from
    % copies that had drifted apart (G224). The selector, the wrapper, and the
    % helper are compared here with one table, written by hand below, that names
    % the analysis of every design. Preflight and the setup screen are compared
    % with what the selector then does with each combination of five settings
    % (one group, no splits, Gaussian family).
    %
    % The conditions that sit inside long functions are read from the source text
    % and run here. If one is reworded, the search for its text fails; adjust the
    % two marker texts then, not the table. Three things are copied by hand and
    % can go stale: the lists 'nomodel' and 'leftover', and, in localBlocked, the
    % conditions around the gates of the setup screen.

    properties (Constant)
        % dynrel diffest sserrvar diffrescor ssrescor splits time group event -> analysis
        Designs = [ ...
            1 1 1 1 1 1 0 0 0  1
            1 1 1 1 1 1 0 1 0  2
            1 1 1 1 1 1 0 0 1  3
            1 1 1 1 1 1 0 1 1  4
            1 1 1 1 1 1 1 1 1  5
            1 1 2 1 1 1 0 0 0  6
            1 2 1 1 1 1 0 0 1  7
            1 2 1 2 1 1 0 0 1  7
            1 2 2 1 1 1 0 0 1  8
            1 2 2 2 1 1 0 0 1  8
            1 3 1 1 1 1 0 0 1  9
            1 2 1 1 1 1 1 0 1 10
            1 2 1 2 1 1 1 0 1 10
            2 1 1 1 1 1 0 0 0 11
            2 2 1 1 1 1 0 0 1 12
            2 2 2 1 1 1 0 0 1 13
            2 1 1 1 1 1 1 0 0 14
            2 2 1 1 1 1 1 0 1 15
            2 2 2 1 1 1 1 0 1 16
            2 2 1 2 1 1 0 0 1 17
            2 2 1 2 1 1 1 0 1 18
            2 2 2 2 1 1 0 0 1 19
            2 2 2 2 1 1 1 0 1 20
            2 2 2 2 2 1 0 0 1 21
            2 2 2 2 2 1 1 0 1 22
            1 1 1 1 1 3 0 0 0 23
            1 1 1 1 1 3 1 1 1 24
            1 1 2 1 1 1 1 0 0 25
            2 1 2 1 1 1 0 0 0 26
            2 1 2 1 1 1 1 0 0 27
            2 3 2 1 1 1 0 0 1 28
            2 3 2 1 1 1 1 0 1 29
            1 1 1 1 1 2 0 0 0  1
            1 1 1 1 1 2 1 0 0  5]
    end

    methods (Test)
        function testTheSelectorGivesTheTable(testCase)
            testCase.verifyEqual(unique(testCase.Designs(:,end))', 1:29, ...
                'the table must hold every analysis');
            code = localLift('estimation/psyrat_computevarcomp.m', ...
                ['if splits > 1' newline '    if dynrel == 2 ||'], ...
                '%Scope guard for the Gamma / scaled-chi-square family.');
            for k = 1:size(testCase.Designs,1)
                d = localDesign(testCase.Designs(k,:));
                testCase.verifyEqual(localSelect(code,d), d.analysis, localText(d));
            end
        end

        function testPreflightAndSetupScreenAcceptWhatTheEngineAccepts(testCase)
            % Every combination of the five settings that decide between the
            % designs (residual covariance only with two or four events), not
            % only those of the table. The columns of the two lists
            % are dynrel diffest sserrvar diffrescor time.
            %
            % The selector gives these a number although no such model exists: it
            % would drop the visits or the events. Preflight has to refuse them.
            nomodel = [1 2 2 1 1; 1 2 2 2 1; 1 3 1 1 1; 1 3 2 1 0; 1 3 2 1 1; 1 3 2 2 0; 1 3 2 2 1];
            % Preflight leaves the refusal of these to the engine, so the setup
            % screen has to refuse them: four events with residual covariance, and
            % four events with a dimension at the level of the group.
            leftover = [1 3 1 2 0; 2 3 2 2 0; 2 3 2 2 1; 2 3 1 1 0; 2 3 1 2 0];
            selector = localLift('estimation/psyrat_computevarcomp.m', ...
                ['if splits > 1' newline '    if dynrel == 2 ||'], ...
                '%Scope guard for the Gamma / scaled-chi-square family.');
            gates = localSetupGates();
            for dynrel = 1:2
                for diffest = 1:3
                    for sserrvar = 1:2
                        for diffrescor = 1:min(diffest,2)
                            for time = 0:1
                                row = [dynrel diffest sserrvar diffrescor time];
                                d = localDesign([row(1:4) 1 1 time 0 diffest > 1 NaN]);
                                number = localSelect(selector,d);
                                runs = ~isnan(number) && ~(number == 9 && diffrescor == 2) && ...
                                    ~ismember(row,nomodel,'rows');
                                report = psyrat_preflight_validate('datatable',localData(d), ...
                                    'sserrvar',sserrvar,'diffest',diffest,'dynrel',dynrel, ...
                                    'diffwpcov',diffrescor,'diffrescor',diffrescor);
                                testCase.verifyEqual(report.ok, runs || ismember(row,leftover,'rows'), ...
                                    ['preflight: ' localText(d)]);
                                blocked = localBlocked(gates,d);
                                testCase.verifyFalse(runs && blocked, ...
                                    ['the setup screen refuses a design that runs: ' localText(d)]);
                                testCase.verifyTrue(runs || blocked || ~report.ok, ...
                                    ['nothing refuses this before the fit: ' localText(d)]);
                            end
                        end
                    end
                end
            end
        end

        function testTheWrapperKnowsGamma21AndTheOwnCorrelation(testCase)
            isgamma21 = localLift('estimation/psyrat_computevarcompwarp.m', ...
                'gamma21 = strcmp(family,''gamma'')', '%Validate reserved names before');
            clamp = localLift('estimation/psyrat_computevarcompwarp.m', ...
                'if ssrescor == 2 && ~(dynrel == 2', ...
                '%copula residual-dispersion parameterization for the GROUP-LEVEL');
            for k = 1:size(testCase.Designs,1)
                d = localDesign(testCase.Designs(k,:));
                testCase.verifyEqual(localGamma21(isgamma21,d,'gamma'), d.analysis == 21, localText(d));
                testCase.verifyFalse(localGamma21(isgamma21,d,'gaussian'), localText(d));
                % A leftover choice of participants' own correlations stays only
                % where the engine has such a design.
                d.ssrescor = 2;
                testCase.verifyEqual(localClamp(clamp,d), 1 + ismember(d.analysis,19:22), localText(d));
            end
        end

        function testTheHelperFindsAnalyses15And16(testCase)
            for k = 1:size(testCase.Designs,1)
                d = localDesign(testCase.Designs(k,:));
                prefs.proc = struct('family','gamma','dynrel',d.dynrel,'splits',d.splits, ...
                    'diffest',d.diffest,'ssubjrel',d.sserrvar,'diffrescor',d.diffrescor, ...
                    'diffwpcov',d.diffrescor);
                data.proc.data = localData(d);
                [tf,analysis] = psyrat_gamma_difftrt_selected(prefs,data);
                testCase.verifyEqual(tf, any(d.analysis == [15 16]), localText(d));
                if tf; testCase.verifyEqual(analysis, d.analysis, localText(d)); end
                % The engine has no design with split scores and a dimension.
                prefs.proc.splits = 2;
                testCase.verifyFalse(psyrat_gamma_difftrt_selected(prefs,data), localText(d));
            end
        end
    end
end

function text = localLift(file,first,next)
%The source text from FIRST up to, but without, NEXT. Both have to occur once.
source = fileread(fullfile(fileparts(fileparts(mfilename('fullpath'))),'subroutines',file));
a = strfind(source,first); b = strfind(source,next);
assert(isscalar(a) && isscalar(b) && a < b, 'TestDesignRoutingAgreement:marker', ...
    'The text of the rule moved or was reworded in %s. Adjust the marker texts of this test.', file);
text = source(a:b-1);
end

function d = localDesign(row)
names = {'dynrel','diffest','sserrvar','diffrescor','ssrescor','splits','time','group','event','analysis'};
d = cell2struct(num2cell(row(:)),names,1);
end

function text = localText(d)
text = sprintf(['dynrel %d, diffest %d, sserrvar %d, diffrescor %d, ssrescor %d, ' ...
    'splits %d, time %d, group %d, event %d'], d.dynrel, d.diffest, d.sserrvar, ...
    d.diffrescor, d.ssrescor, d.splits, d.time, d.group, d.event);
end

function analysis = localSelect(code,d)
%Runs the selector's own text. A combination that it refuses gives NaN.
dynrel = d.dynrel; diffest = d.diffest; sserrvar = d.sserrvar; %#ok<NASGU>
diffrescor = d.diffrescor; diffwpcov = d.diffrescor; ssrescor = d.ssrescor; %#ok<NASGU>
splits = d.splits; ntime = 2*d.time; ngroup = 2*d.group; nevent = 2*d.event; %#ok<NASGU>
analysis = NaN;
try
    eval(code);
catch problem
    assert(startsWith(problem.identifier,'varargin:'), problem.message);
    analysis = NaN;
end
end

function tf = localGamma21(code,d,family) %#ok<INUSD>
dynrel = d.dynrel; %#ok<NASGU>
proc = struct('diffest',d.diffest,'ssubjrel',d.sserrvar, ...
    'diffrescor',d.diffrescor,'ssrescor',d.ssrescor); %#ok<NASGU>
psyrat_data.proc.data = localData(d); %#ok<STRNU>
gamma21 = [];
eval(code);
tf = gamma21;
end

function ssrescor = localClamp(code,d)
dynrel = d.dynrel; diffrescor = d.diffrescor; ssrescor = d.ssrescor; %#ok<NASGU>
psyrat_prefs.proc = struct('diffest',d.diffest,'ssubjrel',d.sserrvar); %#ok<STRNU>
eval(code);
end

function code = localSetupGates()
%The four conditions under which the setup screen refuses a combination of
%settings, as statements, without the dialogs that follow them.
file = 'guis/psyrat_startproc.m';
occasion = 'psyrat_prefs.proc.inp.time ~= length(psyrat_data.proc.collist) && ...';
subject = localLift(file, [occasion newline '        psyrat_prefs.proc.ssubjrel == 2'], ...
    [')' newline '    dlg = {''Single-subject error variance estimation is not supported for''']);
difference = localLift(file, [occasion newline '            psyrat_prefs.proc.dynrel ~= 2'], ...
    [newline '        dlg = {''This difference-score configuration is not supported when''']);
code = ['subject = ' subject ';' newline 'difference = ' difference ';' newline ...
    localLift(file, 'dodDynrelOk = isfield(', '        if ~dodDynrelOk') newline ...
    localLift(file, 'dod_diffcov = isfield(', '        if dod_diffcov')];
end

function tf = localBlocked(code,d)
psyrat_data.proc.collist = {'a','(none)'}; %#ok<STRNU>
psyrat_prefs.proc = struct('dynrel',d.dynrel,'diffest',d.diffest,'ssubjrel',d.sserrvar, ...
    'diffwpcov',d.diffrescor,'inp',struct('time',2 - d.time)); %#ok<STRNU>
subject = []; difference = []; dodDynrelOk = []; dod_diffcov = [];
eval(code);
four = d.diffest == 3;
tf = subject || (d.diffest > 1 && difference) || (d.dynrel == 2 && four && ~dodDynrelOk) || ...
    (four && dod_diffcov);
end

function tbl = localData(d)
%Four participants with two rows in every cell of the design.
nevent = max(1,[2 2 4]*((1:3)' == d.diffest)*d.event); ntime = 1 + d.time;
[r,t,e,p] = ndgrid(1:2,1:ntime,1:nevent,1:4);
tbl = table("p" + p(:), 1 + p(:) + r(:)/10 + e(:)/100 + t(:)/1000, 'VariableNames',{'id','meas'});
if d.event; tbl.event = "e" + e(:); end
if d.group; tbl.group = "g" + (1 + mod(p(:),2)); end
if d.time; tbl.time = "t" + t(:); end
end
