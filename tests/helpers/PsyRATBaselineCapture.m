classdef PsyRATBaselineCapture
    % Capture and compare seeded CmdStan estimation baselines (W0).
    %
    % Purpose: freeze the current posterior-draw output of each design path so
    % later changes (especially the W3 prior edits) can be shown to change
    % results only where intended. After the seed fix (commit 3a3aecd), seeded
    % CmdStan runs are bit-reproducible on a given machine/CmdStan version, so
    % a re-run at the same config reproduces the baseline exactly.
    %
    % CAVEAT: bit-reproducibility holds within a machine/CmdStan version. These
    % baselines are local regression references, not cross-platform golden
    % values, so they are not asserted in CI.
    %
    % Fixed capture configuration (documented, not production length): 4 chains,
    % 1000 warmup, 1000 sampling, seed 12345. Reproducibility is exact at any
    % length; the W3 prior-change check re-runs at this same config and diffs.
    %
    % Usage:
    %   root = '/path/to/PsyRAT_test';
    %   PsyRATBaselineCapture.capture(root,'ic_base', ...
    %       fullfile(root,'tests','baselines','ic_base.mat'));
    %   rpt = PsyRATBaselineCapture.compare(root,'ic_base', ...
    %       fullfile(root,'tests','baselines','ic_base.mat'));

    properties (Constant)
        Chains = 4;
        Warmup = 1000;
        Sampling = 1000;
        Seed = 12345;
    end

    methods (Static)
        function meta = capture(root, scenarioName, outFile)
            relout = PsyRATBaselineCapture.runScenario(root, scenarioName);
            meta = struct( ...
                'scenario', scenarioName, ...
                'chains', PsyRATBaselineCapture.Chains, ...
                'warmup', PsyRATBaselineCapture.Warmup, ...
                'sampling', PsyRATBaselineCapture.Sampling, ...
                'seed', PsyRATBaselineCapture.Seed, ...
                'psyrat_version', psyrat_defineversion(), ...
                'captured_utc', datestr(now, 'yyyy-mm-ddTHH:MM:SS')); %#ok<TNOW1,DATST>
            baselineDir = fileparts(outFile);
            if ~isempty(baselineDir) && ~isfolder(baselineDir)
                mkdir(baselineDir);
            end
            save(outFile, 'relout', 'meta', '-v7');
            fprintf('Captured baseline %s -> %s\n', scenarioName, outFile);
        end

        function report = compare(root, scenarioName, baselineFile)
            % Re-run the scenario and compare REL.out to the saved baseline
            % with compareResults (see there for what is and is not compared).
            loaded = load(baselineFile, 'relout');
            fresh = PsyRATBaselineCapture.runScenario(root, scenarioName);
            report = PsyRATBaselineCapture.compareResults(loaded.relout, fresh);
            report.scenario = scenarioName;
        end

        function report = compareResults(a, b)
            % Compare two REL.out structures (G221). Visits the fields of BOTH
            % sides, goes into structs, struct arrays and cells, and decides
            % each leaf by class, size and isequaln. Numeric leaves give a
            % largest absolute difference (Inf when a NaN or Inf differs).
            %   .bitIdentical   false on any difference, and when no numeric
            %                   field was compared at all
            %   .ncompared      number of numeric draw fields compared (a cell
            %                   of draws counts once, under its field name)
            %   .fields         largest absolute difference per field
            %   .differences    first 20 differences as text; .ndifferences
            %                   counts them all
            %   .convIdentical  the convergence table (REL.out.conv), compared
            %                   apart because it holds program hashes that
            %                   change with any edit of the Stan text although
            %                   the draws do not; it does not affect bitIdentical
            report = struct('fields', struct(), 'maxAbsDiff', 0, ...
                'bitIdentical', true, 'ncompared', 0, 'ndifferences', 0, ...
                'differences', {{}}, 'convIdentical', true);
            conva = []; convb = [];
            if isstruct(a) && isscalar(a) && isfield(a, 'conv')
                conva = a.conv; a = rmfield(a, 'conv');
            end
            if isstruct(b) && isscalar(b) && isfield(b, 'conv')
                convb = b.conv; b = rmfield(b, 'conv');
            end
            report.convIdentical = isequaln(conva, convb);
            report = PsyRATBaselineCapture.diffValue(a, b, '', '', report);
            report.ncompared = numel(fieldnames(report.fields));
            if report.ncompared == 0
                report = PsyRATBaselineCapture.noteDifference(report, ...
                    'no numeric field was compared');
            end
        end

        function relout = runScenario(root, scenarioName)
            cfg = PsyRATCmdStanIntegrationFactory.scenarios().(scenarioName);
            tbl = PsyRATCmdStanIntegrationFactory.makeScenarioTable(root, cfg);
            outdir = fullfile(root, 'tests', 'integration', 'cmdstan_artifacts');
            if ~isfolder(outdir)
                mkdir(outdir);
            end
            REL = psyrat_computevarcomp( ...
                'data', tbl, ...
                'chains', PsyRATBaselineCapture.Chains, ...
                'warmup', PsyRATBaselineCapture.Warmup, ...
                'sampling', PsyRATBaselineCapture.Sampling, ...
                'seed', PsyRATBaselineCapture.Seed, ...
                'verbose', 1, ...
                'showgui', 1, ...
                'cmdstanoutdir', outdir, ...
                'sserrvar', cfg.sserrvar, ...
                'diffest', cfg.diffest, ...
                'diffwpcov', cfg.diffwpcov, ...
                'diffrescor', cfg.diffrescor);
            relout = REL.out;
        end
    end

    methods (Static, Access = private)
        function report = noteDifference(report, msg)
            report.bitIdentical = false;
            report.ndifferences = report.ndifferences + 1;
            if numel(report.differences) < 20
                report.differences{end+1} = msg;
            end
        end

        function report = diffValue(av, bv, label, where, report)
            % label names the field (cells do not extend it); where adds the
            % cell and struct-array positions for the messages.
            w = where;
            if isempty(w), w = '(top level)'; end
            if ~strcmp(class(av), class(bv)) || ~isequal(size(av), size(bv))
                report = PsyRATBaselineCapture.noteDifference(report, ...
                    [w ': class or size differs']);
                return;
            end
            if isstruct(av)
                names = union(fieldnames(av), fieldnames(bv), 'stable');
                for k = 1:numel(av)
                    ewhere = where;
                    if numel(av) > 1, ewhere = sprintf('%s(%d)', where, k); end
                    for i = 1:numel(names)
                        key = names{i};
                        sub = key; subwhere = key;
                        if ~isempty(label), sub = [label '.' key]; end
                        if ~isempty(ewhere), subwhere = [ewhere '.' key]; end
                        if ~isfield(av, key) || ~isfield(bv, key)
                            report = PsyRATBaselineCapture.noteDifference(report, ...
                                [subwhere ': field on one side only']);
                        else
                            report = PsyRATBaselineCapture.diffValue( ...
                                av(k).(key), bv(k).(key), sub, subwhere, report);
                        end
                    end
                end
            elseif iscell(av)
                for k = 1:numel(av)
                    report = PsyRATBaselineCapture.diffValue(av{k}, bv{k}, ...
                        label, sprintf('%s{%d}', where, k), report);
                end
            elseif isnumeric(av) || islogical(av)
                if isempty(av), return; end
                d = 0;
                if ~isequaln(av, bv)
                    fa = isfinite(av(:)); fb = isfinite(bv(:));
                    both = fa & fb;
                    if any(both)
                        d = max(abs(double(av(both)) - double(bv(both))));
                    end
                    if ~isequal(fa, fb) || ~isequaln(av(~fa), bv(~fb))
                        d = Inf;          % a NaN or Inf on one side only, or Inf vs -Inf
                    end
                end
                key = matlab.lang.makeValidName(label);
                old = 0;
                if isfield(report.fields, key), old = report.fields.(key); end
                report.fields.(key) = max(old, d);
                report.maxAbsDiff = max(report.maxAbsDiff, d);
                if d > 0
                    report = PsyRATBaselineCapture.noteDifference(report, ...
                        sprintf('%s: largest difference %g', w, d));
                end
            elseif ~isequaln(av, bv)
                report = PsyRATBaselineCapture.noteDifference(report, [w ': value differs']);
            end
        end
    end
end
