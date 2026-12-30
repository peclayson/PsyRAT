classdef PsyRATFakeStanFit
    %PSYRATFAKESTANFIT Minimal stand-in for a MatlabStan StanFit in offline tests.
    %
    % It supports one call form, fit.extract('pars', name), which returns a
    % struct whose single field <name> holds the preset draws. That is the only
    % form the gamma extractors in psyrat_computevarcomp use, so a test can run
    % an extractor's production text without CmdStan.
    %
    % A request for a parameter that was not preset is an error, not a default.
    % A test therefore cannot pass because the extractor silently read a value
    % the test never supplied.

    properties (SetAccess = private)
        Pars struct = struct()   % parameter name -> preset draws
    end

    methods
        function obj = PsyRATFakeStanFit(pars)
            obj.Pars = pars;
        end

        function s = extract(obj, kind, name)
            if ~strcmp(kind, 'pars')
                error('PsyRATFakeStanFit:unsupported', ...
                    'Only extract(''pars'', name) is supported, not ''%s''.', kind);
            end
            if ~isfield(obj.Pars, name)
                error('PsyRATFakeStanFit:unknownPar', ...
                    'Parameter ''%s'' was requested but not preset.', name);
            end
            s = struct(name, obj.Pars.(name));
        end
    end
end
