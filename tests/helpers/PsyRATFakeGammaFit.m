classdef PsyRATFakeGammaFit < handle
    %PSYRATFAKEGAMMAFIT Test double for the fit-object surface of psyrat_gamma_difftrt_capture.
    %
    % Its fit-object members are exactly the ones the capture function
    % documents as its fit-object surface (F1-F8 in its header):
    %
    %   fit.sim            -> the mcmc store (names, permute_index, user_data)
    %   fit.extract(...)   -> forwarded to the REAL MatlabStan mcmc.extract of
    %                         the same store, with the same name/value
    %                         translation StanFit.extract performs
    %                         (StanFit.m:145-161: 'pars' -> 'names')
    %   fit.output_file    -> cellstr of chain CSV paths
    %   fit.model          -> a struct standing in for the StanModel copy
    %
    % The object also has four public test-control properties (Store, Fail,
    % ConsumeRng, FailMessage) and two private backing values. They are not part of the
    % fit surface and capture never reads them by name; any access capture
    % made outside the surface above would error, be caught by its fail-soft
    % handling, and show up as an unavailable record. A happy-path test that
    % sees every record available therefore also shows that capture stayed
    % inside the documented surface.
    %
    % As in a real StanFit (StanFit.m:137-143 and 158), .sim and .extract use
    % the SAME mcmc object, so the permutation that extract applies is always
    % the one permute_index reports; a test cannot decouple them.
    %
    % The draws live in a REAL bundled mcmc object, populated the way
    % tests/TestMatlabStanExtractBound.m does it (append_helper with synthetic
    % per-chain arrays, which bypasses read_stan_csv and parse_flat_samples),
    % so the permutation relation is exercised against MatlabStan's own
    % extract code.
    %
    % Failure injection: list member names in Fail ('sim', 'extract', 'model',
    % 'output_file') to make them throw. With ConsumeRng true, a failing member
    % first draws from the global random stream, so a test can check that the
    % capture restores the caller's stream even when an inner call errors.

    properties
        Store = []          % real mcmc object holding the per-chain samples
        Fail = {}           % member names that throw when accessed
        ConsumeRng = false  % a failing member draws rand(1,7) before throwing
        FailMessage = ''    % when nonempty, the text of the injected error
    end

    properties (Dependent)
        sim
        model
        output_file
    end

    properties (Access = private)
        ModelValue = []
        OutputFileValue = {}
    end

    methods
        function v = get.sim(self)
            self.maybeFail('sim');
            v = self.Store;
        end

        function v = get.model(self)
            self.maybeFail('model');
            v = self.ModelValue;
        end

        function set.model(self,v)
            self.ModelValue = v;
        end

        function v = get.output_file(self)
            self.maybeFail('output_file');
            v = self.OutputFileValue;
        end

        function set.output_file(self,v)
            self.OutputFileValue = v;
        end

        function out = extract(self,varargin)
            %Same argument handling as StanFit.extract (StanFit.m:151-160),
            %then the real mcmc.extract.
            self.maybeFail('extract');
            p = inputParser;
            p.addParameter('pars',{},@(x) iscell(x) || ischar(x));
            p.addParameter('permuted',true,@islogical);
            p.addParameter('inc_warmup',false,@islogical);
            p.parse(varargin{:});
            out = self.Store.extract('names',p.Results.pars, ...
                'permuted',p.Results.permuted, ...
                'inc_warmup',p.Results.inc_warmup);
        end
    end

    methods (Access = private)
        function maybeFail(self,member)
            if ismember(member,self.Fail)
                if self.ConsumeRng
                    rand(1,7);   %deliberately advance the global stream
                end
                if isempty(self.FailMessage)
                    error('PsyRATFakeGammaFit:injected', ...
                        'Injected failure in fit.%s.',member);
                end
                %'%s' keeps backslashes in a Windows path literal.
                error('PsyRATFakeGammaFit:injected','%s',self.FailMessage);
            end
        end
    end
end
