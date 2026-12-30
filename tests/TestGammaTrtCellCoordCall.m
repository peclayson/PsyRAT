classdef TestGammaTrtCellCoordCall < PsyRATTestBase
    % What analyses 10, 15, 16 and 18 hand on for a fit of the Gamma family: the program,
    % the sampler settings, and the list of names that the convergence check reads. The
    % sampler settings of analyses 15 and 16 are tested in
    % TestGammaDynamicTwoFacetPartialCentering.
    %
    % TestGammaTrtCellCoordStage tests the stage by itself. It would still pass if a call
    % site skipped the stage, started the chains at another radius, or named another
    % convergence list. The call sites are reached here in two ways. Neither needs CmdStan
    % or a data file:
    %   - PSYRAT_EMIT_MODEL_FILE stops a real run of psyrat_computevarcomp on a small
    %     made-up table after the program has been written (as in TestTrtFewOccasionNotice);
    %   - the lines around the sampler call and around the stored result are copied at run
    %     time from psyrat_computevarcomp.m into a temporary function, in which stand-ins
    %     replace the functions that those lines call.
    %
    % Copyright (C) 2026 Peter E. Clayson
    % SPDX-License-Identifier: GPL-3.0-or-later

    properties (TestParameter)
        Design = struct( ...
            'logshape',       struct('golden','ic_gamma_diff_trt',             'args',{{'diffwpcov',1,'diffrescor',1,'gammascale',1}}), ...
            'locationscale',  struct('golden','ic_gamma_ls_diff_trt',          'args',{{'diffwpcov',1,'diffrescor',1,'gammascale',2}}), ...
            'participant',    struct('golden','ic_gamma_diff_trt_copula',      'args',{{'diffwpcov',2,'diffrescor',2,'dispersion',1,'gammascale',1}}), ...
            'event',          struct('golden','ic_gamma_diff_trt_copula_fixnu','args',{{'diffwpcov',2,'diffrescor',2,'dispersion',2,'gammascale',1}}), ...
            'moderated',      struct('golden','gamma18_shared_shape',          'args',{{'diffwpcov',2,'diffrescor',2,'dynrel',2}}), ...
            'analysis15',     struct('golden','dynrel_gamma_ls_diff_trt_onefacet',      'args',{{'diffwpcov',1,'diffrescor',1,'dynrel',2}}), ...
            'analysis16',     struct('golden','dynrel_gamma_ls_diff_sserr_trt_onefacet','args',{{'diffwpcov',1,'diffrescor',1,'dynrel',2,'sserrvar',2}}));
        Threaded = {false, true};
    end

    methods (Test)
        function testARunFitsTheGoldenProgram(testCase, Design, Threaded)
            % Apart from the prior centers, which are taken from the scores unless they are
            % set, the program text does not depend on the scores or on the number of levels.
            centers = struct('mu_center', log(5.5), 'sigma_center', log(5.5)+0.5*log(2/18));
            args = [Design.args, {'withinchain', 1+Threaded, 'priors', struct('gamma', centers)}];
            text = localEmit(testCase, args, contains(Design.golden,{'gamma18','dynrel'}));
            name = Design.golden; if Threaded, name = [name '__threaded']; end
            golden = fileread(fullfile(testCase.projectRoot(),'tests','golden','stan',[name '.stan']));
            testCase.verifyEqual(strtrim(text), strtrim(golden));
        end

        function testSamplerSettings(testCase)
            % The maps of the cell coordinates are centered on the data, so the chains start
            % within 0.1 of their origin. Gaussian fits keep CmdStan's default start and depth.
            ten = localSamplerCall(testCase, '%Gamma fits start within 0.1 of the origin of the cell coordinates, which');
            unpaired = ten(struct('family','gamma','diffrescor',1,'gamma18',false));
            testCase.verifyEqual(unpaired.init, 0.1);
            testCase.verifyEqual(unpaired.control, struct('delta',0.99));
            paired = ten(struct('family','gamma','diffrescor',2,'gamma18',false));
            testCase.verifyEqual(paired.init, 0.1);
            testCase.verifyEqual(paired.control, struct('delta',0.95,'max_treedepth',12));
            for rescor = 1:2
                gaussian = ten(struct('family','gaussian','diffrescor',rescor,'gamma18',false));
                testCase.verifyFalse(isfield(gaussian,'init'));
                testCase.verifyEqual(gaussian.control, struct('delta',0.90));
            end
            eighteen = localSamplerCall(testCase, 'initArgs = {''init'',0.1}; %near the origin of the cell coordinates, as in case 10');
            moderated = eighteen(struct('family','gamma','diffrescor',2,'gamma18',true));
            testCase.verifyEqual(moderated.init, 0.1);
            testCase.verifyEqual(moderated.control, struct('delta',0.92,'max_treedepth',12));
            gaussian = eighteen(struct('family','gaussian','diffrescor',2,'gamma18',false));
            testCase.verifyFalse(isfield(gaussian,'init'));
            testCase.verifyEqual(gaussian.control, struct('delta',0.90));
        end

        function testConvergenceListOfThePairedAndTheModeratedDesign(testCase)
            % TestConvPrefixCoverage compares the lists 39 and 118 with the programs. Here:
            % these are the lists that the fits are stored with. (Lists 33 and 51 of the
            % unpaired design: TestGammaDiffTrtExtractorCrossCovs.)
            lines = localSource(testCase);
            mark = localOnly(testCase, lines, 'gout = psyrat_gamma_extract_diff_trt_copula_fixnu(fit, seed);');
            first = find(strcmp(lines(1:mark),'            if strcmp(REL.family,''gamma'')'),1,'last');
            last = mark + find(strcmp(lines(mark+1:end),'            else'),1);
            store = localHarness(testCase, [ ...
                {'function code = NAME(dispersion)'; 'REL.family = ''gamma''; diffrescor = 2; gammascale = 1; seed = 1; fit = [];'; ...
                 'for f = {''b'',''b_sigma'',''rescor'',''err_varcov'',''id_varcov'',''trl_varcov'',''occ_varcov'',''tid_varcov'',''oid_varcov'',''to_varcov''}'; ...
                 '    REL.out.(f{1}) = {};'; 'end'; 'REL.out.conv.data = {};'}; lines(first:last-1); ...
                {'            end'; 'code = REL.out.conv.data{1};'; 'end'; ...
                 'function out = psyrat_gamma_extract_diff_trt_copula(~,~), out = stand_in(); end'; ...
                 'function out = psyrat_gamma_extract_diff_trt_copula_fixnu(~,~), out = stand_in(); end'; ...
                 'function code = psyrat_storeconv(~,code), end'; 'function out = stand_in()'; ...
                 'out = struct(''gamma_disp'',1,''b'',1,''b_sigma'',1,''rescor'',1,''err_varcov'',1,''id_varcov'',1,''trl_varcov'',1, ...'; ...
                 '    ''occ_varcov'',1,''tid_varcov'',1,''oid_varcov'',1,''to_varcov'',1);'; 'end'}]);
            testCase.verifyEqual([store(1) store(2)], [39 39]);

            mark = localOnly(testCase, lines, 'diagCode = 118;');
            first = find(strcmp(lines(1:mark),'            if gamma18'),1,'last');
            last = mark + find(strcmp(lines(mark+1:end),'            end'),1);
            choose = localHarness(testCase, [ ...
                {'function out = NAME(gamma18)'; 'priors = []; threading.enabled = false;'}; lines(first:last); ...
                {'out = {diagCode, stan_in};'; 'end'; ...
                 'function s = psyrat_build_stan_diff_trt_copula_fixnu_chisq(varargin), s = ''Gamma''; end'; ...
                 'function s = psyrat_build_stan_diffdynrel_trt_rescor(varargin), s = ''Gaussian''; end'; ...
                 'function s = psyrat_gamma_trt_cellcoord(s), s = [''stage of '' s]; end'}]);
            testCase.verifyEqual(choose(true), {118, 'stage of Gamma'});
            testCase.verifyEqual(choose(false), {11, 'Gaussian'});
            % The code chosen above is the one that this analysis stores.
            next = last + find(contains(lines(last+1:end),'psyrat_storeconv(fit,'),1);
            testCase.verifyEqual(strtrim(lines{next}), 'REL.out.conv.data{end+1} = psyrat_storeconv(fit,diagCode);');

            % Analyses 15 and 16 store their fits with the lists 63 and 64, each once and in
            % its own case block.
            for k = [15 63; 16 64]'
                first = find(startsWith(lines,sprintf('    case %d %%',k(1))));
                last = find(startsWith(lines,sprintf('    case %d %%',k(1)+1)));
                testCase.assertNumElements(first, 1); testCase.assertNumElements(last, 1);
                stored = strtrim(lines(first:last));
                stored = stored(contains(stored,'psyrat_storeconv(fit') & contains(stored,{',63)',',64)'}));
                testCase.verifyEqual(stored, {sprintf('REL.out.conv.data{end+1} = psyrat_storeconv(fit,%d);',k(2))});
            end
        end
    end
end

function text = localEmit(testCase, args, moderated)
% Run psyrat_computevarcomp up to the sampler call and return the program it wrote.
file = [tempname '.stan']; folder = tempname; mkdir(folder);
testCase.addTeardown(@() rmdir(folder,'s'));
testCase.addTeardown(@() localDelete(file));
names = {'PSYRAT_EMIT_MODEL_FILE','PSYRAT_FORCE_AVAILABLE_CORES'}; values = {file,'8'};
for k = 1:2
    old = getenv(names{k}); setenv(names{k},values{k});
    testCase.addTeardown(@() setenv(names{k},old));
end
[trial,occasion,person,event] = ndgrid(1:4,1:2,1:12,1:2);
T = table(compose('s%02d',person(:)), 2+0.1*trial(:)+0.3*occasion(:)+0.2*person(:)+event(:), ...
    compose('e%d',event(:)), compose('t%d',occasion(:)), 'VariableNames',{'id','meas','event','time'});
if moderated, T.dim1 = (person(:)-6.5)/6; end
if ~any(strcmp(args(1:2:end),'sserrvar')), args = [args, {'sserrvar',1}]; end
run = @() psyrat_computevarcomp('data',T,'chains',1,'warmup',1,'sampling',1,'seed',12345, ...
    'showgui',0,'verbose',1,'cmdstanoutdir',folder,'diffest',2,'family','gamma',args{:});
id = ''; %#ok<NASGU>
[~,id] = evalc('localIdentifier(run)');
testCase.assertEqual(id, 'PsyRAT:emitModelOnly', 'The run did not reach the sampler call.');
text = fileread(file);
end

function id = localIdentifier(run)
id = '';
try
    run();
catch err
    id = err.identifier;
end
end

function call = localSamplerCall(testCase, anchor)
% The production lines from "stan_control = struct;" to the end of the psyrat_run_stan
% call around the anchor line, as a function of the options that they read. It returns the
% options that the call hands over.
lines = localSource(testCase);
mark = localOnly(testCase, lines, anchor);
first = find(contains(lines(1:mark),'stan_control = struct;'),1,'last');
start = mark + find(strcmp(strtrim(lines(mark+1:end)),'fit = psyrat_run_stan(cmdstan_model_dir,...'),1);
last  = start + find(endsWith(lines(start+1:end),');'),1);
testCase.assertTrue(mark-first < 12 && start-mark < 45 && last-start < 25, ...
    'The sampler call has another shape than this test expects.');
call = localHarness(testCase, [ ...
    {'function out = NAME(o)'; 'REL.family = o.family; diffrescor = o.diffrescor; gamma18 = o.gamma18; initArgs = {};'; ...
     '[cmdstan_model_dir,stan_in,modelname,data,nsampling,nwarmup,nchains,refresh_slow,verbosity,seed,engine,native_key, ...'; ...
     '    bootstrap_reps,hmc_gradient,native_extra] = deal(0);'; 'stan_thread_args = {}; stan_user_ctrl_args = {};'}; ...
    lines(first:last); ...
    {'out = struct();'; 'for k = 1:2:numel(fit)'; ...
     '    if any(strcmp(fit{k},{''control'',''init''})), out.(fit{k}) = fit{k+1}; end'; 'end'; 'end'; ...
     'function given = psyrat_run_stan(~,varargin), given = varargin; end'; ...
     'function s = psyrat_nativespec(varargin), s = 0; end'}]);
end

function handle = localHarness(testCase, lines)
% Write the lines as a function in a temporary folder and return its handle.
folder = tempname; [~,tail] = fileparts(folder); name = matlab.lang.makeValidName(['h' tail]);
mkdir(folder); testCase.addTeardown(@() rmdir(folder,'s'));
writelines(string(strrep(lines,'NAME(',[name '('])), fullfile(folder,[name '.m']));
addpath(folder); testCase.addTeardown(@() rmpath(folder));
handle = str2func(name);
end

function lines = localSource(testCase)
file = fullfile(testCase.projectRoot(),'subroutines','estimation','psyrat_computevarcomp.m');
lines = strsplit(fileread(file),newline)';
end

function at = localOnly(testCase, lines, text)
at = find(strcmp(strtrim(lines),text));
testCase.assertNumElements(at, 1, text);
end

function localDelete(file)
if isfile(file), delete(file); end
end
