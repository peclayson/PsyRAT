classdef TestGammaDynamicTwoFacetPartialCentering < PsyRATTestBase
    %New-only coordinate wiring and sampler defaults; no CmdStan fit.
    methods (Test)
        function actualFacetIndicesDriveFixedInformation(t)
            [code,d]=localEmit(localData(),1);
            %Trial totals: information of the levels in their zero-sum coordinates.
            %Trial-by-occasion grid: information of its doubly centered coordinates.
            %Person-by-occasion cells: the cell counts times a precision per score that
            %is taken from the scores. The occasion totals are carried by the cells.
            t.verifySubstring(code,'cr_trl = facet_information(TRL,ev1,ev2,NTRL);');
            t.verifySubstring(code,'cr_to = append_col(grid_information(count_ot1),grid_information(count_ot2));');
            t.verifySubstring(code,'matrix[NSUB,NOCC] info_po1 = diag_pre_multiply(info_score[,1],count_po1);');
            t.verifySubstring(code,'matrix[NSUB,NOCC] info_po2 = diag_pre_multiply(info_score[,2],count_po2);');
            t.verifySubstring(code,'matrix<multiplier=17.3>[NTRL-1,2] w_trl;');
            t.verifySubstring(code,'matrix<multiplier=17.3>[NTID,2] w_tid;');
            t.verifySubstring(code,'matrix<multiplier=17.3>[N_OT_GRID,2] w_to;');
            for gone={'cr_occ','cr_oid','w_occ','w_oid'}
                t.verifyFalse(contains(code,gone{1}));
            end
            for name={'cr_trl','cr_to','info_po1','info_po2','info_score','count_po1','PO_cell'}
                t.verifyFalse(isfield(d,name{1})); %no added input API
            end
            t.verifyEqual(d.NOCC,2); %sole occasion coordinate is exercised
            t.verifyGreaterThan(d.NTRL,max(d.TRL(d.meas2==1)));
            t.verifySubstring(code,'first_total = sum(counts[1:(N-1),e]);');
            t.verifySubstring(code,'square(a)*(first_total-counts[i,e]) + counts[N,e]/N');
            t.verifySubstring(code,'information[i,e] = 11*');
            t.verifySubstring(code,'Facet information constants must be finite and nonnegative');
        end
        function directWhiteningKeepsOnlyNeededOutputCarriers(t)
            [code,~]=localEmit(localData(),2);
            t.verifySubstring(code,'real scale = max(sd);');
            t.verifySubstring(code,'real z2 = (-w1*rho*(u*a2*ell/root_K+v)');
            t.verifyFalse(contains(code,'/ell'));
            t.verifyFalse(contains(code,'sqrt(a1)'));t.verifyFalse(contains(code,'sqrt(a2)'));
            t.verifySubstring(code,'matrix L, data matrix information, data matrix pull)');
            %The effects and their density use the same moved coordinates.
            t.verifySubstring(code,'real w1 = w[i,1]+s11*pull[i,1]+s12*pull[i,2];');
            t.verifySubstring(code,'real w2 = w[i,2]+s12*pull[i,1]+s22*pull[i,2];');
            t.verifySubstring(code,'mapped[i,1] = w1*s11+w2*s12;');
            t.verifySubstring(code,'mapped[i,2] = w1*s12+w2*s22;');
            t.verifySubstring(code,'mapped[i,3] = -0.5*(square(z1)+square(z2)+log(K))-log(2*pi());');
            t.verifyEqual(numel(strfind(code,'coordinate_log_density += sum(mapped_trl[,3])+sum(mapped_to[,3]);')),1);
            t.verifyEqual(numel(strfind(code,'target += coordinate_log_density;')),1);
            t.verifySubstring(code,'    r_occ += zero_sum(contrast);');
            t.verifyFalse(contains(code,'ljac_occ'));
        end
        function gammaDefaultsMatchQualificationWithoutChangingIterations(t)
            for ss=[1 2]
                args=localCapture(t,localData(),ss,{});
                ctrl=localGet(args,'control');
                t.verifyEqual(ctrl.delta,.95);t.verifyEqual(ctrl.max_treedepth,12);
                t.verifyEqual(localGet(args,'init'),.1);
                t.verifyEqual(localGet(args,'chains'),2);
                t.verifyEqual(localGet(args,'iter'),7);
                t.verifyEqual(localGet(args,'warmup'),3);
                t.verifyEmpty(localGet(args,'threads_per_chain'));
            end
        end
        function explicitSamplerOverridesRemainEffective(t)
            for ss=[1 2]
                args=localCapture(t,localData(),ss,{'adapt_delta',.975,'max_treedepth',13});
                ctrl=localGet(args,'control');
                t.verifyEqual(ctrl.delta,.95); %MatlabStan applies later adapt_delta
                t.verifyEqual(ctrl.adapt_delta,.975);t.verifyEqual(ctrl.max_treedepth,13);
                t.verifyEqual(localGet(args,'init'),.1);
                t.verifyEmpty(localGet(args,'adapt_delta'));
                t.verifyEmpty(localGet(args,'max_treedepth'));
                t.verifyEqual(fieldnames(ctrl),{'delta';'max_treedepth';'adapt_delta'});
            end
        end
        function legacyOneFacetAndGaussianDefaultsStayUnchanged(t)
            one=removevars(localData(),'time');
            args=localCapture(t,one,1,{});ctrl=localGet(args,'control');
            t.verifyEqual(ctrl.delta,.9);t.verifyFalse(isfield(ctrl,'max_treedepth'));
            t.verifyEmpty(localGet(args,'init'));
            args=localCapture(t,localData(),1,{'family','gaussian'});ctrl=localGet(args,'control');
            t.verifyEqual(ctrl.delta,.9);t.verifyFalse(isfield(ctrl,'max_treedepth'));
            t.verifyEmpty(localGet(args,'init'));
        end
    end
end
function [code,d]=localEmit(data,ss)
folder=tempname;mkdir(folder);old=getenv('PSYRAT_EMIT_MODEL_FILE');oldData=getenv('PSYRAT_EMIT_DATA_FILE');
cleanup=onCleanup(@()localEmitCleanup(folder,old,oldData)); %#ok<NASGU>
file=fullfile(folder,'model.stan');datafile=fullfile(folder,'data.mat');
setenv('PSYRAT_EMIT_MODEL_FILE',file);setenv('PSYRAT_EMIT_DATA_FILE',datafile);
args=localArgs(data,ss,folder,{});
try,evalc('psyrat_computevarcomp(args{:});');error('Stage5:unexpectedFit','Expected model capture.');
catch err,if ~strcmp(err.identifier,'PsyRAT:emitModelOnly'),rethrow(err);end,end
code=fileread(file);x=load(datafile,'stan_data');d=x.stan_data;
end
function args=localCapture(t,data,ss,extra)
% Capture the folded arguments with the model-emission stop before dispatch.
folder=t.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
modelFile=fullfile(folder,'model.stan');
argsFile=fullfile(folder,'args.mat');
names={'PSYRAT_EMIT_MODEL_FILE','PSYRAT_EMIT_DATA_FILE', ...
    'PSYRAT_EMIT_NATIVE_FILE','PSYRAT_EMIT_ARGS_FILE'};
previous=cellfun(@getenv,names,'UniformOutput',false);
restore=onCleanup(@()localRestoreCaptureEnv(names,previous)); %#ok<NASGU>
setenv('PSYRAT_EMIT_DATA_FILE','');
setenv('PSYRAT_EMIT_NATIVE_FILE','');
setenv('PSYRAT_EMIT_ARGS_FILE',argsFile);
setenv('PSYRAT_EMIT_MODEL_FILE',modelFile);

runargs=localArgs(data,ss,folder,extra);
t.assertError(@()psyrat_computevarcomp(runargs{:}),'PsyRAT:emitModelOnly');
t.assertTrue(isfile(modelFile));
t.assertTrue(isfile(argsFile));
captured=load(argsFile,'sampler_args');
args=captured.sampler_args;
end
function args=localArgs(data,ss,folder,extra)
family='gamma';
ix=find(strcmp(extra,'family'),1);if ~isempty(ix),family=extra{ix+1};extra(ix:ix+1)=[];end
args={'data',data,'family',family,'gammascale',2,'dynrel',2,'diffest',2,'sserrvar',ss, ...
    'chains',2,'warmup',3,'sampling',7,'seed',64127,'showgui',0,'verbose',1, ...
    'engine',1,'withinchain',1,'cmdstanoutdir',folder,extra{:}};
if ~strcmp(family,'gamma'),k=find(strcmp(args(1:2:end),'gammascale'))*2-1;args(k:k+1)=[];end
end
function value=localGet(args,key)
ix=find(strcmp(args(1:2:end),key),1);value=[];if ~isempty(ix),value=args{2*ix};end
end
function localRestoreCaptureEnv(names,previous)
for k=1:numel(names)
    setenv(names{k},previous{k});
end
end
function localEmitCleanup(folder,old,oldData)
setenv('PSYRAT_EMIT_MODEL_FILE',old);setenv('PSYRAT_EMIT_DATA_FILE',oldData);
if isfolder(folder),rmdir(folder,'s');end
end
function data=localData()
id=[];event={};time={};meas=[];dim1=[];
for p=1:8,for o=1:2,for e=1:2,for tr=1:(11-2*e)
 id(end+1,1)=p;event{end+1,1}=sprintf('E%d',e);time{end+1,1}=sprintf('O%d',o); %#ok<AGROW>
 meas(end+1,1)=exp(.1*p+.05*o+.02*tr+.15*e);dim1(end+1,1)=p; %#ok<AGROW>
end,end,end,end
data=table(id,event,time,meas,dim1);
end
