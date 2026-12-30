classdef TestGammaDynamicTwoFacetDesignGuards < PsyRATTestBase
    %Necessary design checks, verified against actual input emission and
    %independent explicit pair-incidence matrices. No sampling is performed.
    properties (TestParameter)
        SubjectLevel={1,2};
        InvalidDesign={'collinear','interaction_alias','one_occasion_group', ...
            'one_trial_event_two','each_person_one_occasion','constant_group', ...
            'serialization_rank_loss'};
        ValidDesign={'one_dimension','two_dimensions','incomplete_crossing','high_correlation'};
        RoundtripCase={'high_correlation','serialization_rank_loss'};
    end
    methods (Test)
        function testInvalidDesignStopsBeforeAnyEmission(t,SubjectLevel,InvalidDesign)
            [tbl,expected]=localData(InvalidDesign);
            [model,datafile,clean]=localHook(); %#ok<ASGLU>
            args=localArgs(tbl,SubjectLevel,'gamma');
            t.verifyError(@()psyrat_computevarcomp(args{:}),expected);
            t.verifyFalse(isfile(model),'Invalid design reached the model emitter.');
            t.verifyFalse(isfile(datafile),'Invalid design reached the Stan data emitter.');
        end
        function testInvalidSecondGroupStopsBeforeFirstFit(t,SubjectLevel)
            [a,~]=localData('one_dimension');a.group=repmat({'A'},height(a),1);
            b=a(strcmp(a.time,'O1'),:);b.group=repmat({'B'},height(b),1);b.id=b.id+8;b.dim1=b.dim1+8;
            [model,datafile,clean]=localHook(); %#ok<ASGLU>
            args=localArgs([a;b],SubjectLevel,'gamma');
            t.verifyError(@()psyrat_computevarcomp(args{:}),'preflight:singleOccasionLevel');
            t.verifyFalse(isfile(model),'Group A started before invalid group B was checked.');
            t.verifyFalse(isfile(datafile));
        end
        function testTheDesignCheckItselfRefusesOneOccasion(t)
            %The general check of the data refuses such a group first (G212).
            [tbl,~]=localData('one_dimension');d=localEmit(t,tbl,1,'gamma');
            [prepared,ndim]=localPrepared(d);prepared=prepared(prepared.occ2==1,:);
            t.verifyError(@()psyrat_gamma_difftrt_design_check(prepared,ndim,{'A','B'}), ...
                'varargin:gammaDiffTrtOccasions');
        end
        function testTheDesignCheckItselfRefusesOneOccasionPerPerson(t)
            %The general check of the data refuses such data first (G212).
            [tbl,~]=localData('one_dimension');d=localEmit(t,tbl,1,'gamma');
            [prepared,ndim]=localPrepared(d);
            prepared=prepared((prepared.id2<=4)==(prepared.occ2==1),:);
            t.verifyError(@()psyrat_gamma_difftrt_design_check(prepared,ndim,{'A','B'}), ...
                'varargin:gammaDiffTrtFacetAlias');
        end
        function testValidDesignKeepsModelEmission(t,SubjectLevel,ValidDesign)
            [tbl,~]=localData(ValidDesign);
            d=localEmit(t,tbl,SubjectLevel,'gamma');
            t.verifyEqual(d.NSUB,8);t.verifyEqual(d.NOCC,2);
            if strcmp(ValidDesign,'high_correlation')
                c=corrcoef(tbl.dim1,tbl.dim2);t.verifyGreaterThan(c(1,2),.999999);
            end
        end
        function testLegacyGaussianAliasedInputRemainsUnchanged(t,SubjectLevel)
            [tbl,~]=localData('collinear');
            d=localEmit(t,tbl,SubjectLevel,'gaussian');
            t.verifyEqual(d.KDIM,6);
            D=[double(d.X),reshape(d.Xdim_vec,d.NOBS,d.KDIM)];
            t.verifyLessThan(rank(D),size(D,2));
        end
        function testContingencyCountsMatchExplicitObservationPairs(t,ValidDesign)
            [tbl,~]=localData(ValidDesign);d=localEmit(t,tbl,1,'gamma');
            [prepared,ndim]=localPrepared(d);
            info=psyrat_gamma_difftrt_design_check(prepared,ndim,{'A','B'});
            [counts,ranks]=localPairWitness(d);
            t.verifyEqual(info.pattern_counts,counts,'AbsTol',0);
            t.verifyEqual(info.kernel_ranks,ranks);
            t.verifyEqual(ranks,[6 6 6]);
        end
        function testFixedRankUsesActualRDumpPrecision(t,RoundtripCase)
            %The legacy emitter supplies the identical predictor construction
            %even when the new Gamma preflight deliberately refuses the input.
            [tbl,~]=localData(RoundtripCase);d=localEmit(t,tbl,1,'gaussian');
            original=reshape(d.Xdim_vec,d.NOBS,d.KDIM);
            root=t.projectRoot();addpath(fullfile(root,'bundled_dependents','MatlabStan-2.15.1.0'));
            dump=[tempname '.R'];clean=onCleanup(@()localDelete(dump)); %#ok<NASGU>
            mstan.rdump(dump,struct('Xdim_vec',d.Xdim_vec));
            body=fileread(dump);token=regexp(body,'c\(([^)]*)\)','tokens','once');
            emitted=reshape(sscanf(strrep(token{1},',',' '),'%f'),size(original));
            [prepared,ndim]=localPrepared(d);
            if strcmp(RoundtripCase,'serialization_rank_loss')
                t.verifyEqual(rank([double(d.X),original]),8);
                t.verifyLessThan(rank([double(d.X),emitted]),8);
                t.verifyError(@()psyrat_gamma_difftrt_design_check(prepared,ndim,{'A','B'}), ...
                    'varargin:gammaDiffTrtDesignRank');
            else
                t.verifyEqual(rank([double(d.X),emitted]),8);
                info=psyrat_gamma_difftrt_design_check(prepared,ndim,{'A','B'});
                t.verifyEqual(info.original_rank,4);t.verifyEqual(info.emitted_rank,4);
            end
        end
        function testExactSevenRowKernelCircuit(t)
            %All six-row minors are ±1. This integer witness verifies that
            %every subset of at most six nonzero pattern rows is independent.
            supports=[1 2 4 3 5 6];M=double(bitand((1:7)',supports)==supports);
            t.verifyEqual(M(7,:),M(3,:)+M(5,:)+M(6,:)-M(1,:)-M(2,:)-M(4,:));
            for omitted=1:7
                t.verifyEqual(abs(det(M(setdiff(1:7,omitted),:))),1,'AbsTol',1e-14);
            end
        end
    end
end
function args=localArgs(tbl,ss,family)
args={'data',tbl,'family',family,'dynrel',2,'diffest',2,'sserrvar',ss, ...
    'chains',1,'warmup',1,'sampling',1,'seed',20261113,'showgui',0,'verbose',1};
end
function d=localEmit(t,tbl,ss,family)
[model,datafile,clean]=localHook(); %#ok<ASGLU>
args=localArgs(tbl,ss,family);
t.assertError(@()psyrat_computevarcomp(args{:}),'PsyRAT:emitModelOnly');
t.assertTrue(isfile(model));t.assertTrue(isfile(datafile));s=load(datafile,'stan_data');d=s.stan_data;
end
function [model,datafile,clean]=localHook()
model=[tempname '.stan'];datafile=[tempname '.mat'];old=getenv('PSYRAT_EMIT_MODEL_FILE');oldData=getenv('PSYRAT_EMIT_DATA_FILE');
setenv('PSYRAT_EMIT_MODEL_FILE',model);setenv('PSYRAT_EMIT_DATA_FILE',datafile);
clean=onCleanup(@()localCleanHook(model,datafile,old,oldData));
end
function localCleanHook(model,datafile,old,oldData)
setenv('PSYRAT_EMIT_MODEL_FILE',old);setenv('PSYRAT_EMIT_DATA_FILE',oldData);localDelete(model);localDelete(datafile);
end
function localDelete(p)
if isfile(p),delete(p);end
end
function [tbl,ndim]=localPrepared(d)
x=reshape(d.Xdim_vec,d.NOBS,d.KDIM);event=repmat({'A'},d.NOBS,1);event(d.X(:,2)==1)={'B'};
tbl=table(d.ID,d.OCC,d.TRL,event,x(:,1)+x(:,2), ...
    'VariableNames',{'id2','occ2','trl2','event','Dim1_z'});
ndim=1;
if d.KDIM==6,ndim=2;tbl.Dim2_z=x(:,3)+x(:,4);end
end
function [counts,ranks]=localPairWitness(d)
a=find(d.X(:,1));b=find(d.X(:,2));pairs={a,a;b,b;a,b};counts=zeros(3,8);ranks=zeros(1,3);supports=uint8([1 2 4 3 5 6]);
for k=1:3
    i=pairs{k,1};j=pairs{k,2};
    mask=uint8(d.ID(i)==d.ID(j)')+2*uint8(d.OCC(i)==d.OCC(j)')+4*uint8(d.TRL(i)==d.TRL(j)');
    counts(k,:)=histcounts(double(mask(:)),-.5:1:7.5);
    patterns=uint8(find(counts(k,:)>0)-1)';M=double(bitand(patterns,supports)==supports);
    ranks(k)=rank(M);
end
end
function [tbl,expected]=localData(name)
id=[];event={};time={};meas=[];dim1=[];
for p=1:8
    for o=1:2
        for e=1:2
            for k=1:(5+2*e)
                id(end+1,1)=p;event{end+1,1}=char('A'+e-1);time{end+1,1}=sprintf('O%d',o);meas(end+1,1)=exp(.1*p+.05*o+.03*k+.2*e);dim1(end+1,1)=p; %#ok<AGROW>
            end
        end
    end
end
tbl=table(id,event,time,meas,dim1);expected='';
switch name
    case 'one_dimension'
    case 'two_dimensions',tbl.dim2=cos(tbl.id);
    case 'high_correlation',tbl.dim2=tbl.dim1+1e-3*cos(tbl.id);
    case 'serialization_rank_loss',tbl.dim2=tbl.dim1+1e-10*cos(tbl.id);expected='varargin:gammaDiffTrtDesignRank';
    case 'collinear',tbl.dim2=tbl.dim1;expected='varargin:gammaDiffTrtDesignRank';
    case 'interaction_alias'
        pair=[-1 -1;-1 1;1 -1;-1 -1;-1 1;1 -1;-1 -1;-1 1];tbl.dim1=pair(tbl.id,1);tbl.dim2=pair(tbl.id,2);expected='varargin:gammaDiffTrtDesignRank';
    case 'one_occasion_group'
        a=tbl(strcmp(tbl.time,'O1'),:);a.group=repmat({'A'},height(a),1);b=tbl;b.group=repmat({'B'},height(b),1);b.id=b.id+8;b.dim1=b.dim1+8;tbl=[a;b];expected='preflight:singleOccasionLevel';
    case 'one_trial_event_two'
        [~,first]=unique(tbl(:,{'id','time','event'}),'rows','stable');keep=false(height(tbl),1);keep(first)=true;tbl=tbl(~strcmp(tbl.event,'B')|keep,:);expected='varargin:gammaDiffTrtFacetAlias';
    case 'each_person_one_occasion'
        keep=(tbl.id<=4&strcmp(tbl.time,'O1'))|(tbl.id>4&strcmp(tbl.time,'O2'));tbl=tbl(keep,:);expected='preflight:noRepeatedParticipant';
    case 'constant_group'
        a=tbl;a.group=repmat({'A'},height(a),1);a.dim1=ones(height(a),1);b=tbl;b.group=repmat({'B'},height(b),1);b.id=b.id+8;b.dim1=b.dim1+8;tbl=[a;b];expected='varargin:gammaDiffTrtDesignRank';
    case 'incomplete_crossing',tbl=tbl(~(tbl.id>4&strcmp(tbl.time,'O2')),:);
    otherwise,error('test:case','Unknown case.');
end
end
