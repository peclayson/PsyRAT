function info = psyrat_gamma_difftrt_design_check(tbl,ndim,events)
%Necessary structural checks for one prepared Gamma15/16 fit stratum.
%Call after the event/occasion identity check and before fitting ANY group.
%This does not establish statistical identification, adequate information,
%prior robustness, or posterior precision. Existing designs do not call it.
%
%Fixed predictors use distinct participant profiles, unit column 2-norms,
%and the usual numerical-rank tolerance max(size(D))*eps(largest singular
%value). Check both the prepared values and their current RDump roundtrip:
%rounding must neither manufacture nor erase identification. There is no
%correlation threshold. The event-specific design consists of two copies of
%this base design because both events occur for each person with the same z.
%
%For the six Gaussian mean blocks [P O T PO PT OT], each covariance-kernel
%entry depends only on which P/O/T indices the two observations share.
%The seven nonzero pattern rows have one circuit:
%row7=row3+row5+row6-row1-row2-row4. Every six rows are independent, so exact
%kernel rank is min(number of observed nonzero patterns,6). Count patterns
%by contingency coincidences and inclusion-exclusion, never an NOBS^2 array.

label='none';
if ismember('group',tbl.Properties.VariableNames)
    label=char(string(tbl.group(1)));
end
if numel(unique(tbl.occ2)) < 2
    error('varargin:gammaDiffTrtOccasions', ...
        ['Gamma dynamic two-facet group ''%s'' has fewer than two occasion ' ...
        'levels. Its occasion-related components require actual occasion replication.'],label);
end
[~,first]=unique(tbl.id2,'stable');
z1=tbl.Dim1_z(first);
if ndim==1
    base=[ones(numel(first),1),z1];
else
    z2=tbl.Dim2_z(first);
    base=[ones(numel(first),1),z1,z2,z1.*z2];
end
base=unique(base,'rows');
[originalRank,originalTolerance]=localRank(base);
q=size(base,2);
if originalRank<q
    error('varargin:gammaDiffTrtDesignRank', ...
        ['Gamma dynamic two-facet group ''%s'' has fixed-predictor rank %d/%d. ' ...
        'The intercept, moderator slopes and interaction must be separable ' ...
        'within each fitted group; proper priors do not remove a likelihood alias.'], ...
        label,originalRank,q);
end
%Match the existing MatlabStan RDump formatter, without altering transport.
%X is a one-hot integer matrix. Xdim_vec uses the same formatting as these
%base predictor columns; multiplying by its 0/1 event indicators is exact.
if any(base(:,2:end)>intmax('int32'),'all')
    format='%f ';
else
    format='%d ';
end
emitted=reshape(sscanf(sprintf(format,base(:)),'%f'),size(base));
[emittedRank,emittedTolerance]=localRank(unique(emitted,'rows'));
if emittedRank<q
    error('varargin:gammaDiffTrtDesignRank', ...
        ['Gamma dynamic two-facet group ''%s'' loses fixed-predictor rank ' ...
        'under the current RDump precision (%d/%d). Moderator variation ' ...
        'must survive the values actually supplied to Stan.'],label,emittedRank,q);
end
isOne=strcmp(tbl.event,events{1});isTwo=strcmp(tbl.event,events{2});
counts=localPatternCounts([tbl.id2,tbl.occ2,tbl.trl2],isOne,isTwo);
kernelRanks=min(sum(counts(:,2:8)>0,2),6)';
scopes={sprintf('event ''%s''',events{1}),sprintf('event ''%s''',events{2}),'cross-event block'};
for k=1:3
    if kernelRanks(k)<6
        error('varargin:gammaDiffTrtFacetAlias', ...
            ['Gamma dynamic two-facet group ''%s'', %s, has mean-facet kernel ' ...
            'rank %d/6. The P, O, T, PO, PT and OT contributions are exactly ' ...
            'aliased by the observed design. Add crossed replication or use ' ...
            'a simpler design; more sampling cannot resolve this alias.'], ...
            label,scopes{k},kernelRanks(k));
    end
end
info=struct('fixed_columns',q,'original_rank',originalRank, ...
    'emitted_rank',emittedRank,'original_rank_tolerance',originalTolerance, ...
    'emitted_rank_tolerance',emittedTolerance,'transport_format',strtrim(format), ...
    'pattern_counts',counts,'kernel_ranks',kernelRanks);
end

function [r,tolerance]=localRank(design)
scales=arrayfun(@(k)norm(design(:,k),2),1:size(design,2));
scales(scales==0)=1; %Retain zero columns so the reported rank is actual.
singular=svd(design./scales,0);
tolerance=max(size(design))*eps(max(singular));
r=sum(singular>tolerance);
end

function counts=localPatternCounts(index,isOne,isTwo)
n1=nnz(isOne);n2=nnz(isTwo);
if max(n1,n2)^2>flintmax
    error('varargin:gammaDiffTrtDesignRange', ...
        'The design exceeds the exact integer pair-count range for the structural check.');
end
atLeast=zeros(3,8);atLeast(:,1)=[n1*n1;n2*n2;n1*n2];
for pattern=1:7
    columns=logical(bitget(pattern,1:3));
    [~,~,group]=unique(index(:,columns),'rows');
    a=accumarray(group(isOne),1,[max(group),1]);
    b=accumarray(group(isTwo),1,[max(group),1]);
    atLeast(:,pattern+1)=[sum(a.^2);sum(b.^2);sum(a.*b)];
end
counts=atLeast;
for pattern=7:-1:0
    for superset=pattern+1:7
        if bitand(superset,pattern)==pattern
            counts(:,pattern+1)=counts(:,pattern+1)-counts(:,superset+1);
        end
    end
end
assert(all(counts>=0,'all') && all(counts==fix(counts),'all'), ...
    'psyrat:gammaDiffTrtDesignCounts','Internal pair-count decomposition failed.');
end
