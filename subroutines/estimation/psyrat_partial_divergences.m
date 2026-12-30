function line=psyrat_partial_divergences(rel)
% Name the strata of a saved Gamma 17/18 result without a divergence count.
% psyrat_result_divergences reports the run total. It cannot see a stratum
% whose table is missing from the saved result. Other designs return ''.
% SPDX-License-Identifier: GPL-3.0-or-later
line='';
if ~isstruct(rel) || ~isscalar(rel) || ...
        ~isfield(rel,'out') || ~isstruct(rel.out) || ~isscalar(rel.out) || ...
        ~isfield(rel,'family') || ~strcmp(rel.family,'gamma') || ~isfield(rel,'analysis') || ...
        ~any(strcmp(rel.analysis,{'ic_diff_dynrel_rescor','ic_diff_dynrel_trt_rescor'}))
    return
end
conv=struct(); counts=[];
if isfield(rel.out,'conv') && isstruct(rel.out.conv) && isscalar(rel.out.conv)
    conv=rel.out.conv;
    if isfield(conv,'data') && iscell(conv.data)
        %One table per fitted stratum. NaN marks a table without a valid count.
        counts=cellfun(@(fitTable)psyrat_total_divergences(fitTable),conv.data(:)');
    end
end
hint='';
if isfield(conv,'ndivergent') && isnumeric(conv.ndivergent) && isreal(conv.ndivergent) && ...
        isscalar(conv.ndivergent) && isfinite(conv.ndivergent) && conv.ndivergent>0
    hint=sprintf(' Unverified cached count = %g.',conv.ndivergent);
end
n=0;
if isfield(rel.out,'labels'); n=numel(rel.out.labels); end
if n<1 || (isfield(rel.out,'glabels') && numel(rel.out.glabels)~=n) || ...
        numel(counts)~=n
    %Without an index, even a surviving table cannot be assigned to a
    %named stratum after deletion. Preserve any positive subtotal.
    line='Divergent transitions unassessed. Missing or inconsistent stratum records.';
    subtotal=sum(counts(isfinite(counts)));
    if subtotal>0
        line=[line sprintf(' Recorded subtotal across available tables = %g.',subtotal)];
    end
    line=[line hint];
    return
end
if ~any(isnan(counts)); return; end
labels=compose("fit %d",1:numel(counts));
if isfield(rel.out,'glabels') && (iscellstr(rel.out.glabels) || isstring(rel.out.glabels))
    labels=reshape(string(rel.out.glabels),1,[]);
end
values=string(counts);
values(isnan(counts))="unassessed";
line=['Divergent transitions incompletely recorded. ' char(strjoin(labels+" = "+values,', ')) '.' hint];
end
