function verified=psyrat_gamma18_mean_scope(rel,stratum)
% Require all six emitted half-normal widths on the fitted program.
% Unrecognized, missing and legacy source formats get intervals only.
% SPDX-License-Identifier: GPL-3.0-or-later
verified=false;
if ~isfield(rel,'stan_in') || ~iscell(rel.stan_in) || numel(rel.stan_in)<stratum
    return
end
lines=rel.stan_in{stratum};
if iscellstr(lines) || isstring(lines)
    code=strjoin(cellstr(lines(:)),newline);
elseif ischar(lines) && isrow(lines)
    code=lines;
else
    return
end
code=strtrim(strrep(code,sprintf('\r'),''));
for stem={'id','trl','occ','tid','oid','to'}
    pat=['(?m)^\s*sd_' stem{1} '\s*~\s*normal\(0,\s*([0-9.eE+-]+)\);\s*$'];
    matches=regexp(code,pat,'tokens');
    if numel(matches)~=1; return; end
    scale=str2double(matches{1}{1});
    if ~isfinite(scale) || scale<=0 || scale>=.5; return; end
    widths.(stem{1})=matches{1}{1};
end
%Recognize complete generated programs, not disconnected prior lines.
%The six scales can vary within the checked range. Any other source
%change needs a new independent review before raw means are shown.
canonical=regexprep(code,'(?m)^(sd_(?:id|trl|occ|tid|oid|to) ~ normal\(0, )[0-9.eE+-]+(\);)$','$1WIDTH$2');
%The cell-coordinate programs also cap each start scale at the same width.
lines=strsplit(canonical,newline);
for stem=fieldnames(widths)'
    own=~cellfun(@isempty,regexp(lines,['^\s*(vector\[2\] )?sd_' stem{1} '_scale(\[\w\])? = '],'once'));
    for form={'fmin(%s, ',' : %s;','rep_vector(%s, 2)'}
        lines(own)=strrep(lines(own),sprintf(form{1},widths.(stem{1})),sprintf(form{1},'WIDTH'));
    end
end
canonical=local_reference_center(strjoin(lines,newline));
if isempty(canonical); return; end
digest=psyrat_gamma_ssrho_sha256(unicode2native(canonical,'UTF-8'));
verified=any(strcmp(digest,{ ...
    '1adb88b62b2429826210092e96719302926e1ac8d52684081d88c30b54bc6a34', ... %standardized effects
    '362ac5c1a875ac5326af41c2f6ad502b63078185fee8739f1230c8002f4f9758', ... %same, threaded
    'adff0c1e0338b57f26327b0ae766bfda705e467b39fb083f2de26a63ce6ab3f6', ... %cell coordinates, same model
    '1c477796764dd2a257af9db6a1c8a85ecf7697e469c5b346c725ab3c11f721cf'}));  %same, threaded
end

function code=local_reference_center(code)
%The prior centers of the two intercepts come from the scores and differ from run
%to run. Whether the means are finite does not depend on them, so put the number of
%the reference program back. The digest then checks every other character. The result
%is empty when a center is not a number or when a place holds other centers.
ref='1.70475';
effects=regexp(code,'(?m)^b ~ normal\((.+), 0\.5\);$','tokens','once','dotexceptnewline');
cells=regexp(code,'(?m)^  for \(e in 1:2\) b\[e\] = normal_rng\((.+),0\.5\);$','tokens','once','dotexceptnewline');
form=[effects cells];
if isempty(form); return; end
each=regexp(regexprep(form{1},'\[e\]$',''),'[^\[\], '']+','match');
if ~isscalar(form) || ~any(numel(each)==[1 2]) || ...
        any(cellfun(@isempty,regexp(each,'^-?\d+(\.\d+)?(e[-+]?\d+)?$','once')))
    code=''; return
end
places={{'b ~ normal(' form{1} ', 0.5);'}};                    %standardized effects
if ~isempty(cells)                                             %cell coordinates
    places={{'b[e] = normal_rng(' form{1} ',0.5);'},{'level_total[e] = ' form{1} '+population'}, ...
        {'(cell_center[1]-' each{1} ')*'},{'(cell_center[2]-' each{end} ')*'}, ...
        {'cell_total1 = ' each{1} '+cell['},{'cell_total2 = ' each{end} '+cell['}};
end
for place=places
    if count(code,[place{1}{:}])~=1; code=''; return; end
    code=strrep(code,[place{1}{:}],[place{1}{1} ref place{1}{3}]);
end
end
