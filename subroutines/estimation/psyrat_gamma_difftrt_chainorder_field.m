function [x,ok,reason] = psyrat_gamma_difftrt_chainorder_field(out,fieldname,s)
%PSYRAT_GAMMA_DIFFTRT_CHAINORDER_FIELD Chain-ordered draws of one stored Gamma 15/16 field.
%   [X,OK,REASON] = PSYRAT_GAMMA_DIFFTRT_CHAINORDER_FIELD(OUT,FIELDNAME,S) is
%   the documented entry point from a stored result to chain-aware draws.
%   OUT is REL.out of a Gamma 15/16 result, FIELDNAME names a per-stratum
%   draw field (for example 'sd_occ', 'r_id', 'r_occ', 'joint_log_lik'), and
%   S is the stratum. It takes, all from stratum S of the same OUT:
%     the stored draws       OUT.(FIELDNAME){S}  (cell2mat applied when the
%                            field holds the num2cell form)
%     the index record       OUT.draw_index{S}
%     the binding            stratum S and OUT.b{S}, whose fingerprint the
%                            record holds
%   and passes them to psyrat_gamma_difftrt_chainorder, which refuses unless
%   the record is available, verified, made for stratum S, and made from
%   exactly the stored b draws now in OUT.b{S}. X is
%   iterations-by-chains-by-(trailing dimensions of the stored field).
%
%   Fetching everything from one stratum by the same index S is what rules
%   out a cross-stratum mix-up through this route; the low-level
%   psyrat_gamma_difftrt_chainorder cannot rule it out because it does not
%   know where its array came from. The stratum and fingerprint checks also
%   refuse a result whose strata were reordered, subset or duplicated after
%   capture, or whose b draws were replaced, but only when OUT.draw_index or
%   OUT.b is among the fields that moved (the record then names another
%   stratum, or b no longer matches its fingerprint). A single field,
%   including FIELDNAME itself, that was replaced or reordered on its own
%   while draw_index and b stayed in place is NOT detected: there is no
%   per-field fingerprint.
%
%   Never throws: a missing field, a malformed entry or an internal error is
%   OK = false with a machine-readable REASON and X = [].
%
%   See also PSYRAT_GAMMA_DIFFTRT_CHAINORDER, PSYRAT_GAMMA_DIFFTRT_CAPTURE.

% Copyright (C) 2016-2026 Peter E. Clayson
% SPDX-License-Identifier: GPL-3.0-or-later

x = [];
ok = false;
reason = '';
try
    if nargin < 3 || ~(isnumeric(s) && isscalar(s) && isreal(s) && ...
            isfinite(s) && s >= 1 && s == round(s))
        reason = 'bad_stratum';
        return;
    end
    if ~isstruct(out) || ~isscalar(out)
        reason = 'out_not_struct';
        return;
    end
    if ~(ischar(fieldname) || (isstring(fieldname) && isscalar(fieldname)))
        reason = 'bad_fieldname';
        return;
    end
    fieldname = char(fieldname);
    %The three per-stratum sources, each a cell row with an entry at s.
    for f = {'draw_index','b',fieldname}
        if ~isfield(out,f{1}) || ~iscell(out.(f{1})) || numel(out.(f{1})) < s
            reason = ['field_absent:' f{1}];
            return;
        end
    end
    stored = out.(fieldname){s};
    if iscell(stored)
        try
            stored = cell2mat(stored);
        catch
            reason = ['field_malformed:' fieldname];
            return;
        end
    end
    binding = struct('stratum',s);
    binding.order_source = out.b{s};   %assigned separately: may be a cell
    [x,ok,reason] = psyrat_gamma_difftrt_chainorder(stored,out.draw_index{s},binding);
catch err
    x = [];
    ok = false;
    id = err.identifier;
    if isempty(id)
        id = 'unidentified';
    end
    reason = ['error:' id];
end
end
