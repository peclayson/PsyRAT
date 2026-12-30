function values = psyrat_draw_column(draws,column)
%Read one independent fit's complete numeric vector from a draw carrier.
%
%values = psyrat_draw_column(draws,column)
%
%Stored results keep a block of draws either as a numeric matrix with one
% column per fit or as a cell array with one vector per fit. The cell form
% is used when the fits kept different numbers of draws (for example, the
% successful bootstrap replicates of the native fitlme engine). This
% function reads either form, so use it to read a stored block of draws
% rather than indexing the block directly.
%
%Required Inputs:
% draws - numeric matrix with one column per fit, or cell array with one
%  numeric vector per fit (for example, psyrat_data.rel.out.sig_u)
% column - index of the fit to read: a column of the matrix or a cell of
%  the cell array
%
%Output:
% values - the selected draws as a numeric column vector. The function
%  stops with error PsyRAT:drawColumn when the selection is not a numeric
%  vector
%
%Example:
% sig_u = psyrat_draw_column(psyrat_data.rel.out.sig_u,1);
%
% Copyright (C) 2016-2026 Peter E. Clayson
% SPDX-License-Identifier: GPL-3.0-or-later
if iscell(draws)
    values = draws{column};
else
    values = draws(:,column);
end
if ~isnumeric(values) || ~isvector(values)
    error('PsyRAT:drawColumn','Expected one numeric draw vector per fit.');
end
values = values(:);
end
