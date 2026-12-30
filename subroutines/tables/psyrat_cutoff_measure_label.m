function label = psyrat_cutoff_measure_label(pd)
% Preserve the selected cutoff and its width when displaying a saved summary.
% Historical native summaries stored Bayesian wording for both interval bounds.
% Copyright (C) 2016-2026 Peter E. Clayson
% SPDX-License-Identifier: GPL-3.0-or-later
label = pd.relsummary.meascutoff;
if (ischar(label) || isstring(label)) && isfield(pd.rel,'engine') && strcmpi(pd.rel.engine,'fitlme')
    label = strrep(label,'Credible Interval',psyrat_interval_label(pd.rel,'title'));
end
end
