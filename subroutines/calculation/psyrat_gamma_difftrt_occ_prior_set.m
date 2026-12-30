function priors = psyrat_gamma_difftrt_occ_prior_set(gp)
%PSYRAT_GAMMA_DIFFTRT_OCC_PRIOR_SET Fitted occasion prior and the six ruled alternatives.
%
%  priors = psyrat_gamma_difftrt_occ_prior_set(gp)
%
%Builds the prior list that psyrat_gamma_difftrt_occ_marginal expects for the
%sensitivity rows of Gamma analyses 15/16.
%
%  gp      The priors.gamma struct STORED WITH THE FIT (REL.priors.gamma), not
%          the current defaults. Four fields are read:
%            dynamic_trt_occ_sd_family  core of the occasion-SD prior
%            dynamic_trt_occ_sd_scale   its scale
%            dynamic_trt_tail_scale     scale c of the factor exp(-(sd/c)^4)
%            lkj                        shape of the LKJ prior on the 2-by-2
%                                       correlation of the occasion effects
%
%  priors  1-by-7 struct array with fields family, scale, tail_scale, lkj,
%          label and role. Element 1 is the fitted prior (role 'fitted').
%          Elements 2 to 7 are the alternatives (role 'alternative'), in the
%          order of the owner's adopted instruction of 2026-11-18, section 3:
%          half-Student-t(3) cores with scales 0.50, 0.35 and 0.10, then
%          half-normal cores with scales 0.25, 0.10 and 0.05.
%
%What stays fixed. The alternatives change the CORE of the two occasion-SD
%priors only. The quartic tail factor and the LKJ prior keep the fitted values,
%so tail_scale and lkj are the same in all seven elements.
%
%Nothing is assumed about the fit. A fit made under a stored custom prior (for
%example half-Student-t(3) with scale 0.35) gets that prior as element 1, and
%the importance weights are then ratios to it. If the fitted prior coincides
%with one of the alternatives, that alternative is still listed: its row then
%reproduces the fitted row (log weights exactly zero), which is the correct
%answer and a useful check, and no row is ever silently dropped.
%
%What to expect of the six rows (reasoning and figures in the header of
%psyrat_gamma_difftrt_occ_marginal, "What the caller must screen"). The rows
%are importance-reweighted, not refitted, so a row exists only where the
%alternative overlaps the fitted posterior. Against the shipped half-normal
%fitted core:
%  - The two wide half-Student-t alternatives (scales 0.50 and 0.35) have
%    weights with a Pareto-like upper tail of index near 1, finite in variance
%    only through the quartic factor. When the data say little about the
%    occasion variance, which is the situation with two occasions that these
%    rows exist for, their Kish effective sample size at 8,000 draws is
%    expected to be a few percent of the draws: median 3.9 for scale 0.50
%    (below the adopted screen of 10% in all of 30 replicate sets) and 8.5
%    for scale 0.35 (below 10% in 63% of them). With three occasions, below
%    10% in 100% and 95% of 20 sets. Larger samples give LOWER values for
%    these two rows, because they reach larger S.
%  - half-Student-t 0.10 is a weaker case of the same tail (median 89);
%    half-normal 0.25 is heavier than the fitted core but has a weight tail
%    of index about 2.5 and finite variance without the quartic factor
%    (median 45); half-normal 0.10 and 0.05 have bounded weights (medians 80
%    and 32). None of these four fell below 10% in any set.
%  - half-normal 0.05 is expected to fall below 10% when the data put the
%    occasion SDs near 0.3 (every one of 20 sets, median 4.3).
%These are expectations computed in the unit 8a review on S drawn from the
%model, not properties measured on real results. For the two wide half-t rows
%both screens act. In the unit 8b review's 40 simulated sets of 8,000 draws
%the estimated tail index k of the weights was at or above 0.7 in 70% of the
%sets for half-t 0.50 (median 0.75) and in 38% for half-t 0.35 (median 0.69),
%and for half-t 0.50 the k screen caught 28 of the 38 sets that the effective
%sample size rejected. The effective sample size is the screen with the wider
%margin (below 10% in 95% and 68% of the sets). This function only lists
%the priors: it applies no screen. A row that fails the caller's screen must
%be reported as not estimable by reweighting, never dropped and never shown
%as a weighted value.
%
%Rounding. The FITTED prior is returned as Stan received it. The builder
%writes the core scale (psyrat_gamma_difftrt_occ_prior) and the LKJ shape
%(psyrat_computevarcomp, the lkj_corr_cholesky lines of the static Gamma
%builder) with '%g', six significant digits, and the tail scale with '%.17g',
%which reproduces a double exactly. So the core scale and the LKJ shape are
%taken here as str2double(sprintf('%g',value)), and the tail scale unchanged.
%Two consequences: an alternative equal to the prior Stan used is recognized
%as identical to the fitted prior (a stored 0.10000004 was sampled at 0.1),
%and every weight is a ratio to the density actually sampled. A value with
%six or fewer significant digits round-trips to the same double, so the
%shipped values (scale 0.15, LKJ shape 1, tail scale 1) and every value the
%tests store are returned unchanged. The six alternatives are the ruled
%values themselves (none has more than two significant digits); the LKJ
%shape they carry is the fitted one, as emitted.
%
%Errors. An unknown family, a missing field, or a nonpositive or nonfinite
%scale raises 'varargin:gammaDiffTrtPrior', the identifier of the validator
%psyrat_gamma_difftrt_occ_prior that the model builder itself uses, so the
%same stored struct is accepted or refused identically at fit time and here.
%
% Copyright (C) 2026 Peter E. Clayson
% SPDX-License-Identifier: GPL-3.0-or-later

%Family and scale of the fitted core: validated by the builder's own function.
info = psyrat_gamma_difftrt_occ_prior(gp);

%Tail scale: the condition the builder imposes. LKJ shape: the builder writes
%priors.gamma.lkj into the program without a check of its own; a finite
%positive scalar is required here because nothing else is a valid shape.
if ~isfield(gp,'dynamic_trt_tail_scale') || ~isfield(gp,'lkj')
    error('varargin:gammaDiffTrtPrior', ...
        'priors.gamma.dynamic_trt_tail_scale and priors.gamma.lkj must both be supplied.');
end
tail = gp.dynamic_trt_tail_scale;
lkj  = gp.lkj;
if ~isnumeric(tail) || ~isreal(tail) || ~isscalar(tail) || ~isfinite(tail) || tail <= 0
    error('varargin:gammaDiffTrtPrior', ...
        'priors.gamma.dynamic_trt_tail_scale must be a finite positive scalar.');
end
if ~isnumeric(lkj) || ~isreal(lkj) || ~isscalar(lkj) || ~isfinite(lkj) || lkj <= 0
    error('varargin:gammaDiffTrtPrior', ...
        'priors.gamma.lkj must be a finite positive scalar.');
end

%The six ruled alternatives: {family, scale}. This list is a ruling, not a
%default; change it only with the instruction it implements.
alternatives = { ...
    'halft3',     0.50; ...
    'halft3',     0.35; ...
    'halft3',     0.10; ...
    'halfnormal', 0.25; ...
    'halfnormal', 0.10; ...
    'halfnormal', 0.05};

%The fitted prior AS STAN RECEIVED IT (header, "Rounding"): the core scale
%and the LKJ shape as the '%g' text the builder wrote, read back; the tail
%scale, written with '%.17g', unchanged. lkj is replaced here because all
%seven elements below carry it.
emitted = @(v) str2double(sprintf('%g',double(v)));
lkj = emitted(lkj);
priors = struct('family',info.family,'scale',emitted(info.scale), ...
    'tail_scale',double(tail),'lkj',lkj,'label',info.label,'role','fitted');
for k = 1:size(alternatives,1)
    %The builder's validator also supplies the display label of each core.
    alt = gp;
    alt.dynamic_trt_occ_sd_family = alternatives{k,1};
    alt.dynamic_trt_occ_sd_scale  = alternatives{k,2};
    ainfo = psyrat_gamma_difftrt_occ_prior(alt);
    priors(k+1) = struct('family',ainfo.family,'scale',double(ainfo.scale), ...
        'tail_scale',double(tail),'lkj',double(lkj),'label',ainfo.label,'role','alternative');
end
end
