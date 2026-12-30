function P = psyrat_gamma_ssrho_policy()
%PSYRAT_GAMMA_SSRHO_POLICY Frozen numerical settings for Gamma design 21.
%
%   P = psyrat_gamma_ssrho_policy()
%
%Gamma design 21 is the participant-specific generalizability and
%dependability of the difference between two events measured on the same
%trials at one visit, with a participant-level moderator on the Gamma margins
%and a participant-specific residual (Gaussian-copula) correlation.
%
%Every number in this file comes from the numerical freeze, version 1, of
%the feasibility study that evaluated the method, except the record of the
%CmdStan 2.38.0 rerun of the calibration (P.cutoff.reproduced_cmdstan_versions
%and P.cutoff.reproduced_fits), added after the freeze. The freeze fixed the
%sampler settings, the thinning, the integration grids, the numerical checks,
%the single retry, and the calibrated cutoffs before the independent
%evaluation was run. This function is the only place those settings live in
%the toolbox, so a reader can compare them with the specification line by
%line, and so no other file can drift from them. Nothing here is a tuning
%knob: changing a value changes the method that was evaluated. Two parts of
%the method are written where they are computed and not here, because they
%are model definitions and not settings: the priors of the conditional
%hierarchy (psyrat_gamma_ssrho_stage2) and the construction of its uniforms
%(psyrat_gamma_ssrho_uniform).
%
%Output: struct P
% version        - label of the frozen specification.
% freeze_sha256  - SHA-256 of the frozen source manifest.
% cutoffs_sha256 - SHA-256 of the frozen cutoff file.
% sampler        - settings handed to CmdStan for the marginal fit.
% diag           - thresholds for the marginal diagnostics.
% cond           - settings of the conditional (stage 2) hierarchy.
% score          - settings of the reliability scorer (stage 3).
% evaluated      - the configuration the feasibility study evaluated. The
%                  calibrated spread decision is made only inside it.
% evidence       - what the study's data and fits were, for the disclosure
%                  lines. Not settings and not criteria: nothing is computed
%                  from them.
% cutoff         - calibrated spread cutoffs, in full precision, the
%                  CmdStan build whose draws they were calibrated on
%                  (cmdstan_version), and the builds that reproduced every
%                  calibration fit draw for draw (reproduced_cmdstan_versions,
%                  reproduced_fits). The builds are a criterion: the
%                  decision is made only for draws from one of them
%                  (psyrat_gamma_ssrho_decision).
%
%See also PSYRAT_GAMMA_SSRHO_FIT, PSYRAT_GAMMA_SSRHO_STAGE2,
%PSYRAT_GAMMA_SSRHO_STAGE3, PSYRAT_GAMMA_SSRHO_SUMMARY.

% SPDX-License-Identifier: GPL-3.0-or-later

P = struct();
P.version = 'gamma21-freeze-v1';
P.freeze_sha256 = '9d24d9eb591e6f38d576ebfdfe78a4fea0f5b75854205e26c8c51ce61b281440';
P.cutoffs_sha256 = '3f4bd090457744f079408c519b77b4ae64e3abe67a92709a89cf7878ecfb6cc0';

%--- Marginal sampler -----------------------------------------------------
%Initialization radius and output precision apply to every attempt. The
%first attempt uses the target acceptance and tree depth below. The single
%retry doubles warmup and saved iterations and raises the target acceptance.
P.sampler = struct( ...
    'init_radius', 0.1, ...
    'sig_figs', 15, ...
    'adapt_delta', 0.90, ...
    'max_depth', 10, ...
    'retry_adapt_delta', 0.95, ...
    'retry_iter_factor', 2);

%--- Marginal diagnostics ---------------------------------------------------
%All saved draws are used. A retry is triggered by any divergence, any
%iteration at the tree-depth limit, a chain E-BFMI below ebfmi_min, an
%invalid diagnostic, a rank-normalized folded split R-hat above rhat_retry,
%or a bulk effective sample size below ess_retry, on any monitored quantity.
%An incomplete output file or a draw that is not finite also fails. The
%rhat_flag and ess_flag thresholds are reported and never trigger a retry.
%Sampler columns (names that end in two underscores) are not monitored,
%except lp__. Columns whose names start with L_ or cor_ and whose range is
%below const_ptp are structural constants and are not monitored.
P.diag = struct( ...
    'rhat_retry', 1.05, ...
    'ess_retry', 100, ...
    'ebfmi_min', 0.30, ...
    'rhat_flag', 1.01, ...
    'ess_flag', 400, ...
    'const_ptp', 1e-12);

%--- Conditional hierarchy (stage 2) ----------------------------------------
%Grids are midpoint grids: grid(1) participant Fisher-z points on
%[-h_max, h_max], grid(2) population locations on [-loc_max, loc_max] and
%grid(3) population spreads on [0, sd_max]. The first attempt keeps `thin`
%equally spaced saved draws per chain, end points included, and checks the
%first saved draw of each chain against ref_grid. The retry keeps twice as
%many draws and uses the doubled grid, checked against a finer one.
P.cond = struct( ...
    'thin', 32, ...
    'grid', [720 96 60], ...
    'ref_grid', [1440 192 120], ...
    'retry_thin', 64, ...
    'retry_grid', [1440 192 120], ...
    'retry_ref_grid', [1800 240 150], ...
    'h_max', 3.6, ...
    'loc_max', 1.8, ...
    'sd_max', 1.8, ...
    'clip', 1e-12, ...
    'edge_hyper', 1.65, ...
    'edge_person', 3.4, ...
    'edge_mass_max', 1e-3, ...
    'half_diff_max', 0.01, ...
    'refinement_max', 0.005, ...
    'mass_sum_tol', 1e-10, ...
    'cell_sum_tol', 1e-10);
%Two normalization limits with the same value: mass_sum_tol for the spread
%probabilities of a retained draw (failure above it) and cell_sum_tol for the
%posterior of one draw's population cells (failure at or above it).

%--- Reliability scorer (stage 3) -------------------------------------------
%The trial-averaged residual covariance is integrated at two Hermite orders.
%A coefficient is usable when both orders are finite, lie in [0, 1] and
%differ by less than tol. When the fit's single retry is still available,
%affected participants are recomputed at retry_orders under the same rule.
P.score = struct( ...
    'orders', [16 24], ...
    'retry_orders', [34 46], ...
    'tol', 2e-5, ...
    'quantiles', [0.025 0.5 0.975]);

%--- Evaluated configuration --------------------------------------------------
%The feasibility study fitted 80 participants at 24 and at 40 complete pairs
%and scored a future difference of 24 pairs in both arms.
P.evaluated = struct( ...
    'nsub', 80, ...
    'pairs', [24 40], ...
    'chains', 4, ...
    'warmup', 750, ...
    'saved', 500, ...
    'score_pairs', 24);

%--- What the evidence was produced with -------------------------------------
%The calibration and the evaluation used simulated data from one Gamma
%location-scale generator with a planted median participant residual
%correlation of 0.40 and a between-participant spread (SD, Fisher z) of 0
%(calibration; 800 evaluation panels) or 0.30 (550 evaluation panels), fitted
%with CmdStan 2.36.0. The evaluated-configuration label cannot check a run's
%data against that, so the disclosure lines state it.
P.evidence = struct( ...
    'cmdstan_version', '2.36.0', ...
    'median_rho', 0.40, ...
    'spread', [0 0.30]);

%--- Calibrated spread cutoffs ------------------------------------------------
%Rank 490 of 499 calibration panels with zero between-participant variation,
%per fitted count, fitted with CmdStan 2.36.0. Variation is detected only
%when a fit's spread statistic is strictly greater than its own cutoff; a tie
%is not a detection.
%
%The decision is made only for a fit in the evaluated configuration whose
%chain files record the calibration build or a build that reproduced the
%calibration. All 998 calibration fits (499 panels at each fitted count) were
%rerun with CmdStan 2.38.0, built with the calibration's compiler and flags on
%the Linux x86_64 cluster the calibration ran on, and every chain's draws,
%every spread statistic and both cutoffs came out identical, so the same
%cutoffs apply to its draws (added after the freeze, on the owner's decision
%of 2026-12-12). The rerun estimates nothing new about the false-positive
%rate, which the evaluation estimated with 2.36.0 draws; it shows that the
%calibration is the same under both builds. Any other build has not been
%shown to reproduce the calibration, and a single completed fit there shows
%only that the build runs. Draws differ between platforms
%under either accepted build; no build is accepted or refused by platform.
P.cutoff = struct( ...
    'pairs', [24 40], ...
    'value', [0.1276721312339279 0.10443991622969952], ...
    'rank', 490, ...
    'planned', 499, ...
    'cmdstan_version', '2.36.0', ...
    'reproduced_cmdstan_versions', {{'2.38.0'}}, ...
    'reproduced_fits', 998);
end
