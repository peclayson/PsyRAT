function [pd, prov] = G125VarcompFixture(kind, repoRoot)
%G125VARCOMPFIXTURE Deterministic synthetic results for the dynamic-reliability
%variance-components window (psyrat_startview_dynrel, "Show variance components").
%
%   [pd, prov] = G125VarcompFixture(kind, repoRoot)
%
%   kind      'plain'         group-level dynamic difference result, no on-screen note
%             'cut'           the same result carrying the modular cut-copula labels, so the
%                             window shows the cut-posterior note
%             'dod_gaussian'  nonconcurrent difference-of-differences (analysis 28), Gaussian
%             'dod_gamma'     nonconcurrent difference-of-differences (analysis 28), gamma
%   repoRoot  absolute path of the toolbox root (the frozen DoD reference lane is read from
%             tests/baselines/nonconcurrent_dod)
%
%   pd        psyrat_data for psyrat_startview_dynrel
%   prov      kind, analysis, family, file name, and the files read with their SHA-256
%
%All values are constants or frozen reference draws; nothing is fitted, written or displayed.
%These results exist to exercise the window's layout and exports. They are not calibration,
%recovery or documentation data. The gamma lane files are checked against their recorded
%SHA-256 (computed with CRLF normalized to LF, so a Windows checkout hashes the same).

assert(nargin == 2 && (ischar(kind) || isstring(kind)), 'usage: G125VarcompFixture(kind, repoRoot)');
kind = char(kind);
repoRoot = char(repoRoot);
assert(isfolder(fullfile(repoRoot, 'tests', 'baselines')), 'repoRoot must be the toolbox root');
prov = struct('kind', kind, 'analysis', '', 'family', '', 'filename', '', ...
    'files', struct('path', {}, 'sha256', {}));

switch kind
    case 'plain'
        pd = PsyRATTestDataFactory.makeDynrelDiffSummaryData();
        pd.rel.filename = 'G125VarcompFixture_plain.psyrat';
    case 'cut'
        pd = PsyRATTestDataFactory.makeDynrelDiffSummaryData();
        %the cut-copula labels carrier is all that keys the on-screen note
        pd.rel.out.copula = {struct('labels', struct('inference_framework', ...
            'synthetic layout fixture'))};
        pd.rel.filename = 'G125VarcompFixture_cut.psyrat';
    case 'dod_gaussian'
        pd = struct('rel', localGaussianDodRel(localGaussianConstFixture()));
        pd.rel.filename = 'G125VarcompFixture_dod_gaussian_synthetic.psyrat';
    case 'dod_gamma'
        root = fullfile(repoRoot, 'tests', 'baselines', 'nonconcurrent_dod');
        pins = { ...
            'nonconcurrent_dod_onefacet_meta.csv',        '97fc036548d46d7b4f3a1e89f59e4001c2b39bed5d04a8cae2d36a026e28b352'; ...
            'nonconcurrent_dod_onefacet_draws.csv',       'b2b0c1676ea87c9e206fe2d30d67630ac40f82d5b6481cd889862520d82fd2bb'; ...
            'nonconcurrent_dod_onefacet_persontable.csv', '4becda9354a44e7b135f899fcd80d8e400d7648422c49a5bfc5a084ed48c70a8'};
        for k = 1:size(pins, 1)
            f = fullfile(root, pins{k, 1});
            h = localSha256Lf(f);
            assert(strcmp(h, pins{k, 2}), 'G125VarcompFixture:lane', ...
                '%s hashes %s; expected %s', f, h, pins{k, 2});
            prov.files(end + 1) = struct('path', f, 'sha256', h);
        end
        pd = struct('rel', localGammaDodRel(localLoadLane(root, 'onefacet')));
        pd.rel.filename = 'G125VarcompFixture_dod_gamma_synthetic.psyrat';
    otherwise
        error('G125VarcompFixture:kind', ...
            'kind must be ''plain'', ''cut'', ''dod_gaussian'' or ''dod_gamma''');
end

%the run-provenance fields the export header reads
pd.ver = 'test';
pd.rel.nchains = 2;
pd.rel.niter = 600;
pd.rel.seed = 12345;
pd.rel.engine = 'cmdstan';
pd.rel.priors = psyrat_default_priors;
pd.rel.out.conv.converged = 1;
pd.rel.out.conv.ndivergent = 0;

prov.analysis = pd.rel.analysis;
if isfield(pd.rel, 'family'); prov.family = pd.rel.family; else; prov.family = 'gaussian'; end
prov.filename = pd.rel.filename;
end

function h = localSha256Lf(f)
fid = fopen(f, 'r');
assert(fid > 0, 'cannot open %s', f);
c = onCleanup(@() fclose(fid));
b = fread(fid, inf, '*uint8')';
b(find(b(1:end-1) == 13 & b(2:end) == 10)) = [];   % CRLF -> LF
md = java.security.MessageDigest.getInstance('SHA-256');
md.update(typecast(b(:), 'int8'));
h = lower(sprintf('%02x', typecast(md.digest(), 'uint8')));
end

% ---- Gaussian DoD: literal constant draws, so every summary is exact -----------------------

function fx = localGaussianConstFixture()
nd = 4;
fx.b = repmat([-4.8 -1.9 -4.1 -3.4], nd, 1);
fx.b_sigma = repmat([0.61 1.01 0.64 0.66], nd, 1);
fx.b_dim = repmat(reshape([0.6 -0.25 0.4 -0.1], [1 4 1]), nd, 1);
fx.b_sigma_dim = repmat(reshape([-0.08 0.12 -0.05 0.07], [1 4 1]), nd, 1);
fx.sd_id = repmat([2.0 1.7 2.2 1.9 0.30 0.34 0.28 0.32], nd, 1);
fx.cor_id = repmat(reshape(localCorr8(), [1 8 8]), nd, 1);
fx.sd_trl = repmat([0.80 0.70 0.90 0.75], nd, 1);
Rt = [1 .25 .17 -.14; .25 1 -.19 .21; .17 -.19 1 .16; -.14 .21 .16 1];
fx.cor_trl = repmat(reshape(Rt, [1 4 4]), nd, 1);
uloc = [0.9 -0.5 0.3 -0.7; -1.1 0.6 -0.2 0.8; 0.2 0.1 -0.4 0.5];
ulsig = [0.15 -0.10 0.05 -0.20; -0.12 0.18 -0.06 0.09; 0.05 -0.03 0.11 -0.14];
for q = 1:4
    fx.mu_ss.(sprintf('c%d',q)) = repmat(fx.b(1,q) + uloc(:,q)', nd, 1);
    fx.er_ss.(sprintf('c%d',q)) = repmat(fx.b_sigma(1,q) + ulsig(:,q)', nd, 1);
end
fx.idtable = table({'s1';'s2';'s3'}, (1:3)', [-0.8; 0.1; 1.2], ...
    [12; 8; 20], [9; 15; 6], [14; 10; 18], [11; 13; 7], ...
    'VariableNames', {'id','id2','z1','trls1','trls2','trls3','trls4'});
end

function R = localCorr8()
L = [0.55 0.30; 0.48 -0.35; -0.42 0.28; 0.36 0.22; ...
    0.25 0.31; -0.28 0.24; 0.22 -0.26; 0.30 0.20];
S = L * L' + diag([0.60 0.68 0.75 0.83 0.71 0.77 0.82 0.74]);
R = diag(1 ./ sqrt(diag(S))) * S * diag(1 ./ sqrt(diag(S)));
end

function REL = localGaussianDodRel(fx)
REL = struct();
REL.analysis = 'ic_dodiff_dynrel_sserrvar';
REL.family = 'gaussian';
REL.gammascale = 1;
REL.ndim = 1;
REL.dim_names = {'dim1'};
out = struct();
out.labels = {'none'};
out.b = {num2cell(fx.b)};
out.b_sigma = {num2cell(fx.b_sigma)};
out.b_dim = {num2cell(fx.b_dim)};
out.b_sigma_dim = {num2cell(fx.b_sigma_dim)};
out.sd_id = {num2cell(fx.sd_id)};
out.sd_trl = {num2cell(fx.sd_trl)};
out.cor_id = {num2cell(fx.cor_id)};
out.cor_trl = {num2cell(fx.cor_trl)};
for q = 1:4
    out.(sprintf('mu_ss%d',q)) = {num2cell(fx.mu_ss.(sprintf('c%d',q)))};
    out.(sprintf('er_var_ss%d',q)) = {num2cell(fx.er_ss.(sprintf('c%d',q)))};
end
out.ssinfo = {fx.idtable};
out.dimz = {fx.idtable.z1};
out.ntrials = [13; 10; 14; 10];
out.elabels = {'E1';'E2';'E3';'E4'};
out.glabels = {'none'};
out.dod_labels = struct(...
    'inference_framework',...
    'four_gaussian_margins_all_residual_covariances_fixed_zero_v1',...
    'cut_posterior_status',...
    'no_dependence_module_exists_because_all_constituents_are_assumed_nonconcurrent',...
    'residual_dependence_structure',...
    'all six pairwise conditional residual covariances fixed exactly to zero',...
    'scale_parameterization','person_specific_log_residual_sd',...
    'estimand_version','signed_four_component_nonconcurrent_dod_v1');
REL.out = out;
end

% ---- gamma DoD: the frozen one-facet reference lane ----------------------------------------

function fx = localLoadLane(root, lane)
rd = @(n) readtable(fullfile(root, sprintf('nonconcurrent_dod_%s_%s.csv', lane, n)), ...
    'VariableNamingRule', 'preserve');
meta = rd('meta');
draws = rd('draws');
pt = rd('persontable');
fx.K = meta.K;
fx.P = meta.P;
fx.labels = {char(meta.outcome_1), char(meta.outcome_2), ...
    char(meta.outcome_3), char(meta.outcome_4)};
mu_offset = [meta.mu_offset_1 meta.mu_offset_2 meta.mu_offset_3 meta.mu_offset_4];
log_sigma_offset = [meta.log_sigma_offset_1 meta.log_sigma_offset_2 ...
    meta.log_sigma_offset_3 meta.log_sigma_offset_4];
fx.b = mu_offset + localParam(draws, 'alpha_mu');
fx.b_sigma = log_sigma_offset + localParam(draws, 'alpha_sigma');
fx.b_dim = localParam3(draws, 'beta_mu', fx.K);
fx.b_sigma_dim = localParam3(draws, 'beta_sigma', fx.K);
fx.sd_id = localParamWide(draws, 'sd_p_joint', 8);
fx.cor_id = localParamMat(draws, 'R_p_joint', 8);
fx.sd_trl = localParamWide(draws, 'sd_i', 4);
fx.cor_trl = localParamMat(draws, 'R_i', 4);
u_p = localParamMat(draws, 'u_p_joint', [fx.P 8]);
for q = 1:4
    fx.(sprintf('mu_ss%d',q)) = fx.b(:,q) + u_p(:,:,q);
    fx.(sprintf('er_ss%d',q)) = fx.b_sigma(:,q) + u_p(:,:,4+q);
end
fx.idtable = table(pt.ID, pt.p_index, pt.Dim1_z, ...
    pt.n_i_error_actual, pt.n_i_correct_actual, ...
    pt.n_i_error_actual, pt.n_i_correct_actual, ...
    'VariableNames', {'id','id2','z1','trls1','trls2','trls3','trls4'});
end

function REL = localGammaDodRel(fx)
REL = struct();
REL.analysis = 'ic_dodiff_dynrel_sserrvar';
REL.family = 'gamma';
REL.gammascale = 2;
REL.ndim = 1;
REL.dim_names = {'dim1'};
out = struct();
out.labels = {'none'};
out.b = {num2cell(fx.b)};
out.b_sigma = {num2cell(fx.b_sigma)};
out.b_dim = {num2cell(fx.b_dim)};
out.b_sigma_dim = {num2cell(fx.b_sigma_dim)};
out.sd_id = {num2cell(fx.sd_id)};
out.sd_trl = {num2cell(fx.sd_trl)};
out.cor_id = {num2cell(fx.cor_id)};
out.cor_trl = {num2cell(fx.cor_trl)};
for q = 1:4
    out.(sprintf('mu_ss%d',q)) = {num2cell(fx.(sprintf('mu_ss%d',q)))};
    out.(sprintf('er_var_ss%d',q)) = {num2cell(fx.(sprintf('er_ss%d',q)))};
end
out.ssinfo = {fx.idtable};
out.dimz = {fx.idtable.z1};
out.ntrials = [5;7;5;7];
out.elabels = fx.labels(:);
out.glabels = {'none'};
out.dod_labels = struct(...
    'inference_framework',...
    'modular_four_gamma_margins_all_residual_covariances_fixed_zero_v1',...
    'cut_posterior_status',...
    'no_dependence_module_exists_because_all_constituents_are_assumed_nonconcurrent',...
    'residual_dependence_structure',...
    'all six pairwise conditional residual covariances fixed exactly to zero',...
    'scale_parameterization','person_specific_log_absolute_residual_sd',...
    'estimand_version','signed_four_component_nonconcurrent_dod_v1');
REL.out = out;
end

function v = localParam(draws, nm)
sub = draws(strcmp(draws.param, nm), :);
v = zeros(max(sub.draw), 4);
for i = 1:height(sub)
    v(sub.draw(i), sub.idx1(i)) = sub.value(i);
end
end

function v = localParamWide(draws, nm, k)
sub = draws(strcmp(draws.param, nm), :);
v = zeros(max(sub.draw), k);
for i = 1:height(sub)
    v(sub.draw(i), sub.idx1(i)) = sub.value(i);
end
end

function v = localParam3(draws, nm, K)
sub = draws(strcmp(draws.param, nm), :);
v = zeros(max(sub.draw), 4, K);
for i = 1:height(sub)
    v(sub.draw(i), sub.idx1(i), sub.idx2(i)) = sub.value(i);
end
end

function v = localParamMat(draws, nm, k)
if isscalar(k), k = [k k]; end
sub = draws(strcmp(draws.param, nm), :);
v = zeros(max(sub.draw), k(1), k(2));
for i = 1:height(sub)
    v(sub.draw(i), sub.idx1(i), sub.idx2(i)) = sub.value(i);
end
end
