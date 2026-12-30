function [T, truth] = psyrat_sim_dynrel_multigroup(varargin)
%Simulate two groups for the multi-group dynamic reliability recovery (dynrel = 2).
%
%[T, truth] = psyrat_sim_dynrel_multigroup(name, value, ...)
%
%Each group is fit as its own stratum, and within a stratum there is ONE set of trial
%effects shared by all participants (trial position is crossed with persons). This
%generator draws the ntrl x 1 trial-effect vector once, before the loop over
%participants.
%
%Name-value inputs: 'Seed' (20260624), 'NPerGroup' (40), 'NTrial' (30),
% 'TrialEffectsPerParticipant' (false; true reproduces the legacy generator and is only
% the control of TestRecoveryGenerators).
%
%Outputs:
% T     - table id, meas, group, dim1 (dim1 is the RAW dimension; the pipeline
%         standardizes it).
% truth - struct: sigP, sigDP, sigI, grand, sigLog0, bMean, bSigma, raw, grp (cellstr,
%         one per participant), zsub (grand-mean standardized), nu_p, del_p,
%         trialEffects (ntrl x 1, or ntrl x nsub for the legacy control), z (standard
%         normal residual draws), sidx, tidx (row indices).
ip = inputParser;
ip.addParameter('Seed', 20260624);
ip.addParameter('NPerGroup', 40);
ip.addParameter('NTrial', 30);
ip.addParameter('TrialEffectsPerParticipant', false, @islogical);
ip.parse(varargin{:});
o = ip.Results;
nper = o.NPerGroup; ntrl = o.NTrial;

sigP = 4; sigDP = 0.25; sigI = 2; grand = 15;
sigLog0 = log(3); bMean = 1.5; bSigma = 0.3;

rng(o.Seed, 'twister');
rawA = 40 + 12 * randn(nper, 1);
rawB = 60 + 12 * randn(nper, 1);
raw  = [rawA; rawB];
grp  = [repmat({'A'}, nper, 1); repmat({'B'}, nper, 1)];
nsub = 2 * nper;
zsub  = (raw - mean(raw)) / std(raw);        % GRAND-mean standardization
nu_p  = sigP  * randn(nsub, 1);
del_p = sigDP * randn(nsub, 1);
if o.TrialEffectsPerParticipant
    beta_t = zeros(ntrl, nsub);
else
    beta_t = sigI * randn(ntrl, 1);          % drawn once; shared by every participant
end

nrow = nsub * ntrl;
id = cell(nrow, 1); meas = zeros(nrow, 1); group = cell(nrow, 1);
dim1 = zeros(nrow, 1); z = zeros(nrow, 1); sidx = zeros(nrow, 1); tidx = zeros(nrow, 1);
r = 0;
for s = 1:nsub
    if o.TrialEffectsPerParticipant
        beta_t(:, s) = sigI * randn(ntrl, 1);
        bts = beta_t(:, s);
    else
        bts = beta_t;
    end
    for t = 1:ntrl
        r = r + 1;
        mu = grand + bMean * zsub(s) + nu_p(s) + bts(t);
        sg = exp(sigLog0 + bSigma * zsub(s) + del_p(s));
        z(r) = randn;
        id{r} = sprintf('S%03d', s);
        group{r} = grp{s};
        meas(r) = mu + sg * z(r);
        dim1(r) = raw(s);
        sidx(r) = s; tidx(r) = t;
    end
end
T = table(id, meas, group, dim1, 'VariableNames', {'id', 'meas', 'group', 'dim1'});
truth = struct('sigP', sigP, 'sigDP', sigDP, 'sigI', sigI, 'grand', grand, ...
    'sigLog0', sigLog0, 'bMean', bMean, 'bSigma', bSigma, 'raw', raw, 'grp', {grp}, ...
    'zsub', zsub, 'nu_p', nu_p, 'del_p', del_p, 'trialEffects', beta_t, 'z', z, ...
    'sidx', sidx, 'tidx', tidx);
end
